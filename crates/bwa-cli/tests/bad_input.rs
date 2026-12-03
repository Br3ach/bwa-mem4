//! What the binary does when it is handed something wrong, or asked for something it cannot honour.
//! Each of these used to panic, abort, or quietly write the wrong thing, so what matters is the exit
//! code and that the message names the cause.

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

/// `testdata/tiny/tiny.fa`, which is also the prefix of the committed index.
fn tiny() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../../testdata/tiny/tiny.fa")
}

/// A fresh directory holding one read taken from the reference.
fn scratch(name: &str) -> (PathBuf, PathBuf) {
    let dir = std::env::temp_dir().join(format!("bwa4_bad_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fa = std::fs::read_to_string(tiny()).unwrap();
    let seq: String = fa.lines().skip(1).collect();
    let fq = dir.join("r.fq");
    let read = &seq[1000..1150];
    std::fs::write(&fq, format!("@r\n{read}\n+\n{}\n", "I".repeat(150))).unwrap();
    (dir, fq)
}

fn mem(args: &[&std::ffi::OsStr]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_bwa-mem4"))
        .arg("mem")
        .args(args)
        .output()
        .unwrap()
}

fn mem_with_stdin(args: &[&std::ffi::OsStr], input: &[u8]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_bwa-mem4"))
        .arg("mem")
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(input).unwrap();
    child.wait_with_output().unwrap()
}

/// Exited with an error that mentions `needle`, rather than a panic or a signal.
fn assert_refused(out: &Output, needle: &str) {
    let err = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1), "{err}");
    assert!(err.contains(needle), "wanted {needle:?} in:\n{err}");
    assert!(!err.contains("panicked"), "{err}");
}

fn sam_without_pg(sam: &[u8]) -> Vec<Vec<u8>> {
    sam.split(|&byte| byte == b'\n')
        .filter(|line| !line.starts_with(b"@PG\t") && !line.is_empty())
        .map(<[u8]>::to_vec)
        .collect()
}

/// Run `mem` with two paths that already refer to the same file and prove refusal is non-destructive.
fn assert_output_alias_refused(
    output: &Path,
    reads: &Path,
    prefix: &Path,
    extra: &[&std::ffi::OsStr],
) {
    let before = std::fs::read(reads).unwrap();
    let mut args = Vec::with_capacity(extra.len() + 4);
    args.extend_from_slice(extra);
    args.extend_from_slice(&[
        "-o".as_ref(),
        output.as_os_str(),
        prefix.as_os_str(),
        reads.as_os_str(),
    ]);
    let out = mem(&args);
    assert_refused(&out, "same file as the reads input");
    assert_eq!(std::fs::read(reads).unwrap(), before, "reads were changed");
}

/// A copy of the tiny index under `dir/t`, for a test to damage.
fn copy_index(dir: &Path) -> PathBuf {
    let prefix = dir.join("t");
    for ext in ["amb", "ann", "pac", "0123", "bwt.2bit.64"] {
        let from = format!("{}.{ext}", tiny().display());
        std::fs::copy(from, format!("{}.{ext}", prefix.display())).unwrap();
    }
    prefix
}

/// Keep only the first `len` bytes of one index file.
fn truncate(prefix: &Path, ext: &str, len: usize) {
    let path = format!("{}.{ext}", prefix.display());
    let bytes = std::fs::read(&path).unwrap();
    std::fs::write(&path, &bytes[..len]).unwrap();
}

#[test]
fn damaged_index_files_are_named() {
    let (dir, fq) = scratch("index");
    let prefix = copy_index(&dir);
    let run = || mem(&[prefix.as_os_str(), fq.as_os_str()]);

    truncate(&prefix, "pac", 10_000);
    assert_refused(&run(), "t.pac: 10000 bytes");

    let prefix2 = copy_index(&dir);
    assert_eq!(prefix, prefix2);
    truncate(&prefix, "bwt.2bit.64", 300_000);
    assert_refused(&run(), "t.bwt.2bit.64: 300000 bytes");

    truncate(&prefix, "bwt.2bit.64", 10);
    assert_refused(&run(), ".bwt.2bit.64 is only 10 bytes");

    copy_index(&dir);
    let ann = format!("{}.ann", prefix.display());
    let text = std::fs::read_to_string(&ann).unwrap();
    let (_, rest) = text.split_once(' ').unwrap();
    std::fs::write(&ann, format!("1000 {rest}")).unwrap();
    assert_refused(
        &run(),
        ".ann: 1 contigs cover 200001 bases, header says 1000",
    );

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn index_and_alt_failures_do_not_touch_output_paths() {
    let (dir, fq) = scratch("index_output");
    let prefix = copy_index(&dir);
    let sentinel = b"existing output must survive\n";

    // A present but unreadable sidecar is fatal unless `-j` was requested. Neither a plain nor a
    // BGZF destination may be created or truncated before that validation completes.
    std::fs::create_dir(format!("{}.alt", prefix.display())).unwrap();
    for name in ["existing.sam", "existing.sam.gz"] {
        let path = dir.join(name);
        std::fs::write(&path, sentinel).unwrap();
        let out = mem(&[
            "-o".as_ref(),
            path.as_os_str(),
            prefix.as_os_str(),
            fq.as_os_str(),
        ]);
        assert_refused(&out, "cannot read ALT metadata");
        assert_eq!(std::fs::read(&path).unwrap(), sentinel, "{name}");
    }
    let absent = dir.join("absent.sam");
    let out = mem(&[
        "-o".as_ref(),
        absent.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "cannot read ALT metadata");
    assert!(
        !absent.exists(),
        "a refused run created {}",
        absent.display()
    );

    // `-j` bypasses the sidecar entirely and therefore still produces the requested output.
    let ignored = dir.join("ignored.sam");
    let out = mem(&[
        "-j".as_ref(),
        "-o".as_ref(),
        ignored.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(ignored.exists());

    // The ordering applies to every index validation failure, not only the new ALT error.
    std::fs::remove_dir(format!("{}.alt", prefix.display())).unwrap();
    truncate(&prefix, "bwt.2bit.64", 10);
    let damaged = dir.join("damaged.sam");
    std::fs::write(&damaged, sentinel).unwrap();
    let out = mem(&[
        "-o".as_ref(),
        damaged.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, ".bwt.2bit.64 is only 10 bytes");
    assert_eq!(std::fs::read(&damaged).unwrap(), sentinel);

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn output_aliases_to_active_index_files_are_refused() {
    let (dir, fq) = scratch("index_alias");
    let prefix = copy_index(&dir);

    std::fs::write(&prefix, b"reference source\n").unwrap();
    let prefix_before = std::fs::read(&prefix).unwrap();
    let out = mem(&[
        "-o".as_ref(),
        prefix.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert_eq!(std::fs::read(&prefix).unwrap(), prefix_before);

    for ext in ["ann", "amb", "pac", "bwt.2bit.64"] {
        let index = PathBuf::from(format!("{}.{ext}", prefix.display()));
        let before = std::fs::read(&index).unwrap();
        let out = mem(&[
            "-o".as_ref(),
            index.as_os_str(),
            prefix.as_os_str(),
            fq.as_os_str(),
        ]);
        assert_refused(&out, "same file as input");
        assert_eq!(std::fs::read(&index).unwrap(), before, "{ext}");
    }

    // The optional sidecar is a reserved index path even when it is absent or `-j` ignores it.
    // Otherwise this run can create SAM at the sidecar path and silently change a later default run.
    let alt = PathBuf::from(format!("{}.alt", prefix.display()));
    assert!(!alt.exists());
    let out = mem(&[
        "-o".as_ref(),
        alt.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert!(!alt.exists());

    let upper_alt = PathBuf::from(format!("{}.ALT", prefix.display()));
    let out = mem(&[
        "-j".as_ref(),
        "-o".as_ref(),
        upper_alt.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert!(!upper_alt.exists());
    assert!(!alt.exists());

    let alt_bytes = b"20:2000000-2200000\n";
    std::fs::write(&alt, alt_bytes).unwrap();
    let out = mem(&[
        "-j".as_ref(),
        "-o".as_ref(),
        alt.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert_eq!(std::fs::read(&alt).unwrap(), alt_bytes);

    let alt_hard = dir.join("alt-hard.sam");
    std::fs::hard_link(&alt, &alt_hard).unwrap();
    let out = mem(&[
        "-j".as_ref(),
        "-o".as_ref(),
        alt_hard.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert_eq!(std::fs::read(&alt).unwrap(), alt_bytes);

    #[cfg(unix)]
    {
        std::fs::remove_file(&alt).unwrap();
        let dangling = dir.join("alt-dangling.sam");
        std::os::unix::fs::symlink(&alt, &dangling).unwrap();
        let out = mem(&[
            "-j".as_ref(),
            "-o".as_ref(),
            dangling.as_os_str(),
            prefix.as_os_str(),
            fq.as_os_str(),
        ]);
        assert_refused(&out, "same file as input");
        assert!(!alt.exists());
        assert!(std::fs::symlink_metadata(&dangling).is_ok());

        #[cfg(target_os = "linux")]
        {
            // Linux follows at most 40 symbolic links. The guard must inspect the missing target
            // after the 40th link rather than stopping early and letting `File::create` reach it.
            let mut chain = alt.clone();
            for i in (0..40).rev() {
                let link = dir.join(format!("alt-chain-{i}"));
                std::os::unix::fs::symlink(&chain, &link).unwrap();
                chain = link;
            }
            let out = mem(&[
                "-j".as_ref(),
                "-o".as_ref(),
                chain.as_os_str(),
                prefix.as_os_str(),
                fq.as_os_str(),
            ]);
            assert_refused(&out, "same file as input");
            assert!(!alt.exists());
        }
    }

    let pac = PathBuf::from(format!("{}.pac", prefix.display()));
    let before = std::fs::read(&pac).unwrap();
    let hard = dir.join("hard.sam");
    std::fs::hard_link(&pac, &hard).unwrap();
    let out = mem(&[
        "-o".as_ref(),
        hard.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert_eq!(std::fs::read(&pac).unwrap(), before);

    #[cfg(unix)]
    {
        let link = dir.join("link.sam");
        std::os::unix::fs::symlink(&pac, &link).unwrap();
        let out = mem(&[
            "-o".as_ref(),
            link.as_os_str(),
            prefix.as_os_str(),
            fq.as_os_str(),
        ]);
        assert_refused(&out, "same file as input");
        assert_eq!(std::fs::read(&pac).unwrap(), before);
    }

    #[cfg(all(feature = "hts-output", unix))]
    {
        let effective = PathBuf::from(format!("file://{}##idx##ignored.bam", pac.display()));
        let out = mem(&[
            "-o".as_ref(),
            effective.as_os_str(),
            prefix.as_os_str(),
            fq.as_os_str(),
        ]);
        assert_refused(&out, "same file as input");
        assert_eq!(std::fs::read(&pac).unwrap(), before);
    }

    let header = dir.join("header.txt");
    let header_bytes = b"@CO\tkeep this header\n";
    std::fs::write(&header, header_bytes).unwrap();
    let out = mem(&[
        "-H".as_ref(),
        header.as_os_str(),
        "-o".as_ref(),
        header.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert_eq!(std::fs::read(&header).unwrap(), header_bytes);

    let bed = dir.join("exclude.bed");
    let bed_bytes = b"20:2000000-2200000\t0\t1\n";
    std::fs::write(&bed, bed_bytes).unwrap();
    let out = mem(&[
        "--alt-project".as_ref(),
        "keep-alt".as_ref(),
        "--alt-project-exclude-bed".as_ref(),
        bed.as_os_str(),
        "-o".as_ref(),
        bed.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "same file as input");
    assert_eq!(std::fs::read(&bed).unwrap(), bed_bytes);

    #[cfg(all(feature = "hts-output", unix))]
    {
        let reference = dir.join("reference.fa");
        std::fs::write(&reference, b">ref\nACGT\n").unwrap();
        let effective = PathBuf::from(format!("file://{}##idx##ignored.cram", reference.display()));
        let out = mem(&[
            "--reference".as_ref(),
            reference.as_os_str(),
            "-o".as_ref(),
            effective.as_os_str(),
            prefix.as_os_str(),
            fq.as_os_str(),
        ]);
        assert_refused(&out, "same file as input");
        assert_eq!(std::fs::read(&reference).unwrap(), b">ref\nACGT\n");
    }

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
#[cfg(unix)]
fn unused_reference_does_not_block_sam_output() {
    let (dir, fq) = scratch("unused_reference");
    let output = dir.join("out.sam");
    std::fs::write(&output, b"replace me\n").unwrap();
    let out = mem(&[
        "--reference".as_ref(),
        "/dev/null/unused".as_ref(),
        "-o".as_ref(),
        output.as_os_str(),
        tiny().as_os_str(),
        fq.as_os_str(),
    ]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(std::fs::read(&output).unwrap().starts_with(b"@SQ\t"));
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn long_read_resolved_reference_and_cache_are_protected() {
    let (dir, fq) = scratch("long_index_alias");
    let prefix = dir.join("long-index");
    let shadow_fa = PathBuf::from(format!("{}.fa", prefix.display()));
    let fasta = PathBuf::from(format!("{}.fasta", prefix.display()));
    let fasta_bytes = std::fs::read(tiny()).unwrap();
    std::fs::write(&fasta, &fasta_bytes).unwrap();

    let run = |output: &Path| {
        mem(&[
            "-x".as_ref(),
            "ont2d".as_ref(),
            "-o".as_ref(),
            output.as_os_str(),
            prefix.as_os_str(),
            fq.as_os_str(),
        ])
    };
    assert_refused(&run(&fasta), "same file as input");
    assert_eq!(std::fs::read(&fasta).unwrap(), fasta_bytes);

    // These absent names precede `.fasta` in the resolver. Creating either as output would make
    // the mapper's second lookup select the new empty SAM file instead of the inspected reference.
    assert!(!prefix.exists());
    assert_refused(&run(&prefix), "same file as input");
    assert!(!prefix.exists());
    assert!(!shadow_fa.exists());
    assert_refused(&run(&shadow_fa), "same file as input");
    assert!(!shadow_fa.exists());

    let sidecar = PathBuf::from(format!("{}.alt", prefix.display()));
    assert_refused(&run(&sidecar), "same file as input");
    assert!(!sidecar.exists());
    let upper_cache = PathBuf::from(format!("{}.rammap.map-ont.MMI", prefix.display()));
    assert_refused(&run(&upper_cache), "same file as input");
    assert!(!upper_cache.exists());

    let good = dir.join("good.sam");
    let out = run(&good);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let good_sam = std::fs::read(&good).unwrap();
    assert!(good_sam.starts_with(b"@HD\t"));
    let good_rows = sam_without_pg(&good_sam);
    assert!(good_rows.iter().any(|line| line.starts_with(b"@SQ\t")));
    assert!(good_rows
        .iter()
        .any(|line| !line.starts_with(b"@") && !line.is_empty()));
    assert_eq!(std::fs::read(&fasta).unwrap(), fasta_bytes);

    // Long-read dispatch ignores projection options today. The alias preflight must not inspect an
    // unused BED only when a named output already exists.
    let unused_bed_output = dir.join("unused-bed.sam");
    std::fs::write(&unused_bed_output, b"replace me\n").unwrap();
    let out = mem(&[
        "-x".as_ref(),
        "ont2d".as_ref(),
        "--alt-project".as_ref(),
        "keep-alt".as_ref(),
        "--alt-project-exclude-bed".as_ref(),
        "/dev/null/unused".as_ref(),
        "-o".as_ref(),
        unused_bed_output.as_os_str(),
        prefix.as_os_str(),
        fq.as_os_str(),
    ]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(std::fs::read(&unused_bed_output)
        .unwrap()
        .starts_with(b"@HD\t"));

    let cache = PathBuf::from(format!("{}.rammap.map-ont.mmi", prefix.display()));
    let cache_bytes = std::fs::read(&cache).expect("the successful mapping cached its index");

    // A cache-only relocated prefix is valid. Candidate names remain reserved because creating one
    // would change the reference chosen on a future run.
    std::fs::remove_file(&fasta).unwrap();
    assert_refused(&run(&prefix), "same file as input");
    assert!(!prefix.exists());
    let cached = dir.join("cached.sam");
    let out = run(&cached);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let cached_sam = std::fs::read(&cached).unwrap();
    assert!(cached_sam.starts_with(b"@HD\t"));
    assert_eq!(sam_without_pg(&cached_sam), good_rows);

    assert_refused(&run(&cache), "same file as input");
    assert_eq!(std::fs::read(&cache).unwrap(), cache_bytes);

    std::fs::remove_file(&cache).unwrap();
    assert_refused(&run(&cache), "same file as input");
    assert!(!cache.exists());

    #[cfg(unix)]
    {
        let dangling = dir.join("cache-dangling.sam");
        std::os::unix::fs::symlink(&cache, &dangling).unwrap();
        assert_refused(&run(&dangling), "same file as input");
        assert!(!cache.exists());
        assert!(std::fs::symlink_metadata(&dangling).is_ok());
    }

    std::fs::remove_dir_all(&dir).ok();
}

#[cfg(feature = "hts-output")]
#[test]
fn unparsable_header_line_is_refused_before_a_bam_exists() {
    let (dir, fq) = scratch("hdr");
    let bam = dir.join("x.bam");
    let out = mem(&[
        "-H".as_ref(),
        "@XX\tbad".as_ref(),
        "-o".as_ref(),
        bam.as_os_str(),
        tiny().as_os_str(),
        fq.as_os_str(),
    ]);
    assert_refused(&out, "cannot parse the SAM header");
    assert!(!bam.exists(), "a refused run must not leave a file behind");

    // A line htslib can read still goes through.
    let out = mem(&[
        "-H".as_ref(),
        "@CO\tfine".as_ref(),
        "-o".as_ref(),
        bam.as_os_str(),
        tiny().as_os_str(),
        fq.as_os_str(),
    ]);
    assert!(out.status.success());
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn long_read_mode_refuses_output_it_cannot_write() {
    let (dir, fq) = scratch("lr_out");
    for name in ["x.bam", "x.cram", "x.sam.gz", "x.BGZ"] {
        let path = dir.join(name);
        let out = mem(&[
            "-x".as_ref(),
            "ont2d".as_ref(),
            "-o".as_ref(),
            path.as_os_str(),
            tiny().as_os_str(),
            fq.as_os_str(),
        ]);
        assert_refused(&out, "SAM text only");
        assert!(!path.exists(), "{name}");
    }
    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn output_aliases_are_refused_before_the_reads_change() {
    let (dir, template) = scratch("output_alias");
    let reads = std::fs::read(&template).unwrap();
    let prefix = tiny();
    #[cfg(feature = "hts-output")]
    let cram_reference = {
        let path = dir.join("reference.fa");
        std::fs::copy(&prefix, &path).unwrap();
        path
    };

    for name in ["same.sam", "same.sam.gz"] {
        let path = dir.join(name);
        std::fs::write(&path, &reads).unwrap();
        assert_output_alias_refused(&path, &path, &prefix, &[]);
    }

    #[cfg(feature = "hts-output")]
    {
        let bam = dir.join("same.bam");
        std::fs::write(&bam, &reads).unwrap();
        assert_output_alias_refused(&bam, &bam, &prefix, &[]);

        let cram = dir.join("same.cram");
        std::fs::write(&cram, &reads).unwrap();
        let cram_args = ["--reference".as_ref(), cram_reference.as_os_str()];
        assert_output_alias_refused(&cram, &cram, &prefix, &cram_args);
    }

    #[cfg(all(feature = "hts-output", unix))]
    {
        let delimited_reads = dir.join("delimited.cram");
        std::fs::write(&delimited_reads, &reads).unwrap();
        let delimited_output =
            PathBuf::from(format!("{}##idx##ignored.cram", delimited_reads.display()));
        let cram_args = ["--reference".as_ref(), cram_reference.as_os_str()];
        assert_output_alias_refused(&delimited_output, &delimited_reads, &prefix, &cram_args);

        let uri_reads = dir.join("uri.bam");
        std::fs::write(&uri_reads, &reads).unwrap();
        for uri_output in [
            PathBuf::from(format!("file://{}", uri_reads.display())),
            PathBuf::from(format!("file://localhost{}", uri_reads.display())),
        ] {
            assert_output_alias_refused(&uri_output, &uri_reads, &prefix, &[]);
        }
    }

    let long = dir.join("long.sam");
    std::fs::write(&long, &reads).unwrap();
    let long_args = ["-x".as_ref(), "ont2d".as_ref()];
    assert_output_alias_refused(&long, &long, &prefix, &long_args);

    let r1 = dir.join("r1.fq");
    let r2 = dir.join("r2.sam");
    std::fs::write(&r1, &reads).unwrap();
    std::fs::write(&r2, &reads).unwrap();
    let out = mem(&[
        "-o".as_ref(),
        r2.as_os_str(),
        prefix.as_os_str(),
        r1.as_os_str(),
        r2.as_os_str(),
    ]);
    assert_refused(&out, "same file as the reads input");
    assert_eq!(std::fs::read(&r1).unwrap(), reads);
    assert_eq!(std::fs::read(&r2).unwrap(), reads);

    let input = dir.join("linked.fq");
    let hard = dir.join("hard.sam");
    std::fs::write(&input, &reads).unwrap();
    std::fs::hard_link(&input, &hard).unwrap();
    assert_output_alias_refused(&hard, &input, &prefix, &[]);

    #[cfg(unix)]
    {
        let link = dir.join("link.sam");
        std::os::unix::fs::symlink(&input, &link).unwrap();
        assert_output_alias_refused(&link, &input, &prefix, &[]);
    }

    let distinct = dir.join("distinct.sam");
    std::fs::write(&distinct, b"old output\n").unwrap();
    let out = mem(&[
        "-o".as_ref(),
        distinct.as_os_str(),
        prefix.as_os_str(),
        input.as_os_str(),
    ]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(std::fs::read(&input).unwrap(), reads);
    assert_ne!(std::fs::read(&distinct).unwrap(), b"old output\n");

    let stdin_output = dir.join("stdin.sam");
    std::fs::write(&stdin_output, b"old output\n").unwrap();
    let out = mem_with_stdin(
        &[
            "-o".as_ref(),
            stdin_output.as_os_str(),
            prefix.as_os_str(),
            "-".as_ref(),
        ],
        &reads,
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_ne!(std::fs::read(&stdin_output).unwrap(), b"old output\n");

    std::fs::remove_dir_all(&dir).ok();
}

#[test]
fn long_read_mode_carries_the_read_group_and_extra_header() {
    let (dir, fq) = scratch("lr_rg");
    // A private copy of the FASTA, so the minimizer cache is not written beside the fixture.
    let fa = dir.join("ref.fa");
    std::fs::copy(tiny(), &fa).unwrap();
    let out = mem(&[
        "-x".as_ref(),
        "ont2d".as_ref(),
        "-R".as_ref(),
        "@RG\tID:lane1\tSM:s".as_ref(),
        "-H".as_ref(),
        "@CO\thello".as_ref(),
        fa.as_os_str(),
        fq.as_os_str(),
    ]);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{err}");
    let sam = String::from_utf8_lossy(&out.stdout);
    let lines: Vec<&str> = sam.lines().collect();
    assert!(lines.contains(&"@RG\tID:lane1\tSM:s"), "{sam}");
    assert!(lines.contains(&"@CO\thello"), "{sam}");
    let pg = lines.iter().find(|l| l.starts_with("@PG")).unwrap();
    assert_eq!(pg.matches('\t').count(), 4, "a real tab split @PG: {pg}");
    let record = lines.iter().find(|l| !l.starts_with('@')).unwrap();
    assert!(record.contains("\tRG:Z:lane1"), "{record}");
    std::fs::remove_dir_all(&dir).ok();
}

#[cfg(unix)]
#[test]
fn a_non_utf8_argument_is_an_error_not_a_panic() {
    use std::os::unix::ffi::OsStrExt;
    let path = std::ffi::OsStr::from_bytes(b"/nonexistent/caf\xE9.fq");
    let out = mem(&[tiny().as_os_str(), path]);
    assert_refused(&out, "No such file");
}
