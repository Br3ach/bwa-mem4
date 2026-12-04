//! `bwa-mem4 index` subcommand: build the FMD index (byte-identical to `bwa-mem2 index`).
//!
//! # Rust mechanics used in this file
//!
//! | Construct | What it means |
//! |-----------|---------------|
//! | `#[derive(Args)]` | generates the option parser for this subcommand from the struct below. |
//! | `///` vs `//` on the struct | not a style choice here. `///` documents an item AND is what clap picks up as help text, so the struct carries `//` (to keep `index`'s help exactly as bwa prints it) while each field carries `///` (which IS the intended help string). |
//! | `PathBuf` | an owned filesystem path, the growable counterpart of the borrowed `&Path`. Owned because it comes from argv and must outlive the parse. |
//! | `Option<PathBuf>` | an optional path: `-p` given, or not. |
//! | `Instant` | a monotonic clock reading, used to report how long the build took. |

use std::path::{Path, PathBuf};
use std::time::Instant;

use clap::Args;

// `bwa-mem4 index`'s option set: one positional plus `-p`, matching `bwa-mem2 index`.
//
// `//` rather than `///`: clap can surface an args struct's doc comment in the subcommand's help,
// and the `index` help text must stay exactly as it is. The per-field `///` below is the intended
// help string.
#[derive(Args)]
pub struct IndexArgs {
    /// FASTA reference to index.
    pub fasta: PathBuf,
    /// Index file prefix [same as the FASTA path]. The five side files become `<prefix>.pac`,
    /// `.ann`, `.amb`, `.bwt.2bit.64` and `.0123`, and `<prefix>` is what `mem` is then given.
    #[arg(short = 'p')]
    pub prefix: Option<PathBuf>,
    /// Use a verified ALT sidecar, including an existing sidecar at a relocated prefix.
    #[arg(long, value_name = "PATH")]
    pub alt: Option<PathBuf>,
    // NOT a bwa flag and OFF by default, deliberately. bwa's five files are an FM-index; the
    // long-read path (`mem -x pacbio|pbref|ont2d`) is served by rammap, which needs a MINIMIZER
    // index instead and cannot read bwa's. Building it here means a long-read run does not pay for
    // it on first use, but it is opt-in because it roughly doubles index time and adds several GB
    // that a short-read user would never open.
    //
    // The five bwa files are untouched and stay byte-identical to `bwa-mem2 index` either way; this
    // only ever ADDS `<prefix>.rammap.<preset>.mmi`, which is exactly the name `mem` looks for.
    /// Also build rammap minimizer indexes for long-read mapping: `map-ont`, `map-pb`, or `all`.
    /// Repeatable. Without this, `mem -x ont2d`/`pacbio` builds and caches one on first use.
    #[arg(long = "mmi", value_name = "PRESET")]
    pub mmi: Vec<String>,
    // fg-labs/bwa-mem3 0.18's `index --meth`, same files, so its indexes and ours interchange.
    /// Also build the bisulfite seed index for `mem --meth`, `<prefix>.meth.*`, from each contig
    /// G->A as `r<name>` then C->T as `f<name>`. Neither index gets a `.0123`.
    #[arg(long = "meth")]
    pub meth: bool,
    /// With --meth, pack the original without its FM-index: seven index files, for
    /// methylation alignment only.
    #[arg(long = "meth-only")]
    pub meth_only: bool,
    /// With --meth, keep the converted reference as `<prefix>.meth.fa` (removed otherwise).
    #[arg(long = "keep-meth-fasta")]
    pub keep_meth_fasta: bool,
    /// With --meth, accepted for compatibility but never permits replacing existing artifacts.
    #[arg(long = "force")]
    pub force: bool,
}

/// Build the index and report elapsed time on stderr.
///
/// One-shot and expensive: indexing a human genome takes minutes and tens of GB, but is done once
/// per reference and reused by every subsequent `mem` run. Writes several side files derived from
/// the FASTA path (the FM index itself, the packed 2-bit reference, and the contig dictionary);
/// `bwa_index::build_index` owns the exact names and formats, which are byte-compatible with
/// `bwa-mem2 index`. An existing or incomplete index is refused without changing it.
///
/// # Parameters
///
/// - `args`: the parsed command line, supplied by `main`'s dispatch. Its single field `fasta` is
///   the reference to read; it must exist and be readable FASTA (plain or gzipped, per
///   `bwa_index`). It doubles as the index prefix, so the caller must have write permission in the
///   containing directory.
///
/// # Returns
///
/// `Ok(())` once every side file has been written. Errors from `build_index` (missing FASTA,
/// unwritable directory, malformed input) propagate unchanged; a failure can leave partially
/// written side files behind.
pub fn run(args: IndexArgs) -> anyhow::Result<()> {
    // Wall-clock origin for the one stderr progress line below. Not used for anything else.
    let t0 = Instant::now();
    // Defaulting the prefix to the FASTA path is bwa's behaviour, not just a convenience: it is
    // why a bare path can be passed to both `index` and `mem`.
    let prefix = args.prefix.clone().unwrap_or_else(|| args.fasta.clone());
    let mmi_presets = resolve_mmi_presets(&args.mmi)?;
    if args.meth {
        validate_meth_prefix(&prefix)?;
    } else if args.meth_only || args.keep_meth_fasta || args.force {
        anyhow::bail!("--meth-only, --keep-meth-fasta and --force require --meth");
    }
    // Optional MMI paths are published without replacement too. Refuse an
    // existing output before writing core files, including an alias of --alt
    // or the reference FASTA.
    for &preset in &mmi_presets {
        let path = crate::cmd_longread::mmi_path(&prefix, preset);
        match std::fs::symlink_metadata(&path) {
            Ok(_) => anyhow::bail!("output exists: {}", path.display()),
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => {}
            Err(error) => return Err(error.into()),
        }
    }
    // Reserve both namespaces before any visible side effect. The library treats a requested
    // `<prefix>.meth` as the seed side of the same pair, so ordinary CLI and library callers cannot
    // assemble the two sides independently.
    let mut reservation = bwa_index::build::IndexBuildReservation::acquire(&prefix)?;
    let prefix = reservation.requested_prefix().to_owned();
    if args.meth {
        build_meth(&args, &mut reservation)?;
    } else {
        reservation.build_requested(&args.fasta, true, true, args.alt.as_deref())?;
    }
    reservation.finish()?;
    eprintln!(
        "[bwa-mem4 index] built index for {} in {:.3}s",
        args.fasta.display(),
        t0.elapsed().as_secs_f64()
    );
    // Optional minimizer indexes, after the bwa five so a failure here cannot leave those missing.
    for preset in mmi_presets {
        let t = Instant::now();
        let path = crate::cmd_longread::mmi_path(&prefix, preset);
        crate::cmd_longread::build_mmi(preset, &args.fasta, &path)?;
        eprintln!(
            "[bwa-mem4 index] built {} in {:.3}s",
            path.display(),
            t.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

/// `index --meth`, as fg-labs/bwa-mem3 0.18's `meth_index_build`: the original reference (packed
/// only under `--meth-only`), the seed index `<prefix>.meth.*`, neither with `.0123`, the source `.alt`
/// copied beside a relocated prefix, and `<prefix>.meth.fa` removed unless `--keep-meth-fasta`.
/// Existing core or converted-FASTA artifacts and conflicting ALT metadata are errors.
/// Rebuilding a published prefix could expose files from different generations to a reader.
/// `--force` is therefore only a compatibility no-op on a genuinely fresh prefix. Optional
/// long-read MMI caches are built afterward and have their own publication behavior.
///
/// shortcut: the conversion is written as `<prefix>.meth.fa` rather than in a TMPDIR scratch, and
/// the fork's preflights (source aliases, symlinks, memory budget) are not ported; upgrade if a
/// user indexes into a directory that cannot hold one more copy of the reference.
fn build_meth(
    args: &IndexArgs,
    reservation: &mut bwa_index::build::IndexBuildReservation,
) -> anyhow::Result<()> {
    // Both sides use one original FASTA and are published under the same reservation.
    reservation.build_methylation(
        &args.fasta,
        args.meth_only,
        args.keep_meth_fasta,
        args.alt.as_deref(),
    )?;
    Ok(())
}

fn validate_meth_prefix(prefix: &Path) -> anyhow::Result<()> {
    let p = prefix
        .to_str()
        .ok_or_else(|| anyhow::anyhow!("methylation output prefix is not valid UTF-8"))?;
    if p.is_empty() || p.ends_with('/') || bwa_index::build::is_meth_seed_prefix(prefix) {
        anyhow::bail!("invalid methylation output prefix (must not end in .meth)");
    }
    Ok(())
}

#[cfg(test)]
fn sibling(prefix: &Path, extension: &str) -> PathBuf {
    let mut name = prefix.as_os_str().to_os_string();
    name.push(".");
    name.push(extension);
    PathBuf::from(name)
}

/// Expand the `--mmi` values into the presets to build.
///
/// # Parameters
/// - `values`: the raw `--mmi` arguments. `all` expands to every long-read preset `mem -x` can
///   route to; the names are the same ones `mem` reports.
///
/// # Returns
/// The presets to build, deduplicated and in a stable order, or an error naming the accepted values.
fn resolve_mmi_presets(values: &[String]) -> anyhow::Result<Vec<rammap::Preset>> {
    use rammap::Preset;
    let mut out: Vec<Preset> = Vec::new();
    let push = |p: Preset, out: &mut Vec<Preset>| {
        if !out.contains(&p) {
            out.push(p);
        }
    };
    for v in values {
        match v.as_str() {
            "all" => {
                push(Preset::MapOnt, &mut out);
                push(Preset::MapPb, &mut out);
            }
            "map-ont" | "ont2d" | "ont" => push(Preset::MapOnt, &mut out),
            "map-pb" | "pacbio" | "pbref" | "pb" => push(Preset::MapPb, &mut out),
            other => anyhow::bail!(
                "unknown --mmi preset '{other}': expected map-ont, map-pb or all \
                 (bwa's spellings ont2d, pacbio and pbref are accepted too)"
            ),
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn selected_alt_cannot_be_overwritten_by_optional_mmi() {
        let dir = temp_dir("mmi-selected-alt-alias");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("index");
        let selected = crate::cmd_longread::mmi_path(&prefix, rammap::Preset::MapOnt);
        std::fs::write(&fasta, b">c\nACGTACGT\n").unwrap();
        std::fs::write(&selected, b"c\n").unwrap();
        let error = run(IndexArgs {
            fasta,
            alt: Some(selected.clone()),
            prefix: Some(prefix.clone()),
            mmi: vec!["map-ont".into()],
            meth: false,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap_err()
        .to_string();
        assert!(error.contains("output exists"), "{error}");
        assert_eq!(std::fs::read(&selected).unwrap(), b"c\n");
        assert!(!sibling(&prefix, "pac").exists());
        std::fs::remove_dir_all(dir).unwrap();
    }
    fn temp_dir(label: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "bwa-{label}-{}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ))
    }

    fn build_marker(prefix: &Path) -> PathBuf {
        sibling(prefix, "b4lock")
    }

    fn all_outputs(prefix: &Path) -> Vec<PathBuf> {
        let mut outputs = Vec::new();
        for extension in ["pac", "ann", "amb", "0123", "bwt.2bit.64"] {
            outputs.push(sibling(prefix, extension));
        }
        let meth_prefix = sibling(prefix, "meth");
        for extension in ["pac", "ann", "amb", "0123", "bwt.2bit.64"] {
            outputs.push(sibling(&meth_prefix, extension));
        }
        outputs.extend([sibling(prefix, "meth.fa"), sibling(prefix, "alt")]);
        outputs
    }

    #[test]
    fn force_is_a_noop_on_fresh_meth_prefix_but_never_overwrites() {
        let dir = temp_dir("force-no-clobber");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("index");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        let make_args = || IndexArgs {
            fasta: fasta.clone(),
            alt: None,
            prefix: Some(prefix.clone()),
            mmi: Vec::new(),
            meth: true,
            meth_only: false,
            keep_meth_fasta: false,
            force: true,
        };
        run(make_args()).unwrap();
        let before: Vec<_> = all_outputs(&prefix)
            .into_iter()
            .filter(|path| path.exists())
            .map(|path| (path.clone(), std::fs::read(path).unwrap()))
            .collect();
        let err = run(make_args()).unwrap_err().to_string();
        assert!(err.contains("output exists"), "{err}");
        for (path, bytes) in before {
            assert_eq!(std::fs::read(path).unwrap(), bytes);
        }
        assert!(!build_marker(&prefix).exists());
        assert!(!build_marker(&sibling(&prefix, "meth")).exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn invalid_mmi_preset_creates_no_prefix_artifacts() {
        let dir = temp_dir("invalid-mmi");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("index");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        let err = run(IndexArgs {
            fasta: fasta.clone(),
            alt: None,
            prefix: Some(prefix.clone()),
            mmi: vec!["invalid".to_owned()],
            meth: false,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap_err()
        .to_string();
        assert!(err.contains("unknown --mmi preset"), "{err}");
        assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 1);
        assert_eq!(std::fs::read(&fasta).unwrap(), b">c\nACGT\n");
        assert!(!build_marker(&prefix).exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn methylation_rejects_non_utf8_prefix_before_reservation() {
        use std::os::unix::ffi::OsStringExt;

        let dir = temp_dir("non-utf8-meth-prefix");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        let prefix = dir.join(std::ffi::OsString::from_vec(b"index-\xff".to_vec()));
        let err = run(IndexArgs {
            fasta,
            alt: None,
            prefix: Some(prefix.clone()),
            mmi: Vec::new(),
            meth: true,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap_err()
        .to_string();
        assert!(err.contains("not valid UTF-8"), "{err}");
        assert!(!build_marker(&prefix).exists());
        assert!(!build_marker(&sibling(&prefix, "meth")).exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn stale_core_marker_blocks_alt_and_every_component() {
        let dir = temp_dir("stale-core-marker");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("index");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        std::fs::write(sibling(&fasta, "alt"), b"c\n").unwrap();
        let marker = build_marker(&prefix);
        std::fs::write(&marker, b"pid=stale\n").unwrap();
        let err = run(IndexArgs {
            fasta,
            alt: None,
            prefix: Some(prefix.clone()),
            mmi: Vec::new(),
            meth: true,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap_err()
        .to_string();
        assert!(err.contains("index build marker exists"), "{err}");
        assert!(marker.exists());
        for output in all_outputs(&prefix) {
            assert!(!output.exists(), "unexpected output: {}", output.display());
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn existing_meth_component_or_marker_blocks_before_base_or_alt_output() {
        let root = temp_dir("existing-meth-artifact");
        for (case, existing) in ["pac", "b4lock", "alt"].into_iter().enumerate() {
            let dir = root.join(case.to_string());
            std::fs::create_dir_all(&dir).unwrap();
            let fasta = dir.join("ref.fa");
            let prefix = dir.join("index");
            std::fs::write(&fasta, b">c\nACGT\n").unwrap();
            std::fs::write(sibling(&fasta, "alt"), b"c\n").unwrap();
            let meth_prefix = sibling(&prefix, "meth");
            let existing = sibling(&meth_prefix, existing);
            std::fs::write(&existing, b"keep\n").unwrap();

            let err = run(IndexArgs {
                fasta,
                alt: None,
                prefix: Some(prefix.clone()),
                mmi: Vec::new(),
                meth: true,
                meth_only: false,
                keep_meth_fasta: false,
                force: false,
            })
            .unwrap_err()
            .to_string();
            assert!(
                err.contains("output exists") || err.contains("index build marker exists"),
                "{err}"
            );
            assert_eq!(std::fs::read(&existing).unwrap(), b"keep\n");
            assert!(!sibling(&prefix, "alt").exists());
            for output in all_outputs(&prefix) {
                if output != existing {
                    assert!(!output.exists(), "unexpected output: {}", output.display());
                }
            }
            assert!(!build_marker(&prefix).exists());
        }
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn public_builder_refuses_unselected_alt_and_stale_converted_fasta() {
        let root = temp_dir("semantic-siblings");
        std::fs::create_dir_all(&root).unwrap();
        let fasta = root.join("ref.fa");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        for (i, suffix) in ["alt", "meth.fa"].into_iter().enumerate() {
            let prefix = root.join(format!("index-{i}"));
            let output = sibling(&prefix, suffix);
            std::fs::write(&output, b"c\n").unwrap();
            let err = bwa_index::build_index_with_prefix(&fasta, &prefix)
                .unwrap_err()
                .to_string();
            assert!(err.contains("output exists"), "{}: {err}", output.display());
            assert_eq!(std::fs::read(&output).unwrap(), b"c\n");
            assert!(!sibling(&prefix, "bwt.2bit.64").exists());
            assert!(!build_marker(&prefix).exists());
        }
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn both_core_reservations_serialize_builders() {
        let dir = temp_dir("core-reservations");
        std::fs::create_dir_all(&dir).unwrap();
        let prefix = dir.join("ref.fa");
        let alt = sibling(&prefix, "alt");
        std::fs::write(&alt, b"alt\n").unwrap();

        let first = bwa_index::build::IndexBuildReservation::acquire(&prefix).unwrap();
        let meth_prefix = sibling(&prefix, "meth");
        let err = match bwa_index::build::IndexBuildReservation::acquire(&prefix) {
            Ok(_) => panic!("a second builder acquired the base prefix"),
            Err(error) => error.to_string(),
        };
        assert!(err.contains("index build marker exists"), "{err}");
        let err = match bwa_index::build::IndexBuildReservation::acquire(&meth_prefix) {
            Ok(_) => panic!("a second builder acquired the methylation prefix"),
            Err(error) => error.to_string(),
        };
        assert!(err.contains("index build marker exists"), "{err}");
        first.finish().unwrap();
        assert_eq!(std::fs::read(&alt).unwrap(), b"alt\n");
        assert!(!build_marker(&prefix).exists());
        assert!(!build_marker(&meth_prefix).exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn explicit_alt_accepts_verified_destination_only_metadata() {
        let dir = temp_dir("existing-alt");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("index");
        let alt = sibling(&prefix, "alt");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        std::fs::write(&alt, b"wrong-contig\n").unwrap();
        let args = || IndexArgs {
            fasta: fasta.clone(),
            alt: Some(alt.clone()),
            prefix: Some(prefix.clone()),
            mmi: Vec::new(),
            meth: false,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        };
        let err = run(args()).unwrap_err().to_string();
        assert!(err.contains("names none"), "{err}");
        assert!(!sibling(&prefix, "pac").exists());
        std::fs::write(&alt, b"c\n").unwrap();
        run(args()).unwrap();
        assert_eq!(std::fs::read(&alt).unwrap(), b"c\n");
        assert!(sibling(&prefix, "bwt.2bit.64").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn relocation_preserves_hard_links_and_refuses_conflicting_alt() {
        let dir = temp_dir("alt-alias");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        let src = sibling(&fasta, "alt");
        let aliased = dir.join("aliased");
        let conflict = dir.join("conflict");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        std::fs::write(&src, b"c\n").unwrap();
        std::fs::hard_link(&src, sibling(&aliased, "alt")).unwrap();
        bwa_index::build_index_with_prefix(&fasta, &aliased).unwrap();
        assert_eq!(std::fs::read(&src).unwrap(), b"c\n");
        assert_eq!(std::fs::read(sibling(&aliased, "alt")).unwrap(), b"c\n");

        let dst = sibling(&conflict, "alt");
        std::fs::write(&dst, b"c\tother data\n").unwrap();
        let error = bwa_index::build_index_with_prefix(&fasta, &conflict).unwrap_err();
        assert!(error.to_string().contains("different contents"));
        assert_eq!(std::fs::read(&dst).unwrap(), b"c\tother data\n");
        assert!(!sibling(&conflict, "pac").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn published_base_blocks_a_separate_case_variant_seed_build() {
        let dir = temp_dir("case-variant-meth-seed");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        std::fs::write(&fasta, b">chr1\nACGTACGT\n").unwrap();
        let base = dir.join("index");
        bwa_index::build_index_with_prefix(&fasta, &base).unwrap();

        let seed = dir.join("index.METH");
        let error = bwa_index::build_index_with_prefix(&fasta, &seed).unwrap_err();
        assert!(error.to_string().contains("output exists"));
        assert!(!sibling(&seed, "pac").exists());
        assert!(!sibling(&base, "b4lock").exists());
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn ordinary_relocated_build_copies_alt_before_the_core() {
        let dir = temp_dir("ordinary-relocated-alt");
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("ref.fa");
        let prefix = dir.join("index");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        std::fs::write(sibling(&fasta, "alt"), b"c\n").unwrap();

        run(IndexArgs {
            fasta,
            alt: None,
            prefix: Some(prefix.clone()),
            mmi: Vec::new(),
            meth: false,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap();

        assert_eq!(std::fs::read(sibling(&prefix, "alt")).unwrap(), b"c\n");
        assert!(sibling(&prefix, "bwt.2bit.64").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn ordinary_seed_spelling_cannot_join_an_existing_base() {
        let dir = temp_dir("ordinary-seed-spelling");
        std::fs::create_dir_all(&dir).unwrap();
        let first = dir.join("first.fa");
        let second = dir.join("second.fa");
        let prefix = dir.join("index");
        std::fs::write(&first, b">a\nACGT\n").unwrap();
        std::fs::write(&second, b">b\nTTTTCCCC\n").unwrap();

        run(IndexArgs {
            fasta: first,
            alt: None,
            prefix: Some(prefix.clone()),
            mmi: Vec::new(),
            meth: false,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap();
        let err = run(IndexArgs {
            fasta: second,
            alt: None,
            prefix: Some(sibling(&prefix, "meth")),
            mmi: Vec::new(),
            meth: false,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap_err()
        .to_string();
        assert!(err.contains("output exists"), "{err}");
        assert!(!sibling(&sibling(&prefix, "meth"), "bwt.2bit.64").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[cfg(unix)]
    #[test]
    fn symlinked_in_place_alt_is_not_treated_as_a_destination() {
        use std::os::unix::fs::symlink;

        let dir = temp_dir("symlinked-in-place-alt");
        let real = dir.join("real");
        let alias = dir.join("alias");
        std::fs::create_dir_all(&real).unwrap();
        symlink(&real, &alias).unwrap();
        let fasta = real.join("ref.fa");
        let prefix = alias.join("ref.fa");
        std::fs::write(&fasta, b">c\nACGT\n").unwrap();
        std::fs::write(sibling(&fasta, "alt"), b"c\n").unwrap();

        run(IndexArgs {
            fasta,
            alt: None,
            prefix: Some(prefix.clone()),
            mmi: Vec::new(),
            meth: false,
            meth_only: false,
            keep_meth_fasta: false,
            force: false,
        })
        .unwrap();

        assert_eq!(std::fs::read(sibling(&prefix, "alt")).unwrap(), b"c\n");
        assert!(sibling(&prefix, "bwt.2bit.64").exists());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
