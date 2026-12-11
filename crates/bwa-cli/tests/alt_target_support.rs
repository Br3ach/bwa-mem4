//! A structurally usable ALT placement must have positive support at its destination.

use std::path::{Path, PathBuf};
use std::process::Command;

fn fixture(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../testdata/alt_target_support")
        .join(name)
}

fn run(args: &[&std::ffi::OsStr]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_bwa-mem4"))
        .args(args)
        .output()
        .unwrap()
}

fn records(output: &std::process::Output) -> Vec<Vec<&[u8]>> {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    output
        .stdout
        .split(|&b| b == b'\n')
        .filter(|line| !line.is_empty() && line[0] != b'@')
        .map(|line| line.split(|&b| b == b'\t').collect())
        .collect()
}

#[test]
fn rejects_unsupported_alt_destination_before_selection() {
    let dir = tempfile::tempdir().unwrap();
    let reference = dir.path().join("ref.fa");
    std::fs::copy(fixture("ref.fa"), &reference).unwrap();
    let prefix = dir.path().join("idx");
    let index = run(&[
        "index".as_ref(),
        "-p".as_ref(),
        prefix.as_os_str(),
        reference.as_os_str(),
    ]);
    assert!(
        index.status.success(),
        "{}",
        String::from_utf8_lossy(&index.stderr)
    );

    for (destination, expected_lift) in [("V", false), ("P", true)] {
        std::fs::write(
            dir.path().join("idx.alt"),
            format!("F\t0\t{destination}\t1001\t255\t900M\t*\t0\t0\t*\t*\n"),
        )
        .unwrap();
        for paired in [false, true] {
            let read = fixture(if paired { "read1.fq" } else { "read.fq" });
            let mate = fixture("mate.fq");
            for mode in ["off", "keep-alt", "primary"] {
                let mut args: Vec<&std::ffi::OsStr> = vec![
                    "mem".as_ref(),
                    "-t".as_ref(),
                    "1".as_ref(),
                    "-K".as_ref(),
                    "1000000".as_ref(),
                ];
                if mode != "off" {
                    args.push(std::ffi::OsStr::new("--alt-project"));
                    args.push(std::ffi::OsStr::new(mode));
                }
                args.push(prefix.as_os_str());
                args.push(read.as_os_str());
                if paired {
                    args.push(mate.as_os_str());
                }
                let output = run(&args);
                let got = records(&output);
                assert_eq!(got.len(), if paired { 2 } else { 1 });
                let first = &got[0];
                if mode == "off" || (mode == "keep-alt" && !expected_lift) {
                    assert_eq!(first[2], b"F");
                    assert_eq!(first[3], b"231");
                    assert!(first.contains(&&b"NM:i:0"[..]));
                    assert!(first.contains(&&b"AS:i:151"[..]));
                    assert!(!first.iter().any(|tag| tag.starts_with(b"XL:Z:")));
                } else if expected_lift {
                    assert_eq!(first[2], b"P");
                    assert_eq!(first[3], b"1231");
                    assert!(first.contains(&&b"NM:i:11"[..]));
                    assert!(first.contains(&&b"AS:i:151"[..]));
                    assert!(first.contains(&&b"XL:Z:F"[..]));
                } else {
                    assert_eq!(first[1], if paired { &b"69"[..] } else { &b"4"[..] });
                    assert_eq!(first[4], b"0");
                    assert_eq!(first[5], b"*");
                    assert!(first.contains(&&b"OA:Z:F,231,+,151M,60,0;"[..]));
                    assert!(!first.iter().any(|tag| tag.starts_with(b"XL:Z:")));
                }
                assert!(got.iter().all(|r| r[2] != b"V"));
                if paired {
                    assert_eq!(got[1][2], b"P");
                    assert_eq!(got[1][3], b"8001");
                    if mode == "primary" && !expected_lift {
                        assert_eq!(got[1][1], b"137");
                    }
                }
            }
        }
    }
}

#[test]
fn score_zero_is_rejected_but_score_one_is_accepted() {
    let dir = tempfile::tempdir().unwrap();
    let mut lines: Vec<String> = std::fs::read_to_string(fixture("ref.fa"))
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    let f = lines[lines.iter().position(|line| line == ">F").unwrap() + 1]
        .as_bytes()
        .to_vec();
    let v_idx = lines.iter().position(|line| line == ">V").unwrap() + 1;
    let mut v = lines[v_idx].as_bytes().to_vec();
    v[1230..1381].copy_from_slice(&f[230..381]);
    for i in (0..150).step_by(5) {
        v[1230 + i] = if f[230 + i] == b'A' { b'C' } else { b'A' };
    }
    lines[v_idx] = String::from_utf8(v).unwrap();
    let reference = dir.path().join("ref.fa");
    std::fs::write(&reference, lines.join("\n") + "\n").unwrap();
    let prefix = dir.path().join("idx");
    let index = run(&[
        "index".as_ref(),
        "-p".as_ref(),
        prefix.as_os_str(),
        reference.as_os_str(),
    ]);
    assert!(
        index.status.success(),
        "{}",
        String::from_utf8_lossy(&index.stderr)
    );
    std::fs::write(
        dir.path().join("idx.alt"),
        b"F\t0\tV\t1001\t255\t900M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();

    for (length, lifted) in [(150, false), (151, true)] {
        let fq = dir.path().join(format!("read{length}.fq"));
        let read = std::str::from_utf8(&f[230..230 + length]).unwrap();
        std::fs::write(&fq, format!("@f\n{read}\n+\n{}\n", "I".repeat(length))).unwrap();
        for mode in ["keep-alt", "primary"] {
            let output = run(&[
                "mem".as_ref(),
                "-t".as_ref(),
                "1".as_ref(),
                "--alt-project".as_ref(),
                std::ffi::OsStr::new(mode),
                prefix.as_os_str(),
                fq.as_os_str(),
            ]);
            let got = records(&output);
            assert_eq!(got.len(), 1);
            let first = &got[0];
            if lifted {
                assert_eq!(first[2], b"V");
                assert_eq!(first[3], b"1231");
                assert!(first.contains(&&b"NM:i:30"[..]));
                assert!(first.contains(&&b"XL:Z:F"[..]));
            } else if mode == "keep-alt" {
                assert_eq!(first[2], b"F");
                assert_eq!(first[3], b"231");
                assert!(!first.iter().any(|tag| tag.starts_with(b"XL:Z:")));
            } else {
                assert_eq!(first[1], b"4");
                assert!(first.contains(&&b"OA:Z:F,231,+,150M,60,0;"[..]));
            }
        }
    }
}

#[test]
fn exact_replacement_preserves_native_pair_confidence() {
    let dir = tempfile::tempdir().unwrap();
    let fixture = |name| {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../testdata/alt_replacement_mapq")
            .join(name)
    };
    let prefix = dir.path().join("idx");
    let index = run(&[
        "index".as_ref(),
        "-p".as_ref(),
        prefix.as_os_str(),
        fixture("ref.fa").as_os_str(),
    ]);
    assert!(
        index.status.success(),
        "{}",
        String::from_utf8_lossy(&index.stderr)
    );
    std::fs::write(
        dir.path().join("idx.alt"),
        b"F\t0\tP\t1001\t60\t300M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();
    let read = fixture("r1.fq");
    let mate = fixture("r2.fq");
    let align = |switches: &[&str], paired| {
        let mut args: Vec<&std::ffi::OsStr> = ["mem", "-t", "1", "-S", "-I", "419,30,550,300"]
            .iter()
            .chain(switches)
            .map(|&s| std::ffi::OsStr::new(s))
            .collect();
        args.extend([prefix.as_os_str(), read.as_os_str()]);
        if paired {
            args.push(mate.as_os_str());
        }
        run(&args)
    };

    let single = align(&[], false);
    let native = records(&single);
    assert_eq!(&native[0][2..6], &[&b"P"[..], b"1051", b"21", b"150M"]);
    let paired = align(&[], true);
    let uncapped = records(&paired);
    assert_eq!(&uncapped[0][2..6], &[&b"P"[..], b"1051", b"60", b"150M"]);
    assert_eq!(uncapped[0][1], b"99");

    for mode in ["keep-alt", "primary"] {
        let output = align(&["--alt-project", mode], true);
        let got = records(&output);
        assert_eq!(got[0][4], b"60");
        assert_eq!(&got[0][1..4], &uncapped[0][1..4]);
        assert_eq!(&got[0][5..9], &uncapped[0][5..9]);
        assert!(got[0].contains(&&b"NM:i:18"[..]));
        assert!(got[0].contains(&&b"AS:i:150"[..]));
        assert!(got[0].contains(&&b"XL:Z:F"[..]));
        assert!(got
            .iter()
            .any(|r| r[1] == b"147" && r[2] == b"P" && r[3] == b"1321" && r[5] == b"150M"));
        let fallback = align(&["--alt-project", mode, "-P"], true);
        assert_eq!(records(&fallback)[0][4], b"21");
        let single_projection = align(&["--alt-project", mode], false);
        assert_eq!(records(&single_projection)[0][4], b"21");
    }
}

#[test]
fn exact_replacement_caps_proper_pair_mapq() {
    let reference = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../testdata/alt_replacement_mapq/paired_cap.fa");
    check_proper_pair_cap(&reference, false);
}

#[test]
fn exact_replacement_caps_mate_promoted_native_mapq() {
    let dir = tempfile::tempdir().unwrap();
    let fixtures =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../testdata/alt_replacement_mapq");
    let original = std::fs::read_to_string(fixtures.join("paired_cap.fa"))
        .unwrap()
        .replace("\r\n", "\n");
    let (others, q) = original.split_once("\n>Q\n").unwrap();
    let read = std::fs::read_to_string(fixtures.join("r1.fq")).unwrap();
    let read = read.lines().nth(1).unwrap().as_bytes();
    let mut q = q.as_bytes().to_vec();
    assert_ne!(q[323], read[23]);
    // Q is now better for R1 alone. Its slightly weaker P hit wins only with the mate.
    q[323] = read[23];
    let reference = dir.path().join("mate-promoted.fa");
    std::fs::write(
        &reference,
        format!("{others}\n>Q\n{}", std::str::from_utf8(&q).unwrap()),
    )
    .unwrap();
    check_proper_pair_cap(&reference, true);
}

fn check_proper_pair_cap(reference: &Path, mate_promoted: bool) {
    let dir = tempfile::tempdir().unwrap();
    let fixtures =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../testdata/alt_replacement_mapq");
    let prefix = dir.path().join("idx");
    let index = run(&[
        "index".as_ref(),
        "-p".as_ref(),
        prefix.as_os_str(),
        reference.as_os_str(),
    ]);
    assert!(
        index.status.success(),
        "{}",
        String::from_utf8_lossy(&index.stderr)
    );
    std::fs::write(
        dir.path().join("idx.alt"),
        b"F\t0\tP\t1001\t60\t300M\t*\t0\t0\t*\t*\n",
    )
    .unwrap();
    let r1 = fixtures.join("r1.fq");
    let r2 = fixtures.join("r2.fq");
    let align = |mode: Option<&str>, paired: bool| {
        let mut args: Vec<&std::ffi::OsStr> = ["mem", "-t", "1", "-S", "-I", "419,30,550,300"]
            .into_iter()
            .map(std::ffi::OsStr::new)
            .collect();
        if let Some(mode) = mode {
            args.extend(["--alt-project", mode].map(std::ffi::OsStr::new));
        }
        args.extend([prefix.as_os_str(), r1.as_os_str()]);
        if paired {
            args.push(r2.as_os_str());
        }
        run(&args)
    };

    // P and Q provide competing R1 hits. The uniquely placed R2 supports P and gives R1 MAPQ 40.
    if mate_promoted {
        let single = align(None, false);
        assert_eq!(
            &records(&single)[0][2..6],
            &[&b"Q"[..], b"301", b"4", b"150M"]
        );
        for mode in ["keep-alt", "primary"] {
            let projected = align(Some(mode), false);
            assert_eq!(
                &records(&projected)[0][2..6],
                &[&b"P"[..], b"1051", b"60", b"150M"]
            );
        }
    }
    let off = align(None, true);
    let off = records(&off);
    let native_r1 = off.iter().find(|r| r[1] == b"99").unwrap();
    let native_r2 = off.iter().find(|r| r[1] == b"147").unwrap();
    assert_eq!(&native_r1[2..6], &[&b"P"[..], b"1051", b"40", b"150M"]);
    for mode in ["keep-alt", "primary"] {
        let output = align(Some(mode), true);
        let got = records(&output);
        assert_eq!(got.len(), 2);
        assert_eq!(&got[0][1..9], &native_r1[1..9]);
        assert!(got[0].contains(&&b"XL:Z:F"[..]));
        assert!(got[0].contains(&&b"AS:i:150"[..]));
        assert_eq!(&got[1], native_r2);
    }
}
