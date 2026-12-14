use std::process::Command;

#[cfg(feature = "capsa")]
#[test]
fn capsa_memoization_defaults_on() {
    use bwa_mem4::cmd_index::IndexArgs;
    use clap::{Args, Command, FromArgMatches};

    let parse = |args: &[&str]| {
        let matches = IndexArgs::augment_args(Command::new("index")).get_matches_from(args);
        IndexArgs::from_arg_matches(&matches)
            .unwrap()
            .capsa_memoization
    };
    assert!(parse(&["index", "ref.fa"]));
    assert!(!parse(&["index", "--no-capsa-memoization", "ref.fa"]));
}

#[test]
fn capsa_memoization_flag_is_feature_gated_and_preserves_output() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    std::fs::write(
        path.join("ref.fa"),
        format!(">ref\n{}\n", "ACGT".repeat(4096)),
    )
    .unwrap();
    let index = |prefix: &str, extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_bwa-mem4"))
            .current_dir(path)
            .args(["index", "-p", prefix])
            .args(extra)
            .arg("ref.fa")
            .output()
            .unwrap()
    };
    let help = Command::new(env!("CARGO_BIN_EXE_bwa-mem4"))
        .args(["index", "--help"])
        .output()
        .unwrap();
    assert!(help.status.success());
    assert_eq!(
        String::from_utf8_lossy(&help.stdout).contains("--no-capsa-memoization"),
        cfg!(feature = "capsa")
    );
    let direct = index("direct", &["--no-capsa-memoization"]);
    if !cfg!(feature = "capsa") {
        assert!(!direct.status.success());
        assert!(String::from_utf8_lossy(&direct.stderr).contains("--no-capsa-memoization"));
        return;
    }
    assert!(
        direct.status.success(),
        "{}",
        String::from_utf8_lossy(&direct.stderr)
    );
    assert!(index("default", &[]).status.success());
    for ext in ["pac", "ann", "amb", "0123", "bwt.2bit.64"] {
        let read = |prefix: &str| std::fs::read(path.join(format!("{prefix}.{ext}"))).unwrap();
        assert!(read("default") == read("direct"), "{ext} differs");
    }
}
