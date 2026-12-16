//! End-to-end checks of the `fingerprint-tree` binary.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn fingerprint_tree(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_fingerprint-tree"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn scratch_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "fingerprint-tree-cli-{name}-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn files(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    names.sort();
    names
}

#[test]
fn tsv_in_edge_table_out() {
    let dir = scratch_dir("smoke");
    fs::write(
        dir.join("in.tsv"),
        "id\tx\ty\na\t1\t0\nb\t0\t1\nc\t2\t2\nd\t1\t1\n",
    )
    .unwrap();
    let out = fingerprint_tree(&dir, &["-o", "edges.tsv", "in.tsv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("edges.tsv")).unwrap(),
        "child\tparent\tbranch_length\n\
         n1\tn0\t0.03125\n\
         a\tn1\t0.4375\n\
         c\tn1\t0.3125\n\
         n2\tn0\t0.03125\n\
         b\tn2\t0.4375\n\
         d\tn2\t0.0625\n"
    );
    assert_eq!(
        fs::read_to_string(dir.join("edges.dropped.tsv")).unwrap(),
        "id\n"
    );
    assert_eq!(files(&dir), ["edges.dropped.tsv", "edges.tsv", "in.tsv"]);
}

#[test]
fn zero_fingerprint_structures_go_to_the_dropped_file_next_to_the_output_by_default() {
    let dir = scratch_dir("dropped");
    fs::write(
        dir.join("in.tsv"),
        "id\tx\ty\nz1\t0\t0\na\t1\t0\na2\t1\t0\nb\t0\t1\nz2\t0\t0\n",
    )
    .unwrap();
    let out = fingerprint_tree(&dir, &["-o", "tree.v1.tsv", "in.tsv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("tree.v1.dropped.tsv")).unwrap(),
        "id\nz1\nz2\n"
    );
    // Twins a and a2 share the parent n1, on ε = 1/2 edges (d(a,b) = 1); the dropped structures are not in the tree.
    assert_eq!(
        fs::read_to_string(dir.join("tree.v1.tsv")).unwrap(),
        "child\tparent\tbranch_length\n\
         n1\tn0\t0.5\n\
         a\tn1\t0.5\n\
         a2\tn1\t0.5\n\
         b\tn0\t0.5\n"
    );
    assert_eq!(
        files(&dir),
        ["in.tsv", "tree.v1.dropped.tsv", "tree.v1.tsv"]
    );
}

#[test]
fn dropped_path_can_be_chosen() {
    let dir = scratch_dir("dropped-path");
    fs::write(dir.join("in.tsv"), "id\tx\na\t0\nb\t2\n").unwrap();
    let out = fingerprint_tree(
        &dir,
        &["-o", "edges.tsv", "--dropped", "left_out.tsv", "in.tsv"],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("left_out.tsv")).unwrap(),
        "id\na\n"
    );
    assert_eq!(
        fs::read_to_string(dir.join("edges.tsv")).unwrap(),
        "child\tparent\tbranch_length\n"
    );
    assert_eq!(files(&dir), ["edges.tsv", "in.tsv", "left_out.tsv"]);
}

#[test]
fn id_column_names_the_id_and_every_other_column_is_a_count() {
    let dir = scratch_dir("id-column");
    fs::write(dir.join("in.tsv"), "x\tname\ty\n1\ta\t0\n0\tb\t1\n").unwrap();
    let out = fingerprint_tree(&dir, &["--id-column", "name", "-o", "edges.tsv", "in.tsv"]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_eq!(
        fs::read_to_string(dir.join("edges.tsv")).unwrap(),
        "child\tparent\tbranch_length\na\tn0\t0.5\nb\tn0\t0.5\n"
    );
}

#[test]
fn bad_input_fails_with_a_message_and_writes_nothing() {
    let cases: [(&str, &str, &str); 6] = [
        ("dup", "id\tx\na\t1\nb\t2\na\t3\n", "duplicate id `a`"),
        (
            "ragged",
            "id\tx\ty\na\t1\t1\nb\t2\n",
            "line 3: 2 cells, but the header has 3 columns",
        ),
        (
            "text",
            "id\tx\na\t1\nb\tmany\n",
            "line 3, column `x`: `many` is not a non-negative integer",
        ),
        (
            "negative",
            "id\tx\na\t1\nb\t-2\n",
            "line 3, column `x`: `-2` is not a non-negative integer",
        ),
        (
            "fraction",
            "id\tx\na\t1\nb\t2.5\n",
            "line 3, column `x`: `2.5` is not a non-negative integer",
        ),
        ("column", "id\tx\na\t1\n", "no column named `nope`"),
    ];
    for (name, input, message) in cases {
        let dir = scratch_dir(name);
        fs::write(dir.join("in.tsv"), input).unwrap();
        let args: &[&str] = if name == "column" {
            &["--id-column", "nope", "-o", "edges.tsv", "in.tsv"]
        } else {
            &["-o", "edges.tsv", "in.tsv"]
        };
        let out = fingerprint_tree(&dir, args);
        assert!(!out.status.success(), "{name}");
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(stderr.contains(message), "{name}: {stderr}");
        assert_eq!(files(&dir), ["in.tsv"], "{name}");
    }
}

#[test]
fn block_size_and_seed_flags_build_a_partitioned_tree() {
    let dir = scratch_dir("blocks");
    let mut input = String::from("id\tx\ty\tz\n");
    for i in 0..12u32 {
        input.push_str(&format!("s{i}\t{}\t{}\t{}\n", i + 1, (i * 7) % 5, i % 3));
    }
    fs::write(dir.join("in.tsv"), input).unwrap();
    let out = fingerprint_tree(
        &dir,
        &[
            "--block-size",
            "4",
            "--seed",
            "3",
            "-o",
            "edges.tsv",
            "in.tsv",
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let edges = fs::read_to_string(dir.join("edges.tsv")).unwrap();
    for i in 0..12 {
        assert!(
            edges.lines().any(|l| l.starts_with(&format!("s{i}\t"))),
            "s{i}"
        );
    }
}

#[test]
fn threads_flag_sets_the_pool_without_changing_the_output() {
    let dir = scratch_dir("threads");
    let mut input = String::from("id\tx\ty\tz\n");
    for i in 0..60u32 {
        input.push_str(&format!(
            "s{i}\t{}\t{}\t{}\n",
            i % 7 + 1,
            (i * 7) % 5,
            i % 3
        ));
    }
    fs::write(dir.join("in.tsv"), input).unwrap();
    let run = |threads: &str, output: &str| {
        let out = fingerprint_tree(
            &dir,
            &["--block-size", "5", "-j", threads, "-o", output, "in.tsv"],
        );
        assert!(
            out.status.success(),
            "{}",
            String::from_utf8_lossy(&out.stderr)
        );
        fs::read(dir.join(output)).unwrap()
    };
    let one = run("1", "one.tsv");
    assert_eq!(one, run("4", "four.tsv"));
    assert_eq!(one, run("8", "eight.tsv"));

    let out = fingerprint_tree(&dir, &["-j", "0", "-o", "zero.tsv", "in.tsv"]);
    assert!(!out.status.success());
    assert!(!dir.join("zero.tsv").exists());
}
