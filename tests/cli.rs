//! End-to-end checks of what only the `fingerprint-tree` binary does: reading the TSV, choosing
//! the id column, writing the edge and dropped tables, and taking its flags. Tree building is
//! covered through the library in `tests/library.rs`.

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
fn tsv_in_edge_and_dropped_tables_out() {
    let dir = scratch_dir("smoke");
    // The id is the second column; every other column is a count. `z` has a Zero fingerprint.
    fs::write(
        dir.join("in.tsv"),
        "x\tname\ty\n1\ta\t0\n0\tz\t0\n1\ta2\t0\n0\tb\t1\n",
    )
    .unwrap();
    let out = fingerprint_tree(
        &dir,
        &[
            "--id-column",
            "name",
            "--block-size",
            "4",
            "--seed",
            "3",
            "-j",
            "2",
            "-o",
            "tree.v1.tsv",
            "in.tsv",
        ],
    );
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    // Twins a and a2 share the parent n1, on ε = 1/2 edges (d(a,b) = 1).
    assert_eq!(
        fs::read_to_string(dir.join("tree.v1.tsv")).unwrap(),
        "child\tparent\tbranch_length\n\
         n1\tn0\t0.5\n\
         a\tn1\t0.5\n\
         a2\tn1\t0.5\n\
         b\tn0\t0.5\n"
    );
    assert_eq!(
        fs::read_to_string(dir.join("tree.v1.dropped.tsv")).unwrap(),
        "id\nz\n"
    );
    assert_eq!(
        files(&dir),
        ["in.tsv", "tree.v1.dropped.tsv", "tree.v1.tsv"]
    );
}

#[test]
fn counts_that_are_not_non_negative_integers_fail_with_a_message_and_write_nothing() {
    for (name, cell) in [("text", "many"), ("negative", "-2"), ("fraction", "2.5")] {
        let dir = scratch_dir(name);
        fs::write(dir.join("in.tsv"), format!("id\tx\na\t1\nb\t{cell}\n")).unwrap();
        let out = fingerprint_tree(&dir, &["-o", "edges.tsv", "in.tsv"]);
        assert!(!out.status.success(), "{name}");
        let stderr = String::from_utf8_lossy(&out.stderr);
        let message = format!("line 3, column `x`: `{cell}` is not a non-negative integer");
        assert!(stderr.contains(&message), "{name}: {stderr}");
        assert_eq!(files(&dir), ["in.tsv"], "{name}");
    }
}
