# fmt, clippy and tests.
check:
    cargo fmt --check
    cargo clippy --all-targets --all-features -- -D warnings
    cargo test --all-features

# Time the release CLI at the ~1e5 scale: `just bench <biosynfoni.tsv>` preprocesses Biosynfoni's
# per-occurrence table (untimed), then builds the tree with default options and reports wall time,
# peak RSS, cores, threads and load average. Extra arguments go to the CLI (e.g. `-j 1`).
bench input *args:
    #!/usr/bin/env bash
    set -euo pipefail
    cargo build --release --bin fingerprint-tree --example lotus_preprocess
    dir=$(mktemp -d)
    trap 'rm -rf "$dir"' EXIT
    target/release/examples/lotus_preprocess "{{input}}" "$dir/structures.tsv"
    cores=$(getconf _NPROCESSORS_ONLN)
    echo "cores: $cores; load average before: $(uptime | sed 's/.*load averages*: //')"
    if [ "$(uname)" = Darwin ]; then time_flag=-l; else time_flag=-v; fi
    /usr/bin/time $time_flag target/release/fingerprint-tree "$dir/structures.tsv" -o "$dir/edges.tsv" {{args}} \
        2>&1 | grep -E 'real|Elapsed|maximum resident|Maximum resident|^error' || true
    echo "threads: all cores unless -j is given; load average after: $(uptime | sed 's/.*load averages*: //')"
    echo "edges: $(($(wc -l < "$dir/edges.tsv") - 1))"
