# Coding Standards

Judgement calls for review. Formatting, lints, GLOSSARY.md's avoided terms and semver breaks are enforced by `just ci` (run by `.github/workflows/ci.yml`).

## Tests

- **Seams only.** Tests exercise the seams the spec names: `build_tree`'s returned tree (edges, dropped ids, Blocks), the CLI's files, and the test-tooling metrics in `tests/support/metrics.rs` (tested directly so a wrong metric can't pass as a bad tree). Internal partitioning, NJ and tree data structures are reached through `build_tree`; an internal unit test needs a comment saying why the seam cannot reach the behaviour.
- **One CLI smoke test.** CLI tests cover what only the CLI sees (TSV parsing, flags, file paths). Behaviour `build_tree` already covers is tested there, not again through the CLI.
- **Fixed expectations.** Assert against concrete values: hand-checked edges, branch lengths, ε. An expectation computed through the code under test (a second `build_tree` call, the same helper the implementation uses) proves nothing; flag it.

## Versioning

- **Version per spec.** Each spec PR bumps `Cargo.toml` once: breaking → minor (0.x → 0.(x+1)), additive → patch. `just semver` only guards the breaking case.

## Naming

- **Glossary terms.** Names, doc comments and test names use `GLOSSARY.md`'s terms for domain concepts. `just glossary` catches the avoided words; review catches the right term used for the wrong concept.
