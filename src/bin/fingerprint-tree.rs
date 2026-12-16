//! Builds a Fingerprint tree from a TSV of Structure ids and count columns.

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;

use anyhow::{Context, Result, bail};
use clap::Parser;
use fingerprint_tree::{Options, build_tree};

/// Build a Fingerprint tree and write it as a `child`, `parent`, `branch_length` edge table.
#[derive(Parser)]
#[command(version)]
struct Args {
    /// TSV with a header row; one Structure per row.
    input: PathBuf,
    /// Edge table to write.
    #[arg(short, long)]
    output: PathBuf,
    /// Name of the id column; the first column by default. Every other column is a count.
    #[arg(long)]
    id_column: Option<String>,
    /// Largest number of Fingerprints joined by one neighbour-joining run; inputs up to this
    /// size give exact neighbour joining.
    #[arg(long, default_value_t = Options::default().block_size)]
    block_size: usize,
    /// Seed of the partitioning.
    #[arg(long, default_value_t = Options::default().seed)]
    seed: u64,
    /// Where to list Structures left out for having a Zero fingerprint (header `id`); defaults to
    /// `<output stem>.dropped.tsv` next to the edge table.
    #[arg(long)]
    dropped: Option<PathBuf>,
    /// Number of threads; all cores by default. The output does not depend on it.
    #[arg(short = 'j', long, value_parser = clap::value_parser!(u32).range(1..))]
    threads: Option<u32>,
}

struct Table {
    ids: Vec<String>,
    fingerprints: Vec<Vec<u32>>,
}

fn parse_count(cell: &str, line: usize, column: &str) -> Result<u32> {
    if cell.is_empty() || !cell.bytes().all(|b| b.is_ascii_digit()) {
        bail!("line {line}, column `{column}`: `{cell}` is not a non-negative integer");
    }
    cell.parse()
        .with_context(|| format!("line {line}, column `{column}`: `{cell}` is too large"))
}

fn parse_table(text: &str, id_column: Option<&str>) -> Result<Table> {
    let mut lines = text.lines().enumerate();
    let (_, header) = lines
        .next()
        .context("input is empty, expected a header row")?;
    let header: Vec<&str> = header.split('\t').collect();
    let id_index = match id_column {
        None => 0,
        Some(name) => header
            .iter()
            .position(|column| *column == name)
            .with_context(|| format!("no column named `{name}`; columns: {}", header.join(", ")))?,
    };
    let mut table = Table {
        ids: Vec::new(),
        fingerprints: Vec::new(),
    };
    for (index, line) in lines {
        if line.is_empty() {
            continue;
        }
        let line_number = index + 1;
        let cells: Vec<&str> = line.split('\t').collect();
        if cells.len() != header.len() {
            bail!(
                "line {line_number}: {} cells, but the header has {} columns",
                cells.len(),
                header.len()
            );
        }
        let mut counts = Vec::with_capacity(cells.len() - 1);
        for (column, cell) in cells.iter().enumerate() {
            if column != id_index {
                counts.push(parse_count(cell, line_number, header[column])?);
            }
        }
        table.ids.push(cells[id_index].to_owned());
        table.fingerprints.push(counts);
    }
    Ok(table)
}

fn main() -> Result<()> {
    let args = Args::parse();
    let text = fs::read_to_string(&args.input)
        .with_context(|| format!("cannot read {}", args.input.display()))?;
    let table = parse_table(&text, args.id_column.as_deref())
        .with_context(|| format!("invalid input {}", args.input.display()))?;
    let options = Options::default()
        .with_block_size(args.block_size)
        .with_seed(args.seed);
    let mut pool = rayon::ThreadPoolBuilder::new();
    if let Some(threads) = args.threads {
        pool = pool.num_threads(threads as usize);
    }
    let pool = pool.build().context("cannot start the thread pool")?;
    let tree = pool.install(|| build_tree(&table.ids, &table.fingerprints, &options))?;

    let dropped_path = args
        .dropped
        .unwrap_or_else(|| args.output.with_extension("dropped.tsv"));
    let mut dropped = BufWriter::new(
        File::create(&dropped_path)
            .with_context(|| format!("cannot create {}", dropped_path.display()))?,
    );
    writeln!(dropped, "id")?;
    for id in &tree.dropped {
        writeln!(dropped, "{id}")?;
    }
    dropped.flush()?;

    let mut out = BufWriter::new(
        File::create(&args.output)
            .with_context(|| format!("cannot create {}", args.output.display()))?,
    );
    writeln!(out, "child\tparent\tbranch_length")?;
    for edge in &tree.edges {
        writeln!(
            out,
            "{}\t{}\t{}",
            edge.child, edge.parent, edge.branch_length
        )?;
    }
    out.flush()?;
    Ok(())
}
