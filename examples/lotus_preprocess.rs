//! Turn Biosynfoni's per-occurrence table into fingerprint-tree input: one row per Structure.
//!
//! Usage: `cargo run --release --example lotus_preprocess -- <biosynfoni.tsv> <out.tsv> [--sample <sample.tsv>]`
//!
//! Input: TAB-separated table with a `structure_inchikey` column (full InChIKey) and the 39
//! Biosynfoni count columns as its last 39 columns, one row per structure-organism occurrence.
//!
//! Rule: rows are grouped by the InChIKey's first block (the 14-character 2D connectivity
//! block, so stereoisomers collapse into one Structure, which is the id). Within a block the
//! Fingerprint seen on most occurrence rows wins; a tie goes to the Fingerprint carried by the
//! smallest full InChIKey. Output is `id` plus the 39 count columns, sorted by id.
//!
//! Sample: with `--sample`, additionally writes a deterministic 5,000-Structure subset (same
//! format, sorted by id). Structures are ranked by the 64-bit FNV-1a hash of their id and the
//! 5,000 lowest are kept, so the sample depends only on the output rows, not on input order.
//!
//! Counts (rows read, structures written, conflicts resolved) go to stderr.

use std::collections::{BTreeMap, HashMap};
use std::error::Error;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Write};

const KEY_COLUMN: &str = "structure_inchikey";
const N_KEYS: usize = 39;
const SAMPLE_SIZE: usize = 5_000;

struct Candidate {
    occurrences: usize,
    min_inchikey: String,
}

fn fnv1a(s: &str) -> u64 {
    s.bytes().fold(0xcbf29ce484222325, |h, b| {
        (h ^ u64::from(b)).wrapping_mul(0x100000001b3)
    })
}

fn write_table(
    path: &str,
    header: &[&str],
    rows: &[(&String, &String)],
) -> Result<(), Box<dyn Error>> {
    let mut out = BufWriter::new(File::create(path)?);
    writeln!(out, "id\t{}", header.join("\t"))?;
    for (id, fp) in rows {
        writeln!(out, "{id}\t{fp}")?;
    }
    out.flush()?;
    Ok(())
}

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (input, output, sample) = match args.as_slice() {
        [i, o] => (i, o, None),
        [i, o, flag, s] if flag == "--sample" => (i, o, Some(s)),
        _ => {
            return Err(
                "usage: lotus_preprocess <input.tsv> <output.tsv> [--sample <sample.tsv>]".into(),
            );
        }
    };

    let mut lines = BufReader::new(File::open(input)?).lines();
    let header_line = lines.next().ok_or("empty input")??;
    let header: Vec<&str> = header_line.split('\t').collect();
    let key_col = header
        .iter()
        .position(|c| *c == KEY_COLUMN)
        .ok_or("missing structure_inchikey column")?;
    if header.len() < N_KEYS {
        return Err("fewer than 39 columns".into());
    }
    let first_count = header.len() - N_KEYS;
    let names = &header[first_count..];

    // block -> fingerprint (tab-joined counts) -> candidate
    let mut blocks: HashMap<String, HashMap<String, Candidate>> = HashMap::new();
    let mut rows_read = 0usize;
    for (n, line) in lines.enumerate() {
        let line = line?;
        let cells: Vec<&str> = line.split('\t').collect();
        if cells.len() != header.len() {
            return Err(format!(
                "row {}: expected {} cells, got {}",
                n + 2,
                header.len(),
                cells.len()
            )
            .into());
        }
        let key = cells[key_col];
        let block = key.split('-').next().unwrap_or(key);
        for c in &cells[first_count..] {
            c.parse::<u64>()
                .map_err(|_| format!("row {}: bad count {c:?}", n + 2))?;
        }
        let fp = cells[first_count..].join("\t");
        let cand = blocks
            .entry(block.to_string())
            .or_default()
            .entry(fp)
            .or_insert_with(|| Candidate {
                occurrences: 0,
                min_inchikey: key.to_string(),
            });
        cand.occurrences += 1;
        if key < cand.min_inchikey.as_str() {
            cand.min_inchikey = key.to_string();
        }
        rows_read += 1;
    }

    let mut conflicts = 0usize;
    let mut result: BTreeMap<String, String> = BTreeMap::new();
    for (block, fps) in blocks {
        if fps.len() > 1 {
            conflicts += 1;
        }
        let (fp, _) = fps
            .into_iter()
            .min_by(|(_, a), (_, b)| {
                b.occurrences
                    .cmp(&a.occurrences)
                    .then_with(|| a.min_inchikey.cmp(&b.min_inchikey))
            })
            .expect("block has at least one fingerprint");
        result.insert(block, fp);
    }

    let rows: Vec<(&String, &String)> = result.iter().collect();
    write_table(output, names, &rows)?;
    eprintln!(
        "rows read: {rows_read}\nstructures written: {}\nconflicts resolved: {conflicts}",
        rows.len()
    );

    if let Some(path) = sample {
        let mut ranked: Vec<(u64, &String, &String)> =
            rows.iter().map(|(id, fp)| (fnv1a(id), *id, *fp)).collect();
        ranked.sort();
        ranked.truncate(SAMPLE_SIZE);
        let mut picked: Vec<(&String, &String)> =
            ranked.into_iter().map(|(_, i, f)| (i, f)).collect();
        picked.sort();
        write_table(path, names, &picked)?;
        eprintln!("sample written: {}", picked.len());
    }
    Ok(())
}
