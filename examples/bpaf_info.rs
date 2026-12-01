//! Summarize a BPAF file, or dump its records as TSV.
//!
//!     cargo run --example bpaf_info -- alignments.bpaf
//!     cargo run --example bpaf_info -- --dump alignments.bpaf

use bpaf_format::{Reader, Reference};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = std::env::args().skip(1);
    let mut dump = false;
    let mut path = None;
    for a in args.by_ref() {
        match a.as_str() {
            "--dump" => dump = true,
            other => path = Some(other.to_string()),
        }
    }
    let Some(path) = path else {
        eprintln!("usage: bpaf_info [--dump] <file.bpaf>");
        std::process::exit(2);
    };

    let reader = Reader::from_path(&path)?;

    if !dump {
        println!("version:    {}", reader.version());
        println!("extensions: {:#04x}", reader.extensions());
        println!("records:    {}", reader.count_records()?);
        println!("qids:       {}", reader.tables().qids.len());
        println!("tids:       {}", reader.tables().tids.len());
        println!("mats:       {}", reader.tables().mats.len());
        return Ok(());
    }

    println!("query_id\tq_start\tq_end\ttarget_id\tt_start\tt_end\tstrand\tscore\tcigar");
    for rec in reader.records() {
        let r = rec?;
        let cigar = r
            .cigar
            .as_ref()
            .map(|c| c.to_cigar_string(Reference::Query))
            .unwrap_or_default();
        let score = r.score.map(|s| s.to_string()).unwrap_or_else(|| ".".into());
        println!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            r.query_id,
            r.query_start,
            r.query_end,
            r.target_id,
            r.target_start,
            r.target_end,
            r.target_strand().as_char(),
            score,
            cigar
        );
    }
    Ok(())
}
