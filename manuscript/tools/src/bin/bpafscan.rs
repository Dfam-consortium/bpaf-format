// bpafscan file.bpaf : decode every record and gap list; sum spans, gaps; count records per target.
use std::{collections::HashMap, time::Instant};
use bpaf_format::Reader;
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let t0 = Instant::now();
    let r = Reader::from_path(&p).unwrap();
    let (mut n, mut qs, mut ts, mut gaps, mut gapped, mut score) = (0u64, 0u64, 0u64, 0u64, 0u64, 0i64);
    let mut per: HashMap<String, u64> = HashMap::new();
    for rec in r.records() {
        let rec = rec.unwrap();
        n += 1; qs += rec.query_len(); ts += rec.target_len();
        score += rec.score.map(|s| s as i64).unwrap_or(0);
        if let Some(c) = &rec.cigar { for pr in &c.pairs { gaps += 1; gapped += pr.indel.unsigned_abs(); } }
        match per.get_mut(rec.target_id.as_str()) { Some(v) => *v += 1, None => { per.insert(rec.target_id.to_string(), 1); } }
    }
    println!("records {n} qspan {qs} tspan {ts} gaps {gaps} gapped {gapped} score {score} targets {} in {:.2}s", per.len(), t0.elapsed().as_secs_f64());
}
