// verify file.bpaf [genome.fa] : reconstruct every record from the embedded sequences (genome from FASTA if not embedded).
use std::time::Instant;
use bpaf_format::Reader;
use bpaf_manuscript_tools::Fasta;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t0 = Instant::now();
    let r = Reader::from_path(&a[1]).unwrap();
    let fa = a.get(2).map(|p| Fasta::load(p));
    let t1 = Instant::now();
    let q = r.query_sequences().unwrap();
    let t = r.target_sequences().unwrap();
    eprintln!("open {:.2}s; validate entries {:.2}s; stored q {} t {}", (t1 - t0).as_secs_f64(), t1.elapsed().as_secs_f64(), q.len(), t.len());
    let q = match &fa { Some(f) => q.or(f), None => q };
    let t2 = Instant::now();
    let (mut n, mut ok, mut cols, mut same, mut gaps) = (0u64, 0u64, 0u64, 0u64, 0u64);
    for rec in r.records() {
        let rec = rec.unwrap(); n += 1;
        match rec.reconstruct(&q, &t) {
            Ok((qa, ta)) => { ok += 1;
                for (x, y) in qa.bytes().zip(ta.bytes()) { cols += 1; if x == b'-' || y == b'-' { gaps += 1 } else if x.to_ascii_uppercase() == y.to_ascii_uppercase() { same += 1; } }
                if n <= 2 { println!("{} {}-{} / {} {}-{} c={}\n  {}\n  {}", rec.query_id, rec.query_start, rec.query_end, rec.target_id, rec.target_start, rec.target_end, rec.orient_c, &qa[..qa.len().min(80)], &ta[..ta.len().min(80)]); }
            }
            Err(e) => if n - ok <= 5 { println!("FAIL {e}") },
        }
    }
    println!("records {n} reconstructed {ok} in {:.1}s; columns {cols}; identical {:.2}% gap {:.2}%", t2.elapsed().as_secs_f64(), 100.0 * same as f64 / cols as f64, 100.0 * gaps as f64 / cols as f64);
}
