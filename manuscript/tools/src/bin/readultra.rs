// Read a BPAF file written by ultra-rs: decode every embedded unit, reconstruct every record.
use bpaf_format::{Reader, SequenceSource};
use bpaf_manuscript_tools::Fasta;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let r = Reader::from_path(&a[1]).unwrap();
    let fa = Fasta::load(&a[2]);
    println!("extensions {:#04x} has_sequences {}", r.extensions(), r.has_sequences());
    let q = r.query_sequences().unwrap();
    let t = r.target_sequences().unwrap();
    println!("qids {} stored {}; tids {} stored {}", r.tables().qids.len(), q.len(), r.tables().tids.len(), t.len());
    let mut named = 0; let mut name_ok = 0;
    for id in &r.tables().tids {
        let e = t.entry(id).expect("unit stored");
        let unit = String::from_utf8(e.decode()).unwrap();
        if let Some(inner) = id.strip_prefix('(').and_then(|s| s.strip_suffix(")n")) {
            named += 1; if inner == unit { name_ok += 1; } else { println!("NAME MISMATCH {id} vs {unit}"); }
        } else if let Some(rest) = id.strip_prefix("TR") {
            let p: usize = rest.split('_').next().unwrap().parse().unwrap();
            named += 1; if p == unit.len() { name_ok += 1; } else { println!("PERIOD MISMATCH {id} vs {}", unit.len()); }
        }
    }
    println!("units whose name agrees with decoded letters: {name_ok}/{named}");
    let q = q.or(&fa);
    let (mut n, mut ok, mut cols, mut matches) = (0u64, 0u64, 0u64, 0u64);
    for rec in r.records() {
        let rec = rec.unwrap(); n += 1;
        match rec.reconstruct(&q, &t) {
            Ok((qa, ta)) => { ok += 1;
                for (x, y) in qa.bytes().zip(ta.bytes()) { cols += 1; if x.to_ascii_uppercase() == y.to_ascii_uppercase() { matches += 1; } }
                if n <= 2 { println!("{} {}-{} vs {} {}-{} len {:?}\n  {}\n  {}", rec.query_id, rec.query_start, rec.query_end, rec.target_id, rec.target_start, rec.target_end, t.sequence_len(&rec.target_id).unwrap(), &qa[..qa.len().min(70)], &ta[..ta.len().min(70)]); }
            }
            Err(e) => { if n - ok <= 3 { println!("FAIL {e}"); } }
        }
    }
    println!("records {n} reconstructed {ok}; aligned columns {cols}, identical {:.1}%", 100.0 * matches as f64 / cols.max(1) as f64);
}
