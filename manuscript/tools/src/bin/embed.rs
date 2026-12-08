// embed in.bpaf lib.fa out.bpaf [genome.fa]
// Rewrite a BPAF file with the target library embedded (EXT_SEQUENCES), and the genome too when given.
// Simple-repeat targets "(UNIT)n#Simple_repeat" are not in the library; their consensus is the unit
// tiled, written here to the largest target coordinate any record uses.
use std::collections::HashMap;
use std::time::Instant;
use bpaf_format::{Reader, Writer};
use bpaf_manuscript_tools::Fasta;
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let t0 = Instant::now();
    let r = Reader::from_path(&a[1]).unwrap();
    let lib = Fasta::load(&a[2]);
    let genome = a.get(4).map(|p| Fasta::load(p));
    eprintln!("loaded inputs in {:.1}s", t0.elapsed().as_secs_f64());
    let t1 = Instant::now();
    let mut w = Writer::create_with_sequences(&a[3]).unwrap();
    let mut max_end: HashMap<String, u64> = HashMap::new();
    let mut n = 0u64;
    for rec in r.records() {
        let rec = rec.unwrap();
        let e = max_end.entry(rec.target_id.clone()).or_insert(0);
        *e = (*e).max(rec.target_end);
        w.write_record(&rec).unwrap();
        n += 1;
    }
    let (mut from_lib, mut tiled, mut missing, mut lib_bp, mut tiled_bp) = (0, 0, 0, 0u64, 0u64);
    for id in &r.tables().tids {
        if let Some(seq) = lib.0.get(id) {
            if (seq.len() as u64) < max_end[id] { eprintln!("SHORT {id}: lib {} < used {}", seq.len(), max_end[id]); }
            w.add_target_sequence(id, seq).unwrap(); from_lib += 1; lib_bp += seq.len() as u64;
        } else if let Some(unit) = id.strip_prefix('(').and_then(|s| s.split(")n").next()) {
            let seq: Vec<u8> = unit.bytes().cycle().take(max_end[id] as usize).collect();
            w.add_target_sequence(id, &seq).unwrap(); tiled += 1; tiled_bp += seq.len() as u64;
        } else { missing += 1; eprintln!("MISSING {id}"); }
    }
    let mut g_bp = 0u64;
    if let Some(g) = &genome {
        for id in &r.tables().qids { let s = &g.0[id]; w.add_query_sequence(id, s).unwrap(); g_bp += s.len() as u64; }
    }
    w.finish().unwrap();
    eprintln!("records {n}; targets from library {from_lib} ({lib_bp} bp), tiled simple repeats {tiled} ({tiled_bp} bp), missing {missing}; genome bp {g_bp}; write {:.1}s",
        t1.elapsed().as_secs_f64());
}
