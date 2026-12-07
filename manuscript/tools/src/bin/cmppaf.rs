//! Compare original PAF (=/X CIGARs) with PAF recovered from .1aln: exact gap structure and aligned-pair agreement.
use std::collections::HashMap;
use std::io::{BufRead, BufReader};

type Ops = Vec<(u8, u32)>;
fn parse(c: &str) -> Ops {
    let mut v: Ops = Vec::new(); let mut n = 0u32; let mut has = false;
    for b in c.bytes() {
        if b.is_ascii_digit() { n = n * 10 + (b - b'0') as u32; has = true; }
        else { v.push((b, if has { n } else { 1 })); n = 0; has = false; }
    }
    v
}
fn gapform(o: &Ops) -> Ops {
    let mut v: Ops = Vec::new();
    for &(op, n) in o {
        let k = if op == b'I' || op == b'D' { op } else { b'M' };
        match v.last_mut() { Some(l) if l.0 == k => l.1 += n, _ => v.push((k, n)) }
    }
    v
}
/// match segments (q, t, len) in local coordinates, and difference count (X + gap bases)
fn segs(o: &Ops) -> (Vec<(u32, u32, u32)>, u64, u64) {
    let (mut q, mut t) = (0u32, 0u32); let mut v = Vec::new(); let (mut pairs, mut diffs) = (0u64, 0u64);
    for &(op, n) in o {
        match op {
            b'I' => { q += n; diffs += n as u64; }
            b'D' => { t += n; diffs += n as u64; }
            _ => { if op == b'X' { diffs += n as u64; }
                   match v.last_mut() { Some(l) if { let l: &(u32,u32,u32) = l; l.0 + l.2 == q && l.1 + l.2 == t } => l.2 += n, _ => v.push((q, t, n)) }
                   q += n; t += n; pairs += n as u64; }
        }
    }
    (v, pairs, diffs)
}
fn shared(a: &[(u32, u32, u32)], b: &[(u32, u32, u32)]) -> u64 {
    let (mut i, mut j, mut s) = (0, 0, 0u64);
    while i < a.len() && j < b.len() {
        let (x, y) = (a[i], b[j]);
        let lo = x.0.max(y.0); let hi = (x.0 + x.2).min(y.0 + y.2);
        if hi > lo && (x.0 as i64 - x.1 as i64) == (y.0 as i64 - y.1 as i64) { s += (hi - lo) as u64; }
        if x.0 + x.2 <= y.0 + y.2 { i += 1 } else { j += 1 }
    }
    s
}
fn norm(f: &[&str]) -> Option<(String, Ops, bool)> {
    let cg = f.iter().find(|x| x.starts_with("cg:Z:"))?;
    let mut ops = parse(&cg[5..]);
        let (mut qs, mut qe, mut ts, mut te): (u64, u64, u64, u64) = (f[2].parse().unwrap(), f[3].parse().unwrap(), f[7].parse().unwrap(), f[8].parse().unwrap());
        let minus = f[4] == "-"; let mut trimmed = false;
        // strip leading/trailing gap ops (PAFtoALN drops them); CIGAR is in target-forward order
        while let Some(&(op, n)) = ops.first() { let n = n as u64;
            if op == b'I' { if minus { qe -= n } else { qs += n } } else if op == b'D' { ts += n } else { break }
            ops.remove(0); trimmed = true; }
        while let Some(&(op, n)) = ops.last() { let n = n as u64;
            if op == b'I' { if minus { qs += n } else { qe -= n } } else if op == b'D' { te -= n } else { break }
            ops.pop(); trimmed = true; }
    Some((format!("{}\t{}\t{}\t{}\t{}\t{}\t{}", f[0], qs, qe, f[4], f[5], ts, te), ops, trimmed))
}
#[derive(Default, Clone)]
struct B { n: u64, exact: u64, po: u64, pr: u64, sh: u64, ne_po: u64, ne_sh: u64, fewer: u64, same: u64, more: u64, r99: u64, r90: u64, r50: u64 }
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mut orig: HashMap<String, (Ops, u32, u32, bool)> = HashMap::new();
    let mut dup = 0u64; let mut endgap = 0u64;
    for l in BufReader::with_capacity(1 << 24, std::fs::File::open(&a[1]).unwrap()).lines() {
        let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect();
        let (key, ops, trimmed) = norm(&f).unwrap();
        if trimmed { endgap += 1; }
        if orig.insert(key, (ops, f[9].parse().unwrap(), f[10].parse().unwrap(), false)).is_some() { dup += 1; }
    }
    let divb = |d: f64| -> usize { ((d * 100.0 / 5.0) as usize).min(7) };
    let lenb = |c: u32| -> usize { if c <= 100 { 0 } else if c <= 300 { 1 } else if c <= 1000 { 2 } else { 3 } };
    let mut bd = vec![B::default(); 8]; let mut bl = vec![B::default(); 4]; let mut bs = vec![B::default(); 2]; let mut all = B::default();
    let (mut miss, mut nrec, mut failed) = (0u64, 0u64, 0u64);
    for l in BufReader::with_capacity(1 << 24, std::fs::File::open(&a[2]).unwrap()).lines() {
        let l = l.unwrap(); let f: Vec<&str> = l.split('\t').collect(); nrec += 1;
        let Some((key, r, _)) = norm(&f) else { failed += 1; continue };
        let Some(o) = orig.get_mut(&key) else { miss += 1; continue };
        if o.3 { continue } o.3 = true;
        let exact = gapform(&o.0) == gapform(&r);
        let (so, po, d_o) = segs(&o.0); let (sr, pr, d_r) = segs(&r);
        let sh = shared(&so, &sr);
        let div = 1.0 - o.1 as f64 / o.2 as f64;
        let minus = f[4] == "-";
        for b in [&mut all, &mut bd[divb(div)], &mut bl[lenb(o.2)], &mut bs[minus as usize]] {
            b.n += 1; b.po += po; b.pr += pr; b.sh += sh;
            if exact { b.exact += 1 } else { b.ne_po += po; b.ne_sh += sh;
                let rc = sh as f64 / po.max(1) as f64;
                if rc >= 0.99 { b.r99 += 1 } else if rc >= 0.90 { b.r90 += 1 } else if rc >= 0.50 { b.r50 += 1 } }
            if d_r < d_o { b.fewer += 1 } else if d_r == d_o { b.same += 1 } else { b.more += 1 }
        }
    }
    let unseen = orig.values().filter(|o| !o.3).count();
    println!("orig records starting or ending with a gap: {}", endgap);
    println!("recovery failed: {}", failed);
    println!("orig {} (dup keys {})  recovered lines {}  unmatched recovered {}  orig not recovered whole {}", orig.len(), dup, nrec, miss, unseen);
    let pr = |name: &str, b: &B| {
        if b.n == 0 { return }
        let ne = b.n - b.exact;
        println!("{:<14} n={:>8} exact={:>6.2}% pairs_kept={:>6.2}% (of recovered pairs {:>6.2}%) | non-exact: pairs_kept={:>6.2}% >=99%:{:>5.1}% 90-99:{:>5.1}% 50-90:{:>5.1}% <50:{:>5.1}% | diffs fewer/same/more {:>5.1}/{:>5.1}/{:>5.1}%",
            name, b.n, 100.0 * b.exact as f64 / b.n as f64, 100.0 * b.sh as f64 / b.po as f64, 100.0 * b.sh as f64 / b.pr as f64,
            100.0 * b.ne_sh as f64 / b.ne_po.max(1) as f64,
            100.0 * b.r99 as f64 / ne.max(1) as f64, 100.0 * b.r90 as f64 / ne.max(1) as f64, 100.0 * b.r50 as f64 / ne.max(1) as f64,
            100.0 * (ne - b.r99 - b.r90 - b.r50) as f64 / ne.max(1) as f64,
            100.0 * b.fewer as f64 / b.n as f64, 100.0 * b.same as f64 / b.n as f64, 100.0 * b.more as f64 / b.n as f64);
    };
    pr("all", &all);
    pr("strand +", &bs[0]); pr("strand -", &bs[1]);
    for (i, b) in bd.iter().enumerate() { pr(&format!("div {}-{}%{}", i * 5, i * 5 + 5, if i == 7 { "+" } else { "" }), b); }
    for (n, b) in ["cols <=100", "cols 101-300", "cols 301-1000", "cols >1000"].iter().zip(bl.iter()) { pr(n, b); }
}
