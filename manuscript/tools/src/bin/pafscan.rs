// pafscan file.paf : the same tally from PAF text with a cg:Z: CIGAR.
use std::{collections::HashMap, io::{BufRead, BufReader}, time::Instant};
fn num(b: &[u8]) -> u64 { b.iter().fold(0u64, |a, &c| a * 10 + (c - b'0') as u64) }
fn main() {
    let p = std::env::args().nth(1).unwrap();
    let t0 = Instant::now();
    let mut r = BufReader::with_capacity(1 << 22, std::fs::File::open(&p).unwrap());
    let (mut n, mut qs, mut ts, mut gaps, mut gapped, mut score) = (0u64, 0u64, 0u64, 0u64, 0u64, 0i64);
    let mut per: HashMap<Vec<u8>, u64> = HashMap::new();
    let mut line = Vec::with_capacity(1 << 16);
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line).unwrap() == 0 { break; }
        let l = if line.last() == Some(&b'\n') { &line[..line.len() - 1] } else { &line[..] };
        let mut f = l.split(|&c| c == b'\t');
        let _q = f.next().unwrap(); f.next();
        let (qa, qb) = (num(f.next().unwrap()), num(f.next().unwrap()));
        f.next();
        let t = f.next().unwrap(); f.next();
        let (ta, tb) = (num(f.next().unwrap()), num(f.next().unwrap()));
        n += 1; qs += qb - qa; ts += tb - ta;
        for tag in f.skip(3) {
            if let Some(v) = tag.strip_prefix(b"AS:i:") { score += std::str::from_utf8(v).unwrap().parse::<i64>().unwrap(); }
            else if let Some(v) = tag.strip_prefix(b"cg:Z:") {
                let mut k = 0u64;
                for &c in v { if c.is_ascii_digit() { k = k * 10 + (c - b'0') as u64 } else { if c != b'M' { gaps += 1; gapped += k; } k = 0; } }
            }
        }
        match per.get_mut(t) { Some(v) => *v += 1, None => { per.insert(t.to_vec(), 1); } }
    }
    println!("records {n} qspan {qs} tspan {ts} gaps {gaps} gapped {gapped} score {score} targets {} in {:.2}s", per.len(), t0.elapsed().as_secs_f64());
}
