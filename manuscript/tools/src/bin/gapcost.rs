// gapcost file.bpaf : measured bytes of the gap list, and what the same gaps cost as BAM ops and SAM text.
use bpaf_format::Reader;
fn ul(mut v: u64) -> u64 { let mut n = 1; while v >= 128 { v >>= 7; n += 1 } n }
fn zz(v: i64) -> u64 { ((v << 1) ^ (v >> 63)) as u64 }
fn dg(mut v: u64) -> u64 { let mut n = 1; while v >= 10 { v /= 10; n += 1 } n }
fn main() {
    let r = Reader::from_path(std::env::args().nth(1).unwrap()).unwrap();
    let (mut n, mut gaps, mut bytes, mut cnt, mut m0) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let (mut run2, mut gap2, mut zero, mut runs) = (0u64, 0u64, 0u64, 0u64);
    let (mut bamops, mut samtxt, mut lowbits, mut gapbases) = (0u64, 0u64, 0u64, 0u64);
    for rec in r.records() { let rec = rec.unwrap(); n += 1;
        let Some(c) = &rec.cigar else { continue };
        cnt += ul(c.pairs.len() as u64); m0 += ul(c.match0);
        if c.match0 > 0 { bamops += 1; samtxt += dg(c.match0) + 1; lowbits += ul(c.match0 << 2); }
        for p in &c.pairs {
            gaps += 1; runs += 1; let g = p.indel.unsigned_abs(); gapbases += g;
            let (a, b) = (ul(zz(p.indel)), ul(p.match_after));
            bytes += a + b; if a > 1 { gap2 += 1 } if b > 1 { run2 += 1 } if p.match_after == 0 { zero += 1 }
            bamops += 1; samtxt += dg(g) + 1; lowbits += ul(g << 2);
            if p.match_after > 0 { bamops += 1; samtxt += dg(p.match_after) + 1; lowbits += ul(p.match_after << 2); }
        }
    }
    let g = gaps as f64;
    println!("records {n} gaps {gaps} ({:.2}/record) gapped bases {gapbases}", g / n as f64);
    println!("pair bytes {bytes} = {:.3}/gap; count bytes {cnt}; match0 bytes {m0}; whole list {:.3}/gap, {:.2}/record", bytes as f64 / g, (bytes + cnt + m0) as f64 / g, (bytes + cnt + m0) as f64 / n as f64);
    println!("runs needing 2+ bytes {:.2}%  gaps needing 2+ bytes {:.3}%  zero runs {zero} ({:.3}%)", 100.0 * run2 as f64 / runs as f64, 100.0 * gap2 as f64 / g, 100.0 * zero as f64 / g);
    println!("BAM ops {bamops} = {} bytes, {:.2}/gap; SAM text {samtxt} = {:.2}/gap; varint op-in-low-2-bits {lowbits} = {:.3}/gap", bamops * 4, bamops as f64 * 4.0 / g, samtxt as f64 / g, lowbits as f64 / g);
}
