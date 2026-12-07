//! Convert a RepeatMasker `.align` file (cross_match style) to BPAF, and
//! optionally write the same alignments in the other formats compared in the
//! BPAF paper.
//!
//!     cargo run --release --example align2bpaf -- genome.fa.align out.bpaf \
//!         [--caf out.caf] [--paf out.paf] [--sam out.sam] \
//!         [--fastga-paf out.x.paf --fastga-lib lib.fa]
//!
//! * `--caf`  RepeatMasker's CAF text format.
//! * `--paf`  PAF with a `cg:Z:` CIGAR, the score as `AS` and the matrix as `mx:Z:`.
//!   Query length is taken as query end + the "remaining" field.
//! * `--sam`  SAM body, with the header in `<file>.header` (concatenate the two).
//!   The genome is the reference and the family is the read, hard-clipped
//!   to the aligned part, with `SEQ` and `QUAL` as `*`. BAM and CRAM are
//!   made from this file with samtools.
//! * `--fastga-paf`, `--fastga-lib`  Input for FastGA's `PAFtoALN`: PAF with an
//!   `=`/`X` CIGAR, and a FASTA library pieced together from the aligned
//!   target rows (unseen positions and non-ACGT letters become `A`).
//!   Alignments with a non-ACGT query letter are left out. The target
//!   lengths in this PAF must be replaced by those in `<lib>.len`.
//!
//! An alignment whose header coordinates disagree with its aligned rows is
//! reported and skipped; the count is printed at the end.
use bpaf_format::{Record, Writer};
use std::io::{BufRead, BufReader, Write};
type Caf = Option<std::io::BufWriter<std::fs::File>>;
struct Extra {
    paf: std::io::BufWriter<std::fs::File>,
    sam: std::io::BufWriter<std::fs::File>,
    sq: Vec<(String, u64)>,
    seen: std::collections::HashSet<String>,
    pafx: Option<std::io::BufWriter<std::fs::File>>,
    lib: std::collections::HashMap<String, Vec<u8>>,
    liborder: Vec<String>,
    conflicts: u64,
    filled: u64,
    qbad: u64,
    tfix: u64,
}

fn push_op(v: &mut Vec<(u8, u64)>, op: u8) {
    match v.last_mut() {
        Some(l) if l.0 == op => l.1 += 1,
        _ => v.push((op, 1)),
    }
}
fn cig(v: &[(u8, u64)], rev: bool, out: &mut String) {
    use std::fmt::Write as _;
    if rev {
        for (o, n) in v.iter().rev() {
            write!(out, "{}{}", n, *o as char).unwrap();
        }
    } else {
        for (o, n) in v.iter() {
            write!(out, "{}{}", n, *o as char).unwrap();
        }
    }
}
/// PAF: BPAF query = PAF query, BPAF target = PAF target. SAM: genome = reference, family = read (SEQ '*').
fn extra_emit(x: &mut Extra, f: &[String], comp: bool, q: &[u8], t: &[u8], matrix: &str) {
    let par = |s: &str| {
        s.trim_matches(|ch| ch == '(' || ch == ')')
            .parse::<u64>()
            .unwrap()
    };
    let qs: u64 = f[5].parse().unwrap();
    let qe: u64 = f[6].parse().unwrap();
    let qlen = qe + par(&f[7]);
    let (tid, ts, te, tleft) = if comp {
        (
            &f[9],
            f[12].parse::<u64>().unwrap(),
            f[11].parse::<u64>().unwrap(),
            par(&f[10]),
        )
    } else {
        (
            &f[8],
            f[9].parse::<u64>().unwrap(),
            f[10].parse::<u64>().unwrap(),
            par(&f[11]),
        )
    };
    let (ts, te) = (ts.min(te), ts.max(te));
    let tlen = te + tleft;
    let (mut pafc, mut samc) = (Vec::new(), Vec::new());
    let mut xc: Vec<(u8, u64)> = Vec::new();
    let dox = x.pafx.is_some();
    if dox && !x.lib.contains_key(tid.as_str()) {
        x.lib.insert(tid.clone(), Vec::new());
        x.liborder.push(tid.clone());
    }
    let mut tpos = if comp { te } else { ts };
    let (mut conf, mut fill) = (0u64, 0u64);
    let mut qbad = false;
    let mut tfix = 0u64;
    let mut libseq = if dox {
        let mut v = x.lib.remove(tid.as_str()).unwrap();
        if (v.len() as u64) < tlen {
            v.resize(tlen as usize, 0);
        }
        Some(v)
    } else {
        None
    };
    let (mut nm, mut al) = (0u64, 0u64);
    for i in 0..q.len().min(t.len()) {
        let (a, b) = (q[i], t[i]);
        if a == b'-' && b == b'-' {
            continue;
        }
        al += 1;
        if let Some(v) = libseq.as_mut() {
            if b != b'-' {
                let u = b.to_ascii_uppercase();
                let base = if comp {
                    match u {
                        b'A' => b'T',
                        b'C' => b'G',
                        b'G' => b'C',
                        b'T' => b'A',
                        _ => 0,
                    }
                } else {
                    match u {
                        b'A' | b'C' | b'G' | b'T' => u,
                        _ => 0,
                    }
                };
                let slot = &mut v[(tpos - 1) as usize];
                if base != 0 {
                    if *slot == 0 {
                        *slot = base;
                        fill += 1;
                    } else if *slot != base {
                        conf += 1;
                    }
                }
                if comp {
                    tpos -= 1;
                } else {
                    tpos += 1;
                }
            }
            if a == b'-' {
                push_op(&mut xc, b'D');
            } else if b == b'-' {
                push_op(&mut xc, b'I');
                if !matches!(a.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T') {
                    qbad = true;
                }
            } else {
                let au = a.to_ascii_uppercase();
                let mut bu = b.to_ascii_uppercase();
                if !matches!(au, b'A' | b'C' | b'G' | b'T') {
                    qbad = true;
                }
                if !matches!(bu, b'A' | b'C' | b'G' | b'T') {
                    bu = if comp { b'T' } else { b'A' };
                    tfix += 1;
                }
                if au == bu {
                    push_op(&mut xc, b'=');
                } else {
                    push_op(&mut xc, b'X');
                }
            }
        }
        if a == b'-' {
            push_op(&mut pafc, b'D');
            push_op(&mut samc, b'I');
        } else if b == b'-' {
            push_op(&mut pafc, b'I');
            push_op(&mut samc, b'D');
        } else {
            if a.eq_ignore_ascii_case(&b) {
                nm += 1;
            }
            push_op(&mut pafc, b'M');
            push_op(&mut samc, b'M');
        }
    }
    let sc: f64 = f[0].parse().unwrap_or(0.0);
    let astag = if sc.fract() == 0.0 {
        format!("AS:i:{}", sc as i64)
    } else {
        format!("AS:f:{}", sc)
    };
    let mut c = String::new();
    cig(&pafc, comp, &mut c);
    writeln!(
        x.paf,
        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255\t{}\tcg:Z:{}\tmx:Z:{}",
        f[4],
        qlen,
        qs - 1,
        qe,
        if comp { '-' } else { '+' },
        tid,
        tlen,
        ts - 1,
        te,
        nm,
        al,
        astag,
        c,
        matrix
    )
    .unwrap();
    if let Some(v) = libseq {
        x.lib.insert(tid.clone(), v);
        x.conflicts += conf;
        x.filled += fill;
    }
    if qbad {
        x.qbad += 1;
    }
    x.tfix += tfix;
    if let Some(px) = x.pafx.as_mut().filter(|_| !qbad) {
        let mut c = String::new();
        cig(&xc, comp, &mut c);
        writeln!(
            px,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t255\tcg:Z:{}",
            f[4],
            qlen,
            qs - 1,
            qe,
            if comp { '-' } else { '+' },
            tid,
            tlen,
            ts - 1,
            te,
            nm,
            al,
            c
        )
        .unwrap();
    }
    let (lead, trail) = if comp {
        (tlen - te, ts - 1)
    } else {
        (ts - 1, tlen - te)
    };
    let mut c = String::new();
    if lead > 0 {
        c.push_str(&format!("{}H", lead));
    }
    cig(&samc, false, &mut c);
    if trail > 0 {
        c.push_str(&format!("{}H", trail));
    }
    writeln!(
        x.sam,
        "{}\t{}\t{}\t{}\t255\t{}\t*\t0\t0\t*\t*\t{}\tmx:Z:{}",
        tid,
        if comp { 16 } else { 0 },
        f[4],
        qs,
        c,
        astag,
        matrix
    )
    .unwrap();
    if x.seen.insert(f[4].clone()) {
        x.sq.push((f[4].clone(), qlen));
    }
}

fn caf_encode(q: &[u8], t: &[u8], out: &mut Vec<u8>) {
    let n = q.len().min(t.len());
    let mut i = 0;
    while i < n {
        let (a, b) = (q[i], t[i]);
        if a != b'-' && b != b'-' {
            out.push(a);
            if !a.eq_ignore_ascii_case(&b) {
                out.push(b'/');
                out.push(b);
            }
            i += 1;
        } else if a == b'-' && b != b'-' {
            let mut j = i;
            while j < n && q[j] == b'-' && t[j] != b'-' {
                j += 1;
            }
            out.push(b'+');
            out.extend_from_slice(&t[i..j]);
            out.push(b'+');
            i = j;
        } else if b == b'-' && a != b'-' {
            let mut j = i;
            while j < n && q[j] != b'-' && t[j] == b'-' {
                j += 1;
            }
            out.push(b'-');
            out.extend_from_slice(&q[i..j]);
            out.push(b'-');
            i = j;
        } else {
            i += 1;
        }
    }
}

struct Pending {
    f: Vec<String>,
    q: String,
    t: String,
    matrix: Option<String>,
    next_is_query: bool,
}

fn flush(
    p: Option<Pending>,
    w: &mut Writer<std::io::BufWriter<std::fs::File>>,
    ok: &mut u64,
    bad: &mut u64,
    caf: &mut Caf,
    ex: &mut Option<Extra>,
) {
    let Some(p) = p else { return };
    let f = &p.f;
    let comp = f[8] == "C";
    let r = (|| -> Option<Record> {
        let qs: u64 = f[5].parse().ok()?;
        let qe: u64 = f[6].parse().ok()?;
        let (tid, a, b) = if comp {
            (
                &f[9],
                f[11].parse::<u64>().ok()?,
                f[12].parse::<u64>().ok()?,
            )
        } else {
            (&f[8], f[9].parse::<u64>().ok()?, f[10].parse::<u64>().ok()?)
        };
        let (ts, te) = (a.min(b), a.max(b));
        let mut r = Record::from_aligned(&f[4], tid, qs, qe, ts, te, comp, &p.q, &p.t).ok()?;
        r.score = f[0].parse::<f32>().ok();
        r.scoring_system = p.matrix.clone();
        Some(r)
    })();
    match r {
        Some(r) => match w.write_record(&r) {
            Ok(()) => {
                *ok += 1;
                if let Some(x) = ex.as_mut() {
                    extra_emit(
                        x,
                        f,
                        comp,
                        p.q.as_bytes(),
                        p.t.as_bytes(),
                        p.matrix.as_deref().unwrap_or(""),
                    );
                }
                if let Some(c) = caf.as_mut() {
                    let par = |x: &str| x.trim_matches(|ch| ch == '(' || ch == ')').to_string();
                    let (tid, ss, se, srem) = if comp {
                        (&f[9], &f[12], &f[11], par(&f[10]))
                    } else {
                        (&f[8], &f[9], &f[10], par(&f[11]))
                    };
                    let (name, class) = tid.split_once('#').unwrap_or((tid.as_str(), ""));
                    let mut enc = Vec::with_capacity(p.q.len() + 64);
                    caf_encode(p.q.as_bytes(), p.t.as_bytes(), &mut enc);
                    let sc: f64 = f[0].parse().unwrap_or(0.0);
                    write!(
                        c,
                        "{:.2},{},{},{},{},{},{},{},{},{},{},{},{},{},,{},",
                        sc,
                        f[1],
                        f[2],
                        f[3],
                        f[4],
                        f[5],
                        f[6],
                        par(&f[7]),
                        name,
                        class,
                        ss,
                        se,
                        srem,
                        if comp { 1 } else { 0 },
                        f[f.len() - 1]
                    )
                    .unwrap();
                    c.write_all(&enc).unwrap();
                    writeln!(c, ",{},,,", p.matrix.as_deref().unwrap_or("")).unwrap();
                }
            }
            Err(e) => {
                *bad += 1;
                if *bad <= 10 {
                    eprintln!("write error: {e}: {}", f.join(" "));
                }
            }
        },
        None => {
            *bad += 1;
            if *bad <= 10 {
                eprintln!("parse error: {}", f.join(" "));
            }
        }
    }
}

fn usage() -> ! {
    eprintln!("usage: align2bpaf <in.align> <out.bpaf> [--caf F] [--paf F] [--sam F] [--fastga-paf F --fastga-lib F]");
    std::process::exit(2);
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut pos: Vec<String> = Vec::new();
    let (mut caf_path, mut paf_path, mut sam_path, mut pafx_path, mut lib_path) =
        (None, None, None, None, None);
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let slot = match a.as_str() {
            "--caf" => &mut caf_path,
            "--paf" => &mut paf_path,
            "--sam" => &mut sam_path,
            "--fastga-paf" => &mut pafx_path,
            "--fastga-lib" => &mut lib_path,
            s if s.starts_with("--") => usage(),
            _ => {
                pos.push(a);
                continue;
            }
        };
        *slot = Some(args.next().unwrap_or_else(|| usage()));
    }
    if pos.len() != 2 || pafx_path.is_some() != lib_path.is_some() {
        usage();
    }
    let bw =
        |p: &String| std::io::BufWriter::with_capacity(1 << 22, std::fs::File::create(p).unwrap());
    let sink = |p: &Option<String>| bw(&p.clone().unwrap_or_else(|| "/dev/null".to_string()));
    let rdr = BufReader::with_capacity(1 << 24, std::fs::File::open(&pos[0])?);
    let mut w = Writer::new(std::io::BufWriter::with_capacity(
        1 << 22,
        std::fs::File::create(&pos[1])?,
    ))?;
    let (mut ok, mut bad) = (0u64, 0u64);
    let mut caf: Caf = caf_path.as_ref().map(bw);
    let mut ex: Option<Extra> = if paf_path.is_some() || sam_path.is_some() || pafx_path.is_some() {
        Some(Extra {
            paf: sink(&paf_path),
            sam: sink(&sam_path),
            sq: Vec::new(),
            seen: Default::default(),
            pafx: pafx_path.as_ref().map(bw),
            lib: Default::default(),
            liborder: Vec::new(),
            conflicts: 0,
            filled: 0,
            qbad: 0,
            tfix: 0,
        })
    } else {
        None
    };
    let mut cur: Option<Pending> = None;
    for line in rdr.lines() {
        let line = line?;
        if line.is_empty() {
            continue;
        }
        let first = line.as_bytes()[0];
        if first.is_ascii_digit() {
            let f: Vec<String> = line.split_ascii_whitespace().map(String::from).collect();
            if f.len() >= 12 && f[1].parse::<f64>().is_ok() {
                flush(cur.take(), &mut w, &mut ok, &mut bad, &mut caf, &mut ex);
                cur = Some(Pending {
                    f,
                    q: String::new(),
                    t: String::new(),
                    matrix: None,
                    next_is_query: true,
                });
                continue;
            }
        }
        let Some(p) = cur.as_mut() else { continue };
        if let Some(m) = line.strip_prefix("Matrix = ") {
            p.matrix = Some(m.trim().to_string());
            continue;
        }
        if first != b' ' && first != b'C' {
            continue;
        }
        let toks: Vec<&str> = line.split_ascii_whitespace().collect();
        let n = toks.len();
        if (n == 4 || (n == 5 && toks[0] == "C"))
            && toks[n - 1].parse::<u64>().is_ok()
            && toks[n - 3].parse::<u64>().is_ok()
        {
            if p.next_is_query {
                p.q.push_str(toks[n - 2]);
            } else {
                p.t.push_str(toks[n - 2]);
            }
            p.next_is_query = !p.next_is_query;
        }
    }
    flush(cur.take(), &mut w, &mut ok, &mut bad, &mut caf, &mut ex);
    w.finish()?;
    if let Some(mut c) = caf {
        c.flush()?;
    }
    if let Some(mut x) = ex {
        x.paf.flush()?;
        x.sam.flush()?;
        let mut h = bw(&sam_path
            .as_ref()
            .map(|p| format!("{p}.header"))
            .unwrap_or_else(|| "/dev/null".to_string()));
        writeln!(h, "@HD\tVN:1.6\tSO:unknown")?;
        for (n, l) in &x.sq {
            writeln!(h, "@SQ\tSN:{}\tLN:{}", n, l)?;
        }
        h.flush()?;
        if let Some(mut px) = x.pafx.take() {
            px.flush()?;
            let lp = lib_path.as_ref().unwrap();
            let mut fa = bw(lp);
            let mut ln = bw(&format!("{lp}.len"));
            let mut tot = 0u64;
            for n in &x.liborder {
                let v = &x.lib[n];
                tot += v.len() as u64;
                writeln!(ln, "{}\t{}", n, v.len())?;
                writeln!(fa, ">{}", n)?;
                let s: Vec<u8> = v.iter().map(|&b| if b == 0 { b'A' } else { b }).collect();
                for ch in s.chunks(80) {
                    fa.write_all(ch)?;
                    fa.write_all(b"\n")?;
                }
            }
            fa.flush()?;
            ln.flush()?;
            eprintln!("lib families {} bases {} filled {} conflicts {}; records dropped for non-ACGT query letters {}; non-ACGT target letters set to A {}", x.liborder.len(), tot, x.filled, x.conflicts, x.qbad, x.tfix);
        }
    }
    eprintln!("records written: {ok}  failed: {bad}");
    Ok(())
}
