//! RepeatMasker `.align` files (cross_match style).

use std::io::BufRead;

use bpaf_format::v1::Alphabet;
use bpaf_format::Record;

use crate::hit::{Hit, ParseStats};

struct Pending {
    f: Vec<String>,
    q: String,
    t: String,
    matrix: Option<String>,
    next_is_query: bool,
}

fn paren(s: &str) -> Option<u64> {
    s.trim_matches(|c| c == '(' || c == ')').parse().ok()
}

fn build(p: Pending) -> Result<Hit, String> {
    let f = &p.f;
    let bad = || format!("unreadable header: {}", f.join(" "));
    let comp = f[8] == "C";
    if comp && f.len() < 13 {
        return Err(bad());
    }
    let qs: u64 = f[5].parse().map_err(|_| bad())?;
    let qe: u64 = f[6].parse().map_err(|_| bad())?;
    let q_len = paren(&f[7]).map(|rest| qe + rest);
    // Forward:    name start end (left)
    // Complement: C name (left) end start
    let (tid, a, b, left) = if comp {
        (&f[9], &f[11], &f[12], &f[10])
    } else {
        (&f[8], &f[9], &f[10], &f[11])
    };
    let a: u64 = a.parse().map_err(|_| bad())?;
    let b: u64 = b.parse().map_err(|_| bad())?;
    let (ts, te) = (a.min(b), a.max(b));
    // A simple repeat is aligned to a consensus built to fit each alignment,
    // so its "length" differs from one alignment to the next and is not kept.
    let t_len = paren(left)
        .map(|rest| te + rest)
        .filter(|_| !tid.ends_with("#Simple_repeat"));
    let mut rec = Record::from_aligned(&f[4], tid, qs, qe, ts, te, comp, &p.q, &p.t)
        .map_err(|e| e.to_string())?;
    rec.validate_spans()
        .map_err(|e| format!("{e} (header: {})", f[..7].join(" ")))?;
    rec.score = f[0].parse().ok();
    rec.scoring_system = p.matrix;
    Ok(Hit {
        rec,
        q_row: p.q,
        t_row: p.t,
        q_alphabet: Alphabet::Nucleotide,
        t_alphabet: Alphabet::Nucleotide,
        q_len,
        t_len,
    })
}

pub fn parse<R: BufRead>(
    input: R,
    emit: &mut dyn FnMut(Hit) -> Result<(), String>,
) -> Result<ParseStats, String> {
    let mut stats = ParseStats::default();
    let mut cur: Option<Pending> = None;
    let mut flush = |p: Option<Pending>, stats: &mut ParseStats| -> Result<(), String> {
        if let Some(p) = p {
            match build(p) {
                Ok(h) => {
                    stats.hits += 1;
                    emit(h)?;
                }
                Err(why) => stats.skip(why),
            }
        }
        Ok(())
    };
    for line in input.lines() {
        let line = line.map_err(|e| e.to_string())?;
        if line.is_empty() {
            continue;
        }
        let first = line.as_bytes()[0];
        if first.is_ascii_digit() {
            let f: Vec<String> = line.split_ascii_whitespace().map(String::from).collect();
            if f.len() >= 12 && f[1].parse::<f64>().is_ok() {
                flush(cur.take(), &mut stats)?;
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
        // A row line is "[C] name position letters position".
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
    flush(cur.take(), &mut stats)?;
    Ok(stats)
}
