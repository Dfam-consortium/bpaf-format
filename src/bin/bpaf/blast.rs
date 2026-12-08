//! NCBI BLAST+ default text output (`-outfmt 0`) from blastn, blastp, blastx
//! and tblastn.
//!
//! The BLAST query becomes the BPAF query and the subject the target.
//! Coordinates are kept in each sequence's own units. For blastx and tblastn
//! the gap list is written in nucleotide equivalents, three per aligned
//! column, and a negative frame sets the record's strand bit.

use bpaf_format::v1::Alphabet;
use bpaf_format::{Cigar, Record};

use crate::hit::{Hit, ParseStats};

#[derive(Clone, Copy, PartialEq)]
enum Program {
    Blastn,
    Blastp,
    Blastx,
    Tblastn,
}

impl Program {
    fn alphabets(self) -> (Alphabet, Alphabet) {
        use Alphabet::{Nucleotide as N, Protein as P};
        match self {
            Program::Blastn => (N, N),
            Program::Blastp => (P, P),
            Program::Blastx => (N, P),
            Program::Tblastn => (P, N),
        }
    }

    fn name(self) -> &'static str {
        match self {
            Program::Blastn => "blastn",
            Program::Blastp => "blastp",
            Program::Blastx => "blastx",
            Program::Tblastn => "tblastn",
        }
    }
}

/// True if `text` begins like BLAST text output.
pub fn looks_like_blast(text: &str) -> bool {
    let first = text.lines().find(|l| !l.trim().is_empty()).unwrap_or("");
    ["BLASTN", "BLASTP", "BLASTX", "TBLASTN", "TBLASTX", "RMBLASTN"]
        .iter()
        .any(|p| first.starts_with(p))
}

#[derive(Default)]
struct Hsp {
    bits: Option<f32>,
    raw: Option<f32>,
    evalue: Option<f64>,
    minus: bool,
    q_row: String,
    t_row: String,
    q_first: Option<u64>,
    q_last: Option<u64>,
    t_first: Option<u64>,
    t_last: Option<u64>,
}

/// The number that follows `key` and an `=` in a ` Score = ...` line.
fn after<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let rest = &line[line.find(key)? + key.len()..];
    let rest = &rest[rest.find('=')? + 1..];
    Some(rest.trim_start().split([',', ' ']).next().unwrap_or(""))
}

/// Add one `Query`/`Sbjct` row line to a row and its coordinate range.
fn row_line(line: &str, row: &mut String, first: &mut Option<u64>, last: &mut Option<u64>) {
    let toks: Vec<&str> = line.split_ascii_whitespace().collect();
    match toks.as_slice() {
        [_, start, letters, end] => {
            if let (Ok(s), Ok(e)) = (start.parse::<u64>(), end.parse::<u64>()) {
                first.get_or_insert(s);
                *last = Some(e);
                row.push_str(letters);
            }
        }
        // A line that holds only gap characters has no coordinates.
        [_, letters] => row.push_str(letters),
        _ => {}
    }
}

struct Context {
    program: Program,
    scoring: String,
    query: Option<(String, Option<u64>)>,
    subject: Option<(String, Option<u64>)>,
}

fn build(h: Hsp, cx: &Context) -> Result<Hit, String> {
    let (qid, q_len) = cx.query.clone().ok_or("alignment before any Query= line")?;
    let (tid, t_len) = cx.subject.clone().ok_or("alignment before any subject line")?;
    let ends = |a: Option<u64>, b: Option<u64>| a.zip(b).ok_or("alignment rows without coordinates");
    let (q1, q2) = ends(h.q_first, h.q_last)?;
    let (t1, t2) = ends(h.t_first, h.t_last)?;
    let mut cigar = Cigar::from_aligned(&h.q_row, &h.t_row).map_err(|e| e.to_string())?;
    let (q_alphabet, t_alphabet) = cx.program.alphabets();
    let translated = q_alphabet != t_alphabet;
    if translated {
        // One aligned column is a codon against a residue.
        cigar.match0 *= 3;
        for p in &mut cigar.pairs {
            p.indel *= 3;
            p.match_after *= 3;
        }
    }
    // Which side's coordinates run backwards depends on the program.
    let q_reversed = q1 > q2;
    let t_reversed = t1 > t2;
    let orient_c = match cx.program {
        Program::Blastp => false,
        Program::Blastx => q_reversed,
        Program::Blastn | Program::Tblastn => t_reversed,
    };
    if h.minus != orient_c || (q_reversed && cx.program != Program::Blastx) {
        return Err(format!(
            "{qid} / {tid}: strand or frame line disagrees with the coordinates"
        ));
    }
    let mut rec = Record::new(
        qid.as_str(),
        tid.as_str(),
        q1.min(q2),
        q1.max(q2),
        t1.min(t2),
        t1.max(t2),
        orient_c,
        cigar,
    );
    rec.score = h.raw;
    rec.bit_score = h.bits;
    rec.evalue = h.evalue;
    rec.scoring_system = Some(cx.scoring.clone());
    Ok(Hit {
        rec,
        q_row: h.q_row,
        t_row: h.t_row,
        q_alphabet,
        t_alphabet,
        q_len,
        t_len,
    })
}

pub fn parse(
    text: &str,
    emit: &mut dyn FnMut(Hit) -> Result<(), String>,
) -> Result<ParseStats, String> {
    let first = text.lines().find(|l| !l.trim().is_empty()).unwrap_or("");
    let program = match first.split_whitespace().next().unwrap_or("") {
        "BLASTN" | "RMBLASTN" => Program::Blastn,
        "BLASTP" => Program::Blastp,
        "BLASTX" => Program::Blastx,
        "TBLASTN" => Program::Tblastn,
        "TBLASTX" => {
            return Err("tblastx output is not supported: both sides are translated".into())
        }
        other => return Err(format!("not BLAST text output (starts with {other:?})")),
    };
    // The matrix is named once, at the end of the report.
    let matrix = text
        .lines()
        .find_map(|l| l.strip_prefix("Matrix: "))
        .map(|m| m.trim().to_string());
    let mut cx = Context {
        program,
        scoring: match matrix {
            Some(m) if m.starts_with(program.name()) => m,
            Some(m) => format!("{} {m}", program.name()),
            None => program.name().to_string(),
        },
        query: None,
        subject: None,
    };
    let mut stats = ParseStats::default();
    let mut hsp: Option<Hsp> = None;
    // `Length=` belongs to whichever of query or subject was named last.
    let mut length_is_for_subject = false;
    let mut in_name = false;

    let mut flush = |h: Option<Hsp>, cx: &Context, stats: &mut ParseStats| -> Result<(), String> {
        if let Some(h) = h {
            match build(h, cx) {
                Ok(hit) => {
                    stats.hits += 1;
                    emit(hit)?;
                }
                Err(why) => stats.skip(why),
            }
        }
        Ok(())
    };

    for line in text.lines() {
        if let Some(rest) = line.strip_prefix("Query=") {
            flush(hsp.take(), &cx, &mut stats)?;
            let name = rest.split_whitespace().next().unwrap_or("").to_string();
            cx.query = Some((name, None));
            cx.subject = None;
            length_is_for_subject = false;
            in_name = true;
        } else if let Some(rest) = line.strip_prefix('>') {
            flush(hsp.take(), &cx, &mut stats)?;
            let name = rest.split_whitespace().next().unwrap_or("").to_string();
            cx.subject = Some((name, None));
            length_is_for_subject = true;
            in_name = true;
        } else if let Some(n) = line.strip_prefix("Length=").filter(|_| in_name) {
            let n = n.trim().replace(',', "").parse::<u64>().ok();
            let slot = if length_is_for_subject {
                &mut cx.subject
            } else {
                &mut cx.query
            };
            if let Some(s) = slot {
                s.1 = n;
            }
            in_name = false;
        } else if line.starts_with(" Score =") {
            flush(hsp.take(), &cx, &mut stats)?;
            let raw = line
                .find('(')
                .and_then(|i| line[i + 1..].split(')').next())
                .and_then(|s| s.trim().parse().ok());
            let evalue = line.find("Expect").and_then(|i| after(&line[i..], "Expect")).and_then(|e| {
                // Old reports write "e-100" for "1e-100".
                let e = if e.starts_with('e') { format!("1{e}") } else { e.to_string() };
                e.parse().ok()
            });
            hsp = Some(Hsp {
                bits: after(line, "Score").and_then(|s| s.parse().ok()),
                raw,
                evalue,
                ..Hsp::default()
            });
        } else if let Some(h) = hsp.as_mut() {
            if let Some(s) = line.strip_prefix(" Strand=") {
                h.minus = s.trim() == "Plus/Minus";
                if s.trim().starts_with("Minus") {
                    h.q_first = None;
                    stats.skip("query on the minus strand is not supported".into());
                    hsp = None;
                }
            } else if line.starts_with(" Frame =") {
                h.minus = after(line, "Frame").is_some_and(|f| f.starts_with('-'));
            } else if line.starts_with("Query ") {
                row_line(line, &mut h.q_row, &mut h.q_first, &mut h.q_last);
            } else if line.starts_with("Sbjct ") {
                row_line(line, &mut h.t_row, &mut h.t_first, &mut h.t_last);
            } else if line.starts_with("Lambda") {
                flush(hsp.take(), &cx, &mut stats)?;
            }
        }
    }
    flush(hsp.take(), &cx, &mut stats)?;
    Ok(stats)
}
