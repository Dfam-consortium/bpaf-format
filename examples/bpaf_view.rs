//! Print the alignments in a BPAF file as text.
//!
//!     cargo run --release --example bpaf_view -- [options] <file.bpaf>
//!
//! Options:
//!
//!     -q, --query <fasta>    query sequences (for example the genome)
//!     -t, --target <fasta>   target sequences (for example the repeat library)
//!     -o, --output <file>    write here instead of standard output
//!     -n, --limit <N>        stop after N records
//!     -w, --width <W>        alignment columns per line (default 60)
//!         --tsv              one tab-separated line per record, every field
//!         --no-rows          do not rebuild the aligned rows
//!
//! Each record is printed with all of its fields. The two aligned rows are
//! printed as well when the letters of both sequences can be found: in the
//! file's own sequence tables (`EXT_SEQUENCES`) first, then in the FASTA files
//! given here. A FASTA file is read whole into memory. Sequence names are
//! matched on the text up to the first white space of the FASTA header line.
//!
//! In the default layout the line between the rows marks each column that is
//! not a match, as RepeatMasker does: `i` transition, `v` transversion, `-`
//! gap, `?` a column with an ambiguity code. Target positions run downward
//! for a record on the minus strand. For a circular target (a tandem repeat
//! unit) the positions are the stored, unwrapped ones.
//!
//! The exit status is 1 if the rows of any record could not be rebuilt from
//! sequences that were supplied.

use std::collections::HashMap;
use std::io::{self, BufWriter, Write};

use bpaf_format::{complement, Error, Reader, Record, Reference, Result, SequenceSource, Strand};

/// A FASTA file held in memory.
struct Fasta(HashMap<String, Vec<u8>>);

impl Fasta {
    fn load(path: &str) -> io::Result<Fasta> {
        let text = std::fs::read(path)?;
        let mut seqs = HashMap::new();
        let mut name: Option<String> = None;
        let mut seq = Vec::new();
        for line in text.split(|&b| b == b'\n') {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            if let Some(header) = line.strip_prefix(b">") {
                if let Some(n) = name.take() {
                    seqs.insert(n, std::mem::take(&mut seq));
                }
                let header = String::from_utf8_lossy(header);
                name = Some(header.split_whitespace().next().unwrap_or("").to_string());
            } else if name.is_some() && line.first() != Some(&b';') {
                seq.extend(line.iter().copied().filter(|b| !b.is_ascii_whitespace()));
            }
        }
        if let Some(n) = name {
            seqs.insert(n, seq);
        }
        Ok(Fasta(seqs))
    }
}

impl SequenceSource for Fasta {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let seq = self
            .0
            .get(id)
            .ok_or_else(|| Error::SpanMismatch(format!("no sequence named {id}")))?;
        if start == 0 || end < start || end > seq.len() as u64 {
            return Err(Error::SpanMismatch(format!(
                "{id}:{start}-{end} is outside the sequence (length {})",
                seq.len()
            )));
        }
        let sub = &seq[start as usize - 1..end as usize];
        let bytes: Vec<u8> = match strand {
            Strand::Plus => sub.to_vec(),
            Strand::Minus => sub.iter().rev().map(|&b| complement(b)).collect(),
        };
        String::from_utf8(bytes)
            .map_err(|_| Error::SpanMismatch(format!("{id} holds bytes that are not ASCII")))
    }

    fn sequence_len(&self, id: &str) -> Result<Option<u64>> {
        Ok(self.0.get(id).map(|s| s.len() as u64))
    }
}

/// A source with no sequences, used when no FASTA file was given.
struct Nothing;

impl SequenceSource for Nothing {
    fn get(&self, id: &str, _: u64, _: u64, _: Strand) -> Result<String> {
        Err(Error::SpanMismatch(format!("no sequence named {id}")))
    }
}

struct Options {
    path: String,
    query: Option<String>,
    target: Option<String>,
    output: Option<String>,
    limit: Option<u64>,
    width: usize,
    tsv: bool,
    rows: bool,
}

const USAGE: &str = "usage: bpaf_view [-q query.fa] [-t target.fa] [-o out.txt] [-n N] [-w W] \
                     [--tsv] [--no-rows] <file.bpaf>";

fn parse_args() -> std::result::Result<Options, String> {
    let mut o = Options {
        path: String::new(),
        query: None,
        target: None,
        output: None,
        limit: None,
        width: 60,
        tsv: false,
        rows: true,
    };
    let mut path = None;
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        let mut value = |name: &str| args.next().ok_or(format!("{name} needs a value"));
        match a.as_str() {
            "-q" | "--query" => o.query = Some(value("--query")?),
            "-t" | "--target" => o.target = Some(value("--target")?),
            "-o" | "--output" => o.output = Some(value("--output")?),
            "-n" | "--limit" => {
                o.limit = Some(
                    value("--limit")?
                        .parse()
                        .map_err(|_| "--limit needs a number".to_string())?,
                )
            }
            "-w" | "--width" => {
                o.width = value("--width")?
                    .parse()
                    .ok()
                    .filter(|&w| w > 0)
                    .ok_or("--width needs a number above 0")?
            }
            "--tsv" => o.tsv = true,
            "--no-rows" => o.rows = false,
            "-h" | "--help" => return Err(String::new()),
            s if s.starts_with('-') && s.len() > 1 => return Err(format!("unknown option {s}")),
            _ if path.is_some() => return Err("more than one input file".into()),
            _ => path = Some(a),
        }
    }
    o.path = path.ok_or("no input file")?;
    Ok(o)
}

fn opt<T: ToString>(v: Option<T>) -> String {
    v.map(|x| x.to_string()).unwrap_or_else(|| ".".into())
}

fn cigar_text(r: &Record) -> String {
    r.cigar
        .as_ref()
        .map(|c| c.to_cigar_string(Reference::Query))
        .unwrap_or_else(|| ".".into())
}

/// The mark under one alignment column.
fn column_mark(q: u8, t: u8) -> u8 {
    let (q, t) = (q.to_ascii_uppercase(), t.to_ascii_uppercase());
    let purine = |b| b == b'A' || b == b'G';
    let base = |b| matches!(b, b'A' | b'C' | b'G' | b'T');
    if q == b'-' || t == b'-' {
        b'-'
    } else if !base(q) || !base(t) {
        b'?'
    } else if q == t {
        b' '
    } else if purine(q) == purine(t) {
        b'i'
    } else {
        b'v'
    }
}

fn write_header(out: &mut dyn Write, n: u64, r: &Record) -> io::Result<()> {
    write!(
        out,
        "#{n} {}:{}-{} {}:{}-{} ({})",
        r.query_id,
        r.query_start,
        r.query_end,
        r.target_id,
        r.target_start,
        r.target_end,
        r.target_strand().as_char()
    )?;
    if r.target_circular {
        write!(out, " circular")?;
    }
    if let Some(s) = r.score {
        write!(out, " score={s}")?;
    }
    if let Some(d) = r.div_pm {
        write!(out, " div_pm={d}")?;
    }
    if let Some(e) = r.evalue {
        write!(out, " evalue={e:e}")?;
    }
    if let Some(b) = r.bit_score {
        write!(out, " bits={b}")?;
    }
    if let Some(m) = &r.scoring_system {
        write!(out, " scoring={m}")?;
    }
    writeln!(out)?;
    writeln!(out, "  cigar {}", cigar_text(r))
}

/// Print two aligned rows in blocks of `width` columns with positions.
fn write_rows(
    out: &mut dyn Write,
    r: &Record,
    q_row: &str,
    t_row: &str,
    width: usize,
) -> io::Result<()> {
    let (q_row, t_row) = (q_row.as_bytes(), t_row.as_bytes());
    let name_w = r.query_id.len().max(r.target_id.len()).min(24);
    let pos_w = r.query_end.max(r.target_end).to_string().len();
    let clip = |s: &str| s.chars().take(name_w).collect::<String>();
    let (q_name, t_name) = (clip(&r.query_id), clip(&r.target_id));
    let letters = |row: &[u8]| row.iter().filter(|&&b| b != b'-').count() as u64;

    let mut q_pos = r.query_start;
    // On the minus strand the row starts at the high end of the target span.
    let mut t_pos = if r.orient_c {
        r.target_end
    } else {
        r.target_start
    };
    let mut marks = Vec::with_capacity(width);
    writeln!(out)?;
    for (q, t) in q_row.chunks(width).zip(t_row.chunks(width)) {
        let (qn, tn) = (letters(q), letters(t));
        // A line with no letters of a sequence shows the position it stands at.
        let q_last = q_pos + qn.saturating_sub(1);
        let t_last = if r.orient_c {
            t_pos.saturating_sub(tn.saturating_sub(1))
        } else {
            t_pos + tn.saturating_sub(1)
        };
        marks.clear();
        marks.extend(q.iter().zip(t).map(|(&a, &b)| column_mark(a, b)));
        writeln!(
            out,
            "  {q_name:<name_w$} {q_pos:>pos_w$} {} {q_last}",
            String::from_utf8_lossy(q)
        )?;
        writeln!(
            out,
            "  {:<name_w$} {:>pos_w$} {}",
            "",
            "",
            String::from_utf8_lossy(&marks).trim_end()
        )?;
        writeln!(
            out,
            "  {t_name:<name_w$} {t_pos:>pos_w$} {} {t_last}",
            String::from_utf8_lossy(t)
        )?;
        writeln!(out)?;
        q_pos += qn;
        t_pos = if r.orient_c {
            t_pos.saturating_sub(tn)
        } else {
            t_pos + tn
        };
    }
    Ok(())
}

fn run(o: &Options) -> std::result::Result<bool, Box<dyn std::error::Error>> {
    let reader = Reader::from_path(&o.path)?;
    let load = |p: &Option<String>| -> std::result::Result<Option<Fasta>, String> {
        match p {
            Some(p) => Fasta::load(p).map(Some).map_err(|e| format!("{p}: {e}")),
            None => Ok(None),
        }
    };
    let (q_fasta, t_fasta) = (load(&o.query)?, load(&o.target)?);
    let nothing = Nothing;
    let q_fallback: &dyn SequenceSource = q_fasta.as_ref().map_or(&nothing, |f| f);
    let t_fallback: &dyn SequenceSource = t_fasta.as_ref().map_or(&nothing, |f| f);
    let q_embedded = reader.query_sequences()?;
    let t_embedded = reader.target_sequences()?;
    // Rows are attempted only if each side has some source of letters.
    let have_q = !q_embedded.is_empty() || q_fasta.is_some();
    let have_t = !t_embedded.is_empty() || t_fasta.is_some();
    let rows = o.rows && have_q && have_t;
    let queries = q_embedded.or(q_fallback);
    let targets = t_embedded.or(t_fallback);

    let mut out: Box<dyn Write> = match &o.output {
        Some(p) => Box::new(BufWriter::new(
            std::fs::File::create(p).map_err(|e| format!("{p}: {e}"))?,
        )),
        None => Box::new(BufWriter::new(io::stdout().lock())),
    };

    if o.tsv {
        write!(
            out,
            "query_id\tq_start\tq_end\ttarget_id\tt_start\tt_end\tstrand\tcircular\tscore\t\
             evalue\tdiv_pm\tbit_score\tscoring_system\tcigar"
        )?;
        if rows {
            write!(out, "\tquery_row\ttarget_row")?;
        }
        writeln!(out)?;
    } else {
        writeln!(
            out,
            "# {}: BPAF version {}, extensions {:#04x}, {} records, {} query ids, {} target ids, \
             {} scoring systems",
            o.path,
            reader.version(),
            reader.extensions(),
            reader.count_records()?,
            reader.tables().qids.len(),
            reader.tables().tids.len(),
            reader.tables().mats.len()
        )?;
        if o.rows && !rows {
            writeln!(
                out,
                "# aligned rows not shown: no {} sequences in the file or on the command line",
                match (have_q, have_t) {
                    (false, false) => "query or target",
                    (false, true) => "query",
                    _ => "target",
                }
            )?;
        }
        writeln!(out)?;
    }

    let (mut n, mut failed) = (0u64, 0u64);
    for rec in reader.records() {
        if o.limit.is_some_and(|l| n >= l) {
            break;
        }
        let r = rec?;
        n += 1;
        let rebuilt = rows.then(|| r.reconstruct(&queries, &targets));
        if let Some(Err(e)) = &rebuilt {
            failed += 1;
            if failed <= 10 {
                eprintln!("bpaf_view: record {n}: {e}");
            }
        }
        if o.tsv {
            write!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                r.query_id,
                r.query_start,
                r.query_end,
                r.target_id,
                r.target_start,
                r.target_end,
                r.target_strand().as_char(),
                u8::from(r.target_circular),
                opt(r.score),
                opt(r.evalue.map(|e| format!("{e:e}"))),
                opt(r.div_pm),
                opt(r.bit_score),
                opt(r.scoring_system.as_deref()),
                cigar_text(&r)
            )?;
            match &rebuilt {
                Some(Ok((q, t))) => write!(out, "\t{q}\t{t}")?,
                Some(Err(_)) => write!(out, "\t.\t.")?,
                None => {}
            }
            writeln!(out)?;
        } else {
            write_header(&mut out, n, &r)?;
            match &rebuilt {
                Some(Ok((q, t))) => write_rows(&mut out, &r, q, t, o.width)?,
                Some(Err(e)) => writeln!(out, "  rows not rebuilt: {e}\n")?,
                None => writeln!(out)?,
            }
        }
    }
    out.flush()?;
    if failed > 0 {
        eprintln!("bpaf_view: the rows of {failed} of {n} records could not be rebuilt");
    }
    Ok(failed == 0)
}

fn main() {
    let o = match parse_args() {
        Ok(o) => o,
        Err(msg) => {
            if !msg.is_empty() {
                eprintln!("bpaf_view: {msg}");
            }
            eprintln!("{USAGE}");
            std::process::exit(2);
        }
    };
    match run(&o) {
        Ok(true) => {}
        Ok(false) => std::process::exit(1),
        // A closed pipe (for example `| head`) is not an error worth reporting.
        Err(e)
            if e.downcast_ref::<io::Error>()
                .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe) => {}
        Err(e) => {
            eprintln!("bpaf_view: {e}");
            std::process::exit(1);
        }
    }
}
