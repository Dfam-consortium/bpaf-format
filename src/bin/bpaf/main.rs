//! `bpaf`: build and read experimental BPAF version 1 files.
//!
//!     bpaf convert [options] <input> <output.bpaf>
//!     bpaf view    [options] <file.bpaf>
//!     bpaf info    [--sequences] <file.bpaf>
//!     bpaf verify  [-q fasta] [-t fasta] <file.bpaf>
//!
//! `convert` reads a RepeatMasker `.align` file, NCBI BLAST+ default text
//! output (blastn, blastp, blastx, tblastn) or a BPAF version 0 file. The
//! input format is detected from the file's first bytes. Run a command with
//! `--help` for its options.

mod align;
mod blast;
mod fasta;
mod harvest;
mod hit;

use std::collections::BTreeMap;
use std::io::{self, BufReader, BufWriter, Read, Write};
use std::process::exit;

use bpaf_format::translate::{reconstruct_translated, PairKind, RowUnit};
use bpaf_format::v1::{self, Alphabet, Compression, Options};
use bpaf_format::{hex, sequence_md5, Error, Record, Reference, SequenceSource, Strand};

use fasta::{Fasta, Nothing};
use hit::{Hit, ParseStats};

type AnyResult<T> = Result<T, Box<dyn std::error::Error>>;

const USAGE: &str = "\
usage: bpaf <command> [options]

  convert [options] <input> <output.bpaf>   write a BPAF version 1 file
      input: RepeatMasker .align, BLAST+ text (blastn, blastp, blastx, tblastn),
             or BPAF version 0; detected from the file
      --from align|blast|bpaf   say what the input is instead of detecting it
      --zstd <level>            compress blocks with zstd at this level (default 3)
      --no-compress             store blocks as they are
      --block <records>         records per block (default 4096)
      --no-delta                never store leading fields as differences
      --sort query|target       write the records in order of that side's sequence and
                                start: smaller files, and regions can be looked up
                                (holds all records in memory)
      -q, --query <fasta>       query sequences: record length and MD5, check rows
      -t, --target <fasta>      target sequences, likewise
      --embed query|target|both store the letters of those sequences in the file
      --embed-rows query|target|both
                                without a FASTA file: store the stretches of those
                                sequences that the alignment rows show
      --no-check                do not rebuild rows to compare with the input
      --no-letters              BPAF input: leave out the sequences it stores

  view [options] <file.bpaf>                print records as text
      -q, --query <fasta>, -t, --target <fasta>   letters the file does not store
      -n, --limit <N>           stop after N records
      --record <N>              print only record N (from 0), reading one block
      --region <name:start-end> print records overlapping this span of a sequence on
                                the side the file is sorted by
      -w, --width <W>           columns per line (default 60)
      --tsv                     one tab-separated line per record
      -o, --output <file>       write here instead of standard output

  info [--sequences] <file.bpaf>            sizes, blocks, sequence table, metadata

  verify [-q fasta] [-t fasta] <file.bpaf>  compare lengths and MD5s with FASTA files
";

/// Command-line arguments: options with values, bare flags, and the rest.
struct Args {
    values: BTreeMap<&'static str, String>,
    flags: Vec<&'static str>,
    rest: Vec<String>,
}

fn parse_args(
    args: &[String],
    with_value: &[(&'static str, &'static str)],
    bare: &[&'static str],
) -> Result<Args, String> {
    let mut out = Args {
        values: BTreeMap::new(),
        flags: Vec::new(),
        rest: Vec::new(),
    };
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if let Some(&(_, long)) = with_value.iter().find(|(s, l)| a == s || a == l) {
            let v = it.next().ok_or(format!("{long} needs a value"))?;
            out.values.insert(long, v.clone());
        } else if let Some(&f) = bare.iter().find(|f| a == *f) {
            out.flags.push(f);
        } else if a.starts_with('-') && a.len() > 1 {
            return Err(format!("unknown option {a}"));
        } else {
            out.rest.push(a.clone());
        }
    }
    Ok(out)
}

impl Args {
    fn get(&self, key: &str) -> Option<&str> {
        self.values.get(key).map(String::as_str)
    }

    fn has(&self, flag: &str) -> bool {
        self.flags.contains(&flag)
    }

    fn number<T: std::str::FromStr>(&self, key: &str) -> Result<Option<T>, String> {
        match self.get(key) {
            None => Ok(None),
            Some(v) => v
                .parse()
                .map(Some)
                .map_err(|_| format!("{key} needs a number, not {v:?}")),
        }
    }

    fn fasta(&self, key: &str) -> Result<Option<Fasta>, String> {
        match self.get(key) {
            None => Ok(None),
            Some(p) => Fasta::load(p).map(Some).map_err(|e| format!("{p}: {e}")),
        }
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let run = match args.first().map(String::as_str) {
        Some("convert") => convert(&args[1..]),
        Some("view") => view(&args[1..]),
        Some("info") => info(&args[1..]),
        Some("verify") => verify(&args[1..]),
        Some("-h") | Some("--help") | Some("help") => {
            print!("{USAGE}");
            return;
        }
        _ => {
            eprint!("{USAGE}");
            exit(2);
        }
    };
    match run {
        Ok(true) => {}
        Ok(false) => exit(1),
        Err(e)
            if e.downcast_ref::<io::Error>()
                .is_some_and(|e| e.kind() == io::ErrorKind::BrokenPipe) => {}
        Err(e) => {
            eprintln!("bpaf: {e}");
            exit(1);
        }
    }
}

// ---------------------------------------------------------------- convert

/// Remove columns that are a gap in both rows, and ignore letter case.
fn normal_rows(q: &str, t: &str) -> (Vec<u8>, Vec<u8>) {
    q.bytes()
        .zip(t.bytes())
        .filter(|&(a, b)| !(a == b'-' && b == b'-'))
        .map(|(a, b)| (a.to_ascii_uppercase(), b.to_ascii_uppercase()))
        .unzip()
}

#[derive(Default)]
struct Check {
    same: u64,
    different: u64,
    /// Rows that differ only where the input shows a masked query letter (N or X).
    masked: u64,
    no_sequence: u64,
    messages: Vec<String>,
}

/// Rebuild the rows of `hit` from the FASTA files and compare with the input.
fn check_hit(hit: &Hit, q: &dyn SequenceSource, t: &dyn SequenceSource, check: &mut Check) {
    let kind = v1::pair_kind(hit.q_alphabet, hit.t_alphabet);
    let rebuilt = match kind {
        PairKind::Same => hit.rec.reconstruct(q, t),
        _ => reconstruct_translated(&hit.rec, kind, q, t).and_then(|(a, b, unit)| {
            if unit == RowUnit::Residue {
                Ok((a, b))
            } else {
                Err(Error::InvalidRecord("frameshift in a BLAST alignment".into()))
            }
        }),
    };
    let r = &hit.rec;
    let place = || {
        format!(
            "{}:{}-{} / {}:{}-{}",
            r.query_id, r.query_start, r.query_end, r.target_id, r.target_start, r.target_end
        )
    };
    match rebuilt {
        Err(Error::SequenceNotStored { .. }) => check.no_sequence += 1,
        Err(e) => {
            check.different += 1;
            if check.messages.len() < 10 {
                check.messages.push(format!("{}: {e}", place()));
            }
        }
        Ok((a, b)) => {
            let want = normal_rows(&hit.q_row, &hit.t_row);
            if (a.to_ascii_uppercase().into_bytes(), b.to_ascii_uppercase().into_bytes()) == want {
                check.same += 1;
            } else if b.as_bytes().eq_ignore_ascii_case(&want.1)
                && a.len() == want.0.len()
                && a.bytes().zip(&want.0).all(|(x, &y)| x.eq_ignore_ascii_case(&y) || y == b'N' || y == b'X')
            {
                check.masked += 1;
            } else {
                check.different += 1;
                if check.messages.len() < 10 {
                    check.messages.push(format!("{}: rebuilt rows differ from the input", place()));
                }
            }
        }
    }
}

fn convert(args: &[String]) -> AnyResult<bool> {
    let a = parse_args(
        args,
        &[
            ("--from", "--from"),
            ("--zstd", "--zstd"),
            ("--block", "--block"),
            ("-q", "--query"),
            ("-t", "--target"),
            ("--embed", "--embed"),
            ("--embed-rows", "--embed-rows"),
            ("--sort", "--sort"),
        ],
        &["--no-compress", "--no-check", "--no-delta", "--no-letters"],
    )?;
    let [input, output] = a.rest.as_slice() else {
        return Err("convert needs an input file and an output file".into());
    };
    let mut options = Options::default();
    if let Some(level) = a.number::<i32>("--zstd")? {
        options.compression = Compression::Zstd(level);
    }
    if a.has("--no-compress") {
        options.compression = Compression::None;
    }
    options.delta = !a.has("--no-delta");
    if let Some(n) = a.number::<u32>("--block")? {
        options.block_records = n;
    }
    let sides = |key: &str| match a.get(key) {
        None => Ok([false, false]),
        Some("query") => Ok([true, false]),
        Some("target") => Ok([false, true]),
        Some("both") => Ok([true, true]),
        Some(other) => Err(format!("{key} takes query, target or both, not {other}")),
    };
    let [embed_q, embed_t] = sides("--embed")?;
    let from_rows = sides("--embed-rows")?;
    if (embed_q && from_rows[0]) || (embed_t && from_rows[1]) {
        return Err("--embed and --embed-rows were both given for the same sequences".into());
    }
    let (q_fasta, t_fasta) = (a.fasta("--query")?, a.fasta("--target")?);
    if (embed_q && q_fasta.is_none()) || (embed_t && t_fasta.is_none()) {
        return Err("--embed needs the FASTA file of the sequences to store".into());
    }

    // What is the input?
    let mut head = [0u8; 4096];
    let n = std::fs::File::open(input)
        .and_then(|mut f| f.read(&mut head))
        .map_err(|e| format!("{input}: {e}"))?;
    let head = &head[..n];
    let format = match a.get("--from") {
        Some(f @ ("align" | "blast" | "bpaf")) => f,
        Some(other) => return Err(format!("--from takes align, blast or bpaf, not {other}").into()),
        None if head.starts_with(bpaf_format::MAGIC) => "bpaf",
        None if blast::looks_like_blast(&String::from_utf8_lossy(head)) => "blast",
        None => "align",
    };

    let mut w = v1::Writer::new(
        BufWriter::with_capacity(1 << 22, std::fs::File::create(output)?),
        options,
    )?;
    w.set_meta(v1::meta_key::PROGRAM, concat!("bpaf convert ", env!("CARGO_PKG_VERSION")));
    w.set_meta("source_format", format);
    if let Some(name) = std::path::Path::new(input).file_name() {
        w.set_meta("source_file", &name.to_string_lossy());
    }

    let nothing = Nothing;
    let q_src: &dyn SequenceSource = q_fasta.as_ref().map_or(&nothing, |f| f);
    let t_src: &dyn SequenceSource = t_fasta.as_ref().map_or(&nothing, |f| f);
    let do_check = !a.has("--no-check") && q_fasta.is_some() && t_fasta.is_some();
    let mut check = Check::default();
    let mut used: [BTreeMap<String, Alphabet>; 2] = [BTreeMap::new(), BTreeMap::new()];
    let (mut written, mut failed) = (0u64, 0u64);
    let mut stated: [BTreeMap<String, (u64, bool)>; 2] = [BTreeMap::new(), BTreeMap::new()];
    let mut fail_messages: Vec<String> = Vec::new();
    let mut harvest = [harvest::Harvest::default(), harvest::Harvest::default()];
    // With --sort, records wait here with their sequence's place in the table.
    let sort_side = match a.get("--sort") {
        None => None,
        Some("query") => Some(0),
        Some("target") => Some(1),
        Some(other) => return Err(format!("--sort takes query or target, not {other}").into()),
    };
    let mut pending: Vec<(u32, Record)> = Vec::new();
    let mut place: std::collections::HashMap<String, u32> = std::collections::HashMap::new();
    if format == "bpaf" && from_rows != [false, false] {
        return Err("--embed-rows needs input that shows aligned rows".into());
    }

    let stats: ParseStats = if format == "bpaf" {
        let r = bpaf_format::Reader::from_path(input)?;
        // A version 0 file may carry nucleotide sequences; keep them.
        let (qs, ts) = (r.query_sequences()?, r.target_sequences()?);
        let keep = !a.has("--no-letters");
        for id in &r.tables().qids {
            // Version 0 holds nucleotide alignments only.
            w.describe_query(id, Alphabet::Nucleotide, None)?;
            used[0].insert(id.clone(), Alphabet::Nucleotide);
            if let Some(e) = qs.entry(id) {
                w.add_query_sequence(id, Alphabet::Nucleotide, &e.decode(), keep)?;
            }
        }
        for id in &r.tables().tids {
            w.describe_target(id, Alphabet::Nucleotide, None)?;
            used[1].insert(id.clone(), Alphabet::Nucleotide);
            if let Some(e) = ts.entry(id) {
                w.add_target_sequence(id, Alphabet::Nucleotide, &e.decode(), keep)?;
            }
        }
        let mut stats = ParseStats::default();
        if let Some(side) = sort_side {
            let ids = if side == 0 { &r.tables().qids } else { &r.tables().tids };
            place.extend(ids.iter().enumerate().map(|(i, id)| (id.clone(), i as u32)));
        }
        for rec in r.records() {
            let rec = rec?;
            stats.hits += 1;
            match sort_side {
                None => {
                    w.write_record(&rec)?;
                    written += 1;
                }
                Some(side) => {
                    let id = if side == 0 { &rec.query_id } else { &rec.target_id };
                    pending.push((place[id], rec));
                }
            }
        }
        stats
    } else {
        let mut emit = |hit: Hit| -> Result<(), String> {
            let r = &hit.rec;
            let described = w
                .describe_query(&r.query_id, hit.q_alphabet, None)
                .and_then(|()| w.describe_target(&r.target_id, hit.t_alphabet, None));
            let outcome = match (described, sort_side) {
                (Ok(()), None) => w.write_record(r),
                (Ok(()), Some(side)) => {
                    let id = if side == 0 { &r.query_id } else { &r.target_id };
                    let next = place.len() as u32;
                    let at = *place.entry(id.clone()).or_insert(next);
                    pending.push((at, r.clone()));
                    Ok(())
                }
                (Err(e), _) => Err(e),
            };
            // Lengths stated by the source are collected and written at the
            // end, and only for sequences the source is consistent about.
            for (which, name, len) in [(0, &r.query_id, hit.q_len), (1, &r.target_id, hit.t_len)] {
                if let Some(n) = len {
                    let e = stated[which].entry(name.clone()).or_insert((n, true));
                    e.1 &= e.0 == n;
                }
            }
            match outcome {
                Ok(()) => {
                    written += u64::from(sort_side.is_none());
                    used[0].entry(r.query_id.clone()).or_insert(hit.q_alphabet);
                    used[1].entry(r.target_id.clone()).or_insert(hit.t_alphabet);
                    if do_check {
                        check_hit(&hit, q_src, t_src, &mut check);
                    }
                    for side in 0..2 {
                        if from_rows[side] {
                            harvest[side].add(&hit, side);
                        }
                    }
                }
                Err(e) => {
                    failed += 1;
                    if fail_messages.len() < 10 {
                        fail_messages.push(e.to_string());
                    }
                }
            }
            Ok(())
        };
        if format == "blast" {
            let text = std::fs::read_to_string(input).map_err(|e| format!("{input}: {e}"))?;
            blast::parse(&text, &mut emit)?
        } else {
            let f = std::fs::File::open(input).map_err(|e| format!("{input}: {e}"))?;
            align::parse(BufReader::with_capacity(1 << 24, f), &mut emit)?
        }
    };

    if let Some(side) = sort_side {
        pending.sort_by_key(|(at, r)| (*at, if side == 0 { r.query_start } else { r.target_start }));
        for (_, rec) in pending.drain(..) {
            match w.write_record(&rec) {
                Ok(()) => written += 1,
                Err(e) => {
                    failed += 1;
                    if fail_messages.len() < 10 {
                        fail_messages.push(e.to_string());
                    }
                }
            }
        }
    }

    // Lengths the source stated, unless a FASTA file will supply them.
    let (mut inconsistent, mut contradicted) = (0u64, 0u64);
    for (which, fasta) in [(0, &q_fasta), (1, &t_fasta)] {
        for (name, &(n, consistent)) in &stated[which] {
            let alphabet = used[which].get(name).copied().unwrap_or_default();
            match fasta.as_ref().and_then(|f| f.0.get(name)) {
                Some(letters) => contradicted += u64::from(letters.len() as u64 != n),
                None if !consistent => inconsistent += 1,
                None if which == 0 => w.describe_query(name, alphabet, Some(n))?,
                None => w.describe_target(name, alphabet, Some(n))?,
            }
        }
    }
    // Lengths and digests from the FASTA files, and the letters if asked for.
    let mut described = [0u64; 2];
    for (which, fasta, embed) in [(0, &q_fasta, embed_q), (1, &t_fasta, embed_t)] {
        let Some(fasta) = fasta else { continue };
        for (name, &alphabet) in &used[which] {
            let Some(letters) = fasta.0.get(name) else { continue };
            let added = if which == 0 {
                w.add_query_sequence(name, alphabet, letters, embed)
            } else {
                w.add_target_sequence(name, alphabet, letters, embed)
            };
            added?;
            described[which] += 1;
        }
    }
    // Stretches taken from the rows.
    let mut row_counts = [[0u64; 4]; 2]; // stored, conflicting, refused, letters
    let mut row_unusable = [0u64; 2];
    for (which, h) in harvest.into_iter().enumerate() {
        row_unusable[which] = h.unusable;
        for (name, alphabet, stretches) in h.finish() {
            let stretches = match stretches {
                Ok(s) => s,
                Err(why) => {
                    row_counts[which][1] += 1;
                    if fail_messages.len() < 10 {
                        fail_messages.push(why);
                    }
                    continue;
                }
            };
            let parts: Vec<(u64, &[u8])> = stretches.iter().map(|(at, l)| (*at, l.as_slice())).collect();
            let added = if which == 0 {
                w.add_query_fragments(&name, alphabet, &parts)
            } else {
                w.add_target_fragments(&name, alphabet, &parts)
            };
            match added {
                Ok(()) => {
                    row_counts[which][0] += 1;
                    row_counts[which][3] += parts.iter().map(|p| p.1.len() as u64).sum::<u64>();
                }
                Err(e) => {
                    row_counts[which][2] += 1;
                    if fail_messages.len() < 10 {
                        fail_messages.push(e.to_string());
                    }
                }
            }
        }
    }
    // The sequence files' names (not their paths) and the row check.
    let base = |p: Option<&str>| {
        p.and_then(|p| std::path::Path::new(p).file_name())
            .map(|n| n.to_string_lossy().into_owned())
    };
    if let Some(n) = base(a.get("--query")) {
        w.set_query_file(&n);
    }
    if let Some(n) = base(a.get("--target")) {
        w.set_target_file(&n);
    }
    if do_check {
        w.set_row_check(v1::RowCheck {
            matched: check.same,
            masked: check.masked,
            differed: check.different,
            no_sequence: check.no_sequence,
        });
    }
    w.finish()?;

    let size = std::fs::metadata(output)?.len();
    eprintln!(
        "{format}: {} alignments read, {written} written, {} skipped, {failed} refused; {output} is {size} bytes",
        stats.hits, stats.skipped
    );
    for m in stats.messages.iter().chain(&fail_messages) {
        eprintln!("  {m}");
    }
    if inconsistent > 0 {
        eprintln!(
            "{inconsistent} sequences have no length recorded: the input states more than one"
        );
    }
    if contradicted > 0 {
        eprintln!(
            "{contradicted} sequences have a length in the FASTA file that differs from the \
             input's; the FASTA length was recorded"
        );
    }
    if q_fasta.is_some() || t_fasta.is_some() {
        eprintln!(
            "sequences given a length and MD5 from FASTA: {} of {} queries, {} of {} targets",
            described[0],
            used[0].len(),
            described[1],
            used[1].len()
        );
    }
    for (which, label) in [(0, "queries"), (1, "targets")] {
        if from_rows[which] {
            let [stored, conflicting, refused, letters] = row_counts[which];
            eprintln!(
                "{label} stored from rows: {stored} sequences ({letters} letters), {conflicting} left \
                 out because rows disagree, {refused} refused, {} rows not usable",
                row_unusable[which]
            );
        }
    }
    if do_check {
        eprintln!(
            "rows rebuilt from the FASTA files: {} match the input, {} differ, {} had no sequence",
            check.same, check.different, check.no_sequence
        );
        if check.masked > 0 {
            eprintln!(
                "{} more match except where the input shows N or X for a query base",
                check.masked
            );
        }
        for m in &check.messages {
            eprintln!("  {m}");
        }
    }
    Ok(stats.skipped == 0 && failed == 0 && check.different == 0)
}

// ------------------------------------------------------------------- view

fn opt<T: ToString>(v: Option<T>) -> String {
    v.map(|x| x.to_string()).unwrap_or_else(|| ".".into())
}

fn gap_list_text(r: &Record) -> String {
    r.cigar
        .as_ref()
        .map(|c| c.to_cigar_string(Reference::Query))
        .unwrap_or_else(|| ".".into())
}

fn tags_text(r: &Record) -> String {
    let parts: Vec<String> = r.tags.iter().map(|(k, v)| format!("{k}={v}")).collect();
    parts.join(";")
}

fn mark(q: u8, t: u8, nucleotide: bool) -> u8 {
    let (q, t) = (q.to_ascii_uppercase(), t.to_ascii_uppercase());
    if q == b'-' || t == b'-' {
        return b'-';
    }
    if q == b'.' || t == b'.' || q == t {
        return b' ';
    }
    if !nucleotide {
        return b'x';
    }
    let base = |b| matches!(b, b'A' | b'C' | b'G' | b'T');
    let purine = |b| b == b'A' || b == b'G';
    if !base(q) || !base(t) {
        b'?'
    } else if purine(q) == purine(t) {
        b'i'
    } else {
        b'v'
    }
}

/// How one row is numbered: where it starts, the step per letter, and direction.
struct Numbering {
    at: u64,
    step: u64,
    down: bool,
}

impl Numbering {
    /// The first and last position of `letters` letters, then move past them.
    fn take(&mut self, letters: u64) -> (u64, u64) {
        let span = (letters * self.step).saturating_sub(1);
        let first = self.at;
        let last = if self.down {
            first.saturating_sub(span)
        } else {
            first + span
        };
        let advance = letters * self.step;
        self.at = if self.down {
            self.at.saturating_sub(advance)
        } else {
            self.at + advance
        };
        (first, last)
    }
}

fn write_rows(
    out: &mut dyn Write,
    r: &Record,
    kind: PairKind,
    unit: Option<RowUnit>,
    nucleotide: bool,
    rows: (&str, &str),
    width: usize,
) -> io::Result<()> {
    let (q_row, t_row) = (rows.0.as_bytes(), rows.1.as_bytes());
    // In residue layout the nucleotide side is shown translated: 3 per column.
    let residue = unit == Some(RowUnit::Residue);
    let q_down = r.orient_c && kind == PairKind::NucleotideProtein;
    let t_down = r.orient_c && kind != PairKind::NucleotideProtein;
    let mut qn = Numbering {
        at: if q_down { r.query_end } else { r.query_start },
        step: if residue && kind == PairKind::NucleotideProtein { 3 } else { 1 },
        down: q_down,
    };
    let mut tn = Numbering {
        at: if t_down { r.target_end } else { r.target_start },
        step: if residue && kind == PairKind::ProteinNucleotide { 3 } else { 1 },
        down: t_down,
    };
    let name_w = r.query_id.len().max(r.target_id.len()).min(24);
    let pos_w = r.query_end.max(r.target_end).to_string().len();
    let clip = |s: &str| s.chars().take(name_w).collect::<String>();
    let (q_name, t_name) = (clip(&r.query_id), clip(&r.target_id));
    let letters = |row: &[u8]| row.iter().filter(|&&b| b != b'-' && b != b'.').count() as u64;
    writeln!(out)?;
    for (q, t) in q_row.chunks(width).zip(t_row.chunks(width)) {
        let (q1, q2) = qn.take(letters(q));
        let (t1, t2) = tn.take(letters(t));
        let marks: Vec<u8> = q.iter().zip(t).map(|(&a, &b)| mark(a, b, nucleotide)).collect();
        writeln!(out, "  {q_name:<name_w$} {q1:>pos_w$} {} {q2}", String::from_utf8_lossy(q))?;
        writeln!(
            out,
            "  {:<name_w$} {:>pos_w$} {}",
            "",
            "",
            String::from_utf8_lossy(&marks).trim_end()
        )?;
        writeln!(out, "  {t_name:<name_w$} {t1:>pos_w$} {} {t2}", String::from_utf8_lossy(t))?;
        writeln!(out)?;
    }
    Ok(())
}

fn view(args: &[String]) -> AnyResult<bool> {
    let a = parse_args(
        args,
        &[
            ("-q", "--query"),
            ("-t", "--target"),
            ("-o", "--output"),
            ("-n", "--limit"),
            ("-w", "--width"),
            ("--record", "--record"),
            ("--region", "--region"),
        ],
        &["--tsv"],
    )?;
    let [path] = a.rest.as_slice() else {
        return Err("view needs one BPAF file".into());
    };
    // A lookup reads the tail and a block or two; a full pass reads it all.
    let lookup = a.get("--region").is_some() || a.get("--record").is_some();
    let reader = open_v1(path, lookup)?;
    let (q_fasta, t_fasta) = (a.fasta("--query")?, a.fasta("--target")?);
    let nothing = Nothing;
    let q_embedded = reader.query_sequences()?;
    let t_embedded = reader.target_sequences()?;
    let have_q = q_embedded.stored() > 0 || q_fasta.is_some();
    let have_t = t_embedded.stored() > 0 || t_fasta.is_some();
    let rows = have_q && have_t;
    let queries = q_embedded.or(q_fasta.as_ref().map_or(&nothing as &dyn SequenceSource, |f| f));
    let targets = t_embedded.or(t_fasta.as_ref().map_or(&nothing as &dyn SequenceSource, |f| f));
    let width = a.number::<usize>("--width")?.filter(|&w| w > 0).unwrap_or(60);
    let limit = a.number::<u64>("--limit")?;
    let tsv = a.has("--tsv");

    let mut out: Box<dyn Write> = match a.get("--output") {
        Some(p) => Box::new(BufWriter::new(std::fs::File::create(p)?)),
        None => Box::new(BufWriter::new(io::stdout().lock())),
    };
    if tsv {
        write!(
            out,
            "query_id\tq_start\tq_end\ttarget_id\tt_start\tt_end\tstrand\tcircular\tscore\t\
             evalue\tdiv_pm\tbit_score\tscoring_system\tgap_list\ttags"
        )?;
        writeln!(out, "{}", if rows { "\tquery_row\ttarget_row" } else { "" })?;
    } else if !rows {
        writeln!(
            out,
            "# aligned rows not shown: no {} sequences in the file or on the command line\n",
            match (have_q, have_t) {
                (false, false) => "query or target",
                (false, true) => "query",
                _ => "target",
            }
        )?;
    }

    let one = a.number::<u64>("--record")?;
    let region = match a.get("--region") {
        None => None,
        Some(text) => {
            let parsed = text.rsplit_once(':').and_then(|(name, span)| {
                let (x, y) = span.split_once('-')?;
                Some((name, x.replace(',', "").parse().ok()?, y.replace(',', "").parse().ok()?))
            });
            let Some((name, x, y)) = parsed else {
                return Err(format!("--region takes name:start-end, not {text}").into());
            };
            Some(reader.overlapping(name, x, y)?.into_iter().map(Ok))
        }
    };
    let mut all: Box<dyn Iterator<Item = bpaf_format::Result<Record>>> = match region {
        Some(found) => Box::new(found),
        None => Box::new(reader.records()),
    };
    let mut single = one.map(|n| reader.record(n));
    let (mut n, mut failed) = (one.unwrap_or(0), 0u64);
    let mut shown = 0u64;
    loop {
        if limit.is_some_and(|l| shown >= l) {
            break;
        }
        let next = if one.is_some() { single.take() } else { all.next() };
        let Some(rec) = next else { break };
        let r = rec?;
        let kind = reader.pair_kind(&r);
        let rebuilt = rows.then(|| reader.reconstruct(&r, &queries, &targets));
        let rebuilt = match rebuilt {
            // A sequence nobody supplied is not a failure of the file.
            Some(Err(Error::SequenceNotStored { .. })) => None,
            other => other,
        };
        if let Some(Err(e)) = &rebuilt {
            failed += 1;
            if failed <= 10 {
                eprintln!("bpaf view: record {n}: {e}");
            }
        }
        if tsv {
            write!(
                out,
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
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
                gap_list_text(&r),
                if r.tags.is_empty() { ".".to_string() } else { tags_text(&r) }
            )?;
            match &rebuilt {
                Some(Ok((q, t, _))) => write!(out, "\t{q}\t{t}")?,
                _ if rows => write!(out, "\t.\t.")?,
                _ => {}
            }
            writeln!(out)?;
        } else {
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
            match kind {
                PairKind::Same => {}
                PairKind::NucleotideProtein => write!(out, " nucleotide/protein")?,
                PairKind::ProteinNucleotide => write!(out, " protein/nucleotide")?,
            }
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
            if !r.tags.is_empty() {
                write!(out, " {}", tags_text(&r))?;
            }
            writeln!(out, "\n  gaps {}", gap_list_text(&r))?;
            match &rebuilt {
                Some(Ok((q, t, unit))) => {
                    let nucleotide = kind == PairKind::Same
                        && reader.query_info(&r.query_id).map(|i| i.alphabet)
                            != Some(Alphabet::Protein);
                    write_rows(&mut out, &r, kind, *unit, nucleotide, (q, t), width)?
                }
                Some(Err(e)) => writeln!(out, "  rows not rebuilt: {e}\n")?,
                None => writeln!(out)?,
            }
        }
        n += 1;
        shown += 1;
    }
    out.flush()?;
    if failed > 0 {
        eprintln!("bpaf view: the rows of {failed} records could not be rebuilt");
    }
    Ok(failed == 0)
}

/// Open a version 1 file: piece by piece from disk when `seek` is set,
/// otherwise whole into memory.
fn open_v1(path: &str, seek: bool) -> AnyResult<v1::Reader> {
    let opened = if seek { v1::Reader::open(path) } else { v1::Reader::from_path(path) };
    match opened {
        Err(Error::UnsupportedVersion { found: 0, .. }) => Err(format!(
            "{path} is BPAF version 0; run `bpaf convert {path} <out.bpaf>` first, \
             or use the bpaf_view example"
        )
        .into()),
        other => Ok(other.map_err(|e| format!("{path}: {e}"))?),
    }
}

// ------------------------------------------------------------------- info

fn info(args: &[String]) -> AnyResult<bool> {
    let a = parse_args(args, &[], &["--sequences"])?;
    let [path] = a.rest.as_slice() else {
        return Err("info needs one BPAF file".into());
    };
    let r = open_v1(path, false)?;
    let (file, tail, tail_raw, letters) = r.sizes();
    let (mut stored, mut raw, mut zstd) = (0u64, 0u64, 0usize);
    let mut delta_blocks = [0usize; 4];
    for i in 0..r.blocks().len() {
        let (codec, s, u, mask) = r.block_sizes(i)?;
        stored += s;
        raw += u;
        zstd += usize::from(codec == 1);
        for (bit, n) in delta_blocks.iter_mut().enumerate() {
            *n += usize::from(mask & (1 << bit) != 0);
        }
    }
    println!("file:      {path}");
    println!("version:   {}", v1::VERSION);
    println!("size:      {file} bytes");
    println!("records:   {}", r.record_count());
    println!(
        "blocks:    {} ({zstd} zstd, {} stored as is)",
        r.blocks().len(),
        r.blocks().len() - zstd
    );
    println!(
        "blocks storing differences: qidx {}, q_start {}, tidx {}, t_start {}",
        delta_blocks[0], delta_blocks[1], delta_blocks[2], delta_blocks[3]
    );
    println!("records in blocks: {stored} bytes, {raw} uncompressed");
    if r.record_count() > 0 {
        println!(
            "per record: {:.2} bytes stored, {:.2} uncompressed",
            stored as f64 / r.record_count() as f64,
            raw as f64 / r.record_count() as f64
        );
    }
    println!("tail:      {tail} bytes, {tail_raw} uncompressed (names, lengths, block index, metadata)");
    println!("letters:   {letters} bytes of stored sequence");
    println!("sorted:    {}", match r.sort_order() {
        v1::SortOrder::Unsorted => "no (no region lookup)",
        v1::SortOrder::Query => "by query sequence and start",
        v1::SortOrder::Target => "by target sequence and start",
    });
    println!("query sequence file:  {}", r.query_file().unwrap_or("not recorded"));
    println!("target sequence file: {}", r.target_file().unwrap_or("not recorded"));
    match r.row_check() {
        None => println!("rows checked against the sequences: no"),
        Some(c) => println!(
            "rows checked against the sequences: {} match, {} match except at masked letters, \
             {} differ, {} had no sequence",
            c.matched, c.masked, c.differed, c.no_sequence
        ),
    }
    for (name, kind) in r.tag_names() {
        println!("tag:       {name} ({kind})");
    }
    println!("scoring systems: {}", r.scoring_systems().len());
    for (label, list) in [
        ("queries", r.queries().collect::<Vec<_>>()),
        ("targets", r.targets().collect::<Vec<_>>()),
    ] {
        let count = |f: &dyn Fn(&&v1::SeqInfo) -> bool| list.iter().copied().filter(f).count();
        println!(
            "{label}:   {} ({} nucleotide, {} protein, {} unknown); {} with length ({} as stated \
             by the source), {} with MD5, {} with letters ({} in part), {} circular",
            list.len(),
            count(&|s| s.alphabet == Alphabet::Nucleotide),
            count(&|s| s.alphabet == Alphabet::Protein),
            count(&|s| s.alphabet == Alphabet::Unknown),
            count(&|s| s.length.is_some()),
            count(&|s| s.length_stated),
            count(&|s| s.md5.is_some()),
            count(&|s| s.has_letters),
            count(&|s| s.partial),
            count(&|s| s.circular),
        );
        if a.has("--sequences") {
            for s in &list {
                println!(
                    "  {}\t{}\t{}\t{}\t{}{}",
                    s.name,
                    s.alphabet.name(),
                    opt(s.length),
                    s.md5.map(|d| hex(&d)).unwrap_or_else(|| ".".into()),
                    match (s.has_letters, s.partial) {
                        (true, true) => "stretches",
                        (true, false) => "letters",
                        _ => "-",
                    },
                    if s.circular { "\tcircular" } else { "" }
                );
            }
        }
    }
    for (k, v) in r.meta() {
        println!("meta:      {k} = {v}");
    }
    Ok(true)
}

// ----------------------------------------------------------------- verify

fn verify(args: &[String]) -> AnyResult<bool> {
    let a = parse_args(args, &[("-q", "--query"), ("-t", "--target")], &[])?;
    let [path] = a.rest.as_slice() else {
        return Err("verify needs one BPAF file".into());
    };
    let r = open_v1(path, false)?;
    let (q_fasta, t_fasta) = (a.fasta("--query")?, a.fasta("--target")?);
    if q_fasta.is_none() && t_fasta.is_none() {
        return Err("verify needs --query or --target".into());
    }
    let mut all_ok = true;
    let (own_q, own_t) = (r.query_sequences()?, r.target_sequences()?);
    let sides: [(&str, Vec<&v1::SeqInfo>, &Option<Fasta>); 2] = [
        ("queries", r.queries().collect(), &q_fasta),
        ("targets", r.targets().collect(), &t_fasta),
    ];
    for (which, (label, list, fasta)) in sides.into_iter().enumerate() {
        let Some(fasta) = fasta else { continue };
        let (mut same, mut differ, mut missing, mut unchecked) = (0, 0, 0, 0);
        for s in list {
            let Some(letters) = fasta.0.get(&s.name) else {
                missing += 1;
                continue;
            };
            let own = if which == 0 { &own_q } else { &own_t };
            // A partly stored sequence is compared stretch by stretch.
            if let Some(stretches) = own.stretches(&s.name) {
                let ok = s.length.is_none_or(|n| n == letters.len() as u64)
                    && s.md5.is_none_or(|d| d == sequence_md5(letters))
                    && stretches.iter().all(|&(a, b)| {
                        b <= letters.len() as u64
                            && own.get(&s.name, a, b, Strand::Plus).is_ok_and(|l| {
                                l.as_bytes().eq_ignore_ascii_case(&letters[a as usize - 1..b as usize])
                            })
                    });
                if ok {
                    same += 1;
                } else {
                    differ += 1;
                    all_ok = false;
                    if differ <= 10 {
                        println!("  {}: stored stretches differ from the FASTA sequence", s.name);
                    }
                }
                continue;
            }
            // A stored sequence carries no digest: its letters are compared.
            let stored_md5 = if s.has_letters {
                let n = s.length.unwrap_or(0);
                Some(sequence_md5(own.get(&s.name, 1, n.max(1), Strand::Plus)?.as_bytes()))
            } else {
                None
            };
            if s.length.is_none() && s.md5.is_none() && stored_md5.is_none() {
                unchecked += 1;
                continue;
            }
            let length_ok = s.length.is_none_or(|n| n == letters.len() as u64);
            let md5_ok = s.md5.or(stored_md5).is_none_or(|d| d == sequence_md5(letters));
            if length_ok && md5_ok {
                same += 1;
            } else {
                differ += 1;
                all_ok = false;
                if differ <= 10 {
                    if length_ok {
                        println!("  {}: MD5 differs", s.name);
                    } else {
                        println!(
                            "  {}: length differs (file says {}, FASTA has {})",
                            s.name,
                            opt(s.length),
                            letters.len()
                        );
                    }
                }
            }
        }
        println!(
            "{label}: {same} match, {differ} differ, {missing} not in the FASTA file, \
             {unchecked} have nothing recorded to compare"
        );
    }
    Ok(all_ok)
}
