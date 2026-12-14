//! The `bpaf` command: text formats in, version 1 out, rows rebuilt.

use std::path::PathBuf;
use std::process::Command;

use bpaf_format::v1::{Alphabet, Reader};

fn fixture(name: &str) -> String {
    format!("{}/tests/fixtures/text/{name}", env!("CARGO_MANIFEST_DIR"))
}

fn out_path(name: &str) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR"));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

/// Run `bpaf` and return (success, stdout, stderr).
fn bpaf(args: &[&str]) -> (bool, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_bpaf")).args(args).output().unwrap();
    (
        o.status.success(),
        String::from_utf8_lossy(&o.stdout).into_owned(),
        String::from_utf8_lossy(&o.stderr).into_owned(),
    )
}

/// Convert a BLAST report with both FASTA files; the tool rebuilds every
/// alignment's rows from the sequences and compares them with the report.
fn blast_case(report: &str, query: &str, target: &str, hits: u64, q: Alphabet, t: Alphabet) {
    let out = out_path(&format!("{report}.bpaf"));
    let out = out.to_str().unwrap();
    for compression in ["--zstd=3", "--no-compress"] {
        let mut args = vec!["convert", "-q", query, "-t", target, "--embed", "both"];
        let (query, target, report_path) = (fixture(query), fixture(target), fixture(report));
        args[2] = &query;
        args[4] = &target;
        if compression == "--no-compress" {
            args.push(compression);
        }
        args.extend([report_path.as_str(), out]);
        let (ok, _, err) = bpaf(&args);
        assert!(ok, "{report}: {err}");
        assert!(
            err.contains(&format!("{hits} match the input, 0 differ, 0 had no sequence")),
            "{report}: {err}"
        );
        let r = Reader::from_path(out).unwrap();
        assert_eq!(r.record_count(), hits);
        // A stored sequence needs no digest.
        assert!(r.queries().all(|s| s.alphabet == q && s.has_letters && s.md5.is_none()));
        assert!(r.targets().all(|s| s.alphabet == t && s.has_letters && s.length.is_some()));
        // The file alone is enough to print every alignment.
        let (ok, text, err) = bpaf(&["view", "--tsv", out]);
        assert!(ok, "{err}");
        assert_eq!(text.lines().count() as u64, hits + 1);
        assert!(text.lines().skip(1).all(|l| l.split('\t').count() == 17 && !l.ends_with("\t.")));
    }
}

#[test]
fn blastn_report() {
    blast_case("blastn.txt", "dna_query.fa", "dna_subject.fa", 2, Alphabet::Nucleotide, Alphabet::Nucleotide);
}

#[test]
fn blastp_report() {
    blast_case("blastp.txt", "protein_query.fa", "proteins.fa", 6, Alphabet::Protein, Alphabet::Protein);
}

#[test]
fn blastx_report() {
    blast_case("blastx.txt", "dna_query.fa", "proteins.fa", 6, Alphabet::Nucleotide, Alphabet::Protein);
}

#[test]
fn tblastn_report() {
    blast_case("tblastn.txt", "protein_query.fa", "dna_query.fa", 3, Alphabet::Protein, Alphabet::Nucleotide);
}

#[test]
fn repeatmasker_align_file() {
    let out = out_path("sample.align.bpaf");
    let out = out.to_str().unwrap();
    let (ok, _, err) = bpaf(&["convert", &fixture("sample.align"), out]);
    assert!(ok, "{err}");
    let r = Reader::from_path(out).unwrap();
    assert_eq!(r.record_count(), 5);
    let first = r.record(0).unwrap();
    assert_eq!(
        (first.query_id.as_str(), first.query_start, first.query_end, first.score),
        ("chr2L", 1, 254, Some(2226.0))
    );
    assert_eq!(first.scoring_system.as_deref(), Some("20p39g.matrix"));
    assert_eq!(r.target_info(&first.target_id).unwrap().length, Some(458));
    assert!(r.records().filter(|x| x.as_ref().unwrap().orient_c).count() == 2);
    let (ok, text, _) = bpaf(&["info", out]);
    assert!(ok && text.contains("records:   5"), "{text}");
    assert!(text.contains("sorted:    by query sequence and start"), "{text}");
    // Ordered by target instead, the same records come back and the file says so.
    let by_target = out_path("sample.by_target.bpaf");
    let by_target = by_target.to_str().unwrap();
    let (ok, _, err) = bpaf(&["convert", "--sort", "target", &fixture("sample.align"), by_target]);
    assert!(ok, "{err}");
    let (_, info, _) = bpaf(&["info", by_target]);
    assert!(info.contains("sorted:    by target sequence and start"), "{info}");
    let sorted_lines = |file: &str| {
        let text = bpaf(&["view", "--tsv", file]).1;
        let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
        lines.sort();
        lines
    };
    assert_eq!(sorted_lines(by_target), sorted_lines(out));
        // Region lookup through the block index.
    let (ok, text, err) = bpaf(&["view", "--tsv", "--region", "chr2L:200-260", out]);
    assert!(ok, "{err}");
    let all = bpaf(&["view", "--tsv", out]).1;
    let want: Vec<&str> = all
        .lines()
        .skip(1)
        .filter(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            f[0] == "chr2L" && f[1].parse::<u64>().unwrap() <= 260 && f[2].parse::<u64>().unwrap() >= 200
        })
        .collect();
    assert!(!want.is_empty());
    assert_eq!(text.lines().skip(1).collect::<Vec<_>>(), want);
}

#[test]
fn verify_notices_a_changed_sequence() {
    let out = out_path("verify.bpaf");
    let out = out.to_str().unwrap();
    let (query, target) = (fixture("dna_query.fa"), fixture("proteins.fa"));
    assert!(bpaf(&["convert", "-q", &query, "-t", &target, &fixture("blastx.txt"), out]).0);
    let (ok, text, _) = bpaf(&["verify", "-q", &query, "-t", &target, out]);
    assert!(ok, "{text}");
    // The same names with one base changed.
    let changed = out_path("changed.fa");
    let fasta = std::fs::read_to_string(&query).unwrap().replacen("ACGT", "ACGA", 1);
    std::fs::write(&changed, fasta).unwrap();
    let (ok, text, _) = bpaf(&["verify", "-q", changed.to_str().unwrap(), out]);
    assert!(!ok && text.contains("MD5 differs"), "{text}");
}

/// Comment lines and white space in a FASTA file are not sequence: a file
/// with them gives the same length and MD5 as the same file without.
#[test]
fn fasta_comments_and_white_space_are_not_sequence() {
    let (query, target) = (fixture("dna_query.fa"), fixture("proteins.fa"));
    let clean = std::fs::read_to_string(&query).unwrap();
    let mut messy = String::from("; a comment before the first header\n");
    for (i, line) in clean.lines().enumerate() {
        if line.starts_with('>') {
            messy += &format!("{line}\n;a comment, with ACGT in it\n");
        } else {
            let (a, b) = line.split_at(line.len() / 2);
            match i % 3 {
                0 => messy += &format!("{a}\t{b}\n"),
                1 => messy += &format!("{a} {b} \r\n"),
                _ => messy += &format!("{line}\n\n"),
            }
        }
    }
    assert_ne!(messy, clean);
    let messy_fa = out_path("messy.fa");
    let messy_fa = messy_fa.to_str().unwrap();
    std::fs::write(messy_fa, messy).unwrap();

    // Written from the clean file, checked against the messy one, and the reverse.
    for (from, against, name) in [(&query[..], messy_fa, "c.bpaf"), (messy_fa, &query[..], "m.bpaf")] {
        let out = out_path(name);
        let out = out.to_str().unwrap();
        let (ok, text, err) = bpaf(&["convert", "-q", from, "-t", &target, &fixture("blastx.txt"), out]);
        assert!(ok, "{text}{err}");
        let (ok, text, err) = bpaf(&["verify", "-q", against, "-t", &target, out]);
        assert!(ok, "{text}{err}");
    }
}

/// Without FASTA files, the stretches shown in the rows are stored, and the
/// file alone prints the same rows as one built from the whole sequences.
#[test]
fn letters_taken_from_rows() {
    let rows = |file: &str| {
        let (ok, text, err) = bpaf(&["view", "--tsv", file]);
        assert!(ok, "{err}");
        text.to_ascii_uppercase()
    };
    for (report, query, target) in [
        ("blastn.txt", "dna_query.fa", "dna_subject.fa"),
        ("blastp.txt", "protein_query.fa", "proteins.fa"),
    ] {
        let (query, target, report_path) = (fixture(query), fixture(target), fixture(report));
        let (from_rows, whole) = (out_path(&format!("{report}.rows.bpaf")), out_path(&format!("{report}.whole.bpaf")));
        let (from_rows, whole) = (from_rows.to_str().unwrap(), whole.to_str().unwrap());
        let (ok, _, err) = bpaf(&["convert", "--embed-rows", "both", &report_path, from_rows]);
        assert!(ok, "{err}");
        assert!(err.contains("0 left out because rows disagree, 0 refused, 0 rows not usable"), "{err}");
        let (ok, _, err) =
            bpaf(&["convert", "-q", &query, "-t", &target, "--embed", "both", &report_path, whole]);
        assert!(ok, "{err}");
        assert_eq!(rows(from_rows), rows(whole));
        let r = Reader::from_path(from_rows).unwrap();
        assert!(r.queries().chain(r.targets()).all(|s| s.partial && s.md5.is_none() && s.length_stated));
        assert!(r.row_check().is_none() && r.query_file().is_none());
        let w = Reader::from_path(whole).unwrap();
        assert_eq!(w.row_check().map(|c| (c.differed, c.no_sequence)), Some((0, 0)));
        assert_eq!(w.query_file().map(str::to_string), std::path::Path::new(&query).file_name().map(|n| n.to_string_lossy().into_owned()));
        // The stored stretches agree with the real sequences.
        let (ok, text, _) = bpaf(&["verify", "-q", &query, "-t", &target, from_rows]);
        assert!(ok && !text.contains(" 0 match"), "{text}");
    }

    // A translated report shows its nucleotide side as residues: only the
    // protein side can be taken from the rows.
    let out = out_path("blastx.rows.bpaf");
    let out = out.to_str().unwrap();
    let (ok, _, err) = bpaf(&["convert", "--embed-rows", "both", &fixture("blastx.txt"), out]);
    assert!(ok, "{err}");
    let r = Reader::from_path(out).unwrap();
    assert!(r.queries().all(|s| !s.has_letters) && r.targets().all(|s| s.partial));

    // RepeatMasker rows, complemented targets included.
    let out = out_path("sample.rows.bpaf");
    let out = out.to_str().unwrap();
    let (ok, _, err) = bpaf(&["convert", "--embed-rows", "both", &fixture("sample.align"), out]);
    assert!(ok, "{err}");
    let text = rows(out);
    assert_eq!(text.lines().count(), 6);
    assert!(text.lines().skip(1).all(|l| l.split('\t').count() == 17 && !l.ends_with("\t.")));
    let sample = std::fs::read_to_string(fixture("sample.align")).unwrap();
    // The first alignment's first query line appears at the start of its rebuilt row.
    let first_row = sample.lines().find(|l| l.trim_start().starts_with("chr2L ")).unwrap();
    let letters = first_row.split_whitespace().nth(2).unwrap().to_ascii_uppercase();
    assert!(text.lines().nth(1).unwrap().split('\t').nth(15).unwrap().starts_with(&letters), "{letters}");
}
