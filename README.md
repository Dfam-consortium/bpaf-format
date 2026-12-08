# bpaf-format

A Rust reader and writer for **BPAF** — the Binary Pairwise Alignment Format:
version 0, and the draft of version 1.

This repository is the home of the BPAF format. The specifications,
[`docs/bpaf-format-v0.md`](docs/bpaf-format-v0.md) and the draft
[`docs/bpaf-format-v1.md`](docs/bpaf-format-v1.md), are the canonical copies.
Other projects should link to them rather than keep their own. Changes to the
format, including new version 0 `extensions` bits, are made here first (v0
spec §7.2).

Most of this README describes version 0, which is the crate's top-level API.
Version 1 is in the `bpaf_format::v1` module and has its own section,
[Version 1 draft](#version-1-draft).

The crate is one implementation of the spec. The others are the Python codec in
RMSK-Proto (`telib/formats/bpaf.py`) and aurora's reader (spec §10). This crate is
byte-for-byte interoperable with the Python codec in both directions, and
`tests/python_interop.rs` pins that with fixtures the Python codec produced.

The crate is named `bpaf-format` rather than `bpaf` to avoid colliding with the
well-known `bpaf` command-line argument parser on crates.io.

## What BPAF stores

A stream of pairwise alignment records (query vs. target), plus three interned
string tables for query ids, target ids, and scoring-system names. By default sequence
letters are **not** stored — an alignment is coordinates plus a compact CIGAR, and the
aligned rows are reconstructed on demand from the original sequences.

The optional `EXT_SEQUENCES` extension (header `extensions` bit `0x01`, spec §6.2)
adds two tables holding the query and target sequences in a packed 2-bit/4-bit form,
so the file is self-contained. The crate writes and reads them:

```rust
use bpaf_format::{Reader, Writer};

// The header says whether the tables exist, so choose this when creating the writer.
let mut w = Writer::with_sequences(Vec::new())?;
w.write_records(&records)?;
w.add_target_sequence("AluY", b"GGCCGGGCGCGGTGGCTCA")?;   // whole sequence, forward strand
let bytes = w.finish()?;                                    // ids without a sequence: "not stored"

let r = Reader::from_slice(&bytes)?;
let targets = r.target_sequences()?;                        // a SequenceSource
let queries = r.query_sequences()?;                         // .or(&fasta) for what the file lacks
for rec in r.records() {
    let (query_row, target_row) = rec?.reconstruct(&queries, &targets)?;
}
```

A sequence may be embedded for some ids and not others, for example the repeat
library and tandem units but not the genome. A span is fetched from an entry by
binary search, without decoding the rest of the sequence. Lower-case letters are
kept as soft-masking; a letter outside `ACGTBDHKMNRSVWXY` is rejected.

## Usage

```rust
use bpaf_format::{Cigar, Reader, Record, encode_to_vec};

// Derive the CIGAR from two aligned rows.
let mut rec = Record::from_aligned(
    "chr1", "AluY",
    101, 118,      // query start/end, 1-based fully closed
    5000, 5017,    // target start/end
    false,         // orient_c: target on the '-' strand?
    "ACGTACGT--ACGTACGTAC",
    "ACGTACGTTTACGT--GTAC",
)?;
rec.score = Some(2345.5);
rec.scoring_system = Some("20p43g.matrix".into());

let bytes = encode_to_vec([&rec])?;

let reader = Reader::from_slice(&bytes)?;
for r in reader.records() {
    let r = r?;
    println!("{} {}-{}  {}", r.query_id, r.query_start, r.query_end, r.cigar.unwrap());
}
# Ok::<(), bpaf_format::Error>(())
```

Records stream out one at a time, so a large file never needs to be materialized:

```rust
use bpaf_format::Writer;

let mut w = Writer::create("out.bpaf")?;
for rec in my_alignments() {
    w.write_record(&rec)?;
}
w.finish()?; // writes the string tables and footer — required
# Ok::<(), bpaf_format::Error>(())
# fn my_alignments() -> Vec<bpaf_format::Record> { vec![] }
```

Counting records is cheap — the reader walks the per-record length prefixes without
decoding any bodies:

```rust
# use bpaf_format::Reader;
# fn f(bytes: &[u8]) -> Result<(), bpaf_format::Error> {
let n = Reader::from_slice(bytes)?.count_records()?;
# Ok(()) }
```

### Reconstructing aligned rows

Implement `SequenceSource` over whatever holds your sequences (a FASTA index, an
mmap, a `HashMap`). For a `-` strand target, `get` must return the reverse complement.

```rust
use bpaf_format::{Result, SequenceSource, Strand};

struct MySeqs;
impl SequenceSource for MySeqs {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        # let _ = (id, start, end, strand);
        todo!()
    }
}
// let (aligned_query, aligned_target) = rec.reconstruct(&MySeqs, &MySeqs)?;
```

Reconstruction is strict: if the letters available do not exactly match what the CIGAR
consumes, it returns `Error::SpanMismatch` rather than clipping or padding.

## Reader semantics

The reader validates the leading and trailing `MAGIC`, rejects any `version` byte it
does not implement (per spec §7.1, no best-effort parsing), and bounds-checks
`tables_start` before touching it. Beyond that it follows the spec's *parse only what
you need* rule:

| Situation | Behavior |
|---|---|
| `extensions` bit `0x01` (`EXT_SEQUENCES`) set | Sequence tables are located when the file is opened; entries are validated when `query_sequences()` / `target_sequences()` is called. A table whose count differs from its id table is `Error::BadSequenceTable`. |
| Other `extensions` bits set | Tolerated; their data is skipped. Query with `Reader::has_unknown_extensions()`. |
| `flags` bit 5 (`TARGET_CIRCULAR`) set | Decoded into `Record::target_circular`; `reconstruct` reads the target as a circle (spec §4.4) and needs `SequenceSource::sequence_len`. |
| Reserved `flags` bits 6–7 set | `Error::ReservedFlagBits` — they must be 0 in v0. |
| Unconsumed trailing bytes inside a record body | Tolerated; the length prefix governs. |
| `midx` past the end of `mats` | Falls back to `"unknown.scoring_system"`, as the Python codec does. |
| `qidx`/`tidx` past the end of their table | `Error::IndexOutOfRange`. |
| Malformed varint, truncated body | `Error::VarintOverflow` / `Error::Truncated`. |

`Records` yields `Result<Record>` and stops after the first error, so a corrupt file
produces one error rather than an infinite stream of them.

The writer validates by default that each record's CIGAR consumes exactly as many
query and target letters as its coordinates claim (spec §5.1). Disable with
`Writer::new(sink)?.check_spans(false)` if you are deliberately writing coordinates
the CIGAR does not cover.

## CIGAR sign convention

Within a `Pair`, the signed `indel` follows the spec:

* `indel > 0` — gap characters in the **query**; a query-referenced `I`.
* `indel < 0` — gap characters in the **target**; a query-referenced `D`.

`Cigar::to_cigar_string(Reference::Query | Reference::Target)` renders either view;
`Display` uses the query reference.

## Example binaries

```sh
cargo run --example bpaf_info -- alignments.bpaf          # summary
cargo run --example bpaf_info -- --dump alignments.bpaf   # TSV of every record
```

`bpaf_view` prints the alignments as text: every field of each record and,
when the sequences are available, the two aligned rows. Letters are taken from
the file's own sequence tables first, then from the FASTA files given:

```sh
cargo run --release --example bpaf_view -- alignments.bpaf            # fields and CIGAR
cargo run --release --example bpaf_view -- -q genome.fa -t library.fa alignments.bpaf
cargo run --release --example bpaf_view -- --tsv -o out.tsv alignments.bpaf
```

```text
#1 chr1:101-118 AluY:5000-5017 (+) score=2345.5 scoring=20p43g.matrix
  cigar 8M2I4M2D4M

  chr1  101 ACGTACGT--ACGTACGTAC 118
                    --    --
  AluY 5000 ACGTACGTTTACGT--GTAC 5017
```

The line between the rows marks transitions (`i`), transversions (`v`) and gaps
(`-`). `-n` limits the number of records and `-w` sets the line width; the
options are listed at the top of `examples/bpaf_view.rs`.

`align2bpaf` converts a RepeatMasker `.align` file to BPAF. It can also write
the same alignments as CAF, PAF and SAM, which is how the size comparison in
the BPAF paper was made:

```sh
cargo run --release --example align2bpaf -- genome.fa.align out.bpaf \
    --caf out.caf --paf out.paf --sam out.sam
cat out.sam.header out.sam > full.sam
samtools view -u -o out.u.bam full.sam            # uncompressed BAM
samtools view -b -o out.bam full.sam              # BAM
samtools sort -o out.sorted.bam out.bam
samtools view -C --output-fmt-option no_ref=1 -o out.cram out.sorted.bam
```

An alignment whose header coordinates disagree with its aligned rows is
reported and skipped. The options are described at the top of
`examples/align2bpaf.rs`.

## Version 1 draft

`bpaf_format::v1` and the `bpaf` command implement the draft of the next
format version, specified in [`docs/bpaf-format-v1.md`](docs/bpaf-format-v1.md).
The layout may still change before release, and a file written by one
revision of the draft may not be readable by the next; the spec lists the
open points (§14). Version 0 and version 1 files are not readable as each
other.

* Records are grouped into blocks, each compressed with zstd or stored as it
  is, each ending in a CRC-32. A block index lets a record be read by number,
  and a region be looked up when the file is sorted by query or by target.
  `v1::Reader::open` reads the tail and then only the blocks and stored
  letters a call needs; `from_path` reads the whole file into memory, which
  is quicker when most of it will be read. A file that will be queried by
  small regions is better written with small blocks, for example
  `--block 256`: a lookup decompresses every block it touches.
* One table per side describes the sequences: name, alphabet, length, MD5,
  whether the sequence is circular, and optionally the letters, whole or as
  the stretches that alignments cover.
* Sequences may be protein. A nucleotide-to-protein record keeps coordinates in
  each sequence's own units and writes its gap list in nucleotide equivalents.
* Records may carry named, typed tags.
* The file records whether its alignments were checked against the original
  sequences, and optionally the names of the sequence files.
* Tandem repeats are stored against a circular repeat unit (spec appendix A).

zstd comes from the `zstd` crate (the C library, built by cargo) and is a
default feature; `--no-default-features` builds a crate that reads and writes
only uncompressed blocks.

```sh
cargo build --release           # target/release/bpaf
bpaf convert genome.fa.align out.bpaf                  # RepeatMasker .align
bpaf convert --sort query genome.fa.align out.bpaf     # sorted: regions can be looked up
bpaf convert -q query.fa -t db.fa blastx.txt out.bpaf  # BLAST+ text: blastn, blastp, blastx, tblastn
bpaf convert --embed-rows both blastn.txt out.bpaf     # no FASTA: store the stretches the rows show
bpaf convert --no-compress old-v0.bpaf out.bpaf        # a version 0 file
bpaf view -q query.fa -t db.fa out.bpaf                # records with aligned rows
bpaf view --record 1000 out.bpaf                       # one record, one block read
bpaf view --region chr1:100000-200000 out.bpaf         # a region of a sorted file
bpaf info out.bpaf
bpaf verify -q query.fa -t db.fa out.bpaf              # lengths, MD5s and stored stretches against FASTA
```

With both FASTA files, `convert` records each sequence's length and MD5,
rebuilds every alignment's rows from the sequences, compares them with the
input, and records the outcome in the file. `--embed query|target|both` also
stores the letters.

## Testing

```sh
cargo test
```

`tests/spec_conformance.rs` asserts exact byte layouts against the spec, including the
23-byte minimal empty file from §9 and the worked CIGAR example from §5.2.
`tests/python_interop.rs` decodes Python-authored fixtures and re-encodes them
byte-for-byte. `tests/reconstruct_from_fasta.rs` walks a BPAF file and the two FASTA
files it references, rebuilding every alignment's rows from the sequences — covering
1-based fully-closed slicing, reverse complementing for `orient_c` targets, and
terminal indels. No `unsafe`; the only dependency is the optional `zstd` crate, used
by version 1. `tests/sequence_extension.rs` covers
`EXT_SEQUENCES`: files with one or both sequence tables, reconstruction from the
embedded letters, and malformed tables; the §6.2.4 worked example is checked byte
for byte in `src/seq.rs`.

`tests/v1_format.rs` covers version 1, including the three worked examples of its
spec (§15.1, §15.2, appendix A.5) byte for byte. `tests/bpaf_tool.rs` runs the
`bpaf` command on RepeatMasker and BLAST+ fixtures.

### Fixtures

Everything in `tests/fixtures/` is generated by `make_fixtures.py`, which drives the
*Python codec* — so the crate is tested against bytes and coordinates it did
not choose for itself. The FASTA files are built so each record's coordinates address
exactly the ungapped letters its CIGAR consumes, and the script self-checks that with
Python's own `_rebuild_aligned` before writing anything.

```sh
PYTHONPATH=../RMSK-Proto python3 tests/fixtures/make_fixtures.py
```

Regenerating is deterministic: the sequence filler is seeded, so the `.bpaf` and `.fa`
files come back byte-identical unless you change a record.

## Licence

The specifications, the crate and everything else in this repository are
dedicated to the public domain under [CC0 1.0](LICENSE). No permission is
needed to use, copy, change or reimplement any of it.

The optional `zstd` dependency (on by default) is the `zstd` crate and the
Zstandard C library, which are under the BSD licence. A program built with it
includes that code, so a distributed binary must carry Zstandard's copyright
notice. Building with `--no-default-features` leaves it out.
