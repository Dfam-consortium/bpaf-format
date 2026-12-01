# bpaf-format

A Rust reader and writer for **BPAF** — the Binary Pairwise Alignment Format, version 0.

This repository is the home of the BPAF format. The specification,
[`docs/bpaf-format-v0.md`](docs/bpaf-format-v0.md), is the canonical copy. Other
projects should link to it rather than keep their own. Changes to the format,
including new `extensions` bits, are made here first (spec §7.2).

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
so the file is self-contained. This crate does not decode those tables yet; it skips
them and reads the records normally.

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
| `extensions` bits set (including `0x01`, sequence letters) | Tolerated; extension tables are skipped. Query with `Reader::has_unknown_extensions()`. |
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

## Example binary

```sh
cargo run --example bpaf_info -- alignments.bpaf          # summary
cargo run --example bpaf_info -- --dump alignments.bpaf   # TSV of every record
```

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
terminal indels. No dependencies, no `unsafe`.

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
