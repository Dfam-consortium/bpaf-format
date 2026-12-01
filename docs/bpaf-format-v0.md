# BPAF — Binary Pairwise Alignment Format, Version 0

This document is the on-disk specification for **BPAF version 0**. It is
written for implementers who need to read or write BPAF files in any language.
This document is normative; where an implementation disagrees with it, the
implementation is wrong (or this document needs a change). Known
implementations are listed in §10.

BPAF stores a stream of pairwise alignment records (query vs. target) plus a
small set of interned string tables, using variable-length integers to keep
files compact. By default sequence letters are **not** stored; alignments are
described by coordinates plus a compact CIGAR, and the aligned rows are
reconstructed on demand from the original sequences. The optional
sequence-letter extension (§6.2) stores the letters in the file so that it is
self-contained.

---

## 1. Conventions

| Concept | Rule |
|---|---|
| Byte order | All fixed-width numbers are **little-endian**. |
| Integers (variable) | **ULEB128** unsigned varint (see §2.1). |
| Signed integers | **ZigZag** mapped to a ULEB128 (see §2.2). Used only inside the CIGAR. |
| Floats | IEEE-754, little-endian: `float32` (4 bytes) or `float64` (8 bytes) as noted. |
| Strings | UTF-8, length-prefixed with a ULEB128 byte count. No NUL terminator. |
| Coordinates | **1-based, fully closed** intervals. |
| Offsets | Absolute byte offsets from the start of the file. |

### 2.1 ULEB128 (unsigned varint)

An unsigned integer is emitted 7 bits at a time, least-significant group first.
Each byte carries 7 payload bits in its low bits; the high bit (`0x80`) is set
on every byte **except the last**.

```
encode(x):                       decode(buf, i):
  while x >= 0x80:                 shift, val = 0, 0
    emit((x & 0x7F) | 0x80)        loop:
    x >>= 7                          b = buf[i]; i += 1
  emit(x & 0x7F)                     val |= (b & 0x7F) << shift
                                     if (b & 0x80) == 0: return val, i
                                     shift += 7
```

### 2.2 ZigZag (signed → unsigned)

Signed values are folded so small magnitudes stay small, then ULEB128-encoded:

```
zigzag(n)  = (n << 1)         if n >= 0
             (-n << 1) - 1    if n < 0
unzigzag(z) = (z >> 1) ^ -(z & 1)
```

so `0→0, -1→1, 1→2, -2→3, 2→4, …`.

---

## 2. File layout

A BPAF file has four parts, in this order:

```
┌─────────────────────────────────────────────────────────┐
│ 1. Header          (fixed, 7 bytes)                     │
├─────────────────────────────────────────────────────────┤
│ 2. Record stream   (variable, 0..N records)             │
├─────────────────────────────────────────────────────────┤
│ 3. Tables          (qids, tids, mats [, qseqs, tseqs])  │  ← starts at `tables_start`
├─────────────────────────────────────────────────────────┤
│ 4. Footer          (fixed, 13 bytes)                    │
└─────────────────────────────────────────────────────────┘
```

The record stream occupies the bytes between the end of the header (offset `7`)
and `tables_start`. Records have no count field; a reader iterates them until it
reaches `tables_start`, which it learns from the footer. The `qseqs` and `tseqs`
tables are present only when the sequence-letter extension bit is set (§6.2).

---

## 3. Header (7 bytes)

| Offset | Size | Field | Value (v0) | Meaning |
|--------|------|-------|-----------|---------|
| 0 | 5 | `MAGIC` | `42 50 41 46 01` (`"BPAF\x01"`) | File signature. |
| 5 | 1 | `version` | `0x00` | Format version (see §7). |
| 6 | 1 | `extensions` | `0x00` or `0x01` | Extensions bitfield (see §7.2). |

A reader **must** verify `MAGIC`, then read `version`. If `version` is not a
value the reader implements, it **must** refuse the file (see §7). The
`extensions` byte is a bitfield of optional, backward-compatible additions; a
reader may ignore bits it does not recognize. The defined bits are listed in
§7.2.

> The `\x01` inside `MAGIC` is part of the fixed signature and is **not** the
> format version. The format version is the separate `version` byte at offset 5.

---

## 4. Record stream

Each record is a ULEB128 **length prefix** followed by exactly that many bytes
of record body. The length prefix lets a reader skip a whole record without
decoding it, so records can be counted without decoding any bodies.

```
record := uleb(reclen) , body[reclen]
```

### 4.1 Record body

Fields appear in this exact order:

| # | Field | Encoding | Notes |
|---|-------|----------|-------|
| 1 | `qidx` | ULEB128 | Index into the **qids** table → `query_id`. |
| 2 | `tidx` | ULEB128 | Index into the **tids** table → `target_id`. |
| 3 | `q_start` | ULEB128 | Query start (1-based). |
| 4 | `q_len` | ULEB128 | Query span length. `query_end = q_start + q_len - 1`. |
| 5 | `t_start` | ULEB128 | Target start (1-based), the **lower** of the two target coordinates. |
| 6 | `t_len` | ULEB128 | Target span length. `target_end = t_start + t_len - 1`. |
| 7 | `midx` | ULEB128 | Index into the **mats** table → `scoring_system`. |
| 8 | `flags` | 1 byte | Bitfield (see §4.2). |
| 9 | *optional fields* | varies | Present in flag order (see §4.3). |
| 10 | `cigar` | see §5 | Compact alignment CIGAR. |

Target coordinates are always stored ascending (`t_start ≤ t_end`); the strand
is conveyed separately by the `ORIENT_C` flag. Writers that receive
`target_start > target_end` must swap them before writing and set `ORIENT_C`
according to the aligned strand.

### 4.2 `flags` byte

| Bit | Mask | Name | Meaning |
|-----|------|------|---------|
| 0 | `0x01` | `ORIENT_C` | Target aligns on the `-` strand relative to the query. |
| 1 | `0x02` | `HAS_SCORE` | A `score` field is present (§4.3). |
| 2 | `0x04` | `HAS_EVAL` | An `evalue` field is present. |
| 3 | `0x08` | `HAS_DIV` | A `divergence` field is present. |
| 4 | `0x10` | `HAS_BITSCORE` | A `bit_score` field is present. |
| 5 | `0x20` | `TARGET_CIRCULAR` | Target coordinates wrap around the target (§4.4). No field is added. |
| 6–7 | — | reserved | Must be 0 in v0. |

Writers **must** write reserved bits as 0. A reader **must not** decode a record
whose `flags` byte has a bit set that the reader does not implement: it must
report an error for that record, or skip the record using its length prefix. It
must not return the record's fields as though the bit were clear. A flag bit can
change what the other fields mean (as `TARGET_CIRCULAR` does), so an unknown
flag bit is not ignorable in the way an unknown `extensions` bit is (§7.3).

### 4.3 Optional fields

For each set flag, the corresponding field is appended **in ascending bit
order** immediately after the `flags` byte (i.e. score, then evalue, then
divergence, then bit_score). A field is absent entirely when its flag is clear —
no placeholder bytes are written.

| Flag | Field | Encoding | Size |
|------|-------|----------|------|
| `HAS_SCORE` | `score` | `float32` LE | 4 |
| `HAS_EVAL` | `evalue` | `float64` LE | 8 |
| `HAS_DIV` | `divergence` | `uint16` LE | 2 |
| `HAS_BITSCORE` | `bit_score` | `float32` LE | 4 |

`divergence` is an unsigned 16-bit integer divergence measure (`div_pm` in the
Python codec) with implementation-defined scaling; producers and consumers
must agree on the scale out of band.

### 4.4 Circular targets (`TARGET_CIRCULAR`)

When `TARGET_CIRCULAR` is set, the target is read as a circle of length `L`, the
length of the target sequence. `t_start` **must** satisfy `1 ≤ t_start ≤ L`.
`t_len` is any value ≥ 1 and may be larger than `L`, so
`t_end = t_start + t_len − 1` may exceed `L`. Target position `x`
(`t_start ≤ x ≤ t_end`) refers to target letter

```
column(x) = ((x − 1) mod L) + 1
```

The target row is rebuilt by reading the letter at `column(x)` for
`x = t_start .. t_end` and then applying the CIGAR exactly as for a linear
record. Nothing in the CIGAR marks a wrap, a gap may cross the end of the
target, and §5.1 holds unchanged: `target_letters` equals `t_len`. With
`ORIENT_C` set, the letters are read this way on the forward target and the
result is then reverse-complemented; `t_start` is still the column of the lower
coordinate on the forward target.

A record with `t_end ≤ L` reads the same with the flag set or clear. When the
flag is clear, `t_end` **must not** exceed the target length.

BPAF does not store sequence lengths, so `L` comes from the target's `tseqs`
entry (§6.2) or from the reader's external sequence source. Writers **should**
embed the `tseqs` entry for every target of a circular record, so that the file
alone is enough to interpret its target coordinates. A reader that cannot learn
`L` **must** refuse to reconstruct the record and must not report `t_end` as a
position on the target.

The flag says that the coordinates wrap. It does not say what kind of sequence
the target is: a tandem repeat unit, a plasmid and a mitochondrial genome all
use it the same way.

#### 4.4.1 Tandem repeats

A tandem repeat is stored as an ordinary record with `TARGET_CIRCULAR` set. The
repeat on the genome is the query, and the consensus **unit**, one period long,
is the target, so `L` is the period `P`.

| Field | Value |
|---|---|
| `qidx`, `q_start`, `q_len` | The repeat on the genomic sequence. |
| `tidx` | The unit. |
| `t_start` | The unit column the alignment starts in, `1 ≤ t_start ≤ P` (the phase). |
| `t_len` | The number of unit columns the alignment passes through, counting a column again on each pass. |

The copy number is `t_len / P`. A repeat whose unit changes along its length is
written as one record per part, each with its own unit, adjacent on the query
and consecutive in the record stream. BPAF has no field that links records.

Writers **should not** begin or end the alignment with a gap in the query (a
skipped unit column); they should move `t_start` or shorten `t_len` instead.
Writers **should not** write a single query gap of `P` columns or more. Readers
**must** accept both.

#### 4.4.2 Worked example

Unit `ACG` (`P = 3`), query `chr1:101-110` = `CGACGTACAC`:

```
query  : C G A C G T A C - A C
target : C G A C G - A C G A C
column : 2 3 1 2 3   1 2 3 1 2
x      : 2 3 4 5 6   7 8 9 10 11
```

`q_start = 101`, `q_len = 10`, `t_start = 2`, `t_len = 10` (`t_end = 11`), copy
number 10 / 3 = 3.33. CIGAR: `match0 = 5`, pairs `[(−1, 2), (+1, 2)]`.

The record, with `qidx = tidx = midx = 0` and no optional fields, is 15 bytes:

```
0e                      reclen = 14
00 00                   qidx, tidx
65 0a                   q_start = 101, q_len = 10
02 0a                   t_start = 2,   t_len = 10
00                      midx
20                      flags = TARGET_CIRCULAR
02 05 01 02 02 02       cigar: npairs 2, match0 5, (zigzag(−1) = 1, 2), (zigzag(+1) = 2, 2)
```

---

## 5. CIGAR encoding

The CIGAR is the tail of the record body and describes the gap structure of the
alignment as an initial ungapped match run followed by *(indel, match)* pairs.

```
cigar := uleb(npairs) , uleb(match0) , pair[npairs]
pair  := zigzag_uleb(indel) , uleb(match_after)
```

| Field | Encoding | Meaning |
|-------|----------|---------|
| `npairs` | ULEB128 | Number of *(indel, match)* pairs that follow. |
| `match0` | ULEB128 | Length of the leading ungapped match run (≥ 0). |
| `indel` | ZigZag→ULEB128 | Signed gap run (see below). Never 0 in a well-formed pair. |
| `match_after` | ULEB128 | Ungapped match run following this indel (≥ 0). |

Indel sign convention:

- **`indel > 0`** → `indel` gap characters in the **query** (query has `-`,
  target has letters). Under a *query*-referenced CIGAR string this is an
  **insertion** (`I`).
- **`indel < 0`** → `|indel|` gap characters in the **target** (target has `-`,
  query has letters). Under a *query*-referenced CIGAR string this is a
  **deletion** (`D`).

### 5.1 Derived ungapped span lengths

The ungapped letter counts the CIGAR consumes on each side are:

```
query_letters  = match0 + Σ match_after + Σ (−indel for indel < 0)
target_letters = match0 + Σ match_after + Σ ( indel for indel > 0)
```

These must equal the query/target span lengths (§4.1) for reconstruction to
succeed. A reconstructing reader must report a mismatch as an error rather
than clip or pad.

### 5.2 Example

`match0 = 5`, pairs `[(+2, 5), (-3, 2)]` describes:

```
query : XXXXX--YYYYYZZZ...    (2 gaps in query)
target: XXXXXYYYYYYY---VV     (3 gaps in target)
```

As a query-referenced CIGAR string: `5M 2I 5M 3D 2M`.

---

## 6. Tables and footer

### 6.1 String tables

Beginning at `tables_start`, three ULEB128-counted string tables appear
**in this fixed order**:

1. `qids` — query identifiers (indexed by `qidx`).
2. `tids` — target identifiers (indexed by `tidx`).
3. `mats` — scoring-system names (indexed by `midx`).

Each table is:

```
table  := uleb(count) , entry[count]
entry  := uleb(byte_len) , utf8_bytes[byte_len]
```

Identifiers are interned: the first time a writer sees a given string it appends
it to the appropriate table and reuses the assigned index thereafter. An empty
file still writes all three tables (each with `count = 0`).

### 6.2 Sequence-letter tables (extension bit `0x01`, `EXT_SEQUENCES`)

When bit `0x01` of the header `extensions` byte is set, two more tables follow
`mats` immediately, in this fixed order:

4. `qseqs` — query sequence letters, entry *i* belongs to `qids[i]`.
5. `tseqs` — target sequence letters, entry *i* belongs to `tids[i]`.

They use the same framing as the string tables, but each entry holds a packed
sequence instead of UTF-8:

```
table  := uleb(count) , entry[count]
entry  := uleb(byte_len) , seq_entry[byte_len]
```

`qseqs.count` **must** equal `qids.count`, and `tseqs.count` **must** equal
`tids.count`. When the bit is clear, nothing follows `mats` and the file is laid
out exactly as without this section.

An entry with `byte_len = 0` means the letters for that id are **not stored**
in the file; a reader obtains them from an external source, as it would without
the extension. This lets a file embed some sequences and not others, for
example the repeat units or the TE library in `tseqs` but not the genome in
`qseqs`. It is distinct from an empty sequence, which is still written as an
8-byte entry with `runCount = 0` and `maskCount = 0`.

#### What an entry holds

Each stored entry holds the **complete** sequence named by the corresponding id, as
given to the writer (the forward strand), not only the aligned span. Positions
inside an entry are **0-based**, unlike the rest of BPAF. The letter at 1-based
record coordinate `p` is entry position `p − 1`. A record with `ORIENT_C` set
is reconstructed from these letters exactly as it would be from an external
sequence source: take the target span `[t_start, t_end]`, then reverse-complement
it.

Because positions are stored as `uint32`, a sequence in an entry is limited to
2³² − 1 letters.

#### Entry layout

All fixed-width fields are little-endian and unaligned. Fixed-width integers are
used instead of ULEB128 so a reader can binary-search the arrays in place
without first decoding them into memory.

| Field | Type | Meaning |
|---|---|---|
| `runCount` | `uint32` | Number of runs, *n*. |
| `runEnds` | *n* × `uint32` | Exclusive end position of each run, non-decreasing. Run *i* covers `[runEnds[i−1], runEnds[i])`, with `runEnds[−1] = 0`. `runEnds[n−1]` is the sequence length. |
| `runDataEnds` | *n* × `uint32` | Exclusive end of each run's stored letters, counted **separately** for the 2-bit and 4-bit streams (see below). |
| `maskCount` | `uint32` | Number of soft-mask (lower-case) intervals, *m*. |
| `maskStarts` | *m* × `uint32` | 0-based start of each mask interval; ascending, non-overlapping. |
| `maskSizes` | *m* × `uint32` | Length of each mask interval (≥ 1). |
| `twoBitBases` | ⌈*N₂* / 4⌉ bytes | 2-bit stream (§6.2.1). |
| `fourBitBases` | ⌈*N₄* / 2⌉ bytes | 4-bit stream (§6.2.2). |

`byte_len` **must** equal the size of these fields exactly, or be 0 for an entry
that is not stored.

**Runs alternate in kind.** Even-indexed runs (0, 2, 4, …) take their letters
from the 2-bit stream, odd-indexed runs (1, 3, 5, …) from the 4-bit stream. The
first run is always 2-bit. A run may have length 0; this is how a sequence that
starts with an IUPAC letter, or two adjacent 4-bit runs, is expressed.

**`runDataEnds` is a running total per stream.** For an even *i* it counts
2-bit letters stored by runs 0, 2, …, *i*; for an odd *i* it counts 4-bit
letters stored by runs 1, 3, …, *i*. Both totals start at 0. For run *i*:

```
run_len    = runEnds[i]     - (i >= 1 ? runEnds[i-1]     : 0)
data_start =                  (i >= 2 ? runDataEnds[i-2] : 0)
data_len   = runDataEnds[i] - data_start
```

`data_len` **must** be 0 when `run_len` is 0, and otherwise `1 ≤ data_len ≤
run_len`. When `data_len < run_len` the stored letters repeat cyclically to fill
the run: position *k* of the run (0 ≤ *k* < `run_len`) holds stored letter
`data_start + (k mod data_len)`. Writers **should** use this only for a 4-bit
run of a single repeated letter (such as a run of `N`) with `data_len = 1`.
Readers **must** accept any valid `data_len`.

*N₂* is `runDataEnds` at the last even index (0 if `runCount` is 0). *N₄* is
`runDataEnds` at the last odd index (0 if `runCount` < 2).

**Soft-masking** is applied last and to either kind of run. Every position
inside a mask interval decodes to the lower-case form of its letter. Letters are
stored upper-case in both streams.

#### 6.2.1 Two-bit stream

```
A = 00    C = 01    G = 10    T = 11
```

Letters are packed four per byte with the **first letter in the most-significant
bits**. The letters of all 2-bit runs are concatenated without padding between
runs, so a run can begin in the middle of a byte. Unused bits in the last byte
are written as 0.

#### 6.2.2 Four-bit stream

```
A = 0000   C = 0001   G = 0010   T = 0011
B = 0100   D = 0101   H = 0110   K = 0111
M = 1000   N = 1001   R = 1010   S = 1011
V = 1100   W = 1101   X = 1110   Y = 1111
```

Letters are packed two per byte, the **first letter in the high nibble**. As
with the 2-bit stream, runs are concatenated without padding, and an unused low
nibble in the last byte is written as 0. `A`, `C`, `G` and `T` are encodable
here, but writers **should** put them in 2-bit runs except inside a short
IUPAC stretch where splitting runs would cost more.

A letter not in this table (for example `U`, `-`, `*`) cannot be stored, and a
writer **must** reject the sequence rather than substitute a different letter.

#### 6.2.3 Decoding an entry

```
pos = 0
for i in 0 .. runCount-1:
    run_len    = runEnds[i] - pos
    data_start = (i >= 2) ? runDataEnds[i-2] : 0
    data_len   = runDataEnds[i] - data_start
    for k in 0 .. run_len-1:
        j = data_start + (k mod data_len)
        if i is even: out[pos+k] = "ACGT"[ 2-bit letter j of twoBitBases ]
        else:         out[pos+k] = "ACGTBDHKMNRSVWXY"[ 4-bit letter j of fourBitBases ]
    pos = runEnds[i]
for each (s, z) in zip(maskStarts, maskSizes):
    lowercase out[s .. s+z-1]
```

#### 6.2.4 Worked example

The 18-letter sequence `ACGTNNNNNNNNRYacgt` is encoded as five runs: `ACGT`
(2-bit), eight `N`s stored once (4-bit, `data_len = 1`), an empty 2-bit run
that separates the two 4-bit runs, `RY` (4-bit), and `ACGT` (2-bit), with one
mask interval over the last four letters.

| Run | Kind | Positions | `runEnds` | `runDataEnds` | Stored |
|---|---|---|---|---|---|
| 0 | 2-bit | 0–3 | 4 | 4 | `ACGT` |
| 1 | 4-bit | 4–11 | 12 | 1 | `N` |
| 2 | 2-bit | (empty) | 12 | 4 | — |
| 3 | 4-bit | 12–13 | 14 | 3 | `RY` |
| 4 | 2-bit | 14–17 | 18 | 8 | `ACGT` |

The entry is 60 bytes (`byte_len = 60`):

```
05 00 00 00                                       runCount = 5
04 00 00 00 0c 00 00 00 0c 00 00 00 0e 00 00 00
12 00 00 00                                       runEnds = 4 12 12 14 18
04 00 00 00 01 00 00 00 04 00 00 00 03 00 00 00
08 00 00 00                                       runDataEnds = 4 1 4 3 8
01 00 00 00                                       maskCount = 1
0e 00 00 00                                       maskStarts = 14
04 00 00 00                                       maskSizes = 4
1b 1b                                             2-bit: ACGT ACGT
9a f0                                             4-bit: N R Y (pad)
```

### 6.3 Footer (13 bytes)

| Size | Field | Meaning |
|------|-------|---------|
| 8 | `tables_start` | `uint64` LE — absolute offset of the string tables. |
| 5 | `MAGIC` | Trailing `"BPAF\x01"` signature. |

The trailing `MAGIC` and the `tables_start` pointer let a reader validate the
file and locate the tables via a footer walk-back without scanning records
first.

---

## 7. Versioning and extensions

BPAF distinguishes three independent kinds of change, and they have **different
compatibility contracts**:

### 7.1 `version` — breaking, not backward compatible

The `version` byte identifies the record/table layout. A change to `version`
signals a layout that **older parsers are not expected to read**. Bumping the
version is the mechanism for incompatible changes — reordering fields, changing
an encoding, redefining a field's meaning, etc.

A conforming reader **must reject** any file whose `version` it does not
explicitly implement, rather than attempt a best-effort parse. Do not
assume forward compatibility across versions.

### 7.2 `extensions` — additive, backward compatible

The `extensions` byte is a bitfield describing optional additions **within a
given version**. Extensions are expected to be **backward compatible**: a parser
that does not understand an extension bit can still read every field it already
knows about.

To preserve this, extensions add data in ways that do not disturb the existing
layout — most commonly by appending **additional tables after the existing
ones**, between the last defined table and the footer. Data must not be appended after
the footer, because readers locate the footer from the last 13 bytes of the
file. The guiding rule for implementers is:

> **Parse only what you need/expect.** A reader should consume exactly the
> fields defined for the `version` it implements and the `extensions` it
> recognizes, and must tolerate the presence of extension data it does not
> recognize (e.g. trailing bytes) without failing.

Readers should not treat unknown `extensions` bits as fatal.

#### Extension registry

This document is the registry for `extensions` bits. A bit is assigned by
changing this table, not by an implementation choosing one on its own.

| Bit | Mask | Name | Defined in | Tables | Adds |
|---|---|---|---|---|---|
| 0 | `0x01` | `EXT_SEQUENCES` | §6.2 | 2 | `qseqs` and `tseqs`, after `mats`. |
| 1–7 | — | unassigned | — | — | — |

Extension tables appear in bit order: the tables for a set bit *b* follow
those of every set bit below *b*. Every extension table uses the standard
`uleb(count), entry[count]` framing with ULEB128-length-prefixed entries, so a
reader that implements bit *b* can skip the tables of lower bits without
understanding them, given the table counts listed in this registry.

### 7.3 Record `flags` bits — must be understood

A new record flag bit (§4.2) is the third kind of change. It leaves the record
layout alone but can change what existing fields mean, so a reader cannot
ignore it. A reader that does not implement a flag bit cannot use the records
that set it (§4.2), but reads every other record, and every file that does not
use the bit, as before. No `version` change and no `extensions` bit is involved.

A change that adds a field to the record body, or moves one, is a layout change
and needs a new `version`.

| Bit | Mask | Name | Added | Defined in |
|---|---|---|---|---|
| 0–4 | `0x1F` | `ORIENT_C`, `HAS_SCORE`, `HAS_EVAL`, `HAS_DIV`, `HAS_BITSCORE` | 2026-07 | §4.2 |
| 5 | `0x20` | `TARGET_CIRCULAR` | 2026-11 | §4.4 |
| 6–7 | — | unassigned | — | — |

---

## 8. Reading algorithm

```
1. Read and verify MAGIC at offset 0.  Reject if absent.
2. Ensure the file is long enough for header + footer.
3. Verify the trailing MAGIC (last 5 bytes).
4. version    = byte[5];  reject if version != 0 (or an unimplemented value).
   extensions = byte[6];  ignore unrecognized bits.
5. tables_start = uint64_le(bytes[-13:-5]);  bounds-check
   (7 <= tables_start <= len - 13).
6. Read the qids, tids, mats tables at tables_start.
   If extensions & 0x01 and the letters are wanted, read the qseqs and tseqs
   tables that follow (§6.2); otherwise ignore any bytes after mats.
7. i = 7  (end of header).
   While i < tables_start:
        reclen, i = uleb(data, i)
        decode the record body in [i, i+reclen)   (or skip it)
            if flags has a bit this reader does not implement:
                report an error or skip the record (§4.2)
        i += reclen
```

---

## 9. Minimal file (empty stream)

The smallest valid BPAF file contains no records and three empty tables:

```
"BPAF\x01"          5   header MAGIC
00                  1   version = 0
00                  1   extensions = 0
00                  1   qids: count = 0
00                  1   tids: count = 0
00                  1   mats: count = 0
07 00 00 00 00 00 00 00   8   tables_start = 7
"BPAF\x01"          5   footer MAGIC
```

Total: 23 bytes; `tables_start = 7` points at the first table-count byte, which
directly follows the 7-byte header.

---

## 10. Implementations

| Implementation | Language | Read | Write | `EXT_SEQUENCES` | `TARGET_CIRCULAR` |
|---|---|---|---|---|---|
| `bpaf-format` crate (this repository) | Rust | yes | yes | tolerated, not decoded | read, written, reconstructed |
| `telib/formats/bpaf.py` in [RMSK-Proto](https://github.com/Dfam-consortium/RMSK-Proto) | Python | yes | yes | tolerated, not decoded | not implemented; flag bits not checked (see note) |
| `src/formats/bpaf.rs` in [aurora](https://github.com/TravisWheelerLab/aurora) | Rust | yes | no | decoded (see note) | not implemented; record rejected |

"Tolerated" means the reader ignores the extra tables and reads the rest of the
file normally.

Note: as of November 2026, the Python codec does not check for flag bits it
does not implement, so it returns a `TARGET_CIRCULAR` record with its wrapped
target coordinates as if they were linear. §4.2 requires it to reject or skip
such a record.

Note: as of November 2026, aurora's sequence-entry decoder reads `runCount`
from every entry and does not yet handle an entry with `byte_len = 0` (§6.2).

Note: as of November 2026, aurora's sequence-entry decoder handles only entries
made of a single 2-bit run (pure `ACGT`, any case). Entries containing 4-bit runs
do not decode correctly. Use the worked example in §6.2.4 as a test vector.

The Python fixtures in `tests/fixtures/` of this repository are produced by the
Python codec and are read back byte-for-byte by the Rust crate.

---

## 11. Document history

| Date | Change |
|---|---|
| 2026-07 | Version 0 written alongside the Python codec in RmAlign (now RMSK-Proto). |
| 2026-09 | Sequence-letter extension drafted in aurora (`specs/bpaf-extended.md`). |
| 2026-11 | Spec moved to the `bpaf-format` repository as the canonical copy. Extension merged as `EXT_SEQUENCES` (§6.2), with its open points settled: run and data-end semantics, zero-length runs, bit-contiguous packing, whole-sequence entries, table counts, and a worked example. Extension-bit registry added (§7.2). |
| 2026-11 | `TARGET_CIRCULAR` record flag added (bit 5, §4.4), with the tandem repeat convention and a worked example. Reader behaviour for unimplemented flag bits made normative (§4.2, §7.3). `EXT_SEQUENCES` entries with `byte_len = 0` defined as not stored (§6.2). |
