# BPAF — Binary Pairwise Alignment Format, Version 1 (draft)

This document specifies the on-disk layout of **BPAF version 1**. It is a
draft: the layout is implemented in this repository and may still change
before release. Open points are listed in §14.

A BPAF file holds pairwise alignments between *query* and *target* sequences.
Each alignment is stored as coordinates and a gap list, not as aligned rows;
the rows are rebuilt from the sequences. Sequences may be nucleotide or
protein, on either side. The file can also hold the sequences themselves, in
whole or in part.

Version 1 is a build-and-read format: a file is written once, front to back,
and then read. Version 0 files (`docs/bpaf-format-v0.md`) are not readable as
version 1; §13 lists the differences.

---

## 1. Conventions

| Concept | Rule |
|---|---|
| Byte order | Fixed-width numbers are **little-endian**. |
| `uleb(x)` | Unsigned integer as **ULEB128** (§1.1). |
| `zigzag(x)` | Signed integer, **ZigZag**-mapped, then ULEB128 (§1.2). |
| Floats | IEEE-754 little-endian, `float32` or `float64` as noted. |
| `string` | `uleb(byte count)`, then that many bytes of UTF-8. No terminator. |
| Coordinates | **1-based, closed** intervals, on the forward strand of each sequence. |
| Offsets | Absolute byte offsets from the start of the file. |
| `crc32` | CRC-32 as used by gzip and PNG (polynomial `0xEDB88320`, reflected), stored as `uint32`. |

**Must**, **must not**, **should** and **may** are used as in RFC 2119.

### 1.1 ULEB128

Seven bits per byte, least-significant group first; the high bit (`0x80`) is
set on every byte except the last.

```
encode(x):                       decode(buf, i):
  while x >= 0x80:                 shift, val = 0, 0
    emit((x & 0x7F) | 0x80)        loop:
    x >>= 7                          b = buf[i]; i += 1
  emit(x & 0x7F)                     val |= (b & 0x7F) << shift
                                     if (b & 0x80) == 0: return val, i
                                     shift += 7
```

Values are at most 64 bits.

### 1.2 ZigZag

```
zigzag(n)   = (n << 1)        if n >= 0
              (-n << 1) - 1   if n < 0
unzigzag(z) = (z >> 1) ^ -(z & 1)
```

so `0→0, -1→1, 1→2, -2→3, 2→4, …`.

---

## 2. File layout

```
file := header , block* , letters* , tail , footer
```

| Part | Section | Content |
|---|---|---|
| header | §3 | Magic, version. 7 bytes. |
| blocks | §4 | The records, a few thousand per block, each block optionally compressed. |
| letters | §7 | Stored sequence letters, one run of bytes per stored sequence. |
| tail | §8 | Scoring-system names, the two sequence tables, the block index, the tag dictionary, the origin fields, metadata and sections. |
| footer | §9 | Offset of the tail, magic. 13 bytes. |

A reader starts from the footer, reads the tail, and from the tail's block
index reaches any block without reading the others.

---

## 3. Header (7 bytes)

| Offset | Size | Field | Value |
|---|---|---|---|
| 0 | 5 | `magic` | `42 50 41 46 01` (`"BPAF"`, `0x01`) |
| 5 | 1 | `version` | `1` |
| 6 | 1 | `reserved` | `0` |

The magic is the same in every version. `version` identifies the layout. A
reader **must** refuse a file whose `version` it does not implement, and a
version 1 reader **must** refuse a file whose `reserved` byte is not 0.

---

## 4. Blocks

```
block := codec:u8 , delta:u8 , uleb(n_records) , uleb(raw_len) , uleb(stored_len) ,
         bytes[stored_len] , crc32
raw   := ( uleb(reclen) , body[reclen] ){n_records}
```

| Field | Meaning |
|---|---|
| `codec` | How `bytes` is stored (§4.1). |
| `delta` | Which leading fields are stored as differences (§4.2). |
| `n_records` | Number of records in the block, at least 1. |
| `raw_len` | Length of `raw`, the block's content before compression. At most 2³⁰. |
| `stored_len` | Length of `bytes`. |
| `crc32` | Over the block from `codec` to the last of `bytes`. |

A reader **must** compare `crc32` before using a block and refuse the block if
it differs. Records keep the order in which they were written; record numbers
count from 0 across blocks.

A writer chooses how many records go in a block. 4,096 is the default of the
reference writer; the block size has little effect on file size.

### 4.1 Codecs

| `codec` | Meaning |
|---|---|
| 0 | `bytes` is `raw`. `stored_len` equals `raw_len`. |
| 1 | `bytes` is one Zstandard frame that decompresses to `raw`. |

A reader **must** refuse a block with a codec it does not implement. A writer
**should** store a block with codec 0 when compression does not make it
smaller.

### 4.2 The `delta` byte

Each record begins with four leading fields: `qidx`, `q_start`, `tidx`,
`t_start` (§5.1). For each of them, one bit of `delta` says how the whole
block stores it.

| Bit | Mask | Field |
|---|---|---|
| 0 | `0x01` | `qidx` |
| 1 | `0x02` | `q_start` |
| 2 | `0x04` | `tidx` |
| 3 | `0x08` | `t_start` |
| 4–7 | | Must be 0. A reader **must** refuse a block with any of them set. |

Bit clear: the field is `uleb(value)`.

Bit set: the field is `zigzag(value − base)`, where `base` is

| Field | `base` |
|---|---|
| `qidx` | `qidx` of the previous record in the block |
| `q_start` | `q_start` of the previous record if this record has the same `qidx`, otherwise 0 |
| `tidx` | `tidx` of the previous record in the block |
| `t_start` | `t_start` of the previous record if this record has the same `tidx`, otherwise 0 |

For the first record of a block every `base` is 0. Fields are decoded in body
order, so the record's own `qidx` is known before its `q_start`, and its
`tidx` before its `t_start`.

The difference is computed modulo 2⁶⁴ and the resulting 64 bits are read as a
signed two's-complement number, which is then ZigZag-mapped. A reader
recovers the field as `base + unzigzag(z)` modulo 2⁶⁴.

Differences are signed, so they are valid for records in any order. They save
space when neighbouring records lie on the same sequence at nearby positions.
A writer **should** choose each bit per block by computing the field's total
size both ways and setting the bit only when differences are smaller.

---

## 5. Records

### 5.1 Body

```
body := qidx , q_start , tidx , t_start ,          leading fields (§4.2)
        uleb(q_len) , uleb(t_len) , uleb(midx) , uleb(flags) ,
        [score] , [evalue] , [divergence] , [bit_score] , [tags] ,
        gaplist
```

| Field | Meaning |
|---|---|
| `qidx` | Index of the query sequence in the query table (§8.2), from 0. |
| `q_start` | First query position of the alignment, ≥ 1. |
| `tidx` | Index of the target sequence in the target table. |
| `t_start` | First target position, ≥ 1, on the forward strand. |
| `q_len`, `t_len` | Number of positions spanned on each sequence, ≥ 1. The ends are `q_start + q_len − 1` and `t_start + t_len − 1`. |
| `midx` | Index into the scoring-system names (§8.1). |
| `flags` | §5.2. |
| `gaplist` | §6. |

`reclen` is the length of the body, so a reader can skip a record without
decoding it. Positions on a nucleotide sequence count bases; positions on a
protein count residues.

### 5.2 `flags`

| Bit | Mask | Name | Meaning |
|---|---|---|---|
| 0 | `0x01` | `ORIENT_C` | The alignment is to the reverse complement of one sequence (§5.5). |
| 1 | `0x02` | `HAS_SCORE` | A `score` field is present. |
| 2 | `0x04` | `HAS_EVAL` | An `evalue` field is present. |
| 3 | `0x08` | `HAS_DIV` | A `divergence` field is present. |
| 4 | `0x10` | `HAS_BITSCORE` | A `bit_score` field is present. |
| 5 | `0x20` | `SCORE_INT` | With `HAS_SCORE`: the score is a varint, not a `float32`. |
| 6 | `0x40` | `HAS_TAGS` | Tags are present (§5.4). |
| 7 and up | | | Must be 0. |

A record with any other bit set is an error (§12). A reader **must** report
it and **must not** decode the record or pass over it silently.

### 5.3 Optional fields

Present fields follow `flags` in this order.

| Flag | Field | Encoding |
|---|---|---|
| `HAS_SCORE` without `SCORE_INT` | `score` | `float32` |
| `HAS_SCORE` with `SCORE_INT` | `score` | `zigzag(score)` |
| `HAS_EVAL` | `evalue` | `float64` |
| `HAS_DIV` | `divergence` | `uint16` |
| `HAS_BITSCORE` | `bit_score` | `float32` |

A reader presents `score` as one number either way. A writer **should** use
`SCORE_INT` when the score is a whole number of magnitude below 2²⁴, which a
`float32` holds exactly. `SCORE_INT` without `HAS_SCORE` **must not** be
written.

`divergence` is the divergence of the two aligned sequences in hundredths of
a percent: 32.51% is stored as 3251. A writer rounds to the nearest hundredth.
A value above 655.35% does not fit, and the field **must** then be left out.
This version does not say how the divergence is measured (a plain mismatch
rate or a corrected distance such as Kimura's); a producer **should** name its
measure under the metadata key `divergence` (§8.6).

### 5.4 Tags

```
tags  := uleb(count) , ( uleb(tag_number) , value ){count}
```

`tag_number` indexes the tag dictionary (§8.4), which gives the tag's name and
type. The type decides the encoding of `value`:

| Type | `value` |
|---|---|
| 0, integer | `zigzag(value)` |
| 1, float | `float32` |
| 2, text | `string` |

A tag name has one type for the whole file. A record without tags has
`HAS_TAGS` clear and stores nothing for them. Tags are kept in the order
written. A record **should not** carry the same tag twice.

### 5.5 Alphabets, units and strand

Each sequence has an alphabet in its table entry (§8.2): nucleotide, protein,
or unknown. The two alphabets of a record decide how its gap list is counted.

| Query | Target | Gap-list unit | `ORIENT_C` complements |
|---|---|---|---|
| nucleotide or unknown | nucleotide or unknown | one letter | the target |
| protein | protein | one residue | (must be clear) |
| nucleotide | protein | one nucleotide; a residue counts 3 | the query |
| protein | nucleotide | one nucleotide; a residue counts 3 | the target |
| protein | unknown | (invalid) | |
| unknown | protein | (invalid) | |

A record that pairs a protein with a sequence of unknown alphabet **must
not** be written, and neither may a record between two proteins with
`ORIENT_C` set. A reader **must** refuse both.

With `ORIENT_C` set, the complemented sequence's span is still given by its
start and length on the forward strand. Its letters are taken from that span
and then reverse-complemented; the other sequence is read forward.

Only one sequence of a record can be complemented, and which one is fixed by
the table above. An alignment reported with the other sequence complemented
is stored by reverse-complementing both sides: the gap list is reversed and
the complemented side changes.

### 5.6 Circular targets

A target whose table entry is marked circular (§8.2) is read as a circle of
length `L`, its length. `t_start` **must** satisfy `1 ≤ t_start ≤ L`; `t_len`
may exceed `L`. Target position `x` refers to letter

```
column(x) = ((x − 1) mod L) + 1
```

The gap list is applied as for any other record. A circular target **must**
have `HAS_LENGTH`, whether or not its letters are stored. For a target not
marked circular, `t_start + t_len − 1` **must not** exceed its length.

With `ORIENT_C` set, the letters at positions `t_start .. t_start + t_len − 1`
are taken forward around the circle as above, and that string is then
reverse-complemented. `t_start` stays the first position on the forward
strand.

In a file sorted by target (§8.3), the end of a record on a circular target
is still `t_start + t_len − 1` for `reach` and for region lookup, even where
that exceeds `L`. A lookup therefore selects by `t_start` and the unwrapped
span, not by the letters of the circle a record passes over. To find every
record that touches given positions of a circular target, a reader takes all
records on that target.

Tandem repeats are stored this way: the repeat unit is the target, stored
once, and each record's target span runs around it as many times as the copy
does. Appendix A gives the convention in full.

---

## 6. Gap list

```
gaplist := uleb(npairs) , uleb(match0) , ( zigzag(indel) , uleb(match_after) ){npairs}
```

The alignment is an ungapped run of `match0` columns, then `npairs` gaps, each
followed by an ungapped run of `match_after` columns. A run may be 0. `indel`
is never 0.

- `indel > 0`: a gap of `indel` in the **query** row; the target has letters.
- `indel < 0`: a gap of `−indel` in the **target** row; the query has letters.

The gap list accounts for

```
query_units  = match0 + Σ match_after + Σ (−indel for indel < 0)
target_units = match0 + Σ match_after + Σ ( indel for indel > 0)
```

and these **must** equal `q_len` and `t_len`, each multiplied by 3 if that
sequence is the protein in a nucleotide/protein record (§5.5). A reader that
rebuilds rows **must** report a mismatch and not clip or pad.

Example: `match0 = 5`, pairs `(+2, 5)`, `(−3, 2)`:

```
query : XXXXX--YYYYYZZZVV
target: XXXXXYYYYYYY---VV
```

### 6.1 Nucleotide/protein records

Runs and gaps are in nucleotides. An ungapped run of `3k` aligns `k` codons
to `k` residues. A gap of `3k` is `k` residues or `k` codons missing from one
side. A run or gap that is not a multiple of 3 is a frameshift.

The nucleotide side is translated in the frame that begins at the first base
of its span (after complementing, if `ORIENT_C` is set). This version records
no genetic code; the standard code is assumed (§14).

---

## 7. Stored letters

The letters of a sequence may be stored in the file. Each stored sequence
occupies one run of bytes between the end of the last block and the tail,
located by its table entry (§8.2). Letters are those of the forward strand.

The letters area has no checksum and a stored sequence has no digest. A digest
(§8.2) ties a name to a sequence held elsewhere; a sequence held in the file
needs no such tie.

### 7.1 A whole nucleotide sequence

Positions inside an entry are **0-based**. The letter at coordinate `p` is
entry position `p − 1`. Positions are `uint32`, so an entry holds at most
2³² − 1 letters.

#### 7.1.1 Entry layout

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
| `twoBitBases` | ⌈*N₂* / 4⌉ bytes | 2-bit stream (§7.1.2). |
| `fourBitBases` | ⌈*N₄* / 2⌉ bytes | 4-bit stream (§7.1.3). |

`byte_len` (§8.2) **must** equal the size of these fields exactly.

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

#### 7.1.2 Two-bit stream

```
A = 00    C = 01    G = 10    T = 11
```

Letters are packed four per byte with the **first letter in the most-significant
bits**. The letters of all 2-bit runs are concatenated without padding between
runs, so a run can begin in the middle of a byte. Unused bits in the last byte
are written as 0.

#### 7.1.3 Four-bit stream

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

A letter not in this table (for example `U`, `-`, `*`) cannot be stored. A
program that converts sequences from another source **must not** replace,
drop or otherwise reinterpret such a letter, because the stored sequence would
then no longer correspond to the same sequence held elsewhere. It rejects the
sequence instead.

#### 7.1.4 Decoding an entry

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

#### 7.1.5 Worked example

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

The entry is 60 bytes:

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

### 7.2 A whole protein sequence

One byte per residue: an ASCII letter (either case) or `*`. The entry's length
is the sequence's length.

### 7.3 Stretches of a sequence

A table entry marked partial (§8.2) stores only some stretches of its
sequence, such as those that appear in alignments.

```
partial := uleb(n) , ( uleb(gap) , uleb(len) ){n} , whole
```

The first stretch starts at coordinate `gap + 1`, so `gap = 0` puts it at the
first letter of the sequence. Each later stretch starts `gap` letters after
the last letter of the one before: if that stretch ends at coordinate `e`,
the next starts at `e + gap + 1`. Each is `len` letters long, `len ≥ 1`.
Stretches are therefore in order and do not overlap. `whole` is a §7.1 or §7.2 entry holding
the letters of all stretches end to end; its length **must** equal the sum of
the `len` values.

A span can be read only if it lies inside one stretch. A writer **should**
merge stretches that touch. A partial entry says nothing about the length of
the sequence, which comes only from the table. No stretch may run past a
recorded length.

---

## 8. Tail

```
tail := codec:u8 , uleb(raw_len) , uleb(stored_len) , bytes[stored_len] , crc32
raw  := names , seqtable , seqtable , index , tagdict , origin , meta , sections
```

The tail is stored like a block (§4, §4.1) without `delta` and `n_records`.
`crc32` covers it from `codec` to the last of `bytes`; a reader **must**
refuse the file if it differs. The first `seqtable` is for queries, the second
for targets.

### 8.1 Scoring-system names

```
names := uleb(count) , string{count}
```

A record's `midx` selects one. A record with no known scoring system uses the
name `unknown.scoring_system`.

### 8.2 Sequence tables

```
seqtable := uleb(count) , entry{count}
entry    := string(name) , uleb(kind) , [uleb(length)] , [md5:16 bytes] ,
            [uleb(letters_offset) , uleb(byte_len)]
```

Names are unique within a table. The same name may appear in both tables; the
two entries are separate sequences as far as the file is concerned.

| `kind` bits | Mask | Name | Meaning |
|---|---|---|---|
| 0–1 | `0x03` | alphabet | 0 unknown, 1 nucleotide, 2 protein. 3 is invalid. |
| 2 | `0x04` | `CIRCULAR` | Target coordinates on this sequence wrap (§5.6). Targets only. |
| 3 | `0x08` | `HAS_LENGTH` | `length` is present: bases or residues. |
| 4 | `0x10` | `HAS_MD5` | `md5` is present. |
| 5 | `0x20` | `HAS_LETTERS` | `letters_offset` and `byte_len` are present (§7). |
| 6 | `0x40` | `PARTIAL` | With `HAS_LETTERS`: the stored letters are stretches (§7.3). |
| 7 | `0x80` | `LENGTH_STATED` | With `HAS_LENGTH`: see below. |
| 8 and up | | | Must be 0. A reader **must** refuse an entry with any of them set. |

`kind` is a varint, so an entry with `LENGTH_STATED` takes two bytes for it
(`0x89` is written `89 01`).

**`md5`** is the MD5 of the sequence's letters in upper case, with no line
breaks or other characters (the `M5` value of SAM). It lets a reader confirm
that an external sequence file holds the sequence the alignments were made
against. A writer **should** record it, with the length, whenever it has the
whole sequence and does not store it. It **should not** be written for a
sequence stored whole.

**`LENGTH_STATED`** says where `length` came from. Clear: the writer counted
the letters of the sequence itself. Set: the writer copied a length reported
by the source of the alignments and did not see the sequence. A stated length
is less reliable: alignment reports are known to state different lengths for
one sequence. A writer **must not** record a stated length when its source
gives more than one value for the sequence.

`letters_offset` and `letters_offset + byte_len` **must** lie between the end
of the last block (the end of the header in a file with no blocks) and the
start of the tail. A reader **must** refuse an entry that does not.

Some bits depend on others. The following **must not** be written, and a
reader **must** refuse a file that has any of them:

- `LENGTH_STATED` without `HAS_LENGTH`
- `PARTIAL` without `HAS_LETTERS`
- `CIRCULAR` without `HAS_LENGTH` (§5.6)
- `CIRCULAR` on an entry of the query table

### 8.3 Block index and sort order

```
index := sort:u8 , uleb(count) ,
         ( uleb(offset) , uleb(n_records) ,
           [ uleb(first_idx) , uleb(first_start) , uleb(last_idx) , uleb(reach) ] ){count}
```

One entry per block, in file order. `offset` is where the block begins and
`n_records` repeats the block's own count. Offsets **must** increase from
entry to entry.

| `sort` | Meaning |
|---|---|
| 0 | No order is claimed. The bracketed fields are absent. |
| 1 | Records are in order of `qidx`, then `q_start`. The bracketed fields describe the query side. |
| 2 | Records are in order of `tidx`, then `t_start`. The bracketed fields describe the target side. |

"In order" means that for each record, the pair (sequence index, start) is not
less than the previous record's. Sequence indexes follow table order, so a
sorted file lists each sequence's records together.

A writer **must not** write 1 or 2 unless it has checked every record. A file
in both orders is written as 1. A reader **must** refuse any other value.

For a sorted file, with *side* meaning the sorted side:

| Field | Meaning |
|---|---|
| `first_idx`, `first_start` | Sequence index and start of the block's first record. |
| `last_idx` | Sequence index of the block's last record. |
| `reach` | The largest end position among all records on sequence `last_idx` from the start of the file to the end of this block. |

To find the records overlapping positions `a..b` of sequence `s` (index `i`):

1. Take the first block whose (`last_idx`, `reach`) is not less than (`i`, `a`).
   These pairs never decrease from block to block, so a binary search finds it.
2. Read blocks from there until one whose (`first_idx`, `first_start`) is
   greater than (`i`, `b`).
3. Keep the records on `s` whose start is ≤ `b` and whose end is ≥ `a`.

### 8.4 Tag dictionary

```
tagdict := uleb(count) , ( string(name) , type:u8 ){count}
```

`type` is 0, 1 or 2 (§5.4). A name appears once. A reader **must** refuse any
other type.

### 8.5 Origin

These fields say how the file's sequence information was obtained, so that a
reader can tell a file built from alignments alone from one built and checked
against the original sequences.

```
origin := bits:u8 , [string(query_file)] , [string(target_file)] ,
          [ uleb(matched) , uleb(masked) , uleb(differed) , uleb(no_sequence) ]
```

| Bit | Mask | Present field |
|---|---|---|
| 0 | `0x01` | `query_file`: name of the file the query sequences were read from. |
| 1 | `0x02` | `target_file`: likewise for the targets. |
| 2 | `0x04` | The row check, below. |
| 3–7 | | Must be 0. |

A file name is for people to read. A writer **should** store the name without
its directory.

**Row check.** Present when the writer rebuilt each alignment from the
original sequences and compared it with the aligned rows shown by the source
of the alignments. The four counts add up to the number of alignments
compared or attempted:

| Count | Alignments |
|---|---|
| `matched` | whose rebuilt rows equal the source's (letter case ignored) |
| `masked` | that differ only where the source shows a masked letter (`N` or `X`) in place of a query letter |
| `differed` | that differ in any other way |
| `no_sequence` | not compared because a sequence was not supplied |

When the row check is absent, the alignments were not compared with their
sequences.

Together with the per-sequence bits of §8.2 this gives a reader:

| Question | Where |
|---|---|
| Is this length counted or only stated? | `LENGTH_STATED` |
| Is this sequence stored whole or in stretches? | `PARTIAL` |
| Can an external file be confirmed as the right sequence? | `HAS_MD5` |
| Were the alignments checked against the sequences? | row check |

### 8.6 Metadata

```
meta := uleb(count) , ( string(key) , string(value) ){count}
```

Free text for people and tools: the program that wrote the file, its
parameters, the name of the source file. Keys are unique. Nothing in the
metadata changes how the file is decoded.

Any key may be used. So that tools agree, a writer **should** use these names
for these things:

| Key | Value |
|---|---|
| `program` | Name and version of the program that wrote the file. |
| `command` | The program's command line. Optional: it can hold full paths and user names. |
| `divergence` | What the `divergence` field of the records measures (§5.3), for example `kimura`. |

### 8.7 Sections

```
sections := uleb(count) , ( uleb(id) , uleb(len) , bytes[len] ){count}
```

Room for later additions to the tail. Each section has a number assigned by
this specification and `len` bytes of content. Version 1 assigns no numbers,
and a version 1 writer writes `count = 0`.

A reader **must** skip a section whose `id` it does not know, using `len`. A
section therefore cannot change the meaning of anything else in the file: a
file read without it must still be read correctly. A change that cannot meet
this needs a new `version` (§12). An `id` appears at most once. The tail's raw
bytes end with the last section; a reader **must** refuse a tail with bytes
after it.

---

## 9. Footer (13 bytes)

| Size | Field | Meaning |
|---|---|---|
| 8 | `tail_start` | `uint64`: offset of the tail's `codec` byte. |
| 5 | `magic` | `42 50 41 46 01` |

The tail ends where the footer begins. A file that does not end with the
magic is incomplete.

---

## 10. Reading

1. Check the header and the trailing magic.
2. Read `tail_start` from the footer. Check the tail's `crc32`, decompress it
   if needed, and decode it.
3. To read every record, take the blocks in index order. For each: check its
   `crc32`, decompress, then decode `n_records` records, carrying the leading
   fields from one record to the next (§4.2).
4. To read record number `n`, find its block from the running sum of
   `n_records`. Within the block, earlier records need only their leading
   fields decoded; `reclen` skips the rest.
5. To read a region of a sorted file, use §8.3.
6. To rebuild rows, take each sequence's span from the stored letters (§7) or
   from an external source, complement as §5.5 says, and apply the gap list.
   When using an external source, compare its length and MD5 with the table
   first.

The tail is at the end of the file, so a file cannot be decoded from a stream
that is read once from the front.

---

## 11. Writing

- **Sort order.** A writer **should** write records sorted by query or by
  target (§8.3), preferably the side with the longer sequences. Sorted
  records make the differences of §4.2 small and let readers look up regions.
  A writer that cannot sort writes `sort = 0`; the file is otherwise the same.
- **Table order.** A sequence's index is its place in the table, and sort
  order follows indexes. The reference writer numbers sequences in order of
  first use.
- **Compression.** Zstandard level 3 is the reference default. Higher levels
  give a few percent for considerably more time.
- **Lengths and digests.** When the original sequences are available, record
  each length and MD5 (or store the sequence), and run the row check (§8.5).
  When they are not, record lengths the source states consistently, marked
  `LENGTH_STATED`, and optionally store the aligned stretches (§7.3).
- **Letters taken from aligned rows.** Rows may show a masked letter (`N`,
  `X`) where the sequence has another letter. When two alignments cover a
  position, a real letter is preferred to a masked one. If they show two
  different real letters, the sequence is not stored.

---

## 12. Versions and unknown values

Every value a version 1 reader does not know is an error: `version`, a
non-zero `reserved` byte, a `codec`, a `delta` bit, a `flags` bit, a `kind`
bit, alphabet 3, a `sort` value, a tag `type`, an `origin` bit. A reader
reports the error and does not guess. A change that adds any such value needs
a new `version`.

Three things can be added without one, because a reader that does not know
them still reads the file correctly: a tag (§5.4), a metadata key (§8.6) and a
tail section (§8.7). `flags` and `kind` are varints, so a later version has
bits to assign.

---

## 13. Differences from version 0

| | Version 0 | Version 1 |
|---|---|---|
| Records | one stream | blocks, each optionally Zstandard-compressed, with an index |
| Leading fields | plain | plain or differences, per block and field |
| Checksums | none | CRC-32 per block and on the tail |
| Alphabets | nucleotide | nucleotide and protein, including nucleotide/protein alignments |
| Sequence names | three string tables | one table per side with alphabet, length, MD5 and letters |
| Stored letters | optional extension, whole sequences | part of the format; whole sequences or stretches |
| Circular target | a flag on each record | a property of the target sequence |
| Score | `float32` | `float32`, or a varint for whole numbers |
| `flags` | one byte | a varint |
| Tags | none | named, typed values per record |
| Sort order, region lookup | none | recorded and usable when the file is sorted |
| Origin of sequence information | not recorded | §8.5 |
| Extension bits in the header | yes | none; the byte is reserved. Later additions go in tail sections (§8.7) |

The gap list (§6) and the nucleotide letter encoding (§7.1) are unchanged.

---

## 14. Open points

These are not settled and may change the layout before release.

1. **Protein letters** are one byte per residue and are not compressed.
2. **Genetic code** for nucleotide/protein records is not recorded.
3. **Stretches on a circular target** (§5.6 with §7.3) are not defined.
4. **Is Zstandard required of every reader?** The reference crate can be built
   without it and then reads only codec 0.
5. **The letters area has no checksum.** One CRC-32 per fixed-size chunk would
   cover it at negligible cost.
6. **Limits** on names (length, allowed characters) are not stated.

---

## 15. Worked examples

### 15.1 An empty file (36 bytes)

```
42 50 41 46 01        magic
01 00                 version 1, reserved
00 09 09              tail: codec 0, raw_len 9, stored_len 9
00                      scoring-system names: 0
00                      queries: 0
00                      targets: 0
00 00                   sort 0, 0 blocks
00                      tag dictionary: 0
00                      origin: nothing recorded
00                      metadata: 0
00                      sections: 0
20 d3 8d fc           crc32 of the 12 tail bytes above
07 00 00 00 00 00 00 00   tail_start = 7
42 50 41 46 01        magic
```

### 15.2 One record (100 bytes)

Query `chr1` positions 101–112 against target `AluY` positions 1–10, forward
strand, score 42, scoring system `m1`. Five columns align, two query bases
have no partner, then five more columns align. `chr1` has a stated length of
1,000. `AluY` (`GGCCGGGCGC`) was seen whole and is not stored, so its length
and MD5 are recorded.

```
42 50 41 46 01 01 00  header
                      block at offset 7
00                      codec 0
00                      delta: all fields plain
01                      1 record
0e 0e                   raw_len 14, stored_len 14
0d                      reclen 13
00 65                     qidx 0, q_start 101
00 01                     tidx 0, t_start 1
0c 0a                     q_len 12, t_len 10
00                        midx 0
22                        flags: HAS_SCORE | SCORE_INT
54                        score: zigzag(42) = 84
01 05 03 05               gap list: 1 pair, match0 5, indel −2, match_after 5
a7 cc a5 6d             crc32 of the 19 block bytes above
                      tail at offset 30
00 32 32                codec 0, raw_len 50, stored_len 50
01 02 6d 31             1 scoring system: "m1"
01                      1 query
04 63 68 72 31            "chr1"
89 01                     kind: nucleotide | HAS_LENGTH | LENGTH_STATED (0x89 as a varint)
e8 07                     length 1000
01                      1 target
04 41 6c 75 59            "AluY"
19                        kind: nucleotide | HAS_LENGTH | HAS_MD5
0a                        length 10
5e dd 9b 82 e3 a3 82 01 4f 5b 88 7e 50 d5 a6 10     md5
01 01                   sort 1 (by query), 1 block
07 01                     offset 7, 1 record
00 65 00 70               first (0, 101), last_idx 0, reach 112
00                      tag dictionary: 0
00                      origin: nothing recorded
00                      metadata: 0
00                      sections: 0
7a a5 bd fa             crc32 of the 53 tail bytes above
1e 00 00 00 00 00 00 00   tail_start = 30
42 50 41 46 01        magic
```

---

## 16. Implementation

The `bpaf-format` crate in this repository (module `bpaf_format::v1`) reads
and writes this layout. The `bpaf` command built from it
converts RepeatMasker `.align` files, NCBI BLAST+ text reports (blastn,
blastp, blastx, tblastn) and version 0 files, and prints, summarises and
verifies version 1 files.

## 17. Document history

| Date | Change |
|---|---|
| 2026-12 | First draft, written from the implementation. |
| 2026-12-07 | Review fixes: §15.1 CRC; unknown `flags` bits are always an error; letters lie after the last block; invalid alphabet pairs; dependencies between `kind` bits; circular targets with `ORIENT_C` and with sort order; wording of §4.2 and §7.3; Appendix A. `kind` is a varint; tail sections (§8.7). |
| 2026-12-07 | Second review: §15.2 corrected to 100 bytes (`kind` 0x89 is two bytes); Appendix A.4 reworded and the `call` and `unit_source` tags defined; §7.1.3 states the rule for converters with no exception for generated sequences. |
| 2026-12-07 | §8.6 suggests the metadata keys `program` and `command`. |
| 2026-12-07 | §5.3 fixes the scale of `divergence` at hundredths of a percent; §8.6 suggests the metadata key `divergence`. |

---

## Appendix A. Tandem repeats

This appendix is part of the specification. It says how a tandem repeat is
stored so that files from different tandem repeat finders read alike. It adds
no field: everything here uses §5.6.

### A.1 What a record holds

One record per repeat, or per part of a repeat where the unit changes. `P` is
the period, the length of the unit.

| Field | Value |
|---|---|
| query | The genomic sequence. `q_start` and `q_len` give the repeat, or the part. Every base of the span is in the alignment. |
| target | The unit, one period long, with `CIRCULAR` and `HAS_LENGTH` (`length = P`). Its letters **should** be stored (§7.1); they are small and each distinct unit is stored once. |
| `t_start` | The unit column the alignment starts in, `1 ≤ t_start ≤ P`: the phase. |
| `t_len` | The number of unit columns the alignment passes through, counting a column again on each pass. Usually much larger than `P`. |
| gap list | As §6. Nothing marks a pass around the unit. |

Two derived values:

```
copies = t_len / P                      (as TRF reports it)
column(x) = ((x − 1) mod P) + 1         (§5.6)
```

Identical units **should** share one target entry. A unit is not rotated to
make the phase 1: the stored unit is the one the program reports.

### A.2 Rules for writers

- `t_start` **must** be in `1..P` (§5.6), so an alignment has one encoding.
- The alignment **should not** begin or end with a gap in the query (a unit
  column with no base); move `t_start` or shorten `t_len` instead. Leading or
  trailing query bases with no column are allowed, since the query span is
  fixed.
- A single gap in the query **should not** be `P` columns or longer. A reader
  **must** accept one.
- A gap may cross the end of the unit; nothing special is written.
- A file **should** be sorted by query (§8.3).

### A.3 Strand

`ORIENT_C` has its §5.6 meaning: the target span is read forward around the
unit and then reverse-complemented. A program that reports the unit on the
forward strand of the query leaves it clear.

### A.4 Split repeats and tags

Where the unit changes within a repeat, each part is its own record with its
own unit. Parts do not overlap on the query. They need not be adjacent, and
in a sorted file they need not be consecutive. The `call` tag links them.

A tandem repeat finder uses these tag names (§5.4) with these meanings:

| Name | Type | Written on | Value |
|---|---|---|---|
| `call` | integer | Each part of a split repeat. Absent on a repeat that is not split. | A number shared by every part of one repeat and unique within the file. A reader groups records by it. |
| `unit_source` | text | Records whose unit is not a consensus. Absent means the unit is a consensus. | `copy`: the unit is one copy of the repeat, taken from the query. |

A program may write other tags of its own.

### A.5 Worked example

Unit `(ACG)n` = `ACG` (`P = 3`), query `chr1:101-110` = `CGACGTACAC`:

```
query  : C G A C G T A C - A C
target : C G A C G - A C G A C
column : 2 3 1 2 3   1 2 3 1 2
x      : 2 3 4 5 6   7 8 9 10 11
```

`q_start = 101`, `q_len = 10`, `t_start = 2`, `t_len = 10`, copies = 3.33.
The record, with all leading fields plain and no optional fields:

```
0e                      reclen 14
00 65                     qidx 0, q_start 101
00 02                     tidx 0, t_start 2
0a 0a                     q_len 10, t_len 10
00                        midx 0
00                        flags
02 05 01 02 02 02         gap list: 2 pairs, match0 5, (−1, 2), (+1, 2)
```

The unit's table entry and its 17 stored bytes, in a file whose only block is
this record, stored uncompressed:

```
06 28 41 43 47 29 6e    "(ACG)n"
2d                      kind: nucleotide | CIRCULAR | HAS_LENGTH | HAS_LETTERS
03                      length 3
1f 11                   letters_offset 31, byte_len 17

01 00 00 00             runCount 1
03 00 00 00             runEnds 3
03 00 00 00             runDataEnds 3
00 00 00 00             maskCount 0
18                      2-bit: ACG (pad)
```

The bytes here and in §15 are checked by the reference implementation's
version 1 tests (`tests/v1_format.rs`).

