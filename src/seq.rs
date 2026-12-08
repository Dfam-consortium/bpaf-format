//! Sequence-letter entries of the `EXT_SEQUENCES` extension (spec §6.2).
//!
//! An entry holds one whole sequence as alternating 2-bit (`ACGT`) and 4-bit
//! (IUPAC) runs, plus a list of soft-mask intervals. [`encode_sequence`] packs
//! a sequence into an entry; [`SeqEntry`] reads one in place, including a span
//! from the middle without decoding the rest.

use std::collections::HashMap;

use crate::error::{Error, Result};
use crate::record::{SequenceSource, Strand};
use crate::source::Source;

const TWO_BIT: &[u8; 4] = b"ACGT";
const FOUR_BIT: &[u8; 16] = b"ACGTBDHKMNRSVWXY";

/// A stretch of `ACGT` shorter than this, between two letters that need the
/// 4-bit stream, stays in the 4-bit run around it. Ending that run and starting
/// another costs two runs (16 bytes); the 2-bit stream saves a quarter byte per
/// letter, so the split pays from 64 letters.
const MERGE_BELOW: usize = 64;

/// A run of one repeated 4-bit letter at least this long is stored as a single
/// letter in a run of its own. The extra runs cost up to 32 bytes; storing the
/// letters costs half a byte each.
const REPEAT_FROM: usize = 64;

fn bad(msg: impl Into<String>) -> Error {
    Error::InvalidSequence(msg.into())
}

fn code4(upper: u8) -> Option<u8> {
    FOUR_BIT.iter().position(|&c| c == upper).map(|i| i as u8)
}

fn is_acgt(upper: u8) -> bool {
    matches!(upper, b'A' | b'C' | b'G' | b'T')
}

/// Pack `seq` into an `EXT_SEQUENCES` entry (without its `byte_len` prefix).
///
/// Lower-case letters become soft-mask intervals. A letter outside
/// `ACGTBDHKMNRSVWXY` (either case) is an error: the spec forbids substituting
/// another letter (§6.2.2).
pub fn encode_sequence(seq: &[u8]) -> Result<Vec<u8>> {
    encode_with(seq, MERGE_BELOW, REPEAT_FROM)
}

struct Run {
    end: u32,
    /// Letters stored for this run (upper case); fewer than the run's length
    /// when they repeat.
    stored: Vec<u8>,
}

fn encode_with(seq: &[u8], merge_below: usize, repeat_from: usize) -> Result<Vec<u8>> {
    if seq.len() > u32::MAX as usize {
        return Err(bad(format!(
            "sequence of {} letters exceeds the 2^32 - 1 limit of an entry",
            seq.len()
        )));
    }
    let n = seq.len();

    // Upper-case copy, mask intervals, and a letter check.
    let mut upper = Vec::with_capacity(n);
    let mut masks: Vec<(u32, u32)> = Vec::new();
    let mut mask_start: Option<usize> = None;
    for (i, &b) in seq.iter().enumerate() {
        let u = b.to_ascii_uppercase();
        if code4(u).is_none() {
            return Err(bad(format!(
                "letter {:?} at position {} cannot be stored (allowed: ACGTBDHKMNRSVWXY)",
                b as char,
                i + 1
            )));
        }
        match (b.is_ascii_lowercase(), mask_start) {
            (true, None) => mask_start = Some(i),
            (false, Some(s)) => {
                masks.push((s as u32, (i - s) as u32));
                mask_start = None;
            }
            _ => {}
        }
        upper.push(u);
    }
    if let Some(s) = mask_start {
        masks.push((s as u32, (n - s) as u32));
    }

    // Split into runs. Even runs are 2-bit, odd runs 4-bit, so two 4-bit runs
    // in a row are separated by an empty 2-bit run.
    let mut runs: Vec<Run> = Vec::new();
    let push = |runs: &mut Vec<Run>, four_bit: bool, end: usize, stored: Vec<u8>| {
        if (runs.len() % 2 == 1) != four_bit {
            let at = runs.last().map_or(0, |r| r.end);
            runs.push(Run {
                end: at,
                stored: Vec::new(),
            });
        }
        runs.push(Run {
            end: end as u32,
            stored,
        });
    };

    let mut i = 0;
    while i < n {
        if is_acgt(upper[i]) {
            let mut j = i;
            while j < n && is_acgt(upper[j]) {
                j += 1;
            }
            push(&mut runs, false, j, upper[i..j].to_vec());
            i = j;
            continue;
        }
        // A 4-bit region: from this letter to the last non-ACGT letter that is
        // reached without crossing `merge_below` or more ACGT letters.
        let mut region_end = i + 1;
        let mut j = i + 1;
        while j < n {
            if !is_acgt(upper[j]) {
                region_end = j + 1;
                j += 1;
                continue;
            }
            let mut k = j;
            while k < n && is_acgt(upper[k]) {
                k += 1;
            }
            if k == n || k - j >= merge_below {
                break;
            }
            j = k;
        }
        // Inside the region, a long repeat of one letter gets its own run.
        let mut piece = i;
        let mut p = i;
        while p < region_end {
            let mut q = p + 1;
            while q < region_end && upper[q] == upper[p] {
                q += 1;
            }
            if q - p >= repeat_from {
                if piece < p {
                    push(&mut runs, true, p, upper[piece..p].to_vec());
                }
                push(&mut runs, true, q, vec![upper[p]]);
                piece = q;
            }
            p = q;
        }
        if piece < region_end {
            push(&mut runs, true, region_end, upper[piece..region_end].to_vec());
        }
        i = region_end;
    }

    // Pack the two streams and the running totals.
    let mut two = BitPacker::new(2);
    let mut four = BitPacker::new(4);
    let mut data_ends = Vec::with_capacity(runs.len());
    for (idx, run) in runs.iter().enumerate() {
        if idx % 2 == 0 {
            for &c in &run.stored {
                two.push(TWO_BIT.iter().position(|&x| x == c).unwrap() as u8);
            }
            data_ends.push(two.count);
        } else {
            for &c in &run.stored {
                four.push(code4(c).unwrap());
            }
            data_ends.push(four.count);
        }
    }
    if two.count > u32::MAX as u64 || four.count > u32::MAX as u64 {
        return Err(bad("stored letters exceed the 2^32 - 1 limit of an entry"));
    }

    let mut out =
        Vec::with_capacity(8 + 8 * runs.len() + 8 * masks.len() + two.bytes.len() + four.bytes.len());
    let put32 = |out: &mut Vec<u8>, v: u32| out.extend_from_slice(&v.to_le_bytes());
    put32(&mut out, runs.len() as u32);
    runs.iter().for_each(|r| put32(&mut out, r.end));
    data_ends.iter().for_each(|&d| put32(&mut out, d as u32));
    put32(&mut out, masks.len() as u32);
    masks.iter().for_each(|m| put32(&mut out, m.0));
    masks.iter().for_each(|m| put32(&mut out, m.1));
    out.extend_from_slice(&two.bytes);
    out.extend_from_slice(&four.bytes);
    Ok(out)
}

/// Packs fixed-width codes, first code in the most significant bits.
struct BitPacker {
    width: u32,
    bytes: Vec<u8>,
    count: u64,
}

impl BitPacker {
    fn new(width: u32) -> Self {
        BitPacker {
            width,
            bytes: Vec::new(),
            count: 0,
        }
    }

    fn push(&mut self, code: u8) {
        let per_byte = (8 / self.width) as u64;
        let slot = (self.count % per_byte) as u32;
        if slot == 0 {
            self.bytes.push(0);
        }
        let shift = 8 - self.width * (slot + 1);
        *self.bytes.last_mut().unwrap() |= code << shift;
        self.count += 1;
    }
}

/// One `EXT_SEQUENCES` entry, read in place.
///
/// [`SeqEntry::parse`] checks the whole layout once; after that
/// [`SeqEntry::fetch`] finds a span by binary search over the run and mask
/// arrays and decodes only the letters asked for.
#[derive(Debug, Clone, Copy)]
pub struct SeqEntry<'a> {
    run_ends: &'a [u8],
    data_ends: &'a [u8],
    mask_starts: &'a [u8],
    mask_sizes: &'a [u8],
    two: &'a [u8],
    four: &'a [u8],
    len: u32,
}

fn u32_at(arr: &[u8], i: usize) -> u32 {
    let b = &arr[4 * i..4 * i + 4];
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

impl<'a> SeqEntry<'a> {
    /// Parse and validate an entry (the bytes after its `byte_len` prefix).
    /// An empty slice is not an entry: `byte_len = 0` means "not stored".
    pub fn parse(bytes: &'a [u8]) -> Result<Self> {
        let total = bytes.len();
        let take = |at: &mut usize, n: usize, what: &str| -> Result<&'a [u8]> {
            let end = at
                .checked_add(n)
                .filter(|&e| e <= total)
                .ok_or_else(|| bad(format!("entry of {total} bytes is too short for its {what}")))?;
            let s = &bytes[*at..end];
            *at = end;
            Ok(s)
        };
        let count = |at: &mut usize, what: &str| -> Result<usize> {
            let b = take(at, 4, what)?;
            Ok(u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
        };

        let mut at = 0usize;
        let n = count(&mut at, "runCount")?;
        let arr = |n: usize| n.checked_mul(4).ok_or_else(|| bad("count overflows"));
        let run_ends = take(&mut at, arr(n)?, "runEnds")?;
        let data_ends = take(&mut at, arr(n)?, "runDataEnds")?;
        let m = count(&mut at, "maskCount")?;
        let mask_starts = take(&mut at, arr(m)?, "maskStarts")?;
        let mask_sizes = take(&mut at, arr(m)?, "maskSizes")?;

        // Runs: ends never decrease, and each run stores between one letter and
        // its own length (none when it is empty).
        let mut prev_end = 0u32;
        let mut stored = [0u32; 2];
        for i in 0..n {
            let end = u32_at(run_ends, i);
            let data_end = u32_at(data_ends, i);
            if end < prev_end {
                return Err(bad(format!("runEnds decreases at run {i}")));
            }
            let run_len = end - prev_end;
            let data_len = data_end
                .checked_sub(stored[i % 2])
                .ok_or_else(|| bad(format!("runDataEnds decreases at run {i}")))?;
            if (run_len == 0 && data_len != 0) || (run_len > 0 && (data_len == 0 || data_len > run_len))
            {
                return Err(bad(format!(
                    "run {i} of length {run_len} stores {data_len} letters"
                )));
            }
            stored[i % 2] = data_end;
            prev_end = end;
        }
        let len = prev_end;

        let two = take(&mut at, (stored[0] as usize).div_ceil(4), "2-bit stream")?;
        let four = take(&mut at, (stored[1] as usize).div_ceil(2), "4-bit stream")?;
        if at != total {
            return Err(bad(format!(
                "entry is {total} bytes but its fields take {at}"
            )));
        }

        // Masks: ascending, non-overlapping, non-empty, inside the sequence.
        let mut prev_mask_end = 0u64;
        for i in 0..m {
            let start = u32_at(mask_starts, i) as u64;
            let size = u32_at(mask_sizes, i) as u64;
            if size == 0 || start < prev_mask_end || start + size > len as u64 {
                return Err(bad(format!("mask interval {i} is out of order or out of range")));
            }
            prev_mask_end = start + size;
        }

        Ok(SeqEntry {
            run_ends,
            data_ends,
            mask_starts,
            mask_sizes,
            two,
            four,
            len,
        })
    }

    /// Sequence length in letters.
    pub fn len(&self) -> u64 {
        self.len as u64
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The whole sequence.
    pub fn decode(&self) -> Vec<u8> {
        self.fetch(0, self.len as u64).expect("whole span is in range")
    }

    /// `count` letters starting at 0-based position `start`, soft-masking applied.
    pub fn fetch(&self, start: u64, count: u64) -> Result<Vec<u8>> {
        let end = start
            .checked_add(count)
            .filter(|&e| e <= self.len as u64)
            .ok_or_else(|| {
                Error::SpanMismatch(format!(
                    "span {}..{} runs past the end of a {}-letter stored sequence",
                    start,
                    start.saturating_add(count),
                    self.len
                ))
            })?;
        let mut out = Vec::with_capacity(count as usize);
        if count == 0 {
            return Ok(out);
        }
        let (start, end) = (start as u32, end as u32);

        // First run whose end is past `start`.
        let n = self.run_ends.len() / 4;
        let (mut lo, mut hi) = (0usize, n);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if u32_at(self.run_ends, mid) > start {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        let mut pos = start;
        let mut i = lo;
        while pos < end {
            let run_start = if i == 0 { 0 } else { u32_at(self.run_ends, i - 1) };
            let run_end = u32_at(self.run_ends, i);
            let data_start = if i >= 2 { u32_at(self.data_ends, i - 2) } else { 0 };
            let data_len = u32_at(self.data_ends, i) - data_start;
            let stop = run_end.min(end);
            if data_len == 1 {
                let c = self.letter(i, data_start);
                out.resize(out.len() + (stop - pos) as usize, c);
            } else {
                for p in pos..stop {
                    out.push(self.letter(i, data_start + (p - run_start) % data_len));
                }
            }
            pos = stop;
            i += 1;
        }

        // Masks that overlap [start, end).
        let m = self.mask_starts.len() / 4;
        let (mut lo, mut hi) = (0usize, m);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if u32_at(self.mask_starts, mid) + u32_at(self.mask_sizes, mid) > start {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        for k in lo..m {
            let s = u32_at(self.mask_starts, k);
            if s >= end {
                break;
            }
            let e = (s + u32_at(self.mask_sizes, k)).min(end);
            for b in &mut out[(s.max(start) - start) as usize..(e - start) as usize] {
                b.make_ascii_lowercase();
            }
        }
        Ok(out)
    }

    /// Stored letter `j` of the stream run `i` draws from.
    fn letter(&self, i: usize, j: u32) -> u8 {
        let j = j as usize;
        if i % 2 == 0 {
            TWO_BIT[((self.two[j / 4] >> (6 - 2 * (j % 4))) & 3) as usize]
        } else {
            FOUR_BIT[((self.four[j / 2] >> (4 - 4 * (j % 2))) & 15) as usize]
        }
    }
}

/// A whole nucleotide entry that lies in a file and is read a piece at a time.
///
/// [`SeqAt::open`] reads the counts and checks the entry's size. Unlike
/// [`SeqEntry::parse`] it does not walk the run and mask arrays, so
/// [`SeqAt::fetch`] checks each value it uses.
#[derive(Debug, Clone, Copy)]
pub(crate) struct SeqAt {
    at: u64,
    runs: u64,
    masks: u64,
    /// Letters held by the 2-bit and the 4-bit stream.
    stored: [u64; 2],
    len: u32,
}

impl SeqAt {
    pub(crate) fn open(src: &Source, at: u64, size: u64) -> Result<SeqAt> {
        let short = || bad(format!("entry of {size} bytes is too short for its counts"));
        if size < 8 {
            return Err(short());
        }
        let runs = src.u32(at, "runCount")? as u64;
        if 8 + 8 * runs > size {
            return Err(short());
        }
        let masks = src.u32(at + 4 + 8 * runs, "maskCount")? as u64;
        let mut e = SeqAt { at, runs, masks, stored: [0, 0], len: 0 };
        if runs > 0 {
            e.len = e.run_end(src, runs - 1)?;
            // The last even-numbered run ends the 2-bit stream, the last
            // odd-numbered run the 4-bit stream.
            let last_even = (runs - 1) & !1;
            e.stored[0] = e.data_end(src, last_even)? as u64;
            if runs > 1 {
                e.stored[1] = e.data_end(src, (runs - 2) | 1)? as u64;
            }
        }
        let total = e.four_at() - at + e.stored[1].div_ceil(2);
        if total != size {
            return Err(bad(format!("entry is {size} bytes but its fields take {total}")));
        }
        Ok(e)
    }

    pub(crate) fn len(&self) -> u64 {
        self.len as u64
    }

    fn run_end(&self, src: &Source, i: u64) -> Result<u32> {
        src.u32(self.at + 4 + 4 * i, "runEnds")
    }

    fn data_end(&self, src: &Source, i: u64) -> Result<u32> {
        src.u32(self.at + 4 + 4 * self.runs + 4 * i, "runDataEnds")
    }

    fn mask_start(&self, src: &Source, k: u64) -> Result<u64> {
        Ok(src.u32(self.at + 8 + 8 * self.runs + 4 * k, "maskStarts")? as u64)
    }

    fn mask_size(&self, src: &Source, k: u64) -> Result<u64> {
        Ok(src.u32(self.at + 8 + 8 * self.runs + 4 * self.masks + 4 * k, "maskSizes")? as u64)
    }

    fn two_at(&self) -> u64 {
        self.at + 8 + 8 * self.runs + 8 * self.masks
    }

    fn four_at(&self) -> u64 {
        self.two_at() + self.stored[0].div_ceil(4)
    }

    /// `count` letters starting at 0-based position `start`, soft-masking
    /// applied. Reads only the array entries and stream bytes the span needs.
    pub(crate) fn fetch(&self, src: &Source, start: u64, count: u64) -> Result<Vec<u8>> {
        let end = start
            .checked_add(count)
            .filter(|&e| e <= self.len as u64)
            .ok_or_else(|| {
                Error::SpanMismatch(format!(
                    "span {}..{} runs past the end of a {}-letter stored sequence",
                    start,
                    start.saturating_add(count),
                    self.len
                ))
            })?;
        let mut out = Vec::with_capacity(count as usize);
        if count == 0 {
            return Ok(out);
        }

        // First run whose end is past `start`.
        let (mut lo, mut hi) = (0u64, self.runs);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if self.run_end(src, mid)? as u64 > start {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        let mut pos = start;
        let mut i = lo;
        while pos < end {
            let broken = || bad(format!("run {i} of a stored sequence is inconsistent"));
            if i >= self.runs {
                return Err(broken());
            }
            let run_start = if i == 0 { 0 } else { self.run_end(src, i - 1)? as u64 };
            let stop = (self.run_end(src, i)? as u64).min(end);
            if stop == pos {
                // An empty run: the sequence changes stream here.
                i += 1;
                continue;
            }
            let data_start = if i >= 2 { self.data_end(src, i - 2)? as u64 } else { 0 };
            let data_end = self.data_end(src, i)? as u64;
            if run_start > pos || stop < pos || data_end <= data_start || data_end > self.stored[(i % 2) as usize] {
                return Err(broken());
            }
            let data_len = data_end - data_start;
            if data_len == 1 {
                let c = self.letters(src, i, data_start, 1)?[0];
                out.resize(out.len() + (stop - pos) as usize, c);
                pos = stop;
            }
            // A run that stores fewer letters than its length repeats them.
            while pos < stop {
                let offset = (pos - run_start) % data_len;
                let take = (stop - pos).min(data_len - offset);
                out.extend(self.letters(src, i, data_start + offset, take)?);
                pos += take;
            }
            i += 1;
        }

        // Masks that overlap [start, end).
        let (mut lo, mut hi) = (0u64, self.masks);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if self.mask_start(src, mid)? + self.mask_size(src, mid)? > start {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        for k in lo..self.masks {
            let s = self.mask_start(src, k)?;
            if s >= end {
                break;
            }
            let e = (s + self.mask_size(src, k)?).min(end);
            let s = s.max(start);
            if s < e {
                for b in &mut out[(s - start) as usize..(e - start) as usize] {
                    b.make_ascii_lowercase();
                }
            }
        }
        Ok(out)
    }

    /// Stored letters `j .. j + take` of the stream run `i` draws from.
    fn letters(&self, src: &Source, i: u64, j: u64, take: u64) -> Result<Vec<u8>> {
        let (base, per) = if i % 2 == 0 { (self.two_at(), 4) } else { (self.four_at(), 2) };
        let first = j / per;
        let bytes = src.read(base + first, ((j + take - 1) / per - first + 1) as usize, "stored letters")?;
        Ok((j..j + take)
            .map(|j| {
                let b = bytes[(j / per - first) as usize];
                if per == 4 {
                    TWO_BIT[((b >> (6 - 2 * (j % 4))) & 3) as usize]
                } else {
                    FOUR_BIT[((b >> (4 - 4 * (j % 2))) & 15) as usize]
                }
            })
            .collect())
    }
}

/// IUPAC complement; case is kept, and a letter with no complement is returned as is.
pub fn complement(b: u8) -> u8 {
    let c = match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other,
    };
    if b.is_ascii_lowercase() {
        c.to_ascii_lowercase()
    } else {
        c
    }
}

/// The sequences one table (`qseqs` or `tseqs`) of a file holds, as a
/// [`SequenceSource`] for [`crate::Record::reconstruct`].
///
/// An id whose letters are not stored (`byte_len = 0`), or that the file does
/// not know, is passed to the fallback source if one was given with
/// [`EmbeddedSequences::or`]; without one it is an [`Error::SequenceNotStored`].
pub struct EmbeddedSequences<'a> {
    entries: HashMap<&'a str, SeqEntry<'a>>,
    fallback: Option<&'a dyn SequenceSource>,
}

impl<'a> EmbeddedSequences<'a> {
    pub(crate) fn new(entries: HashMap<&'a str, SeqEntry<'a>>) -> Self {
        EmbeddedSequences {
            entries,
            fallback: None,
        }
    }

    /// Use `fallback` for every id whose letters this file does not hold.
    pub fn or(mut self, fallback: &'a dyn SequenceSource) -> Self {
        self.fallback = Some(fallback);
        self
    }

    /// The stored entry for `id`, if the file holds its letters.
    pub fn entry(&self, id: &str) -> Option<&SeqEntry<'a>> {
        self.entries.get(id)
    }

    /// Number of ids whose letters are stored.
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}

impl SequenceSource for EmbeddedSequences<'_> {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String> {
        let Some(entry) = self.entries.get(id) else {
            return match self.fallback {
                Some(f) => f.get(id, start, end, strand),
                None => Err(Error::SequenceNotStored { id: id.to_string() }),
            };
        };
        if start == 0 || end < start {
            return Err(Error::SpanMismatch(format!(
                "{id}:{start}-{end} is not a 1-based closed span"
            )));
        }
        let mut letters = entry.fetch(start - 1, end - start + 1).map_err(|e| match e {
            Error::SpanMismatch(m) => Error::SpanMismatch(format!("{id}: {m}")),
            other => other,
        })?;
        if strand == Strand::Minus {
            letters.reverse();
            for b in &mut letters {
                *b = complement(*b);
            }
        }
        Ok(String::from_utf8(letters).expect("entry letters are ASCII"))
    }

    fn sequence_len(&self, id: &str) -> Result<Option<u64>> {
        match (self.entries.get(id), self.fallback) {
            (Some(e), _) => Ok(Some(e.len())),
            (None, Some(f)) => f.sequence_len(id),
            (None, None) => Ok(None),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Spec §6.2.4.
    const EXAMPLE: &[u8] = b"ACGTNNNNNNNNRYacgt";
    #[rustfmt::skip]
    const EXAMPLE_ENTRY: [u8; 60] = [
        0x05, 0x00, 0x00, 0x00,
        0x04, 0x00, 0x00, 0x00, 0x0c, 0x00, 0x00, 0x00, 0x0c, 0x00, 0x00, 0x00,
        0x0e, 0x00, 0x00, 0x00, 0x12, 0x00, 0x00, 0x00,
        0x04, 0x00, 0x00, 0x00, 0x01, 0x00, 0x00, 0x00, 0x04, 0x00, 0x00, 0x00,
        0x03, 0x00, 0x00, 0x00, 0x08, 0x00, 0x00, 0x00,
        0x01, 0x00, 0x00, 0x00,
        0x0e, 0x00, 0x00, 0x00,
        0x04, 0x00, 0x00, 0x00,
        0x1b, 0x1b,
        0x9a, 0xf0,
    ];

    #[test]
    fn decodes_the_spec_example() {
        let e = SeqEntry::parse(&EXAMPLE_ENTRY).unwrap();
        assert_eq!(e.len(), 18);
        assert_eq!(e.decode(), EXAMPLE);
    }

    #[test]
    fn encodes_the_spec_example_byte_for_byte() {
        // The example splits out an 8-letter repeat and never merges ACGT
        // into a 4-bit run, to exercise every feature.
        assert_eq!(encode_with(EXAMPLE, 1, 8).unwrap(), EXAMPLE_ENTRY);
    }

    #[test]
    fn default_encoding_of_the_example_decodes_to_the_same_letters() {
        let bytes = encode_sequence(EXAMPLE).unwrap();
        assert_eq!(SeqEntry::parse(&bytes).unwrap().decode(), EXAMPLE);
    }

    #[test]
    fn fetches_every_span_of_the_example() {
        let e = SeqEntry::parse(&EXAMPLE_ENTRY).unwrap();
        for s in 0..=EXAMPLE.len() {
            for t in s..=EXAMPLE.len() {
                assert_eq!(
                    e.fetch(s as u64, (t - s) as u64).unwrap(),
                    &EXAMPLE[s..t],
                    "span {s}..{t}"
                );
            }
        }
        assert!(e.fetch(10, 9).is_err());
    }

    #[test]
    fn empty_sequence_is_an_eight_byte_entry() {
        let bytes = encode_sequence(b"").unwrap();
        assert_eq!(bytes, [0u8; 8]);
        let e = SeqEntry::parse(&bytes).unwrap();
        assert!(e.is_empty());
        assert!(e.decode().is_empty());
    }

    #[test]
    fn plain_acgt_is_one_run_at_four_letters_a_byte() {
        let bytes = encode_sequence(b"ACGTACGTAC").unwrap();
        // runCount, 1 runEnd, 1 runDataEnd, maskCount, 3 bytes of letters.
        assert_eq!(bytes.len(), 4 + 4 + 4 + 4 + 3);
        assert_eq!(&bytes[..4], &1u32.to_le_bytes());
    }

    #[test]
    fn a_long_n_run_is_stored_as_one_letter() {
        let mut seq = b"ACGT".to_vec();
        seq.extend(std::iter::repeat_n(b'N', 1_000_000));
        seq.extend_from_slice(b"ACGT");
        let bytes = encode_sequence(&seq).unwrap();
        assert!(bytes.len() < 64, "{} bytes", bytes.len());
        assert_eq!(SeqEntry::parse(&bytes).unwrap().decode(), seq);
    }

    #[test]
    fn starts_with_an_iupac_letter() {
        let seq = b"RACGTACGTY";
        let bytes = encode_with(seq, 1, 64).unwrap();
        // An empty 2-bit run comes first.
        assert_eq!(&bytes[4..8], &0u32.to_le_bytes());
        assert_eq!(SeqEntry::parse(&bytes).unwrap().decode(), seq);
        let bytes = encode_sequence(seq).unwrap();
        assert_eq!(SeqEntry::parse(&bytes).unwrap().decode(), seq);
    }

    #[test]
    fn rejects_letters_outside_the_table() {
        for seq in [&b"ACGU"[..], b"AC-GT", b"ACG*", b"ACGT\n"] {
            assert!(matches!(
                encode_sequence(seq),
                Err(Error::InvalidSequence(_))
            ));
        }
    }

    #[test]
    fn rejects_malformed_entries() {
        // Wrong total size.
        let mut b = EXAMPLE_ENTRY.to_vec();
        b.push(0);
        assert!(SeqEntry::parse(&b).is_err());
        assert!(SeqEntry::parse(&EXAMPLE_ENTRY[..59]).is_err());
        assert!(SeqEntry::parse(&[]).is_err());
        // runEnds decreasing.
        let mut b = EXAMPLE_ENTRY;
        b[8] = 0x02;
        assert!(SeqEntry::parse(&b).is_err());
        // A non-empty run that stores nothing.
        let mut b = EXAMPLE_ENTRY;
        b[28] = 0x00;
        assert!(SeqEntry::parse(&b).is_err());
        // Mask past the end.
        let mut b = EXAMPLE_ENTRY;
        b[52] = 0x05;
        assert!(SeqEntry::parse(&b).is_err());
        // A count that claims more than the entry holds.
        let mut b = EXAMPLE_ENTRY;
        b[0..4].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(SeqEntry::parse(&b).is_err());
    }

    /// Small deterministic generator, so the test needs no dependency.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self, bound: u64) -> u64 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (self.0 >> 33) % bound
        }
    }

    #[test]
    fn random_sequences_round_trip() {
        let mut rng = Lcg(7);
        let alphabet = b"ACGTBDHKMNRSVWXY";
        for case in 0..300 {
            let mut seq = Vec::new();
            for _ in 0..rng.next(12) {
                let len = rng.next(200) as usize;
                match rng.next(4) {
                    0 => seq.extend((0..len).map(|_| b"ACGT"[rng.next(4) as usize])),
                    1 => seq.extend((0..len).map(|_| alphabet[rng.next(16) as usize])),
                    2 => seq.extend(std::iter::repeat_n(alphabet[rng.next(16) as usize], len)),
                    _ => seq.extend((0..len % 5).map(|_| alphabet[4 + rng.next(12) as usize])),
                }
            }
            // Random soft-masking.
            let mut i = 0;
            while i < seq.len() {
                let len = 1 + rng.next(40) as usize;
                if rng.next(3) == 0 {
                    for b in seq.iter_mut().skip(i).take(len) {
                        b.make_ascii_lowercase();
                    }
                }
                i += len;
            }
            for (merge, repeat) in [(MERGE_BELOW, REPEAT_FROM), (1, 2), (8, 8), (1000, 1000)] {
                let bytes = encode_with(&seq, merge, repeat).unwrap();
                let e = SeqEntry::parse(&bytes).unwrap();
                assert_eq!(e.decode(), seq, "case {case} merge {merge} repeat {repeat}");
                if !seq.is_empty() {
                    let s = rng.next(seq.len() as u64) as usize;
                    let t = s + rng.next((seq.len() - s) as u64 + 1) as usize;
                    assert_eq!(e.fetch(s as u64, (t - s) as u64).unwrap(), &seq[s..t]);
                }
            }
        }
    }

    #[test]
    fn complement_keeps_case_and_handles_iupac() {
        assert_eq!(complement(b'A'), b'T');
        assert_eq!(complement(b'g'), b'c');
        assert_eq!(complement(b'R'), b'Y');
        assert_eq!(complement(b'N'), b'N');
        assert_eq!(complement(b'k'), b'm');
    }
}
