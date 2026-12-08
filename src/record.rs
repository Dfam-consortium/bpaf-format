//! Logical record type (spec §4).

use crate::cigar::Cigar;
use crate::error::{Error, Result};

/// `flags` byte bits (spec §4.2).
pub mod flags {
    pub const ORIENT_C: u8 = 0x01;
    pub const HAS_SCORE: u8 = 0x02;
    pub const HAS_EVAL: u8 = 0x04;
    pub const HAS_DIV: u8 = 0x08;
    pub const HAS_BITSCORE: u8 = 0x10;
    /// Target coordinates wrap around the target (v0 spec §4.4, v1 spec §5.6).
    pub const TARGET_CIRCULAR: u8 = 0x20;
    /// Bits 6-7; must be zero in version 0.
    pub const RESERVED: u8 = 0xC0;
}

/// Used when a record's `midx` points outside the `mats` table.
pub const UNKNOWN_SCORING_SYSTEM: &str = "unknown.scoring_system";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Strand {
    Plus,
    Minus,
}

impl Strand {
    pub fn as_char(self) -> char {
        match self {
            Strand::Plus => '+',
            Strand::Minus => '-',
        }
    }
}

/// Supplies ungapped sequence letters for alignment reconstruction.
///
/// `start`/`end` are 1-based, fully closed. For [`Strand::Minus`] the
/// implementation must return the reverse complement of `[start, end]`.
pub trait SequenceSource {
    fn get(&self, id: &str, start: u64, end: u64, strand: Strand) -> Result<String>;

    /// Length of the whole sequence, if the source knows it.
    ///
    /// Needed to reconstruct a record with `target_circular` set (v0 spec §4.4, v1 spec §5.6);
    /// the default says the length is unknown.
    fn sequence_len(&self, _id: &str) -> Result<Option<u64>> {
        Ok(None)
    }
}

/// One pairwise alignment.
///
/// Coordinates are 1-based, fully closed. `target_start <= target_end` always
/// holds after a decode; strand lives in `orient_c`.
#[derive(Debug, Clone, PartialEq)]
pub struct Record {
    pub query_id: String,
    pub target_id: String,
    pub query_start: u64,
    pub query_end: u64,
    pub target_start: u64,
    pub target_end: u64,
    /// Target aligns on the `-` strand relative to the query.
    pub orient_c: bool,
    /// Target coordinates wrap around the target, so `target_end` may exceed the
    /// target's length (v0 spec §4.4, v1 spec §5.6). Set for tandem repeat records.
    pub target_circular: bool,
    pub scoring_system: Option<String>,
    pub score: Option<f32>,
    pub evalue: Option<f64>,
    /// Divergence. In a version 1 file this is in hundredths of a percent
    /// (3251 is 32.51%; v1 spec §5.3). Version 0 leaves the scale to the
    /// producer, and the field's name dates from then.
    pub div_pm: Option<u16>,
    pub bit_score: Option<f32>,
    pub cigar: Option<Cigar>,
    /// Extra named values (version 1 files only), in the order given.
    pub tags: Vec<(String, TagValue)>,
}

/// The value of a record tag.
#[derive(Debug, Clone, PartialEq)]
pub enum TagValue {
    Int(i64),
    Float(f32),
    Text(String),
}

impl std::fmt::Display for TagValue {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            TagValue::Int(v) => write!(f, "{v}"),
            TagValue::Float(v) => write!(f, "{v}"),
            TagValue::Text(v) => f.write_str(v),
        }
    }
}

impl Record {
    /// A record with only the required fields set.
    ///
    /// `target_start`/`target_end` may arrive in either order; they are stored
    /// ascending, with strand carried by `orient_c` (spec §4.1).
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        query_id: impl Into<String>,
        target_id: impl Into<String>,
        query_start: u64,
        query_end: u64,
        target_start: u64,
        target_end: u64,
        orient_c: bool,
        cigar: Cigar,
    ) -> Self {
        let (lo, hi) = if target_start <= target_end {
            (target_start, target_end)
        } else {
            (target_end, target_start)
        };
        Record {
            query_id: query_id.into(),
            target_id: target_id.into(),
            query_start,
            query_end,
            target_start: lo,
            target_end: hi,
            orient_c,
            target_circular: false,
            scoring_system: None,
            score: None,
            evalue: None,
            div_pm: None,
            bit_score: None,
            cigar: Some(cigar),
            tags: Vec::new(),
        }
    }

    pub fn query_len(&self) -> u64 {
        self.query_end - self.query_start + 1
    }

    pub fn target_len(&self) -> u64 {
        self.target_end - self.target_start + 1
    }

    pub fn target_strand(&self) -> Strand {
        if self.orient_c {
            Strand::Minus
        } else {
            Strand::Plus
        }
    }

    /// Reject coordinates the format cannot represent, before writing.
    pub(crate) fn validate_coords(&self) -> Result<()> {
        if self.query_start == 0 || self.target_start == 0 {
            return Err(Error::InvalidRecord(
                "coordinates are 1-based; start must be >= 1".into(),
            ));
        }
        if self.query_end < self.query_start {
            return Err(Error::InvalidRecord(format!(
                "query_end {} < query_start {}",
                self.query_end, self.query_start
            )));
        }
        if self.target_end < self.target_start {
            return Err(Error::InvalidRecord(format!(
                "target_end {} < target_start {}",
                self.target_end, self.target_start
            )));
        }
        Ok(())
    }

    /// Check the CIGAR's ungapped spans against the record's coordinates (spec §5.1).
    pub fn validate_spans(&self) -> Result<()> {
        let cigar = self
            .cigar
            .as_ref()
            .ok_or_else(|| Error::InvalidRecord("missing cigar".into()))?;
        let (q_need, t_need) = cigar.ungapped_span_lengths();
        if q_need != self.query_len() || t_need != self.target_len() {
            return Err(Error::SpanMismatch(format!(
                "cigar spans query={q_need} target={t_need} but record spans query={} target={} \
                 on {}:{}-{} / {}:{}-{}",
                self.query_len(),
                self.target_len(),
                self.query_id,
                self.query_start,
                self.query_end,
                self.target_id,
                self.target_start,
                self.target_end
            )));
        }
        Ok(())
    }

    /// Build a record from two aligned rows, deriving the CIGAR.
    #[allow(clippy::too_many_arguments)]
    pub fn from_aligned(
        query_id: impl Into<String>,
        target_id: impl Into<String>,
        query_start: u64,
        query_end: u64,
        target_start: u64,
        target_end: u64,
        orient_c: bool,
        aligned_query_seq: &str,
        aligned_target_seq: &str,
    ) -> Result<Self> {
        let cigar = Cigar::from_aligned(aligned_query_seq, aligned_target_seq)?;
        Ok(Record::new(
            query_id,
            target_id,
            query_start,
            query_end,
            target_start,
            target_end,
            orient_c,
            cigar,
        ))
    }

    /// Rebuild `(aligned_query_seq, aligned_target_seq)` from the original sequences.
    ///
    /// The target letters are fetched on `target_strand()`, so the returned target
    /// row reads 5'→3' along the query.
    pub fn reconstruct<Q: SequenceSource + ?Sized, T: SequenceSource + ?Sized>(
        &self,
        query_src: &Q,
        target_src: &T,
    ) -> Result<(String, String)> {
        let cigar = self
            .cigar
            .as_ref()
            .ok_or_else(|| Error::InvalidRecord("missing cigar".into()))?;
        let q = query_src.get(
            &self.query_id,
            self.query_start,
            self.query_end,
            Strand::Plus,
        )?;
        let t = if self.target_circular {
            self.circular_target_letters(target_src)?
        } else {
            target_src.get(
                &self.target_id,
                self.target_start,
                self.target_end,
                self.target_strand(),
            )?
        };
        cigar.rebuild_aligned(&q, &t).map_err(|e| match e {
            Error::SpanMismatch(m) => Error::SpanMismatch(format!(
                "{m} for {}:{}-{} / {}:{}-{}({})",
                self.query_id,
                self.query_start,
                self.query_end,
                self.target_id,
                self.target_start,
                self.target_end,
                self.target_strand().as_char()
            )),
            other => other,
        })
    }

    /// Target letters for a `target_circular` record (v0 spec §4.4, v1 spec §5.6): the target laid
    /// end to end, read over `[target_start, target_end]`, on `target_strand()`.
    fn circular_target_letters<T: SequenceSource + ?Sized>(&self, target_src: &T) -> Result<String> {
        let len = target_src.sequence_len(&self.target_id)?.ok_or_else(|| {
            Error::InvalidRecord(format!(
                "target {} is circular but its length is unknown",
                self.target_id
            ))
        })?;
        if len == 0 || self.target_start == 0 || self.target_start > len {
            return Err(Error::InvalidRecord(format!(
                "circular target {} has length {len}, so target_start {} is out of range",
                self.target_id, self.target_start
            )));
        }
        // Fetch the whole target once on the wanted strand. On the minus strand
        // forward column c is at index len - c of the reverse complement, and the
        // span is read from its high end down.
        let strand = self.target_strand();
        let unit = target_src.get(&self.target_id, 1, len, strand)?;
        let unit = unit.as_bytes();
        if unit.len() as u64 != len {
            return Err(Error::SpanMismatch(format!(
                "target {} returned {} letters for its full length {len}",
                self.target_id,
                unit.len()
            )));
        }
        let column0 = |x: u64| ((x - 1) % len) as usize;
        let n = len as usize;
        let letters: Vec<u8> = match strand {
            Strand::Plus => (self.target_start..=self.target_end)
                .map(|x| unit[column0(x)])
                .collect(),
            Strand::Minus => (self.target_start..=self.target_end)
                .rev()
                .map(|x| unit[n - 1 - column0(x)])
                .collect(),
        };
        String::from_utf8(letters)
            .map_err(|_| Error::InvalidRecord("target letters are not ASCII".into()))
    }
}
