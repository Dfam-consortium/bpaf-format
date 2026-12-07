//! Alignments between a nucleotide sequence and a protein (version 1).
//!
//! In such a record the protein side is measured in nucleotide equivalents,
//! three per residue, so the gap list has the same form as for any other
//! record: an ungapped run of `3k` is `k` codons against `k` residues, and a
//! gap whose length is not a multiple of three is a frameshift.

use crate::error::{Error, Result};
use crate::record::{Record, SequenceSource, Strand};

/// Which side of a record is nucleotide and which is protein.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairKind {
    /// Both sides use the same alphabet (or it is unknown).
    Same,
    /// Nucleotide query, protein target (as `blastx`).
    NucleotideProtein,
    /// Protein query, nucleotide target (as `tblastn`).
    ProteinNucleotide,
}

impl PairKind {
    /// Gap-list units per letter, as `(query, target)`.
    pub fn units(self) -> (u64, u64) {
        match self {
            PairKind::Same => (1, 1),
            PairKind::NucleotideProtein => (1, 3),
            PairKind::ProteinNucleotide => (3, 1),
        }
    }
}

/// How the rows from [`reconstruct_translated`] are laid out.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RowUnit {
    /// One column per residue; the nucleotide row is shown translated.
    Residue,
    /// One column per nucleotide; a residue is written under the middle base
    /// of its codon with `.` on either side. Used when there is a frameshift.
    Nucleotide,
}

/// Translate one codon with the standard genetic code. A codon with a letter
/// other than A, C, G, T (or U) gives `X`.
pub fn translate_codon(codon: &[u8]) -> u8 {
    const AA: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    if codon.len() != 3 {
        return b'X';
    }
    let mut idx = 0usize;
    for &b in codon {
        let v = match b.to_ascii_uppercase() {
            b'T' | b'U' => 0,
            b'C' => 1,
            b'A' => 2,
            b'G' => 3,
            _ => return b'X',
        };
        idx = idx * 4 + v;
    }
    AA[idx]
}

/// One side of a translated record while its rows are being rebuilt.
struct Side {
    letters: Vec<u8>,
    protein: bool,
    /// Position in gap-list units from the start of the span.
    at: usize,
}

impl Side {
    fn total_units(&self) -> usize {
        self.letters.len() * if self.protein { 3 } else { 1 }
    }

    /// `n` columns in nucleotide layout.
    fn nucleotide_columns(&mut self, n: usize, out: &mut Vec<u8>) {
        for p in self.at..self.at + n {
            out.push(if !self.protein {
                self.letters[p]
            } else if p % 3 == 1 {
                self.letters[p / 3]
            } else {
                b'.'
            });
        }
        self.at += n;
    }

    /// `n / 3` columns in residue layout.
    fn residue_columns(&mut self, n: usize, out: &mut Vec<u8>) {
        for p in (self.at..self.at + n).step_by(3) {
            out.push(if self.protein {
                self.letters[p / 3]
            } else {
                translate_codon(&self.letters[p..p + 3])
            });
        }
        self.at += n;
    }
}

/// Rebuild the two rows of a record that aligns a nucleotide sequence to a
/// protein. Returns `(query_row, target_row, layout)`.
///
/// With `orient_c` set the nucleotide side is read on its minus strand,
/// whichever side that is; the rows always run along the protein.
pub fn reconstruct_translated<Q: SequenceSource + ?Sized, T: SequenceSource + ?Sized>(
    rec: &Record,
    kind: PairKind,
    query_src: &Q,
    target_src: &T,
) -> Result<(String, String, RowUnit)> {
    let cigar = rec
        .cigar
        .as_ref()
        .ok_or_else(|| Error::InvalidRecord("missing cigar".into()))?;
    let strand = rec.target_strand();
    let (q_strand, t_strand, q_protein) = match kind {
        PairKind::NucleotideProtein => (strand, Strand::Plus, false),
        PairKind::ProteinNucleotide => (Strand::Plus, strand, true),
        PairKind::Same => {
            return Err(Error::InvalidRecord(
                "reconstruct_translated needs one nucleotide and one protein side".into(),
            ))
        }
    };
    let q = query_src.get(&rec.query_id, rec.query_start, rec.query_end, q_strand)?;
    let t = target_src.get(&rec.target_id, rec.target_start, rec.target_end, t_strand)?;
    let mut qs = Side {
        letters: q.into_bytes(),
        protein: q_protein,
        at: 0,
    };
    let mut ts = Side {
        letters: t.into_bytes(),
        protein: !q_protein,
        at: 0,
    };
    let (q_need, t_need) = cigar.ungapped_span_lengths();
    if q_need as usize != qs.total_units() || t_need as usize != ts.total_units() {
        return Err(Error::SpanMismatch(format!(
            "gap list spans query={q_need} target={t_need} nucleotide equivalents but the \
             letters give query={} target={} for {}:{}-{} / {}:{}-{}",
            qs.total_units(),
            ts.total_units(),
            rec.query_id,
            rec.query_start,
            rec.query_end,
            rec.target_id,
            rec.target_start,
            rec.target_end
        )));
    }

    let in_frame = cigar.match0 % 3 == 0
        && cigar
            .pairs
            .iter()
            .all(|p| p.indel % 3 == 0 && p.match_after % 3 == 0);
    let unit = if in_frame {
        RowUnit::Residue
    } else {
        RowUnit::Nucleotide
    };
    let (mut q_row, mut t_row) = (Vec::new(), Vec::new());
    let mut both = |qs: &mut Side, ts: &mut Side, q_n: usize, t_n: usize| {
        let cols = q_n.max(t_n);
        let per = if in_frame { 3 } else { 1 };
        for (side, n, row) in [(&mut *qs, q_n, &mut q_row), (&mut *ts, t_n, &mut t_row)] {
            if n == 0 {
                row.extend(std::iter::repeat_n(b'-', cols / per));
            } else if in_frame {
                side.residue_columns(n, row);
            } else {
                side.nucleotide_columns(n, row);
            }
        }
    };
    let m0 = cigar.match0 as usize;
    if m0 > 0 {
        both(&mut qs, &mut ts, m0, m0);
    }
    for p in &cigar.pairs {
        let n = p.indel.unsigned_abs() as usize;
        if p.indel > 0 {
            both(&mut qs, &mut ts, 0, n);
        } else if p.indel < 0 {
            both(&mut qs, &mut ts, n, 0);
        }
        let m = p.match_after as usize;
        if m > 0 {
            both(&mut qs, &mut ts, m, m);
        }
    }
    let text = |v: Vec<u8>| {
        String::from_utf8(v).map_err(|_| Error::InvalidRecord("letters are not ASCII".into()))
    };
    Ok((text(q_row)?, text(t_row)?, unit))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_code() {
        assert_eq!(translate_codon(b"ATG"), b'M');
        assert_eq!(translate_codon(b"taa"), b'*');
        assert_eq!(translate_codon(b"TGG"), b'W');
        assert_eq!(translate_codon(b"GGN"), b'X');
        assert_eq!(translate_codon(b"GCU"), b'A');
    }
}
