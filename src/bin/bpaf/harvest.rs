//! Sequence letters collected from alignment rows, for input that comes
//! without its sequence files.

use std::collections::BTreeMap;

use bpaf_format::translate::PairKind;
use bpaf_format::v1::{self, Alphabet};
use bpaf_format::complement;

use crate::hit::Hit;

/// The stretches of one sequence seen so far: (0-based start, offset into
/// `letters`, length), in the order they were seen.
#[derive(Default)]
struct Seen {
    alphabet: Alphabet,
    letters: Vec<u8>,
    pieces: Vec<(u64, usize, usize)>,
}

/// One sequence's stretches, merged: 1-based start and forward-strand letters.
pub type Stretches = Vec<(u64, Vec<u8>)>;

#[derive(Default)]
pub struct Harvest {
    seqs: BTreeMap<String, Seen>,
    /// Rows that could not be used: a translated nucleotide row, a circular
    /// target, or a row whose letter count is not the span's length.
    pub unusable: u64,
}

impl Harvest {
    /// Take the query row (`side` 0) or target row (`side` 1) of `hit`.
    pub fn add(&mut self, hit: &Hit, side: usize) {
        let r = &hit.rec;
        let kind = v1::pair_kind(hit.q_alphabet, hit.t_alphabet);
        let (name, row, start, end, alphabet) = if side == 0 {
            (&r.query_id, &hit.q_row, r.query_start, r.query_end, hit.q_alphabet)
        } else {
            (&r.target_id, &hit.t_row, r.target_start, r.target_end, hit.t_alphabet)
        };
        // A translated alignment shows its nucleotide side as residues.
        let translated = match kind {
            PairKind::Same => false,
            PairKind::NucleotideProtein => side == 0,
            PairKind::ProteinNucleotide => side == 1,
        };
        if translated || (side == 1 && r.target_circular) || end < start {
            self.unusable += 1;
            return;
        }
        let mut letters: Vec<u8> = row.bytes().filter(|&b| b != b'-').collect();
        if letters.len() as u64 != end - start + 1 {
            self.unusable += 1;
            return;
        }
        // Only a nucleotide target is shown on its other strand.
        if side == 1 && r.orient_c && kind == PairKind::Same {
            letters.reverse();
            for b in &mut letters {
                *b = complement(*b);
            }
        }
        let seen = self.seqs.entry(name.clone()).or_default();
        seen.alphabet = alphabet;
        seen.pieces.push((start - 1, seen.letters.len(), letters.len()));
        seen.letters.extend_from_slice(&letters);
    }

    /// Each sequence's stretches merged, or where two alignments show
    /// different letters at one position.
    pub fn finish(self) -> impl Iterator<Item = (String, Alphabet, Result<Stretches, String>)> {
        self.seqs.into_iter().map(|(name, mut seen)| {
            seen.pieces.sort_unstable();
            let mut out: Stretches = Vec::new();
            for &(at, offset, len) in &seen.pieces {
                let piece = &seen.letters[offset..offset + len];
                match out.last_mut() {
                    Some((first, held)) if at <= *first - 1 + held.len() as u64 => {
                        let skip = (at - (*first - 1)) as usize;
                        let shared = (held.len() - skip).min(len);
                        // A masked letter (N, or X in a protein) gives way to
                        // the letter another alignment shows there.
                        let protein = seen.alphabet == Alphabet::Protein;
                        let masked = |b: u8| {
                            let b = b.to_ascii_uppercase();
                            b == b'X' || (b == b'N' && !protein)
                        };
                        for (k, (have, &new)) in held[skip..skip + shared].iter_mut().zip(piece).enumerate() {
                            if have.eq_ignore_ascii_case(&new) || masked(new) {
                                continue;
                            }
                            if !masked(*have) {
                                let why = format!(
                                    "{name}: position {} is shown as {} and as {}",
                                    at + 1 + k as u64,
                                    *have as char,
                                    new as char
                                );
                                return (name, seen.alphabet, Err(why));
                            }
                            *have = new;
                        }
                        held.extend_from_slice(&piece[shared..]);
                    }
                    _ => out.push((at + 1, piece.to_vec())),
                }
            }
            (name, seen.alphabet, Ok(out))
        })
    }
}
