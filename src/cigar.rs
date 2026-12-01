//! Compact BPAF CIGAR (spec §5).

use crate::error::{Error, Result};
use crate::varint::{put_uleb, zigzag, Cursor};
use std::cmp::Ordering;
use std::fmt;

/// Which sequence a textual CIGAR string is referenced against.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reference {
    Query,
    Target,
}

/// A single *(indel, match)* pair.
///
/// * `indel > 0` — `indel` gap characters in the **query** (query `-`, target letters).
/// * `indel < 0` — `|indel|` gap characters in the **target** (target `-`, query letters).
/// * `match_after` — ungapped match run following the indel (may be 0).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Pair {
    pub indel: i64,
    pub match_after: u64,
}

impl Pair {
    pub fn new(indel: i64, match_after: u64) -> Self {
        Pair { indel, match_after }
    }
}

/// An alignment's gap structure: a leading ungapped run, then *(indel, match)* pairs.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Cigar {
    pub match0: u64,
    pub pairs: Vec<Pair>,
}

impl Cigar {
    pub fn new(match0: u64, pairs: Vec<Pair>) -> Self {
        Cigar { match0, pairs }
    }

    /// Ungapped letter counts this CIGAR consumes, as `(query_letters, target_letters)` (spec §5.1).
    pub fn ungapped_span_lengths(&self) -> (u64, u64) {
        let mut q = self.match0;
        let mut t = self.match0;
        for p in &self.pairs {
            match p.indel.cmp(&0) {
                Ordering::Greater => t += p.indel as u64, // gaps in query, letters in target
                Ordering::Less => q += p.indel.unsigned_abs(), // gaps in target, letters in query
                Ordering::Equal => {}
            }
            q += p.match_after;
            t += p.match_after;
        }
        (q, t)
    }

    /// Derive a CIGAR from two equal-length aligned rows.
    ///
    /// Columns where *both* rows hold `-` carry no information and are skipped,
    /// matching the reference codec.
    pub fn from_aligned(query_row: &str, target_row: &str) -> Result<Cigar> {
        let top: Vec<char> = query_row.chars().collect();
        let bot: Vec<char> = target_row.chars().collect();
        if top.len() != bot.len() {
            return Err(Error::InvalidRecord(format!(
                "aligned rows must be equal length (query {}, target {})",
                top.len(),
                bot.len()
            )));
        }

        let n = top.len();
        let mut i = 0usize;
        let mut match0: u64 = 0;
        let mut pairs: Vec<Pair> = Vec::new();

        while i < n {
            let tgap = top[i] == '-';
            let bgap = bot[i] == '-';

            if tgap && !bgap {
                // gap in QUERY => +indel
                let mut j = i;
                while j < n && top[j] == '-' && bot[j] != '-' {
                    j += 1;
                }
                pairs.push(Pair::new((j - i) as i64, 0));
                i = j;
                continue;
            }
            if !tgap && bgap {
                // gap in TARGET => -indel
                let mut j = i;
                while j < n && top[j] != '-' && bot[j] == '-' {
                    j += 1;
                }
                pairs.push(Pair::new(-((j - i) as i64), 0));
                i = j;
                continue;
            }
            if tgap && bgap {
                i += 1; // gap-gap column: nothing to record
                continue;
            }

            let mut j = i;
            while j < n && top[j] != '-' && bot[j] != '-' {
                j += 1;
            }
            let run = (j - i) as u64;
            match pairs.last_mut() {
                Some(last) => last.match_after += run,
                None => match0 += run,
            }
            i = j;
        }

        Ok(Cigar { match0, pairs })
    }

    /// Rebuild the two aligned rows from ungapped substrings.
    ///
    /// Strict: the letters supplied must be exactly consumed.
    pub fn rebuild_aligned(
        &self,
        query_ungapped: &str,
        target_ungapped: &str,
    ) -> Result<(String, String)> {
        let top: Vec<char> = query_ungapped.chars().collect();
        let bot: Vec<char> = target_ungapped.chars().collect();
        let (q_need, t_need) = self.ungapped_span_lengths();
        if top.len() as u64 != q_need || bot.len() as u64 != t_need {
            return Err(Error::SpanMismatch(format!(
                "need query={} (have {}), target={} (have {})",
                q_need,
                top.len(),
                t_need,
                bot.len()
            )));
        }

        let mut ti = 0usize;
        let mut bi = 0usize;
        let mut out_t = String::with_capacity(top.len() + bot.len());
        let mut out_b = String::with_capacity(top.len() + bot.len());

        let m0 = self.match0 as usize;
        out_t.extend(&top[ti..ti + m0]);
        ti += m0;
        out_b.extend(&bot[bi..bi + m0]);
        bi += m0;

        for p in &self.pairs {
            match p.indel.cmp(&0) {
                Ordering::Greater => {
                    // gaps in QUERY, letters consumed from TARGET
                    let n = p.indel as usize;
                    out_t.extend(std::iter::repeat_n('-', n));
                    out_b.extend(&bot[bi..bi + n]);
                    bi += n;
                }
                Ordering::Less => {
                    // gaps in TARGET, letters consumed from QUERY
                    let n = p.indel.unsigned_abs() as usize;
                    out_t.extend(&top[ti..ti + n]);
                    out_b.extend(std::iter::repeat_n('-', n));
                    ti += n;
                }
                Ordering::Equal => {}
            }
            let m = p.match_after as usize;
            if m > 0 {
                out_t.extend(&top[ti..ti + m]);
                ti += m;
                out_b.extend(&bot[bi..bi + m]);
                bi += m;
            }
        }

        Ok((out_t, out_b))
    }

    /// Render as a textual CIGAR string, e.g. `5M2I5M3D2M`.
    pub fn to_cigar_string(&self, reference: Reference) -> String {
        let mut s = String::new();
        if self.match0 > 0 {
            s.push_str(&format!("{}M", self.match0));
        }
        for p in &self.pairs {
            if p.indel != 0 {
                let op = match (reference, p.indel > 0) {
                    (Reference::Query, true) => 'I',
                    (Reference::Query, false) => 'D',
                    (Reference::Target, true) => 'D',
                    (Reference::Target, false) => 'I',
                };
                s.push_str(&format!("{}{}", p.indel.unsigned_abs(), op));
            }
            if p.match_after > 0 {
                s.push_str(&format!("{}M", p.match_after));
            }
        }
        s
    }

    pub(crate) fn encode(&self, out: &mut Vec<u8>) {
        put_uleb(self.pairs.len() as u64, out);
        put_uleb(self.match0, out);
        for p in &self.pairs {
            put_uleb(zigzag(p.indel), out);
            put_uleb(p.match_after, out);
        }
    }

    pub(crate) fn decode(c: &mut Cursor<'_>) -> Result<Cigar> {
        let npairs = c.uleb("cigar npairs")?;
        let match0 = c.uleb("cigar match0")?;
        // Each pair costs >= 2 bytes, so this cannot over-allocate on a hostile file.
        if npairs > c.remaining() as u64 / 2 {
            return Err(Error::Truncated {
                what: "cigar pairs",
            });
        }
        let mut pairs = Vec::with_capacity(npairs as usize);
        for _ in 0..npairs {
            let indel = c.zigzag_uleb("cigar indel")?;
            let match_after = c.uleb("cigar match_after")?;
            pairs.push(Pair::new(indel, match_after));
        }
        Ok(Cigar { match0, pairs })
    }
}

impl fmt::Display for Cigar {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.to_cigar_string(Reference::Query))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spec_example_5_2() {
        let c = Cigar::new(5, vec![Pair::new(2, 5), Pair::new(-3, 2)]);
        assert_eq!(c.to_cigar_string(Reference::Query), "5M2I5M3D2M");
        assert_eq!(c.to_cigar_string(Reference::Target), "5M2D5M3I2M");
        // query_letters = 5 + 5 + 2 + 3 ; target_letters = 5 + 5 + 2 + 2
        assert_eq!(c.ungapped_span_lengths(), (15, 14));
    }

    #[test]
    fn from_aligned_matches_spec_example() {
        //                      5M     2I    5M     3D    2M
        let q = concat!("AAAAA", "--", "CCCCC", "GGG", "TT");
        let t = concat!("AAAAA", "NN", "CCCCC", "---", "TT");
        let c = Cigar::from_aligned(q, t).unwrap();
        assert_eq!(c, Cigar::new(5, vec![Pair::new(2, 5), Pair::new(-3, 2)]));
        assert_eq!(c.to_cigar_string(Reference::Query), "5M2I5M3D2M");
    }

    #[test]
    fn from_aligned_leading_indel() {
        let c = Cigar::from_aligned("--AC", "GGAC").unwrap();
        assert_eq!(c.match0, 0);
        assert_eq!(c.pairs, vec![Pair::new(2, 2)]);
    }

    #[test]
    fn rebuild_roundtrips() {
        let q = "AAAAA--CCCCCGGGTT";
        let t = "AAAAANNCCCCC---TT";
        let c = Cigar::from_aligned(q, t).unwrap();
        let qu: String = q.chars().filter(|&ch| ch != '-').collect();
        let tu: String = t.chars().filter(|&ch| ch != '-').collect();
        assert_eq!(
            c.rebuild_aligned(&qu, &tu).unwrap(),
            (q.to_string(), t.to_string())
        );
    }

    #[test]
    fn rebuild_rejects_wrong_letter_counts() {
        let c = Cigar::new(5, vec![]);
        assert!(matches!(
            c.rebuild_aligned("AAAA", "AAAAA"),
            Err(Error::SpanMismatch(_))
        ));
    }

    #[test]
    fn unequal_rows_rejected() {
        assert!(Cigar::from_aligned("AAA", "AA").is_err());
    }
}
