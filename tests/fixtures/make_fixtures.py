#!/usr/bin/env python3
"""Regenerate the BPAF/FASTA test fixtures.

Run from the crate root with RMSK-Proto importable:

    PYTHONPATH=../RMSK-Proto python3 tests/fixtures/make_fixtures.py

Produces `python_reference.bpaf`, `python_empty.bpaf`, `query.fa`, and
`target.fa`. The BPAF files are written by the *Python codec*
(`telib/formats/bpaf.py`), which is the point: the Rust crate is tested against
bytes it did not produce. The FASTA files are built so that each record's
coordinates address exactly the ungapped letters its CIGAR consumes.
"""
import random
import sys
from pathlib import Path

from telib.formats import bpaf as P

HERE = Path(__file__).parent
FILLER = "ACGT"


def revcomp(s: str) -> str:
    return s[::-1].translate(str.maketrans("ACGTN", "TGCAN"))


def make_seq(length: int, rng: random.Random) -> list[str]:
    return [rng.choice(FILLER) for _ in range(length)]


def plant(seq: list[str], start: int, letters: str) -> None:
    """Write `letters` at 1-based, fully-closed position `start`."""
    seq[start - 1 : start - 1 + len(letters)] = list(letters)


def write_fasta(path: Path, seqs: dict[str, list[str]]) -> None:
    with open(path, "w") as fh:
        for name, chars in seqs.items():
            s = "".join(chars)
            fh.write(f">{name}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i : i + 60] + "\n")


def main() -> int:
    rng = random.Random(20260708)

    # The three records, as aligned rows plus coordinates.
    #   rec0: chr1:101-118 (+) vs AluY:5000-5017
    #   rec1: chr2:1-30    (-) vs L1HS:900-929
    #   rec2: chr1:7-12    (+) vs MIR:40-47
    rec0_q, rec0_t = "ACGTACGT--ACGTACGTAC", "ACGTACGTTTACGT--GTAC"
    rec1_q = "ACGTACGTACGTACGTACGTACGTACGTAC"[:30]
    rec1_t = "ACGTTTGGCCAATTGGCCAATTGGCCAAGT"
    rec2_q, rec2_t = "--ACGTAC--", "GGACGT--CC"

    def ungap(row: str) -> str:
        return row.replace("-", "")

    chr1 = make_seq(200, rng)
    chr2 = make_seq(60, rng)
    aluy = make_seq(5100, rng)
    l1hs = make_seq(1000, rng)
    mir = make_seq(100, rng)

    plant(chr1, 101, ungap(rec0_q))
    plant(aluy, 5000, ungap(rec0_t))

    plant(chr2, 1, rec1_q)
    # rec1 is orient_c: the aligned target row is the reverse complement of
    # L1HS[900..929], so store the reverse complement of the row.
    plant(l1hs, 900, revcomp(rec1_t))

    plant(chr1, 7, ungap(rec2_q))
    plant(mir, 40, ungap(rec2_t))

    write_fasta(HERE / "query.fa", {"chr1": chr1, "chr2": chr2})
    write_fasta(HERE / "target.fa", {"AluY": aluy, "L1HS": l1hs, "MIR": mir})

    recs = [
        P.BpafRecord(
            query_id="chr1", target_id="AluY",
            query_start=101, query_end=118, target_start=5000, target_end=5017,
            orient_c=False, scoring_system="20p43g.matrix",
            score_f=2345.5, evalue_f=1e-40, div_pm=1234, bit_score_f=88.25,
            bpaf_cigar=P._build_cigar_from_aligned(rec0_q, rec0_t),
        ),
        P.BpafRecord(
            query_id="chr2", target_id="L1HS",
            query_start=1, query_end=30, target_start=900, target_end=929,
            orient_c=True, scoring_system=None,
            bpaf_cigar=P._build_cigar_from_aligned(rec1_q, rec1_t),
        ),
        P.BpafRecord(
            query_id="chr1", target_id="MIR",
            query_start=7, query_end=12, target_start=40, target_end=47,
            orient_c=False, scoring_system="20p43g.matrix", score_f=-12.0,
            bpaf_cigar=P._build_cigar_from_aligned(rec2_q, rec2_t),
        ),
    ]

    (HERE / "python_reference.bpaf").write_bytes(P.encode(recs))
    (HERE / "python_empty.bpaf").write_bytes(P.encode([]))

    # Self-check: decode what we wrote and rebuild the rows from the FASTA.
    class Fasta:
        def __init__(self, path):
            self.seqs, name = {}, None
            for line in open(path):
                line = line.strip()
                if line.startswith(">"):
                    name = line[1:]
                    self.seqs[name] = []
                else:
                    self.seqs[name].append(line)
            self.seqs = {k: "".join(v) for k, v in self.seqs.items()}

        def get(self, sid, start, end, strand):
            sub = self.seqs[sid][start - 1 : end]
            return sub if strand == "+" else revcomp(sub)

    q, t = Fasta(HERE / "query.fa"), Fasta(HERE / "target.fa")
    expected = [(rec0_q, rec0_t), (rec1_q, rec1_t), (rec2_q, rec2_t)]
    for rec, (eq, et) in zip(P.decode(str(HERE / "python_reference.bpaf")), expected):
        aq, at = P._rebuild_aligned(
            q.get(rec.query_id, rec.query_start, rec.query_end, "+"),
            t.get(rec.target_id, rec.target_start, rec.target_end,
                  "-" if rec.orient_c else "+"),
            rec.bpaf_cigar,
        )
        assert (aq, at) == (eq, et), f"{rec.query_id}: {aq!r} {at!r} != {eq!r} {et!r}"
        print(f"ok {rec.query_id} vs {rec.target_id}: {P.bpaf_to_cigar_string(rec.bpaf_cigar)}")

    print("all fixtures self-check clean")
    return 0


if __name__ == "__main__":
    sys.exit(main())
