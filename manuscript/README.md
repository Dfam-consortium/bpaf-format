# Reproducing the numbers in the BPAF paper

Status: a first collection, not yet a single runnable pipeline. The programs
here are the ones that produced the paper's numbers, moved from a scratch
directory on 2026-12-01. The commands below are the ones that were run, with
paths shortened; they have not been re-run end to end from this folder.

## Contents

| Path | What it is |
|---|---|
| `../examples/align2bpaf.rs` | `.align` to BPAF, CAF, PAF, SAM and FastGA input |
| `tools/` | Cargo project with the measurement programs (below) |
| `patches/fastga-178afcb-local.patch` | Local changes to FastGA commit 178afcb used for the `.1aln` rows |
| `results/` | Raw output of the runs the paper quotes |

Programs in `tools/` (`cargo build --release` there):

| Program | Use |
|---|---|
| `embed in.bpaf lib.fa out.bpaf [genome.fa]` | Rewrite a file with the library, and optionally the genome, embedded |
| `verify file.bpaf [genome.fa]` | Rebuild both rows of every record from embedded sequences |
| `readultra file.bpaf genome.fa` | Check a file written by ultra-rs: unit names, rebuild every record |
| `bpafscan file.bpaf` | Read-speed test: decode all records and total spans, scores and gaps |
| `pafscan file.paf` | The same totals from PAF text |
| `gapcost file.bpaf` | Bytes per gap in the gap list, and as BAM operations and CIGAR text |
| `cmppaf orig.paf recovered.paf` | Compare gap structure before and after a `.1aln` round trip |
| `encdump` | Hex of the sequence-extension entry for each sequence on stdin |

## Inputs

- Human: `hg38.fa.align` from RepeatMasker 4.2.6 with Dfam 4.0 (rmblast),
  the hg38 FASTA and its `.fai`.
- *D. melanogaster*: `dm6.fa.align`, same versions.
- Repeat library for embedding: exported from FamDB (Dfam 4.0) with
  `famdb.py -i Libraries/famdb families -f fasta_name --include-class-in-name -ad 'Homo sapiens'`.
- Other software: samtools/htslib 1.24 (through pysam 0.24.1), zstd, pigz,
  FastGA commit 178afcb with the patch here, ultra-rs 0.3.1.

## Table 3: sizes

```sh
align2bpaf hg38.fa.align hg38.bpaf --caf hg38.caf --paf hg38.paf --sam hg38.sam.body
cat hg38.sam.body.header hg38.sam.body > hg38.sam
bpaf_info --dump hg38.bpaf > hg38.tsv
samtools view -u -o hg38.u.bam hg38.sam
samtools view -b -o hg38.bam hg38.sam
samtools sort -m 1G -o hg38.sorted.bam hg38.bam
samtools view -C --output-fmt-option no_ref=1 -o hg38.cram hg38.sorted.bam
# for each file F: wc -c F; pigz -c F | wc -c; zstd -19 -c F | wc -c
```

Embedded sequences:

```sh
embed hg38.bpaf human.fa hg38.lib.bpaf             # library only
embed hg38.bpaf human.fa hg38.all.bpaf hg38.fa     # library and genome
verify hg38.lib.bpaf hg38.fa
verify hg38.all.bpaf
```

`.1aln` (FastGA, patched):

```sh
align2bpaf hg38.fa.align t.bpaf --fastga-paf raw.x.paf --fastga-lib lib.fa
awk -F'\t' -v OFS='\t' 'NR==FNR{L[$1]=$2;next}{$7=L[$6];print}' lib.fa.len raw.x.paf > hg38x.paf
FAtoGDB hg38.fa hg38;  FAtoGDB lib.fa lib
PAFtoALN -T16 hg38x.paf hg38.1gdb lib.1gdb
ALNtoPAF -x hg38x.1aln > rec.paf
cmppaf hg38x.paf rec.paf
```

Query lengths in the PAF were set to the lengths in the GDB before
`PAFtoALN`; that step is not scripted here. See `results/results_1aln.txt`.

The dm6 numbers use the same commands on `dm6.fa.align`
(`results/results_dm6.txt`).

## Table 5: read speed

Five runs each, one thread, files in the page cache; the paper gives the median.

```sh
bpafscan hg38.bpaf
pafscan hg38.paf
gzip -dc hg38.paf.gz | pafscan /dev/stdin
zstd -dc hg38.paf.zst | pafscan /dev/stdin
samtools view -c -e 'ncigar>0 && [AS]>0 && rname!="x"' hg38.sam   # also .u.bam, .bam, .cram
bpaf_info hg38.bpaf                                                 # count by length prefix
```

## Tandem repeats (Section 4.2)

```sh
ultra -t 32 --bpaf -o hg38.ultra.bpaf hg38.fa
readultra hg38.ultra.bpaf hg38.fa
```

## Supplement S2: cost of a gap

```sh
gapcost hg38.bpaf; gapcost dm6.bpaf; gapcost hg38.ultra.bpaf
```

## Still missing

- One script that runs everything and writes the tables.
- The step that fixes query lengths for `PAFtoALN`.
- The cross-check of the crate's sequence encoder against the Python
  reference decoder.
