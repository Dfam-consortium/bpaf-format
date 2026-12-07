#!/bin/sh
# Rebuild the BLAST fixtures in this directory.
#
#   sh make_fixtures.sh <dnaq.fa> <peps.fa> <blast-bin-dir>
#
# dnaq.fa must hold a sequence named chr4_part1 (dm6 chr4:100001-160000) and
# peps.fa the RepeatMasker protein library. Written for BLAST+ 2.17.1.
set -e
DNA=$1 PEPS=$2 B=$3
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
python3 - "$DNA" "$PEPS" "$here" <<'PY'
import sys, random
def fa(p):
    n=None;s=[]
    for l in open(p):
        l=l.rstrip()
        if l.startswith('>'):
            if n: yield n,''.join(s)
            n=l[1:].split()[0];s=[]
        else: s.append(l)
    if n: yield n,''.join(s)
dna=dict(fa(sys.argv[1]))['chr4_part1']
a,b=dna[14900:15800],dna[44200:45100]
out=sys.argv[3]
w=lambda p,recs: open(f'{out}/{p}','w').write(''.join(f'>{n}\n{s}\n' for n,s in recs))
w('dna_query.fa',[('fragA',a),('fragB',b)])
want=['I-5_DK_pol#LINE/I','Jockey-1_DVi_pol#LINE/I-Jockey']
peps=list(fa(sys.argv[2]))
keep=[(n,s) for n,s in peps if n in want]
keep+= [(n,s) for n,s in peps if n.startswith('Jockey-1') and n not in want][:3]
w('proteins.fa',keep)
w('protein_query.fa',keep[:2])
# A subject for blastn: fragB with small edits, then the reverse complement of fragA.
random.seed(7)
m=list(b)
for i in sorted(random.sample(range(50,850),12),reverse=True):
    r=random.random()
    if r<0.5: m[i]=random.choice('ACGT')
    elif r<0.75: del m[i:i+random.randint(1,3)]
    else: m[i:i]=random.choices('ACGT',k=random.randint(1,3))
rc=a[::-1].translate(str.maketrans('ACGTacgt','TGCAtgca'))
w('dna_subject.fa',[('subj1',''.join(m)+'NNNNNNNNNN'+rc)])
PY
cd "$here"
"$B/makeblastdb" -in proteins.fa -dbtype prot -out "$tmp/p" >/dev/null
"$B/makeblastdb" -in dna_query.fa -dbtype nucl -out "$tmp/d" >/dev/null
"$B/makeblastdb" -in dna_subject.fa -dbtype nucl -out "$tmp/s" >/dev/null
"$B/blastx"  -query dna_query.fa     -db "$tmp/p" -evalue 1e-5 -out blastx.txt
"$B/tblastn" -query protein_query.fa -db "$tmp/d" -evalue 1e-5 -out tblastn.txt
"$B/blastp"  -query protein_query.fa -db "$tmp/p" -evalue 1e-5 -out blastp.txt
"$B/blastn"  -query dna_query.fa     -db "$tmp/s" -evalue 1e-5 -out blastn.txt
rm -rf "$tmp"
