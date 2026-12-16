#!/usr/bin/env python3
"""Sample the centromeric satellite repeats used for the similarity-decay analysis.
For each species with a centromeric satellite, take the repeats of its centromeric
satellite families (TRASH classes listed in the satellite-family table) from the
filtered TRASH repeat tables, keep sequences >= 50 bp made of A/C/G/T/N, and draw a
random 10% (at most 1,000) per species (seed 42)."""
import tarfile, csv, re, random, collections, io, math, sys
random.seed(42)
csv.field_size_limit(10**9)   # some TRASH repeat rows exceed the default csv field limit
TAR="/home/jg2070/Desktop/dtol_review_August/November2026_finalsubmission_files/filtered_repeats_csvs_021126.tar.gz"
MET="/home/jg2070/Desktop/dtol_review_August/November2026_finalsubmission_files/cen_satellite_families_Nov_2026.csv"
OUT="/home/jg2070/Desktop/dtol_review_August/November2026_finalsubmission_files/sampled_repeats_nov2026.fasta"
norm=lambda x: re.sub(r'\.(fa|fasta)$','',str(x)).lower()
spcode=lambda x: re.sub(r'[0-9].*$','', norm(x))
fam=collections.defaultdict(set); spc={}
with open(MET) as fh:
    r=csv.DictReader(fh)
    for row in r:
        k=norm(row['fasta']); fam[k].add(str(row['TRASH_new_class']).strip()); spc[k]=spcode(row['fasta'])
def entrykey(name):
    b=re.sub(r'.*/','',name); b=re.sub(r'_repeats_filtered\.csv$','',b); b=re.sub(r'_merged$','',b); b=re.sub(r'\.(fa|fasta)$','',b); return b.lower()
res={}; done=0
with tarfile.open(TAR,'r:gz') as tf:
    for mem in tf:
        if not mem.name.endswith('_repeats_filtered.csv'): continue
        k=entrykey(mem.name)
        if k not in fam: continue
        fams=fam[k]; sp=spc[k]
        rdr=csv.reader(io.TextIOWrapper(tf.extractfile(mem),'utf-8'))
        header=next(rdr)
        si=header.index('sequence') if 'sequence' in header else 10
        ci=header.index('new_class') if 'new_class' in header else 11
        seqs=[]
        for row in rdr:
            if len(row)<=max(si,ci): continue
            if row[ci].strip() in fams:
                s=row[si].strip().upper()
                if s and s!='NA' and len(s)>=50 and set(s)<=set('ACGTN'): seqs.append(s)
        tgt=min(1000,max(1,math.ceil(0.10*len(seqs))))
        if len(seqs)>tgt: seqs=random.sample(seqs,tgt)
        res[sp]=seqs; done+=1
        print(f"[{done}/165] {sp}: {len(seqs)} seqs (from {k})",flush=True)
with open(OUT,'w') as o:
    n=0
    for sp,seqs in res.items():
        for i,s in enumerate(seqs): o.write(f">{sp}__{i}\n{s}\n"); n+=1
print(f"DONE species={len(res)} seqs={n} -> {OUT}",flush=True)
