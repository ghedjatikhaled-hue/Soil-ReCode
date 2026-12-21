"""Deterministic synthetic frame perturbation controls; no hit-based selection."""
import gzip, hashlib, os, sys
from collections import Counter
from pathlib import Path
from urllib.parse import unquote
import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
from concurrent.futures import ProcessPoolExecutor
ROOT=Path(__file__).resolve().parent.parent
O=Path(__file__).resolve().parent
B4=ROOT/'soil_recode_external_b4'; B3=ROOT/'soil_recode_reannotation_b3'
B6=ROOT/'soil_recode_validation_b6'
seed='Soil-ReCode-B7-control-2026-12-21'
starts=set(CodonTable.unambiguous_dna_by_id[11].start_codons)
def rank(x):return hashlib.sha256((seed+'|'+x).encode()).hexdigest()
def one(acc):
    with gzip.open(B4/'dna'/f'{acc}.fna.gz','rt') as f: dna={r.id:str(r.seq).upper() for r in SeqIO.parse(f,'fasta')}
    with gzip.open(B4/'original_proteins'/f'{acc}.faa.gz','rt') as f: prot={r.id:str(r.seq).rstrip('*') for r in SeqIO.parse(f,'fasta')}
    records=[]; nc=Counter(); pc=Counter()
    for l in (B3/'negev_gff'/f'{acc}.gff').open():
        x=l.rstrip().split('\t')
        if len(x)!=9 or x[2]!='CDS' or x[7] not in ['0','1','2']:continue
        a={k:unquote(v) for k,v in (a.split('=',1) for a in x[8].split(';') if '=' in a)}
        records.append((x[0],int(x[3]),int(x[4]),x[6],int(x[7]),a)); nc[a.get('ID','')]+=1;pc[a.get('Parent','')]+=1
    pool=[];counts=Counter()
    for c,lo,hi,st,ph,a in records:
        if ph or a.get('pseudo')=='true' or a.get('partial')=='true' or a.get('exception') or a.get('transl_except') or a.get('transl_table')!='11' or not a.get('ID') or nc[a['ID']]!=1 or (a.get('Parent') and pc[a['Parent']]!=1):continue
        pid=a.get('protein_id','');s=dna.get(c)
        if not s or pid not in prot or lo<=30 or hi>len(s)-30: continue
        nt=s[lo-1:hi]; nt=nt if st=='+' else str(Seq(nt).reverse_complement())
        if set(nt)-set('ACGT'):continue
        try: aa=str(Seq(nt).translate(table=11,cds=True))
        except ValueError:continue
        if aa!=prot[pid] or len(aa)<30:continue
        counts['verified_archive_phase0']+=1
        for phase in (1,2):
            z=nt[phase:]; z=z[:len(z)//3*3]; alt=str(Seq(z).translate(table=11)).rstrip('*')
            if '*' in alt or len(alt)<30 or abs(len(alt)-len(aa))>1 or aa==alt:continue
            if z[:3] in starts:alt='M'+alt[1:]
            h=rank(f'{acc}|{c}|{lo}|{hi}|{st}|{phase}')
            pool.append(dict(acc=acc,contig=c,start=lo,end=hi,strand=st,locus=a.get('locus_tag',''),protein_id=pid,synthetic_phase=phase,rank=h,nt_gc=(nt.count('G')+nt.count('C'))/len(nt),correct_aa=aa,shifted_aa=alt))
    # 10 per MAG, unique loci, independent of homology
    chosen=[]; used=set()
    for r in sorted(pool,key=lambda r:r['rank']):
        key=(r['contig'],r['start'],r['end'],r['strand'])
        if key in used:continue
        used.add(key);chosen.append(r)
        if len(chosen)==10:break
    counts['eligible_stop_free_shift_pairs']=len(pool)
    counts['chosen']=len(chosen)
    n=sum(len(s) for s in dna.values());g=sum(s.count('G')+s.count('C') for s in dna.values())
    counts['genome_gc']=g/n;counts['genome_nt']=n
    return chosen,dict(acc=acc,**counts)
if __name__=='__main__':
    ids=sorted(pd.read_csv(B4/'projectwide_exported_protein_audit.csv').acc)
    with ProcessPoolExecutor(max_workers=5) as pool: result=list(pool.map(one,ids))
    rows=[r for rs,_ in result for r in rs]
    pd.DataFrame([x[1] for x in result]).to_csv(O/'control_sampling_by_MAG.csv',index=False)
    with (O/'synthetic_control_queries.faa').open('w') as f:
        for i,r in enumerate(rows):
            r['pair_id']=f'C{i:04d}'
            for name,tag in [('correct_aa','true'),('shifted_aa','shift')]:
                f.write(f">{r['pair_id']}_{tag}\n{r[name]}\n")
                r[name+'_len']=len(r[name]);del r[name]
    pd.DataFrame(rows).to_csv(O/'synthetic_control_pairs.csv',index=False)
    print('Controls',len(rows),'MAGs',len({r['acc'] for r in rows}),flush=True)
