"""Compare a frozen cohort on exactly the same assembly; never infer absence from missing GFF."""
import csv,gzip,hashlib,json,os,bisect
from pathlib import Path
from urllib.parse import unquote
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
import pandas as pd,pyrodigal
from Bio.Data import CodonTable
from Bio.Seq import Seq
B2=Path('../soil_recode_taxonomy_b2')
p=pd.read_csv(B2/'frozen_genome_panel.csv')
# all 30 QC soils, 5 preexisting external/other-lineage references, all 7 Arizona family genomes.
rows=[]
for r in p.itertuples():
 if r.soil_genus_qc or r.genus!='Rubrobacter_D' or r.environment=='marine':
  rows.append(dict(acc=r.acc,cohort='primary_soil' if r.primary_species_rep else 'secondary_soil' if r.soil_genus_qc else 'reference_control',gff=bool(r.deposited_gff),fasta=str(B2/'genomes'/f'{r.acc}.fna'),genus=r.genus,quality70_5=bool(r.quality70_5),project=r.ncbi_project))
a=pd.read_csv(B2/'arizona_MAG_quality_all.csv')
for f in sorted((B2/'arizona_genomes').glob('*.fna')):
 x=a[a.MAG.eq(f.stem)].iloc[0]
 rows.append(dict(acc=f.stem,cohort='external_arizona',gff=False,fasta=str(f),genus=x.Genus,quality70_5=(x.Completeness>=70 and x.Contamination<=5),project='Arizona_2025'))
pd.DataFrame(rows).to_csv('analysis_cohort.csv',index=False)
P=Path('per_genome');P.mkdir(exist_ok=True)
table=CodonTable.unambiguous_dna_by_id[11]
def attrs(x):
 return {k:unquote(v) for k,v in (a.split('=',1) for a in x.split(';') if '=' in a)}
def fasta(p):
 return {x.splitlines()[0].split()[0]:''.join(x.splitlines()[1:]).upper() for x in p.read_text().split('>')[1:]}
def write_csv(path,items):
 pd.DataFrame(items).to_csv(path,index=False)
def validate(dna,aa,partial_begin,partial_end,trans_table):
 if partial_begin or partial_end or trans_table!=11 or len(dna)%3 or set(dna)-set('ACGT'):return False
 if dna[:3] not in table.start_codons or dna[-3:] not in table.stop_codons:return False
 try:return str(Seq(dna).translate(table=11,cds=True))==aa
 except Exception:return False
def one(r):
 acc=r['acc'];seq=fasta(Path(r['fasta']));gx=Path(r['fasta']).with_suffix('.gff')
 ann=[];feat=defaultdict(list);parents={};idcounts=Counter(); skipped=[]
 if r['gff']:
  if not gx.exists():raise FileNotFoundError(gx)
  for l in gx.open():
   if l.startswith('#'):continue
   x=l.rstrip('\n').split('\t')
   if len(x)!=9:continue
   c,source,typ,st,en,_,strand,phase,att=x
   if c not in seq:raise ValueError((acc,c))
   st,en=int(st),int(en);at=attrs(att)
   if not(1<=st<=en<=len(seq[c])):
    # A circular-origin feature can extend coordinates past the sequence length.
    # Exclude from exact CDS audits and guard both wrapped segments for overlap.
    skipped.append(dict(acc=acc,contig=c,start=st,end=en,contig_length=len(seq[c]),type=typ,attributes=x[8]))
    if 1<=st<=len(seq[c])<en<=2*len(seq[c]):
     feat[c].extend([(st,len(seq[c]),strand,typ,at.get('ID','')),(1,en-len(seq[c]),strand,typ,at.get('ID',''))])
    continue
   if typ in {'gene','pseudogene','CDS','rRNA','tRNA','ncRNA','tmRNA','misc_RNA','RNA'}:
    feat[c].append((st,en,strand,typ,at.get('ID','')))
   if typ in ['gene','pseudogene']:
    parents[at.get('ID','')]=dict(pseudo=typ=='pseudogene' or at.get('pseudo','').lower()=='true' or at.get('gene_biotype')=='pseudogene',partial=at.get('partial','').lower()=='true')
   if typ!='CDS':continue
   i=at.get('ID',f'row{len(ann)}');idcounts[i]+=1
   ann.append(dict(acc=acc,contig=c,original_start=st,original_end=en,strand=strand,phase=phase,feature_id=i,parent=at.get('Parent',''),locus=at.get('locus_tag',''),product=at.get('product',''),note=at.get('Note',at.get('note','')),pseudo=at.get('pseudo','').lower()=='true',partial=at.get('partial','').lower()=='true',protein_id=at.get('protein_id',''),source=source,transl_table=at.get('transl_table','11'),exception=bool(at.get('exception') or at.get('transl_except'))))
  for x in ann:
   pa=parents.get(x['parent'],{})
   x['pseudo']=x['pseudo'] or pa.get('pseudo',False);x['partial']=x['partial'] or pa.get('partial',False)
   x['multipart']=idcounts[x['feature_id']]>1
 sb=defaultdict(list)
 for x in ann:sb[x['contig']].append(x)
 for c in sb:sb[c].sort(key=lambda x:x['original_start'])
 # index for efficient interval overlap (contig-local annotated sequences)
 fw={c:sorted(v) for c,v in feat.items()};fs={c:[x[0] for x in v] for c,v in fw.items()}
 # compute both metagenome and genome-trained modes; same Prodigal algorithm, sensitivity only.
 meta=pyrodigal.GeneFinder(meta=True,mask=True)
 trained=pyrodigal.GeneFinder(meta=False,mask=True)
 trained.train(*[s.encode() for s in seq.values()],translation_table=11)
 single=set()
 for c,s in seq.items():
  for g in trained.find_genes(s.encode()):
   aa=g.translate(translation_table=11,include_stop=False)
   if not g.partial_begin and not g.partial_end and validate(g.sequence(),aa,g.partial_begin,g.partial_end,11):single.add((c,g.begin,g.end,'+' if g.strand==1 else '-'))
 result=[]
 with gzip.open(P/f'{acc}.faa.gz','wt') as w:
  k=0
  for c,s in seq.items():
   prov=sb[c];feature=fw.get(c,[]);starts=fs.get(c,[])
   # genes across a contig are limited in number, overlap compare exact.
   for g in meta.find_genes(s.encode()):
    k+=1;st,en=g.begin,g.end;strand='+' if g.strand==1 else '-';gid=f'{acc}|{c}|{st}|{en}|{strand}'
    aa=g.translate(translation_table=11,include_stop=False);dna=g.sequence()
    complete=validate(dna,aa,g.partial_begin,g.partial_end,g.translation_table)
    stable=complete and (c,st,en,strand) in single
    interior=st>30 and len(s)-en>=30
    if aa: w.write(f'>{gid}\n{aa}\n')
    x=dict(acc=acc,gene_id=gid,contig=c,start=st,end=en,strand=strand,length_aa=len(aa),contig_length=len(s),partial_begin=g.partial_begin,partial_end=g.partial_end,translation_table=g.translation_table,complete_ORF=complete,meta_single_exact_complete=stable,interior30=interior,start_codon=dna[:3],stop_codon=dna[-3:],gene_score=g.score,category='no_GFF' if not r['gff'] else 'unmatched',best_overlap_nt=0,overlap_annotated_features_nt=0,original_feature_id='',original_locus='',original_product='',original_note='',original_pseudo=False,original_partial=False,original_phase='',original_protein_id='',original_multipart=False,original_exception=False)
    if r['gff']:
     cand=[(min(en,o['original_end'])-max(st,o['original_start'])+1,o) for o in prov if o['strand']==strand and o['original_start']<=en and o['original_end']>=st]
     exact=[o for ov,o in cand if o['original_start']==st and o['original_end']==en]
     # max overlap with any gene or RNA feature (both strands)
     bestfeat=max([max(0,min(en,f[1])-max(st,f[0])+1) for f in feature[:bisect.bisect_right(starts,en)] if f[1]>=st],default=0)
     x['overlap_annotated_features_nt']=bestfeat
     if len(exact)==1 and not exact[0]['multipart']:
      o=exact[0];x['category']='exact_single_CDS';ov=en-st+1
     elif exact:
      o=exact[0];x['category']='ambiguous_exact';ov=en-st+1
     elif cand:
      ov,o=max(cand,key=lambda y:(y[0],-abs((y[1]['original_end']-y[1]['original_start'])-(en-st))))
      x['category']='boundary_variant' if ov/(en-st+1)>=.8 and ov/(o['original_end']-o['original_start']+1)>=.8 else 'partial_overlap'
     else:
      o=None;ov=0
      x['category']='no_CDS_same_strand_but_feature_overlap' if bestfeat>0 else 'no_annotated_feature_overlap'
     x['best_overlap_nt']=ov
     if o:
      x.update(original_feature_id=o['feature_id'],original_locus=o['locus'],original_product=o['product'],original_note=o['note'],original_pseudo=o['pseudo'],original_partial=o['partial'],original_phase=o['phase'],original_protein_id=o['protein_id'],original_multipart=o['multipart'],original_exception=o['exception'])
    result.append(x)
 write_csv(P/f'{acc}_pred.csv.gz',result)
 if ann:write_csv(P/f'{acc}_original.csv.gz',ann)
 if skipped:write_csv(P/f'{acc}_origin_wrapped_exclusions.csv',skipped)
 df=pd.DataFrame(result);orig=pd.DataFrame(ann)
 exact=df[df.category=='exact_single_CDS']
 strict=exact[exact.complete_ORF&exact.meta_single_exact_complete&exact.interior30&~exact.original_exception]
 rr=dict(acc=acc,cohort=r['cohort'],gff=r['gff'],nt=sum(map(len,seq.values())),n_contigs=len(seq),new_meta=len(df),complete=int(df.complete_ORF.sum()),stable_complete=int(df.meta_single_exact_complete.sum()),n_CDS_rows=len(ann) if r['gff'] else None,pseudo_rows=int(orig.pseudo.sum()) if len(orig) else None,partial_rows=int(orig.partial.sum()) if len(orig) else None,nonzero_phase_rows=int(orig.phase.isin(['1','2']).sum()) if len(orig) else None,exact=len(exact) if r['gff'] else None,exact_complete=int(exact.complete_ORF.sum()) if r['gff'] else None,strict_exact_recovered_pseudo=int(strict.original_pseudo.sum()) if r['gff'] else None,strict_exact_recovered_pseudo_nonzero=int((strict.original_pseudo&strict.original_phase.isin(['1','2'])).sum()) if r['gff'] else None,n_unrepresented_strict=int((df.category.eq('no_annotated_feature_overlap')&df.meta_single_exact_complete&df.interior30&df.length_aa.ge(100)).sum()) if r['gff'] else None)
 print(acc,rr['new_meta'],'stable',rr['stable_complete'],'recovered pseudo',rr['strict_exact_recovered_pseudo'],flush=True)
 return rr
def cached_or_one(r):
 acc=r['acc'];path=P/f'{acc}_pred.csv.gz'
 if not path.exists():return one(r)
 df=pd.read_csv(path,keep_default_na=False)
 orig=pd.read_csv(P/f'{acc}_original.csv.gz',keep_default_na=False) if r['gff'] else pd.DataFrame()
 exact=df[df.category=='exact_single_CDS']
 strict=exact[exact.complete_ORF&exact.meta_single_exact_complete&exact.interior30&~exact.original_exception]
 return dict(acc=acc,cohort=r['cohort'],gff=r['gff'],nt=sum(map(len,fasta(Path(r['fasta'])).values())),n_contigs=len(fasta(Path(r['fasta']))),new_meta=len(df),complete=int(df.complete_ORF.sum()),stable_complete=int(df.meta_single_exact_complete.sum()),n_CDS_rows=len(orig) if r['gff'] else None,pseudo_rows=int(orig.pseudo.sum()) if len(orig) else None,partial_rows=int(orig.partial.sum()) if len(orig) else None,nonzero_phase_rows=int(orig.phase.astype(str).isin(['1','2']).sum()) if len(orig) else None,exact=len(exact) if r['gff'] else None,exact_complete=int(exact.complete_ORF.sum()) if r['gff'] else None,strict_exact_recovered_pseudo=int(strict.original_pseudo.sum()) if r['gff'] else None,strict_exact_recovered_pseudo_nonzero=int((strict.original_pseudo&strict.original_phase.astype(str).isin(['1','2'])).sum()) if r['gff'] else None,n_unrepresented_strict=int((df.category.eq('no_annotated_feature_overlap')&df.meta_single_exact_complete&df.interior30&df.length_aa.ge(100)).sum()) if r['gff'] else None)
with ThreadPoolExecutor(max_workers=4) as ex: res=list(ex.map(cached_or_one,rows))
pd.DataFrame(res).to_csv('reannotation_genome_summary.csv',index=False)
with gzip.open('predictions_all.faa.gz','wt') as w:
 for r in rows:
  with gzip.open(P/f"{r['acc']}.faa.gz",'rt') as f:
   for line in f:w.write(line)
pd.concat([pd.read_csv(P/f"{r['acc']}_pred.csv.gz",keep_default_na=False) for r in rows],ignore_index=True).to_csv('predictions_all.csv.gz',index=False)
pd.concat([pd.read_csv(P/f"{r['acc']}_original.csv.gz",keep_default_na=False) for r in rows if r['gff']],ignore_index=True).to_csv('original_CDS_all.csv.gz',index=False)
print('done',len(res),'total genes',sum(x['new_meta'] for x in res),flush=True)
