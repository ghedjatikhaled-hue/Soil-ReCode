"""Annotation-row diagnostic; missing GFF never interpreted as absence of genes."""
import pandas as pd, gzip, json, hashlib, math
from pathlib import Path
from collections import Counter,defaultdict
from urllib.parse import unquote
s=pd.read_csv('frozen_sample_metadata.csv',keep_default_na=False)
b3=pd.read_csv('../soil_recode_reannotation_b3/phase_control_panel.csv')
already=set(b3.acc)
rows=[];matrix=[]
def parse_attrs(x):
 return {k:unquote(v) for k,v in (a.split('=',1) for a in x.split(';') if '=' in a)}
def one(acc,path):
 st=Counter(); src=Counter(); reasons=Counter(); phase_by_coord=Counter();headers=[]
 if not path.exists():return dict(status='no_GFF')
 with gzip.open(path,'rt') as f:
  for line in f:
   if line.startswith('##FASTA'):break
   if line.startswith('#'):
    if line.startswith('#!') and len(headers)<15:headers.append(line.strip())
    continue
   x=line.rstrip('\n').split('\t')
   if len(x)!=9:continue
   a=parse_attrs(x[8])
   if x[2]=='gene':
    st['gene_rows']+=1;st['pseudo_gene_rows']+=a.get('pseudo')=='true' or 'pseudogene' in a
   elif x[2]=='pseudogene':st['gene_rows']+=1;st['pseudo_gene_rows']+=1
   if x[2]!='CDS':continue
   st['CDS_all']+=1
   if x[7] not in ('0','1','2') or x[6] not in ('+','-'):
    st['invalid_or_missing_phase']+=1;continue
   low,high,phase=int(x[3]),int(x[4]),int(x[7]);strand=x[6];sign='plus' if strand=='+' else 'minus'
   st['CDS_numeric_phase']+=1;st[sign+'_CDS']+=1;src[x[1]]+=1
   pseudo=a.get('pseudo')=='true'; ps2='pseudogene' in a
   st['pseudo_CDS']+=pseudo; st['pseudogene_attr_CDS']+=ps2
   st['nonzero_phase']+=phase!=0;st['pseudo_nonzero']+=pseudo and phase!=0
   st['phase0_pseudo']+=pseudo and phase==0;st['partial_CDS']+=a.get('partial')=='true';st['nonzero_no_partial']+=phase!=0 and a.get('partial')!='true'
   if a.get('protein_id'):st['protein_id_CDS']+=1
   if pseudo:st['pseudo_with_protein_id']+=bool(a.get('protein_id'))
   for key,val in [('start_mod3',low%3),('start0_mod3',(low-1)%3),('end_mod3',high%3),('end0_mod3',(high-1)%3),('oriented5_mod3',(low if strand=='+' else high)%3),('oriented5_0_mod3',((low if strand=='+' else high)-1)%3)]:
    st[key+'_match']+=phase==val
    st[sign+'_'+key+'_match']+=phase==val
   phase_by_coord[(strand,low%3,phase)]+=1
 n=st['CDS_numeric_phase'];np=st['plus_CDS'];nm=st['minus_CDS']
 p=st['plus_start_mod3_match']/np if np else math.nan;m=st['minus_start_mod3_match']/nm if nm else math.nan
 ok=n>=300 and np>=100 and nm>=100
 for (strand,c,ph),count in phase_by_coord.items():matrix.append(dict(acc=acc,strand=strand,start_mod3=c,phase=ph,CDS_rows=count))
 return dict(status='eligible' if ok else 'too_few_numeric_CDS',**{k:st[k] for k in ['CDS_all','CDS_numeric_phase','invalid_or_missing_phase','gene_rows','pseudo_gene_rows','pseudo_CDS','pseudogene_attr_CDS','nonzero_phase','pseudo_nonzero','phase0_pseudo','partial_CDS','nonzero_no_partial','protein_id_CDS','pseudo_with_protein_id','plus_CDS','minus_CDS','start_mod3_match','plus_start_mod3_match','minus_start_mod3_match','start0_mod3_match','end_mod3_match','end0_mod3_match','oriented5_mod3_match','oriented5_0_mod3_match']},phase_fraction=st['start_mod3_match']/n if n else math.nan,plus_fraction=p,minus_fraction=m,flag90=ok and p>=.90 and m>=.90,flag95=ok and p>=.95 and m>=.95,flag99=ok and p>=.99 and m>=.99,flag100=ok and p==1 and m==1,pseudo_fraction=st['pseudo_CDS']/n if n else math.nan,sources=json.dumps(src),header=' | '.join(headers))
allflags=[]
for r in s.itertuples(index=False):
 for a,db in [(r.acc,'GenBank'),(r.paired_acc,'RefSeq')]:
  if not a:continue
  d=one(a,Path('gff')/f'{a}.gff.gz') if r.metadata_status=='matched' else dict(status=r.metadata_status)
  rows.append(dict(acc=a,database=db,base_acc=r.base_acc,project=r.project,study_group=r.study_group,environment=r.environment,previous_B3_control=a in already,metadata_status=r.metadata_status,paired_acc=r.paired_acc if db=='GenBank' else r.acc,organism=r.organism,submitter=r.submitter,release=r.release,annotation_provider=r.annotation_provider,annotation_name=r.annotation_name,genome_length=r.genome_length,contig_n50=r.contig_n50,**d))
d=pd.DataFrame(rows);d.to_csv('external_phase_audit.csv',index=False);pd.DataFrame(matrix).to_csv('external_phase_contingency.csv.gz',index=False)
g=d[d.database=='GenBank'];g=g.assign(is_eligible=g.status=='eligible',has_GFF=g.status.isin(['eligible','too_few_numeric_CDS']),flag95=g.flag95.fillna(False),flag100=g.flag100.fillna(False))
out=g.groupby(['project','study_group']).agg(sampled=('acc','size'),with_GFF=('has_GFF','sum'),eligible=('is_eligible','sum'),flag95=('flag95','sum'),flag100=('flag100','sum'),CDS_numeric_phase=('CDS_numeric_phase','sum'),CDS_match=('start_mod3_match','sum'),pseudo_CDS=('pseudo_CDS','sum'),phase_min=('phase_fraction','min'),phase_max=('phase_fraction','max')).reset_index()
out.to_csv('external_project_results.csv',index=False)
print(out.to_string(index=False),flush=True)
print(g[['status','flag95','flag100']].value_counts(dropna=False).to_string(),flush=True)
print('FLAGGED',g[g.flag95][['acc','project','CDS_numeric_phase','phase_fraction','pseudo_fraction','paired_acc','sources']].to_string(index=False),flush=True)
print('RefSeq',d[d.database=='RefSeq'].status.value_counts().to_dict(),flush=True)
