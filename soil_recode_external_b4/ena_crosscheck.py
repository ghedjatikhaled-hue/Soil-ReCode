import pandas as pd, json,gzip,urllib.request,hashlib,concurrent.futures
from pathlib import Path
from collections import defaultdict,Counter
from urllib.parse import unquote
from Bio import SeqIO
D=Path('ena_wgs');D.mkdir(exist_ok=True)
r=json.load(open('../soil_recode_batch4/negev_complete_assembly_report.json'))['reports']
g=pd.read_csv('../soil_recode_reannotation_b3/negev_project_phase_audit.csv')
chosen=set(g[(g.database=='GenBank')&g.paired_accession.fillna('').str.startswith('GCF_')].acc)|{'GCA_902806095.1'}
a=[x for x in r if x['accession'] in chosen]
def run(x):
 acc=x['accession'];w=x['wgs_info']['wgs_project_accession'];u=f'https://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/{w[:3].lower()}/{w}.dat.gz'
 try:
  if acc=='GCA_902806095.1':b=Path('MAG58_ENA_WGS.dat.gz').read_bytes()
  else:
   with urllib.request.urlopen(u,timeout=75) as f:b=f.read()
  p=D/f'{acc}.embl.gz';p.write_bytes(b)
  seq={}
  with gzip.open(Path('dna')/f'{acc}.fna.gz','rt') as f:
   for s in SeqIO.parse(f,'fasta'):seq[s.id]=str(s.seq).upper()
  # compare exact seq on same accessions
  matched_seq=0;nonmatch=0;ena_base=0;ena_contigs=0;ann=defaultdict(list);ena_rows=0;ena_pseudo=0;ena_mod=0
  with gzip.open(p,'rt') as f:
   for s in SeqIO.parse(f,'embl'):
    ena_contigs+=1;ena_base+=len(s.seq)
    if s.id in seq and str(s.seq).upper()==seq[s.id]:matched_seq+=1
    else:nonmatch+=1
    for feat in s.features:
     if feat.type!='CDS':continue
     ena_rows+=1
     q=feat.qualifiers;phase=int(q.get('codon_start',['1'])[0])-1
     pseudo='pseudo' in q
     loc=feat.location;strand='+' if loc.strand==1 else '-'
     low,high=int(loc.start)+1,int(loc.end)
     ena_pseudo+=pseudo;ena_mod+=phase==low%3
     if len(loc.parts)!=1:continue
     tag=q.get('locus_tag',[''])[0];ann[(s.id,low,high,strand,tag)].append((phase,pseudo,bool(q.get('translation')),q.get('protein_id',[''])[0]))
  gf=Path('../soil_recode_reannotation_b3/negev_gff')/f'{acc}.gff';rows=[];stats=Counter()
  for l in gf.open():
   x=l.rstrip().split('\t')
   if len(x)!=9 or x[2]!='CDS' or x[7] not in ['0','1','2']:continue
   stats['NCBI_CDS']+=1
   q={k:unquote(v) for k,v in (a.split('=',1) for a in x[8].split(';') if '=' in a)}
   key=(x[0],int(x[3]),int(x[4]),x[6],q.get('locus_tag',''));y=ann.get(key,[])
   if len(y)!=1:stats['unmatched_or_multihit']+=1;continue
   ph,ps,translated,pid=y[0]
   pp=q.get('pseudo')=='true';phase=int(x[7]);stats['same_locus_unique']+=1;stats['same_phase']+=ph==phase;stats['same_pseudo']+=ps==pp;stats['same_both']+=ph==phase and ps==pp
   rows.append(dict(acc=acc,contig=key[0],start=key[1],end=key[2],strand=key[3],locus=key[4],NCBI_GFF_phase=phase,ENA_codon_start=ph+1,NCBI_pseudo=pp,ENA_pseudo=ps,ENA_translation_exported=translated,ENA_protein_id=pid))
  pd.DataFrame(rows).to_csv(D/f'{acc}_crosscheck.csv.gz',index=False)
  o=dict(acc=acc,wgs=w,url=u,archive_bytes=len(b),archive_sha256=hashlib.sha256(b).hexdigest(),NCBI_contigs=len(seq),ENA_contigs=ena_contigs,ENA_bases=ena_base,identical_contigs=matched_seq,nonmatching_contigs=nonmatch,ENA_CDS=ena_rows,ENA_pseudo=ena_pseudo,ENA_phase_mod_match=ena_mod,**stats)
  print(o,flush=True);return o
 except Exception as e:print(acc,'FAILED',repr(e),flush=True);return dict(acc=acc,wgs=w,url=u,error=repr(e))
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:out=list(ex.map(run,a))
pd.DataFrame(out).to_csv('ENA_NCBI_crosscheck_summary.csv',index=False)
