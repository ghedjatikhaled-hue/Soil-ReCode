import gzip, pandas as pd, pyhmmer,re,json,subprocess,os
from Bio import SeqIO,Align
from Bio.Align import substitution_matrices
from pathlib import Path
from collections import defaultdict
B=Path('../soil_recode_external_b4');R=Path('../soil_recode_reannotation_b3');Q=Path('../soil_recode_novelty_b1')
p=pd.read_csv(B/'projectwide_CAZyme_recovered_loci.csv.gz')
keep=p[p.family.isin(['GH172','GH151']) & ~p.competing_overlap].sort_values('domain_iE').drop_duplicates(['family','locus_id'])
h=set(keep.protein_sha256)
with gzip.open(B/'projectwide_rescued_unique_proteins.faa.gz','rt') as f: seqs={x.id:str(x.seq) for x in SeqIO.parse(f,'fasta') if x.id in h}
with pyhmmer.plan7.HMMFile(str(R/'dbCAN_V15_GH_CE_PL_AA.hmm')) as f:models=[m for m in f if re.match(r'GH(172|151)(?:[_.]|$)',m.name.decode() if isinstance(m.name,bytes) else m.name)]
D=lambda x:x.decode() if isinstance(x,bytes) else x
A=pyhmmer.easel.Alphabet.amino()
meta=[]
for family in ['GH172','GH151']:
 inp=[]
 for r in keep[keep.family==family].itertuples():inp.append((r.locus,seqs[r.protein_sha256],'recovered',r.acc))
 if family=='GH172':
  fs=[(R/'GH172_characterized_refs.faa','characterized')]+[(x,'nr_near') for x in sorted(Path('.').glob('ncbi_ref_*.faa'))]
 else:fs=[(Path('GH151_characterized.faa'),'characterized'),(Q/'GH151_blast_nr_top10.faa','nr_near')]
 for f,source in fs:
  for r in SeqIO.parse(f,'fasta'):inp.append((r.id,str(r.seq).rstrip('*'),source,r.description))
 # prioritize characterized reference and candidate when exact duplicates; preserve all provenance
 inp.sort(key=lambda r:(0 if r[0] in ['AVDCRST_MAG58-2117','AVDCRST_MAG58-2106'] else 1 if r[2]=='characterized' else 2 if r[2]=='recovered' else 3,r[0]))
 un={};names={}
 for name,s,source,desc in inp:
  clean=re.sub(r'[^A-Za-z0-9_.-]','_',name)
  if s not in un:un[s]=clean;names[clean]=(source,desc)
  meta.append([family,name,un[s],source,desc,len(s)])
 seq_by_name={n:s for s,n in un.items()};block=pyhmmer.easel.DigitalSequenceBlock(A)
 for n,s in seq_by_name.items():block.append(pyhmmer.easel.TextSequence(name=n.encode(),sequence=s).digitize(A))
 best={}
 ms=[m for m in models if D(m.name).startswith(family)]
 for hits in pyhmmer.hmmer.hmmsearch(ms,block,cpus=2,E=1e-5,domE=1e-5):
  for hit in hits:
   for d in hit.domains:
    al=d.alignment;cov=(al.hmm_to-al.hmm_from+1)/hits.query.M
    if d.i_evalue<=1e-5 and cov>=.6:
     name=D(hit.name);info=(d.i_evalue,al.target_from,al.target_to,cov,D(hits.query.name))
     if name not in best or info[0]<best[name][0]:best[name]=info
 print(family,len(inp),len(un),'HMM domains kept',len(best),'models',[D(m.name) for m in ms],flush=True)
 pd.DataFrame([(n,*names[n],len(seq_by_name[n]),*best.get(n,(None,)*5)) for n in seq_by_name],columns=['id','source','description','length','iE','start','end','coverage','model']).to_csv(f'{family}_tree_panel.csv',index=False)
 with open(f'{family}_domain.faa','w') as f,open(f'{family}_full.faa','w') as w:
  for n,(_,a,b,c,m) in best.items():f.write(f'>{n}\n{seq_by_name[n][a-1:b]}\n');w.write(f'>{n}\n{seq_by_name[n]}\n')
 env=dict(os.environ,MAFFT_BINARIES=str(Path('vendor/usr/lib/mafft/bin').resolve()))
 # Debian also places executables in lib/mafft/lib; check path
 env['MAFFT_BINARIES']=str(Path('vendor/usr/lib/mafft/lib/mafft').resolve()) if Path('vendor/usr/lib/mafft/lib/mafft').exists() else str(Path('vendor/usr/lib/mafft/lib').resolve())
 with open(f'{family}_domain_alignment.faa','w') as f:subprocess.run(['vendor/usr/bin/mafft','--auto','--thread','2',f'{family}_domain.faa'],stdout=f,stderr=open(f'{family}_mafft.log','w'),env=env,check=True)
 al=list(SeqIO.parse(f'{family}_domain_alignment.faa','fasta'));L=len(al[0].seq)
 cols=[i for i in range(L) if sum(x.seq[i] not in '-X?' for x in al)>=.7*len(al)]
 print(family,'trimmed sites',len(cols),'of',L,flush=True)
 with open(f'{family}_domain_trim70.faa','w') as f:
  for x in al:f.write(f'>{x.id}\n'+''.join(x.seq[i] for i in cols)+'\n')
pd.DataFrame(meta,columns=['family','input_id','representative_id','source','description','length']).to_csv('family_tree_sequence_provenance.csv',index=False)
