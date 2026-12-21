import pandas as pd,gzip,json
from collections import Counter
a=pd.read_csv('vienna_control_frozen.csv',keep_default_na=False);rows=[]
for acc in list(a.GCA)+list(a.GCF):
 c=Counter();s=Counter()
 with gzip.open('vienna_gff/'+acc+'.gff.gz','rt') as f:
  for l in f:
   if l.startswith('##FASTA'):break
   x=l.rstrip().split('\t')
   if len(x)!=9 or x[2]!='CDS' or x[7] not in ['0','1','2'] or x[6] not in '+-':continue
   strand='plus' if x[6]=='+' else 'minus';m=int(x[7])==int(x[3])%3;c['n']+=1;c['match']+=m;c[strand+'_n']+=1;c[strand+'_match']+=m;c['pseudo']+='pseudo=true' in x[8];s[x[1]]+=1
 p=c['plus_match']/c['plus_n'];m=c['minus_match']/c['minus_n'];eligible=c['n']>=300 and c['plus_n']>=100 and c['minus_n']>=100
 rows.append(dict(acc=acc,database='GenBank' if acc.startswith('GCA') else 'RefSeq',project='PRJEB24926',CDS_numeric_phase=c['n'],start_mod3_match=c['match'],phase_fraction=c['match']/c['n'],plus_CDS=c['plus_n'],minus_CDS=c['minus_n'],plus_fraction=p,minus_fraction=m,eligible=eligible,flag95=eligible and p>=.95 and m>=.95,flag100=eligible and p==1 and m==1,pseudo_CDS=c['pseudo'],pseudo_fraction=c['pseudo']/c['n'],sources=json.dumps(s)))
d=pd.DataFrame(rows);d.to_csv('vienna_phase_audit.csv',index=False)
print(d.groupby('database').agg(n=('acc','size'),eligible=('eligible','sum'),flag=('flag95','sum'),rows=('CDS_numeric_phase','sum'),pseudo=('pseudo_CDS','sum'),phase_min=('phase_fraction','min'),phase_max=('phase_fraction','max')).to_string())
