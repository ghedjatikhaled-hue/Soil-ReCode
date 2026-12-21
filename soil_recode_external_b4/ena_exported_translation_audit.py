"""Compare ENA archived translation strings against full phase-zero ORFs and
literal submitted codon_start translation (including alternative start normalization).
Only single-segment, explicit table11, no exceptions, unambiguous internal loci.
"""
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.Data import CodonTable
import pandas as pd,gzip
from pathlib import Path
from collections import Counter
rows=[];detail=[]
for p in sorted(Path('ena_wgs').glob('*.embl.gz')):
 acc=p.name.split('.embl.gz')[0];stats=Counter()
 with gzip.open(p,'rt') as f:
  for rec in SeqIO.parse(f,'embl'):
   for feat in rec.features:
    if feat.type!='CDS':continue
    q=feat.qualifiers;ph=int(q.get('codon_start',['1'])[0])-1;ps='pseudo' in q;tag=q.get('locus_tag',[''])[0]
    tr=q.get('translation',[''])[0]
    k='pseudo_nonzero' if ps and ph else 'pseudo_zero' if ps else 'nonpseudo_nonzero' if ph else 'nonpseudo_zero'
    stats[k+'_all']+=1;stats[k+'_has_translation']+=bool(tr)
    if not tr or ph==0 or ps:continue
    if len(feat.location.parts)!=1 or q.get('transl_table',[''])[0]!='11' or 'transl_except' in q or 'exception' in q or int(feat.location.start)<30 or int(feat.location.end)>len(rec.seq)-30:continue
    s=feat.extract(rec.seq)
    if set(str(s))-set('ACGT'):continue
    try:p0=str(s.translate(table=11,cds=True))
    except Exception:continue
    stats['nonpseudo_nonzero_translation_phase0_full_eligible']+=1
    t=s[ph:];t=t[:len(t)//3*3]
    literal=str(t.translate(table=11)).rstrip('*')
    # A partial feature need not begin with Met; record literal comparison plus alternative start normalization.
    literal_start_M='M'+literal[1:] if len(literal) and str(t[:3]) in CodonTable.unambiguous_dna_by_id[11].start_codons else literal
    p0eq=tr==p0;pheq=tr==literal or tr==literal_start_M
    stats['export_matches_phase0']+=p0eq;stats['export_matches_declared']+=pheq;stats['export_matches_neither']+=not p0eq and not pheq
    detail.append(dict(acc=acc,contig=rec.id,locus=tag,phase=ph,start=int(feat.location.start)+1,end=int(feat.location.end),strand=feat.location.strand,phase0_aa=len(p0),archived_aa=len(tr),export_matches_phase0=p0eq,export_matches_declared=pheq,declared_internal_stops=literal.count('*')))
 rows.append(dict(acc=acc,**stats))
d=pd.DataFrame(rows).fillna(0);d.to_csv('ENA_archived_translation_summary.csv',index=False)
pd.DataFrame(detail).to_csv('ENA_archived_translation_evidence.csv.gz',index=False)
print(d.to_string(index=False));print(d.select_dtypes('number').sum().to_dict())
