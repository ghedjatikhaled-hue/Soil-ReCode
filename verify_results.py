"""Recompute locked manuscript endpoints from the frozen derived tables and DIAMOND hit files.
Run from the unpacked repository root with Python 3 (stdlib only).
This verifies the reported results, not a rerun of sequence retrieval, gene prediction or HMM search.
"""
from pathlib import Path
import csv, gzip, collections, hashlib, json
R=Path(__file__).resolve().parent
def read(p):
    p=R/p
    with (gzip.open(p,'rt',newline='') if p.suffix=='.gz' else p.open(newline='')) as f:
        return list(csv.DictReader(f))
def tf(s): return str(s).lower()=='true'
def check(label,value,expected):
    if value!=expected:raise AssertionError(f'{label}: {value!r} != {expected!r}')
    print(f'PASS {label}: {value}')
def parse_fasta(p):
    d={};k=None
    with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:
        for line in f:
            if line.startswith('>'):
                k=line[1:].split()[0];assert k not in d;d[k]=''
            else:d[k]+=line.strip()
    return d
B7=Path('soil_recode_statistical_review_b7');B6=Path('soil_recode_validation_b6');B4=Path('soil_recode_external_b4')
phase=[r for r in read(B7/'source_tables/negev_project_phase_audit.csv') if r['database']=='GenBank']
check('discovery MAGs',len(phase),96)
check('numeric CDS',sum(int(x['CDS_numeric_phase']) for x in phase),382008)
check('coordinate signature matched',sum(int(x['phase_equals_start_mod3']) for x in phase),382008)
check('both strand exact across all MAGs',sum(x['plus_CDS']==x['plus_match'] and x['minus_CDS']==x['minus_match'] for x in phase),96)
check('pseudo nonzero',sum(int(x['pseudo_nonzero']) for x in phase),211445)
ext=read(B7/'source_tables/external_project_results.csv')
for col,n in [('sampled',231),('with_GFF',120),('eligible',119),('flag95',0)]:
    check('external '+col,sum(int(x[col]) for x in ext),n)
v=[r for r in read(B7/'source_tables/vienna_phase_audit.csv') if r['database']=='GenBank' and tf(r['eligible'])]
check('source-associated control records',len(v),13)
# Pair identity joins and search thresholds are recalculated from raw DIAMOND coordinates.
pairs=read(B7/'source_tables/paired_all_32383_Pyrodigal_validation.csv.gz')
seqpairs=read(B6/'all_32383_external_paired_evidence.csv.gz')
def key(x):return tuple(x[k] for k in ('acc','contig','start','end','strand','locus'))
P={key(x):x for x in seqpairs}
check('unique selected pairs',len(P),32383)
check('unique pairs in prediction table',len({key(x) for x in pairs}),32383)
assert set(P)==set(map(key,pairs))
def qualified(p,identity,coverage):
    q=set()
    with (R/p).open() as f:
        for line in f:
            a=line.rstrip('\n').split('\t')
            if len(a)!=12:raise ValueError(a[:3])
            qid,sid,pid,length,qlen,slen,qs,qe,ss,se,e,bits=a
            qc=100*(abs(int(qe)-int(qs))+1)/int(qlen)
            sc=100*(abs(int(se)-int(ss))+1)/int(slen)
            if float(e)<=1e-10 and float(pid)>=identity and qc>=coverage and sc>=coverage:q.add(qid)
    return q
for fn,thresholds,col,counts,exact in [
 ('external_similarity.tsv',(30,70),'external_state',(17535,7,0,14841),16126),
 ('refseq_only_similarity.tsv',(30,70),'RefSeq_only_state',(15380,6,0,16997),14245),
 ('external_similarity.tsv',(50,80),'external_high_identity_state',(9069,0,0,23314),8323)]:
    Q=qualified(B6/fn,*thresholds);states=collections.Counter();matched=[]
    for row in pairs:
        r=P[key(row)];a=r['phase0_sha256'] in Q;b=r['export_sha256'] in Q
        state='both' if a and b else 'phase0_only' if a else 'archive_only' if b else 'neither'
        if state!=row[col]:raise AssertionError((key(row),state,row[col]))
        states[state]+=1
        if a and not b and tf(row['exact_phase0_pyrodigal']):matched.append(row)
    check(col+' four exclusive states',tuple(states[k] for k in ('phase0_only','archive_only','both','neither')),counts)
    check(col+' exact alternative',len(matched),exact)
    check(col+' carrier MAGs',len({x['acc'] for x in matched}),91)
check('exact Pyrodigal pairs',sum(tf(r['exact_phase0_pyrodigal']) for r in pairs),24950)
discovery=[r for r in read(B7/'source_tables/sequence_phase_summary.csv') if r['group']=='discovery']
for name,n in [('contigs',45828),('bases',345227097),('pseudo_nonzero_eligible',175067),('pseudo_nonzero_phase0_full_ORF',174936)]:
    check(name,sum(int(float(r[name])) for r in discovery),n)
resc=read(B4/'projectwide_rescued_protein_mapping.csv.gz')
check('recovered pseudo loci',len(resc),143356)
check('distinct recovered protein strings',len({r['protein_sha256'] for r in resc}),142879)
pseudo=read(B6/'2034_multilayer_validation.csv.gz')
check('nonconflicting pseudo CAZyme loci',len({r['locus_id'] for r in pseudo}),2034)
joint={r['locus_id']:r for r in pseudo if tf(r['all_support'])}
check('joint pseudo functional loci',len(joint),516)
check('joint pseudo carrier MAGs',len({r['acc'] for r in joint.values()}),92)
paired=read(B6/'164_multilayer_validation.csv')
check('shared V14/V15 exact paired CAZymes',len(paired),164)
pj=[r for r in paired if tf(r['all_support'])]
check('joint paired functional loci',len(pj),34)
check('joint paired carrier MAGs',len({r['acc'] for r in pj}),22)
ctrl=read(B7/'synthetic_control_summary.csv')
for pan,th,expected in [('external_proteomes','standard',435),('external_RefSeq_only','standard',365),('external_proteomes','strict',238)]:
    c={r['state']:int(r['n']) for r in ctrl if r['panel']==pan and r['threshold']==th}
    check(pan+' '+th+' correct only',c['correct_only'],expected)
    check(pan+' '+th+' both/shift only',c['both']+c['shift_only'],0)
    check(pan+' '+th+' total',sum(c.values()),960)
for name,expected_count in [('pseudo_516_candidate_loci.faa',516),('paired_34_candidate_loci.faa',34)]:
    d=parse_fasta(R/'candidate_sequences'/name)
    check(name+' records',len(d),expected_count)
    check(name+' sequence hashes',sum(hashlib.sha256(s.encode()).hexdigest()==k.split('|')[-1] for k,s in d.items()),expected_count)
print('All locked endpoint checks completed.')
