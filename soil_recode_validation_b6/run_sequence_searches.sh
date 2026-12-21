#!/usr/bin/env bash
set -e
vendor/usr/bin/diamond makedb --in external_reference_proteins.faa --db external_proteomes --threads 4
vendor/usr/bin/diamond blastp --db external_proteomes --query all_query_sequences.faa --out external_similarity.tsv --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --sensitive --evalue 1e-10 --id 30 --query-cover 70 --subject-cover 70 --max-target-seqs 5 --threads 6
python - <<'PY'
import pandas as pd
m=pd.read_csv('external_reference_metadata.csv.gz')
keep=set(m[m.panel=='external_RefSeq'].assembly)
with open('external_RefSeq_only.faa','w') as f:
 for l in open('external_reference_proteins.faa'):
  if l.startswith('>'):flag=l.split('|')[0][1:] in keep
  if flag:f.write(l)
PY
vendor/usr/bin/diamond makedb --in external_RefSeq_only.faa --db external_RefSeq_only --threads 4
vendor/usr/bin/diamond blastp --db external_RefSeq_only --query all_query_sequences.faa --out refseq_only_similarity.tsv --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --sensitive --evalue 1e-10 --id 30 --query-cover 70 --subject-cover 70 --max-target-seqs 5 --threads 6
vendor/usr/bin/diamond makedb --in swissprot_bacterial_enzymes.faa.gz --db swissprot_enzymes --threads 4
vendor/usr/bin/diamond blastp --db swissprot_enzymes --query CAZyme_query_sequences.faa --out swissprot_similarity.tsv --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --very-sensitive --evalue 1e-10 --id 30 --query-cover 70 --subject-cover 70 --max-target-seqs 5 --threads 4
