#!/bin/bash
set -euo pipefail
base=../soil_recode_validation_b6
for db in external_proteomes external_RefSeq_only; do
 "$base/vendor/usr/bin/diamond" blastp --db "$base/$db" --query synthetic_control_queries.faa --out "control_${db}.tsv" --outfmt 6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore --sensitive --evalue 1e-10 --id 30 --query-cover 70 --subject-cover 70 --max-target-seqs 5 --threads 6 > "control_${db}.log" 2>&1
done
