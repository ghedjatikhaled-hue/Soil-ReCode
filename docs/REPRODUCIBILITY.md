# Reproducibility notes

## Environment

The scripts were archived from the original CPU-based analysis. `requirements.txt` records Python library versions for that environment; Python 3 is required. A clean installation on another platform has not been verified. Use an isolated environment and record the interpreter, dependency versions, model checksums and exact input accessions for each run.

The full upstream analysis also used external command-line tools, including DIAMOND, MAFFT, IQ-TREE and Glimmer. The relevant stages expect local tool paths (often `vendor/usr/bin/`) and public database/reference inputs. Third-party executables and HMM libraries are not bundled. Use the documented source releases and matching checksums from frozen acquisition receipts once available, rather than substituting current database versions silently.

## Workflow

1. Batch 3: inspect archived CDS features, generate alternative predictions, compare translated proteins and screen candidate CAZyme domains.
2. Batch 4: establish external control cohorts and compare same-coordinate products against archive exports; extend screening to the source project.
3. Batch 5: compare independent gene calls, domain boundaries, characterized reference sequences and selected protein-family phylogenies.
4. Batch 6: evaluate exact predicted coordinates, independent similarity evidence and family-level functional concordance.
5. Batch 7: assess robustness at the MAG level and use simulated negative controls for calibration.
6. Batch 10: compare the frozen archived proteome baseline with defined replacement/augmentation scenarios using a shared deduplicated query pool and identical strict dbCAN V15 GH/CE/PL/AA domain criteria. Distinguish prioritized, evidence-supported and sensitivity scenarios; do not interpret predicted repertoire changes as enzymatic activity.

Earlier preparatory-stage artifacts, genome/protein data, frozen evidence and figures are not included in this code-only repository. For historical workflow scripts that use paths relative to the current working directory, run them from their corresponding stage directory with the expected original inputs in place. Inspect their file paths before executing. Several scripts write outputs in place; work on copies of frozen evidence.

## Auditing frozen results (requires separate data archive)

When the full frozen archives are available and unpacked with the original stage-directory layout, place corresponding code alongside the matching frozen files, then run:

```sh
# From the main frozen archive root
python verify_results.py
python plot_emi_figures.py

# With the Batch 10 frozen archive contents in the B10 directory
cd soil_recode_functional_impact_b10
python verify_impact.py
python plot_impact.py
# Repeat the common-pool scan only with the exact HMM file
python rescan_frozen_pool.py /path/to/exact-model-file.hmm /path/to/new-output-directory
```

The verification scripts are designed for checking previously computed tables and locked numerical endpoints. They do not recreate all remote downloads or external search results. The common-pool re-scan checks the frozen model checksum and rejects a mismatched library. Keep the original frozen outputs unchanged.

All original scripts retained here are copied without scientific algorithm changes from the archived analysis; `SOURCE_SHA256SUMS.tsv` lists their SHA-256 fingerprints. Python syntax and shell parsing were checked for the source-only release. This is distinct from execution of the full data-dependent workflow.
