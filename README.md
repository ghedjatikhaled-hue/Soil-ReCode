# Soil-ReCode

Research software for comparative auditing of archived desert biocrust metagenome-assembled genomes (MAGs). The workflow examines CDS coordinate/translation consistency, independently evaluates alternative protein sequences, and estimates how supported alternatives affect inferred carbohydrate-active enzyme (CAZyme) repertoires.

This is a **CPU-only, in silico** research workflow. It does not measure enzyme activity, expression, soil carbon flux or experimental function. Archive-level discrepancies do not establish an error in the original study's pre-deposition analyses.

## Repository contents

| Path | Purpose |
| --- | --- |
| `soil_recode_reannotation_b3/` | Reannotation and coordinate/translation audit |
| `soil_recode_external_b4/` | External controls, exported protein comparisons and project-wide screening |
| `soil_recode_characterization_b5/` | Molecular and phylogenetic characterization of selected candidate families |
| `soil_recode_validation_b6/` | Independent sequence and functional-support checks |
| `soil_recode_statistical_review_b7/` | MAG-level robustness, calibration and sensitivity analyses |
| `soil_recode_functional_impact_b10/` | Matched baseline/alternative repertoire comparison, joint CAZyme screen and sensitivity analysis |
| `verify_results.py` | Recalculate selected endpoints from frozen evidence |
| `plot_emi_figures.py` | Reconstruct figures from frozen tables |
| `requirements.txt` | Python package versions recorded in the original analysis archive |

## Reproducibility status

This repository contains original analysis source code, not the complete frozen research archive. Some scripts depend on earlier-stage files, downloaded genomes, databases, model files or local executable paths. They are retained as original research entry points, rather than a newly tested standalone command-line package.

See [reproducibility notes](docs/REPRODUCIBILITY.md) for prerequisites, workflow order and verification commands. The frozen evidence archive (including intermediate inputs and checksums) is publicly available on Zenodo, version 1.1.1: [10.5281/zenodo.25487860](https://doi.org/10.5281/zenodo.25487860). A fresh end-to-end reconstruction from remote databases has not been established.

## Source study and attribution

The discovery cohort is from Meier et al. (2021), *mSystems*, 6:e00786-20, [DOI: 10.1128/mSystems.00786-20](https://doi.org/10.1128/mSystems.00786-20), BioProject [PRJEB36534](https://www.ebi.ac.uk/ena/browser/view/PRJEB36534). See the [rights and provenance notes](docs/RIGHTS_AND_PROVENANCE.md) for third-party sources and licensing boundaries.

Research contributors: Ghedjati Khaled, Alinara Hawa and Chofa Khawla, École Normale Supérieure de l'Enseignement Technologique de Skikda, Algeria. Corresponding author: Ghedjati Khaled ([ORCID](https://orcid.org/0009-0008-2070-8862)).

## License and citation

Original software and original software documentation are provided under MIT (see `LICENSE` and `LICENSE-CODE.txt`). Third-party sequences, annotations, databases and software retain their own terms. Research data, derived tables, figures and the manuscript are not distributed here.

Cite the software using [CITATION.cff](CITATION.cff), identifying the exact commit used. Cite the archived dataset as: Ghedjati, K., Alinara, H., & Chofa, K. (2026). Soil-ReCode: reproducibility data and code for a comparative audit of archived desert biocrust genomes (Version 1.1.1) [Dataset]. Zenodo. https://doi.org/10.5281/zenodo.25487860
