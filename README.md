# Sex-aware differential expression benchmark + sex-biased gene catalogue (six TCGA cancers)

Solo-authored benchmark/resource by Amirhossein Soltani (Independent researcher, Mashhad, Iran; ORCID 0009-0000-2906-7426).

## What is here
- `manuscript.md` — full draft.
- `analysis.py` — single reproducible pipeline (NumPy/pandas/SciPy/matplotlib).
- `data/` — UCSC Xena TCGA HiSeqV2 expression + clinical matrices for LUAD, LUSC, COAD, STAD, KIRC, HNSC (public data; re-downloadable from tcga.xenahubs.net).
- `results/benchmark_summary.csv`, `results/strategy_agreement.csv` — headline benchmark tables.
- `results/<CANCER>_<strategy>_de.csv` — full tumour-vs-normal DE tables for ignore/adjust/interaction/stratified.
- `results/sex_biased_genes_catalogue.csv` — female-vs-male tumour DE for all genes/cancers.
- `results/sex_biased_genes_significant.csv` — 1,989 significant rows (FDR<0.05, |log2FC|>0.5), 1,675 unique genes.
- `results/figure1_benchmark.png`.

## Reuse
Run `python3 analysis.py` after placing Xena files in `data/` (filenames as in the script). Filter the catalogue by cancer/gene/threshold for your own question; check whether candidate biomarkers are sex-biased in your tumour type before pooled interpretation.

## How to cite
Please cite the manuscript/preprint (DOI to be added on posting) and the UCSC Xena platform (Goldman et al., Nat Biotechnol 2020; doi:10.1038/s41587-020-0546-8) and TCGA. Suggested citation text will be updated with the preprint DOI.

## Licence / status
Draft for author final approval; not yet submitted. Free-publication route planned (Preprints.org, then a no-APC venue). AI-assisted tools disclosed in manuscript declarations.
