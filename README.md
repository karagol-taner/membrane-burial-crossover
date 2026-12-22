# Substitution tolerance in membrane proteins reverses sign with burial, and the lipid-facing constraint is graded by bilayer depth

**Taner Karagöl**<sup>1,\*,‡</sup>, **Alper Karagöl**<sup>2,\*</sup>

<sup>1</sup> McGovern Institute for Brain Research, Massachusetts Institute of Technology, Cambridge, MA 02139, USA  
<sup>2</sup> Department of Mechanical Engineering, Massachusetts Institute of Technology, Cambridge, MA 02139, USA  
<sup>\*</sup> These authors contributed equally.  
<sup>‡</sup> To whom correspondence should be addressed.

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

## Abstract

Alpha-helical membrane proteins are widely assumed to experience selective pressures differing in kind from those acting on soluble proteins, yet patterns observed inside a membrane sample require a non-membrane comparator. We assembled 66 human proteins lacking any annotated transmembrane helix, verified each against UniProt, and recomputed both arms on one code path from 5,846,116 transmembrane and 306,622 control AlphaMissense predictions. Pooled over whole transmembrane proteins, the membrane arm appeared more permissive in 345 of 380 substitution classes (90.8 percent). Only 24.7 percent of those substitutions fell inside annotated helices, and restricting the comparison to helix positions reversed the direction to 114 of 380 (30.0 percent). Stratifying by relative solvent accessibility across 569 AlphaFold structures resolved this reversal into two opposite regimes. The membrane arm was more tolerant in 363 of 380 classes at protein-contacting helix positions (median paired difference −0.0159; exact block permutation p = 5.7 × 10−6) and in 90 of 380 at lipid-facing helix positions (median +0.0960; p = 1.2 × 10−4). Both contrasts retained sign across all 1,000 protein-level bootstrap resamples. Predicted constraint at lipid-facing positions scaled with Hessa insertion free energy at Spearman rho = +0.441 versus +0.249 and +0.251 at buried positions in the two environments and −0.063 at water-facing positions, and halved from the bilayer core to the interface. Deep mutational scanning of human rhodopsin, beta-2 adrenergic receptor and organic cation transporter OCT1 replicated both the lipid-facing dose response and its core-to-interface attenuation across five assays spanning two transmembrane folds.

## Keywords

Membrane protein evolution, Substitution tolerance, Variant effect prediction, Solvent accessibility, Bilayer depth, Deep mutational scanning

## Repository layout

```
membrane-burial-crossover/
├── README.md
├── CITATION.cff
├── LICENSE
├── LICENSE-DATA
├── code/
│   ├── classify.py                     control-set accession strata and polarity definitions
│   ├── fetch_structures.py             fetches and SHA-256 checks AlphaFold v6 coordinate models
│   ├── dms_replication.py              experimental deep mutational scanning dose response and depth splits
│   ├── confound_nulls.py               BLOSUM62, Grantham, source-residue and permutation confound nulls
│   ├── extended_analyses.py            physicochemical regression, stratum permutation, packing and asymmetry
│   ├── build_figures.py                regenerates Figures 1 to 5 as 400 dpi PNG and vector SVG
│   ├── ConSurf_control_set.ipynb       per-residue MAFFT and rate4site conservation pipeline
│   └── requirements.txt                Python package dependencies
├── data/                               non-transmembrane control substitutions, UniProt checks and humsavar
├── dms/                                MaveDB and ProteinGym assay tables and canonical TRANSMEM annotations
├── results/                            recomputed burial-band, bilayer-depth, confound-null, DMS and clinical tables
├── figures/                            Figures 1 to 5 (400 dpi PNG and vector SVG)
└── supplementary/
    └── Supplementary_Table_S1.xlsx     control-set metadata, excluded candidates and humsavar clinical variants
```

## Dataset summary

| Path | Contents | Files | Size |
| --- | --- | ---: | ---: |
| `code/` | Analysis scripts, structure fetcher, figure generator, conservation notebook and dependencies | 8 | 77 kB |
| `data/` | Deduplicated control-set AlphaMissense table (`nontm_substitutions.csv.gz`), UniProt TRANSMEM audit and humsavar index | 8 | 11.2 MB |
| `dms/` | Deep mutational scanning score tables for human `RHO`, `ADRB2` and `SLC22A1` plus canonical TRANSMEM annotations | 6 | 15.4 MB |
| `results/` | Recomputed burial-band, bilayer-depth, energetics, confound-null, DMS, conservation and clinical variant tables | 33 | 162 kB |
| `figures/` | Figures 1 to 5 at 400 dpi (`PNG`) and editable vector graphics (`SVG`) | 10 | 1.6 MB |
| `supplementary/` | `Supplementary_Table_S1.xlsx` covering the 66 control proteins, 5 excluded candidates and 216 humsavar variants | 1 | 31 kB |

## Reproducing

Install Python dependencies from the repository root:

```bash
pip install -r code/requirements.txt
```

Fetch and verify the public AlphaFold Protein Structure Database v6 monomer coordinate files for the deep mutational scanning proteins (`P08100`, `P07550`, `O15245`), then run the analyses and regenerate Figures 1 to 5:

```bash
python3 code/fetch_structures.py
python3 code/dms_replication.py
python3 code/confound_nulls.py
python3 code/extended_analyses.py
python3 code/build_figures.py
```

Per-residue evolutionary conservation across the 66 non-transmembrane control proteins is executed in Google Colaboratory with `code/ConSurf_control_set.ipynb` using `MAFFT` and `rate4site`.

## Software dependencies

| Software | Version | Used for |
| --- | --- | --- |
| Python | 3.13.5 | Core execution runtime for all scripts in `code/` |
| pandas | 2.3.3 | Tabular aggregation across proteome strata and mutational scans |
| NumPy | 2.3.4 | Array operations, rank residuals, exact block permutations and bootstrap resampling |
| SciPy | 1.17.1 | Spearman correlations, Mann-Whitney U, Wilcoxon signed-rank and linear least squares |
| Matplotlib | 3.10.8 | Greyscale-safe publication rendering of Figures 1 to 5 (`code/build_figures.py`) |
| Biopython | 1.88 | mmCIF parsing, Shrake-Rupley solvent accessibility and BLOSUM62 loading |
| openpyxl | 3.1.5 | Excel workbook reading (`results/TM_vs_nonTM_results.xlsx`) |
| MAFFT and rate4site | Ubuntu archive | Homologue alignment and empirical Bayesian JTT rate estimation (`code/ConSurf_control_set.ipynb`) |

## Data availability

AlphaMissense pathogenicity predictions originate from Cheng et al. (2023), *Science* 381(6664):eadg7492 (`10.1126/science.adg7492`), accessed via the resource of Tordai et al. (2024), *Scientific Data* 11:495 (`10.1038/s41597-024-03327-8`), and released under CC BY 4.0. Protein sequence features, `TRANSMEM` helix coordinates and curated `humsavar` clinical variant classifications correspond to UniProt release `2026_03` (CC BY 4.0). Monomeric structural coordinates are fetched by `code/fetch_structures.py` from the AlphaFold Protein Structure Database v6 (`10.1038/s41586-021-03819-2`; `10.1093/nar/gkad1011`). Experimental deep mutational scanning measurements are sourced from MaveDB experiment set `urn:mavedb:00001275-a` for human rhodopsin (`10.1126/sciadv.aef3518`) and from the standardized ProteinGym benchmark (`10.48550/arXiv.2312.02511`) for the human beta-2 adrenergic receptor (`10.7554/eLife.54895`) and human organic cation transporter 1 (`10.1371/journal.pbio.3002550`).

## Citation

See `CITATION.cff` for machine-readable citation metadata.

## Contact

Taner Karagöl (`karagolt@mit.edu`) and Alper Karagöl (`akaragol@mit.edu`). Questions and bug reports may also be opened through the GitHub issue tracker.

## License

Code in `code/` is distributed under the MIT License (`LICENSE`). Derived datasets, tables and figures in `data/`, `dms/`, `results/`, `figures/` and `supplementary/` are distributed under CC BY 4.0 (`LICENSE-DATA`), consistent with the upstream licensing of AlphaMissense, UniProt, MaveDB and ProteinGym.
