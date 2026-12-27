# Reproduction of the figures and tables

*Simultaneous inference for the proportional hazards assumption in high-dimensional Cox regression*

## How it works

Every folder (`Figure 1`, `Table 1`, ...) belongs to one figure or table of the paper and contains

| | |
|---|---|
| `run.R` | recomputes the numbers from simulated or raw data and writes them to `results_new/` |
| `results/` | the numbers of the paper. For simulations, `replicates.csv.gz` has the results of every single data set |
| `make.py` | makes the figure or table from the numbers |
| `output/` | the figure or table of the paper (PDF, and LaTeX for tables) |

**1. The figure or table from the stored numbers (seconds)**

```
python3 "Table 2/make.py"
```

**2. Quick check of the computations (minutes).** The first data sets of every setting are generated and analysed again, and each one is compared with its stored result.

```
Rscript "Table 2/run.R" cores=4 sets=3
```

**3. Everything from the beginning.** An interrupted run continues where it stopped.

```
Rscript "Table 2/run.R" cores=4
python3 "Table 2/make.py" results_new
```

The second command writes the new figure or table to `output_new/`. `sh make_all.sh` makes all figures and tables from the stored numbers, and `sh check_all.sh` runs the quick check of all simulations and the complete computation of the fast data examples.

## Requirements

* R (>= 4.0) with the packages `survival`, `Matrix`, `glmnet`, and `flare` (`flare` only for DL-Wald). The C code in `code/src` is compiled automatically, which needs a C compiler (Xcode command line tools on macOS, Rtools on Windows).
* Python (>= 3.8) with `pandas`, `scipy`, and `matplotlib` (`python3 -m pip install pandas scipy matplotlib`). Python is used only for the layout of the figures and tables.
* `pdflatex` for the PDF files of the tables. Without it, only the LaTeX files are written.

## Contents

The times are approximate and refer to the complete computation with four cores.

| Folder | Content | Data | Time |
|---|---|---|---|
| `Figure 1` | Limitations of marginal and post-selection checks | simulated | 1 min |
| `Figure 2` | Myelodysplastic syndromes | MDS | 1 min |
| `Table 1` | Global tests, rejection rates | simulated | 3 h |
| `Table 2` | Identification, S0, S1, S5, S6 | simulated | 2 h* |
| `Table 3` | Identification, S2, S3, S4 | simulated | 1 h* |
| `Table 4` | The three cohorts | MDS, AML, METABRIC | 1 h |
| `Table S2` | Calibration of the statistics | simulated | 3 h |
| `Table S3` | Identification, heavier censoring | simulated | 4 h |
| `Table S4` | Identification, p = 1000 | simulated | 35 h |
| `Table S5` | Procedures without the preliminary max test | simulated | 5 h |
| `Table S6` | Post-selection with the tuning parameter of Step 1 | simulated | 4 h |
| `Table S7` | DL-Wald on the same data sets | simulated | cluster |
| `Table S8` | Second moments of the statistics | simulated | cluster |
| `Table S9` | Tuning parameters of Step 4b | simulated | 20 min |
| `Table S10` | Check on new data sets | simulated | 20 min |
| `Table S11` | Strong correlation | simulated | 10 min |
| `Table S12` | Further designs | simulated | 10 min |
| `Table S13` | Sensitivity to lambda | simulated | 40 min |
| `Table S14` | Covariate-dependent censoring, many violations | simulated | 30 min |
| `Table S15` | Marginal and joint tests under joint PH | simulated | 1 min |
| `Table S16` | MDS, identified covariates | MDS | 1 min |
| `Table S17` | MDS, periods of follow-up | MDS | 1 min |
| `Table S18` | Simulated outcomes for the covariates of the cohorts | MDS, AML | 1 h |
| `Table S19` | Sensitivity analyses | MDS, AML | 1 min |
| `Table S20` | AML, identified covariates | AML | 1 min |
| `Table S21` | METABRIC by the number of genes | METABRIC | 2 min |

Table S1 of the Supplementary Material is the summary of notation and contains no results.

## Notes

* \* Tables 2 and 3: the rows of DL-Wald are taken from the stored results. DL-Wald needs 6 to 60 minutes per data set, about 1000 hours in all. `Table S7/run.R` computes it, for example `Rscript "Table S7/run.R" settings=2 sets=1` for the first data set of S1 with n = 400.
* PostLasso-GT uses `cv.glmnet`. The results of the paper were computed with `glmnet` 5.1, except for 41 data sets with version 4.1-8. Other versions give the same result in most data sets and a slightly different selection in a few of them. All other procedures are reproduced exactly.
* The simulations use the compiled version of the method (`code/src/fast_steps.c`). It solves the same problems as the R functions in `code/R/hdph_functions.R`, with which most results of the paper were computed, and the statistics agree to about 1e-5.
* The computing times in Table S7 depend on the computer.

## Data

All data are public. The folder `data/` contains them in this copy. It is excluded by `.gitignore`, because the files should be downloaded from their sources.

| Cohort | Folder | Source | Files |
|---|---|---|---|
| MDS | `data/mds_iwg_2022` | cBioPortal, study `mds_iwg_2022` | `data_clinical_patient.txt`, `data_clinical_sample.txt`, `data_mutations.txt` |
| AML | `data/AML-multistage` | https://github.com/gerstung-lab/AML-multistage, folder `data` | `AMLSG_Clinical_Anon.RData`, `AMLSG_Genetic.txt` |
| METABRIC | `data/brca_metabric` | cBioPortal, study `brca_metabric` | `data_clinical_patient.txt`, `data_clinical_sample.txt`, `expr_top4000.csv` |

`expr_top4000.csv` contains the 4000 genes with the largest variance. It is made from `data_mrna_illumina_microarray.txt` with `python3 code/application/extract_expression.py data/brca_metabric data/brca_metabric`.
