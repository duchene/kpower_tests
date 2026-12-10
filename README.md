# kpower_tests

Simulation study and empirical analyses for

> **Assessing Statistical Power in Phylogenetic Mixture Model Choice with kpower**

[kpower](https://github.com/duchene/kpower) asks whether an alignment holds
enough signal to choose the number of classes *K* of a phylogenetic mixture
model. It fits *K* = 1 … *K*<sub>max</sub> with IQ-TREE, selects *K*<sub>best</sub>
by an information criterion, simulates *B* alignments from the
*K*<sub>best</sub> model, refits every *K* to each of them, and reports the
proportion that select *K*<sub>best</sub> again (the **power**). Three model
families are covered: FreeRate (+R, rate classes), GHOST (+H, branch-length
classes) and MAST (+T, tree classes).

This repository records what was done to test the method and to apply it to
four data sets, and holds everything needed to redraw the figures and tables of
the paper.

## What was done

**Simulation study.** Alignments were simulated on one 20-taxon tree under a
known mixture model: 3 families (+R, +H, +T) × *K* = 2 or 3 × well-separated
(`sep`) or similar (`close`) classes = 12 scenarios, at 6 alignment lengths
(100, 300, 1,000, 3,000, 6,000 and 9,000 sites), 100 replicate alignments each:
**7,200 alignments**. Each one was analysed with `kpower_survey()`: all three
families, *K* = 1–5, BIC, *B* = 100 bootstrap replicates per family. We then
asked how often model selection recovered the simulation model, how accurate
the estimated tree was, and what power kpower reported.
Details: [simulation/README.md](simulation/README.md).

**Empirical data.** The same survey (*K* = 1–8, *B* = 100, full tree search)
was run on four alignments: ruminant mitogenomes, hepatitis B virus (HBV),
*Orthoebolavirus*, and *Orthomarburgvirus* with Měnglà and Dehong viruses. For
HBV and Marburg the inferred classes were mapped onto the genome.
Details: [empirical/README.md](empirical/README.md).

## Layout

| folder | contents |
|---|---|
| [simulation/](simulation/) | how the alignments were simulated and the 7,200 surveys run |
| [empirical/](empirical/) | alignment preparation, the four surveys, gene annotation |
| [analysis/](analysis/) | numbered scripts: raw results → `data/` → `figures/` and `tables/` |
| [data/](data/) | the small tables and survey objects every figure and table is made from, and the simulated alignments |
| [figures/](figures/) | the figures (PDF and PNG) |
| [tables/](tables/) | the tables (CSV) |
| [zenodo/](zenodo/) | scripts that pack and unpack the raw results |

The simulated alignments are in `data/simulation/alignments/`. The rest of the
raw output of the surveys is too large for git (see
[Raw results](#raw-results)); everything else in `data/` is derived from it by
the scripts here.

## Figures and tables

Figure numbers are those of the December 2026 draft of the paper.

| paper | file in `figures/` | made by | from |
|---|---|---|---|
| Fig. 1 | `fig1_model_families` | drawn by hand; the SVG is the source | – |
| Fig. 2 | `abc_heatmaps` | `analysis/04` | `data/simulation/` |
| Fig. 3 | `power_vs_evidence_runnerup_by_Kbest_split_trueK` | `analysis/06` | `data/simulation/` |
| Fig. 4 | `ic_rank_vs_K_combined_BIC_manuscript` | `analysis/07` | `data/empirical/*_survey.rds` |
| Fig. 5 | `gene_map_hbv_marburg_ml_T` | `analysis/08`, `09` | `data/empirical/` |
| Supplement | `ic_heatmaps` (recovery under BIC, AIC, AICc) | `analysis/05` | `data/simulation/` |
| Supplement | `abc_heatmaps_median` (median power) | `analysis/04` | `data/simulation/` |
| Supplement | `ic_rank_vs_K_combined_AIC_manuscript_selection` | `analysis/07` | `data/empirical/*_survey.rds` |
| Supplement | `gene_map_hbv_marburg_ml_mixtures` (+T, +H and +R classes) | `analysis/08`, `09` | `data/empirical/` |

Other versions of the same figures are kept alongside:

- `power_vs_evidence_highlight_inferred_family`,
  `power_vs_evidence_runnerup_by_Kbest_split_trueK_family`: Fig. 3 by family.
- `ic_rank_vs_K_combined_<BIC|AIC|AICc>` (one wide row) and `…_manuscript`
  (2 × 2); `…_AIC_selection` and `…_AIC_manuscript_selection` show model
  selection only. Use the `_selection` versions for AIC: the bootstrap
  replicates were simulated from the BIC-selected model, so they do not describe
  a model that AIC selects differently.
- `gene_map_hbv_marburg_ml` (maps only), `…_T`, `…_mixtures`, and the same three
  with `_nosmooth` (per-site class posteriors without the sliding window).

| table in `tables/` | contents | made by |
|---|---|---|
| `simulation_results.csv` | per scenario × length: tree accuracy, recovery under BIC/AIC/AICc, mean and median power | `analysis/10` |
| `empirical_results.csv` | per data set × family: *K*<sub>best</sub>, fit, rank, power | `analysis/10` |
| `data_sources.csv` | origin and curation of the four alignments | `analysis/10` |
| `hbv_raw_accessions.csv`, `filovirus_raw_accessions.csv` | every sequence the curation started from, and whether it is in the final alignment | `analysis/10` |

## Reproducing

### 1. Figures and tables from this repository (a few minutes)

```bash
analysis/run_all.sh
```

Needs R (we used 4.5.1) with `ggplot2`, `scales`, `gtable`, `viridisLite` and
the Arial font. This redraws every figure in `figures/` and rewrites `tables/`
from the files in `data/`. Steps can be run singly, e.g.
`Rscript analysis/04_abc_heatmaps.R`; each script's header says what it reads
and writes. A rerun reproduces the PNG files and tables exactly; the PDF files
show as changed in git only because they embed their creation date.

### 2. The derived tables from the raw results (about an hour)

This step needs the raw results, which are not in this repository (see
[Raw results](#raw-results)). It is given so that the origin of every file in
`data/` can be followed.

```bash
zenodo/unpack.sh <folder with the raw-result archives>
analysis/run_all.sh extract          # steps 01-03, then the figures and tables
empirical/collect_results.sh         # refreshes data/empirical/
```

Also needs `ape` and `phangorn`. Steps 01–03 read the 7,200
`survey_result.rds` files and rewrite `data/simulation/*.csv`.

### 3. From scratch

The 7,200 simulation surveys took 32,700 hours of wall time in total, each on
5–10 cores of a cluster; the twelve empirical surveys (data set × family) took
between 20 minutes and 18 hours each. [simulation/README.md](simulation/README.md) and
[empirical/README.md](empirical/README.md) describe how they were run.

## Analysis steps

| step | script | does |
|---|---|---|
| 01 | `01_recovery_by_ic.R` | for each alignment and criterion (BIC, AIC, AICc): was the simulation family and *K* selected? → `correct_by_ic.csv` |
| 02 | `02_rf_distance.R` | Robinson–Foulds distance of the estimated tree to the true tree → `rf_dist.csv` |
| 03 | `03_reported_power.R` | the power kpower reported for the selected model, and the BIC support for it → `max_power.csv`, `power_vs_evidence.csv` |
| 04 | `04_abc_heatmaps.R` | tree accuracy, recovery and power heatmaps |
| 05 | `05_ic_heatmaps.R` | recovery heatmaps for BIC, AIC and AICc |
| 06 | `06_power_vs_evidence.R` | power against BIC support for *K*<sub>best</sub> |
| 07 | `07_empirical_ic_rank.R` | empirical IC profiles and model ranks |
| 08 | `08_gene_map.R` | per-site class posteriors and gene map for HBV or Marburg |
| 09 | `09_gene_map_combined.R` | the two gene maps in one figure |
| 10 | `10_summary_tables.R` | the tables |

`00_paths.R` holds the folder locations and `00_plot_theme.R` the shared
figure style.

## Data files

`data/simulation/` — one row per simulated alignment unless stated.
Common columns: `scenario` (`<family>_K<K>_<sep|close>_L<length>`), `rep`
(1–100), `true_type`, `true_K`, `tag` (`sep`/`close`), `seq_length`.

| file | columns |
|---|---|
| `summary.csv` | written by the survey jobs. `best_mix_type`, `best_K`, `best_BIC`: the family and *K* with the lowest BIC overall; `correct_family`, `correct_K`; `<R\|H\|T>_K`, `<R\|H\|T>_BIC`: *K*<sub>best</sub> within each family and its BIC; `<R\|H\|T>_Kmaxeff`: the largest *K* evaluated (below 5 for +T when fewer candidate trees were usable); `_ceiling`: *K*<sub>best</sub> equals such a reduced maximum; `T_rep_dropped`, `T_rep_below_Kb`: MAST candidate trees dropped per bootstrap replicate, and the fraction of replicates left with fewer usable trees than *K*<sub>best</sub>; `elapsed_sec`. **`power_AIC`, `power_AICc` and `power_BIC` are not used in the paper**: they compare ICs across families whose bootstrap replicates are different alignments. |
| `correct_by_ic.csv` | three rows per alignment (`ic` = AIC, AICc, BIC): `correct_family`, `correct_K`, `success` (both) |
| `rf_dist.csv` | `rf`: RF distance of the *K* = 1 tree (+R, +H) or of the top-weighted MAST tree to its nearest true class tree (+T); `rf_sel`: RF distance of the tree from the BIC-selected fit (+R, +H); `tl_ratio`: estimated / true tree length. Maximum RF is 34. |
| `max_power.csv` | `chosen_type`, `K_best`: the model kpower selected; `power`: its power under BIC; `max_power`: power = 1 |
| `power_vs_evidence.csv` | as `max_power.csv`, plus `dBIC` (support for the last class added), `runnerup_K` and `dBIC_runnerup` (BIC of the second-best *K* minus BIC of *K*<sub>best</sub>) |

`data/simulation/alignments/<scenario>.tar.gz` — the simulated alignments, one
archive per scenario (113 MB in all). Each holds
`<scenario>_L<length>/rep_NN/` with `sim.phy` (the alignment), `sim_params.txt`
(its parameters and seeds) and, for +H and +T, `class_<k>_tree.nwk` (the true
class trees). 7,080 of the 7,200 alignments are there (see
[simulation/README.md](simulation/README.md#results)). To unpack them all:

```bash
mkdir -p alignments
for f in data/simulation/alignments/*.tar.gz; do tar -xzf "$f" -C alignments; done
```

`data/empirical/`

| file | contents |
|---|---|
| `<dataset>_survey.rds` | the `kpower_survey()` result for `rum`, `hbv`, `ebola`, `marburg`: per family the IC table of the empirical fits (`$families[["+R"]]$empirical`), the IC table of every bootstrap refit (`$sim_ic`), and *K*<sub>best</sub> and power under each criterion (`$power_all`) |
| `comparison_all.csv` | one row per data set × family |
| `hbv/`, `marburg/` | the IQ-TREE files of the *K*<sub>best</sub> fits that the gene maps read, in the folder layout of the run |
| `annotation/` | gene coordinates on alignment columns (`empirical/annotation/`) |
| `gene_map/<dataset>/` | `site_classes.csv`: per-site +T class posteriors and calls; `mast_windows.csv`: the alignment windows and their tree class; `R<K>.siteprob`: +R site posteriors |

## Software

| | simulation study | empirical data |
|---|---|---|
| IQ-TREE | 3.1.4 | 3.1.4 |
| kpower | commit [`7da30a7`](https://github.com/duchene/kpower/commit/7da30a7) | commit [`8d1c034`](https://github.com/duchene/kpower/commit/8d1c034), the first with the three settings below |
| *K* | 1–5 | 1–8 |
| bootstrap replicates *B* | 100 per family | 100 per family |
| tree search per fit | IQ-TREE `--fast` | full search |
| base model | GTR | GTR |
| base frequencies | +R, +H: empirical (`GTR+F`); +T: maximum likelihood (`GTR+FO`) | maximum likelihood (`GTR+FO`) in every family |
| IQ-TREE seed per fit | not set | set from seed 123 |
| +T rate model | `+R4` | `+R4` |

Two differences between the runs matter when comparing them. kpower `7da30a7`
gave +R and +H fits IQ-TREE's default empirical base frequencies but +T fits
optimised ones; later commits optimise them in every family. And the empirical
surveys searched tree space fully, where the simulation study used `--fast`
to keep 7,200 surveys affordable.

Simulation alignments: IQ-TREE AliSim, with the per-replicate parameters in
[simulation/scenarios.csv](simulation/scenarios.csv). Figures were drawn in R
4.5.1 with ggplot2 4.0.3, `ape` 5.8.1 and `phangorn` 2.12.1; gene coordinates
were mapped with MAFFT 7.526.

## Reading the power values

- Power is **within family**: the fraction of bootstrap replicates, simulated
  from one family's *K*<sub>best</sub> model, in which that family's refits select
  *K*<sub>best</sub> again. It does not say whether *K*<sub>best</sub> is the true
  model (step 01 records that for the simulations).
- Replicates are simulated from the BIC-selected model. Power is also computed
  under AIC and AICc, but it describes the selected model only where those
  criteria select the same *K* as BIC.
- +T: kpower takes its candidate trees from equal-sized windows of the
  alignment, so it finds tree classes that occupy contiguous blocks of sites,
  which is how the +T (and +H) alignments here were simulated.

## Raw results

The simulated alignments are in this repository
(`data/simulation/alignments/`). The rest of the raw output is too large for
git (3.8 GB packed) and is kept by the authors; only step 2 of
[Reproducing](#reproducing) needs it. `zenodo/pack.sh` packs it into these
archives:

| archive | contents | unpacked |
|---|---|---|
| `simulation_<scenario>.tar.gz` (12) | per replicate: the simulated alignment, `sim_params.txt`, the true class trees, `survey_result.rds` and the trees of the fits to the simulated alignment | 5.5 GB |
| `simulation_reps11-100_code_logs_as_run.tar.gz` | scripts, job lists and logs of replicates 11–100 exactly as run on the cluster | 21 MB packed |
| `empirical_results.tar.gz` | the four empirical surveys with their IQ-TREE working files | 1.4 GB |

`zenodo/unpack.sh` puts them in `simulation/results/` and
`empirical/run/results/`.

## Citation

*To be added.* kpower: <https://github.com/duchene/kpower>.
