# Simulation study

12 scenarios × 6 alignment lengths × 100 replicate alignments = 7,200
alignments, each analysed with one `kpower_survey()`.

## Design

All alignments are simulated on the same 20-taxon tree
([test_tree.nwk](test_tree.nwk), total length 3.90 substitutions per site) with
GTR exchangeabilities {5, 1, 1, 1, 5, 1} and base frequencies
{0.3, 0.2, 0.2, 0.3}. Classes have equal weights.

| family | what differs between classes | `sep` | `close` |
|---|---|---|---|
| +R (FreeRate) | the rate of the site: class rates form a geometric series, scaled to mean 1 | ratio 16 between consecutive classes | ratio 3.24 |
| +H (GHOST) | the branch lengths: every branch of the tree is multiplied by exp(N(0, σ)) and the tree rescaled to its original length, separately for each class | σ = 2 | σ = 0.9 |
| +T (MAST) | the topology: class 1 has the shared tree, every other class that tree after random nearest-neighbour interchanges | 15 NNI moves | 7 NNI moves |

Each family is simulated with *K* = 2 and *K* = 3 classes, at 100, 300, 1,000,
3,000, 6,000 and 9,000 sites. Scenario names are
`<family>_K<K>_<sep|close>`, e.g. `T_K3_sep`.

In +R alignments every site draws its rate class independently. In +H and +T
alignments each class is simulated separately and the classes are joined end
to end, so a class occupies one contiguous block of round(*w* × *L*) sites (any
remainder goes to class 1).

[scenarios.csv](scenarios.csv) lists the parameters of replicate 1 of every
scenario × length: the AliSim model string, class weights, σ (`log_sd`), the
number of NNI moves (`n_nni`), the alignment seed and the class-tree seeds.
Replicate *r* uses the same parameters with every seed increased by
(*r* − 1) × 10,000. Class trees depend on the scenario and the replicate but
not on the length. [lib_sim.R](lib_sim.R) is the generator.

## Analysis of each alignment

```r
kpower_survey(alignment, K_max = 5, mix_types = c("+R", "+H", "+T"), ic = "BIC",
              B = 100, fixed_tree = NULL, fast_trees = TRUE, threads = 1)
```

That is, for each family: fit *K* = 1–5 (each fit with IQ-TREE's `--fast` tree
search), take *K*<sub>best</sub> by BIC, simulate 100 alignments from the
*K*<sub>best</sub> model and refit *K* = 1–5 to each. kpower commit `7da30a7`,
IQ-TREE 3.1.4 ([run_unit.R](run_unit.R), settings in [config.R](config.R)).

## Files

| file | purpose |
|---|---|
| `config.R` | scenarios, lengths, replicates and the survey settings |
| `scenarios.csv`, `test_tree.nwk` | the simulation parameters and the tree |
| `lib_sim.R` | simulates one alignment (class trees, AliSim, concatenation) |
| `run_unit.R` | simulates one alignment and runs the survey on it |
| `jobs.R` | lists the replicates still to run |
| `merge.R` | collects the per-replicate summaries into `results/summary.csv` and checks completeness |
| `pack_alignments.py` | packs the simulated alignments of `results/` into `data/simulation/alignments/` |
| `task.sh`, `submit.sh`, `merge.sbatch`, `env_genomedk.sh` | Slurm wrappers as used on the GenomeDK cluster; the paths and partitions in them are specific to that system |

One replicate on any machine with R, kpower and IQ-TREE 3.1.4 (`iqtree3` on the
`PATH`, or `IQTREE_BIN`):

```bash
Rscript simulation/run_unit.R T_K3_sep 3000 11 10 /tmp/unit   # scenario length rep cores workdir
```

writes `sim.phy`, `sim_params.txt`, the class trees, `survey_result.rds` and
`summary_row.csv` to `/tmp/unit/rep/`.

## How the 7,200 replicates were produced

The study grew in stages, and the scripts here are the final, cleaned form of
the code that ran the last and largest stage (replicates 11–100). The scripts,
job lists and logs of that stage exactly as run are kept with the raw results
(`simulation_reps11-100_code_logs_as_run.tar.gz`; see "Raw results" in the main
README).

| replicates | lengths | alignments simulated with |
|---|---|---|
| 1–10 | 100–6,000 | AliSim in IQ-TREE 2.4.0 |
| 1–10 | 9,000 | AliSim in IQ-TREE 3.1.4 |
| 11–100 | all | AliSim in IQ-TREE 3.1.4 (November 2026) |

All 7,200 surveys used kpower `7da30a7` and IQ-TREE 3.1.4 with the same
settings. The +R *K* = 3 alignments of replicates 1–10 were re-simulated with
the geometric-series rates described above (marked `design: constant_step` in
`sim_params.txt`) before the final surveys were run.

The generator of replicates 1–10 was a different script. Before replicates
11–100 were run, `lib_sim.R` was checked against what it had produced:

- the seed rule holds for all 720 existing parameter files;
- all 1,200 existing class trees are reproduced (+T byte for byte, +H to a
  relative difference below 10<sup>−8</sup> in branch lengths);
- the existing 9,000-site alignments (AliSim 3.1.4) are reproduced exactly;
- regenerating replicates 1–2 of the shorter alignments with AliSim 3.1.4
  instead of 2.4.0 changes 5,562 of 9,312,000 characters (0.06%).

**Regenerating alignments.** The parameters, seeds and class trees regenerate
exactly on any machine (checked with these scripts at two replicates of all 72
scenario × length cells). The
alignments themselves can differ slightly from the ones analysed: on a second
machine with IQ-TREE 3.1.4, a +R alignment came out identical, while +H and +T
alignments differed from the cluster's at 4 of 20,000 to 190 of 2,000
characters, although the class trees were byte-identical. We did not track down
the cause. Use the alignments in
[../data/simulation/alignments/](../data/simulation/alignments/), not
regenerated ones, to repeat an analysis.

## Results

`results/<scenario>_L<length>/rep_NN/` (the raw results; see "Raw results" in
the main README):

| file | contents |
|---|---|
| `sim.phy` | the simulated alignment |
| `sim_params.txt` | the parameters and seeds of this alignment |
| `class_<k>_tree.nwk` | the true class trees (+H, +T) |
| `survey_result.rds` | the `kpower_survey()` object: IC tables of the fits and of every bootstrap refit, *K*<sub>best</sub> and power per family and criterion |
| `survey_runs/` | tree files of the fits to the simulated alignment, the MAST candidate trees and tree sets |
| `summary_row.csv` | this replicate's row of `summary.csv` (replicates 11–100 and the 9,000-site replicates 1–10) |

The first three files of every replicate are in this repository, in
[../data/simulation/alignments/](../data/simulation/alignments/): one archive
per scenario, written by [pack_alignments.py](pack_alignments.py) and
unpacking to `<scenario>_L<length>/rep_NN/`.

The archives hold the alignment that was analysed for 7,080 of the 7,200
replicates. Each was checked against its survey: refitting GTR to the alignment
on the stored *K* = 1 tree gives the log-likelihood recorded in
`survey_result.rds` to within 0.26 units (median difference 0.001). The 120
alignments of replicates 1–10 at 9,000 sites are missing; their parameters and
class trees are there.

Paths recorded inside these files had the cluster user name replaced by
`anonymous`.

Ten of the 6,480 replicates 11–100 failed on the first attempt and were run
again; the results are from the second attempt, and the failed output is kept
in the as-run archive.
