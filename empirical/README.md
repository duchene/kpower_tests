# Empirical data sets

Four alignments, each surveyed with kpower under +R, +H and +T.

| data set | alignment ([run/data/](run/data/)) | taxa × sites | source |
|---|---|---|---|
| Ruminant mitogenomes | `rum.phy` | 51 × 10,737 | Chen et al. (2019) *Science* 364:eaav6202 |
| Hepatitis B virus | `hbv.fasta` | 98 × 3,215 | 3,335 GenBank genomes ([accessions](../tables/hbv_raw_accessions.csv)) |
| *Orthoebolavirus* | `ebola.fasta` | 27 × 14,653 | NCBI Virus, Filoviridae, 854 records ([accessions](../tables/filovirus_raw_accessions.csv)) |
| *Orthomarburgvirus* + Měnglà/Dehong | `marburg.fasta` | 16 × 16,227 | same download |

Sequence names in the virus alignments are GenBank accessions.
[../tables/data_sources.csv](../tables/data_sources.csv) has the same
information in table form.

## 1. Alignment preparation ([prep/](prep/))

The scripts read the raw sequence sets from `prep/raw/` and write to
`prep/work/`; neither folder is tracked. The alignments they end in are the
ones in `run/data/`.

| script | does | ends in |
|---|---|---|
| `rum_clean_alignment.R` | drops columns with more than 20% gaps or ambiguous bases (none are dropped). The outgroup (*Orcinus orca*) had been removed and misspelt taxon names corrected by hand beforehand. | `rum.phy` |
| `hbv_filter_alignment.R` | keeps columns with at least 50% occupancy; dereplicates greedily at 96% identity (CD-HIT style), leaving 101 genomes; drops 3 genomes with under 50% coverage (X75660.1, X75661.1, X75662.1) | `hbv.fasta` |
| `filovirus_01_prep_alignment.R` | per genus: removes records flagged mutant, unverified, synthetic, vaccine or recombinant; keeps sequences at least 95% of the longest in their lineage; subsamples per lineage; aligns with MAFFT; removes sequences fewer than 50 substitutions from one already kept; realigns | `<clade>_align2.fasta` |
| `filovirus_01b_gblocks_filter.R` | Gblocks block selection with default (strict) settings | `ebola.fasta`, `marburg.fasta` |

*Orthoebolavirus* and *Orthomarburgvirus* are aligned separately because
nucleotide distances between the genera are saturated (p-distance above 0.5).

Raw inputs expected in `prep/raw/`:
`rum.mitogenome.aln.clean.phy`,
`hbv_clean_dedup_relin_aligned_with_recombinants.fasta`,
`recombinant_new_sequences_metadata.csv`, `ncbi_virus_filoviridae.fasta`.

Checked against the analysed alignments: rerunning the ruminant script gives
`rum.phy` byte for byte, and the HBV script gives the same 98 sequences and
3,215 columns as `hbv.fasta`. The filovirus scripts were run on another
machine and were not rerun for this check.

## 2. The surveys ([run/](run/))

Identical settings for every data set and family ([run/config.R](run/config.R)):

| | |
|---|---|
| families | +R, +H, +T |
| *K* | 1–8 (+T stops lower when fewer candidate trees are usable) |
| bootstrap replicates | 100 per family |
| criterion | BIC (AIC and AICc are reported too) |
| base model | GTR, base frequencies by maximum likelihood (`+FO`) |
| tree | full IQ-TREE tree search for every fit (`fixed_tree = "ML"`) |
| +T candidate trees | full tree search per alignment window (`tree_search = "ML"`) |
| seed | 123 |
| software | kpower commit `8d1c034`, IQ-TREE 3.1.4, one thread per IQ-TREE run |

```bash
cd empirical/run
Rscript check_env.R                       # packages, kpower, IQ-TREE version, data
nohup ./run_all.sh > run_all.log 2>&1 &   # all 12 data set x family jobs on one node
Rscript merge.R                           # one survey object per data set
```

`run_all.sh` runs the four +T jobs with 20 cores each and the +R/+H jobs four
at a time with 5 cores each (100 cores); `slurm_array.sh` does the same as a
Slurm array. A job is finished when
`results/<dataset>/family_<X>/survey_result.rds` exists, and finished jobs are
skipped on a rerun. The jobs took between 20 minutes (Marburg +R) and 18 hours
(ruminant +T).

| file | purpose |
|---|---|
| `config.R` | data sets and settings |
| `check_env.R` | checks the environment |
| `jobs.R` | lists unfinished jobs, slowest first |
| `run_one.R` | one job: `Rscript run_one.R <dataset> <R\|H\|T> <cores>` |
| `run_all.sh`, `slurm_array.sh` | run all jobs on one node, or as a Slurm array |
| `merge.R` | combines the families of each data set: `results/<dataset>_survey.rds`, `results/comparison_all.csv` |

The complete output (1.4 GB) is kept with the raw results (see "Raw results"
in the main README).
[collect_results.sh](collect_results.sh) copies the part the figures and tables
need into [../data/empirical/](../data/empirical/).

## 3. Gene coordinates ([annotation/](annotation/))

The gene maps (HBV and Marburg) need gene positions in alignment columns.

| script | does |
|---|---|
| `hbv_gene_annotation.R` | places the HBV open reading frames and sub-regions on the alignment. ORFs from GenBank AB014382.1, which is in the alignment; envelope, core and X start sites lifted from RefSeq NC_003977.2 through a MAFFT pairwise alignment; polymerase domains from UniProt P12933. |
| `filovirus_gene_annotation.R` | adds RefSeq NC_001608.4 (Marburg virus) to the Gblocks-filtered alignment with `mafft --add --keeplength --mapout` and places each CDS on the columns its retained bases occupy |

The reference records are in `annotation/refs/`; the output is in
`../data/empirical/annotation/`. Both scripts need MAFFT.

*Orthoebolavirus* has no gene map: its +T *K*<sub>best</sub> is 1, so there are
no tree classes to place. No gene map was drawn for the ruminant mitogenomes.
