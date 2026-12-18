# Immune Conditions/Biomarkers and Social Isolation

Date Edited: 17/12/2026
Written By: Ellen Martin (e.martin@yale.edu)

### File Structure and Directories:
- AoU: contains scripts and documentation relevant to AoU processing **needs updating** 
- cluster scripts: contain scripts specifically for submission to Yale's SLURM cluster
    - `finngen_cluster_scripts`: scripts for cleaning and running LDSC on R12 FinnGen traits (not used for main project)
    - `already_munged_ldsc`: scripts for running LDSC on already munged traits (used as sanity check and expected genetic correlations)
    - `generic_ldsc_cluster`: scripts for cleaning sumstats from various sources and running LDSC against loneliness exposure (buggy - haven't fixed)
    - `metal_ldsc_pipeline`: scripts for preparing traits for METAL, cleaning sumstats, and combining for LDSC analysis
    - `twosamplemr_all_sources`: scripts for running two sample mr at stringent (genome-wide) and relaxed (5e-6) isntrument thresholds, bidirectionally for trait pairs showing evidence of indirect effects from mediation analyses. This also runs leave-one-out, Cochran's Q and Egger Intercept.
    - `mr_presso`: runs PRESSO outlier sensitivity analyses for all pairs
    - `mrlap`: MR-lap analyses for all pairs
    - `cause_analysis`: CAUSE analysis for all pairs
    - `lcv_analysis`: LCV analysis for all pairs (but just unidirectional)
    - `prscs`: PRS-CS on chromosomes 1-22 for Pan-UKB Loneliness

- functions: various custom R functions which may be used in cluster scripts/general sanity scripts
- R: contains environment set-up for work within the R interactive app on Yale's HPC 
- extra_scripts: contains other scripts from other projects that may be useful (for implementing MR, LDSC heatmaps etc)

### Analytic Pipeline:
0) First, run `0_init.R` to initialize the R environment after activating the `immune.Rproj`
1a) then run SLURM jobs to clean population-level summary statistics from the GWAS_sumstats_sources google sheet
1b) Simultaneously (if you want) run METAL to combine biomarker measures (e.g., monocytes PanUKB + monocytes FinnGen)
2a) check quality of SLURM cleaning using `2_check_sumstats_deep.R`, which should return which sumstats need double-checking, and which are good to go!
2b) Check quality of METAL analysis and readiness for LDSC
3) build munge manifest once sumstats look good (gets correct Ns) - for both METAL and PRIMARY traits (`3_build_munge_manifest.R`)
4) Munge all traits (in `metal_ldsc_pipeline/munging/submit_munge.sh`)
5) Diagnose any munge errors (`4_diag_munge.R`) and get qc munge logs (`5_qc_mung_logs.R`)
6) Run LDSC rg and LDSC h2 for specific combinations (loneliness + psych; loneliness + biomarkers; loneliness + immune conditions; loneliness + covariates) - in `metal_ldsc_pipeline/ldsr/submit_ldsr_rg.sh`.
    This script takes a manifest (pointing to munged file locations), which can be edited to remove or add traits to be included in ldsr. For this project, I separately did the covariates and the primary traits. 
7) Generate rg overlap heatmpas (`6_plot_rg_heatmap.R`) and make tidy sample size tables with h2 estimates (`7_make_n_h2_table.R`). Again, this can be done separately by specifying groups of traits in the .txt files. 
8) GenomicSEM (regenerate LDSC using GenomicSEM package to get joint estimate - `genomic_sem/submit_gsem_ldsc.sh`) - uses munged data, stores data in `results/genomic_sem`
9) Interactive GenomicSEM (multivariate models to compare with observational analyses + mediation models) - `8_gsem_loneliness.Rmd`, uses the LDSCCovstruc output from the ldsc slurm job, relies on two helper functions, `genomicsem_1_interactive.R` and `genomicsem_2_mediation.R`
10) Interactive TwoSampleMR (with stringent 5e-8 and relaxed 5e-6 p-val thresholds, Egger, Cochran's Q, LOO, other MR methods and USING METAL LONELINESS) - `9_mr_loneliness_metal.Rmd`, uses cleaned sumstats, results in `results/two_sample_mr/bidirectional_all_sources`
11) Cluster MR PRESSO (in `cluster scripts/mr_presso`), run using `submit_mrpresso_all_pairs.sh`, results in `immune/results/two_sample_mr/presso_all_sources_5e8`, all as rds, and combined in `9_mr_loneliness_metal.Rmd`. There is a separate script for the added runs of neutrophils, which is also combined in the R markdown. 
12) Cluster CAUSE (in `cluster scripts/cause_analysis`) run using `submit_cause_pairs_sequential.sh` in BASH, which then queues `submit_cause_all_pairs_matched.sh`. Same procedure for neutrophils. 
13) Cluster LCV: before running the script in the cluster, first run `11_lcv_precheck.R` (and neutrophils in `11a`), which prepares and formats files (harmonized data + pair names) for LCV. Then we can run LCV in `cluster scripts/lcv_analysis`, and combine results again using the `9_mr_loneliness_metal.Rmd` markdown to present everything in a unified markdown, rendered as HTML. 
14) OneSampleMR: These analyses are conducted externally, in the AoU Workbench environment, but preparation is done here using `0_PRSCS_preparation.Rmd`, which lifts Pan-UKB loneliness to the same build as the AoU data (GrCh37 to GrCh38), defines and verifies reference paths for the lifting and for PRS-CS, and checks coverage. IT also then does a test run on Chr1 and Chr22, before submitting to the cluster (in cluster scripts/prscs) as a job for Chr2-21. We also do qc-ing before exporting weights, which are available in `results/prscs/panukb_loneliness/panukb_loneliness_prscs_GRCh38.tsv`
15) OneSampleMR and PRS in AoU Workbench

#### Loneliness METAL
- PanUKB and AoU Loneliness were combined using the StdErr scheme within METAL
- in `cluster scripts/loneliness_metal`, run `prepare_loneliness_metal.R`, `submit_loneliness_metal_only.sh`, and `rerun_loneliness_metal_only.R`

#### Results
- results are stored in `immune/results`, with external analyses from the All of Us Workbench available in `observational_AoU`
- OneSampleMR results are available in `results/one_sample_mr/AoU_results`
- All results in tabular format are available in the Supplementary Material Sheet. 

### Other Scripts
- `0_basophils_rg_sanity.R` is used to check the genetic correlation between PanUKB and FinnGen basophil count (measured differently) to assess suitability of METAL
- `01_preprocess_sumstats.R` is another sanity check used to get the column names in the different datasets, which then informs the way the batch/generic cleaning script works
- `0_combine_pesso.R` is a script used to combine the results from MR PRESSO analyses, run through the terminal. The data being combined are in `results/two_sample_mr/presso`


### Script Info

`2_check_sumstats_deep.R`

- quantifies: 
    - (i) variant ID integrity, including the proportion of rsID-formatted identifiers, duplicate rsIDs into position conflicts, multi-allelic sites, and identical rows; 
    - (ii) allele integrity (proportion of valid ACGT allele pairs; A1 = A2 rows); 
    - (iii) allele frequency validity (proportion outside (0,1)); 
    - (iv) internal consistency of signed statistics, testing Z = BETA/SE (≥ 95% agreement required) and the correlation between |Z| and the inverse-normal-transformed P-value (≥ 0.95 required); 
    - (v) P-value range validity; 
    - (vi) coordinate plausibility against GRCh37 chromosome lengths to detect genome-build mismatches;
    - (vii) sample-size distribution, including effective sample size Neff = 4/(1/N_case + 1/N_control) for case–control phenotypes.

Issues are classified as action-level (blocking munging until resolved) or informational (expected for whole-genome sources and handled by munging); phenotypes with no action-level flags were registered as QC-passed

### Data Pathways
- `gpfs/gibbs/scratch/` now contains raw sumstats, meta-analyzed and munged summary statistics (moved from vast which Yale is deleting)
  - there is a copy of the data not on scratch storage, here: `/vast/palmer/pi/polimanti/ellen_m/immune_data`
- `/vast/palmer/pi/polimanti/ellen_m/immune` is the main project directory, with main scripts and results


