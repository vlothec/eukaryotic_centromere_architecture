# DToL centromere phylogenomics

Core analyses for the Darwin Tree of Life centromere-evolution study (325 species): a
time-calibrated species tree and, on it, centromere-architecture evolution, CENP-A/CENH3
conservation, satellite-DNA similarity decay, and the phylogenetic signal of centromere and
genome traits.

The input and output tables of these analyses are deposited at Zenodo
(https://zenodo.org/records/24087910): `Phylogeny.zip` (Supplementary Data 6) and
`CENH3 analysis.zip` (Supplementary Data 5).

Only the essential scripts are kept here. The full analysis repository, with every figure
and intermediate table, is at https://github.com/jacgonisa/DToL_phylogenomics

External tools (not included): FastSpeciesTree; groupsim-py3
(https://github.com/jacgonisa/groupsim-py3); entropia-msa
(https://github.com/jacgonisa/entropia-msa). Scripts keep their original file paths —
edit the paths at the top of each to run.

## 01 — Species tree & calibration

325-species tree from FastSpeciesTree, time-calibrated with `ape::chronos`
(correlated rates, λ = 0.1) using 62 TimeTree constraints.
Run: `fetch_timetree_ci.py` → `make_calibration_table_64_325sp.R` →
`calibrate_chronos_correlated_325sp.R`. Model choice is benchmarked against TimeTree in
`plot_calibration_combined_benchmark_publication_325sp.R`.

`chronos` starts from random values and no seed was set, so a re-run gives the same
penalised likelihood but node ages that differ slightly from the deposited tree. Use the
deposited tree (`species_tree_325sp_chronos_lambda01_62cal.nwk`) to reproduce the analyses
below.

![calibrated tree](01_species_tree_calibration/figures/centromere_annotation_tree_FASTSPECIES_325sp_chronos_lambda01_62points.png)

## 02 — Architecture ancestral-state reconstruction

Mk models of centromere-architecture evolution across the tree, testing whether states
cycle between satellite- and transposon-based centromeres (the α–ω hypothesis). Uses
`phytools`.

The model comparison reported in the paper uses three states (holocentric, satellite,
transposon; species with mixed or unknown architecture are pruned, leaving 277 species):
`40b_all_models_3state.R` (chronos tree; full tree, Metazoa, Viridiplantae),
`40c_all_models_3state_mcmctree.R` (same on the MCMCTree-dated tree) and
`40d_transition_rates_3state.R` (fitted transition rates). Pruning removes tips only: the
dated tree is not re-estimated, and the topology and divergence times among the remaining
species are unchanged. `00_prepare_inputs.R` writes the per-dataset input folders
(`inputs/<dataset>/tree_renamed.nw` and `branch_symbol_anno.tsv`) that these scripts read.

![transition rates](02_architecture_ASR/figures/flow_diagrams_3state_ARD_irrevH.png)

## 03 — CENP-A/CENH3 conservation

How the centromeric histone CENP-A/CENH3 differs from canonical H3: per-column entropy
(`split_entropy_325sp.py`, via entropia-msa) and GroupSim specificity-determining
positions (`run_groupsim_325sp.py` and the clade-weighted
`run_groupsim_cenpa_h3_clade_325sp.py`, via groupsim-py3). The same GroupSim comparison
between CENP-A/CENH3 of species with satellite-based and transposon-based centromeres is in
`run_groupsim_sat_trans_325sp.py` and the clade-weighted
`run_groupsim_sat_trans_weighted_325sp.py`. Terminal branch lengths of CENP-A/CENH3 and H3
in the gene tree, and the paired Wilcoxon test on per-species medians, are computed by
`terminal_branch_lengths_cenpa_vs_h3.R`.

![entropy](03_cenpa_conservation/figures/panel_CD_entropy_combined_325sp.png)
![groupsim](03_cenpa_conservation/figures/groupsim_gap085_with_helices.png)

## 04 — Satellite similarity decay

Satellite sequence similarity against species divergence time, and its half-life.
Run: `sample_satellite_repeats.py` (sample up to 1,000 repeats per species from the
centromeric satellite families) → `seqsim_blastn_melters_325sp.py` (all-vs-all BLASTN;
species with at least 50 sampled repeats) → `halflife_chronos_correlated_325sp.py`
(node-averaged exponential fit per clade).

![decay](04_satellite_decay/figures/seqsim_halflife_chronos_correlated_325sp.png)

## 05 — Phylogenetic signal of centromere and genome traits

Pagel's λ for each trait (regimentation, HOR score, satellite GC, genome GC, monomer length,
genome size, chromosome number, total satellite length) on the dated tree:
`pagels_lambda_per_trait.R` (`geiger::fitContinuous`, λ bounded to [0, 1], profile-likelihood
95% confidence intervals, likelihood-ratio test against λ = 0). Inputs are the dated tree
and `pagel/centromere_trait_table_325sp.tsv` from `Phylogeny.zip`.
