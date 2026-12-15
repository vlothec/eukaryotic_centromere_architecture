#!/usr/bin/env Rscript
# terminal_branch_lengths_cenpa_vs_h3.R
# Terminal branch length of every CENP-A/CENH3 and H3 sequence in the maximum-likelihood
# gene tree, the median per species and class, and a paired Wilcoxon signed-rank test of
# the per-species medians (CENP-A/CENH3 vs H3; species with at least one sequence of each).
#
# Inputs (in "CENH3 analysis.zip" of the Zenodo record, Supplementary Data 5):
#   CENH3_H3_archaea.VTG4.contree                    IQ-TREE consensus tree (1,329 tips)
#   entropy_and_groupsim/groups_cenpa_vs_h3.txt      sequence IDs of the two classes
#
# Usage: Rscript terminal_branch_lengths_cenpa_vs_h3.R <tree.contree> <groups.txt> <out_dir>
suppressPackageStartupMessages({library(ape); library(dplyr); library(tidyr)})

args     <- commandArgs(trailingOnly = TRUE)
TREE_F   <- if (length(args) >= 1) args[1] else "CENH3_H3_archaea.VTG4.contree"
GROUPS_F <- if (length(args) >= 2) args[2] else "entropy_and_groupsim/groups_cenpa_vs_h3.txt"
OUT      <- if (length(args) >= 3) args[3] else "terminal_branch"
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

tr <- read.tree(TREE_F)
tbl_vec <- setNames(tr$edge.length[match(seq_len(Ntip(tr)), tr$edge[, 2])], tr$tip.label)

grp   <- readLines(GROUPS_F)
cenpa <- strsplit(sub("^CENPA:", "", grp[grepl("^CENPA", grp)]), ",")[[1]]
h3    <- strsplit(sub("^H3:",    "", grp[grepl("^H3",    grp)]), ",")[[1]]
stopifnot(all(cenpa %in% tr$tip.label), all(h3 %in% tr$tip.label))

# one row per sequence; species = assembly prefix of the sequence name, version digits removed
tip_df <- data.frame(label = tr$tip.label, terminal_branch_length = tbl_vec, stringsAsFactors = FALSE) %>%
  mutate(tip_class = case_when(label %in% cenpa ~ "CENP-A", label %in% h3 ~ "H3", TRUE ~ NA_character_)) %>%
  filter(!is.na(tip_class)) %>%
  mutate(species_prefix = sub("\\d+$", "", sub("_.*$", "", tolower(label)))) %>%
  select(label, species_prefix, tip_class, terminal_branch_length) %>%
  arrange(tip_class, species_prefix, label)

# per-species medians, paired across the two classes
per_sp <- tip_df %>% group_by(species_prefix, tip_class) %>%
  summarise(n_seq = n(), med_tbl = median(terminal_branch_length),
            max_tbl = max(terminal_branch_length), .groups = "drop") %>%
  pivot_wider(names_from = tip_class, values_from = c(n_seq, med_tbl, max_tbl)) %>%
  filter(!is.na(`med_tbl_CENP-A`), !is.na(med_tbl_H3)) %>%
  mutate(diff_median_cenpa_minus_h3 = `med_tbl_CENP-A` - med_tbl_H3) %>%
  arrange(desc(diff_median_cenpa_minus_h3))

wt <- wilcox.test(per_sp$`med_tbl_CENP-A`, per_sp$med_tbl_H3, paired = TRUE)

is_a  <- tip_df$tip_class == "CENP-A"
stats <- data.frame(
  metric = c("n_tips_CENP-A", "n_tips_H3", "n_paired_species",
             "median_TBL_CENP-A", "median_TBL_H3", "mean_TBL_CENP-A", "mean_TBL_H3",
             "wilcoxon_V", "wilcoxon_p", "species_CENPA_gt_H3", "species_H3_gt_CENPA"),
  value  = c(sum(is_a), sum(!is_a), nrow(per_sp),
             round(median(tip_df$terminal_branch_length[is_a]), 6),
             round(median(tip_df$terminal_branch_length[!is_a]), 6),
             round(mean(tip_df$terminal_branch_length[is_a]), 6),
             round(mean(tip_df$terminal_branch_length[!is_a]), 6),
             as.numeric(wt$statistic), signif(wt$p.value, 3),
             sum(per_sp$diff_median_cenpa_minus_h3 > 0),
             sum(per_sp$diff_median_cenpa_minus_h3 < 0)))

wr <- function(x, f) write.table(x, file.path(OUT, f), sep = "\t", quote = FALSE, row.names = FALSE)
wr(tip_df, "terminal_branch_per_tip_cenpa_vs_h3.tsv")
wr(per_sp, "terminal_branch_per_species_cenpa_vs_h3.tsv")
wr(stats,  "terminal_branch_stats.tsv")
print(stats, row.names = FALSE)
