#!/usr/bin/env Rscript
# 40d_transition_rates_3state.R
# Fitted transition rates (per My) of the 3-state Mk models (H / Sat / Trans; Mixed and
# Unknown species pruned) for the full tree, Metazoa and Viridiplantae. Companion to
# 40b_all_models_3state.R (model comparison); same inputs and same tree handling.
# The ARD_irrevH rows are the rates shown in the transition diagrams.
#
# Run from the 02_asr directory (needs inputs/<dataset>/branch_symbol_anno.tsv and
# inputs/<dataset>/tree_renamed.nw).
# Usage: Rscript 40d_transition_rates_3state.R [out.tsv]
suppressPackageStartupMessages({library(ape); library(phytools); library(dplyr)})

args  <- commandArgs(trailingOnly = TRUE)
OUT_F <- if (length(args) >= 1) args[1] else "outputs/all_models_3state/transition_rates_3state.tsv"

states3 <- c("H", "Sat", "Trans")
map3    <- c(Holocentric = "H", Satellite = "Sat", Transposon = "Trans")   # everything else -> NA
dsl     <- c(full_chronos_correlated = "Full tree",
             metazoa_chronos_correlated = "Metazoa",
             viridiplantae_chronos_correlated = "Viridiplantae")

load3 <- function(ds) {
  ann <- read.delim(file.path("inputs", ds, "branch_symbol_anno.tsv"), stringsAsFactors = FALSE)
  colnames(ann)[c(1, 8)] <- c("tip", "architecture")
  tr <- read.tree(file.path("inputs", ds, "tree_renamed.nw"))
  # the tree labels daTanVulg as hap2, the annotation as hap1
  tr$tip.label <- sub("daTanVulg1.hap2.1", "daTanVulg1.hap1.1", tr$tip.label, fixed = TRUE)
  tr <- midpoint.root(tr); tr <- multi2di(tr, random = FALSE)
  ch <- factor(map3[ann$architecture[match(tr$tip.label, ann$tip)]], levels = states3)
  names(ch) <- tr$tip.label
  kp <- !is.na(ch); tr <- drop.tip(tr, tr$tip.label[!kp])
  ch <- factor(as.character(ch[kp]), levels = states3); names(ch) <- tr$tip.label
  list(tree = tr, char = ch, n = length(ch))
}

mk_ard <- function() {
  dm <- matrix(0L, 3, 3, dimnames = list(states3, states3)); k <- 1L
  for (i in states3) for (j in states3) if (i != j) { dm[i, j] <- k; k <- k + 1L }
  dm
}
mk_irrevH <- function() { dm <- mk_ard(); dm["H", "Sat"] <- 0L; dm["H", "Trans"] <- 0L; dm }
models <- list(ER = "ER", SYM = "SYM", ARD = "ARD", ARD_irrevH = mk_irrevH())

rows <- list()
for (ds in names(dsl)) {
  dat <- load3(ds)
  for (mn in names(models)) {
    fit <- fitMk(dat$tree, dat$char, model = models[[mn]], states = states3, control = list(maxit = 3000))
    Q <- as.Qmatrix(fit)
    for (i in states3) for (j in states3) if (i != j && Q[i, j] > 1e-9)
      rows[[length(rows) + 1]] <- data.frame(dataset = dsl[ds], model = mn, n = dat$n, from = i, to = j,
                                             rate_per_My = round(Q[i, j], 6), stringsAsFactors = FALSE)
  }
}
tab <- bind_rows(rows)
dir.create(dirname(OUT_F), showWarnings = FALSE, recursive = TRUE)
write.table(tab, OUT_F, sep = "\t", quote = FALSE, row.names = FALSE)
print(tab %>% filter(model == "ARD_irrevH"), row.names = FALSE)
