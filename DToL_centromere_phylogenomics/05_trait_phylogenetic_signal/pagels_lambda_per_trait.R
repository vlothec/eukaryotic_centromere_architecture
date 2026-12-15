#!/usr/bin/env Rscript
# pagels_lambda_per_trait.R
# Phylogenetic signal (Pagel's lambda) of each per-species centromere / genome trait
# on the dated 325-species tree.
#
#   ML estimate      geiger::fitContinuous(model = "lambda"), lambda bounded to [0, 1]
#   cross-check      nlme::gls(y ~ 1, correlation = ape::corPagel(...), method = "ML")
#   95% CI           profile likelihood: lambda within qchisq(0.95, 1)/2 = 1.92 logL units
#                    of the maximum, truncated at 0 and 1
#   test of signal   likelihood-ratio test against lambda = 0 (chi-square, 1 d.f.)
#
# log10-transformed before fitting: satellite monomer length, genome size,
# chromosome number, total satellite length. GC content, regimentation and HOR score
# are used untransformed. For species with more than one centromeric satellite family the
# trait table holds the values of the dominant (highest copy number) family; regimentation
# and HOR score are NA for holocentric species.
#
# Inputs (both in Phylogeny.zip of the Zenodo record, Supplementary Data 6):
#   species_tree_325sp_chronos_lambda01_62cal.nwk
#   pagel/centromere_trait_table_325sp.tsv
#
# Usage: Rscript pagels_lambda_per_trait.R <tree.nwk> <trait_table.tsv> <out.tsv>
suppressPackageStartupMessages({library(ape); library(geiger); library(nlme)})

args    <- commandArgs(trailingOnly = TRUE)
TREE_F  <- if (length(args) >= 1) args[1] else "species_tree_325sp_chronos_lambda01_62cal.nwk"
TRAIT_F <- if (length(args) >= 2) args[2] else "pagel/centromere_trait_table_325sp.tsv"
OUT_F   <- if (length(args) >= 3) args[3] else "pagels_lambda_per_trait.tsv"

TRAITS <- c("regi", "hor", "sat_gc", "genome_gc", "mono_len_bp", "genome_mb", "chr_n", "sat_totbp")
LOG10  <- c("mono_len_bp", "genome_mb", "chr_n", "sat_totbp")
CRIT   <- qchisq(0.95, 1) / 2

tr <- read.tree(TREE_F)
tr$tip.label <- tolower(sub("\\.(fa|fasta)$", "", tr$tip.label))   # trait table labels are lower case
tab <- read.delim(TRAIT_F, stringsAsFactors = FALSE)
miss <- setdiff(tab$label, tr$tip.label)
if (length(miss)) { warning("not in tree, dropped: ", paste(miss, collapse = ", ")); tab <- tab[!tab$label %in% miss, ] }

# log-likelihood of Brownian motion on the lambda-transformed tree, for a fixed lambda
# (root state and sigma^2 at their ML values)
loglik_lambda <- function(lam, C, y) {
  n <- length(y); Cl <- C * lam; diag(Cl) <- diag(C)
  Ci <- solve(Cl); one <- rep(1, n)
  mu <- as.numeric((t(one) %*% Ci %*% y) / (t(one) %*% Ci %*% one))
  r  <- y - mu; s2 <- as.numeric((t(r) %*% Ci %*% r) / n)
  as.numeric(-0.5 * (n * log(2 * pi) + as.numeric(determinant(s2 * Cl, logarithm = TRUE)$modulus) + n))
}
profile_ci <- function(C, y, lam_hat, logL) {
  f  <- function(l) loglik_lambda(l, C, y) - (logL - CRIT)
  lo <- if (f(0) >= 0) 0 else tryCatch(uniroot(f, c(0, lam_hat))$root, error = function(e) NA)
  hi <- if (f(1) >= 0) 1 else tryCatch(uniroot(f, c(lam_hat, 1))$root, error = function(e) NA)
  c(lo = lo, hi = hi)
}

rows <- lapply(TRAITS, function(nm) {
  v <- setNames(tab[[nm]], tab$label); v <- v[is.finite(v)]
  if (nm %in% LOG10) v <- log10(v)
  phy <- keep.tip(tr, names(v)); v <- v[phy$tip.label]

  fc  <- fitContinuous(phy, v, model = "lambda", bounds = list(lambda = c(0, 1)))
  lam <- fc$opt$lambda; lnL <- fc$opt$lnL

  d <- data.frame(y = as.numeric(v)); rownames(d) <- names(v)
  lam_gls <- tryCatch({
    g <- gls(y ~ 1, data = d, correlation = corPagel(0.3, phy, fixed = FALSE), method = "ML")
    as.numeric(coef(g$modelStruct$corStruct, unconstrained = FALSE))
  }, error = function(e) NA)

  C   <- vcv(phy)
  ci  <- profile_ci(C, v, lam, lnL)
  ll0 <- loglik_lambda(1e-8, C, v)
  LR  <- 2 * (lnL - ll0)
  cat(sprintf("%-12s n=%d  lambda=%.3f  (gls %.3f)\n", nm, length(v), lam, lam_gls))
  data.frame(trait = nm, n = length(v),
             lambda = round(lam, 3), lambda_lo95 = round(ci["lo"], 3), lambda_hi95 = round(ci["hi"], 3),
             lambda_gls_xval = round(lam_gls, 3), logL = round(lnL, 3), logL_lambda0 = round(ll0, 3),
             LR_chisq = round(LR, 3), P_value = signif(pchisq(LR, 1, lower.tail = FALSE), 3),
             row.names = NULL, stringsAsFactors = FALSE)
})
out <- do.call(rbind, rows)
write.table(out, OUT_F, sep = "\t", quote = FALSE, row.names = FALSE)
cat("Wrote", OUT_F, "\n")
