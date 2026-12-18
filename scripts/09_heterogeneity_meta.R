# Phase 6 — Cross-ancestry heterogeneity meta-analysis (H1).
# Per pair: Cochran's Q across ancestries + I². Bonferroni + BH-FDR over the
# K_universe (pairs testable in >= 2 ancestries). Primary estimator = MR-APSS
# (registration §2.10 / §5.5); IVW reported alongside as sensitivity (§3.4).
#
# Reads:
#   outputs/tables/mr_apss_estimates.csv      — PRIMARY (MR-APSS), canonical source
#   outputs/tables/mr_estimates_per_method.csv — IVW sensitivity (from R/06)

source(here::here("scripts", "utils.R"))

suppressPackageStartupMessages({
  library(metafor)
  library(data.table)
})

# Scale-aware transport classification (revised 2026-05-29).
# The original absolute |Δβ| < 0.05-per-SD threshold was LDL-SD-calibrated
# (0.05 SD LDL ≈ 4–5 mg/dL) and is a category error when applied to pairs whose
# β is an order of magnitude larger — e.g. HbA1c→T2D (β ≈ 1.3), where
# |Δβ| = 0.073 is only ~6% and trivially small. The transport verdict is
# therefore based on the SCALE-INVARIANT relative shift |Δβ|/|β_EUR| together
# with the cross-ancestry Q-test, not on a single absolute cut applied across
# pairs on different effect scales. Absolute |Δβ| is retained for reference.
REL_TRANSPORT_TIER <- 0.25   # ≥25% relative cross-ancestry shift = discrepant tier
REL_STABLE_TIER    <- 0.10   # <10% relative shift + non-sig Q = transport-stable
# A pair where BOTH arms have primary p > this is "transport-uninformative":
# no statistically detectable effect to transport, and the relative-Δβ metric
# becomes unstable near β ≈ 0 (the near-null-denominator pathology, fixed 2026-05-30).
ARM_NULL_PVAL      <- 0.10

# ---------------------------------------------------------------------------
# Primary estimator = MR-APSS. Read it from the CANONICAL mr_apss_estimates.csv,
# NOT from mr_estimates_per_method.csv — the latter is regenerated (and
# MR-APSS-stripped) by R/06, so its MR-APSS rows depend on R/05-vs-R/06 run
# order. Reading the canonical file makes the H1 primary test reproducible
# regardless of run order (bug fixed 2026-05-29: R/09 had silently fallen back
# to IVW whenever R/06 ran after R/05). IVW is read as a labelled sensitivity.
# ---------------------------------------------------------------------------
apss_path <- file.path(paths$outputs_tables, "mr_apss_estimates.csv")
mr_path   <- file.path(paths$outputs_tables, "mr_estimates_per_method.csv")
if (!file.exists(apss_path)) stop("MR-APSS estimates not found. Run R/05 first.")
if (!file.exists(mr_path))   stop("Per-method MR estimates not found. Run R/06 first.")

strip_anc <- function(x) sub("_(EUR|EAS|AFR)$", "", x)

primary_dt <- fread(apss_path)[, .(pair, ancestry, b, se, pval, nsnp,
                                   pair_outcome = strip_anc(pair))]
sens_dt    <- fread(mr_path)[method == "Inverse variance weighted",
                             .(pair, ancestry, b, se, pval, nsnp,
                               pair_outcome = strip_anc(pair))]

# H1 testing universe = pairs analysable in >= 2 ancestries, DEFINED by the
# primary estimator (MR-APSS). Guard against silent IVW fallback: if a pair is
# cross-ancestry-testable on IVW but lacks MR-APSS in >= 2 ancestries, STOP.
prim_universe <- primary_dt[, .N, by = pair_outcome][N >= 2, pair_outcome]
sens_universe <- sens_dt[,    .N, by = pair_outcome][N >= 2, pair_outcome]
missing_primary <- setdiff(sens_universe, prim_universe)
if (length(missing_primary)) {
  stop(sprintf(paste0(
    "H1 primary estimator (MR-APSS) missing for cross-ancestry-testable pair(s): %s.\n",
    "Refusing to fall back to IVW silently. Re-run R/05 for these pairs, or — if ",
    "MR-APSS is legitimately unavailable in an ancestry arm (e.g. < 10 instruments ",
    "per §3.3) — choose the primary estimator explicitly before re-running R/09."),
    paste(missing_primary, collapse = ", ")))
}

# Closed-form pairwise Cochran's Q (k=2): Q=(b1-b2)^2/(se1^2+se2^2) ~ chi2(1);
# I2 = max(0,(Q-1)/Q). With k>=3: metafor::rma with categorical ancestry moderator.
compute_hetero <- function(sub_dt) {
  k <- nrow(sub_dt)
  if (k == 2) {
    b1 <- sub_dt$b[1]; b2 <- sub_dt$b[2]
    s1 <- sub_dt$se[1]; s2 <- sub_dt$se[2]
    Q <- (b1 - b2)^2 / (s1^2 + s2^2)
    Q_pval <- pchisq(Q, df = 1, lower.tail = FALSE)
    I2 <- max(0, (Q - 1) / Q * 100)
    test_kind <- "Pairwise Q (k=2)"
  } else {
    rma_out <- tryCatch(
      metafor::rma(yi = sub_dt$b, sei = sub_dt$se,
                   mods = ~ factor(sub_dt$ancestry),
                   method = "REML", control = list(maxiter = 200)),
      error = function(e) NULL)
    if (is.null(rma_out)) return(NULL)
    Q <- rma_out$QE; Q_pval <- rma_out$QEp; I2 <- rma_out$I2
    test_kind <- "Moderator Q (k>=3)"
  }
  # Scale-invariant shift relative to EUR (fallback: largest-magnitude arm).
  eur_b <- sub_dt$b[sub_dt$ancestry == "EUR"]
  ref_b <- if (length(eur_b) == 1L) eur_b else sub_dt$b[which.max(abs(sub_dt$b))]
  abs_dbeta <- max(abs(sub_dt$b - ref_b))
  rel_dbeta <- if (is.finite(ref_b) && ref_b != 0) abs_dbeta / abs(ref_b) else NA_real_
  list(k = k, test_kind = test_kind, Q = Q, Q_pval = Q_pval, I2 = I2,
       abs_dbeta = abs_dbeta, rel_dbeta_pct = 100 * rel_dbeta,
       # min_arm_pval = the MOST significant arm's p; if even that exceeds
       # ARM_NULL_PVAL, BOTH arms are statistically null => uninformative.
       min_arm_pval = min(sub_dt$pval))
}

hetero_rows <- list()
for (po in sort(prim_universe)) {
  prim <- compute_hetero(primary_dt[pair_outcome == po][order(ancestry)])
  if (is.null(prim)) {
    cat(sprintf("Skip %s — primary (MR-APSS) metafor::rma failed.\n", po)); next
  }
  sens_sub <- sens_dt[pair_outcome == po][order(ancestry)]
  sens <- if (nrow(sens_sub) >= 2) compute_hetero(sens_sub) else NULL

  hetero_rows[[length(hetero_rows) + 1]] <- data.table(
    pair                  = po,
    n_ancestries          = prim$k,
    primary_estimator     = "MR-APSS",
    test_kind             = prim$test_kind,
    Cochran_Q             = prim$Q,
    Cochran_Q_pval        = prim$Q_pval,
    I2_pct                = prim$I2,
    abs_dbeta             = prim$abs_dbeta,
    rel_dbeta_pct         = prim$rel_dbeta_pct,
    min_arm_pval_primary  = prim$min_arm_pval,
    # IVW sensitivity (manuscript §3.4 reports primary + sensitivity together).
    sensitivity_estimator = "Inverse variance weighted",
    Cochran_Q_IVW         = if (!is.null(sens)) sens$Q             else NA_real_,
    Cochran_Q_pval_IVW    = if (!is.null(sens)) sens$Q_pval        else NA_real_,
    I2_pct_IVW            = if (!is.null(sens)) sens$I2            else NA_real_,
    abs_dbeta_IVW         = if (!is.null(sens)) sens$abs_dbeta     else NA_real_,
    rel_dbeta_pct_IVW     = if (!is.null(sens)) sens$rel_dbeta_pct else NA_real_,
    min_arm_pval_IVW      = if (!is.null(sens)) sens$min_arm_pval  else NA_real_
  )
}

hetero_dt <- rbindlist(hetero_rows)

# Multiple testing on the PRIMARY (MR-APSS) Q p-values across K_universe.
hetero_dt[, pval_Bonferroni := pmin(Cochran_Q_pval * .N, 1)]
hetero_dt[, pval_BH := p.adjust(Cochran_Q_pval, method = "BH")]
hetero_dt[, sig_at_Bonferroni_05 := pval_Bonferroni < 0.05]
hetero_dt[, sig_at_BH_05         := pval_BH < 0.05]

# Scale-aware transport verdict — relative shift + Q-test on the PRIMARY estimator.
# Hierarchy: "uninformative" first (both arms null in the primary => no effect to
# transport, and the rel-Δβ metric is unstable near β ≈ 0), then discrepant /
# stable / conditional on the survivors.
hetero_dt[, transport_verdict := fifelse(
  min_arm_pval_primary > ARM_NULL_PVAL,
  "transport-uninformative",
  fifelse(sig_at_Bonferroni_05 & rel_dbeta_pct >= 100 * REL_TRANSPORT_TIER,
          "transport-discrepant",
          fifelse(Cochran_Q_pval > 0.10 & rel_dbeta_pct < 100 * REL_STABLE_TIER,
                  "transport-stable", "transport-conditional")))]

out_path <- file.path(paths$outputs_tables, "heterogeneity_meta.csv")
fwrite(hetero_dt, out_path)
cat(sprintf("Wrote %d heterogeneity rows to %s\n", nrow(hetero_dt), out_path))

cat("\n=== H1 cross-ancestry heterogeneity — PRIMARY = MR-APSS (registration §2.10) ===\n")
print(hetero_dt[order(-I2_pct),
      .(pair, n_ancestries, test_kind, Cochran_Q, Cochran_Q_pval, I2_pct,
        rel_dbeta_pct, transport_verdict)])
cat("\n=== IVW sensitivity (reported alongside per manuscript §3.4) ===\n")
print(hetero_dt[order(-I2_pct_IVW),
      .(pair, Cochran_Q_IVW, Cochran_Q_pval_IVW, I2_pct_IVW, rel_dbeta_pct_IVW)])

n_sig_bonf <- sum(hetero_dt$sig_at_Bonferroni_05, na.rm = TRUE)
n_sig_bh   <- sum(hetero_dt$sig_at_BH_05, na.rm = TRUE)
n_total    <- nrow(hetero_dt)
cat(sprintf("\nK_universe = %d pair(s) testable in >= 2 ancestries.\n", n_total))
cat(sprintf("H1 (primary, MR-APSS): %d / %d pairs sig at Bonferroni 0.05 (support needs >= 2)\n",
            n_sig_bonf, n_total))
cat(sprintf("Sensitivity: %d / %d pairs sig at BH-FDR 0.05\n", n_sig_bh, n_total))
cat("\nGenerate per-pair ancestry-comparison forest plots in R/10_make_figures.R.\n")
