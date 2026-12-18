# 22 — Post-hoc re-test of the urate -> gout cross-ancestry contrast with an
# ancestry-MATCHED East Asian exposure GWAS (BioBank Japan serum uric acid,
# Sakaue 2021, GCST90018757, N = 129,405), East Asian LD clumping, and the
# registered Steiger filter. Not pre-registered; written 2026-12-18 as a
# go / no-go test of the headline finding.
#
# Both exposures are put on a per-SD scale (BBJ is rank-inverse-normal already;
# CKDGen is in mg/dL and is divided by the trait SD implied by its own summary
# statistics) so the two arms are comparable.
#
# Run from project root:  Rscript scripts/22_urate_matched_eas.R

source(here::here("scripts", "utils.R"))
suppressPackageStartupMessages({
  library(TwoSampleMR); library(data.table); library(ieugwasr)
})
set.seed(64)


out_dir <- paths$outputs_tables
cache   <- file.path(paths$processed, "r18_cache")
dir.create(cache, showWarnings = FALSE)

# ---------------------------------------------------------------- exposures
read_bbj <- function() {
  f <- file.path(paths$exposures, "BBJ_Sakaue2021/GCST90018757.h.tsv.gz")
  raw <- fread(f, select = c("chromosome", "effect_allele", "other_allele", "beta",
                             "standard_error", "effect_allele_frequency",
                             "p_value", "rsid"))
  data.table(SNP = raw$rsid, CHR = raw$chromosome,
             EA = toupper(raw$effect_allele), NEA = toupper(raw$other_allele),
             EAF = as.numeric(raw$effect_allele_frequency),
             BETA = as.numeric(raw$beta), SE = as.numeric(raw$standard_error),
             P = as.numeric(raw$p_value), N = 129405L)[grepl("^rs[0-9]+$", SNP)]
}
cached <- function(name, fun) {
  p <- file.path(cache, paste0(name, ".rds"))
  if (file.exists(p)) return(readRDS(p))
  x <- fun(); saveRDS(x, p); x
}
bbj <- cached("exp_bbj", read_bbj)
ckd <- cached("exp_ckd_eur", function() read_sumstats(file.path(
  paths$exposures,
  "CKDGen_Tin2019/urate_chr1_22_LQ_IQ06_mac10_EA_60_prec1_nstud30_summac400_rsid.txt.gz"),
  "CKDGen_Tin2019"))
cat(sprintf("BBJ urate: %d variants; CKDGen EUR urate: %d variants\n", nrow(bbj), nrow(ckd)))

# Trait SD implied by the summary statistics: SE * sqrt(2 p (1-p) N).
implied_sd <- function(d) {
  x <- d[!is.na(EAF) & EAF > 0.05 & EAF < 0.95 & !is.na(N) & N > 0.9 * max(N, na.rm = TRUE)]
  median(x$SE * sqrt(2 * x$EAF * (1 - x$EAF) * x$N), na.rm = TRUE)
}
sd_bbj <- implied_sd(bbj); sd_ckd <- implied_sd(ckd)
cat(sprintf("Implied trait SD: BBJ %.3f (expect ~1, inverse-normal); CKDGen EUR %.3f (mg/dL)\n",
            sd_bbj, sd_ckd))
ckd[, `:=`(BETA = BETA / sd_ckd, SE = SE / sd_ckd)]   # CKDGen now per SD

# ------------------------------------------------------------- instruments
bim <- list(
  EAS = fread(file.path(paths$ld_panels, "1000G_EAS/1000G_EAS.bim"),
              col.names = c("CHR", "SNP", "cm", "BP", "A1", "A2")),
  EUR = fread(file.path(paths$ld_panels, "1000G_EUR/1000G_EUR.bim"),
              col.names = c("CHR", "SNP", "cm", "BP", "A1", "A2")))
# Greedy LD clumping done in R straight from the 1000G PLINK .bed (the bundled
# PLINK binary does not run on this machine). Same rule as plink --clump:
# take the most significant variant, drop everything within the window whose
# r2 with it is >= the threshold, repeat.
read_bed_snps <- function(anc, idx) {
  pre <- file.path(paths$ld_panels, sprintf("1000G_%s/1000G_%s", anc, anc))
  n <- nrow(fread(paste0(pre, ".fam"), header = FALSE)); bps <- ceiling(n / 4)
  con <- file(paste0(pre, ".bed"), "rb"); on.exit(close(con))
  magic <- readBin(con, "raw", 3)
  stopifnot(all(as.integer(magic) == c(108L, 27L, 1L)))
  map <- c(2, NA, 1, 0)   # 00 hom A1, 01 missing, 10 het, 11 hom A2
  G <- matrix(NA_real_, n, length(idx))
  for (k in seq_along(idx)) {
    seek(con, 3 + (idx[k] - 1) * bps)
    b <- as.integer(readBin(con, "raw", bps))
    two <- rbind(b %% 4, (b %/% 4) %% 4, (b %/% 16) %% 4, (b %/% 64) %% 4)
    G[, k] <- map[as.vector(two)[seq_len(n)] + 1]
  }
  G
}
r_clump <- function(snps, pvals, anc, kb = 10000, r2 = 0.001) {
  b <- bim[[anc]]
  d <- data.table(SNP = snps, P = pvals)
  d[, idx := match(SNP, b$SNP)]
  d[, `:=`(CHR = b$CHR[idx], BP = b$BP[idx])]
  kept <- character(0)
  for (ch in sort(unique(d$CHR))) {
    x <- d[CHR == ch][order(P)]
    G <- read_bed_snps(anc, x$idx)
    for (j in seq_len(ncol(G))) G[is.na(G[, j]), j] <- mean(G[, j], na.rm = TRUE)
    mono <- apply(G, 2, sd) == 0
    x <- x[!mono]; G <- G[, !mono, drop = FALSE]
    alive <- rep(TRUE, nrow(x))
    for (i in seq_len(nrow(x))) {
      if (!alive[i]) next
      kept <- c(kept, x$SNP[i])
      cand <- which(alive & seq_len(nrow(x)) > i & abs(x$BP - x$BP[i]) <= kb * 1000)
      if (length(cand)) {
        rr <- as.vector(cor(G[, i], G[, cand, drop = FALSE]))^2
        alive[cand[rr >= r2]] <- FALSE
      }
    }
  }
  kept
}

clump <- function(d, anc, tag) {
  p <- file.path(cache, sprintf("inst_%s.rds", tag))
  if (file.exists(p)) return(readRDS(p))
  g <- d[!is.na(P) & P < 5e-8 & !is.na(EAF) & pmin(EAF, 1 - EAF) >= 0.01 &
           SNP %in% bim[[anc]]$SNP]
  g <- g[!duplicated(SNP)]
  g[P == 0, P := 1e-300]
  cat(sprintf("[%s] %d GWS variants on the %s panel\n", tag, nrow(g), anc))
  keep <- r_clump(g$SNP, g$P, anc)
  g <- g[SNP %in% keep]
  g[, F_stat := (BETA / SE)^2]
  g <- merge(g, bim[[anc]][, .(SNP, BP37 = BP)], by = "SNP")
  cat(sprintf("[%s] %d independent instruments (r2<0.001, 10 Mb, %s LD); median F %.1f\n",
              tag, nrow(g), anc, median(g$F_stat)))
  saveRDS(g, p); g
}
inst_eas <- clump(bbj, "EAS", "BBJ_URATE_EAS")
inst_eur <- clump(ckd, "EUR", "CKDGen_URATE_EUR")
fwrite(inst_eas, file.path(paths$processed, "instruments_BBJ_URATE_EAS.csv"))
fwrite(inst_eur, file.path(paths$processed, "instruments_CKDGen_URATE_EUR_plinkclump.csv"))

# ---------------------------------------------------------------- outcomes
need <- unique(c(inst_eas$SNP, inst_eur$SNP))
read_out <- function(name, path, tag) cached(paste0("out_", name), function() {
  if (!file.exists(path)) return(NULL)
  d <- read_sumstats(path, tag)
  d[SNP %in% need]
})
G <- paths$outcomes
outs <- list(
  EAS_all    = list(d = read_out("eas_all",  file.path(G, "MajorGout2024/gout_eas_GCST90428597.tsv.gz"), "GWAScatalog_SSF"),
                    ncase = 8873,  nctrl = 23970,  prev = 0.02),
  EAS_male   = list(d = read_out("eas_male", file.path(G, "MajorGout2024/gout_eas2_GCST90428598.tsv.gz"), "GWAScatalog_SSF"),
                    ncase = 8196,  nctrl = 16582,  prev = 0.03),
  EAS_female = list(d = read_out("eas_fem",  file.path(G, "MajorGout2024/gout_eas_female_GCST90428599.tsv.gz"), "GWAScatalog_SSF"),
                    ncase = 677,   nctrl = 7388,   prev = 0.005),
  EUR_finngen = list(d = read_out("eur_fg",  file.path(G, "FinnGen_R12/finngen_R12_M13_GOUT.gz"), "FinnGen_R12"),
                    ncase = 12342, nctrl = 315115, prev = 0.038))

# ------------------------------------------------------------------- MR
# Transporter loci, GRCh37, +/- 1 Mb.
loci <- list(ABCG2 = c(4, 88011000, 90153000), SLC2A9 = c(4, 8813000, 11042000))
in_locus <- function(chr, bp, l) chr == l[1] & bp >= l[2] & bp <= l[3]

run_arm <- function(label, inst, expo_betas, o, n_exp) {
  if (is.null(o$d) || nrow(o$d) == 0) { cat(sprintf("SKIP %s (outcome missing)\n", label)); return(NULL) }
  e <- expo_betas[SNP %in% inst$SNP]
  e <- merge(e, inst[, .(SNP, BP37)], by = "SNP")
  ex <- format_data(as.data.frame(e), type = "exposure", snp_col = "SNP", beta_col = "BETA",
                    se_col = "SE", eaf_col = "EAF", effect_allele_col = "EA",
                    other_allele_col = "NEA", pval_col = "P", samplesize_col = "N",
                    chr_col = "CHR", pos_col = "BP37")
  ex$exposure <- "urate"; ex$units.exposure <- "SD"
  od <- as.data.frame(o$d[!duplicated(SNP)])
  od$N <- o$ncase + o$nctrl
  ou <- format_data(od, type = "outcome", snp_col = "SNP", beta_col = "BETA", se_col = "SE",
                    eaf_col = "EAF", effect_allele_col = "EA", other_allele_col = "NEA",
                    pval_col = "P", samplesize_col = "N")
  ou$outcome <- "gout"; ou$units.outcome <- "log odds"
  ou$ncase.outcome <- o$ncase; ou$ncontrol.outcome <- o$nctrl; ou$prevalence.outcome <- o$prev
  h <- suppressMessages(harmonise_data(ex, ou, action = 2))
  h <- h[h$mr_keep, ]
  h$samplesize.exposure[is.na(h$samplesize.exposure)] <- n_exp
  h <- suppressWarnings(steiger_filtering(h))
  h$abcg2  <- in_locus(h$chr.exposure, h$pos.exposure, loci$ABCG2)
  h$slc2a9 <- in_locus(h$chr.exposure, h$pos.exposure, loci$SLC2A9)
  saveRDS(h, file.path(paths$processed, sprintf("harmonized_R18_%s.rds", label)))
  one <- function(hh, set) {
    if (nrow(hh) < 3) return(NULL)
    m <- suppressMessages(mr(hh, method_list = c("mr_ivw", "mr_weighted_median", "mr_egger_regression")))
    het <- mr_heterogeneity(hh, method_list = "mr_ivw")
    data.table(arm = label, instrument_set = set, method = m$method, nsnp = m$nsnp,
               b = m$b, se = m$se, pval = m$pval, Q_ivw = het$Q[1], Q_df = het$Q_df[1])
  }
  rbind(
    one(h, "all"),
    one(h[h$steiger_dir %in% TRUE, ], "steiger_pass"),
    one(h[!h$abcg2 & !h$slc2a9, ], "drop_ABCG2_SLC2A9"),
    one(h[(h$steiger_dir %in% TRUE) & !h$abcg2 & !h$slc2a9, ], "steiger_pass_drop_loci"),
    data.table(arm = label, instrument_set = "summary", method = "counts", nsnp = nrow(h),
               b = sum(h$steiger_dir, na.rm = TRUE), se = mean(h$steiger_dir, na.rm = TRUE),
               pval = median((h$beta.exposure / h$se.exposure)^2), Q_ivw = NA, Q_df = NA))
}

res <- rbindlist(list(
  # Primary matched design
  run_arm("EAS_matched_all",    inst_eas, bbj, outs$EAS_all,     129405),
  run_arm("EUR_matched",        inst_eur, ckd, outs$EUR_finngen, 288649),
  # Sex strata of the East Asian outcome (597 = 598 male + 599 female)
  run_arm("EAS_matched_male",   inst_eas, bbj, outs$EAS_male,    129405),
  run_arm("EAS_matched_female", inst_eas, bbj, outs$EAS_female,  129405),
  # Crossed designs: instruments DISCOVERED in the other ancestry, exposure and
  # outcome effects taken from the arm's own ancestry (no winner's curse).
  run_arm("EAS_arm_EURdiscovered_inst", inst_eur, bbj, outs$EAS_all,     129405),
  run_arm("EUR_arm_EASdiscovered_inst", inst_eas, ckd, outs$EUR_finngen, 288649)
), fill = TRUE)
fwrite(res, file.path(out_dir, "urate_matched_eas_estimates.csv"))

# ----------------------------------------------- cross-ancestry contrasts
contrast <- function(a_eas, a_eur, set, method = "Inverse variance weighted") {
  mm <- method
  x <- res[arm == a_eas & instrument_set == set & res$method == mm]
  y <- res[arm == a_eur & instrument_set == set & res$method == mm]
  if (!nrow(x) || !nrow(y)) return(NULL)
  d <- x$b - y$b; sed <- sqrt(x$se^2 + y$se^2); Q <- (d / sed)^2
  ratio <- x$b / y$b
  se_lr <- sqrt((x$se / x$b)^2 + (y$se / y$b)^2)
  data.table(eas_arm = a_eas, eur_arm = a_eur, instrument_set = set, method = method,
             b_eas = x$b, se_eas = x$se, n_eas = x$nsnp, b_eur = y$b, se_eur = y$se, n_eur = y$nsnp,
             diff = d, Q = Q, p = pchisq(Q, 1, lower.tail = FALSE),
             ratio = ratio, ratio_lo = ratio * exp(-1.96 * se_lr), ratio_hi = ratio * exp(1.96 * se_lr))
}
sets <- c("all", "steiger_pass", "drop_ABCG2_SLC2A9", "steiger_pass_drop_loci")
meths <- c("Inverse variance weighted", "Weighted median", "MR Egger")
con <- rbindlist(c(
  lapply(sets, function(s) rbindlist(lapply(meths, function(m) contrast("EAS_matched_all", "EUR_matched", s, m)))),
  lapply(sets, function(s) contrast("EAS_matched_male", "EUR_matched", s)),
  lapply(sets, function(s) contrast("EAS_matched_female", "EUR_matched", s)),
  lapply(sets, function(s) contrast("EAS_arm_EURdiscovered_inst", "EUR_matched", s)),
  lapply(sets, function(s) contrast("EAS_matched_all", "EUR_arm_EASdiscovered_inst", s))), fill = TRUE)
con[, `:=`(sd_bbj_implied = sd_bbj, sd_ckd_implied_mgdl = sd_ckd)]
fwrite(con, file.path(out_dir, "urate_matched_eas_contrasts.csv"))

options(width = 220)
cat("\n=== Arm estimates (log-odds of gout per 1 SD urate) ===\n")
print(res[method != "counts"], digits = 3)
cat("\n=== Instrument counts (b = n Steiger-pass, se = fraction, pval = median F) ===\n")
print(res[method == "counts"], digits = 3)
cat("\n=== East Asian vs European contrasts ===\n")
print(con[, .(eas_arm, eur_arm, instrument_set, method, n_eas, b_eas, se_eas, n_eur, b_eur, se_eur, Q, p, ratio, ratio_lo, ratio_hi)], digits = 3)

# ------------------------------------------- same-variant comparison
# For every instrument (either ancestry) present in all four datasets, compare
# the per-allele urate effect and the per-allele gout effect across ancestries.
# Locates the cross-ancestry difference: exposure GWAS or outcome GWAS.
al <- function(d, nm) { x <- d[SNP %in% need & !duplicated(SNP), .(SNP, EA, NEA, BETA, SE)]; setnames(x, c("EA","NEA","BETA","SE"), paste0(c("EA_","NEA_","b_","se_"), nm)); x }
m <- Reduce(function(a, b) merge(a, b, by = "SNP"),
            list(al(bbj, "ue"), al(ckd, "uu"), al(outs$EAS_all$d, "ge"), al(outs$EUR_finngen$d, "gu")))
flip <- function(m, nm) { same <- m[[paste0("EA_", nm)]] == m$EA_ue & m[[paste0("NEA_", nm)]] == m$NEA_ue
  swap <- m[[paste0("EA_", nm)]] == m$NEA_ue & m[[paste0("NEA_", nm)]] == m$EA_ue
  m[[paste0("b_", nm)]] <- ifelse(same, 1, ifelse(swap, -1, NA)) * m[[paste0("b_", nm)]]; m }
for (nm in c("uu", "ge", "gu")) m <- flip(m, nm)
m <- m[complete.cases(m[, .(b_uu, b_ge, b_gu)])]
m <- m[!(EA_ue %in% c("A","T") & NEA_ue %in% c("A","T")) & !(EA_ue %in% c("C","G") & NEA_ue %in% c("C","G"))]
sgn <- sign(m$b_uu); for (nm in c("ue","uu","ge","gu")) m[[paste0("b_", nm)]] <- m[[paste0("b_", nm)]] * sgn
fwrite(m, file.path(out_dir, "urate_same_variant_comparison.csv"))
sl <- function(y, x, sy, sx) { w <- 1 / (sy^2 + sx^2); f <- lm(y ~ 0 + x, weights = w); c(slope = coef(f)[[1]], se = summary(f)$coef[1, 2]) }
cat(sprintf("\n=== Same-variant comparison (%d non-palindromic variants in all four files) ===\n", nrow(m)))
cat("urate effect, EAS on EUR (slope through origin): "); print(round(sl(m$b_ue, m$b_uu, m$se_ue, m$se_uu), 3))
cat("gout  effect, EAS on EUR (slope through origin): "); print(round(sl(m$b_ge, m$b_gu, m$se_ge, m$se_gu), 3))
big <- m[abs(b_uu / se_uu) > 5.45 & abs(b_ue / se_ue) > 5.45]
cat(sprintf("restricted to %d variants genome-wide significant for urate in BOTH ancestries:\n", nrow(big)))
cat("urate: "); print(round(sl(big$b_ue, big$b_uu, big$se_ue, big$se_uu), 3))
cat("gout : "); print(round(sl(big$b_ge, big$b_gu, big$se_ge, big$se_gu), 3))
