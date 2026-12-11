# Step 12a: proteome-wide cis-MR, deCODE plasma proteins (SomaScan v4, 35,559 Icelanders, GRCh38) -> skin cancer (EUR meta-analyses).
#   exposures: cis-pQTL instruments prepared separately from the deCODE summary statistics:
#     gene +-500 kb (GRCh38), P < 5e-8, MAF >= 1%, SNVs with rsID, not in the deCODE excluded-variant list, EAF from the deCODE
#     annotation file, LD clumping against 1000G EUR. Main panel: r2 < 0.01 (protein_instrument_panel_r001.rds);
#     sensitivity panel: r2 < 0.1 (protein_instrument_panel_v2b.rds). F >= 10 enforced here again.
#   outcomes: SKIN_EUR, BCC_EUR, SCC_EUR, MEL_EUR (meta/<TAG>.tsv.gz), matched on rsID and alleles.
#   harmonisation: palindromic SNVs kept only when both EAFs lie outside 0.42-0.58.
#   estimators: Wald ratio (1 IV) or IVW with multiplicative random effects (>= 2 IVs) as primary; weighted median and MR-Egger (>= 3 IVs).
#   multiple testing: Bonferroni over aptamers tested per outcome (primary) and BH-FDR per outcome.
#   Steiger: variance explained by IVs in exposure (z^2 / (z^2 + N)) vs outcome (same formula, observed scale).
# Output: downstream/pqtl_mr/mr_all_methods.tsv, mr_primary.tsv (primary estimate per aptamer x outcome, both panels)
suppressPackageStartupMessages(library(data.table))
root <- "."; out <- file.path(root, "downstream/pqtl_mr"); dir.create(out, showWarnings = FALSE)
P0 <- "resources/decode_pqtl"
panels <- list(r001 = readRDS(file.path(P0, "protein_instrument_panel_r001.rds")), r01 = readRDS(file.path(P0, "protein_instrument_panel_v2b.rds")))
tags <- c("SKIN_EUR", "BCC_EUR", "SCC_EUR", "MEL_EUR")

ex_all <- rbindlist(lapply(names(panels), function(k) rbindlist(panels[[k]], idcol = "aptamer")[, panel := k]))
ex_all[, F := (beta / se)^2]; ex_all <- ex_all[F >= 10]
ex_all[, gene := vapply(strsplit(aptamer, "_"), `[`, "", 3)]
cat("instruments: ", paste(ex_all[, .(n_apt = uniqueN(aptamer), n_iv = .N), by = panel][, paste0(panel, " ", n_apt, " aptamers / ", n_iv, " IVs")], collapse = "; "), "\n")
rs <- unique(ex_all$rsid)

comp <- c(A = "T", T = "A", C = "G", G = "C")
harmonise <- function(e, o) {
  d <- merge(e, o, by = "rsid", allow.cartesian = TRUE)
  pal <- d$ea == comp[d$oa]
  same <- d$ea == d$A1 & d$oa == d$A2; swap <- d$ea == d$A2 & d$oa == d$A1
  strd <- d$ea == comp[d$A1] & d$oa == comp[d$A2]; strs <- d$ea == comp[d$A2] & d$oa == comp[d$A1]
  ok <- same | swap | strd | strs
  keep <- ok & (!pal | (!is.na(d$eaf) & !is.na(d$EAF) & !(d$eaf > 0.42 & d$eaf < 0.58) & !(d$EAF > 0.42 & d$EAF < 0.58)))
  flip <- fifelse(pal, (d$eaf > 0.5) != (d$EAF > 0.5), swap | strs)
  d <- d[keep]; flip <- flip[keep]
  d[, `:=`(bx = beta, sx = se, by = fifelse(flip, -BETA, BETA), sy = SE, Nx = N, Ny = N_out, px = p, py = P)]
  d[!duplicated(paste(panel, aptamer, rsid))]
}

wmedian <- function(b, se, nboot = 1000) {
  est <- function(b, w) { o <- order(b); b <- b[o]; w <- w[o] / sum(w); cs <- cumsum(w) - 0.5 * w
    lo <- max(which(cs < 0.5)); b[lo] + (b[lo + 1] - b[lo]) * (0.5 - cs[lo]) / (cs[lo + 1] - cs[lo]) }
  w <- 1 / se^2; e <- est(b, w); c(e, sd(replicate(nboot, est(rnorm(length(b), b, se), w))))
}
mr_one <- function(h) {
  n <- nrow(h); r <- h$by / h$bx; sr <- h$sy / abs(h$bx)
  zx <- h$bx / h$sx; zy <- h$by / h$sy
  st <- c(r2x = sum(zx^2 / (zx^2 + h$Nx)), r2y = sum(zy^2 / (zy^2 + h$Ny)))
  base <- data.table(nsnp = n, F_mean = mean(zx^2), r2x = st[["r2x"]], r2y = st[["r2y"]], snps = paste(h$rsid, collapse = ";"))
  if (n == 1) return(cbind(data.table(method = "Wald ratio", b = r, se = sr, p = 2 * pnorm(-abs(r / sr)), Q = NA_real_, Q_p = NA_real_, egger_int_p = NA_real_), base))
  w <- h$bx^2 / h$sy^2; ivb <- sum(w * r) / sum(w); Q <- sum(w * (r - ivb)^2); phi <- max(1, Q / (n - 1)); ivse <- sqrt(phi / sum(w))
  o <- data.table(method = "IVW", b = ivb, se = ivse, p = 2 * pnorm(-abs(ivb / ivse)), Q = Q, Q_p = pchisq(Q, n - 1, lower.tail = FALSE), egger_int_p = NA_real_)
  if (n >= 3) {
    s <- sign(h$bx); fit <- summary(lm(I(h$by * s) ~ abs(h$bx), weights = 1 / h$sy^2)); sg <- max(1, fit$sigma)
    o <- rbind(o, data.table(method = "MR-Egger", b = fit$coef[2, 1], se = fit$coef[2, 2] / sg, p = 2 * pt(-abs(fit$coef[2, 1] / (fit$coef[2, 2] / sg)), n - 2), Q = NA_real_, Q_p = NA_real_, egger_int_p = fit$coef[1, 4]))
    wm <- wmedian(r, sr); o <- rbind(o, data.table(method = "Weighted median", b = wm[1], se = wm[2], p = 2 * pnorm(-abs(wm[1] / wm[2])), Q = NA_real_, Q_p = NA_real_, egger_int_p = NA_real_))
  }
  cbind(o, base)
}

set.seed(1)
res <- list()
for (tg in tags) {
  o <- fread(file.path(root, "meta", paste0(tg, ".tsv.gz")), select = c("RSID", "A1", "A2", "EAF", "BETA", "SE", "P", "N"))
  o <- o[RSID %in% rs & SE > 0]; setnames(o, c("RSID", "N"), c("rsid", "N_out"))
  h <- harmonise(ex_all, o)
  cat(tg, ": harmonised IVs", nrow(h), "\n")
  r <- h[, mr_one(.SD), by = .(panel, aptamer, gene)]
  res[[tg]] <- r[, outcome := tg]
}
R <- rbindlist(res)
R[, `:=`(or = exp(b), or_lo = exp(b - 1.96 * se), or_hi = exp(b + 1.96 * se), steiger_ok = r2x > r2y)]
fwrite(R, file.path(out, "mr_all_methods.tsv"), sep = "\t")
prim <- R[method %in% c("Wald ratio", "IVW")]
prim[, `:=`(ntest = .N, fdr = p.adjust(p, "BH")), by = .(panel, outcome)][, `:=`(p_bonf = pmin(1, p * ntest), sig_bonf = p < 0.05 / ntest)]
# sensitivity estimators attached to the primary row
sens <- dcast(R[method %in% c("Weighted median", "MR-Egger")], panel + aptamer + outcome ~ method, value.var = c("b", "p"))
setnames(sens, gsub("[- ]", "", names(sens)))
prim <- merge(prim, sens, by = c("panel", "aptamer", "outcome"), all.x = TRUE)
prim <- merge(prim, R[method == "MR-Egger", .(panel, aptamer, outcome, egger_int = egger_int_p)], by = c("panel", "aptamer", "outcome"), all.x = TRUE)
prim[, egger_int_p := NULL]
fwrite(prim[order(panel, outcome, p)], file.path(out, "mr_primary.tsv"), sep = "\t")

options(width = 220)
print(prim[, .(tests = .N, p05 = sum(p < .05), fdr05 = sum(fdr < .05), bonf = sum(sig_bonf)), by = .(panel, outcome)])
cat("\nmain panel (r2<0.01), FDR < 0.05:\n")
print(prim[panel == "r001" & fdr < 0.05][order(outcome, p), .(outcome, gene, aptamer, nsnp, or = round(or, 3), p = signif(p, 3), fdr = signif(fdr, 2), bonf = sig_bonf, Q_p = signif(Q_p, 2), steiger_ok)])
