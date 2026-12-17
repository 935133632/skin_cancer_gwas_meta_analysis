# Step 13a: replication of the deCODE protein MR in Fenland (SomaScan v4, Pietzner et al. 2021, n ~10,708, GRCh37).
#   Same SomaScan v4 platform, so aptamers are matched one-to-one on SeqId.
#   Pairs tested: deCODE main panel (r2 < 0.01) aptamer x outcome pairs that are Bonferroni-significant or supported by
#     MR + colocalization (downstream/pqtl_mr/pqtl_evidence.tsv; 85 pairs, 53 aptamers).
#   A  same_iv : deCODE instruments; effects on the protein taken from Fenland.
#   B  own_iv  : instruments re-selected in Fenland with the deCODE rules (cis = gene +-500 kb in GRCh38, P < 5e-8, MAF >= 1%,
#                SNV with rsID, ambiguous palindromic SNVs removed, plink clumping r2 < 0.01 / 10 Mb on 1000G EUR, F >= 10)
#                [primary replication]. Relaxed thresholds (P < 5e-7, 5e-6) for untestable pairs: 13b.
#                GRCh38 positions come from the deCODE region file of the same aptamer (matched on rsID).
#   C  coloc   : coloc.abf of the Fenland pQTL vs the skin cancer GWAS, +-250 kb around the strongest Fenland cis instrument,
#                default priors; pQTL "quant", sdY = 1, N = median Fenland N; GWAS "cc", s = EUR case fraction, N = median meta N.
#   Estimators and harmonisation as in 12a (Wald ratio / IVW multiplicative random effects; weighted median, MR-Egger >= 3 IVs).
#   Replicated (prespecified) = same direction as deCODE and P < 0.05; also reported: P < 0.05 / number of testable pairs.
# Input:  downstream/pqtl_mr/fenland/regions/*.tsv.gz (scripts/a per-chromosome extract of the Fenland files)
# Output: downstream/pqtl_mr/fenland/fenland_replication.tsv, fenland_iv_concordance.tsv, fenland_instruments.tsv
suppressPackageStartupMessages({ library(data.table); library(coloc) })
root <- "."; FD <- file.path(root, "downstream/pqtl_mr/fenland")
PLINK <- "resources/plink/plink"; LD_EUR <- "resources/1kg.v3/EUR"
SIG <- "resources/deCODE_processed/sig"; P0 <- "resources/decode_pqtl"
G <- fread("resources/gene_coords_hg38.tsv")[!duplicated(gene)]
L <- fread(file.path(root, "downstream/pqtl_mr/fenland_replication_files.tsv"))
L[, aptamer := `SomaScan aptamer`]
E <- fread(file.path(root, "downstream/pqtl_mr/pqtl_evidence.tsv"))
P <- E[panel == "r001" & (sig_bonf | (grepl("coloc", evidence) & !grepl("no coloc", evidence)))]
stopifnot(all(P$aptamer %in% L$aptamer))
st <- fread(file.path(root, "scripts/studies.tsv"))[anc == "EUR"]
dpanel <- readRDS(file.path(P0, "protein_instrument_panel_r001.rds"))
comp <- c(A = "T", T = "A", C = "G", G = "C")
cat("pairs", nrow(P), "aptamers", uniqueN(P$aptamer), "\n")

## ---- Fenland data: chromosome of the gene, GRCh38 position from the deCODE region file ----
read_fen <- function(apt) {
  gn <- strsplit(apt, "_")[[1]][3]; g <- G[gene == gn]
  f <- fread(file.path(FD, "regions", sub("[.]txt[.]gz$", ".tsv.gz", L[aptamer == apt, file])), showProgress = FALSE)
  f <- f[, .(rsid, ea = toupper(Allele1), oa = toupper(Allele2), eaf = as.numeric(Freq1), beta = as.numeric(Effect), se = as.numeric(StdErr),
             p = as.numeric(Pvalue), N = as.numeric(TotalSampleSize), pos37 = as.integer(pos))]
  f <- f[grepl("^rs", rsid) & !is.na(beta) & se > 0]; f <- f[!(rsid %in% rsid[duplicated(rsid)])]
  r <- fread(file.path(SIG, paste0(apt, ".region.tsv.gz")), select = c("rsids", "chr", "pos"), showProgress = FALSE)
  r <- r[as.character(chr) == as.character(g$chr) & !duplicated(rsids)]
  f <- merge(f, r[, .(rsid = rsids, pos38 = pos)], by = "rsid", all.x = TRUE)
  f[, `:=`(maf = pmin(eaf, 1 - eaf), z = beta / se, cis = !is.na(pos38) & pos38 >= g$start - 5e5 & pos38 <= g$end + 5e5)]
  f[]
}
apts <- unique(P$aptamer); FEN <- setNames(lapply(apts, read_fen), apts)
cat("cis variants with GRCh38 position per aptamer (min / median):", min(sapply(FEN, function(f) sum(f$cis))), median(sapply(FEN, function(f) sum(f$cis))), "\n")

## ---- outcomes ----
tags <- unique(P$outcome)
need <- unique(c(unlist(lapply(FEN, function(f) f[cis == TRUE, rsid])), unlist(lapply(dpanel[apts], `[[`, "rsid"))))
OUTC <- setNames(lapply(tags, function(tg) {
  o <- fread(file.path(root, "meta", paste0(tg, ".tsv.gz")), select = c("RSID", "A1", "A2", "EAF", "BETA", "SE", "P", "N"), showProgress = FALSE)
  o <- o[RSID %in% need & SE > 0]; setnames(o, c("RSID", "N"), c("rsid", "N_out")); o[!duplicated(rsid)] }), tags)

harmonise <- function(e, o) {
  d <- merge(e, o, by = "rsid")
  pal <- d$ea == comp[d$oa]
  same <- d$ea == d$A1 & d$oa == d$A2; swap <- d$ea == d$A2 & d$oa == d$A1
  strd <- d$ea == comp[d$A1] & d$oa == comp[d$A2]; strs <- d$ea == comp[d$A2] & d$oa == comp[d$A1]
  ok <- same | swap | strd | strs
  keep <- ok & (!pal | (!is.na(d$eaf) & !is.na(d$EAF) & !(d$eaf > 0.42 & d$eaf < 0.58) & !(d$EAF > 0.42 & d$EAF < 0.58)))
  flip <- fifelse(pal, (d$eaf > 0.5) != (d$EAF > 0.5), swap | strs)
  d <- d[keep]; flip <- flip[keep]
  d[, `:=`(bx = beta, sx = se, by = fifelse(flip, -BETA, BETA), sy = SE)]
  d[]
}
wmedian <- function(b, se, nboot = 1000) {
  est <- function(b, w) { o <- order(b); b <- b[o]; w <- w[o] / sum(w); cs <- cumsum(w) - 0.5 * w
    lo <- max(which(cs < 0.5)); b[lo] + (b[lo + 1] - b[lo]) * (0.5 - cs[lo]) / (cs[lo + 1] - cs[lo]) }
  w <- 1 / se^2; e <- est(b, w); c(e, sd(replicate(nboot, est(rnorm(length(b), b, se), w))))
}
mr_one <- function(h) {
  n <- nrow(h); r <- h$by / h$bx; sr <- h$sy / abs(h$bx)
  if (n == 1) return(list(method = "Wald ratio", nsnp = 1L, b = r, se = sr, p = 2 * pnorm(-abs(r / sr)), b_wm = NA_real_, p_wm = NA_real_, egger_int_p = NA_real_))
  w <- h$bx^2 / h$sy^2; b <- sum(w * r) / sum(w); Q <- sum(w * (r - b)^2); se <- sqrt(max(1, Q / (n - 1)) / sum(w))
  o <- list(method = "IVW", nsnp = n, b = b, se = se, p = 2 * pnorm(-abs(b / se)), b_wm = NA_real_, p_wm = NA_real_, egger_int_p = NA_real_)
  if (n >= 3) {
    s <- sign(h$bx); fit <- summary(lm(I(h$by * s) ~ abs(h$bx), weights = 1 / h$sy^2)); o$egger_int_p <- fit$coef[1, 4]
    wm <- wmedian(r, sr); o$b_wm <- wm[1]; o$p_wm <- 2 * pnorm(-abs(wm[1] / wm[2]))
  }
  o
}
clump_ld <- function(d, r2 = 0.01, kb = 10000) {
  wd <- tempfile(); dir.create(wd); f <- file.path(wd, "in.txt")
  fwrite(d[, .(SNP = rsid, P = p)], f, sep = "\t")
  system2(PLINK, c("--bfile", LD_EUR, "--clump", f, "--clump-p1", 5e-8, "--clump-r2", r2, "--clump-kb", kb, "--clump-snp-field", "SNP", "--clump-field", "P",
                   "--out", file.path(wd, "o"), "--silent"), stdout = FALSE, stderr = FALSE)
  o <- file.path(wd, "o.clumped"); if (!file.exists(o)) return(character(0)); fread(o)$SNP
}
align_sign <- function(ea, oa, eaf_d, ea_f, oa_f, eaf_f) {
  s <- fcase((ea == ea_f & oa == oa_f) | (ea == comp[ea_f] & oa == comp[oa_f]), 1,
             (ea == oa_f & oa == ea_f) | (ea == comp[oa_f] & oa == comp[ea_f]), -1, default = NA_real_)
  pal <- ea == comp[oa]
  amb <- pal & (is.na(eaf_d) | (eaf_d > 0.42 & eaf_d < 0.58) | is.na(eaf_f) | (eaf_f > 0.42 & eaf_f < 0.58))
  ok <- pal & !amb; s[ok] <- ifelse((eaf_d[ok] > 0.5) == (eaf_f[ok] > 0.5), 1, -1); s[amb] <- NA; s
}

set.seed(1)
## ---- A: deCODE instruments, Fenland protein effects ----
resA <- list(); conc <- list(); ivpairs <- list()
for (apt in apts) {
  iv <- as.data.table(dpanel[[apt]])[(beta / se)^2 >= 10]; f <- FEN[[apt]]
  m <- merge(iv[, .(rsid, ea, oa, eaf_d = eaf, beta_d = beta, se_d = se)], f[, .(rsid, ea_f = ea, oa_f = oa, eaf_f = eaf, beta_f = beta, se_f = se, p_f = p)], by = "rsid")
  m[, s := align_sign(ea, oa, eaf_d, ea_f, oa_f, eaf_f)]; m <- m[!is.na(s)]; m[, beta_f := beta_f * s]
  conc[[apt]] <- data.table(aptamer = apt, n_iv = nrow(iv), n_found = nrow(m), n_same_dir = sum(sign(m$beta_f) == sign(m$beta_d)),
                            n_same_dir_p05 = sum(sign(m$beta_f) == sign(m$beta_d) & m$p_f < 0.05))
  ivpairs[[apt]] <- m[, .(rsid, beta_d, se_d, beta_f, se_f, p_f)]
  if (!nrow(m)) next
  ex <- m[, .(rsid, ea, oa, eaf = eaf_d, beta = beta_f, se = se_f)]
  for (tg in P[aptamer == apt, outcome]) { h <- harmonise(ex, OUTC[[tg]]); if (!nrow(h)) next
    r <- mr_one(h); resA[[length(resA) + 1]] <- data.table(aptamer = apt, outcome = tg, nsnp_A = r$nsnp, b_A = r$b, se_A = r$se, p_A = r$p) }
}
SA <- rbindlist(resA); CC <- rbindlist(conc); IVP <- rbindlist(ivpairs, idcol = "aptamer")

## ---- B: instruments selected in Fenland ----
fpanel <- list()
for (apt in apts) {
  x <- FEN[[apt]][cis == TRUE & p < 5e-8 & maf >= 0.01 & nchar(ea) == 1 & nchar(oa) == 1 & ea != oa]
  # ambiguous palindromic SNVs (EAF 0.42-0.58) cannot be harmonised: removed before clumping so the next independent variant is used
  x <- x[!(ea == comp[oa] & eaf > 0.42 & eaf < 0.58)][order(-abs(z))]
  if (!nrow(x)) next
  # clump order = |z|: very small P values underflow, so a rank-based pseudo-P keeps the order
  keep <- if (nrow(x) == 1) x$rsid else clump_ld(data.table(rsid = x$rsid, p = 1e-8 * seq_len(nrow(x)) / (nrow(x) + 1)))
  x <- x[rsid %in% keep & z^2 >= 10]; if (nrow(x)) fpanel[[apt]] <- x
}
cat("aptamers with a Fenland cis instrument:", length(fpanel), "of", length(apts), "\n")
fwrite(rbindlist(fpanel, idcol = "aptamer"), file.path(FD, "fenland_instruments.tsv"), sep = "\t")
resB <- list()
for (apt in names(fpanel)) for (tg in P[aptamer == apt, outcome]) {
  h <- harmonise(fpanel[[apt]][, .(rsid, ea, oa, eaf, beta, se)], OUTC[[tg]]); if (!nrow(h)) next
  r <- mr_one(h)
  resB[[length(resB) + 1]] <- data.table(aptamer = apt, outcome = tg, method_B = r$method, nsnp_B = r$nsnp, b_B = r$b, se_B = r$se, p_B = r$p,
    F_B = mean((h$bx / h$sx)^2), b_wm_B = r$b_wm, p_wm_B = r$p_wm, egger_int_p_B = r$egger_int_p, snps_B = paste(h$rsid, collapse = ";"))
}
SB <- rbindlist(resB)

## ---- C: coloc of the Fenland pQTL with the GWAS ----
resC <- list()
for (apt in names(fpanel)) {
  f <- FEN[[apt]]; top <- fpanel[[apt]][1]
  w <- f[pos37 >= top$pos37 - 2.5e5 & pos37 <= top$pos37 + 2.5e5 & maf >= 0.005]
  for (tg in P[aptamer == apt, outcome]) {
    trn <- sub("_EUR$", "", tg); s_frac <- st[trait == trn, sum(ncase) / sum(ncase + nctrl)]
    o <- OUTC[[tg]]
    d <- merge(w[, .(rsid, bx = beta, sx = se, maf, N)], o[, .(rsid, by = BETA, sy = SE, py = P, N_out)], by = "rsid")
    if (nrow(d) < 50) { resC[[length(resC) + 1]] <- data.table(aptamer = apt, outcome = tg, lead_C = top$rsid, nsnps_C = nrow(d)); next }
    r <- suppressWarnings(coloc.abf(list(snp = d$rsid, beta = d$bx, varbeta = d$sx^2, N = median(d$N), MAF = d$maf, type = "quant", sdY = 1),
                                    list(snp = d$rsid, beta = d$by, varbeta = d$sy^2, type = "cc", s = s_frac, N = median(d$N_out))))$summary
    resC[[length(resC) + 1]] <- data.table(aptamer = apt, outcome = tg, lead_C = top$rsid, nsnps_C = r[["nsnps"]], PP3_C = r[["PP.H3.abf"]], PP4_C = r[["PP.H4.abf"]])
  }
}
SC <- rbindlist(resC, fill = TRUE)

## ---- merge and classify ----
M <- P[, .(gene, aptamer, outcome, evidence, nsnp_decode = nsnp, b_decode = b, se_decode = se, p_decode = p, sig_bonf, PP4_decode = PP4)]
M <- merge(M, CC, by = "aptamer", all.x = TRUE)
for (x in list(SA, SB, SC)) M <- merge(M, x, by = c("aptamer", "outcome"), all.x = TRUE)
M[, `:=`(or_decode = exp(b_decode), or_A = exp(b_A), or_B = exp(b_B), or_B_lo = exp(b_B - 1.96 * se_B), or_B_hi = exp(b_B + 1.96 * se_B))]
cls <- function(b, p, bd) fcase(is.na(b), "not testable", sign(b) == sign(bd) & p < 0.05, "replicated", sign(b) == sign(bd), "same direction", default = "opposite direction")
M[, `:=`(status_A = cls(b_A, p_A, b_decode), status_B = cls(b_B, p_B, b_decode))]
nB <- M[status_B != "not testable", .N]; M[, rep_bonf_B := status_B == "replicated" & p_B < 0.05 / nB]
M[, tier := fifelse(grepl("coloc", evidence), "MR + colocalization", "MR (Bonferroni) only")]
setorder(M, tier, outcome, p_decode)
fwrite(M, file.path(FD, "fenland_replication.tsv"), sep = "\t")
fwrite(CC, file.path(FD, "fenland_iv_concordance.tsv"), sep = "\t"); fwrite(IVP, file.path(FD, "fenland_iv_betas.tsv"), sep = "\t")

## ---- report ----
options(width = 230)
summ <- function(x, s, p) { y <- x[get(s) != "not testable"]
  cat(sprintf("  testable %d/%d pairs (%d proteins); same direction %d (%.0f%%); replicated P<0.05 %d (%.0f%%); replicated P<0.05/%d %d; proteins with >=1 replicated pair %d\n",
      nrow(y), nrow(x), uniqueN(y$gene), sum(y[[s]] != "opposite direction"), 100 * mean(y[[s]] != "opposite direction"), sum(y[[s]] == "replicated"),
      100 * mean(y[[s]] == "replicated"), nB, sum(y[[s]] == "replicated" & y[[p]] < 0.05 / nB), uniqueN(y[get(s) == "replicated", gene]))) }
for (t in c("MR + colocalization", "MR (Bonferroni) only")) { cat("\n==", t, "==\n A (deCODE IVs):\n"); summ(M[tier == t], "status_A", "p_A"); cat(" B (Fenland IVs):\n"); summ(M[tier == t], "status_B", "p_B") }
cat("\ninstrument level: found", sum(CC$n_found), "of", sum(CC$n_iv), "deCODE IVs; same direction", sum(CC$n_same_dir), "; r(beta) =", round(cor(IVP$beta_d, IVP$beta_f), 3), "\n")
cat("\ncoloc in Fenland: PP4 >= 0.8 in", M[PP4_C >= 0.8, .N], "of", M[!is.na(PP4_C), .N], "pairs; among MR + coloc pairs", M[tier == "MR + colocalization" & PP4_C >= 0.8, .N], "of", M[tier == "MR + colocalization" & !is.na(PP4_C), .N], "\n")
print(M[, .(gene, outcome, tier = substr(tier, 1, 7), OR_d = round(or_decode, 3), P_d = signif(p_decode, 2), PP4_d = round(PP4_decode, 2), nA = nsnp_A, OR_A = round(or_A, 3), P_A = signif(p_A, 2),
            nB = nsnp_B, OR_B = round(or_B, 3), P_B = signif(p_B, 2), B = status_B, PP4_F = round(PP4_C, 2))], nrows = 200)
cat("\nDONE\n")
