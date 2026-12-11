# Step 13b: sensitivity analysis for the pairs with no Fenland instrument in 13a (B: P < 5e-8).
#   Instruments re-selected in Fenland at relaxed thresholds P < 5e-7 and P < 5e-6; otherwise the 13a rules
#   (cis = gene +-500 kb GRCh38, MAF >= 1%, SNV with rsID, clumping r2 < 0.01 / 10 Mb on 1000G EUR, F >= 10).
#   Palindromic SNVs with EAF 0.42-0.58 are removed before clumping, so the next independent variant can be selected
#   (in 13a such a lead variant was dropped only at harmonisation, e.g. NMT1 rs9899380).
#   coloc.abf: Fenland pQTL vs GWAS, +-250 kb around the strongest Fenland cis variant (any P), as in 13a.
# Output: downstream/pqtl_mr/fenland/fenland_relaxed_iv.tsv
suppressPackageStartupMessages({ library(data.table); library(coloc) })
root <- "."; FD <- file.path(root, "downstream/pqtl_mr/fenland")
PLINK <- "resources/plink/plink"; LD_EUR <- "resources/1kg.v3/EUR"
SIG <- "resources/deCODE_processed/sig"
G <- fread("resources/gene_coords_hg38.tsv")[!duplicated(gene)]
L <- fread(file.path(root, "downstream/pqtl_mr/fenland_replication_files.tsv")); L[, aptamer := `SomaScan aptamer`]
M <- fread(file.path(FD, "fenland_replication.tsv"))
P <- M[status_B == "not testable", .(gene, aptamer, outcome, tier, b_decode, p_decode, PP4_decode)]
st <- fread(file.path(root, "scripts/studies.tsv"))[anc == "EUR"]
comp <- c(A = "T", T = "A", C = "G", G = "C")
cat("pairs", nrow(P), "aptamers", uniqueN(P$aptamer), "\n")

read_fen <- function(apt) {
  g <- G[gene == strsplit(apt, "_")[[1]][3]]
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

tags <- unique(P$outcome); need <- unique(unlist(lapply(FEN, function(f) f[cis == TRUE, rsid])))
OUTC <- setNames(lapply(tags, function(tg) {
  o <- fread(file.path(root, "meta", paste0(tg, ".tsv.gz")), select = c("RSID", "A1", "A2", "EAF", "BETA", "SE", "P", "N"), showProgress = FALSE)
  o <- o[RSID %in% need & SE > 0]; setnames(o, c("RSID", "N"), c("rsid", "N_out")); o[!duplicated(rsid)] }), tags)

harmonise <- function(e, o) {
  d <- merge(e, o, by = "rsid"); pal <- d$ea == comp[d$oa]
  same <- d$ea == d$A1 & d$oa == d$A2; swap <- d$ea == d$A2 & d$oa == d$A1
  strd <- d$ea == comp[d$A1] & d$oa == comp[d$A2]; strs <- d$ea == comp[d$A2] & d$oa == comp[d$A1]
  keep <- (same | swap | strd | strs) & (!pal | (!is.na(d$eaf) & !is.na(d$EAF) & !(d$eaf > 0.42 & d$eaf < 0.58) & !(d$EAF > 0.42 & d$EAF < 0.58)))
  flip <- fifelse(pal, (d$eaf > 0.5) != (d$EAF > 0.5), swap | strs)
  d <- d[keep]; flip <- flip[keep]; d[, `:=`(bx = beta, sx = se, by = fifelse(flip, -BETA, BETA), sy = SE)]; d[]
}
mr_one <- function(h) {
  n <- nrow(h); r <- h$by / h$bx; sr <- h$sy / abs(h$bx)
  if (n == 1) return(list(method = "Wald ratio", b = r, se = sr))
  w <- h$bx^2 / h$sy^2; b <- sum(w * r) / sum(w); Q <- sum(w * (r - b)^2)
  list(method = "IVW", b = b, se = sqrt(max(1, Q / (n - 1)) / sum(w)))
}
clump_ld <- function(d, p1, r2 = 0.01, kb = 10000) {
  wd <- tempfile(); dir.create(wd); f <- file.path(wd, "in.txt"); fwrite(d[, .(SNP = rsid, P = p)], f, sep = "\t")
  system2(PLINK, c("--bfile", LD_EUR, "--clump", f, "--clump-p1", p1, "--clump-r2", r2, "--clump-kb", kb, "--clump-snp-field", "SNP", "--clump-field", "P",
                   "--out", file.path(wd, "o"), "--silent"), stdout = FALSE, stderr = FALSE)
  o <- file.path(wd, "o.clumped"); if (!file.exists(o)) return(character(0)); fread(o)$SNP
}

res <- list(); ivs <- list()
for (apt in apts) {
  f <- FEN[[apt]]
  top <- f[cis == TRUE][order(p)][1]
  for (thr in c(5e-8, 5e-7, 5e-6)) {
    x <- f[cis == TRUE & p < thr & maf >= 0.01 & nchar(ea) == 1 & nchar(oa) == 1 & ea != oa]
    x <- x[!(ea == comp[oa] & eaf > 0.42 & eaf < 0.58)][order(-abs(z))]
    if (nrow(x)) {
      keep <- if (nrow(x) == 1) x$rsid else clump_ld(data.table(rsid = x$rsid, p = thr * seq_len(nrow(x)) / (nrow(x) + 1)), p1 = thr)
      x <- x[rsid %in% keep & z^2 >= 10]
    }
    if (nrow(x)) ivs[[length(ivs) + 1]] <- x[, .(aptamer = apt, thr, rsid, ea, oa, eaf, beta, se, p)]
    for (tg in P[aptamer == apt, outcome]) {
      row <- data.table(aptamer = apt, outcome = tg, thr = thr, top_rsid = top$rsid, top_p = top$p, nsnp = 0L)
      if (nrow(x)) { h <- harmonise(x[, .(rsid, ea, oa, eaf, beta, se)], OUTC[[tg]])
        if (nrow(h)) { r <- mr_one(h); row[, `:=`(nsnp = nrow(h), method = r$method, b = r$b, se = r$se, p = 2 * pnorm(-abs(r$b / r$se)),
                                                  F_mean = mean((h$bx / h$sx)^2), snps = paste(h$rsid, collapse = ";"))] } }
      res[[length(res) + 1]] <- row
    }
  }
  # coloc around the strongest Fenland cis variant
  w <- f[pos37 >= top$pos37 - 2.5e5 & pos37 <= top$pos37 + 2.5e5 & maf >= 0.005]
  for (tg in P[aptamer == apt, outcome]) {
    s_frac <- st[trait == sub("_EUR$", "", tg), sum(ncase) / sum(ncase + nctrl)]
    d <- merge(w[, .(rsid, bx = beta, sx = se, maf, N)], OUTC[[tg]][, .(rsid, by = BETA, sy = SE, N_out)], by = "rsid")
    pp <- if (nrow(d) >= 50) suppressWarnings(coloc.abf(list(snp = d$rsid, beta = d$bx, varbeta = d$sx^2, N = median(d$N), MAF = d$maf, type = "quant", sdY = 1),
            list(snp = d$rsid, beta = d$by, varbeta = d$sy^2, type = "cc", s = s_frac, N = median(d$N_out))))$summary else NULL
    res[[length(res) + 1]] <- data.table(aptamer = apt, outcome = tg, thr = NA_real_, top_rsid = top$rsid, top_p = top$p, nsnp = NA_integer_,
                                         PP3_C = if (is.null(pp)) NA_real_ else pp[["PP.H3.abf"]], PP4_C = if (is.null(pp)) NA_real_ else pp[["PP.H4.abf"]])
  }
}
R <- rbindlist(res, fill = TRUE)
C <- R[is.na(thr), .(aptamer, outcome, PP3_C, PP4_C)]; R <- R[!is.na(thr)][, c("PP3_C", "PP4_C") := NULL]
R <- merge(merge(P, R, by = c("aptamer", "outcome")), C, by = c("aptamer", "outcome"))
R[, `:=`(or_decode = exp(b_decode), or = exp(b))]
R[, status := fcase(is.na(b), "no instrument", sign(b) == sign(b_decode) & p < 0.05, "replicated", sign(b) == sign(b_decode), "same direction", default = "opposite direction")]
setorder(R, tier, gene, outcome, thr)
fwrite(R, file.path(FD, "fenland_relaxed_iv.tsv"), sep = "\t")
fwrite(rbindlist(ivs), file.path(FD, "fenland_relaxed_iv_instruments.tsv"), sep = "\t")
options(width = 220)
print(R[, .(gene, outcome, thr, top_p = signif(top_p, 2), nsnp, F = round(F_mean, 1), OR_d = round(or_decode, 3), OR_F = round(or, 3), P_F = signif(p, 2), status, PP4_F = round(PP4_C, 2))], nrows = 200)
cat("\nDONE\n")
