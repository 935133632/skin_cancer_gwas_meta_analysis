# Step 12c: multi-signal colocalisation (coloc.susie) for protein-skin cancer pairs, to resolve windows where coloc.abf's single-causal-variant
# assumption fails (high PP.H3 at multi-signal loci such as ASIP).
#   pairs: every aptamer x outcome pair with MR Bonferroni significance or coloc.abf PP.H4 > 0.8 (12a, 12b; main panel r2 < 0.01)
#   window: same as 12b (lead cis IV +-250 kb); variants present in deCODE, the GWAS meta-analysis and 1000G EUR hg38
#   (resources/1000G_hg38/1KG.EUR.hg38, 503 samples), matched on position and alleles, MAF >= 1% in 1000G
#   z-scores aligned to the plink A1 allele; LD = plink --r square on the same panel (one matrix for both traits)
#   susie_rss(z, R, n, L = 10) per trait (coloc::runsusie defaults otherwise); coloc.susie with default priors
#   call: colocalised if any credible-set pair has PP.H4 > 0.8
# Output: downstream/pqtl_mr/coloc_susie_pqtl.tsv (one row per credible-set pair, or one NOTE row when a trait has no credible set)
suppressPackageStartupMessages({ library(data.table); library(coloc); library(susieR) })
root <- "."; out <- file.path(root, "downstream/pqtl_mr"); SIG <- "resources/deCODE_processed/sig"
PLINK <- "resources/plink/plink"; REF <- "resources/1000G_hg38/1KG.EUR.hg38"
mr <- fread(file.path(out, "mr_primary.tsv"))[panel == "r001"]
ab <- fread(file.path(out, "coloc_pqtl.tsv"))[!is.na(PP4)]
best <- ab[order(-PP4)][, .SD[1], by = .(aptamer, outcome)]
pairs <- unique(rbind(mr[sig_bonf == TRUE, .(aptamer, outcome)], best[PP4 > 0.8, .(aptamer, outcome)]))
win <- merge(pairs, ab[, .(aptamer, outcome, lead, chr, pos, PP4_abf = PP4, PP3_abf = PP3)], by = c("aptamer", "outcome"))
cat("pairs:", nrow(pairs), " windows:", nrow(win), "\n")

bim <- fread(paste0(REF, ".bim"), col.names = c("CHR", "ID", "cm", "POS", "B1", "B2"))[CHR %in% unique(win$chr)]
frq_dir <- tempfile(); dir.create(frq_dir)
# one pass over the full panel: keep only the coloc windows (per-window extraction from the full panel takes ~1 min each)
fwrite(unique(win[, .(chr, s = pmax(1, pos - 2.6e5), e = pos + 2.6e5, n = paste0("w", .I))]), file.path(frq_dir, "win.range"), sep = "	", col.names = FALSE)
system2(PLINK, c("--bfile", REF, "--extract", "range", file.path(frq_dir, "win.range"), "--make-bed", "--memory", "12000", "--out", file.path(frq_dir, "sub")), stdout = FALSE, stderr = FALSE)
SUB <- file.path(frq_dir, "sub"); stopifnot(file.exists(paste0(SUB, ".bed")))
st <- fread(file.path(root, "scripts/studies.tsv"))[anc == "EUR"]
res <- list()
for (tg in unique(win$outcome)) {
  s_frac <- st[trait == sub("_EUR$", "", tg), sum(ncase) / sum(ncase + nctrl)]
  g <- fread(file.path(root, "meta", paste0(tg, ".tsv.gz")), select = c("RSID", "A1", "A2", "BETA", "SE", "P", "N"))[SE > 0 & !is.na(RSID)]
  g <- g[!duplicated(RSID)]
  for (i in which(win$outcome == tg)) {
    w <- win[i]; tag <- paste(w$aptamer, tg, w$lead)
    rg <- fread(file.path(SIG, paste0(w$aptamer, ".region.tsv.gz")))[chr == w$chr & pos >= w$pos - 2.5e5 & pos <= w$pos + 2.5e5 & se > 0 & grepl("^rs", rsids)]
    rg <- rg[!duplicated(rsids)][, chr := as.integer(chr)]
    d <- merge(rg, g, by.x = "rsids", by.y = "RSID")
    d <- d[(ea == A1 & oa == A2) | (ea == A2 & oa == A1)]
    d <- merge(d, bim[, .(CHR, POS, ID, B1, B2)], by.x = c("chr", "pos"), by.y = c("CHR", "POS"))
    d <- d[(ea == B1 & oa == B2) | (ea == B2 & oa == B1)][!duplicated(ID)][!duplicated(rsids)]
    d[, zx := fifelse(ea == B1, beta / se, -beta / se)][, zy := fifelse(A1 == B1, BETA / SE, -BETA / SE)]
    setorder(d, pos)
    if (nrow(d) < 50) { res[[length(res) + 1]] <- data.table(aptamer = w$aptamer, outcome = tg, lead = w$lead, nsnps = nrow(d), note = "<50 SNPs in LD panel"); next }
    f <- file.path(frq_dir, "x"); writeLines(d$ID, paste0(f, ".snps")); unlink(paste0(f, c(".ld.bin", ".frq")))
    system2(PLINK, c("--bfile", SUB, "--extract", paste0(f, ".snps"), "--r", "square", "bin4", "--freq", "--memory", "3000", "--out", f), stdout = FALSE, stderr = FALSE)
    if (!file.exists(paste0(f, ".frq"))) { res[[length(res) + 1]] <- data.table(aptamer = w$aptamer, outcome = tg, lead = w$lead, nsnps = nrow(d), note = "plink LD failed"); next }
    fr <- fread(paste0(f, ".frq")); ord <- fr$SNP
    k <- length(ord); R <- matrix(readBin(paste0(f, ".ld.bin"), "numeric", n = k * k, size = 4), k, k); dimnames(R) <- list(ord, ord)
    keep <- fr[MAF >= 0.01, SNP]; keep <- keep[!is.na(diag(R[keep, keep]))]
    d <- d[ID %in% keep]; R <- R[d$ID, d$ID]; R[is.na(R)] <- 0; diag(R) <- 1
    nx <- median(d$N.x); ny <- median(d$N.y)
    fit <- function(z, n) tryCatch(susie_rss(z = z, R = R, n = n, L = 10, coverage = 0.95, min_abs_corr = 0.5, max_iter = 500, check_prior = FALSE), error = function(e) NULL)
    s1 <- fit(setNames(d$zx, d$ID), nx); s2 <- fit(setNames(d$zy, d$ID), ny)
    ncs1 <- if (is.null(s1)) NA else length(s1$sets$cs); ncs2 <- if (is.null(s2)) NA else length(s2$sets$cs)
    base <- data.table(aptamer = w$aptamer, outcome = tg, lead = w$lead, nsnps = nrow(d), ncs_pqtl = ncs1, ncs_gwas = ncs2, PP4_abf = w$PP4_abf, PP3_abf = w$PP3_abf,
                       conv_pqtl = if (is.null(s1)) NA else s1$converged, conv_gwas = if (is.null(s2)) NA else s2$converged)
    if (is.na(ncs1) || is.na(ncs2) || ncs1 == 0 || ncs2 == 0) { res[[length(res) + 1]] <- base[, note := "no credible set in one trait"]; next }
    for (s in c("s1", "s2")) { o <- get(s); names(o$pip) <- d$ID; colnames(o$alpha) <- d$ID; assign(s, o) }
    cs <- suppressWarnings(suppressMessages(coloc.susie(s1, s2)))
    sm <- as.data.table(cs$summary)
    to_rs <- function(h) { v <- d[ID == h]; if (nrow(v)) v$rsids else h }
    sm[, `:=`(hit1_rsid = sapply(hit1, to_rs), hit2_rsid = sapply(hit2, to_rs))]
    res[[length(res) + 1]] <- cbind(base, sm[, .(idx1, idx2, hit1 = hit1_rsid, hit2 = hit2_rsid, PP3 = PP.H3.abf, PP4 = PP.H4.abf)], note = "")
  }
}
C <- rbindlist(res, fill = TRUE)
C[, gene := vapply(strsplit(aptamer, "_"), `[`, "", 3)]
fwrite(C, file.path(out, "coloc_susie_pqtl.tsv"), sep = "\t")
B <- C[, .(nsnps = nsnps[1], conv_pqtl = conv_pqtl[1], conv_gwas = conv_gwas[1], ncs_pqtl = ncs_pqtl[1], ncs_gwas = ncs_gwas[1], PP4_abf = PP4_abf[1], PP3_abf = PP3_abf[1],
           PP4_susie = if (all(is.na(PP4))) NA_real_ else max(PP4, na.rm = TRUE), hit = if (all(is.na(PP4))) NA_character_ else hit1[which.max(PP4)], note = note[1]), by = .(gene, aptamer, outcome)]
B[, coloc_susie := !is.na(PP4_susie) & PP4_susie > 0.8]
fwrite(B, file.path(out, "coloc_susie_pqtl_best.tsv"), sep = "\t")
options(width = 220); print(B[order(outcome, -PP4_susie), .(outcome, gene, nsnps, ncs_pqtl, ncs_gwas, PP4_abf = round(PP4_abf, 3), PP3_abf = round(PP3_abf, 3), PP4_susie = round(PP4_susie, 3), hit, coloc_susie, note)])
