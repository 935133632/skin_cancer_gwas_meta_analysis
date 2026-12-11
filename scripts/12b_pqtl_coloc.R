# Step 12b: colocalisation of deCODE cis-pQTL signals with skin cancer, for aptamer x outcome pairs with MR FDR < 0.05 (main panel, 12a).
#   pQTL data: resources/deCODE_processed/sig/<aptamer>.region.tsv.gz (all variants within +-300 kb of each P < 5e-8, MAF >= 1% deCODE signal, GRCh38)
#   window: lead cis instrument +-250 kb (one window per independent cis signal of the aptamer, signals > 500 kb apart)
#   outcome: meta/<TAG>.tsv.gz matched on rsID and alleles (pQTL effect allele aligned to GWAS A1)
#   coloc.abf, default priors (p1 = p2 = 1e-4, p12 = 1e-5): pQTL type "quant", sdY = 1 (rank-inverse-normal levels), N = median deCODE N;
#   GWAS type "cc", s = EUR case fraction (studies.tsv), N = median meta N. MAF from deCODE ImpMAF.
#   calls: colocalised PP.H4 > 0.8 (as for the eQTL coloc, 8); strict PP.H4 >= 0.9 and PP.H4/PP.H3 > 3 also reported.
# Output: downstream/pqtl_mr/coloc_pqtl.tsv
suppressPackageStartupMessages({ library(data.table); library(coloc) })
root <- "."; out <- file.path(root, "downstream/pqtl_mr"); SIG <- "resources/deCODE_processed/sig"
P0 <- "resources/decode_pqtl"
panel <- readRDS(file.path(P0, "protein_instrument_panel_r001.rds"))
mr <- fread(file.path(out, "mr_primary.tsv"))[panel == "r001"]
pairs <- mr[fdr < 0.05, .(aptamer, gene, outcome)]
if (Sys.getenv("ALL_BONF01") == "1") pairs <- unique(rbind(pairs, mr[p < 1e-3, .(aptamer, gene, outcome)]))
cat("pairs:", nrow(pairs), "\n")
st <- fread(file.path(root, "scripts/studies.tsv"))[anc == "EUR"]

res <- list()
for (tg in unique(pairs$outcome)) {
  tr <- sub("_EUR$", "", tg); s_frac <- st[trait == tr, sum(ncase) / sum(ncase + nctrl)]
  g <- fread(file.path(root, "meta", paste0(tg, ".tsv.gz")), select = c("RSID", "A1", "A2", "EAF", "BETA", "SE", "P", "N"))[SE > 0 & !is.na(RSID)]
  setkey(g, RSID)
  for (apt in pairs[outcome == tg, aptamer]) {
    rg <- fread(file.path(SIG, paste0(apt, ".region.tsv.gz")))[se > 0 & !is.na(beta) & grepl("^rs", rsids) & maf >= 0.005]
    rg <- rg[!duplicated(rsids)]; setnames(rg, "rsids", "rsid")
    ins <- merge(panel[[apt]][, .(rsid, p)], rg[, .(rsid, chr, pos)], by = "rsid"); setorder(ins, chr, pos)
    if (!nrow(ins)) next
    ins[, sig := cumsum(c(TRUE, diff(pos) > 5e5 | chr[-1] != chr[-.N]))]; lead <- ins[order(p), .SD[1], by = sig]
    for (k in seq_len(nrow(lead))) {
      w <- rg[chr == lead$chr[k] & pos >= lead$pos[k] - 2.5e5 & pos <= lead$pos[k] + 2.5e5]
      d <- merge(w, g, by.x = "rsid", by.y = "RSID")
      same <- d$ea == d$A1 & d$oa == d$A2; swap <- d$ea == d$A2 & d$oa == d$A1
      d <- d[same | swap][, bx := fifelse(ea == A1, beta, -beta)]
      d <- d[!duplicated(rsid)]
      if (nrow(d) < 50) { res[[length(res) + 1]] <- data.table(aptamer = apt, outcome = tg, lead = lead$rsid[k], nsnps = nrow(d), note = "<50 shared SNPs"); next }
      invisible(capture.output(r <- suppressWarnings(suppressMessages(coloc.abf(
        dataset1 = list(snp = d$rsid, beta = d$bx, varbeta = d$se^2, type = "quant", sdY = 1, N = median(d$N.x), MAF = d$maf),
        dataset2 = list(snp = d$rsid, beta = d$BETA, varbeta = d$SE^2, type = "cc", s = s_frac, N = median(d$N.y)))))))
      s <- r$summary; top <- r$results$snp[which.max(r$results$SNP.PP.H4)]
      res[[length(res) + 1]] <- data.table(aptamer = apt, outcome = tg, lead = lead$rsid[k], chr = lead$chr[k], pos = lead$pos[k], nsnps = s[["nsnps"]],
        min_p_pqtl = min(d$p), min_p_gwas = min(d$P), PP0 = s[["PP.H0.abf"]], PP1 = s[["PP.H1.abf"]], PP2 = s[["PP.H2.abf"]], PP3 = s[["PP.H3.abf"]], PP4 = s[["PP.H4.abf"]],
        top_snp = top, top_snp_pp4 = max(r$results$SNP.PP.H4), top_snp_gwas_p = d[rsid == top, P])
    }
  }
}
C <- rbindlist(res, fill = TRUE); if (!"note" %in% names(C)) C[, note := NA_character_]
C[, gene := vapply(strsplit(aptamer, "_"), `[`, "", 3)]
C[, `:=`(coloc = !is.na(PP4) & PP4 > 0.8, coloc_strict = !is.na(PP4) & PP4 >= 0.9 & PP4 / PP3 > 3)]
fwrite(C, file.path(out, "coloc_pqtl.tsv"), sep = "\t")
options(width = 220)
print(C[order(outcome, -PP4), .(outcome, gene, aptamer, lead, nsnps, min_p_pqtl = signif(min_p_pqtl, 2), min_p_gwas = signif(min_p_gwas, 2), PP3 = round(PP3, 3), PP4 = round(PP4, 3), coloc, coloc_strict, note)])
