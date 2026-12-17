# Step 15a: leave-one-cohort-out (LOO) sensitivity analysis of the four European-ancestry meta-analyses.
#   Fixed-effect IVW, as in 01_meta.R, repeated with each study removed. Also writes HapMap3 subsets of the
#   full and no-MVP meta-analyses for LD score regression (15b).
# Inputs : harmonized/<ID>.tsv.gz, meta/<TRAIT>_EUR.studies.txt, meta/loci/annotated/<TRAIT>_EUR.loci_annotated.tsv
#          (loci of 02_loci.R with cytoband, nearest gene and known/novel STATUS; annotation step not included)
# Outputs: downstream/sensitivity/loo_leads.tsv (lead variants), loo_summary.tsv, hm3_<analysis>.tsv.gz
suppressPackageStartupMessages(library(data.table))
root <- "."; out <- file.path(root, "downstream/sensitivity"); dir.create(out, recursive = TRUE, showWarnings = FALSE)
st <- fread(file.path(root, "scripts/studies.tsv")); st[, NEFF := 4 / (1 / ncase + 1 / nctrl)]
H <- fread("resources/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist", select = 1)$SNP
thr <- -log10(5e-8); flank <- 5e5
lp <- function(z) -(pnorm(-abs(z), log.p = TRUE) + log(2)) / log(10)
nloci <- function(d) { if (!nrow(d)) return(0L); setorder(d, CHR, POS)
  sum(d[, c(TRUE, (POS[-1] - flank) > cummax(POS + flank)[-.N]), by = CHR]$V1) }
leads <- list(); summ <- list()
for (t in c("MEL", "SCC", "BCC", "SKIN")) {
  ids <- readLines(file.path(root, "meta", paste0(t, "_EUR.studies.txt")))
  L <- fread(file.path(root, "meta/loci/annotated", paste0(t, "_EUR.loci_annotated.tsv")))
  D <- rbindlist(lapply(ids, function(i) { d <- fread(file.path(root, "harmonized", paste0(i, ".tsv.gz")),
         select = c("SNP", "CHR", "POS", "A1", "A2", "EAF", "BETA", "SE", "RSID")); d[!is.na(POS)][, S := i] }))
  D[, `:=`(w = 1 / SE^2, wb = BETA / SE^2)]
  A <- D[, .(CHR = CHR[1], POS = POS[1], A1 = A1[1], A2 = A2[1], EAF = mean(EAF), RSID = RSID[1],
             sw = sum(w), swb = sum(wb)), by = SNP]
  for (i in c("none", ids)) {
    X <- copy(A)
    if (i != "none") { d <- D[S == i]; X[d, on = "SNP", `:=`(sw = sw - i.w, swb = swb - i.wb)]
      one <- D[S != i, .N, by = SNP]; X <- X[SNP %in% one$SNP] }
    X[, `:=`(BETA = swb / sw, SE = 1 / sqrt(sw))][, LOG10P := lp(BETA / SE)]
    g <- X[LOG10P > thr]
    r <- X[L, on = .(SNP = LEAD_SNP), .(TRAIT = t, EXCLUDED = i, SNP, LOCUS = i.LOCUS, CYTOBAND = i.CYTOBAND, RSID = i.LEAD_RSID, STATUS = i.STATUS,
           GENE = i.NEAREST_PC_GENE, BETA_FULL = i.BETA, P_FULL = i.P, BETA, SE, LOG10P)]
    r[, P := 10^-LOG10P]
    r[, GWS_IN_LOCUS := mapply(function(c, s, e) g[CHR == c & POS >= s & POS <= e, .N > 0], L$CHR, fifelse(L$LOCUS_START == 1, 1, L$LOCUS_START + flank), L$LOCUS_END - flank)]
    leads[[paste(t, i)]] <- r
    b <- r[!is.na(BETA)]
    summ[[paste(t, i)]] <- data.table(TRAIT = t, EXCLUDED = i, LOCI = nloci(g), LEADS = nrow(L), TESTABLE = nrow(b),
      SAME_DIR = b[, sum(sign(BETA) == sign(BETA_FULL))], P05 = b[, sum(P < .05 & sign(BETA) == sign(BETA_FULL))], LEAD_GWS = b[, sum(P < 5e-8)], LOCUS_GWS = sum(r$GWS_IN_LOCUS),
      NOVEL = nrow(L[STATUS == "novel"]), NOV_TEST = b[STATUS == "novel", .N], NOV_SAME = b[STATUS == "novel", sum(sign(BETA) == sign(BETA_FULL))],
      NOV_P05 = b[STATUS == "novel", sum(P < .05 & sign(BETA) == sign(BETA_FULL))], NOV_LOCUS_GWS = sum(r[STATUS == "novel"]$GWS_IN_LOCUS),
      SLOPE = b[, coef(lm(BETA ~ 0 + BETA_FULL, weights = 1 / SE^2))[[1]]])
    if (i == "none" || grepl("MVP", i)) { k <- setdiff(ids, i)
      n <- D[S %in% k & RSID %in% H, .(N = sum(st$NEFF[match(S, st$id)])), by = SNP]
      Y <- X[RSID %in% H][n, on = "SNP", nomatch = 0][, .(SNP = RSID, A1, A2, MAF = pmin(EAF, 1 - EAF), BETA, SE, P = 2 * pnorm(-abs(BETA / SE)), N)]
      fwrite(Y, file.path(out, paste0("hm3_", t, if (i == "none") "_full" else "_noMVP", ".tsv.gz")), sep = "\t") }
    print(summ[[paste(t, i)]]); flush.console()
  }
  rm(D, A, X); invisible(gc())
}
fwrite(rbindlist(leads), file.path(out, "loo_leads.tsv"), sep = "\t"); fwrite(rbindlist(summ), file.path(out, "loo_summary.tsv"), sep = "\t")
