# Step 15c: are lead-variant effects different across BCC, melanoma and cSCC?
#   Generalised Cochran Q (2 df) and pairwise difference tests, with the error correlation between the subtype
#   meta-analyses (shared controls and cases) set to the cross-trait LDSC intercepts (03_ldsc.R).
# Inputs : meta/{BCC,MEL,SCC}_EUR.tsv.gz, downstream/ldsc/rg.tsv, meta/loci/annotated/<TRAIT>_EUR.loci_annotated.tsv
# Output : downstream/sensitivity/subtype_heterogeneity.tsv
suppressPackageStartupMessages(library(data.table))
dir.create("downstream/sensitivity", recursive = TRUE, showWarnings = FALSE)
root <- "."; tr <- c("BCC", "MEL", "SCC")
L <- rbindlist(lapply(c("SKIN", tr), function(t) fread(file.path(root, "meta/loci/annotated", paste0(t, "_EUR.loci_annotated.tsv")))[, TRAIT := t]), fill = TRUE)
rg <- fread(file.path(root, "downstream/ldsc/rg.tsv")); R <- diag(3); dimnames(R) <- list(tr, tr)
for (i in 1:nrow(rg)) if (rg$T1[i] %in% tr) R[rg$T1[i], rg$T2[i]] <- R[rg$T2[i], rg$T1[i]] <- rg$CROSS_INTERCEPT[i]
# distinct regions
setorder(L, CHR, LOCUS_START); L[, n := c(TRUE, LOCUS_START[-1] > cummax(LOCUS_END)[-.N]), by = CHR]; L[, REGION := cumsum(n)]
for (t in tr) { d <- fread(file.path(root, "meta", paste0(t, "_EUR.tsv.gz")), select = c("SNP", "BETA", "SE", "P"))
  L[d, on = .(LEAD_SNP = SNP), (paste0(c("B_", "S_", "P_"), t)) := .(i.BETA, i.SE, i.P)] }
B <- as.matrix(L[, paste0("B_", tr), with = FALSE]); S <- as.matrix(L[, paste0("S_", tr), with = FALSE])
L[, Q_HET := sapply(1:.N, function(i) { if (anyNA(B[i, ])) return(NA_real_); V <- solve(R * outer(S[i, ], S[i, ])); b <- B[i, ]
  m <- sum(V %*% b) / sum(V); sum((b - m) * (V %*% (b - m))) })]
L[, P_HET := pchisq(Q_HET, 2, lower.tail = FALSE)]
for (p in combn(1:3, 2, simplify = FALSE)) { i <- p[1]; j <- p[2]
  L[, (paste0("P_", tr[i], "_", tr[j])) := 2 * pnorm(-abs((B[, i] - B[, j]) / sqrt(S[, i]^2 + S[, j]^2 - 2 * R[i, j] * S[, i] * S[, j])))] }
fwrite(L, file.path(root, "downstream/sensitivity/subtype_heterogeneity.tsv"), sep = "\t")
print(R)
bonf <- 0.05 / uniqueN(L$REGION)
L[, FDR := p.adjust(P_HET, "BH"), by = TRAIT]
print(L[, .(n = .N, tested = sum(!is.na(P_HET)), nominal = sum(P_HET < .05, na.rm = TRUE), fdr05 = sum(FDR < .05, na.rm = TRUE), bonf = sum(P_HET < bonf, na.rm = TRUE)), by = TRAIT])
K <- L[TRAIT %in% tr]
own <- function(t, reg) reg %in% K[TRAIT == t]$REGION
K[, OTHER := mapply(function(t, r) any(K$REGION == r & K$TRAIT != t), TRAIT, REGION)]
cat("loci significant in one subtype only (region-level):\n")
print(K[, .(n = .N, het_nom = sum(P_HET < .05, na.rm = TRUE), het_bonf = sum(P_HET < bonf, na.rm = TRUE), het_fdr = sum(FDR < .05, na.rm = TRUE)), by = .(TRAIT, OTHER)])
# specific = differs from BOTH other subtypes
K[, SPEC := fcase(TRAIT == "BCC", pmax(P_BCC_MEL, P_BCC_SCC), TRAIT == "MEL", pmax(P_BCC_MEL, P_MEL_SCC), TRAIT == "SCC", pmax(P_BCC_SCC, P_MEL_SCC))]
K[, STRONGEST := abs(get(paste0("B_", TRAIT))) == pmax(abs(B_BCC), abs(B_MEL), abs(B_SCC)), by = TRAIT]
print(K[, .(spec05 = sum(SPEC < .05 & STRONGEST, na.rm = TRUE), spec_bonf = sum(SPEC < bonf & STRONGEST, na.rm = TRUE)), by = .(TRAIT, OTHER)])
print(K[SPEC < bonf & STRONGEST, .(TRAIT, CYTOBAND, LEAD_RSID, NEAREST_PC_GENE, STATUS, B_BCC, B_MEL, B_SCC, P_HET, SPEC, OTHER)][order(TRAIT, SPEC)], nrows = 80)
print(L[NEAREST_PC_GENE %in% c("KIF7", "STING1", "PARD6G", "PARD3", "LLGL2", "ASIP", "CTSS", "MC1R", "TP53", "IRF4", "PADI6") | grepl("KIF7", PC_GENES_IN_LOCUS),
  .(TRAIT, NEAREST_PC_GENE, LEAD_RSID, B_BCC, B_MEL, B_SCC, P_BCC, P_MEL, P_SCC, P_HET)])
