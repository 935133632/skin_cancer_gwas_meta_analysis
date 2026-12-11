# Step 3: genetic correlations among SKIN, BCC, MEL and SCC by LD score regression on the EUR meta-analyses
#   (GenomicSEM implementation of LDSC; Python-2 ldsc not needed). Cross-trait intercepts absorb the shared
#   controls / sample overlap. Only rg is reported (no SNP heritability or single-trait intercept output).
#   Per-SNP sample size = sum of effective N, 4 / (1/case + 1/control), over the studies contributing to that SNP
#   (from the Direction string); with effective N the sample prevalence is 0.5.
# Inputs : meta/<TRAIT>_EUR.tsv.gz, scripts/studies.tsv, 1000G EUR LD scores (eur_w_ld_chr) and HapMap3 SNP list
# Outputs: downstream/ldsc/rg.tsv, downstream/ldsc/munged/<TRAIT>.sumstats.gz
suppressPackageStartupMessages({ library(data.table); library(GenomicSEM) })

# ---------------- parameter block ----------------
root   <- normalizePath(".")   # absolute: munge/ldsc run inside downstream/ldsc/munged
ldref  <- normalizePath("resources/1000G_ldscore/eur_w_ld_chr", mustWork = FALSE)
hm3    <- normalizePath("resources/1000G_ldscore/eur_w_ld_chr/w_hm3.snplist", mustWork = FALSE)
traits <- c("SKIN", "BCC", "MEL", "SCC")
# --------------------------------------------------
out <- file.path(root, "downstream/ldsc"); dir.create(file.path(out, "munged"), recursive = TRUE, showWarnings = FALSE)
st  <- fread(file.path(root, "scripts/studies.tsv"))
st[, NEFF := 4 / (1 / ncase + 1 / nctrl)]
H <- fread(hm3, select = 1)$SNP

files <- character()
for (t in traits) {
  fin <- file.path(out, "munged", paste0(t, "_input.tsv.gz"))
  if (!file.exists(fin)) {
    ids  <- readLines(file.path(root, "meta", paste0(t, "_EUR.studies.txt")))
    neff <- st[match(ids, id), NEFF]
    M <- fread(file.path(root, "meta", paste0(t, "_EUR.tsv.gz")), select = c("RSID", "A1", "A2", "EAF", "BETA", "SE", "P", "Direction"))
    M <- M[RSID %in% H]
    D <- do.call(cbind, lapply(seq_along(ids), function(i) substr(M$Direction, i, i) %in% c("+", "-")))
    M[, N := as.numeric(D %*% neff)]
    M <- M[, .(SNP = RSID, A1, A2, MAF = pmin(EAF, 1 - EAF), BETA, SE, P, N)]
    fwrite(M, fin, sep = "\t")
    message(t, ": ", nrow(M), " HapMap3 SNPs; median N_eff ", round(median(M$N)))
  }
  files[t] <- fin
}

old <- setwd(file.path(out, "munged"))
if (!all(file.exists(paste0(traits, ".sumstats.gz"))))
  munge(files = unname(files), hm3 = hm3, trait.names = traits, info.filter = 0.9, maf.filter = 0.01)
L <- ldsc(traits = paste0(traits, ".sumstats.gz"), sample.prev = rep(0.5, length(traits)), population.prev = rep(NA, length(traits)),
          ld = ldref, wld = ldref, trait.names = traits, stand = TRUE, ldsc.log = file.path(tempdir(), "ldsc"))
setwd(old)

k  <- length(traits)
sym_se <- function(V) { m <- matrix(0, k, k); m[lower.tri(m, diag = TRUE)] <- sqrt(diag(V)); m + t(m) - diag(diag(m)) }  # V: lower triangle by column
SEs <- sym_se(L$V_Stand)

rg <- rbindlist(lapply(combn(traits, 2, simplify = FALSE), function(p) {
  i <- match(p[1], traits); j <- match(p[2], traits)
  r <- L$S_Stand[i, j]; s <- SEs[i, j]
  data.table(T1 = p[1], T2 = p[2], RG = r, RG_SE = s, P = 2 * pnorm(-abs(r / s)), CROSS_INTERCEPT = L$I[i, j])
}))
fwrite(rg, file.path(out, "rg.tsv"), sep = "\t")
print(rg)
