# Step 15b: genetic correlations between BCC, melanoma and cSCC with and without MVP.
# Inputs: downstream/sensitivity/hm3_*_full / _noMVP from 15a_leave_one_out.R; same GenomicSEM settings as 03_ldsc.R.
# Output: downstream/sensitivity/rg_no_mvp.tsv
suppressPackageStartupMessages({ library(data.table); library(GenomicSEM) })
out <- normalizePath("downstream/sensitivity")   # absolute: munge/ldsc run inside munged/
ldref <- normalizePath("resources/1000G_ldscore/eur_w_ld_chr"); hm3 <- file.path(ldref, "w_hm3.snplist")
tr <- c("BCC_full", "MEL_full", "SCC_full", "BCC_noMVP", "MEL_noMVP", "SCC_noMVP")
wd <- file.path(out, "munged"); dir.create(wd, showWarnings = FALSE); setwd(wd)
for (t in tr) munge(files = file.path(out, paste0("hm3_", t, ".tsv.gz")), hm3 = hm3, trait.names = t, info.filter = 0.9, maf.filter = 0.01)
k <- length(tr)
L <- ldsc(paste0(tr, ".sumstats.gz"), rep(0.5, k), rep(NA, k), ldref, ldref, trait.names = tr, stand = TRUE, ldsc.log = file.path(tempdir(), "l"))
m <- matrix(0, k, k); m[lower.tri(m, diag = TRUE)] <- sqrt(diag(L$V_Stand))
r <- rbindlist(lapply(combn(k, 2, simplify = FALSE), function(p) data.table(T1 = tr[p[1]], T2 = tr[p[2]],
  RG = L$S_Stand[p[1], p[2]], SE = m[p[2], p[1]], INTERCEPT = L$I[p[1], p[2]])))
fwrite(r, file.path(out, "rg_no_mvp.tsv"), sep = "\t"); print(r)
