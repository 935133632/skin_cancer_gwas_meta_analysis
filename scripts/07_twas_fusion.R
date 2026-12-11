# Step 7: TWAS with FUSION (GTEx v8 EUR weights, two skin tissues; LD reference = FUSION LDREF, 1000G EUR hg19).
#   FUSION matches SNPs by rsID, so positions/build of the meta results do not matter here.
#   sumstats: rsID, A1, A2, Z = BETA/SE, N from the EUR meta-analysis.
#   significance: Bonferroni over all gene models tested in both tissues (per trait).
# Usage: Rscript 07_twas_fusion.R <TAG> [n_workers=8]
# Output: downstream/twas/<TAG>.twas.tsv (all genes), <TAG>.twas_sig.tsv, raw per-chromosome output in <TAG>/
suppressPackageStartupMessages({ library(data.table); library(parallel) })
root <- normalizePath(".")   # absolute, because FUSION is run from its own directory
args <- commandArgs(TRUE); tag <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 8
sw <- normalizePath("resources", mustWork = FALSE)
tissues <- c("GTExv8.EUR.Skin_Sun_Exposed_Lower_leg", "GTExv8.EUR.Skin_Not_Sun_Exposed_Suprapubic")
out <- file.path(root, "downstream/twas", tag); dir.create(out, recursive = TRUE, showWarnings = FALSE)

ss <- file.path(out, paste0(tag, ".sumstats"))
if (!file.exists(ss)) {
  d <- fread(file.path(root, "meta", paste0(tag, ".tsv.gz")), select = c("RSID", "A1", "A2", "BETA", "SE", "N"),
             colClasses = list(character = c("A1", "A2", "RSID")))
  d <- d[grepl("^rs[0-9]+$", RSID) & nchar(A1) == 1 & nchar(A2) == 1]
  d <- d[!RSID %in% RSID[duplicated(RSID)]]
  fwrite(d[, .(SNP = RSID, A1, A2, Z = BETA / SE, N = round(N))], ss, sep = "\t")
}

jobs <- CJ(tissue = tissues, chr = 1:22)
run <- function(i) {
  tis <- jobs$tissue[i]; chr <- jobs$chr[i]
  o <- file.path(out, paste0(tis, ".chr", chr, ".dat"))
  if (file.exists(o)) return(0L)
  setwd(file.path(sw, "fusion_twas"))          # FUSION sources utils/ relative to the working directory
  system2("Rscript",
          c(shQuote(file.path(sw, "fusion_twas/FUSION.assoc_test.R")),
            "--sumstats", shQuote(ss),
            "--weights", shQuote(file.path(sw, "fusion_weights", paste0(tis, ".pos"))),
            "--weights_dir", shQuote(file.path(sw, "fusion_weights")),
            "--ref_ld_chr", shQuote(file.path(sw, "LDREF/1000G.EUR.")),
            "--chr", chr, "--out", shQuote(o)),
          stdout = paste0(o, ".log"), stderr = paste0(o, ".log"))
}
cl <- makeCluster(nw); clusterExport(cl, c("jobs", "out", "ss", "sw"))
invisible(parLapplyLB(cl, seq_len(nrow(jobs)), run)); stopCluster(cl)

fs <- list.files(out, pattern = "\\.dat$", full.names = TRUE)
r <- rbindlist(lapply(fs, function(f) fread(file = f)), fill = TRUE)
r <- r[!is.na(TWAS.P)]
thr <- 0.05 / nrow(r)
r[, `:=`(TISSUE = sub("GTExv8.EUR.", "", PANEL), BONF_SIG = TWAS.P < thr, GENE = sub("\\..*", "", ID))]
setorder(r, TWAS.P)
fwrite(r, file.path(root, "downstream/twas", paste0(tag, ".twas.tsv")), sep = "\t")
fwrite(r[BONF_SIG == TRUE], file.path(root, "downstream/twas", paste0(tag, ".twas_sig.tsv")), sep = "\t")
message(sprintf("%s: %d gene models tested (%d files), Bonferroni P < %.2e: %d models, %d unique genes",
                tag, nrow(r), length(fs), thr, sum(r$BONF_SIG), uniqueN(r[BONF_SIG == TRUE, GENE])))
