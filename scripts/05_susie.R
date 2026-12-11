# Step 5: SuSiE-RSS fine-mapping of EUR loci (1000G EUR hg38 LD, 503 samples).
#   loci: those analysed by COJO in the final pass (COJO == "conditional"); loci excluded from COJO
#         (MHC / > 5 signals / unstable joint effects) and loci whose lead is not in the panel are skipped.
#   variants: locus region, matched to 1000G, MAF >= 0.01 (downstream/cojo/<TAG>/ref_<TAG>), N >= 80% of locus max N
#   z = b / se aligned to the plink A1 allele; susie_rss(z, R, n = median N, L = 10), 95% credible sets.
# Usage: Rscript 05_susie.R <TAG> [n_workers=8]
# Output: downstream/finemap/susie/<TAG>.susie_cs.tsv (variants in credible sets),
#         <TAG>.susie_loci.tsv (one row per locus), <TAG>/locus_<L>.pip.tsv.gz (all PIPs)
suppressPackageStartupMessages({ library(data.table); library(parallel) })
root <- "."
args <- commandArgs(TRUE); tag <- args[1]; nw <- if (length(args) > 1) as.integer(args[2]) else 8
out <- file.path(root, "downstream/finemap/susie", tag); dir.create(out, recursive = TRUE, showWarnings = FALSE)

loci <- fread(file.path(root, "downstream/cojo", paste0(tag, ".cojo_loci.tsv")))[COJO == "conditional"]
ma   <- fread(file.path(root, "downstream/cojo", tag, paste0(tag, ".ma")))
bim  <- fread(file.path(root, "downstream/cojo", tag, paste0("ref_", tag, ".bim")),
              col.names = c("CHR", "SNP", "cm", "POS", "B1", "B2"))
d <- ma[bim, on = "SNP", nomatch = 0L]
d[, z := b / se][A1 != B1, z := -z]          # align to plink A1 (B1): plink r is for B1 dosage
d[, RSID := NA_character_]
rs <- fread(file.path(root, "meta", paste0(tag, ".tsv.gz")), select = c("CHR", "POS", "RSID", "P"))
d[rs, on = .(CHR, POS), RSID := i.RSID]

run_locus <- function(i) tryCatch(run_locus0(i), error = function(e)
  list(locus = data.table(LOCUS = loci$LOCUS[i], N_SNPS = NA_integer_, N_CS = NA_integer_, CONVERGED = FALSE,
                          NOTE = paste("error:", conditionMessage(e))), cs = NULL))
run_locus0 <- function(i) {
  suppressPackageStartupMessages({ library(data.table); library(susieR) })
  l <- loci[i]
  x <- d[CHR == l$CHR & POS >= l$LOCUS_START & POS <= l$LOCUS_END]
  x <- x[N >= 0.8 * max(N)]
  note <- ""
  if (nrow(x) > 12000) {                           # very large merged loci: lead +-1 Mb
    lp <- as.integer(sub("^[0-9]+:([0-9]+):.*", "\\1", l$LEAD_SNP))
    x <- x[abs(POS - lp) <= 1e6]; note <- "restricted to lead +-1Mb"
  }
  setorder(x, POS)
  tmp <- file.path(out, paste0("tmp_L", l$LOCUS)); writeLines(x$SNP, paste0(tmp, ".snps"))
  system2("resources/plink/plink",
          c("--bfile", shQuote(file.path(root, "downstream/cojo", tag, paste0("ref_", tag))),
            "--extract", shQuote(paste0(tmp, ".snps")), "--r", "square", "bin4", "--memory", "2000", "--out", shQuote(tmp)),
          stdout = FALSE, stderr = FALSE)
  ord <- fread(paste0(tmp, ".snps"), header = FALSE)$V1   # plink keeps .bim order (= position order)
  k <- nrow(x)
  if (!file.exists(paste0(tmp, ".ld.bin"))) stop("plink LD failed")
  R <- matrix(readBin(paste0(tmp, ".ld.bin"), "numeric", n = k * k, size = 4), k, k)
  unlink(list.files(out, pattern = paste0("^tmp_L", l$LOCUS, "\\."), full.names = TRUE))
  R[is.na(R)] <- 0; diag(R) <- 1
  fit <- tryCatch(susie_rss(z = x$z, R = R, n = median(x$N), L = 10, coverage = 0.95,
                            min_abs_corr = 0.5, max_iter = 500, check_prior = FALSE),
                  error = function(e) e)
  if (inherits(fit, "error"))
    return(list(locus = data.table(LOCUS = l$LOCUS, N_SNPS = k, N_CS = NA_integer_, CONVERGED = FALSE,
                                   NOTE = conditionMessage(fit)), cs = NULL))
  x[, PIP := fit$pip]
  fwrite(x[, .(SNP, RSID, CHR, POS, A1, A2, freq, b, se, p, N, PIP)],
         file.path(out, paste0("locus_", l$LOCUS, ".pip.tsv.gz")), sep = "\t")
  cs <- fit$sets$cs
  cst <- if (length(cs)) rbindlist(lapply(seq_along(cs), function(j) {
    idx <- cs[[j]]; pur <- fit$sets$purity[j, ]
    x[idx, .(LOCUS = l$LOCUS, CS = names(cs)[j], CS_SIZE = length(idx), CS_MIN_ABS_R = pur$min.abs.corr,
             SNP, RSID, CHR, POS, A1, A2, freq, b, se, p, PIP)][order(-PIP)]
  })) else NULL
  list(locus = data.table(LOCUS = l$LOCUS, N_SNPS = k, N_CS = length(cs), CONVERGED = fit$converged,
                          NOTE = note), cs = cst)
}

cl <- makeCluster(nw); clusterExport(cl, c("loci", "d", "out", "root", "tag", "run_locus0"))
invisible(clusterEvalQ(cl, suppressPackageStartupMessages({ library(data.table); library(susieR) })))
res <- parLapplyLB(cl, seq_len(nrow(loci)), run_locus); stopCluster(cl)

L <- rbindlist(lapply(res, `[[`, "locus"), fill = TRUE)
CS <- rbindlist(lapply(res, `[[`, "cs"), fill = TRUE)
L <- loci[, .(LOCUS, CHR, LOCUS_START, LOCUS_END, LEAD_SNP, LEAD_RSID, LEAD_P, COJO_SIGNALS = N_SIGNALS)][L, on = "LOCUS"]
if (nrow(CS)) {
  top <- CS[order(-PIP)][!duplicated(paste(LOCUS, CS)), .(LOCUS, CS, CS_SIZE, CS_MIN_ABS_R, TOP_SNP = SNP, TOP_RSID = RSID, TOP_PIP = PIP)]
  L[top[, .(CS_SIZES = paste(CS_SIZE, collapse = ","), TOP_SNPS = paste(TOP_RSID, collapse = ","),
            TOP_PIPS = paste(round(TOP_PIP, 3), collapse = ",")), by = LOCUS], on = "LOCUS",
    `:=`(CS_SIZES = i.CS_SIZES, TOP_SNPS = i.TOP_SNPS, TOP_PIPS = i.TOP_PIPS)]
}
setorder(L, CHR, LOCUS_START)
fwrite(L, file.path(root, "downstream/finemap/susie", paste0(tag, ".susie_loci.tsv")), sep = "\t")
fwrite(CS, file.path(root, "downstream/finemap/susie", paste0(tag, ".susie_cs.tsv")), sep = "\t")
cs1 <- if (nrow(CS)) CS[!duplicated(paste(LOCUS, CS))] else CS
message(sprintf("%s: %d loci fine-mapped (%d failed), %d credible sets; CS size <=5: %d, size 1: %d; variants PIP>0.5: %d",
                tag, nrow(L), sum(is.na(L$N_CS)), nrow(cs1), sum(cs1$CS_SIZE <= 5), sum(cs1$CS_SIZE == 1),
                if (nrow(CS)) sum(CS$PIP > 0.5) else 0L))
