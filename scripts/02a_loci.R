# Step 2a: define genome-wide significant loci.
#   every variant with P < 5e-8 gets a region [POS - 500 kb, POS + 500 kb];
#   overlapping regions on the same chromosome are merged into one locus;
#   the lead SNP of a locus is the variant with the smallest P (largest LOG10P).
# Usage: Rscript 02a_loci.R [TAG ...]   (default: every meta/<TAG>.tsv.gz)
suppressPackageStartupMessages({ library(data.table) })
root <- "."
flank <- 5e5; thr <- -log10(5e-8)
tags <- commandArgs(TRUE)
if (!length(tags)) tags <- sub("\\.tsv\\.gz$", "", list.files(file.path(root, "meta"), pattern = "\\.tsv\\.gz$"))
dir.create(file.path(root, "meta/loci"), showWarnings = FALSE)

summ <- list()
for (tag in tags) {
  d <- fread(file.path(root, "meta", paste0(tag, ".tsv.gz")), colClasses = list(character = c("A1", "A2", "RSID")))
  g <- d[LOG10P > thr]; rm(d); invisible(gc())
  setorder(g, CHR, POS)
  # new locus whenever this variant's region starts after the furthest end so far on the chromosome
  g[, new := c(TRUE, (POS[-1] - flank) > cummax(POS + flank)[-.N]), by = CHR]
  g[, LOCUS := cumsum(new)]
  loc <- g[, .(LOCUS_START = max(1, min(POS) - flank), LOCUS_END = max(POS) + flank,
               N_GWS_SNPS = .N), by = .(LOCUS, CHR)]
  lead <- g[g[, .I[which.max(LOG10P)], by = LOCUS]$V1]
  lead[, new := NULL]
  out <- loc[lead, on = .(LOCUS, CHR)]
  setnames(out, c("SNP", "POS", "RSID"), c("LEAD_SNP", "LEAD_POS", "LEAD_RSID"))
  setcolorder(out, c("LOCUS", "CHR", "LOCUS_START", "LOCUS_END", "N_GWS_SNPS", "LEAD_SNP", "LEAD_RSID", "LEAD_POS"))
  fwrite(out, file.path(root, "meta/loci", paste0(tag, ".loci.tsv")), sep = "\t")
  summ[[tag]] <- data.table(analysis = tag, n_gws_snps = nrow(g), n_loci = nrow(out),
                            n_lead_single_study = sum(out$N_STUDIES == 1))
  message(sprintf("%s: %d GWS variants -> %d loci", tag, nrow(g), nrow(out)))
}
s <- rbindlist(summ)
fwrite(s, file.path(root, "meta/loci/loci_summary.tsv"), sep = "\t")
print(s)
