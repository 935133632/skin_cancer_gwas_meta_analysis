# Step 6: multi-ancestry fine-mapping with SuSiEx (Yuan et al. 2024).
#   traits / ancestries: SKIN (EUR, HIS, AFR, ASN), BCC (EUR, HIS), MEL (EUR, HIS); SCC has EUR only (see SuSiE).
#   loci: multi-ancestry loci (meta/loci/<TRAIT>_ALL.loci.tsv); skipped: MHC and loci overlapping a locus that was
#         excluded from EUR conditional analysis (downstream/cojo/<TRAIT>_EUR/final/excluded_loci.tsv) - same rule
#         as for COJO/SuSiE.
#   input: ancestry-specific meta-analyses (meta/<TRAIT>_<ANC>.tsv.gz), matched to the LD panel by rsID; hg19
#          positions taken from the panel. LD panels (1kg.v3, hg19): EUR -> EUR, HIS -> AMR, AFR -> AFR, ASN -> EAS.
#   region: variants of the locus region (hg38 bounds); loci with > 12000 EUR variants: lead +-1 Mb.
#   an ancestry is used for a locus if it has >= 200 variants there; N = median N of the locus variants.
#   SuSiEx: --mult-step True --keep-ambig True --maf 0.01 --level 0.95 --min_purity 0.5 --pval_thresh 1e-5
# SST/LD in jobs.tsv are file names: 6b copies the inputs to a WSL work directory without spaces (SuSiEx calls plink
# through the shell, so paths with spaces break), runs there and copies .summary/.cs/.snp/.log back.
# Usage: Rscript 06a_susiex.R prep <TRAIT>   -> per-locus inputs + jobs file
#        bash 06b_susiex_wsl.sh <TRAIT>       (WSL) -> runs SuSiEx
#        Rscript 06a_susiex.R summary <TRAIT> -> downstream/finemap/susiex/<TRAIT>.susiex_cs.tsv, .susiex_loci.tsv
suppressPackageStartupMessages(library(data.table))
root <- "."; sw <- "resources"
args <- commandArgs(TRUE); mode <- args[1]; tr <- args[2]
anc <- list(SKIN = c("EUR", "HIS", "AFR", "ASN"), BCC = c("EUR", "HIS"), MEL = c("EUR", "HIS"))[[tr]]
panel <- c(EUR = "EUR", HIS = "AMR", AFR = "AFR", ASN = "EAS")
out <- file.path(root, "downstream/finemap/susiex", tr); dir.create(out, recursive = TRUE, showWarnings = FALSE)
wsl <- function(p) sub("^([A-Za-z]):", "/mnt/\\L\\1", p, perl = TRUE)

if (mode == "prep") {
  loci <- fread(file.path(root, "meta/loci", paste0(tr, "_ALL.loci.tsv")))
  ex <- fread(file.path(root, "downstream/cojo", paste0(tr, "_EUR"), "final/excluded_loci.tsv"))
  loci[, SKIP := ""]
  loci[CHR == 6 & LOCUS_END >= 28510120 & LOCUS_START <= 33480577, SKIP := "MHC"]
  for (j in seq_len(nrow(ex)))
    loci[SKIP == "" & CHR == ex$CHR[j] & LOCUS_END >= ex$LOCUS_START[j] & LOCUS_START <= ex$LOCUS_END[j],
         SKIP := paste("overlaps COJO-excluded EUR locus", ex$LOCUS[j])]
  run <- loci[SKIP == ""]
  win <- run[, .(CHR, S = LOCUS_START, E = LOCUS_END, LOCUS)]
  dat <- list()
  for (a in anc) {
    d <- fread(file.path(root, "meta", paste0(tr, "_", a, ".tsv.gz")),
               select = c("CHR", "POS", "RSID", "A1", "A2", "BETA", "SE", "P", "N"))
    d <- d[win, on = .(CHR, POS >= S, POS <= E), nomatch = 0L, .(LOCUS, CHR, POS = x.POS, RSID, A1, A2, BETA, SE, P, N)]
    b <- fread(file.path(sw, "1kg.v3", paste0(panel[[a]], ".bim")), select = c(1, 2, 4), col.names = c("bCHR", "RSID", "BP"))
    d <- d[b, on = "RSID", nomatch = 0L][bCHR == CHR]
    d <- d[!RSID %in% RSID[duplicated(paste(LOCUS, RSID))]]
    dat[[a]] <- d; rm(b); gc()
    message(a, ": ", nrow(d), " variant-locus rows")
  }
  jobs <- list()
  for (i in seq_len(nrow(run))) {
    l <- run[i]; e <- dat$EUR[LOCUS == l$LOCUS]
    note <- ""
    if (nrow(e) > 12000) {
      keep <- function(x) x[abs(POS - l$LEAD_POS) <= 1e6]; note <- "restricted to lead +-1Mb"
    } else keep <- identity
    use <- character(); ns <- integer(); files <- character()
    for (a in anc) {
      x <- keep(dat[[a]][LOCUS == l$LOCUS])
      if (nrow(x) < 200) next
      x <- x[N >= 0.8 * max(N)]
      f <- file.path(out, sprintf("L%d.%s.sst", l$LOCUS, a))
      fwrite(x[, .(CHR, SNP = RSID, BP, A1, A2, BETA, SE, P)], f, sep = "\t")
      use <- c(use, a); ns <- c(ns, as.integer(median(x$N))); files <- c(files, f)
    }
    if (!"EUR" %in% use) next
    bp <- range(keep(dat$EUR[LOCUS == l$LOCUS])$BP)
    jobs[[length(jobs) + 1]] <- data.table(LOCUS = l$LOCUS, CHR = l$CHR, BP_START = bp[1], BP_END = bp[2],
      ANC = paste(use, collapse = ","), N = paste(ns, collapse = ","),
      SST = paste(basename(files), collapse = ","),
      REF = paste(wsl(file.path(sw, "1kg.v3", panel[use])), collapse = ","),
      LD = paste(sprintf("L%d.%s.ld", l$LOCUS, use), collapse = ","), NOTE = note)
  }
  J <- rbindlist(jobs)
  fwrite(J, file.path(out, "jobs.tsv"), sep = "\t")
  fwrite(loci[, .(LOCUS, CHR, LOCUS_START, LOCUS_END, LEAD_SNP, LEAD_RSID, P, SKIP)], file.path(out, "loci_status.tsv"), sep = "\t")
  message(sprintf("%s: %d ALL loci, %d skipped (MHC / COJO-excluded), %d jobs; ancestries per job: %s",
                  tr, nrow(loci), sum(loci$SKIP != ""), nrow(J), paste(names(table(J$ANC)), table(J$ANC), collapse = "; ")))
}

if (mode == "summary") {
  J <- fread(file.path(out, "jobs.tsv")); st <- fread(file.path(out, "loci_status.tsv"))
  cs <- list(); L <- list()
  for (i in seq_len(nrow(J))) {
    l <- J[i]; pre <- file.path(out, paste0("L", l$LOCUS))
    sm <- paste0(pre, ".summary"); cf <- paste0(pre, ".cs")
    if (!file.exists(sm)) { L[[i]] <- data.table(LOCUS = l$LOCUS, N_CS = NA_integer_, NOTE = "no output"); next }
    head <- readLines(sm)
    if (any(grepl("FAIL|not converge", head, ignore.case = TRUE)) && !file.exists(cf)) {
      L[[i]] <- data.table(LOCUS = l$LOCUS, N_CS = NA_integer_, NOTE = "did not converge"); next }
    s <- tryCatch(fread(sm, skip = "CS_ID"), error = function(e) data.table())
    c <- tryCatch(fread(cf), error = function(e) data.table())
    L[[i]] <- data.table(LOCUS = l$LOCUS, ANC = l$ANC, N_CS = nrow(s), NOTE = l$NOTE)
    if (nrow(c)) cs[[i]] <- cbind(LOCUS = l$LOCUS, ANC_USED = l$ANC, c)
    if (nrow(s)) L[[i]][, CS_INFO := paste(apply(s, 1, paste, collapse = "|"), collapse = " ; ")]
  }
  L <- rbindlist(L, fill = TRUE); CS <- rbindlist(cs, fill = TRUE)
  L <- st[, .(LOCUS, CHR, LOCUS_START, LOCUS_END, LEAD_SNP, LEAD_RSID, P, SKIP)][L, on = "LOCUS"]
  fwrite(L, file.path(root, "downstream/finemap/susiex", paste0(tr, ".susiex_loci.tsv")), sep = "\t")
  fwrite(CS, file.path(root, "downstream/finemap/susiex", paste0(tr, ".susiex_cs.tsv")), sep = "\t")
  message(sprintf("%s: %d loci run, %d credible sets, failed/no output: %d", tr, nrow(L), sum(L$N_CS, na.rm = TRUE), sum(is.na(L$N_CS))))
}
