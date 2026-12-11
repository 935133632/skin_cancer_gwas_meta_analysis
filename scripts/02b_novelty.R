# Step 2b: classify loci as known / novel against published skin-cancer associations (P < 5e-8, GRCh38).
#   known set: loci reported in published skin-cancer GWAS articles (main text or supplementary tables of 32 papers),
#              known_loci/known_published_skin_cancer.tsv (curated separately)
#   known (distance): a reported SNP lies inside the locus region (i.e. within 500 kb of a GWS SNP of the locus)
#   known (LD):       otherwise, r2 >= 0.1 between the lead SNP and any reported SNP within +-500 kb
#   novel:            neither; novel_LD_unchecked: lead SNP absent from the LD reference
# LD reference: EUR and ALL analyses -> 1000G EUR GRCh38 (503 samples; position + allele match);
#               HIS -> 1000G AMR, AFR -> 1000G AFR, ASN -> 1000G EAS (GRCh37 panels, rsID match).
# Usage: Rscript scripts/02b_novelty.R
# Output: meta/loci/novelty_1kg/<TAG>.loci_novelty.tsv, novel_loci_all.tsv, novelty_summary.tsv
suppressPackageStartupMessages({ library(data.table) })
root   <- "."
plink  <- "resources/plink/plink"
ref38  <- "resources/1000G_hg38/1KG.EUR.hg38"
ref19  <- "resources/1kg.v3/"
r2_thr <- 0.1
ld_win <- 5e5                                    # LD window, +-500 kb
outdir <- file.path(root, "meta/loci/novelty_1kg"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
tmp    <- file.path(root, "known_loci/tmp/1kg_500kb"); dir.create(tmp, showWarnings = FALSE, recursive = TRUE)

# ---- known associations ----
k <- fread(file.path(root, "known_loci/known_published_skin_cancer.tsv"), colClasses = "character")
cp <- k$CHR == "NA" & grepl("^chr[0-9]+:[0-9]+$", k$RSID)      # unmapped chr:pos IDs (GRCh38 submissions)
k[cp, `:=`(CHR = sub("^chr([0-9]+):.*", "\\1", RSID), POS = sub(".*:", "", RSID))]
k <- k[CHR %in% as.character(1:22)][, `:=`(CHR = as.integer(CHR), POS = as.integer(POS))]
k[, RSID1 := sub(";.*", "", RSID)]
known <- k[, .(TRAITS = paste(sort(unique(query_trait)), collapse = ";"),
               STUDIES = paste(sort(unique(paste0(FIRST_AUTHOR, " (", ACCESSION, ")"))), collapse = ";"),
               RSID = RSID1[1]), by = .(CHR, POS)]
fwrite(known, file.path(root, "known_loci/known_positions_published_hg38.tsv"), sep = "\t")
message(nrow(known), " unique known positions")

bim38 <- fread(paste0(ref38, ".bim"), col.names = c("CHR", "ID", "cm", "POS", "B1", "B2"))[CHR %in% 1:22]
ld_ref <- function(anc) switch(anc, EUR = , ALL = "EUR38", HIS = "AMR", AFR = "AFR", ASN = "EAS")

# r2 between a set of lead SNP IDs and everything within ld_win, via plink
plink_r2 <- function(bfile, ids, tag, chr = NULL) {
  if (!length(ids)) return(data.table())
  lf <- file.path(tmp, paste0(tag, ".leads")); writeLines(unique(ids), lf)
  outp <- file.path(tmp, tag)
  system2(plink, c("--bfile", shQuote(bfile), "--r2", "--ld-snp-list", shQuote(lf),
                   "--ld-window-kb", ld_win / 1000, "--ld-window", 999999, "--ld-window-r2", 0,
                   if (!is.null(chr)) c("--chr", chr), "--out", shQuote(outp)), stdout = FALSE, stderr = FALSE)
  f <- paste0(outp, ".ld"); if (!file.exists(f)) return(data.table())
  fread(f)[, .(SNP_A, CHR_B, BP_B, SNP_B, R2)]
}

all_out <- list(); summ <- list()
for (lf in list.files(file.path(root, "meta/loci"), pattern = "\\.loci\\.tsv$", full.names = TRUE)) {
  tag <- sub("\\.loci\\.tsv$", "", basename(lf)); anc <- sub(".*_", "", tag)
  L <- fread(lf, colClasses = list(character = c("A1", "A2", "LEAD_RSID")))
  if (!nrow(L)) next
  # distance criterion: known SNP inside the merged locus region
  inreg <- known[L, on = .(CHR, POS >= LOCUS_START, POS <= LOCUS_END), nomatch = 0L,
                 .(LOCUS = i.LOCUS, kpos = x.POS, krs = x.RSID, ktr = x.TRAITS)]
  dsum <- inreg[, .(N_KNOWN_IN_REGION = .N,
                    KNOWN_IN_REGION = paste(head(unique(fifelse(krs == "" | is.na(krs), as.character(kpos), krs)), 10), collapse = ";"),
                    KNOWN_TRAITS = paste(sort(unique(unlist(strsplit(ktr, ";")))), collapse = ";")), by = LOCUS]
  L <- dsum[L, on = "LOCUS"]; L[is.na(N_KNOWN_IN_REGION), N_KNOWN_IN_REGION := 0L]

  # LD criterion for loci without a known SNP in the region
  cand <- L[N_KNOWN_IN_REGION == 0]
  L[, `:=`(LD_REF = ld_ref(anc), LEAD_IN_REF = NA, MAX_R2_KNOWN = NA_real_, MAX_R2_SNP = NA_character_)]
  if (nrow(cand)) {
    if (ld_ref(anc) == "EUR38") {
      # lead -> panel ID by position and alleles
      cand[, `:=`(LEAD_POS = as.integer(LEAD_POS))]
      m <- bim38[cand, on = .(CHR, POS = LEAD_POS), nomatch = 0L,
                 .(LOCUS = i.LOCUS, ID = x.ID, ok = (x.B1 == i.A1 & x.B2 == i.A2) | (x.B1 == i.A2 & x.B2 == i.A1))][ok == TRUE]
      m <- m[!duplicated(LOCUS)]
      m[bim38, on = .(ID), CHR := i.CHR]
      ld <- rbindlist(lapply(unique(m$CHR), function(c) plink_r2(ref38, m[CHR == c, ID], paste0(tag, "_chr", c), chr = c)))
      if (nrow(ld)) {
        ld <- ld[m, on = .(SNP_A = ID), nomatch = 0L]
        hit <- ld[known, on = .(CHR_B = CHR, BP_B = POS), nomatch = 0L, .(LOCUS, R2, kid = fifelse(i.RSID == "", paste0(CHR_B, ":", BP_B), i.RSID))]
      } else hit <- data.table(LOCUS = integer(), R2 = numeric(), kid = character())
      L[, LEAD_IN_REF := fifelse(N_KNOWN_IN_REGION > 0, NA, LOCUS %in% m$LOCUS)]
    } else {
      bf <- paste0(ref19, ld_ref(anc))
      ids <- cand[grepl("^rs", LEAD_RSID), LEAD_RSID]
      bim <- fread(paste0(bf, ".bim"), select = 2, col.names = "ID")
      ids <- intersect(ids, bim$ID)
      ld <- plink_r2(bf, ids, tag)
      if (nrow(ld)) {
        ld <- ld[cand[, .(LOCUS, LEAD_RSID)], on = .(SNP_A = LEAD_RSID), nomatch = 0L]
        hit <- ld[known[RSID != ""], on = .(SNP_B = RSID), nomatch = 0L, .(LOCUS, R2, kid = SNP_B)]
      } else hit <- data.table(LOCUS = integer(), R2 = numeric(), kid = character())
      L[, LEAD_IN_REF := fifelse(N_KNOWN_IN_REGION > 0, NA, LEAD_RSID %in% ids)]
    }
    if (nrow(hit)) {
      best <- hit[order(-R2)][!duplicated(LOCUS)]
      L[best, on = "LOCUS", `:=`(MAX_R2_KNOWN = i.R2, MAX_R2_SNP = i.kid)]
    }
  }
  L[, STATUS := fcase(N_KNOWN_IN_REGION > 0, "known_distance",
                      !is.na(MAX_R2_KNOWN) & MAX_R2_KNOWN >= r2_thr, "known_LD",
                      LEAD_IN_REF == FALSE, "novel_LD_unchecked",
                      default = "novel")]
  setcolorder(L, c("LOCUS", "CHR", "LOCUS_START", "LOCUS_END", "N_GWS_SNPS", "LEAD_SNP", "LEAD_RSID", "LEAD_POS",
                   "STATUS", "N_KNOWN_IN_REGION", "KNOWN_IN_REGION", "KNOWN_TRAITS", "LD_REF", "LEAD_IN_REF",
                   "MAX_R2_KNOWN", "MAX_R2_SNP"))
  setorder(L, CHR, LOCUS_START)
  fwrite(L, file.path(outdir, paste0(tag, ".loci_novelty.tsv")), sep = "\t")
  nov <- L[STATUS %in% c("novel", "novel_LD_unchecked")]
  if (nrow(nov)) all_out[[tag]] <- cbind(ANALYSIS = tag, nov)
  summ[[tag]] <- data.table(analysis = tag, n_loci = nrow(L), known_distance = sum(L$STATUS == "known_distance"),
                            known_LD = sum(L$STATUS == "known_LD"), novel = sum(L$STATUS == "novel"),
                            novel_LD_unchecked = sum(L$STATUS == "novel_LD_unchecked"),
                            novel_multi_input = sum(nov$N_STUDIES >= 2))
}
fwrite(rbindlist(all_out, fill = TRUE), file.path(outdir, "novel_loci_all.tsv"), sep = "\t")
s <- rbindlist(summ); fwrite(s, file.path(outdir, "novelty_summary.tsv"), sep = "\t"); print(s)
