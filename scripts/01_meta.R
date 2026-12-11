# Step 1: fixed-effect inverse-variance weighted meta-analysis (same model as METAL SCHEME STDERR).
#   single-ancestry: Rscript 01_meta.R <TRAIT> <ANC>   inputs = harmonized studies of that trait/ancestry
#   multi-ancestry:  Rscript 01_meta.R <TRAIT> ALL     inputs = the ancestry-level results of that trait
# Output: meta/<TRAIT>_<ANC>.tsv.gz. A1 is the effect allele; Direction follows the order in meta/<..>.studies.txt
suppressPackageStartupMessages({ library(data.table) })
root <- "."
args <- commandArgs(TRUE); trait <- args[1]; anc <- args[2]
st <- fread(file.path(root, "scripts/studies.tsv"))[trait, on = "trait"]
dir.create(file.path(root, "meta"), showWarnings = FALSE)

if (anc == "ALL") {
  labs <- intersect(c("EUR", "AFR", "HIS", "ASN"), unique(st$anc))
  files <- file.path(root, "meta", paste0(trait, "_", labs, ".tsv.gz"))
} else {
  labs <- st[anc, on = "anc", id]
  files <- file.path(root, "harmonized", paste0(labs, ".tsv.gz"))
}
stopifnot(all(file.exists(files)))

acc <- NULL
for (i in seq_along(files)) {
  d <- fread(files[i], select = c("SNP", "CHR", "POS", "A1", "A2", "EAF", "BETA", "SE", "N", "RSID"),
             colClasses = list(character = c("A1", "A2", "RSID")))
  d[, `:=`(w = 1 / SE^2, sgn = fifelse(BETA > 0, "+", fifelse(BETA < 0, "-", "0")))]
  d[is.na(N), N := 0]
  if (is.null(acc)) {
    acc <- d[, .(SNP, CHR, POS, A1, A2, RSID, sw = w, swb = w * BETA, swb2 = w * BETA^2,
                 nsum = N, feaf = EAF * N, k = 1L, Direction = sgn)]
  } else {
    new <- d[!acc, on = "SNP", .(SNP, CHR, POS, A1, A2, RSID, sw = 0, swb = 0, swb2 = 0,
                                  nsum = 0, feaf = 0, k = 0L, Direction = strrep("?", i - 1))]
    acc <- rbindlist(list(acc, new))
    acc[, Direction := paste0(Direction, "?")]
    acc[d, on = "SNP", `:=`(sw = sw + i.w, swb = swb + i.w * i.BETA, swb2 = swb2 + i.w * i.BETA^2,
                            nsum = nsum + i.N, feaf = feaf + i.EAF * i.N, k = k + 1L,
                            Direction = paste0(substr(Direction, 1, i - 1), i.sgn),
                            RSID = fifelse(RSID == "." | is.na(RSID), i.RSID, RSID))]
  }
  rm(d); invisible(gc())
  message(sprintf("added %s: %d variants in union", labs[i], nrow(acc)))
}

acc[, `:=`(BETA = swb / sw, SE = sqrt(1 / sw))]
acc[, Z := BETA / SE]
acc[, `:=`(P = 2 * pnorm(-abs(Z)), LOG10P = -(pnorm(-abs(Z), log.p = TRUE) + log(2)) / log(10))]
acc[, Q := pmax(swb2 - swb^2 / sw, 0)]
acc[, `:=`(Q_P = fifelse(k > 1, pchisq(Q, k - 1, lower.tail = FALSE), NA_real_),
           I2 = fifelse(k > 1 & Q > 0, pmax(0, (Q - (k - 1)) / Q), NA_real_))]
acc[, EAF := fifelse(nsum > 0, feaf / nsum, NA_real_)]
out <- acc[, .(SNP, CHR, POS, A1, A2, EAF, BETA, SE, Z, P, LOG10P, N = nsum, N_STUDIES = k,
               Direction, Q, Q_P, I2, RSID)]
rm(acc); invisible(gc())
setorder(out, CHR, POS)
tag <- paste0(trait, "_", anc)
fwrite(out, file.path(root, "meta", paste0(tag, ".tsv.gz")), sep = "\t", compress = "gzip")
writeLines(labs, file.path(root, "meta", paste0(tag, ".studies.txt")))

# summary: lambda (variants in >=2 inputs if possible). Loci are defined in 02a_loci.R
sub <- if (length(files) > 1) out[N_STUDIES >= 2] else out
lambda <- median(sub$Z^2) / qchisq(0.5, 1)
sm <- data.table(analysis = tag, inputs = paste(labs, collapse = ","), n_variants = nrow(out),
                 n_variants_ge2 = sum(out$N_STUDIES >= 2), lambda_gc = round(lambda, 4),
                 n_gws_variants = sum(out$P < 5e-8))
fwrite(sm, file.path(root, "meta", paste0(tag, ".summary.tsv")), sep = "\t")
print(sm)
