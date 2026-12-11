# Step 8: colocalisation of EUR GWAS loci with GTEx v8 skin eQTL (eQTL Catalogue r7; downloaded separately).
#   loci: every EUR locus (meta/loci/<TAG>.loci.tsv), window = lead SNP +-500 kb; MHC skipped
#   genes: every gene with eQTL data in the window that has >= 50 shared variants and min eQTL P < 1e-4
#   variants: matched on chr:pos:alleles (hg38); eQTL ALT = effect allele, re-signed to GWAS A1
#   coloc.abf (default priors p1 = 1e-4, p2 = 1e-4, p12 = 1e-5):
#     GWAS  type "cc", beta/varbeta, s = EUR case fraction (studies.tsv), N = meta N, MAF from EAF
#     eQTL  type "quant", beta/varbeta, N = an / 2, MAF
#   colocalised: PP.H4 > 0.8
# Usage: Rscript 08_coloc_eqtl.R <TAG>
# Output: downstream/coloc/<TAG>.coloc.tsv (all locus x tissue x gene tests), <TAG>.coloc_h4.tsv (PP.H4 > 0.8)
suppressPackageStartupMessages({ library(data.table); library(coloc) })
root <- "."
tag <- commandArgs(TRUE)[1]; tr <- sub("_EUR$", "", tag)
ed <- file.path(root, "downstream/coloc/eqtl")
tissues <- c(QTD000316 = "Skin_Sun_Exposed", QTD000311 = "Skin_Not_Sun_Exposed")

st <- fread(file.path(root, "scripts/studies.tsv"))[trait == tr & anc == "EUR"]
s_frac <- sum(st$ncase) / sum(st$ncase + st$nctrl)

reg <- fread(file.path(ed, "regions.tsv"))
loci <- fread(file.path(root, "meta/loci", paste0(tag, ".loci.tsv")))
loci <- loci[!(CHR == 6 & LEAD_POS >= 28510120 & LEAD_POS <= 33480577)]
if (Sys.getenv("TEST") == "1") {                 # test: only loci whose eQTL files are already fetched
  ok <- reg[file.exists(file.path(ed, "QTD000316", FILE))]
  loci <- loci[ok, on = .(CHR, LEAD_POS >= START, LEAD_POS <= END), nomatch = 0L, x.LOCUS]
  loci <- fread(file.path(root, "meta/loci", paste0(tag, ".loci.tsv")))[LOCUS %in% loci]
}
g <- fread(file.path(root, "meta", paste0(tag, ".tsv.gz")), select = c("CHR", "POS", "A1", "A2", "EAF", "BETA", "SE", "N", "RSID"))
g <- g[CHR %in% unique(loci$CHR)]
setkey(g, CHR, POS)

res <- list()
for (i in seq_len(nrow(loci))) {
  l <- loci[i]; S <- l$LEAD_POS - 5e5; E <- l$LEAD_POS + 5e5
  r <- reg[CHR == l$CHR & START <= l$LEAD_POS & END >= l$LEAD_POS]
  gw <- g[CHR == l$CHR & POS >= S & POS <= E & SE > 0]
  gw <- gw[!duplicated(paste(POS, A1, A2))][, id := paste(POS, A1, A2)]
  for (q in names(tissues)) {
    f <- file.path(ed, q, r$FILE[1])
    if (!nrow(r) || !file.exists(f)) { res[[length(res) + 1]] <- data.table(LOCUS = l$LOCUS, TISSUE = tissues[[q]], NOTE = "no eQTL file"); next }
    e <- fread(f)
    if (!nrow(e)) next
    e <- e[position >= S & position <= E & se > 0 & !is.na(maf) & maf > 0]
    e[, `:=`(A1 = pmin(ref, alt), A2 = pmax(ref, alt))][alt != A1, beta := -beta]
    e[, id := paste(position, A1, A2)]
    e <- e[!duplicated(paste(gene_id, id))]
    genes <- e[, .(n = .N, minp = min(pvalue)), by = gene_id][minp < 1e-4]
    for (gn in genes$gene_id) {
      eg <- e[gene_id == gn]
      m <- merge(gw, eg[, .(id, eb = beta, ese = se, emaf = maf, an)], by = "id")
      if (nrow(m) < 50) next
      gmaf <- pmin(m$EAF, 1 - m$EAF)
      invisible(capture.output(cr <- suppressWarnings(suppressMessages(coloc.abf(
        dataset1 = list(snp = m$id, beta = m$BETA, varbeta = m$SE^2, type = "cc", s = s_frac, N = median(m$N), MAF = gmaf),
        dataset2 = list(snp = m$id, beta = m$eb, varbeta = m$ese^2, type = "quant", N = median(m$an) / 2, MAF = m$emaf))))))
      pp <- cr$summary
      top <- cr$results[which.max(cr$results$SNP.PP.H4), ]
      tm <- m[id == top$snp]
      res[[length(res) + 1]] <- data.table(
        LOCUS = l$LOCUS, CHR = l$CHR, LEAD_SNP = l$LEAD_SNP, LEAD_RSID = l$LEAD_RSID, LEAD_P = l$P,
        TISSUE = tissues[[q]], GENE_ID = gn, N_SNPS = nrow(m), MIN_EQTL_P = genes[gene_id == gn, minp],
        PP.H0 = pp[["PP.H0.abf"]], PP.H1 = pp[["PP.H1.abf"]], PP.H2 = pp[["PP.H2.abf"]],
        PP.H3 = pp[["PP.H3.abf"]], PP.H4 = pp[["PP.H4.abf"]],
        TOP_SNP = paste0(l$CHR, ":", sub(" ", ":", sub(" ", ":", top$snp))), TOP_RSID = tm$RSID[1],
        TOP_SNP_PP_H4 = top$SNP.PP.H4,
        # same sign = the GWAS risk-raising allele increases expression
        DIRECTION = ifelse(sign(tm$BETA[1]) == sign(tm$eb[1]), "same", "opposite"))
    }
  }
  if (i %% 20 == 0) message(tag, " ", i, "/", nrow(loci), " loci")
}
R <- rbindlist(res, fill = TRUE)

# gene symbols from the Human Protein Atlas table (Ensembl ID -> gene name), if present; else keep IDs
sym <- tryCatch(unique(fread("resources/hpa/rna_single_cell_type.tsv", select = 1:2,
                             col.names = c("GENE_ID", "GENE"))), error = function(e) NULL)
if (!is.null(sym) && "GENE_ID" %in% names(R)) R[sym, on = "GENE_ID", GENE := i.GENE]
if ("PP.H4" %in% names(R)) setorder(R, -PP.H4)
fwrite(R, file.path(root, "downstream/coloc", paste0(tag, ".coloc.tsv")), sep = "\t")
H4 <- if ("PP.H4" %in% names(R)) R[!is.na(PP.H4) & PP.H4 > 0.8] else R[0]
fwrite(H4, file.path(root, "downstream/coloc", paste0(tag, ".coloc_h4.tsv")), sep = "\t")
message(sprintf("%s: %d loci, %d locus-tissue-gene tests, PP.H4 > 0.8: %d tests, %d loci, %d genes; missing eQTL files: %d",
                tag, nrow(loci), sum(!is.na(R$PP.H4)), nrow(H4), uniqueN(H4$LOCUS), uniqueN(H4$GENE_ID),
                sum(R$NOTE == "no eQTL file", na.rm = TRUE)))
