# Step 9b: interpret AlphaGenome Atlas scores (step 9a) for fine-mapped, colocalised and novel-locus variants.
#   regulatory score of a variant = max |quantile| over skin tracks of the chromatin / transcription scorers
#     (DNASE, ATAC, CHIP_HISTONE, CHIP_TF, CAGE) -> REG_Q; expression score = max |quantile| of RNA_SEQ over genes and
#     skin tracks, protein-coding and lncRNA genes (GENCODE v46) -> EXPR_Q; splicing = max of SPLICE_SITE_USAGE / SPLICE_JUNCTIONS -> SPLICE_Q; AG_MAX = max of the three.
#     |quantile| >= 0.999 = stronger than 99.9% of common variants ("strong"; AlphaGenome calibration).
#   (1) credible sets (SuSiE, EUR): AlphaGenome-prioritised variant = highest AG_MAX in the set; compared with the
#       top-PIP variant; enrichment of strong variants among high-PIP (>= 0.5) vs low-PIP (< 0.1) members.
#   (2) high-confidence genes: RNA_SEQ effect of the coloc top SNP on the coloc gene in skin tracks; predicted direction
#       of the risk allele (risk allele = A1 if meta BETA > 0) compared with the TWAS Z sign.
#   (3) novel loci: lead-SNP regulatory scores and the gene with the largest predicted expression change.
# Output: downstream/alphagenome/ag_credible_sets.tsv, ag_high_confidence_genes.tsv, ag_novel_loci.tsv,
#         ag_summary.tsv
suppressPackageStartupMessages({ library(data.table) })

# ---------------- parameter block ----------------
root            <- "."
ad              <- file.path(root, "downstream/alphagenome")
strong_q        <- 0.999          # top 0.1% of common variants per track (max over tracks / genes / scorers inflates 0.99)
wong            <- c("#E69F00", "#56B4E9", "#009E73", "#CC79A7", "#D55E00", "#F0E442", "#0072B2", "#000000")
continuous_cmap <- "viridis"    # viridis family; continuous colour (unused) would use equal-count quantile breaks
traits          <- c(SKIN = "Skin cancer", BCC = "BCC", MEL = "Melanoma", SCC = "SCC")
# --------------------------------------------------

V <- fread(file.path(ad, "ag_variants.tsv"))
T <- fread(file.path(ad, "ag_track_summary.tsv"))
G <- fread(file.path(ad, "ag_gene_rnaseq.tsv.gz"))
gt <- fread(file.path(root, "annotation/gencode_v46_genes.tsv"))[, GENE_ID := sub("\\..*", "", GENE_ID)]
G[gt, on = "GENE_ID", GENE_TYPE := i.GENE_TYPE]
Gpl <- G[GENE_TYPE %in% c("protein_coding", "lncRNA")]   # strongest-gene summaries: protein-coding and lncRNA genes only
reg <- T[SCORER %in% c("DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CAGE"), .(REG_Q = max(MAX_ABS_Q, na.rm = TRUE),
          REG_TOP = paste0(SCORER[which.max(MAX_ABS_Q)], ":", BIOSAMPLE[which.max(MAX_ABS_Q)])), by = KEY]
spl <- T[grepl("SPLICE", SCORER), .(SPLICE_Q = max(MAX_ABS_Q, na.rm = TRUE)), by = KEY]
exq <- Gpl[order(-MAX_ABS_Q)][!duplicated(KEY), .(KEY, EXPR_Q = MAX_ABS_Q, EXPR_GENE = GENE_NAME, EXPR_Q_SIGNED = Q_AT_MAX, EXPR_CELL = BIOSAMPLE)]
S <- Reduce(function(a, b) merge(a, b, by = "KEY", all.x = TRUE), list(V, reg, spl, exq))
S[, AG_MAX := pmax(REG_Q, EXPR_Q, SPLICE_Q, na.rm = TRUE)]
S[, AG_CLASS := fcase(AG_MAX >= strong_q & EXPR_Q >= strong_q, "expression", AG_MAX >= strong_q & REG_Q >= strong_q, "chromatin",
                      AG_MAX >= strong_q & SPLICE_Q >= strong_q, "splicing", default = "none")]
keyof <- function(chr, pos, a1, a2) paste(chr, pos, pmin(a1, a2), pmax(a1, a2), sep = "_")

# ---- (1) credible sets ----
CS <- rbindlist(lapply(names(traits), function(t) {
  x <- fread(file.path(root, "downstream/finemap/susie", paste0(t, "_EUR.susie_cs.tsv")), colClasses = list(character = c("A1", "A2")))
  x[, `:=`(TRAIT = t, KEY = keyof(CHR, POS, A1, A2))]
}))
CS <- merge(CS, S[, .(KEY, REG_Q, EXPR_Q, SPLICE_Q, AG_MAX, AG_CLASS, EXPR_GENE, REG_TOP)], by = "KEY", all.x = TRUE)
CS[, CSID := paste(TRAIT, LOCUS, CS, sep = ":")]
cs_sum <- CS[!is.na(AG_MAX), {
  i <- which.max(PIP); j <- which.max(AG_MAX)
  .(TRAIT = TRAIT[1], CHR = CHR[1], N_SCORED = .N, TOP_PIP_RSID = RSID[i], TOP_PIP = PIP[i], TOP_PIP_AG = AG_MAX[i],
    AG_RSID = RSID[j], AG_PIP = PIP[j], AG_MAX = AG_MAX[j], AG_CLASS = AG_CLASS[j], AG_EXPR_GENE = EXPR_GENE[j],
    AG_REG = REG_TOP[j], SAME = i == j, N_STRONG = sum(AG_MAX >= strong_q))
}, by = CSID]
fwrite(cs_sum, file.path(ad, "ag_credible_sets.tsv"), sep = "\t")

# ---- (2) high-confidence genes: coloc top SNP -> coloc gene ----
H <- fread(file.path(root, "downstream/high_confidence_genes.tsv"))
ab <- setNames(names(traits), c("Skin cancer (overall)", "Basal cell carcinoma", "Melanoma", "Squamous cell carcinoma"))
H[, TRAIT := ab[SUBTYPE]]
co <- rbindlist(lapply(names(traits), function(t) fread(file.path(root, "downstream/coloc", paste0(t, "_EUR.coloc_h4.tsv")))[, TRAIT := t]))
co <- co[order(-PP.H4)][!duplicated(paste(TRAIT, GENE_ID))]
co[, c("TCHR", "TPOS", "TA1", "TA2") := tstrsplit(TOP_SNP, ":")][, `:=`(TCHR = as.integer(TCHR), TPOS = as.integer(TPOS))]
co[, KEY := keyof(TCHR, TPOS, TA1, TA2)]
HC <- merge(H[, .(TRAIT, GENE, GENE_NAME, TWAS_Z, MAX_PP_H4)], co[, .(TRAIT, GENE = GENE_ID, KEY, TOP_RSID, TCHR, TPOS, TA1, TA2)],
            by = c("TRAIT", "GENE"))
# meta beta of the top SNP (A1 = effect allele)
beta <- rbindlist(lapply(names(traits), function(t) {
  k <- unique(HC[TRAIT == t, .(TCHR, TPOS)])
  m <- fread(file.path(root, "meta", paste0(t, "_EUR.tsv.gz")), select = c("CHR", "POS", "A1", "A2", "BETA"))
  m[k, on = c(CHR = "TCHR", POS = "TPOS"), nomatch = 0][, TRAIT := t]
}))
HC <- merge(HC, beta[, .(TRAIT, TCHR = CHR, TPOS = POS, MA1 = A1, MA2 = A2, BETA)], by = c("TRAIT", "TCHR", "TPOS"), all.x = TRUE)
HC <- HC[is.na(MA1) | (paste(MA1, MA2) == paste(TA1, TA2) | paste(MA1, MA2) == paste(TA2, TA1))][!duplicated(paste(TRAIT, GENE))]
HC <- merge(HC, V[, .(KEY, REF, ALT)], by = "KEY", all.x = TRUE)
HC <- merge(HC, G[, .(KEY, GENE = GENE_ID, AG_GENE_Q = MAX_ABS_Q, AG_GENE_Q_SIGNED = Q_AT_MAX, AG_GENE_RAW = MEAN_RAW, AG_CELL = BIOSAMPLE)],
            by = c("KEY", "GENE"), all.x = TRUE)
HC[, RISK := fifelse(BETA > 0, MA1, MA2)]
HC[, RISK_EXPR_SIGN := sign(AG_GENE_RAW) * fifelse(ALT == RISK, 1, -1)]       # predicted expression change of the risk allele
HC[, CONCORDANT := RISK_EXPR_SIGN == sign(TWAS_Z)]
fwrite(HC[order(TRAIT, -AG_GENE_Q)], file.path(ad, "ag_high_confidence_genes.tsv"), sep = "\t")

# ---- (3) novel loci ----
NV <- fread(file.path(root, "meta/loci/annotated/novel_loci_annotated.tsv"), colClasses = list(character = c("A1", "A2")))
NV[, KEY := keyof(CHR, LEAD_POS, A1, A2)]
NV <- merge(NV[, .(ANALYSIS, LOCUS, CHR, CYTOBAND, LEAD_RSID, NEAREST_GENE, KEY)], S[, .(KEY, REG_Q, REG_TOP, EXPR_Q, EXPR_GENE, EXPR_CELL, SPLICE_Q, AG_MAX, AG_CLASS)],
            by = "KEY", all.x = TRUE)
fwrite(NV[order(-AG_MAX)], file.path(ad, "ag_novel_loci.tsv"), sep = "\t")

# ---- summary ----
sm <- rbind(
  data.table(ITEM = "variants scored", VALUE = nrow(S[!is.na(AG_MAX)])),
  data.table(ITEM = "variants strong (max |q| >= 0.999)", VALUE = S[AG_MAX >= strong_q, .N]),
  data.table(ITEM = "credible sets scored", VALUE = nrow(cs_sum)),
  data.table(ITEM = "credible sets: AlphaGenome top = top-PIP variant", VALUE = cs_sum[, sum(SAME)]),
  data.table(ITEM = "credible sets with >= 1 strong variant", VALUE = cs_sum[N_STRONG > 0, .N]),
  data.table(ITEM = "strong fraction, PIP >= 0.5", VALUE = round(CS[PIP >= 0.5 & !is.na(AG_MAX), mean(AG_MAX >= strong_q)], 3)),
  data.table(ITEM = "strong fraction, PIP < 0.1", VALUE = round(CS[PIP < 0.1 & !is.na(AG_MAX), mean(AG_MAX >= strong_q)], 3)),
  data.table(ITEM = "high-confidence gene pairs with AlphaGenome score", VALUE = HC[!is.na(AG_GENE_Q), .N]),
  data.table(ITEM = "  of which coloc gene |q| >= 0.999", VALUE = HC[AG_GENE_Q >= strong_q, .N]),
  data.table(ITEM = "  direction concordant with TWAS (|q| >= 0.999)", VALUE = HC[AG_GENE_Q >= strong_q, sum(CONCORDANT, na.rm = TRUE)]),
  data.table(ITEM = "novel loci with strong lead SNP", VALUE = NV[AG_MAX >= strong_q, .N]))
fwrite(sm, file.path(ad, "ag_summary.tsv"), sep = "\t"); print(sm)
pt <- CS[PIP >= 0.5 & !is.na(AG_MAX), sum(AG_MAX >= strong_q)]; nt <- CS[PIP >= 0.5 & !is.na(AG_MAX), .N]
pl <- CS[PIP < 0.1 & !is.na(AG_MAX), sum(AG_MAX >= strong_q)]; nl <- CS[PIP < 0.1 & !is.na(AG_MAX), .N]
print(fisher.test(matrix(c(pt, nt - pt, pl, nl - pl), 2)))
print(wilcox.test(CS[PIP >= 0.5, AG_MAX], CS[PIP < 0.1, AG_MAX]))
print(CS[!is.na(AG_MAX), .(N = .N, MED_REG = median(REG_Q), MED_EXPR = median(EXPR_Q), STRONG = mean(AG_MAX >= strong_q)), by = .(PIPBIN = cut(PIP, c(0, 0.05, 0.1, 0.2, 0.5, 1), include.lowest = TRUE))][order(PIPBIN)])
