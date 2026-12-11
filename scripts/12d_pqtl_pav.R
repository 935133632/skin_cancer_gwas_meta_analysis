# Step 12d: epitope / protein-altering-variant (PAV) check for supported protein-skin cancer pairs (12a MR FDR < 0.05 and 12b/12c PP.H4 > 0.8).
#   A cis instrument that is, or is in LD (r2 >= 0.6, 1000G EUR, +-500 kb) with, a protein-altering variant in the target gene can change
#   SomaScan aptamer binding without changing protein abundance. Variant consequences from Ensembl VEP REST (canonical transcripts);
#   only public rsIDs are sent.
# Output: downstream/pqtl_mr/pav_check.tsv (one row per protein-altering variant found), pav_summary.tsv (one row per aptamer)
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
root <- "."; out <- file.path(root, "downstream/pqtl_mr")
P0 <- "resources/decode_pqtl"
PLINK <- "resources/plink/plink"; LD_EUR <- "resources/1kg.v3/EUR"
panel <- readRDS(file.path(P0, "protein_instrument_panel_r001.rds"))
mr <- fread(file.path(out, "mr_primary.tsv"))[panel == "r001" & fdr < 0.05]
co <- fread(file.path(out, "coloc_pqtl.tsv"))
su <- if (file.exists(file.path(out, "coloc_susie_pqtl_best.tsv"))) fread(file.path(out, "coloc_susie_pqtl_best.tsv"))[coloc_susie == TRUE, .(aptamer, outcome)] else data.table(aptamer = character(), outcome = character())
cp <- unique(rbind(co[coloc == TRUE, .(aptamer, outcome)], su))   # coloc.abf or coloc.susie PP.H4 > 0.8
apts <- unique(cp[paste(aptamer, outcome) %in% mr[, paste(aptamer, outcome)], aptamer])
cat("aptamers to check:", length(apts), "\n")

vep <- function(ids) { res <- list()
  for (ch in split(ids, ceiling(seq_along(ids) / 50))) { tf <- tempfile(); writeLines(toJSON(list(ids = ch), auto_unbox = TRUE), tf); x <- NULL
    for (i in 1:4) { js <- system2("curl", c("-s", "-m", "300", "-H", "Content-Type:application/json", "-H", "Accept:application/json", "-X", "POST", "-d", paste0("@", tf), "https://rest.ensembl.org/vep/human/id?canonical=1"), stdout = TRUE)
      x <- tryCatch(fromJSON(paste(js, collapse = ""), simplifyVector = FALSE), error = function(e) NULL); if (is.list(x) && length(x) && is.null(x$error)) break; x <- NULL; Sys.sleep(10 * i) }
    if (is.null(x)) { message("VEP batch failed: ", paste(head(ch, 3), collapse = ",")); failed <<- c(failed, ch); next }
    for (v in x) for (t in v$transcript_consequences) res[[length(res) + 1]] <- data.table(rsid = v$id, vep_gene = t$gene_symbol, cons = paste(t$consequence_terms, collapse = ","), aa = if (is.null(t$amino_acids)) NA_character_ else t$amino_acids) }
  rbindlist(res, fill = TRUE) }
PAVC <- "missense|stop_gained|stop_lost|start_lost|frameshift|inframe|protein_altering|splice_donor|splice_acceptor"

wd <- tempfile(); dir.create(wd); pav <- list(); summ <- list(); failed <- character(0)
for (apt in apts) {
  g <- strsplit(apt, "_")[[1]][3]; ins <- panel[[apt]]; f <- file.path(wd, "iv.txt"); writeLines(ins$rsid, f)
  unlink(file.path(wd, "pr.ld"))
  system2(PLINK, c("--bfile", LD_EUR, "--memory", 4000, "--ld-snp-list", f, "--r2", "--ld-window-kb", 500, "--ld-window", 99999, "--ld-window-r2", 0.6, "--out", file.path(wd, "pr"), "--silent"), stdout = FALSE, stderr = FALSE)
  pr <- if (file.exists(file.path(wd, "pr.ld"))) fread(file.path(wd, "pr.ld"), select = c("SNP_A", "SNP_B", "R2")) else data.table(SNP_A = character(), SNP_B = character(), R2 = numeric())
  cand <- unique(c(ins$rsid, pr$SNP_B)); cand <- cand[grepl("^rs[0-9]+$", cand)]; v <- vep(cand); if (!nrow(v)) v <- data.table(rsid = character(), vep_gene = character(), cons = character(), aa = character()); v <- v[vep_gene == g & grepl(PAVC, cons)]
  if (nrow(v)) { v <- v[!duplicated(rsid)]; v[, `:=`(aptamer = apt, gene = g, is_iv = rsid %in% ins$rsid)]
    v[, best_r2_with_iv := sapply(rsid, function(s) if (s %in% ins$rsid) 1 else max(pr[SNP_B == s, R2]))]; pav[[apt]] <- v }
  summ[[apt]] <- data.table(aptamer = apt, gene = g, n_iv = nrow(ins), n_checked = length(cand), n_pav = nrow(v), pav_is_iv = any(v$is_iv),
                            pav_variants = if (nrow(v)) paste(paste0(v$rsid, "(", v$aa, ",r2=", round(v$best_r2_with_iv, 2), ")"), collapse = ";") else "")
}
P <- rbindlist(pav, fill = TRUE); S <- rbindlist(summ)
fwrite(P, file.path(out, "pav_check.tsv"), sep = "\t"); fwrite(S, file.path(out, "pav_summary.tsv"), sep = "\t")
writeLines(failed, file.path(out, "pav_vep_failed_ids.txt")); cat("VEP failed ids:", length(failed), "
"); options(width = 220); print(S)
