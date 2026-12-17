# Skin cancer GWAS meta-analysis

Analysis code for the genome-wide meta-analysis of overall skin cancer, basal cell carcinoma (BCC), cutaneous squamous
cell carcinoma (cSCC) and melanoma in FinnGen, the Million Veteran Program, UK Biobank, the Michigan Genomics
Initiative, the UCLA ATLAS biobank and the PLCO Cancer Screening Trial, with sensitivity analyses, fine-mapping, gene
prioritization, enrichment, plasma protein Mendelian randomization and druggability analyses.

The repository contains the core analysis scripts. Data extraction, quality control and harmonization, input
preparation, result summaries, annotation, plotting, table formatting and manuscript scripts are not included.

## Layout

All paths are relative to the repository root, and every script is run from the root, for example
`Rscript scripts/01_meta.R SKIN EUR`. The scripts expect this layout:

| Folder | Contents |
|---|---|
| `scripts/` | analysis scripts, numbered in run order; `studies.tsv` lists the input studies, their genome build and sample sizes |
| `harmonized/` | quality-controlled, GRCh38-harmonized summary statistics of each study (input to the meta-analysis; not included) |
| `meta/`, `downstream/`, `annotation/` | meta-analysis results, analysis inputs and outputs |
| `resources/` | external software and reference data (not included; see below) |

## Pipeline

| Step | Scripts | Analysis |
|---|---|---|
| 1 | `01_meta.R` | fixed-effect inverse-variance meta-analysis |
| 2 | `02_loci.R` | genome-wide significant loci |
| 3 | `03_ldsc.R` | genetic correlation between subtypes (LD score regression) |
| 4 | `04a_cojo.sh`, `04b_cojo_gcta_wsl.sh` | conditional analysis (GCTA-COJO) |
| 5 | `05_susie.R` | fine-mapping (SuSiE-RSS) |
| 6 | `06a_susiex.R`, `06b_susiex_wsl.sh` | multi-ancestry fine-mapping (SuSiEx; secondary analysis) |
| 7 | `07_twas_fusion.R` | TWAS (FUSION, GTEx v8 skin) |
| 8 | `08_coloc_eqtl.R` | colocalization with GTEx v8 skin eQTL |
| 9 | `09a_alphagenome_atlas.py`, `09b_alphagenome_summary.R` | AlphaGenome variant-effect scores and enrichment among fine-mapped variants |
| 10 | `10_magma.sh` | MAGMA gene, gene-set, tissue and cell-type analyses |
| 11 | `11_melanocyte_sensitivity.py` | melanocyte sensitivity analysis |
| 12 | `12a_pqtl_mr.R`, `12b_pqtl_coloc.R`, `12c_pqtl_coloc_susie.R`, `12d_pqtl_pav.R` | plasma protein cis-MR (deCODE), colocalization and protein-altering variant check |
| 13 | `13a_fenland_replication.R`, `13b_fenland_relaxed_iv.R` | replication in the Fenland study |
| 14 | `14a_druggability.py`, `14b_drug_target_edges.py` | druggability and drug-target links |
| 15 | `15a_leave_one_out.R`, `15b_ldsc_no_mvp.R`, `15c_subtype_heterogeneity.R` | sensitivity analyses: leave-one-cohort-out meta-analysis, genetic correlation without MVP, effect heterogeneity between subtypes |

Each script starts with a header that describes its inputs, method and outputs.

## Software

R 4.4.2 with data.table, susieR, coloc, GenomicSEM (LD score regression) and jsonlite; Mendelian randomization
estimators are implemented in the scripts. Python 3 with pandas, numpy, requests and alphagenome. PLINK 1.9, GCTA 1.94, SuSiEx, MAGMA
1.10 and FUSION. GCTA-COJO and SuSiEx were run under WSL (Ubuntu) and called from Git Bash on Windows.

## External resources

The scripts read these files from `resources/`:

| Path | Resource |
|---|---|
| `resources/plink/plink`, `resources/gcta/gcta64`, `resources/SuSiEx/`, `resources/magma/` | software binaries |
| `resources/1kg.v3/` | 1000 Genomes phase 3 reference panels (GRCh37; EUR, AMR, AFR, EAS) |
| `resources/1000G_hg38/` | 1000 Genomes EUR reference panel (GRCh38) |
| `resources/1000G_ldscore/` | LDSC European LD scores and HapMap3 SNP list |
| `resources/fusion_twas/`, `resources/fusion_weights/` | FUSION scripts and LD reference; GTEx v8 EUR weights |
| `resources/magma_ref/` | MAGMA gene locations (NCBI 37.3) |
| `resources/hpa/rna_single_cell_type.tsv` | Human Protein Atlas gene identifiers |
| `resources/decode_pqtl/`, `resources/deCODE_processed/` | deCODE plasma protein cis-pQTL instruments and regional summary statistics |
| `resources/gene_coords_hg38.tsv` | gene coordinates (GRCh38) |
| `resources/drugbank/` | DrugBank data (licensed separately) |

AlphaGenome scripts read the API key from the `ALPHAGENOME_API_KEY` environment variable or from a local key file that
is excluded from the repository.

## Data

GWAS summary statistics are available from FinnGen, the GWAS Catalog (MVP, UK Biobank and UCLA ATLAS), IEU OpenGWAS,
the Neale laboratory, the PLCO Atlas (GWAS Explorer) and BBJ; MGI and TPMI data are available on application to those studies. Protein QTL summary
statistics are available from deCODE (https://www.decode.com/summarydata/) and the Fenland study (Synapse
syn51824537).
