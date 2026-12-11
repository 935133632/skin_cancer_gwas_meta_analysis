#!/bin/bash
# Step 10: MAGMA v1.10 (Windows build) on the EUR meta-analyses.
#   (the Windows build appends .txt to every output file)
#   annotation: SNPs (1000G EUR .bim, hg19) to NCBI37.3 genes with a 35 kb upstream / 10 kb downstream window
#   gene analysis: SNP-wise mean model, LD from 1000G EUR (503 samples), per-SNP N from the meta (ncol=N);
#                  split into NB batches per trait and merged
#   gene-set analysis: MSigDB sets (competitive test)
#   gene-property analysis: GTEx v8 54 tissues and HPA single-cell types, each conditioned on the average expression
#                           (--gene-covar ... condition-hide=Average direction=greater)
# Usage: bash scripts/10_magma.sh [step]   step = annot | gene | sets | all (default all)
#   env TRAITS="SKIN" restricts the gene, set and property analyses to the listed traits (default all four)
set -e
MAGMA=resources/magma/magma.exe
REF=resources/1kg.v3/EUR
LOC=resources/magma_ref/NCBI37.3.gene.loc
D="./downstream/enrichment/magma"
IN="$D/input"; NB=${NB:-5}
step=${1:-all}
mkdir -p "$D/gene" "$D/sets" "$D/logs"

if [[ $step == annot || $step == all ]]; then
  "$MAGMA" --annotate window=35,10 --snp-loc "$REF.bim" --gene-loc "$LOC" --out "$D/gene/NCBI37_w35_10"
fi

if [[ $step == gene || $step == all ]]; then
  for t in ${TRAITS:-SKIN BCC MEL SCC}; do
    for b in $(seq 1 $NB); do
      "$MAGMA" --bfile "$REF" --pval "$IN/${t}_EUR.pval" use=SNP,P ncol=N --gene-annot "$D/gene/NCBI37_w35_10.genes.annot.txt" \
        --batch $b $NB --out "$D/gene/${t}_EUR" > "$D/logs/${t}_gene_b$b.txt" 2>&1 &
    done
  done
  wait
  for t in ${TRAITS:-SKIN BCC MEL SCC}; do
    "$MAGMA" --merge "$D/gene/${t}_EUR" --out "$D/gene/${t}_EUR"   # writes <T>_EUR.genes.raw only
    awk "FNR>1 || NR==1" "$D/gene/${t}_EUR".batch*_${NB}.genes.out.txt > "$D/gene/${t}_EUR.genes.out.txt"
  done
fi

if [[ $step == sets || $step == all ]]; then
  for t in ${TRAITS:-SKIN BCC MEL SCC}; do
    "$MAGMA" --gene-results "$D/gene/${t}_EUR.genes.raw" --set-annot "$IN/msigdb_sets.txt" \
      --out "$D/sets/${t}_EUR.msigdb" > "$D/logs/${t}_sets.txt" 2>&1 &
    "$MAGMA" --gene-results "$D/gene/${t}_EUR.genes.raw" --gene-covar "$IN/gtex_v8_54tissues.cov" \
      --model condition-hide=Average direction=greater --out "$D/sets/${t}_EUR.gtex" > "$D/logs/${t}_gtex.txt" 2>&1 &
    "$MAGMA" --gene-results "$D/gene/${t}_EUR.genes.raw" --gene-covar "$IN/hpa_single_cell_types.cov" \
      --model condition-hide=Average direction=greater --out "$D/sets/${t}_EUR.hpa" > "$D/logs/${t}_hpa.txt" 2>&1 &
    # skin scRNA-seq (Reynolds 2021; specificity inputs prepared separately): mean expression and top-10% specific genes
    if [[ -f "$IN/reynolds_skin_clusters.cov" ]]; then
      "$MAGMA" --gene-results "$D/gene/${t}_EUR.genes.raw" --gene-covar "$IN/reynolds_skin_clusters.cov" \
        --model condition-hide=Average direction=greater --out "$D/sets/${t}_EUR.reynolds" > "$D/logs/${t}_reynolds.txt" 2>&1 &
      "$MAGMA" --gene-results "$D/gene/${t}_EUR.genes.raw" --set-annot "$IN/reynolds_skin_top10pct.sets" \
        --out "$D/sets/${t}_EUR.reynolds_spec" > "$D/logs/${t}_reynolds_spec.txt" 2>&1 &
    fi
  done
  wait
fi
echo done
