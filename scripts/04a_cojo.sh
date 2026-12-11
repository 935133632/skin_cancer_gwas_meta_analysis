#!/usr/bin/env bash
# Step 4a: GCTA-COJO stepwise selection for one EUR meta-analysis (run from Git Bash on Windows).
#   reference: 1000G EUR hg38 (503 samples), loci regions only, MAF >= 0.01
#   gcta64 (Linux) runs inside WSL.
# Final pass: loci that failed an initial COJO pass are excluded. Usage: bash 04a_cojo.sh <TAG>
set -euo pipefail
tag="$1"
ROOT="."
OUT="$ROOT/downstream/cojo/$tag/final"
PLINK=resources/plink/plink
REF=resources/1000G_hg38/1KG.EUR.hg38

# inputs prepared beforehand in $OUT: $tag.ma (GCTA-COJO summary statistics), $tag.snplist, $tag.range (locus regions)

# reference subset: loci regions, matched SNPs, MAF >= 0.01
"$PLINK" --bfile "$REF" --extract "$OUT/$tag.snplist" --maf 0.01 --make-bed --out "$OUT/ref_$tag" > /dev/null

# COJO per chromosome, in parallel inside WSL
WOUT="./downstream/cojo/$tag/final"
chrs=$(cut -f1 "$OUT/$tag.range" | sort -un | tr '\n' ' ')
MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu -- bash "./scripts/04b_cojo_gcta_wsl.sh" "$WOUT" "$tag" $chrs 2>&1 | grep -v "Failed to translate" || true
# combine independent signals
rm -f "$OUT/$tag.jma.cojo"
first=1
for f in "$OUT"/cojo_chr*.jma.cojo; do
  if [ $first -eq 1 ]; then cat "$f"; first=0; else tail -n +2 "$f"; fi
done > "$OUT/$tag.jma.cojo"
echo "$tag: $(($(wc -l < "$OUT/$tag.jma.cojo")-1)) independent signals"
