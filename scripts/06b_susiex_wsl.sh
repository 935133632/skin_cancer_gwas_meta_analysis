#!/bin/bash
# Runs SuSiEx for every job in downstream/finemap/susiex/<TRAIT>/jobs.tsv inside WSL (10 parallel jobs).
# Called from Git Bash:  MSYS_NO_PATHCONV=1 wsl.exe -d Ubuntu -- bash "./scripts/06b_susiex_wsl.sh" <TRAIT>
tr=$1
res="./downstream/finemap/susiex/$tr"
out="$HOME/susiex_work/$tr"; mkdir -p "$out"; cp "$res"/*.sst "$res/jobs.tsv" "$out"/
# panels restricted to the job regions on the WSL disk once per trait (reading the genome-wide panel over /mnt per locus is slow)
tail -n +2 "$out/jobs.tsv" | awk -F'	' '{print $2"	"$3"	"$4"	L"$1}' > "$out/jobs.range"
for ref in $(tail -n +2 "$out/jobs.tsv" | cut -f8 | tr ',' '
' | sort -u); do
  pop=$(basename $ref)
  [ -s "$out/ref_$pop.bed" ] || resources/plink/plink --bfile $ref       --extract range "$out/jobs.range" --maf 0.01 --make-bed --memory 4000 --out "$out/ref_$pop" > /dev/null
done
sx=resources/SuSiEx/bin_static/SuSiEx
pl=resources/plink/plink
run1() {  # LOCUS CHR BP_START BP_END ANC N SST REF LD
  local L=$1
  [ -s "$out/L$L.summary" ] && return 0
  local nanc=$(echo "$5" | tr ',' '\n' | wc -l)
  rep() { yes "$1" | head -n $nanc | paste -sd, ; }
  local sst=$(echo "$7" | tr ',' '\n' | sed "s#^#$out/#" | paste -sd,)
  local ld=$(echo "$9" | tr ',' '\n' | sed "s#^#$out/#" | paste -sd,)
  $sx --sst_file="$sst" --n_gwas="$6" --ref_file="$(echo "$8" | sed "s#[^,]*/#$out/ref_#g")" --ld_file="$ld" \
      --out_dir="$out" --out_name="L$L" --chr=$2 --bp=$3,$4 \
      --chr_col=$(rep 1) --snp_col=$(rep 2) --bp_col=$(rep 3) --a1_col=$(rep 4) --a2_col=$(rep 5) \
      --eff_col=$(rep 6) --se_col=$(rep 7) --pval_col=$(rep 8) \
      --plink=$pl --keep-ambig=True --mult-step=True --maf=0.01 --level=0.95 --min_purity=0.5 \
      --pval_thresh=1e-5 --max_iter=100 --threads=1 > "$out/L$L.log" 2>&1
  rm -f "$out"/L$L.*.ld* "$out"/L$L.*.ld_*
}
export -f run1; export out sx pl
head -n $(( ${2:-100000} + 1 )) "$out/jobs.tsv" | tail -n +2 | cut -f1-9 | tr '\t' '\034' | \
  xargs -d '\n' -P 10 -I{} bash -c 'IFS=$'"'"'\034'"'"' read -r a b c d e f g h i <<< "{}"; run1 "$a" "$b" "$c" "$d" "$e" "$f" "$g" "$h" "$i"'
cp "$out"/L*.summary "$out"/L*.cs "$out"/L*.snp "$out"/L*.log "$res"/ 2>/dev/null
echo "done $tr: $(ls "$out"/L*.summary 2>/dev/null | wc -l) summaries"
