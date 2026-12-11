#!/usr/bin/env bash
# Run inside WSL: GCTA-COJO per chromosome in parallel. Usage: bash 04b_cojo_gcta_wsl.sh <dir> <tag> <chr list...>
dir="$1"; tag="$2"; shift 2
root="$(pwd)"   # repository root
cd "$dir"
printf '%s\n' "$@" | xargs -P 8 -I{} "$root/resources/gcta/gcta64" \
  --bfile "ref_$tag" --chr {} --cojo-file "$tag.ma" --cojo-slct --cojo-p 5e-8 --cojo-wind 10000 \
  --cojo-collinear 0.9 --thread-num 2 --out "cojo_chr{}" > /dev/null 2>&1
