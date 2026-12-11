"""Step 11: melanocyte sensitivity analysis (why melanoma does not reach Bonferroni for melanocytes in the cell-type analysis, step 10).

Hypothesis-driven, single-cell-type test (no correction across 34 clusters): MAGMA competitive gene-set test of
melanocyte-specific genes from Reynolds 2021 healthy skin, at several specificity cut-offs (top 1, 2, 5, 10%),
and the same sets with pigmentation genes (GO:BP pigmentation) removed, to see whether a melanocyte signal is
carried only by pigmentation genes. Keratinocyte (Undifferentiated_KC) and T helper (Th) sets are run as comparators.
Specificity = cluster mean / sum of cluster means of log1p(CP10k), genes with max cluster mean > 0.1.
Outputs: downstream/enrichment/magma/input/melanocyte_sensitivity.sets,
         downstream/enrichment/magma/sets/<T>_EUR.melano_sens.gsa.out.txt, downstream/enrichment/melanocyte_sensitivity.tsv
Run: python -I scripts/11_melanocyte_sensitivity.py
"""
import subprocess

import pandas as pd

ROOT = "."
MG = f"{ROOT}/downstream/enrichment/magma"
MAGMA = "resources/magma/magma.exe"
CUTS = [0.01, 0.02, 0.05, 0.10]
CLUSTERS = {"Melanocyte": "Melanocyte", "Undifferentiated_KC": "UndiffKC", "Th": "Th"}

E = pd.read_csv(f"{ROOT}/annotation/skin_scrna/reynolds_cluster_mean_log1p_cp10k.tsv.gz", sep="\t")
hg = pd.read_csv(f"{ROOT}/annotation/hgnc_complete_set.txt", sep="\t", usecols=["entrez_id", "ensembl_gene_id"], dtype=str).dropna()
e2z = dict(zip(hg.ensembl_gene_id, hg.entrez_id.str.replace(r"\.0$", "", regex=True)))
E["GENE"] = E.GENE_ID.map(e2z)
X = E.dropna(subset=["GENE"]).drop(columns=["GENE_ID", "SYMBOL"]).groupby("GENE").sum()
X = X[X.max(1) > 0.1]
S = X.div(X.sum(1), axis=0)

pig = set()
with open(f"{MG}/input/msigdb_sets.txt") as f:
    for line in f:
        p = line.split()
        if p[0] in ("GOBP_PIGMENTATION", "GOBP_PIGMENT_METABOLIC_PROCESS", "KEGG_MELANOGENESIS"):
            pig |= set(p[1:])

sets = {}
for cl, lab in CLUSTERS.items():
    r = S[cl].sort_values(ascending=False)
    for c in CUTS:
        g = list(r.index[: int(round(c * len(r)))])
        sets[f"{lab}_top{int(c * 100)}pct"] = g
        if cl == "Melanocyte":
            sets[f"{lab}_top{int(c * 100)}pct_noPigment"] = [x for x in g if x not in pig]
fn = f"{MG}/input/melanocyte_sensitivity.sets"
with open(fn, "w") as fh:
    for k, g in sets.items():
        fh.write(k + " " + " ".join(g) + "\n")

rows = []
for t in ["SKIN", "BCC", "MEL", "SCC"]:
    out = f"{MG}/sets/{t}_EUR.melano_sens"
    subprocess.run([MAGMA, "--gene-results", f"{MG}/gene/{t}_EUR.genes.raw", "--set-annot", fn, "--out", out],
                   check=True, stdout=subprocess.DEVNULL)
    R = pd.read_csv(out + ".gsa.out.txt", sep=r"\s+", comment="#")
    R["TRAIT"] = t
    rows.append(R)
R = pd.concat(rows)
R["SET"] = R.get("FULL_NAME", R.VARIABLE)
R["N_PIGMENT_GENES"] = R.SET.map(lambda s: len(set(sets[s]) & pig))
R = R[["TRAIT", "SET", "NGENES", "N_PIGMENT_GENES", "BETA", "SE", "P"]]
R.to_csv(f"{ROOT}/downstream/enrichment/melanocyte_sensitivity.tsv", sep="\t", index=False)
pd.set_option("display.width", 200)
print(R.pivot_table(index="SET", columns="TRAIT", values="P").map(lambda v: f"{v:.2g}").to_string())
