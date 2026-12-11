"""Step 9a: AlphaGenome Atlas (precomputed AlphaGenome variant-effect scores) for skin-cancer variants, hg38.

Variants scored (deduplicated):
  * SuSiE-RSS 95% credible-set SNPs with PIP >= 0.01 (EUR SKIN, BCC, MEL, SCC; downstream/finemap/susie/<T>.susie_cs.tsv)
  * coloc top SNPs of gene-tissue pairs with PP.H4 > 0.8 (downstream/coloc/<T>.coloc_h4.tsv)
  * lead SNPs of novel loci (meta/loci/annotated/novel_loci_annotated.tsv)
Tracks: skin-related biosamples only (SKIN_TERMS below). Scorers: RNA_SEQ (gene-level, signed), DNASE, ATAC,
  CHIP_HISTONE, CHIP_TF, CAGE (signed), SPLICE_SITE_USAGE, SPLICE_JUNCTIONS (unsigned).
Reference allele: the Atlas rejects a wrong reference base, so A2>A1 is tried and then A1>A2.
Scores: raw AlphaGenome scores (alt - ref, scorer-specific) and calibrated quantiles ('quantiles' layer, |q| close to 1
  = stronger than almost all common variants).
Output (downstream/alphagenome/):
  cache/<chr>_<pos>_<a>_<b>.pkl.gz    raw per-variant responses (summarised tables are rebuilt from these)
  ag_variants.tsv                     variants, sources, reference/alternate used
  ag_track_summary.tsv                per variant x scorer: max |quantile| over skin tracks, signed raw/quantile at it,
                                      biosample of the max, number of tracks
  ag_gene_rnaseq.tsv                  per variant x gene (RNA_SEQ): mean raw score over skin tracks, max |quantile|,
                                      signed quantile at the max and its biosample
The API key is read from ALPHAGENOME_API_KEY or the local key file "alphagenome api.txt" (never printed or copied).
"""
import os, sys, gzip, pickle, concurrent.futures as cf
import numpy as np, pandas as pd
from alphagenome.atlas import atlas
from alphagenome.data import genome

ROOT = "."
OUT = f"{ROOT}/downstream/alphagenome"
CACHE = f"{OUT}/cache"
PIP_MIN = 0.01
WORKERS = int(os.environ.get("AG_WORKERS", "8"))
SCORERS = ["RNA_SEQ", "DNASE", "ATAC", "CHIP_HISTONE", "CHIP_TF", "CAGE", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS"]
SKIN_TERMS = ["CL:0000312", "CL:1001606", "CL:1000428", "CL:2000092",            # keratinocytes, epidermal stem cell, hair follicle
              "CL:1000458", "CL:2000000", "CL:2000045", "CL:0002566", "CL:0002567",  # melanocytes
              "CL:0002551", "CL:0002620", "CL:1001608", "CL:0011021", "CL:0011022", "CL:2000013",  # dermal / skin fibroblasts
              "UBERON:0002097", "UBERON:0001003", "UBERON:0036149", "UBERON:0004264", "UBERON:0000014"]  # skin tissue
TRAITS = ["SKIN", "BCC", "MEL", "SCC"]


def api_key():
    """Environment variable ALPHAGENOME_API_KEY, else the local key file (ALPHAGENOME_API_KEY_FILE or
    '<project>/alphagenome api.txt'). The key is never printed or written to outputs."""
    k = os.environ.get("ALPHAGENOME_API_KEY")
    if k:
        return k.strip()
    f = os.environ.get("ALPHAGENOME_API_KEY_FILE", f"{ROOT}/alphagenome api.txt")
    with open(f, encoding="utf-8-sig") as fh:
        return fh.read().strip()


def collect_variants():
    rows = []
    for t in TRAITS:
        cs = pd.read_csv(f"{ROOT}/downstream/finemap/susie/{t}_EUR.susie_cs.tsv", sep="\t", dtype={"A1": str, "A2": str})
        cs = cs[cs.PIP >= PIP_MIN]
        rows.append(pd.DataFrame({"CHR": cs.CHR, "POS": cs.POS, "A1": cs.A1, "A2": cs.A2, "RSID": cs.RSID,
                                  "SOURCE": f"susie_{t}", "PIP": cs.PIP, "LOCUS": cs.LOCUS.astype(str) + ":" + cs.CS}))
        co = pd.read_csv(f"{ROOT}/downstream/coloc/{t}_EUR.coloc_h4.tsv", sep="\t")
        sp = co.TOP_SNP.str.split(":", expand=True)
        rows.append(pd.DataFrame({"CHR": sp[0].astype(int), "POS": sp[1].astype(int), "A1": sp[2], "A2": sp[3],
                                  "RSID": co.TOP_RSID, "SOURCE": f"coloc_{t}", "PIP": np.nan, "LOCUS": co.LOCUS.astype(str)}))
    nv = pd.read_csv(f"{ROOT}/meta/loci/annotated/novel_loci_annotated.tsv", sep="\t", dtype={"A1": str, "A2": str})
    rows.append(pd.DataFrame({"CHR": nv.CHR, "POS": nv.LEAD_POS, "A1": nv.A1, "A2": nv.A2, "RSID": nv.LEAD_RSID,
                              "SOURCE": "novel_" + nv.ANALYSIS, "PIP": np.nan, "LOCUS": nv.LOCUS.astype(str)}))
    v = pd.concat(rows, ignore_index=True)
    v = v.dropna(subset=["CHR", "POS", "A1", "A2"]).astype({"CHR": int, "POS": int})   # concat can turn them into floats
    v = v[v.A1.str.len().eq(1) & v.A2.str.len().eq(1)]          # Atlas covers single-nucleotide variants
    v["KEY"] = v.CHR.astype(str) + "_" + v.POS.astype(str) + "_" + v[["A1", "A2"]].min(axis=1) + "_" + v[["A1", "A2"]].max(axis=1)
    src = v.groupby("KEY").agg(SOURCES=("SOURCE", lambda s: ";".join(sorted(set(s)))), MAX_PIP=("PIP", "max")).reset_index()
    u = v.drop_duplicates("KEY")[["KEY", "CHR", "POS", "A1", "A2", "RSID"]].merge(src, on="KEY")
    return u


def query(client, r):
    f = f"{CACHE}/{r.KEY}.pkl.gz"
    if os.path.exists(f):
        return r.KEY, "cached"
    last = None
    for ref, alt in [(r.A2, r.A1), (r.A1, r.A2)]:
        try:
            res = client.query_variant(genome.Variant(f"chr{r.CHR}", int(r.POS), ref, alt),
                                       requested_scorers=SCORERS, ontology_terms=SKIN_TERMS)
            with gzip.open(f, "wb") as fh:
                pickle.dump({"ref": ref, "alt": alt, "res": dict(res)}, fh)
            return r.KEY, "ok"
        except Exception as e:  # wrong reference base -> try the other orientation
            last = e
    return r.KEY, "error: " + str(last)[:200]


def summarise(vars_):
    trk, gen, meta = [], [], []
    for r in vars_.itertuples():
        f = f"{CACHE}/{r.KEY}.pkl.gz"
        if not os.path.exists(f):
            continue
        d = pickle.load(gzip.open(f, "rb"))
        meta.append((r.KEY, d["ref"], d["alt"]))
        for sc, a in d["res"].items():
            if a.n_vars == 0 or a.n_obs == 0:
                continue
            X = np.asarray(a.X, dtype=float); Q = np.asarray(a.layers["quantiles"], dtype=float) if "quantiles" in a.layers else np.full_like(X, np.nan)
            bs = a.var["biosample_name"].astype(str).values if "biosample_name" in a.var else np.array([""] * a.n_vars)
            if sc == "RNA_SEQ":
                for i in range(a.n_obs):
                    q = Q[i]; j = int(np.nanargmax(np.abs(q))) if np.isfinite(q).any() else 0
                    gen.append((r.KEY, a.obs.gene_id.iloc[i].split(".")[0], a.obs.gene_name.iloc[i], np.nanmean(X[i]),
                                np.nanmax(np.abs(q)), q[j], bs[j], a.n_vars))
            else:
                x = X.ravel(); q = Q.ravel(); b = np.tile(bs, a.n_obs)
                if not (np.isfinite(q).any() or np.isfinite(x).any()):
                    continue
                j = int(np.nanargmax(np.abs(q))) if np.isfinite(q).any() else int(np.nanargmax(np.abs(x)))
                trk.append((r.KEY, sc, np.nanmax(np.abs(q)), q[j], x[j], b[j], a.n_vars))
    m = pd.DataFrame(meta, columns=["KEY", "REF", "ALT"])
    vars_.merge(m, on="KEY", how="left").to_csv(f"{OUT}/ag_variants.tsv", sep="\t", index=False)
    pd.DataFrame(trk, columns=["KEY", "SCORER", "MAX_ABS_Q", "Q_AT_MAX", "RAW_AT_MAX", "BIOSAMPLE", "N_TRACKS"]).to_csv(
        f"{OUT}/ag_track_summary.tsv", sep="\t", index=False)
    pd.DataFrame(gen, columns=["KEY", "GENE_ID", "GENE_NAME", "MEAN_RAW", "MAX_ABS_Q", "Q_AT_MAX", "BIOSAMPLE", "N_TRACKS"]).to_csv(
        f"{OUT}/ag_gene_rnaseq.tsv.gz", sep="\t", index=False)
    print(f"summarised {len(m)} variants, {len(trk)} track rows, {len(gen)} variant-gene rows")


if __name__ == "__main__":
    os.makedirs(CACHE, exist_ok=True)
    v = collect_variants()
    print(f"{len(v)} unique SNVs to score", flush=True)
    if "--summary-only" not in sys.argv:
        client = atlas.create(api_key(), timeout=60)
        todo = [r for r in v.itertuples() if not os.path.exists(f"{CACHE}/{r.KEY}.pkl.gz")]
        print(f"{len(todo)} not cached", flush=True)
        errs, n = [], 0
        with cf.ThreadPoolExecutor(WORKERS) as ex:
            for k, s in ex.map(lambda r: query(client, r), todo):
                n += 1
                if s.startswith("error"):
                    errs.append((k, s))
                if n % 200 == 0:
                    print(f"{n}/{len(todo)} done, {len(errs)} errors", flush=True)
        pd.DataFrame(errs, columns=["KEY", "ERROR"]).to_csv(f"{OUT}/ag_errors.tsv", sep="\t", index=False)
        print(f"queries finished: {len(errs)} errors", flush=True)
    summarise(v)
