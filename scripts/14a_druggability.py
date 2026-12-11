"""Step 14a: druggability of skin-cancer risk genes (Open Targets Platform + DGIdb).

Genes:
  * high-confidence genes (TWAS + coloc PP.H4 > 0.8; downstream/high_confidence_genes.tsv)        -> TIER "HC"
  * other TWAS-significant protein-coding genes (downstream/twas/<T>_EUR.twas_sig_annotated.tsv) -> TIER "TWAS"
  * genes supported by plasma-protein MR + colocalisation (downstream/pqtl_mr/pqtl_supported.tsv, evidence classes from 12a-12d) that are
    neither HC nor TWAS genes                                                                     -> TIER "pQTL"
    (symbol -> Ensembl ID via annotation/hgnc_complete_set.txt, previous symbols included, e.g. AES -> TLE5)
  MR columns for every gene in the MR-supported set: MR_OUTCOMES, MR_OR / MR_P (pair with the smallest P), MR_LOGOR_SIGN,
  MR_DIR_CONSISTENT (all supported pairs share the sign), MR_EVIDENCE.
  RISK_DIR: sign of TWAS Z where available, otherwise sign of the MR log OR (+1 = higher expression / protein -> higher risk).
  Direction: TWAS Z of the gene-tissue pair with the largest |Z| over subtypes; DIR_CONSISTENT = all significant
  gene-tissue-subtype Z share that sign. Z > 0: higher predicted expression -> higher risk.
Sources (queried live, responses cached in downstream/druggability/cache/):
  * Open Targets Platform GraphQL (api.platform.opentargets.org/api/v4): tractability (SM / AB / PR / OC buckets) and
    drugAndClinicalCandidates (drug, max clinical stage, mechanism and action type on this target, indications)
  * DGIdb GraphQL (dgidb.org/api/graphql): gene categories (incl. DRUGGABLE GENOME, CLINICALLY ACTIONABLE) and
    drug-gene interactions (interaction type, approval, sources)
Direction check of each drug (Open Targets action type on the target):
  RISK_DIR > 0 (TWAS Z, or MR log OR for pQTL-tier genes) and the drug lowers activity (inhibitor, antagonist, blocker, negative modulator, degrader, ...) or
  TWAS Z < 0 and it raises activity (agonist, activator, positive modulator, opener, stabiliser, ...) -> "protective";
  the opposite -> "risk-increasing"; other action types (binding agent, modulator, ...) -> "unclear".
  MR_DIRECTION: the same rule applied to the MR log OR (genes in the MR-supported set only).
  COMPLEX_LEVEL: the mechanism names > 3 targets (ribosome, proteasome, ...), i.e. not specific to this gene.
  Caveat: TWAS direction reflects expression; where risk is driven by coding variants (e.g. MC1R) it can mislead.
Output (downstream/druggability/): druggability_genes.tsv (one row per gene), druggability_drugs.tsv (gene x drug,
  Open Targets), dgidb_interactions.tsv (gene x drug, DGIdb), druggability_summary.tsv
"""
import os, json, time, concurrent.futures as cf
import numpy as np, pandas as pd, requests

ROOT = "."
OUT = f"{ROOT}/downstream/druggability"
CACHE = f"{OUT}/cache"
OT = "https://api.platform.opentargets.org/api/v4/graphql"
DGI = "https://dgidb.org/api/graphql"
TRAITS = {"SKIN": "Skin cancer (overall)", "BCC": "Basal cell carcinoma", "MEL": "Melanoma", "SCC": "Squamous cell carcinoma"}
DOWN = {"INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR", "INVERSE AGONIST",
        "DEGRADER", "ANTISENSE INHIBITOR", "RNAI INHIBITOR", "DISRUPTING AGENT", "HYDROLYTIC ENZYME", "PROTEOLYTIC ENZYME"}
UP = {"AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR", "OPENER", "STABILISER",
      "PARTIAL AGONIST", "RELEASING AGENT", "EXOGENOUS PROTEIN", "EXOGENOUS GENE"}
SKIN_RE = r"skin|melanoma|basal cell|squamous cell|keratos|cutaneous|dermat|psoria|merkel|actinic"
COMPLEX_N = 3   # mechanism lists > 3 targets -> complex-level mapping (not gene-specific)
STAGES = ["APPROVAL", "PHASE_4", "PHASE_3", "PHASE_2_3", "PHASE_2", "PHASE_1_2", "PHASE_1", "EARLY_PHASE_1", "PRECLINICAL", "UNKNOWN"]

OT_Q = """query($id:String!){ target(ensemblId:$id){ id approvedSymbol biotype
  tractability{ label modality value }
  drugAndClinicalCandidates{ count rows{ maxClinicalStage
    drug{ id name drugType maximumClinicalStage
          mechanismsOfAction{ rows{ mechanismOfAction actionType targets{ id } } } }
    diseases{ disease{ id name } } } } } }"""
DGI_Q = """query($n:[String!]){ genes(names:$n){ nodes{ name conceptId
  geneCategories{ name }
  interactions{ drug{ name conceptId approved } interactionScore interactionTypes{ type directionality }
                sources{ sourceDbName } } } } }"""


def post(url, q, v, tries=4):
    for i in range(tries):
        try:
            r = requests.post(url, json={"query": q, "variables": v}, timeout=90)
            if r.status_code == 200:
                return r.json()
        except requests.RequestException:
            pass
        time.sleep(2 * (i + 1))
    raise RuntimeError(f"query failed: {url} {v}")


def gene_list():
    H = pd.read_csv(f"{ROOT}/downstream/high_confidence_genes.tsv", sep="\t")
    ab = {v: k for k, v in TRAITS.items()}
    H["TRAIT"] = H.SUBTYPE.map(ab)
    T = pd.concat([pd.read_csv(f"{ROOT}/downstream/twas/{t}_EUR.twas_sig_annotated.tsv", sep="\t",
                               usecols=["GENE", "GENE_NAME", "GENE_TYPE", "TISSUE", "TWAS.Z", "TWAS.P"]).assign(TRAIT=t)
                   for t in TRAITS])
    T = T[T.GENE_TYPE.eq("protein_coding") | T.GENE.isin(H.GENE)]
    T["ABSZ"] = T["TWAS.Z"].abs()
    best = T.sort_values("ABSZ", ascending=False).drop_duplicates("GENE")
    agg = T.groupby("GENE").agg(TRAITS=("TRAIT", lambda s: ",".join(sorted(set(s), key=list(TRAITS).index))),
                                N_TISSUE_TRAIT=("TRAIT", "size"),
                                DIR_CONSISTENT=("TWAS.Z", lambda z: bool((z > 0).all() or (z < 0).all()))).reset_index()
    G = best[["GENE", "GENE_NAME", "GENE_TYPE", "TWAS.Z", "TWAS.P", "TISSUE", "TRAIT"]].rename(
        columns={"TWAS.Z": "TWAS_Z", "TWAS.P": "TWAS_P", "TISSUE": "BEST_TISSUE", "TRAIT": "BEST_TRAIT"}).merge(agg, on="GENE")
    hc = H.groupby("GENE").agg(HC_TRAITS=("TRAIT", lambda s: ",".join(sorted(set(s), key=list(TRAITS).index))),
                               MAX_PP_H4=("MAX_PP_H4", "max"), NOVEL=("NOVEL", "any")).reset_index()
    G = G.merge(hc, on="GENE", how="left")
    G["TIER"] = np.where(G.HC_TRAITS.notna(), "HC", "TWAS")
    # plasma-protein MR + coloc supported genes (evidence classes from 12a-12d)
    S = pd.read_csv(f"{ROOT}/downstream/pqtl_mr/pqtl_supported.tsv", sep="	")
    S["TR"] = S.outcome.str.replace("_EUR", "", regex=False)
    S = S.sort_values("p")
    M = S.groupby("gene").agg(MR_OUTCOMES=("TR", lambda s: ",".join(sorted(set(s), key=list(TRAITS).index))),
                              MR_OR=("or", "first"), MR_P=("p", "first"),
                              MR_DIR_CONSISTENT=("b", lambda b: bool((b > 0).all() or (b < 0).all())),
                              MR_EVIDENCE=("evidence", lambda e: "MR + coloc" if (e == "MR + coloc").any() else "MR (FDR) + coloc")).reset_index()
    M["MR_LOGOR_SIGN"] = np.sign(np.log(M.MR_OR)).astype(int)
    hg = pd.read_csv(f"{ROOT}/annotation/hgnc_complete_set.txt", sep="	", usecols=["symbol", "prev_symbol", "ensembl_gene_id"], dtype=str, quoting=3).fillna("")
    hg = hg.apply(lambda c: c.str.strip('"'))
    cur = dict(zip(hg.symbol, zip(hg.symbol, hg.ensembl_gene_id)))
    prev = {p: (s, e) for s, ps, e in zip(hg.symbol, hg.prev_symbol, hg.ensembl_gene_id) for p in ps.split("|") if p}
    prev.update({o: (n, cur[n][1]) for o, n in {"HDGFRP3": "HDGFL3"}.items() if n in cur})  # renamed, absent from prev_symbol
    M["HGNC_SYMBOL"] = [cur.get(g, prev.get(g, ("", "")))[0] for g in M.gene]
    M["GENE_ENS"] = [cur.get(g, prev.get(g, ("", "")))[1] for g in M.gene]
    G = G.merge(M.drop(columns=["HGNC_SYMBOL", "GENE_ENS"]).rename(columns={"gene": "GENE_NAME"}), on="GENE_NAME", how="left")
    new = M[~M.gene.isin(G.GENE_NAME)]
    miss = new[new.GENE_ENS == ""]
    if len(miss):
        raise SystemExit(f"no Ensembl ID for MR genes: {list(miss.gene)}")
    N = pd.DataFrame({"GENE": new.GENE_ENS, "GENE_NAME": new.HGNC_SYMBOL, "GENE_TYPE": "protein_coding", "TIER": "pQTL",
                      "MR_GENE": new.gene, **{c: new[c].values for c in ["MR_OUTCOMES", "MR_OR", "MR_P", "MR_DIR_CONSISTENT", "MR_EVIDENCE", "MR_LOGOR_SIGN"]}})
    G = pd.concat([G, N], ignore_index=True)
    G["MR_GENE"] = G.MR_GENE.fillna(G.GENE_NAME.where(G.MR_OR.notna()))
    G["RISK_DIR"] = np.where(G.TWAS_Z.notna(), np.sign(G.TWAS_Z), G.MR_LOGOR_SIGN)
    return G


def ot_one(eid):
    f = f"{CACHE}/ot_{eid}.json"
    if os.path.exists(f):
        return json.load(open(f))
    d = post(OT, OT_Q, {"id": eid})
    json.dump(d, open(f, "w"))
    return d


def main():
    os.makedirs(CACHE, exist_ok=True)
    G = gene_list()
    print(f"{len(G)} genes ({(G.TIER == 'HC').sum()} HC)", flush=True)
    with cf.ThreadPoolExecutor(6) as ex:
        res = dict(zip(G.GENE, ex.map(ot_one, G.GENE)))
    trows, drows = [], []
    for eid, d in res.items():
        t = (d.get("data") or {}).get("target")
        if not t:
            trows.append({"GENE": eid}); continue
        tr = {(x["modality"], x["label"]): x["value"] for x in (t.get("tractability") or [])}
        def top(mod, labels):
            return next((l for l in labels if tr.get((mod, l))), "")
        trows.append({"GENE": eid,
                      "OT_SM": top("SM", ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "Structure with Ligand",
                                          "High-Quality Ligand", "High-Quality Pocket", "Med-Quality Pocket", "Druggable Family"]),
                      "OT_AB": top("AB", ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "UniProt loc high conf",
                                          "GO CC high conf", "UniProt loc med conf", "UniProt SigP or TMHMM", "GO CC med conf",
                                          "Human Protein Atlas loc"]),
                      "OT_PR": top("PR", ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical", "Literature",
                                          "UniProt Ubiquitination", "Database Ubiquitination", "Half-life Data", "Small Molecule Binder"]),
                      "OT_OC": top("OC", ["Approved Drug", "Advanced Clinical", "Phase 1 Clinical"])})
        for row in ((t.get("drugAndClinicalCandidates") or {}).get("rows") or []):
            dr = row["drug"]
            moa = [m for m in (dr.get("mechanismsOfAction") or {}).get("rows", []) if any(x["id"] == eid for x in (m.get("targets") or []))]
            dis = sorted({x["disease"]["name"] for x in (row.get("diseases") or []) if x.get("disease")})
            drows.append({"GENE": eid, "DRUG": dr["name"], "CHEMBL": dr["id"], "DRUG_TYPE": dr.get("drugType"),
                          "STAGE": row.get("maxClinicalStage"), "DRUG_MAX_STAGE": dr.get("maximumClinicalStage"),
                          "N_MOA_TARGETS": max([len(m.get("targets") or []) for m in moa] or [0]),
                          "ACTION": ";".join(sorted({(m.get("actionType") or "").upper() for m in moa})),
                          "MECHANISM": ";".join(sorted({m.get("mechanismOfAction") or "" for m in moa})),
                          "INDICATIONS": "; ".join(dis)})
    TR = pd.DataFrame(trows)
    DR = pd.DataFrame(drows)
    if len(DR):
        DR = DR.groupby(["GENE", "DRUG", "CHEMBL", "DRUG_TYPE", "DRUG_MAX_STAGE", "ACTION", "MECHANISM", "N_MOA_TARGETS"], as_index=False).agg(
            STAGE=("STAGE", lambda s: min(s, key=lambda x: STAGES.index(x) if x in STAGES else 99)),
            INDICATIONS=("INDICATIONS", lambda s: "; ".join(sorted({y for x in s for y in x.split("; ") if y}))))
        DR = DR.merge(G[["GENE", "GENE_NAME", "TWAS_Z", "RISK_DIR", "MR_LOGOR_SIGN", "TIER", "TRAITS"]], on="GENE")
        def dirn(r, d):
            if pd.isna(d):
                return ""
            a = set(r.ACTION.split(";")) - {""}
            if a & DOWN and not a & UP:
                return "protective" if d > 0 else "risk-increasing"
            if a & UP and not a & DOWN:
                return "protective" if d < 0 else "risk-increasing"
            return "unclear"
        DR["DIRECTION"] = DR.apply(lambda r: dirn(r, r.RISK_DIR), axis=1)
        DR["MR_DIRECTION"] = DR.apply(lambda r: dirn(r, r.MR_LOGOR_SIGN), axis=1)
        DR["COMPLEX_LEVEL"] = DR.N_MOA_TARGETS > COMPLEX_N        # drug acts on a complex (ribosome, proteasome, ...)
        DR["SKIN_INDICATION"] = DR.INDICATIONS.str.contains(SKIN_RE, case=False, regex=True)
        DR["STAGE_RANK"] = DR.DRUG_MAX_STAGE.map(lambda x: STAGES.index(x) if x in STAGES else 99)
        DR = DR.sort_values(["TIER", "GENE_NAME", "STAGE_RANK", "DRUG"])
    DR.to_csv(f"{OUT}/druggability_drugs.tsv", sep="\t", index=False)

    # DGIdb (batches of symbols)
    nodes = []
    syms = sorted(G[G.TIER != "pQTL"].GENE_NAME.dropna().unique())
    psyms = sorted(set(G[G.TIER == "pQTL"].GENE_NAME.dropna()) - set(syms))
    if psyms:
        f = f"{CACHE}/dgidb_pqtl_{'_'.join(psyms)[:150]}.json"
        if os.path.exists(f):
            d = json.load(open(f))
        else:
            d = post(DGI, DGI_Q, {"n": psyms}); json.dump(d, open(f, "w"))
        nodes += d["data"]["genes"]["nodes"]
    for i in range(0, len(syms), 100):
        f = f"{CACHE}/dgidb_{i}.json"
        if os.path.exists(f):
            d = json.load(open(f))
        else:
            d = post(DGI, DGI_Q, {"n": syms[i:i + 100]}); json.dump(d, open(f, "w"))
        nodes += d["data"]["genes"]["nodes"]
    cat = {n["name"]: ";".join(sorted({c["name"] for c in n["geneCategories"]})) for n in nodes}
    irows = [{"GENE_NAME": n["name"], "DRUG": it["drug"]["name"], "APPROVED": it["drug"]["approved"],
              "INTERACTION_TYPE": ";".join(sorted({x["type"] for x in it["interactionTypes"] if x["type"]})),
              "SCORE": it["interactionScore"], "SOURCES": ";".join(sorted({s["sourceDbName"] for s in it["sources"]}))}
             for n in nodes for it in n["interactions"]]
    DI = pd.DataFrame(irows, columns=["GENE_NAME", "DRUG", "APPROVED", "INTERACTION_TYPE", "SCORE", "SOURCES"])
    DI.to_csv(f"{OUT}/dgidb_interactions.tsv", sep="\t", index=False)

    # gene table
    G = G.merge(TR, on="GENE", how="left")
    G["DGIDB_CATEGORIES"] = G.GENE_NAME.map(cat).fillna("")
    G["DGIDB_DRUGGABLE_GENOME"] = G.DGIDB_CATEGORIES.str.contains("DRUGGABLE GENOME")
    G["DGIDB_N_DRUGS"] = G.GENE_NAME.map(DI.groupby("GENE_NAME").DRUG.nunique()).fillna(0).astype(int)
    G["DGIDB_N_APPROVED"] = G.GENE_NAME.map(DI[DI.APPROVED].groupby("GENE_NAME").DRUG.nunique()).fillna(0).astype(int)
    if len(DR):
        nc = DR.groupby("GENE").COMPLEX_LEVEL.sum().rename("OT_N_COMPLEX_DRUGS")
        s = DR[~DR.COMPLEX_LEVEL].groupby("GENE").agg(OT_N_DRUGS=("DRUG", "nunique"),   # gene-specific drugs only
                                   OT_N_APPROVED=("DRUG_MAX_STAGE", lambda x: int((x == "APPROVAL").sum())),
                                   OT_BEST_STAGE=("STAGE_RANK", "min"),
                                   OT_N_PROTECTIVE=("DIRECTION", lambda x: int((x == "protective").sum())),
                                   OT_PROTECTIVE_DRUGS=("DRUG", lambda x: ""),
                                   OT_N_RISK_INCREASING=("DIRECTION", lambda x: int((x == "risk-increasing").sum())),
                                   OT_ALL_COMPLEX=("COMPLEX_LEVEL", "all"),
                                   OT_SKIN_INDICATION=("SKIN_INDICATION", "any")).reset_index()
        prot = DR[(DR.DIRECTION == "protective") & ~DR.COMPLEX_LEVEL].sort_values("STAGE_RANK").groupby("GENE").DRUG.apply(lambda x: ", ".join(list(dict.fromkeys(x))[:5]))
        s["OT_PROTECTIVE_DRUGS"] = s.GENE.map(prot).fillna("")
        s["OT_BEST_STAGE"] = s.OT_BEST_STAGE.map(lambda i: STAGES[i] if i < len(STAGES) else "")
        G = G.merge(s, on="GENE", how="left").merge(nc.reset_index(), on="GENE", how="left")
    for c in ["OT_N_DRUGS", "OT_N_APPROVED", "OT_N_PROTECTIVE", "OT_N_RISK_INCREASING", "OT_N_COMPLEX_DRUGS"]:
        G[c] = G[c].fillna(0).astype(int)
    G["DRUGGABILITY_CLASS"] = np.select(
        [G.OT_N_APPROVED > 0, G.OT_N_DRUGS > 0, G.OT_SM.isin(["Structure with Ligand", "High-Quality Ligand", "High-Quality Pocket"]) |
         G.OT_AB.isin(["UniProt loc high conf", "GO CC high conf"]), G.DGIDB_DRUGGABLE_GENOME | (G.OT_SM != "") | (G.OT_AB != "")],
        ["1 approved drug", "2 clinical-stage drug", "3 tractable (ligand / pocket / surface)", "4 druggable genome / predicted"],
        "5 no evidence")
    G = G.sort_values(["TIER", "DRUGGABILITY_CLASS", "GENE_NAME"])
    G.to_csv(f"{OUT}/druggability_genes.tsv", sep="\t", index=False)
    sm = G.groupby(["TIER", "DRUGGABILITY_CLASS"]).size().unstack(0).fillna(0).astype(int)
    sm.to_csv(f"{OUT}/druggability_summary.tsv", sep="\t"); print(sm)


if __name__ == "__main__":
    main()
