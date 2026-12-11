"""Step 14b: drug-target edges for the prioritised genes from ChEMBL, DrugBank and TTD, plus Finan 2017 tiers.

Inputs
  * step 14a: druggability_genes.tsv, druggability_drugs.tsv (Open Targets = ChEMBL-curated drugs / clinical
    candidates, gene-specific mechanisms only), dgidb_interactions.tsv (DGIdb sources incl. ChEMBL and TTD)
  * DrugBank (local export, resources/drugbank): drug_proteins.csv (category 'target', Humans, known_action
    'yes' = pharmacological action), drugs_info.csv (name, groups); UniProt -> HGNC symbol via
    annotation/hgnc_complete_set.txt
  * Finan et al. 2017 Sci Transl Med Table S1 (annotation/finan2017/Finan2017_TableS1.xlsx, optional; tiers 1, 2, 3A,
    3B), matched by Ensembl gene ID, then symbol
Edge = gene x drug (drug names upper case, common salt / hydrate words removed). Database support:
  ChEMBL = Open Targets (gene-specific mechanism) or DGIdb source ChEMBL; DrugBank = local DrugBank target with known
  action; TTD = DGIdb source TTD.
Stage: approved if approved in Open Targets, DrugBank (groups) or DGIdb; otherwise the Open Targets maximum clinical
  stage. Edges kept for the figure: approved or phase >= 2 (as in Fig. 4 of the IBD reference layout).
Direction (as in 14a): action from Open Targets, else DrugBank 'actions', against RISK_DIR (sign of TWAS Z, or of the
  MR log OR for pQTL-tier genes); MR_DIRECTION uses the MR log OR for every gene in the MR-supported set.
Output (downstream/druggability/): drug_target_edges.tsv (all edges), drug_target_edges_plot.tsv (approved /
  phase >= 2), druggability_genes_full.tsv (14a gene table + DrugBank counts + Finan tier)
"""
import os, re
import numpy as np, pandas as pd

ROOT = "."
DD = f"{ROOT}/downstream/druggability"
DB = "resources/drugbank"
FINAN = f"{ROOT}/annotation/finan2017/Finan2017_TableS1.xlsx"
SALTS = r"\b(HYDROCHLORIDE|DIHYDROCHLORIDE|HCL|FUMARATE|MALEATE|DIMALEATE|ANHYDROUS|SODIUM|POTASSIUM|CALCIUM|CITRATE|" \
        r"MESYLATE|DIMESYLATE|TOSYLATE|DITOSYLATE|BROMIDE|CHLORIDE|SULFATE|SUCCINATE|TARTRATE|BITARTRATE|ACETATE|" \
        r"PHOSPHATE|BESYLATE|HYDRATE|MONOHYDRATE|DIHYDRATE|HEMIHYDRATE|D-MANNITOL|ESTER|MALATE|LACTATE|NITRATE)\b"
DOWN = {"INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR", "INVERSE AGONIST",
        "DEGRADER", "ANTISENSE INHIBITOR", "ANTISENSE OLIGONUCLEOTIDE", "RNAI INHIBITOR", "DISRUPTING AGENT",
        "SUPPRESSOR", "INACTIVATOR", "ANTIBODY"}
UP = {"AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR", "OPENER", "STABILISER",
      "STABILIZATION", "PARTIAL AGONIST", "INDUCER", "POTENTIATOR", "INCORPORATION INTO AND DESTABILIZATION"}
STAGES = ["APPROVAL", "PHASE_4", "PHASE_3", "PHASE_2_3", "PHASE_2", "PHASE_1_2", "PHASE_1", "EARLY_PHASE_1", "PRECLINICAL", "UNKNOWN"]


def norm(x):
    x = re.sub(SALTS, "", str(x).upper())
    return re.sub(r"\s+", " ", x).strip(" ,")


def main():
    G = pd.read_csv(f"{DD}/druggability_genes.tsv", sep="\t")
    sym2ens = dict(zip(G.GENE_NAME, G.GENE))
    # --- Open Targets (ChEMBL) ---
    ot = pd.read_csv(f"{DD}/druggability_drugs.tsv", sep="\t")
    ot = ot[~ot.COMPLEX_LEVEL].assign(DRUG_N=lambda d: d.DRUG.map(norm))
    ot = ot.sort_values("STAGE_RANK").drop_duplicates(["GENE_NAME", "DRUG_N"])
    # --- DGIdb (ChEMBL / TTD sources) ---
    dg = pd.read_csv(f"{DD}/dgidb_interactions.tsv", sep="\t").fillna("")
    dg = dg[~dg.DRUG.str.startswith("CHEMBL:")].assign(DRUG_N=lambda d: d.DRUG.map(norm))
    dg["CHEMBL_SRC"] = dg.SOURCES.str.contains(r"\bChEMBL\b")
    dg["TTD_SRC"] = dg.SOURCES.str.contains(r"\bTTD\b")
    dg = dg.groupby(["GENE_NAME", "DRUG_N"], as_index=False).agg(DG_CHEMBL=("CHEMBL_SRC", "any"), DG_TTD=("TTD_SRC", "any"),
                                                                DG_APPROVED=("APPROVED", "any"), DG_TYPE=("INTERACTION_TYPE", lambda s: ";".join(sorted({y for x in s for y in x.split(";") if y}))))
    # --- DrugBank (local) ---
    hg = pd.read_csv(f"{ROOT}/annotation/hgnc_complete_set.txt", sep="\t", usecols=["symbol", "uniprot_ids"], dtype=str, quoting=3).dropna()
    u2s = {u.strip('"'): s.strip('"') for s, us in zip(hg.symbol, hg.uniprot_ids) for u in us.strip('"').split("|")}
    dp = pd.read_csv(f"{DB}/drug_proteins.csv", dtype=str).fillna("")
    dp = dp[(dp.category == "target") & (dp.organism == "Humans")]
    dp["GENE_NAME"] = dp.uniprot_id.map(u2s)
    di = pd.read_csv(f"{DB}/drugs_info.csv", usecols=["drugbank_id", "name", "groups"], dtype=str).fillna("")
    dp = dp.merge(di, on="drugbank_id")
    dp = dp[dp.GENE_NAME.isin(G.GENE_NAME)]
    dball = dp.assign(DRUG_N=lambda d: d.name.map(norm)).groupby(["GENE_NAME", "DRUG_N"], as_index=False).agg(
        DRUGBANK_ID=("drugbank_id", "first"), DB_KNOWN=("known_action", lambda s: (s == "yes").any()),
        DB_ACTIONS=("actions", lambda s: ";".join(sorted({y.upper() for x in s for y in x.split("|") if y}))),
        DB_GROUPS=("groups", lambda s: ";".join(sorted({y for x in s for y in x.split("|") if y}))))
    db = dball[dball.DB_KNOWN]
    print(f"DrugBank: {dball.GENE_NAME.nunique()} genes with a target record, {db.GENE_NAME.nunique()} with known action; {len(db)} edges")

    # --- merge edges ---
    E = pd.concat([ot[["GENE_NAME", "DRUG_N"]], dg[dg.DG_CHEMBL | dg.DG_TTD][["GENE_NAME", "DRUG_N"]],
                   db[["GENE_NAME", "DRUG_N"]]]).drop_duplicates()
    E = E.merge(ot[["GENE_NAME", "DRUG_N", "DRUG_MAX_STAGE", "ACTION", "INDICATIONS", "SKIN_INDICATION"]], on=["GENE_NAME", "DRUG_N"], how="left")
    E = E.merge(dg, on=["GENE_NAME", "DRUG_N"], how="left").merge(db.drop(columns="DB_KNOWN"), on=["GENE_NAME", "DRUG_N"], how="left")
    E["CHEMBL"] = E.DRUG_MAX_STAGE.notna() | E.DG_CHEMBL.fillna(False).astype(bool)
    E["DRUGBANK"] = E.DRUGBANK_ID.notna()
    E["TTD"] = E.DG_TTD.fillna(False).astype(bool)
    E = E[E.CHEMBL | E.DRUGBANK | E.TTD]
    E["DATABASES"] = E.apply(lambda r: " & ".join([n for n, f in (("ChEMBL", r.CHEMBL), ("DrugBank", r.DRUGBANK), ("TTD", r.TTD)) if f]), axis=1)
    E["APPROVED"] = (E.DRUG_MAX_STAGE == "APPROVAL") | E.DB_GROUPS.fillna("").str.contains(r"\bapproved\b") | E.DG_APPROVED.fillna(False).astype(bool)
    E["STAGE"] = np.where(E.APPROVED, "Approved", E.DRUG_MAX_STAGE.fillna("").map(
        {"PHASE_4": "Approved", "PHASE_3": "Phase 3", "PHASE_2_3": "Phase 2/3", "PHASE_2": "Phase 2", "PHASE_1_2": "Phase 1/2",
         "PHASE_1": "Phase 1", "EARLY_PHASE_1": "Phase 1"}).fillna("Unknown / preclinical"))
    E["ACTION_ANY"] = E.ACTION.fillna("").where(E.ACTION.fillna("") != "", E.DB_ACTIONS.fillna("")).fillna("")
    z = dict(zip(G.GENE_NAME, G.TWAS_Z))
    rd = dict(zip(G.GENE_NAME, G.RISK_DIR))
    mr = dict(zip(G.GENE_NAME, G.MR_LOGOR_SIGN))
    def dirn(r, d):
        if pd.isna(d):
            return ""
        a = {x.strip().upper() for x in re.split(r"[;|]", r.ACTION_ANY) if x.strip()}
        if a & DOWN and not a & UP:
            return "protective" if d > 0 else "risk-increasing"
        if a & UP and not a & DOWN:
            return "protective" if d < 0 else "risk-increasing"
        return "unclear"
    E["DIRECTION"] = E.apply(lambda r: dirn(r, rd[r.GENE_NAME]), axis=1)
    E["MR_DIRECTION"] = E.apply(lambda r: dirn(r, mr[r.GENE_NAME]), axis=1)
    E["TWAS_Z"] = E.GENE_NAME.map(z)
    E["MR_OR"] = E.GENE_NAME.map(dict(zip(G.GENE_NAME, G.MR_OR)))
    E["TIER"] = E.GENE_NAME.map(dict(zip(G.GENE_NAME, G.TIER)))
    E["DRUG"] = E.DRUG_N.str.title()
    E = E.sort_values(["TIER", "GENE_NAME", "STAGE", "DRUG"])
    E.to_csv(f"{DD}/drug_target_edges.tsv", sep="\t", index=False)
    P = E[E.STAGE.isin(["Approved", "Phase 3", "Phase 2/3", "Phase 2"])]
    P.to_csv(f"{DD}/drug_target_edges_plot.tsv", sep="\t", index=False)
    print(f"edges: {len(E)} ({E.GENE_NAME.nunique()} genes); approved / phase >= 2: {len(P)} edges, {P.GENE_NAME.nunique()} genes, "
          f"{P.DRUG_N.nunique()} drugs")
    print(P.groupby("DATABASES").size().to_string())

    # --- gene table: DrugBank + Finan ---
    G["DRUGBANK_N_TARGET_DRUGS"] = G.GENE_NAME.map(db.groupby("GENE_NAME").DRUG_N.nunique()).fillna(0).astype(int)
    G["DRUGBANK_N_APPROVED"] = G.GENE_NAME.map(db[db.DB_GROUPS.str.contains(r"\bapproved\b")].groupby("GENE_NAME").DRUG_N.nunique()).fillna(0).astype(int)
    G["N_PLOT_DRUGS"] = G.GENE_NAME.map(P.groupby("GENE_NAME").DRUG_N.nunique()).fillna(0).astype(int)
    if os.path.exists(FINAN):
        F = pd.read_excel(FINAN)
        cols = {c.lower(): c for c in F.columns}
        ens_c = next((cols[c] for c in cols if "ensembl" in c), None)
        sym_c = next((cols[c] for c in cols if c in ("hgnc_names", "hgnc_name", "gene", "symbol", "gene_name")), None)
        tier_c = next((cols[c] for c in cols if "tier" in c), None)
        t_ens = dict(zip(F[ens_c].astype(str), F[tier_c])) if ens_c else {}
        t_sym = dict(zip(F[sym_c].astype(str), F[tier_c])) if sym_c else {}
        G["FINAN_TIER"] = [t_ens.get(e, t_sym.get(s, "")) for e, s in zip(G.GENE, G.GENE_NAME)]
        G["FINAN_TIER"] = G.FINAN_TIER.fillna("").astype(str).str.replace(r"(?i)tier\s*", "Tier ", regex=True).replace("", "Not druggable")
        print(G.groupby(["TIER", "FINAN_TIER"]).size().unstack(0).fillna(0).astype(int))
    else:
        G["FINAN_TIER"] = "not available (Table S1 missing)"
        print("Finan 2017 Table S1 not found:", FINAN)
    G.to_csv(f"{DD}/druggability_genes_full.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
