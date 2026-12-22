#!/usr/bin/env python3
import csv
import json
import os
import re
import numpy as np
import pandas as pd
from scipy import stats
from Bio.PDB import MMCIFParser
from Bio.PDB.SASA import ShrakeRupley

ROOT = os.environ.get(
    "PAPER_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
DMS_DIR = os.path.join(ROOT, "dms")
OUT_DIR = os.path.join(ROOT, "results")
import sys
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import fetch_structures

TIEN_THEO = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

HESSA_2007 = {
    "I": -0.60, "L": -0.55, "F": -0.32, "V": -0.31, "M": -0.10,
    "C": -0.13, "W":  0.30, "A":  0.11, "T":  0.52, "G":  0.74,
    "S":  0.84, "Y":  0.68, "P":  2.23, "H":  2.06, "N":  2.05,
    "Q":  2.36, "E":  2.68, "K":  2.71, "D":  3.49, "R":  2.58,
}

KD = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

POLAR = set("DEHKNQRSTY")
NONPOLAR = set("ACFGILMPVW")
THREE = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}
THREE_UP = {k.upper(): v for k, v in THREE.items()}
HGVS_RE = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
MUT_RE = re.compile(r"^([A-Z])(\d+)([A-Z])$")


def load_protein_context(acc):
    annots = fetch_structures.load_annotations()
    cif_paths = fetch_structures.ensure_structures()
    meta = annots[acc]
    seq = meta["sequence"]
    tm_spans = meta["tm_spans"]
    tm_depth = {}
    for s, e in tm_spans:
        mid = 0.5 * (s + e)
        half = max(0.5 * (e - s), 1e-6)
        for pos in range(s, e + 1):
            tm_depth[pos] = min(abs(pos - mid) / half, 1.0)
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(
        acc, cif_paths[acc]
    )
    sr = ShrakeRupley()
    sr.compute(struct, level="R")
    rsa, plddt = {}, {}
    for res in struct[0]["A"]:
        if res.id[0] != " ":
            continue
        pos = int(res.id[1])
        aa = THREE_UP.get(res.resname.strip())
        if not aa:
            continue
        if seq[pos - 1] != aa:
            raise RuntimeError(f"{acc} pos {pos}: UniProt {seq[pos-1]} != CIF {aa}")
        rsa[pos] = float(res.sasa) / TIEN_THEO[aa]
        plddt[pos] = float(res["CA"].bfactor)
    return seq, len(tm_spans), tm_depth, rsa, plddt


def parse_mavedb(path, seq, tm_depth, rsa, plddt):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r.get("variant_type") != "missense":
                continue
            m = HGVS_RE.match((r.get("hgvs_pro") or "").strip())
            if not m:
                continue
            wt, pos, mut = THREE.get(m.group(1)), int(m.group(2)), THREE.get(m.group(3))
            if not wt or not mut or wt == mut or pos not in rsa:
                continue
            if seq[pos - 1] != wt:
                raise RuntimeError(f"MaveDB {r.get('hgvs_pro')} != {seq[pos-1]}")
            try:
                sc = float(r["score"])
            except (TypeError, ValueError):
                continue
            if not np.isfinite(sc):
                continue
            rows.append(_make_row(wt, pos, mut, sc, tm_depth, rsa, plddt))
    return pd.DataFrame(rows)


def parse_proteingym(path, offset, seq, tm_depth, rsa, plddt):
    df = pd.read_csv(path)
    rows = []
    for _, r in df.iterrows():
        ms = str(r["mutant"]).strip()
        if ":" in ms:
            continue
        m = MUT_RE.match(ms)
        if not m:
            continue
        wt, p_raw, mut = m.group(1), int(m.group(2)), m.group(3)
        pos = p_raw + offset
        if seq[pos - 1] != wt:
            raise RuntimeError(f"ProteinGym {ms} (offset {offset}) != {seq[pos-1]}")
        sc = float(r["DMS_score"])
        if not np.isfinite(sc) or wt == mut or pos not in rsa:
            continue
        rows.append(_make_row(wt, pos, mut, sc, tm_depth, rsa, plddt))
    return pd.DataFrame(rows)


def _make_row(wt, pos, mut, sc, tm_depth, rsa, plddt):
    in_tm = pos in tm_depth
    rv = rsa[pos]
    if in_tm and rv <= 0.10:
        st = "buried in bundle"
    elif in_tm and rv > 0.45:
        st = "lipid-facing"
    elif (not in_tm) and rv > 0.45:
        st = "water-facing loop"
    else:
        st = "other"
    return {
        "wt": wt,
        "pos": pos,
        "mut": mut,
        "score": sc,
        "dG": HESSA_2007[mut] - HESSA_2007[wt],
        "dKD": KD[mut] - KD[wt],
        "in_tm": in_tm,
        "rsa": rv,
        "plddt": plddt[pos],
        "stratum": st,
        "depth": tm_depth.get(pos, np.nan),
    }


def main():
    contexts = {acc: load_protein_context(acc) for acc in ("P08100", "P07550", "O15245")}
    runs = [
        ("RHO", "P08100", "surface trafficking", "mavedb", os.path.join(DMS_DIR, "urn_mavedb_00001275-a-1.csv"), 0),
        ("RHO", "P08100", "membrane proximity", "mavedb", os.path.join(DMS_DIR, "urn_mavedb_00001275-a-2.csv"), 0),
        ("ADRB2", "P07550", "cAMP signaling", "proteingym", os.path.join(DMS_DIR, "ADRB2_HUMAN_Jones_2020.csv"), 0),
        ("SLC22A1", "O15245", "surface abundance", "proteingym", os.path.join(DMS_DIR, "S22A1_HUMAN_Yee_2023_abundance.csv"), 1),
        ("SLC22A1", "O15245", "substrate uptake", "proteingym", os.path.join(DMS_DIR, "S22A1_HUMAN_Yee_2023_activity.csv"), 1),
    ]

    dose_rows = []
    depth_rows = []
    within_rows = []
    src_rows = []

    for gene, acc, assay, fmt, path, offset in runs:
        seq, n_tm, tm_depth, rsa, plddt = contexts[acc]
        if fmt == "mavedb":
            df = parse_mavedb(path, seq, tm_depth, rsa, plddt)
        else:
            df = parse_proteingym(path, offset, seq, tm_depth, rsa, plddt)

        if gene != "RHO":
            for st in ("lipid-facing", "buried in bundle", "water-facing loop"):
                sub = df[df.stratum == st]
                rho_dg, p_dg = stats.spearmanr(sub.dG, sub.score)
                rho_kd, p_kd = stats.spearmanr(sub.dKD, sub.score)
                dose_rows.append({
                    "protein": gene,
                    "accession": acc,
                    "tm_helices": n_tm,
                    "assay": assay,
                    "stratum": st,
                    "n_variants": int(len(sub)),
                    "n_positions": int(sub.pos.nunique()),
                    "rho_dG": float(rho_dg),
                    "p_dG": float(p_dg),
                    "rho_dKD": float(rho_kd),
                    "p_dKD": float(p_kd),
                })

        for st in ("lipid-facing", "buried in bundle"):
            sub = df[df.stratum == st]
            for dlabel, mask in (("core (0.00-0.50)", sub.depth < 0.5), ("interface (0.50-1.00)", sub.depth >= 0.5)):
                dsub = sub[mask]
                rho_dg, p_dg = stats.spearmanr(dsub.dG, dsub.score)
                pgap = float(dsub[dsub.mut.isin(POLAR)].score.median() - dsub[dsub.mut.isin(NONPOLAR)].score.median())
                depth_rows.append({
                    "protein": gene,
                    "accession": acc,
                    "assay": assay,
                    "stratum": st,
                    "depth_half": dlabel,
                    "n_variants": int(len(dsub)),
                    "n_positions": int(dsub.pos.nunique()),
                    "median_score": float(dsub.score.median()),
                    "polarity_gap": pgap,
                    "rho_dG": float(rho_dg),
                    "p_dG": float(p_dg),
                })

        if gene != "RHO":
            lf = df[df.stratum == "lipid-facing"]
            wf = df[df.stratum == "water-facing loop"]
            wf70 = wf[wf.plddt >= 70.0]
            within_rows.append({
                "protein": gene,
                "accession": acc,
                "assay": assay,
                "n_lipid": int(len(lf)),
                "mean_lipid": float(lf.score.mean()),
                "median_lipid": float(lf.score.median()),
                "n_water": int(len(wf)),
                "mean_water": float(wf.score.mean()),
                "median_water": float(wf.score.median()),
                "p_mwu": float(stats.mannwhitneyu(lf.score, wf.score).pvalue),
                "n_water_plddt70": int(len(wf70)),
                "mean_water_plddt70": float(wf70.score.mean()),
                "median_water_plddt70": float(wf70.score.median()),
                "p_mwu_plddt70": float(stats.mannwhitneyu(lf.score, wf70.score).pvalue),
            })

            tm_df = df[df.in_tm]
            tmp = []
            for src, g in tm_df.groupby("wt"):
                tp = g[g.mut.isin(POLAR)].score
                tn = g[g.mut.isin(NONPOLAR)].score
                if len(tp) >= 5 and len(tn) >= 5:
                    tmp.append({
                        "protein": gene,
                        "accession": acc,
                        "assay": assay,
                        "src": src,
                        "n_positions": int(g.pos.nunique()),
                        "n_variants": int(len(g)),
                        "mean_to_polar": float(tp.mean()),
                        "mean_to_nonpolar": float(tn.mean()),
                        "gap": float(tp.mean() - tn.mean()),
                    })
            tmp.sort(key=lambda x: x["gap"])
            for rk, item in enumerate(tmp, 1):
                item["rank"] = rk
                item["n_ranked_residues"] = len(tmp)
                src_rows.append(item)

    pd.DataFrame(dose_rows).to_csv(os.path.join(OUT_DIR, "measured_dms_replication_dose_response.csv"), index=False)
    pd.DataFrame(depth_rows).to_csv(os.path.join(OUT_DIR, "measured_dms_depth_gradient.csv"), index=False)
    pd.DataFrame(within_rows).to_csv(os.path.join(OUT_DIR, "measured_dms_within_protein_lipid_vs_water.csv"), index=False)
    pd.DataFrame(src_rows).to_csv(os.path.join(OUT_DIR, "measured_dms_source_residue_polarity_gap.csv"), index=False)

    print("=== measured_dms_replication_dose_response.csv ===")
    print(pd.DataFrame(dose_rows).to_string(index=False))
    print("\n=== measured_dms_depth_gradient.csv ===")
    print(pd.DataFrame(depth_rows).to_string(index=False))
    print("\n=== measured_dms_within_protein_lipid_vs_water.csv ===")
    print(pd.DataFrame(within_rows).to_string(index=False))
    print("\n=== Alanine and Proline ranks in ADRB2 and SLC22A1 ===")
    sdf = pd.DataFrame(src_rows)
    print(sdf[sdf.src.isin(["A", "P"])].to_string(index=False))


if __name__ == "__main__":
    main()
