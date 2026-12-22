#!/usr/bin/env python3
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats
from Bio.Align import substitution_matrices

ROOT = os.environ.get(
    "PAPER_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
REC = os.path.join(ROOT, "results")
sys.path[:0] = [os.path.dirname(os.path.abspath(__file__))]
import dms_replication as dr

HESSA = dr.HESSA_2007

GRANTHAM_CPV = {
    "S": (1.42,  9.2,  32.0), "R": (0.65, 10.5, 124.0), "L": (0.00,  4.9, 111.0),
    "P": (0.39,  8.0,  32.5), "T": (0.71,  8.6,  61.0), "A": (0.00,  8.1,  31.0),
    "V": (0.00,  5.9,  84.0), "G": (0.74,  9.0,   3.0), "I": (0.00,  5.2, 111.0),
    "F": (0.00,  5.2, 132.0), "Y": (0.20,  6.2, 136.0), "C": (2.75,  5.5,  55.0),
    "H": (0.58, 10.4,  96.0), "Q": (0.89, 10.5,  85.0), "N": (1.33, 11.6,  56.0),
    "K": (0.33, 11.3, 119.0), "D": (1.38, 13.0,  54.0), "E": (0.92, 12.3,  83.0),
    "M": (0.00,  5.7, 105.0), "W": (0.13,  5.4, 170.0),
}


def grantham(a, b):
    ca, pa, va = GRANTHAM_CPV[a]
    cb, pb, vb = GRANTHAM_CPV[b]
    return 50.723 * ((1.833 * (ca - cb) ** 2 + 0.1018 * (pa - pb) ** 2 + 0.000399 * (va - vb) ** 2) ** 0.5)


BL62 = substitution_matrices.load("BLOSUM62")


def partial_spearman(y, x, covs):
    ry = stats.rankdata(y)
    rx = stats.rankdata(x)
    z = np.column_stack([np.ones(len(ry))] + [stats.rankdata(c) for c in covs])
    ey = ry - z @ np.linalg.lstsq(z, ry, rcond=None)[0]
    ex = rx - z @ np.linalg.lstsq(z, rx, rcond=None)[0]
    r, p = stats.pearsonr(ex, ey)
    return float(r), float(p)


def main():
    rows = []

    for fn, label in [
        ("classes_protein_contacting.csv", "proteome_380_protein_contacting"),
        ("classes_solvent_contacting.csv", "proteome_380_solvent_contacting"),
    ]:
        df = pd.read_csv(os.path.join(REC, fn))
        c1, c2 = df.columns[0], df.columns[1]
        dcol = "diff_membrane_minus_control"
        ddg = np.array([HESSA[b] - HESSA[a] for a, b in zip(df[c1], df[c2])], dtype=float)
        bl = np.array([float(BL62[a, b]) for a, b in zip(df[c1], df[c2])], dtype=float)
        gr = np.array([grantham(a, b) for a, b in zip(df[c1], df[c2])], dtype=float)
        y = df[dcol].to_numpy(dtype=float)

        r_raw, p_raw = stats.spearmanr(ddg, y)
        r_bg, p_bg = partial_spearman(y, ddg, [bl, gr])
        src_dummies = [(df[c1] == aa).astype(float).to_numpy() for aa in sorted(df[c1].unique())[:-1]]
        r_full, p_full = partial_spearman(y, ddg, [bl, gr] + src_dummies)
        rows.append({
            "dataset": label,
            "stratum": "380_classes",
            "n": int(len(df)),
            "rho_raw": float(r_raw),
            "p_raw": float(p_raw),
            "rho_ctrl_blosum62_grantham": r_bg,
            "p_ctrl_blosum62_grantham": p_bg,
            "rho_ctrl_blosum62_grantham_baseline": r_full,
            "p_ctrl_blosum62_grantham_baseline": p_full,
        })

    ctx_cache = {acc: dr.load_protein_context(acc) for acc in ("P08100", "P07550", "O15245")}
    for ds_label, acc, fn, offset in [
        ("RHO_surface_trafficking", "P08100", "urn_mavedb_00001275-a-1.csv", 0),
        ("RHO_membrane_proximity", "P08100", "urn_mavedb_00001275-a-2.csv", 0),
        ("ADRB2_cAMP_signaling", "P07550", "ADRB2_HUMAN_Jones_2020.csv", 0),
        ("SLC22A1_surface_abundance", "O15245", "S22A1_HUMAN_Yee_2023_abundance.csv", 1),
        ("SLC22A1_substrate_uptake", "O15245", "S22A1_HUMAN_Yee_2023_activity.csv", 1),
    ]:
        seq, _, tm_depth, rsa, plddt = ctx_cache[acc]
        p = os.path.join(ROOT, "dms", fn)
        df = (
            dr.parse_mavedb(p, seq, tm_depth, rsa, plddt)
            if fn.startswith("urn_")
            else dr.parse_proteingym(p, offset, seq, tm_depth, rsa, plddt)
        )
        df["bl62"] = [float(BL62[a, b]) for a, b in zip(df["wt"], df["mut"])]
        df["gran"] = [grantham(a, b) for a, b in zip(df["wt"], df["mut"])]
        for st in ("lipid-facing", "buried in bundle", "water-facing loop"):
            sub = df[df["stratum"] == st]
            y = sub["score"].to_numpy(dtype=float)
            ddg = sub["dG"].to_numpy(dtype=float)
            bl = sub["bl62"].to_numpy(dtype=float)
            gr = sub["gran"].to_numpy(dtype=float)
            r_raw, p_raw = stats.spearmanr(ddg, y)
            r_bg, p_bg = partial_spearman(y, ddg, [bl, gr])
            pmean = sub.groupby("pos")["score"].transform("mean").to_numpy(dtype=float)
            r_pos, p_pos = partial_spearman(y - pmean, ddg, [bl, gr])
            rows.append({
                "dataset": ds_label,
                "stratum": st,
                "n": int(len(sub)),
                "rho_raw": float(r_raw),
                "p_raw": float(p_raw),
                "rho_ctrl_blosum62_grantham": r_bg,
                "p_ctrl_blosum62_grantham": p_bg,
                "rho_ctrl_blosum62_grantham_baseline": r_pos,
                "p_ctrl_blosum62_grantham_baseline": p_pos,
            })

    out_p = os.path.join(REC, "confound_nulls_blosum62_grantham.csv")
    out_df = pd.DataFrame(rows)
    out_df.to_csv(out_p, index=False)
    print("Wrote:", out_p)
    print(out_df.to_string(index=False))

    from math import comb
    POLAR = dr.POLAR
    perm_rows = []
    for fn, dcol, label in [
        ("per_class_both_arms_one_code_path.csv", "delta", "whole_arm_380"),
        ("classes_solvent_contacting.csv", "diff_membrane_minus_control", "solvent_contacting_380"),
    ]:
        dfp = pd.read_csv(os.path.join(REC, fn))
        c1, c2 = dfp.columns[0], dfp.columns[1]
        is_pol = dfp[c2].isin(POLAR).to_numpy()
        vals = dfp[dcol].to_numpy(dtype=float)
        srcs = dfp[c1].to_numpy()
        uniq = sorted(dfp[c1].unique())
        obs_ala = float(vals[(srcs == "A") & is_pol].mean() - vals[(srcs == "A") & (~is_pol)].mean())
        rng = np.random.default_rng(42)
        n_perm = 20000
        w_mat = np.zeros((len(uniq), len(vals)), dtype=float)
        for idx_a, aa in enumerate(uniq):
            mp = (srcs == aa) & is_pol
            mn = (srcs == aa) & (~is_pol)
            w_mat[idx_a, mp] = 1.0 / mp.sum()
            w_mat[idx_a, mn] = -1.0 / mn.sum()
        perm_idx = np.array([rng.permutation(len(vals)) for _ in range(n_perm)])
        pvals_mat = vals[perm_idx]
        max_gaps = (pvals_mat @ w_mat.T).max(axis=1)
        exceed = int((max_gaps >= obs_ala - 1e-12).sum())
        perm_rows.append({
            "matrix": label,
            "alanine_polarity_gap": obs_ala,
            "n_permutations": n_perm,
            "max_of_20_perm_p": exceed / n_perm,
            "top7_same_source_exact_p": 20 * comb(19, 7) / comb(380, 7),
        })
    perm_p = os.path.join(REC, "polarity_gap_permutation_nulls.csv")
    pd.DataFrame(perm_rows).to_csv(perm_p, index=False)
    print("Wrote:", perm_p)
    print(pd.DataFrame(perm_rows).to_string(index=False))


if __name__ == "__main__":
    main()
