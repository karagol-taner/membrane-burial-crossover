#!/usr/bin/env python3
import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, rcParams
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = os.environ.get(
    "PAPER_ROOT", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
)
REC = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "figures")
os.makedirs(OUT, exist_ok=True)


def configure_arial():
    candidates = [
        os.environ.get("FONT_DIR", ""),
    ]
    faces = ("Arial.ttf", "Arial Bold.ttf", "Arial Italic.ttf", "Arial Bold Italic.ttf")
    for d in candidates:
        if d and all(os.path.isfile(os.path.join(d, f)) for f in faces):
            font_manager.fontManager.ttflist = [
                fe for fe in font_manager.fontManager.ttflist
                if fe.name.lower() != "arial"
            ]
            for f in faces:
                font_manager.fontManager.addfont(os.path.join(d, f))
            if hasattr(font_manager, "_findfont_cached"):
                font_manager._findfont_cached.cache_clear()
            rcParams["font.family"] = "Arial"
            break
    else:
        rcParams["font.family"] = "sans-serif"
    rcParams["pdf.fonttype"] = 42
    rcParams["ps.fonttype"] = 42
    rcParams["svg.fonttype"] = "none"


configure_arial()

INK = "#18181B"
TEAL = "#1B7A5C"
PLUM = "#7E245C"
SAND = "#DCD8CF"
WHITE = "#FFFFFF"
MUTED = "#5C5B57"
GRID = "#E6E4DF"

rcParams.update({
    "figure.facecolor": WHITE,
    "axes.facecolor": WHITE,
    "savefig.facecolor": WHITE,
    "savefig.dpi": 400,
    "font.size": 8.0,
    "text.color": INK,
    "axes.labelcolor": INK,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.7,
    "xtick.color": INK,
    "ytick.color": INK,
    "xtick.labelsize": 7.4,
    "ytick.labelsize": 7.4,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 2.8,
    "ytick.major.size": 2.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "legend.fontsize": 7.2,
})


def panel_letter(ax, letter, x=-0.14, y=1.06):
    ax.text(
        x, y, letter, transform=ax.transAxes,
        fontsize=10.5, fontweight="bold", va="bottom", ha="left", color=INK
    )


def save_both(fig, stem):
    fig.savefig(os.path.join(OUT, f"{stem}.png"), dpi=400, bbox_inches="tight")
    fig.savefig(os.path.join(OUT, f"{stem}.svg"), bbox_inches="tight")
    plt.close(fig)


pooling = pd.read_csv(os.path.join(REC, "pooling_comparison.csv"))
dist_df = pd.read_csv(os.path.join(REC, "burial_and_disorder_by_distance.csv"))
bands = pd.read_csv(os.path.join(REC, "burial_band_crossover.csv"))
boot = pd.read_csv(os.path.join(REC, "protein_level_bootstrap_contrasts.csv")).set_index("contrast")
pc_cls = pd.read_csv(os.path.join(REC, "classes_protein_contacting.csv"))
sc_cls = pd.read_csv(os.path.join(REC, "classes_solvent_contacting.csv"))

fig = plt.figure(figsize=(7.1, 5.2))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.15], hspace=0.44, wspace=0.34)

ax_a = fig.add_subplot(gs[0, 0])
p_sub = pooling.iloc[:3].copy()
p_labels = [
    "All positions\n(whole protein)",
    "In-helix only\n(UniProt TRANSMEM)",
    "Out-of-helix\n(loops and domains)",
]
p_pcts = 100.0 * p_sub["classes_A_lower"].values / p_sub["classes"].values
y_pos = np.arange(len(p_labels))[::-1]
ax_a.axvline(50.0, color=INK, lw=0.85, ls=(0, (3, 2)), zorder=2)
for yp, pct_val, cnt_val, tot_val in zip(y_pos, p_pcts, p_sub["classes_A_lower"].values, p_sub["classes"].values):
    is_high = pct_val > 50.0
    ax_a.barh(
        yp, pct_val, height=0.56,
        color=TEAL if is_high else SAND,
        edgecolor=INK, linewidth=0.8,
        hatch="" if is_high else "///", zorder=3
    )
    tx = pct_val + 2.2 if pct_val < 78 else pct_val - 3.0
    ha = "left" if pct_val < 78 else "right"
    col = INK if pct_val < 78 else WHITE
    bbox_kw = dict(facecolor=WHITE, edgecolor="none", pad=0.9) if pct_val < 78 else None
    ax_a.text(
        tx, yp, f"{pct_val:.1f}% ({int(cnt_val)}/{int(tot_val)})",
        va="center", ha=ha, fontsize=7.1, fontweight="bold" if col == WHITE else "normal",
        color=col, bbox=bbox_kw, zorder=5
    )
ax_a.set_yticks(y_pos)
ax_a.set_yticklabels(p_labels, fontsize=7.2)
ax_a.set_xlim(0, 108)
ax_a.set_xlabel("Classes more tolerated in membrane (%)", fontsize=7.8)
ax_a.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax_a.set_axisbelow(True)
panel_letter(ax_a, "a", x=-0.34, y=1.06)

ax_b = fig.add_subplot(gs[0, 1])
ax_b2 = ax_b.twinx()
ax_b2.spines["top"].set_visible(False)
ax_b2.spines["right"].set_visible(True)
ax_b2.spines["right"].set_color(MUTED)
ax_b2.spines["right"].set_linewidth(0.7)

x_d = np.arange(len(dist_df))
d_labels = ["In\nhelix", "1-5", "6-15", "16-30", "31-60", "61-120", ">120"]
l1 = ax_b.plot(
    x_d, dist_df["rsa"].values, "-o", color=INK, mfc=INK, mec=WHITE,
    mew=0.6, ms=5.0, lw=1.4, label="Median RSA", zorder=4
)
l2 = ax_b2.plot(
    x_d, dist_df["plddt"].values, "--s", color=PLUM, mfc=WHITE, mec=PLUM,
    mew=1.2, ms=4.8, lw=1.3, label="Median pLDDT", zorder=3
)
ax_b.set_xticks(x_d)
ax_b.set_xticklabels(d_labels, fontsize=6.9)
ax_b.set_xlabel("Distance from nearest annotated helix (residues)", fontsize=7.8)
ax_b.set_ylabel("Median relative solvent accessibility", fontsize=7.6, color=INK)
ax_b2.set_ylabel("Median AlphaFold pLDDT", fontsize=7.6, color=PLUM)
ax_b.set_ylim(0.10, 0.62)
ax_b2.set_ylim(60, 102)
ax_b.grid(axis="y", color=GRID, lw=0.5, zorder=0)
ax_b.legend(
    handles=l1 + l2, loc="upper center", bbox_to_anchor=(0.50, 1.15),
    ncol=2, fontsize=6.9, handlelength=1.8, columnspacing=1.2
)
panel_letter(ax_b, "b", x=-0.22, y=1.06)

ax_c = fig.add_subplot(gs[1, 0])
b_labels = ["0.00-\n0.05", "0.05-\n0.10", "0.10-\n0.20", "0.20-\n0.30", "0.30-\n0.45", ">0.45"]
xb = np.arange(len(bands))
ax_c.axhline(50.0, color=MUTED, lw=0.85, ls=(0, (3, 2)), zorder=2)
ax_c.plot(xb, bands["pct"].values, "-", color=INK, lw=1.4, zorder=3)
sig_mask = bands["p_clustered"].values < 0.01
ax_c.plot(
    xb[sig_mask], bands["pct"].values[sig_mask], "o",
    mfc=INK, mec=WHITE, mew=0.7, ms=6.0, zorder=4, label="Clustered p < 0.001"
)
ax_c.plot(
    xb[~sig_mask], bands["pct"].values[~sig_mask], "o",
    mfc=WHITE, mec=INK, mew=1.2, ms=5.6, zorder=4, label="Transition (p ≥ 0.25)"
)
pc_pct = 100.0 * (pc_cls["diff_membrane_minus_control"] < 0).mean()
sc_pct = 100.0 * (sc_cls["diff_membrane_minus_control"] < 0).mean()
ax_c.axvline(5.68, color=GRID, lw=1.0, zorder=1)
for xc, val, row_key, mk, fc in [
    (6.30, pc_pct, "protein_contacting", "D", TEAL),
    (7.35, sc_pct, "solvent_contacting", "s", PLUM),
]:
    lo, hi = boot.loc[row_key, "pct_lo"], boot.loc[row_key, "pct_hi"]
    ax_c.errorbar(
        [xc], [val], yerr=[[val - lo], [hi - val]],
        fmt=mk, mfc=fc, mec=INK, mew=0.9, ms=5.8,
        ecolor=INK, elinewidth=1.1, capsize=2.8, zorder=5
    )
ax_c.set_xticks(list(xb) + [6.30, 7.35])
ax_c.set_xticklabels(b_labels + ["≤0.10\npool", ">0.45\npool"], fontsize=6.6)
ax_c.set_ylim(5, 106)
ax_c.set_xlim(-0.4, 7.85)
ax_c.set_xlabel("Relative solvent accessibility band", fontsize=7.8)
ax_c.set_ylabel("Classes more tolerated in membrane (%)", fontsize=7.6)
ax_c.grid(axis="y", color=GRID, lw=0.5, zorder=0)
ax_c.legend(loc="lower left", fontsize=6.7, handletextpad=0.35)
panel_letter(ax_c, "c", x=-0.18, y=1.05)

ax_d = fig.add_subplot(gs[1, 1])
ax_d.axhline(0.0, color=MUTED, lw=0.85, ls=(0, (3, 2)), zorder=2)
ax_d.plot(xb, bands["median_d"].values, "-", color=INK, lw=1.4, zorder=3)
ax_d.plot(
    xb[sig_mask], bands["median_d"].values[sig_mask], "o",
    mfc=INK, mec=WHITE, mew=0.7, ms=6.0, zorder=4
)
ax_d.plot(
    xb[~sig_mask], bands["median_d"].values[~sig_mask], "o",
    mfc=WHITE, mec=INK, mew=1.2, ms=5.6, zorder=4
)
pc_med = float(pc_cls["diff_membrane_minus_control"].median())
sc_med = float(sc_cls["diff_membrane_minus_control"].median())
ax_d.axvline(5.68, color=GRID, lw=1.0, zorder=1)
for xc, val, row_key, mk, fc, lbl in [
    (6.30, pc_med, "protein_contacting", "D", TEAL, "≤0.10 contrast (95% CI)"),
    (7.35, sc_med, "solvent_contacting", "s", PLUM, ">0.45 contrast (95% CI)"),
]:
    lo, hi = boot.loc[row_key, "med_lo"], boot.loc[row_key, "med_hi"]
    ax_d.errorbar(
        [xc], [val], yerr=[[val - lo], [hi - val]],
        fmt=mk, mfc=fc, mec=INK, mew=0.9, ms=5.8,
        ecolor=INK, elinewidth=1.1, capsize=2.8, zorder=5, label=lbl
    )
ax_d.set_xticks(list(xb) + [6.30, 7.35])
ax_d.set_xticklabels(b_labels + ["≤0.10\npool", ">0.45\npool"], fontsize=6.6)
ax_d.set_xlim(-0.4, 7.85)
ax_d.set_ylim(-0.045, 0.17)
ax_d.set_xlabel("Relative solvent accessibility band", fontsize=7.8)
ax_d.set_ylabel("Median Δ score (membrane − control)", fontsize=7.6)
ax_d.grid(axis="y", color=GRID, lw=0.5, zorder=0)
ax_d.legend(loc="upper left", fontsize=6.7, handletextpad=0.35)
panel_letter(ax_d, "d", x=-0.23, y=1.05)

save_both(fig, "Figure1")


depth_df = pd.read_csv(os.path.join(REC, "depth_within_helix.csv"))
d_order = ["0.00-0.25", "0.25-0.50", "0.50-0.75", "0.75-1.00"]
lf_d = depth_df[depth_df["stratum"].str.startswith("lipid-facing")].set_index("depth_band").loc[d_order]
bb_d = depth_df[depth_df["stratum"].str.startswith("buried")].set_index("depth_band").loc[d_order]

fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.65))
plt.subplots_adjust(wspace=0.36, bottom=0.26)
xd = np.arange(len(d_order))
specs = [
    ("a", "median_score", "Median AlphaMissense score", (0.45, 1.03)),
    ("b", "polarity_gap", "Polarity gap (to-polar − to-nonpolar)", (-0.02, 0.62)),
    ("c", "rho_insertion_energy", "Spearman ρ with ΔΔG of insertion", (0.15, 0.68)),
]
for ax, (let, col, ylab, ylim) in zip(axes, specs):
    ax.plot(
        xd, lf_d[col].values, "-o", color=INK, mfc=INK, mec=WHITE,
        mew=0.6, ms=5.6, lw=1.5, label="Lipid-facing (RSA > 0.45)", zorder=4
    )
    ax.plot(
        xd, bb_d[col].values, "--s", color=TEAL, mfc=WHITE, mec=TEAL,
        mew=1.3, ms=5.2, lw=1.35, label="Bundle-buried (RSA ≤ 0.10)", zorder=3
    )
    ax.set_xticks(xd)
    ax.set_xticklabels(["0.00-\n0.25", "0.25-\n0.50", "0.50-\n0.75", "0.75-\n1.00"], fontsize=6.9)
    ax.set_xlabel("Normalized helix depth (0 = core)", fontsize=7.5)
    ax.set_ylabel(ylab, fontsize=7.6)
    ax.set_ylim(*ylim)
    ax.grid(axis="y", color=GRID, lw=0.5, zorder=0)
    panel_letter(ax, let, x=-0.22, y=1.04)

axes[1].legend(
    loc="upper center", bbox_to_anchor=(0.5, -0.30),
    ncol=2, fontsize=7.4, columnspacing=1.6
)
save_both(fig, "Figure2")


am_ie = pd.read_csv(os.path.join(REC, "insertion_energy_dose_response_alphamissense.csv")).set_index("stratum")
rho_ie = pd.read_csv(os.path.join(REC, "rhodopsin_hydrophobicity_dose_response.csv"))
rep_ie = pd.read_csv(os.path.join(REC, "measured_dms_replication_dose_response.csv"))
dms_depth = pd.read_csv(os.path.join(REC, "measured_dms_depth_gradient.csv"))

fig = plt.figure(figsize=(7.2, 5.15))
gs3 = GridSpec(2, 2, figure=fig, height_ratios=[1.0, 1.12], hspace=0.46, wspace=0.34)

ax3a = fig.add_subplot(gs3[0, 0])
am_order = [
    ("membrane, lipid-facing", "Membrane,\nlipid-facing", INK, ""),
    ("membrane, buried in bundle", "Membrane,\nburied in bundle", TEAL, ""),
    ("control, buried in core", "Control,\nburied in core", SAND, "///"),
    ("control, water-facing", "Control,\nwater-facing", WHITE, ""),
]
ya = np.arange(len(am_order))[::-1]
for yp, (k, lbl, fc, ht) in zip(ya, am_order):
    val = float(am_ie.loc[k, "rho"])
    n_obs = int(am_ie.loc[k, "n"])
    ax3a.barh(yp, val, height=0.56, color=fc, edgecolor=INK, lw=0.85, hatch=ht, zorder=3)
    tx = max(val, 0.0) + 0.016
    ax3a.text(tx, yp, f"{val:+.3f} (n={n_obs:,})", va="center", ha="left", fontsize=6.7, color=INK)
ax3a.axvline(0.0, color=INK, lw=0.85, zorder=4)
ax3a.set_yticks(ya)
ax3a.set_yticklabels([x[1] for x in am_order], fontsize=7.1)
ax3a.set_xlim(-0.12, 0.74)
ax3a.set_xlabel("Spearman ρ (AlphaMissense vs ΔΔG)", fontsize=7.7)
ax3a.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax3a.set_axisbelow(True)
panel_letter(ax3a, "a", x=-0.32, y=1.05)

ax3b = fig.add_subplot(gs3[0, 1])
assay_keys = [
    ("RHO", "surface trafficking", "RHO\ntrafficking"),
    ("RHO", "membrane proximity", "RHO\nproximity"),
    ("ADRB2", "cAMP signaling", "ADRB2\nsignaling"),
    ("SLC22A1", "surface abundance", "SLC22A1\nabundance"),
    ("SLC22A1", "substrate uptake", "SLC22A1\nuptake"),
]
lf_dm = dms_depth[dms_depth["stratum"] == "lipid-facing"]
xb3 = np.arange(len(assay_keys))
bw = 0.34
core_vals, intf_vals = [], []
for prot, asy, _ in assay_keys:
    c_v = float(lf_dm[(lf_dm.protein == prot) & (lf_dm.assay == asy) & (lf_dm.depth_half.str.startswith("core"))]["rho_dG"].iloc[0])
    i_v = float(lf_dm[(lf_dm.protein == prot) & (lf_dm.assay == asy) & (lf_dm.depth_half.str.startswith("interface"))]["rho_dG"].iloc[0])
    core_vals.append(c_v)
    intf_vals.append(i_v)
ax3b.bar(xb3 - bw / 2, core_vals, width=bw, color=INK, edgecolor=INK, lw=0.8, label="Core (depth 0.00-0.50)", zorder=3)
ax3b.bar(xb3 + bw / 2, intf_vals, width=bw, color=SAND, edgecolor=INK, lw=0.8, hatch="///", label="Interface (depth 0.50-1.00)", zorder=3)
ax3b.axhline(0.0, color=INK, lw=0.8, zorder=4)
ax3b.set_xticks(xb3)
ax3b.set_xticklabels([x[2] for x in assay_keys], fontsize=6.7)
ax3b.set_ylim(-0.92, 0.08)
ax3b.set_ylabel("Measured lipid-facing ρ with ΔΔG", fontsize=7.6)
ax3b.grid(axis="y", color=GRID, lw=0.5, zorder=0)
ax3b.set_axisbelow(True)
ax3b.legend(loc="lower left", fontsize=6.7)
panel_letter(ax3b, "b", x=-0.18, y=1.05)

ax3c = fig.add_subplot(gs3[1, :])
combined_dms = []
for asy_raw, asy_lbl in [("surface trafficking", "RHO\nsurface trafficking"), ("membrane proximity", "RHO\nmembrane proximity")]:
    sub = rho_ie[rho_ie["assay"] == asy_raw].set_index("stratum")
    combined_dms.append((
        asy_lbl,
        float(sub.loc["lipid-facing", "rho_dG"]),
        float(sub.loc["buried in bundle", "rho_dG"]),
        float(sub.loc["water-facing loop", "rho_dG"]),
    ))
for prot, asy_raw, asy_lbl in [
    ("ADRB2", "cAMP signaling", "ADRB2\ncAMP signaling"),
    ("SLC22A1", "surface abundance", "SLC22A1 (OCT1)\nsurface abundance"),
    ("SLC22A1", "substrate uptake", "SLC22A1 (OCT1)\nsubstrate uptake"),
]:
    sub = rep_ie[(rep_ie["protein"] == prot) & (rep_ie["assay"] == asy_raw)].set_index("stratum")
    combined_dms.append((
        asy_lbl,
        float(sub.loc["lipid-facing", "rho_dG"]),
        float(sub.loc["buried in bundle", "rho_dG"]),
        float(sub.loc["water-facing loop", "rho_dG"]),
    ))

xc3 = np.arange(len(combined_dms))
w3 = 0.25
lf_v = [r[1] for r in combined_dms]
bb_v = [r[2] for r in combined_dms]
wf_v = [r[3] for r in combined_dms]
ax3c.bar(xc3 - w3, lf_v, width=w3, color=INK, edgecolor=INK, lw=0.85, label="Lipid-facing helix (RSA > 0.45)", zorder=3)
ax3c.bar(xc3, bb_v, width=w3, color=TEAL, edgecolor=INK, lw=0.85, hatch="//", label="Bundle-buried helix (RSA ≤ 0.10)", zorder=3)
ax3c.bar(xc3 + w3, wf_v, width=w3, color=WHITE, edgecolor=INK, lw=0.85, label="Water-facing loop (RSA > 0.45)", zorder=3)
for xi, (v1, v2, v3) in enumerate(zip(lf_v, bb_v, wf_v)):
    ax3c.text(xi - w3, v1 - 0.022, f"{v1:.3f}", ha="center", va="top", fontsize=6.5, fontweight="bold", color=INK)
    ax3c.text(xi, v2 - 0.022, f"{v2:.3f}", ha="center", va="top", fontsize=6.5, color=INK)
    vy = v3 - 0.022 if v3 <= 0 else v3 + 0.014
    va = "top" if v3 <= 0 else "bottom"
    ax3c.text(xi + w3, vy, f"{v3:+.3f}", ha="center", va=va, fontsize=6.4, color=MUTED)
ax3c.axhline(0.0, color=INK, lw=0.85, zorder=4)
ax3c.set_xticks(xc3)
ax3c.set_xticklabels([r[0] for r in combined_dms], fontsize=7.3)
ax3c.set_ylim(-0.56, 0.13)
ax3c.set_ylabel("Measured DMS ρ with ΔΔG", fontsize=7.8)
ax3c.grid(axis="y", color=GRID, lw=0.5, zorder=0)
ax3c.set_axisbelow(True)
ax3c.legend(
    loc="upper center", bbox_to_anchor=(0.5, -0.22),
    ncol=3, fontsize=7.1, columnspacing=1.2
)
panel_letter(ax3c, "c", x=-0.10, y=1.06)

save_both(fig, "Figure3")


pg_raw = pd.read_csv(os.path.join(REC, "polarity_gap_by_source_residue_alphamissense.csv")).set_index("src")
pg_bm = pd.read_csv(os.path.join(REC, "polarity_gap_burial_matched.csv")).rename(columns={"Unnamed: 0": "src"}).set_index("src")
tm_xlsx = os.path.join(REC, "TM_vs_nonTM_results.xlsx")
pp = pd.read_excel(tm_xlsx, sheet_name="Per_protein_effects")
adj = pd.read_csv(os.path.join(REC, "effects_all_adj.csv"))

fig = plt.figure(figsize=(7.1, 4.7))
gs4 = GridSpec(2, 2, figure=fig, width_ratios=[1.05, 1.15], hspace=0.38, wspace=0.36)

ax4a = fig.add_subplot(gs4[:, 0])
order_aa = list(pg_bm.sort_values("polarity_gap_burial_matched").index)
ya4 = np.arange(len(order_aa))
bm_vals = [float(pg_bm.loc[a, "polarity_gap_burial_matched"]) for a in order_aa]
rw_vals = [float(pg_raw.loc[a, "gap_polar_minus_nonpolar"]) for a in order_aa]

ax4a.axvline(0.0, color=MUTED, lw=0.8, ls=(0, (3, 2)), zorder=1)
for yi, aa, bmv, rwv in zip(ya4, order_aa, bm_vals, rw_vals):
    ax4a.plot([rwv, bmv], [yi, yi], "-", color=SAND, lw=1.2, zorder=2)
ax4a.plot(
    rw_vals, ya4, "^", mfc=WHITE, mec=MUTED, mew=0.95, ms=4.8,
    label="Whole-arm gap", zorder=3
)
for yi, aa, bmv in zip(ya4, order_aa, bm_vals):
    is_ap = aa in ("A", "P")
    fc = PLUM if aa == "A" else (SAND if aa == "P" else INK)
    ms = 6.4 if is_ap else 4.8
    ax4a.plot(bmv, yi, "o", mfc=fc, mec=INK, mew=0.9, ms=ms, zorder=4)
ax4a.plot([], [], "o", mfc=INK, mec=INK, ms=4.8, label="Burial-matched gap")
ytick_lbls = [f"{a} *" if a in ("A", "P") else a for a in order_aa]
ax4a.set_yticks(ya4)
ax4a.set_yticklabels(ytick_lbls, fontsize=7.2)
for tick, aa in zip(ax4a.get_yticklabels(), order_aa):
    if aa in ("A", "P"):
        tick.set_fontweight("bold")
ax4a.set_xlabel("Polarity gap (to-polar − to-nonpolar)", fontsize=7.7)
ax4a.set_ylabel("Source amino acid", fontsize=7.8)
ax4a.set_xlim(-0.11, 0.28)
ax4a.grid(axis="x", color=GRID, lw=0.5, zorder=0)
ax4a.legend(loc="lower right", fontsize=6.9)
panel_letter(ax4a, "a", x=-0.20, y=1.02)

sector = dict(zip(pp["acc"], pp["membrane_sector_subunit"]))
strata_cfg = [
    ("memb_complex", "Membrane-complex\nsubunits", "o", TEAL),
    ("free_peptide", "Freely secreted\npeptides", "s", WHITE),
]
p4_data = [
    ("b", {cl: pp.loc[pp["class"] == cl, ["acc", "cliffs_delta_nonpolar_to_polar"]].rename(
        columns={"cliffs_delta_nonpolar_to_polar": "delta"}) for cl in ("memb_complex", "free_peptide")}),
    ("c", {cl: adj.loc[adj["cls"] == cl, ["acc", "delta"]] for cl in ("memb_complex", "free_peptide")}),
]
for idx_p, (let, dmap) in enumerate(p4_data):
    axp = fig.add_subplot(gs4[idx_p, 1])
    rng = np.random.default_rng(0)
    for k, (cl, lab, mk, fc) in enumerate(strata_cfg):
        s = dmap[cl]
        d = s["delta"].values
        y_j = k + rng.uniform(-0.15, 0.15, len(d))
        sec = np.array([bool(sector.get(a, False)) for a in s["acc"]])
        axp.plot(
            d[~sec], y_j[~sec], mk, ms=4.6, mfc=fc, mec=INK,
            mew=0.8, ls="", alpha=0.92, zorder=3
        )
        if sec.any():
            axp.plot(
                d[sec], y_j[sec], mk, ms=7.2, mfc=PLUM, mec=INK,
                mew=1.3, ls="", zorder=4
            )
        med = float(np.median(d))
        axp.plot([med, med], [k - 0.28, k + 0.28], "-", color=INK, lw=2.0, zorder=5)
        axp.text(med, k + 0.33, f"{med:+.3f}", ha="center", fontsize=6.9, fontweight="bold", color=INK)
        axp.text(-0.205, k - 0.39, f"{int((d > 0).sum())}/{len(d)} > 0", ha="left", fontsize=6.7, color=MUTED)
    axp.axvline(0.0, color=INK, lw=0.85, ls=(0, (3, 2)), zorder=2)
    axp.set_yticks([0, 1])
    axp.set_yticklabels([r[1] for r in strata_cfg], fontsize=7.1)
    axp.set_ylim(-0.60, 1.58)
    axp.set_xlim(-0.22, 0.44)
    axp.grid(axis="x", color=GRID, lw=0.5, zorder=0)
    if idx_p == 1:
        axp.set_xlabel("Per-protein nonpolar-to-polar effect size (Cliff's δ)", fontsize=7.6)
        axp.legend(
            handles=[Line2D([], [], marker="o", ls="", mfc=PLUM, mec=INK, mew=1.3, ms=6.6,
                            label="Helix-free membrane-sector subunit (n = 4)")],
            loc="upper left", bbox_to_anchor=(-0.05, -0.30), fontsize=6.9
        )
    panel_letter(axp, let, x=-0.30, y=1.04)

save_both(fig, "Figure4")


pairs = pd.read_excel(tm_xlsx, sheet_name="Pair_correlations")

fig, ax5 = plt.subplots(figsize=(4.7, 3.65))
ax5.axhspan(-0.75, 0.0, color=SAND, alpha=0.38, zorder=0)
ax5.plot([-0.75, 1.0], [-0.75, 1.0], ls=(0, (3, 2)), color=MUTED, lw=0.8, zorder=1)
ax5.axhline(0.0, color=INK, lw=0.85, zorder=2)

pos_m = pairs["rho_position_controlled"] >= 0.0
neg_m = ~pos_m
ax5.scatter(
    pairs.loc[pos_m, "rho_raw"], pairs.loc[pos_m, "rho_position_controlled"],
    s=24, marker="o", facecolor=TEAL, edgecolor=INK, linewidths=0.55,
    label=f"Positive after control ({int(pos_m.sum())}/190)", zorder=3
)
ax5.scatter(
    pairs.loc[neg_m, "rho_raw"], pairs.loc[neg_m, "rho_position_controlled"],
    s=26, marker="v", facecolor=WHITE, edgecolor=PLUM, linewidths=0.95,
    label=f"Sign inverted ({int(neg_m.sum())}/190)", zorder=4
)

inv_top = pairs.sort_values("rho_position_controlled").head(4)
offsets_inv = {0: (7, -3), 1: (7, -3), 2: (-25, -16), 3: (7, -3)}
for idx_i, (_, r) in enumerate(inv_top.iterrows()):
    ax5.annotate(
        f"{r.target_A}/{r.target_B}",
        (r.rho_raw, r.rho_position_controlled),
        textcoords="offset points", xytext=offsets_inv.get(idx_i, (7, -3)), fontsize=6.7, color=INK
    )
for a_pair, b_pair, xy_off in [("F", "Y", (-28, 12)), ("T", "V", (-26, 14)), ("C", "R", (4, -18))]:
    hit = pairs[((pairs.target_A == a_pair) & (pairs.target_B == b_pair)) |
                ((pairs.target_A == b_pair) & (pairs.target_B == a_pair))]
    if len(hit):
        r = hit.iloc[0]
        ax5.annotate(
            f"{r.target_A}/{r.target_B}",
            (r.rho_raw, r.rho_position_controlled),
            textcoords="offset points", xytext=xy_off, fontsize=6.8,
            fontweight="bold" if (a_pair, b_pair) != ("C", "R") else "normal", color=INK,
            arrowprops=dict(arrowstyle="-", lw=0.55, color=MUTED, shrinkA=0, shrinkB=3)
        )

ax5.set_xlabel("Raw pairwise Spearman ρ", fontsize=8.0)
ax5.set_ylabel("Position-controlled Spearman ρ", fontsize=8.0)
ax5.set_xlim(0.60, 1.01)
ax5.set_ylim(-0.72, 0.96)
ax5.grid(color=GRID, lw=0.5, zorder=0)
ax5.set_axisbelow(True)
ax5.legend(loc="lower right", fontsize=7.1)

save_both(fig, "Figure5")

for n in (1, 2, 3, 4, 5):
    p_png = os.path.join(OUT, f"Figure{n}.png")
    p_svg = os.path.join(OUT, f"Figure{n}.svg")
    if not (os.path.exists(p_png) and os.path.exists(p_svg)):
        raise SystemExit(f"MISSING Figure{n}")
print("Built Figures 1-5 (PNG 400 dpi + SVG) in", OUT)
