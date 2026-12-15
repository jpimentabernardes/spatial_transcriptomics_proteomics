#!/usr/bin/env python
"""06d_uc_fig3_brief4.py -- UC biopsy spatial transcriptomics, Brief 4: Figure 3J and 3M redrawn around the
three features that drive the locked spatial score (tuft cells, mast cells, inflammatory monocytes /
macrophages), plus the supplementary panel on the mast-cell denominator.

    python 06d_uc_fig3_brief4.py --export-dir <project>/data/export/06uc_fig3 \\
        --cdc-scores 10f_CDCgroup_locked_scores_Xenium.csv \\
        --biopsy-features spatial_features_per_biopsy.csv \\
        --core-features <project>/tables/05uc_core_features.csv \\
        --clinical UCbiopsy_Spatial_Metadata_Endpoint.csv \\
        --single-auc <project>/figures/fig3_v3/single_feature_AUC.csv \\
        --out-dir <project>/figures/fig3_v4 [--font-path ~/.fonts/Arial.ttf]

Definitions of Briefs 1-3 are unchanged: the 28 CDC + CDC-like biopsies (8 MTE), core QC, one core per biopsy
(the QC core with most cells). The feature values of 3J and of the mast panel are the score's own columns in
spatial_features_per_biopsy.csv (per-mm2 columns are log1p there and are plotted back-transformed, expm1, on a
log10 axis). AUC and permutation p in the titles are copied from single_feature_AUC.csv (06b / 06c run), not
recomputed; the AUC is recomputed only as a check.

OUTPUT (out-dir)
  fig3J_v4_score_features      (.png/.pdf, 5.5 x 2.6 in)
  figK_core_maps_v4, figK_core_maps_v4_supp (.png/.pdf)
  suppMast_denominators        (.png/.pdf, 4.5 x 2.4 in)
  fig_v4_definition_check.csv  each score column vs counts in the core's cells (which definition it matches)
  fig_v4_values.csv            per biopsy values used in the plots (core id, MolRem number, MTE, steroids, features)
  fig_v4_notes.txt             everything printed

Patient_ID is never written. No CDC score is computed from the spatial panel and no CDC signature gene is named.
"""

import glob
import importlib.util
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("brief3", os.path.join(HERE, "06c_uc_fig3_brief3.py"))
b3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(b3)
b2, f3 = b3.b2, b3.f3
note, stop, signed = f3.note, f3.stop, f3.signed
clean_axes, auc = b2.clean_axes, b2.auc
G_COL, G_NAME = f3.G_COL, f3.G_NAME

TUFT_COL, MAST_COL = "#6A3D8A", "#7a8b8b"      # tuft as in v3; mast = the Brief 1 palette colour of mast cells
MONO_COL = "#36648b"                            # the Brief 1 palette colour of macrophages
MONO_LABELS = ["Monocyte", "Macrophage", "IFN_response_macrophage"]   # as mono_mac in Brief 3
# score column, panel name, unit, log1p in the file, expected AUC, expected p, expected direction (brief 4)
J_FEATS = [("XEN_comp_Tuft_pct", "Tuft cells", "% of all cells", False, 0.77, 0.036, None),
           ("XEN_Mast_per_mm2", "Mast cells", "per mm²", True, 0.68, 0.16, None),
           ("XEN_Inflam_mono_mac_per_mm2", "Inflamm. monocytes /\nmacrophages", "per mm²", True, 0.65, 0.25, None)]
MAST_FEATS = [("XEN_Mast_per_mm2", "Per mm²", "per mm²", True, 0.68, None, "lower"),
              ("XEN_Mast_pct_immune", "% of immune cells", "% of immune cells", False, 0.63, None, "lower"),
              ("XEN_comp_Mast_cell_pct", "% of all cells", "% of all cells", False, 0.66, None, "higher")]
DIFFS = []
MAST = [MAST_COL]


def flag(msg):
    DIFFS.append(msg)
    note("!! " + msg)


def parse_args(argv=None):
    p = b2.make_parser(__doc__)
    p.set_defaults(out_dir="fig3_v4")
    p.add_argument("--single-auc", default=None,
                   help="single_feature_AUC.csv of the 06b / 06c run (default: out-dir, then ../fig3_v3, ../fig3_brief2)")
    p.add_argument("--supp-cores", default="A_4m,A_3b,A_3k,A_4c", help="cores of figK_core_maps_v4_supp")
    p.add_argument("--no-zoom", action="store_true")
    p.add_argument("--zoom-um", type=float, default=300)
    p.add_argument("--mast-colour", default=MAST_COL,
                   help="highlight colour of mast cells in the maps (default: the Brief 1 palette colour)")
    p.add_argument("--monomac-labels", default="auto",
                   help="labels highlighted in the mono / mac map column: 'auto' = the label set whose density matches "
                        "XEN_Inflam_mono_mac_per_mm2 (else Monocyte, Macrophage, IFN_response_macrophage), or a "
                        "comma-separated list")
    p.add_argument("--font-path", default=None,
                   help="Arial .ttf file(s) or a folder with them (also searched: ~/.fonts, ~/.local/share/fonts, ~/fonts)")
    return p.parse_args(argv)


def add_fonts(path):
    if not path:
        return
    from matplotlib import font_manager
    path = os.path.expanduser(path)
    files = sorted(glob.glob(os.path.join(path, "*.ttf")) + glob.glob(os.path.join(path, "*.TTF"))) \
        if os.path.isdir(path) else [path]
    files = [f for f in files if os.path.isfile(f)]
    if not files:
        note(f"!! --font-path {path}: no .ttf file found")
    for f in files:
        font_manager.fontManager.addfont(f)
    if files:
        note(f"fonts added from --font-path: {', '.join(os.path.basename(f) for f in files)}")


def find_single_auc(a):
    cands = [a.single_auc] if a.single_auc else [
        os.path.join(a.out_dir, "single_feature_AUC.csv"),
        os.path.join(os.path.dirname(os.path.abspath(a.out_dir)), "fig3_v3", "single_feature_AUC.csv"),
        os.path.join(os.path.dirname(os.path.abspath(a.out_dir)), "fig3_brief2", "single_feature_AUC.csv")]
    for c in cands:
        if c and os.path.isfile(c):
            note(f"AUC / p for the titles from {c}")
            return pd.read_csv(c)
    stop("single_feature_AUC.csv not found (tried: " + ", ".join(map(str, cands)) + "); pass --single-auc")


def fmt_p2(p):
    if pd.isna(p):
        return "p = NA"
    return "p < 0.001" if p < 0.001 else f"p = {p:.2g}"


def auc_row(sa, col):
    r = sa[sa.feature_column == col]
    if r.empty:
        stop(f"{col} is not in single_feature_AUC.csv -- was it left out of the 06b run (constant / sparse)?")
    return r.iloc[0]


def data28(ctx, bf_path):
    """The 28 (one core each) with the score's own feature columns."""
    bf = pd.read_csv(bf_path)
    need = sorted({c for c, *_ in J_FEATS + MAST_FEATS})
    miss = [c for c in need if c not in bf.columns]
    if miss:
        stop(f"column(s) {miss} not in {bf_path}")
    bf = bf[["MolRem"] + need].copy()
    bf["_k"] = bf.MolRem.map(b2.molnum)
    if bf._k.duplicated().any():
        stop(f"{int(bf._k.duplicated().sum())} duplicated MolRem number(s) in {bf_path}")
    h = ctx.have.drop(columns=[c for c in ctx.have.columns if c in need])
    h = h.assign(_k=h.MolRem.map(b2.molnum))
    d = h.merge(bf.drop(columns="MolRem"), on="_k", how="left").drop(columns="_k")
    nmiss = int(d[need].isna().all(axis=1).sum())
    if nmiss:
        flag(f"{nmiss} of the 28 biopsies have no row in {os.path.basename(bf_path)}")
    for c, _, unit, lg, *_ in J_FEATS + MAST_FEATS:
        v = pd.to_numeric(d[c], errors="coerce")
        d[c] = v
        if lg:
            if v.max() > 15:
                flag(f"{c}: max {v.max():.1f} -- does not look log1p-transformed; plotted as expm1 anyway")
            d[c + "_bt"] = np.expm1(v)
        else:
            d[c + "_bt"] = v
    return d


def check_auc(d, col, r):
    """Recompute the AUC only as a check of the copied value (permutation p is not recomputed)."""
    y = d.esc_2y.to_numpy(float)
    A = auc(d[col].to_numpy(float), y)
    if pd.notna(A) and pd.notna(r.auc) and abs(A - r.auc) > 0.005:
        flag(f"{col}: AUC in single_feature_AUC.csv {r.auc:.3f}, recomputed here {A:.3f} (same 28?)")


def compare(col, r, exp_auc, exp_p, exp_dir):
    got = []
    if exp_auc is not None and abs(round(r.auc_direction_free, 2) - exp_auc) > 0.005:
        flag(f"{col}: AUC {r.auc_direction_free:.2f}, brief expects {exp_auc:.2f}")
    if exp_p is not None and (pd.isna(r.perm_p) or abs(r.perm_p - exp_p) > max(0.01, 0.15 * exp_p)):
        flag(f"{col}: permutation p {r.perm_p:.3g}, brief expects {exp_p:.2g} (permutation p varies with seed / n-perm)")
    if exp_dir is not None and not str(r.direction).startswith(exp_dir):
        flag(f"{col}: direction '{r.direction}', brief expects '{exp_dir} in MTE yes'")
    return got


def box_panel(ax, d, col, log, rng, ylab):
    """Box plot + jittered points, MTE no vs yes. log: log10 axis; if some values are 0, a symmetric-log axis
    (linear between 0 and 1, log above) so that the zeros are shown instead of dropped."""
    import matplotlib.ticker as mt
    v = d[col + "_bt"]
    nz = int((v <= 0).sum()) if log else 0
    if nz:
        note(f"  {col}: {nz} biopsy(ies) with 0 per mm² -> symmetric-log axis (linear below 1), zeros shown at 0")
    data = [v[(d.esc_2y == g) & v.notna()].to_numpy() for g in (0, 1)]
    ax.boxplot(data, positions=[0, 1], widths=0.55, showfliers=False, patch_artist=True,
               medianprops=dict(color="black", lw=1), boxprops=dict(fc="#F4F4F4", ec="#888", lw=0.7),
               whiskerprops=dict(lw=0.7, color="#888"), capprops=dict(lw=0.7, color="#888"))
    for g in (0, 1):
        sub = d[(d.esc_2y == g) & v.notna()]
        xj = g + rng.uniform(-0.16, 0.16, len(sub))
        on = (sub.On_steroids == 1).to_numpy()
        ax.scatter(xj[on], sub[col + "_bt"][on], s=13, c=G_COL[g], lw=0.6, edgecolors=G_COL[g], zorder=3)
        ax.scatter(xj[~on], sub[col + "_bt"][~on], s=13, facecolors="white", edgecolors=G_COL[g], lw=0.8, zorder=3)
    if log and nz:
        ax.set_yscale("symlog", linthresh=1, linscale=0.4)
        top = float(np.nanmax(v)) if v.notna().any() else 10
        ticks = [0] + [t for t in (1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000) if t <= top * 1.05]
        ax.set_yticks(ticks)
        ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda x, _: f"{x:g}"))
        ax.yaxis.set_minor_locator(mt.NullLocator())
        ax.set_ylim(-0.15, top * 1.3)
    elif log:
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(mt.LogLocator(base=10, subs=(1.0, 2.0, 5.0)))
        ax.yaxis.set_minor_locator(mt.LogLocator(base=10, subs=np.arange(1, 10) * 1.0))
        ax.yaxis.set_major_formatter(mt.FuncFormatter(lambda x, _: f"{x:g}"))
        ax.yaxis.set_minor_formatter(mt.NullFormatter())
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["MTE\nno", "MTE\nyes"], fontsize=6.5)
    for tl, g in zip(ax.get_xticklabels(), (0, 1)):
        tl.set_color(G_COL[g])
    ax.set_ylabel(ylab + (" (0 shown)" if nz else ""), fontsize=6.5, labelpad=2)
    ax.tick_params(axis="y", labelsize=6)
    ax.set_xlim(-0.6, 1.6)
    clean_axes(ax)
    return nz


def steroid_legend(fig, x, y):
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc="#555", mec="#555", ms=4, label="on steroids"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec="#555", ms=4, label="steroid-free")],
               loc="lower right", bbox_to_anchor=(x, y), ncol=2, frameon=False, fontsize=6, handletextpad=0.2,
               columnspacing=0.8)


def save_exact(fig, out, name):
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=400, facecolor="white")


def med(d, col, g):
    return d[col][d.esc_2y == g].median()


def figure_J(d, sa, out, seed):
    import matplotlib.pyplot as plt
    note("== Figure 3J v4 (fig3J_v4_score_features)")
    rng = np.random.default_rng(seed + 3)
    fig, axs = plt.subplots(1, 3, figsize=(5.5, 2.6))
    n0, n1 = int((d.esc_2y == 0).sum()), int((d.esc_2y == 1).sum())
    for ax, (c, nm, unit, lg, ea, ep, ed) in zip(axs, J_FEATS):
        r = auc_row(sa, c)
        check_auc(d, c, r)
        compare(c, r, ea, ep, ed)
        box_panel(ax, d, c, lg, rng, unit)
        ax.set_title(f"{nm}\nAUC {r.auc_direction_free:.2f}, {fmt_p2(r.perm_p)}", fontsize=6.8)
        m0, m1 = med(d, c + "_bt", 0), med(d, c + "_bt", 1)
        dig = 0 if lg else 2
        note(f"  {nm.replace(chr(10), ' ')} ({unit}; {c}{', expm1 of the log1p column' if lg else ''}): n MTE no {n0}, "
             f"MTE yes {n1}; median {m0:.{dig}f} vs {m1:.{dig}f}; AUC {r.auc_direction_free:.2f} ({r.direction}), "
             f"permutation p {r.perm_p:.3g} (from single_feature_AUC.csv)")
    steroid_legend(fig, 0.99, 0.0)
    fig.text(0.01, 0.015, f"28 CDC + CDC-like biopsies (MTE no n = {n0}, MTE yes n = {n1}), one core each.\n"
             "AUC direction-free; two-sided permutation p.", fontsize=5.6, color="#444", va="bottom")
    fig.subplots_adjust(left=0.08, right=0.99, top=0.83, bottom=0.27, wspace=0.62)
    save_exact(fig, out, "fig3J_v4_score_features")
    plt.close(fig)


def figure_mast(d, sa, cf, out, seed):
    import matplotlib.pyplot as plt
    note("== suppMast_denominators")
    rng = np.random.default_rng(seed + 5)
    fig, axs = plt.subplots(1, 3, figsize=(4.5, 2.4))
    for ax, (c, nm, unit, lg, ea, ep, ed) in zip(axs, MAST_FEATS):
        r = auc_row(sa, c)
        check_auc(d, c, r)
        compare(c, r, ea, ep, ed)
        box_panel(ax, d, c, lg, rng, unit)
        ax.set_title(f"{nm}\nAUC {r.auc_direction_free:.2f}\n{r.direction}", fontsize=6.2)
        m0, m1 = med(d, c + "_bt", 0), med(d, c + "_bt", 1)
        note(f"  mast cells, {nm} ({c}): median {m0:.3g} vs {m1:.3g}; AUC {r.auc_direction_free:.2f}, "
             f"{r.direction}, permutation p {r.perm_p:.3g}")
    fig.text(0.01, 0.985, "Mast cells: the direction depends on the denominator", fontsize=7, fontweight="bold", va="top")
    steroid_legend(fig, 0.99, 0.0)
    fig.text(0.01, 0.015, "28 CDC + CDC-like biopsies, one core each;\nAUC direction-free, from the single-feature table.",
             fontsize=5.4, color="#444", va="bottom")
    fig.subplots_adjust(left=0.1, right=0.98, top=0.76, bottom=0.27, wspace=0.75)
    save_exact(fig, out, "suppMast_denominators")
    plt.close(fig)
    # why the direction flips: total cell density and immune fraction per group
    x = d.merge(cf[["core_id", "n_all", "n_imm", "core_area_mm2"]], on="core_id", how="left")
    x["density_all"] = x.n_all / x.core_area_mm2
    x["imm_pct"] = 100 * x.n_imm / x.n_all
    mp = x.XEN_comp_Mast_cell_pct
    ok = (mp > 0) & (x.XEN_Mast_pct_immune > 0)
    x["density_from_score"] = np.where(mp > 0, x.XEN_Mast_per_mm2_bt / (mp / 100), np.nan)
    x["imm_pct_from_score"] = np.where(ok, 100 * mp / x.XEN_Mast_pct_immune, np.nan)
    rows = []
    for c, lab in (("density_all", "all cells per mm² (cells of the core / core area)"),
                   ("imm_pct", "immune cells, % of all cells (compartment of the object)"),
                   ("density_from_score", "all cells per mm², implied by the score columns (mast per mm² / mast % of all)"),
                   ("imm_pct_from_score", "immune cells, % of all cells, implied by the score columns (mast % all / mast % immune)")):
        m0, m1 = med(x, c, 0), med(x, c, 1)
        n0, n1 = int(x[c][x.esc_2y == 0].notna().sum()), int(x[c][x.esc_2y == 1].notna().sum())
        A = auc(x[c].to_numpy(float), x.esc_2y.to_numpy(float))
        rows.append((lab, m0, m1))
        note(f"  {lab}: median MTE no {m0:.3g} (n {n0}) vs MTE yes {m1:.3g} (n {n1}); AUC {A:.2f}")
    d0, d1 = med(x, "density_all", 0), med(x, "density_all", 1)
    i0, i1 = med(x, "imm_pct", 0), med(x, "imm_pct", 1)
    note("  reading: mast % of all cells = mast per mm² / all cells per mm²; mast % of immune = mast % of all / immune "
         f"fraction. All-cell density is {'lower' if d1 < d0 else 'higher'} in MTE yes ({d0:.0f} vs {d1:.0f} per mm²) "
         f"and the immune fraction is {'lower' if i1 < i0 else 'higher'} ({i0:.1f}% vs {i1:.1f}%).")
    return x


def map_rows(sel, d, nancy_of, zoom):
    rows = []
    dd = d.set_index("core_id")
    for _, r in sel.iterrows():
        q = dd.loc[r.core_id]
        st = "on steroids" if r.On_steroids == 1 else "steroid-free"
        em = int(r.Endo_Mayo) if pd.notna(r.Endo_Mayo) else "NA"
        nn = nancy_of.get(r.core_id, np.nan)
        nn = f"{nn:.0f}" if pd.notna(nn) else "NA"
        lab = " · ".join([G_NAME[r.esc_2y], f"eMayo {em}", f"Nancy (TMA) {nn}", st,
                          f"spatial score {signed(r.score_z)}"]) + f"   ({r.core_id})"
        ann = {"Tuft": f"{q.XEN_comp_Tuft_pct_bt:.2f}% of all cells", "Mast_cell": f"{q.XEN_Mast_per_mm2_bt:.0f} per mm²",
               "mono_mac": f"{q.XEN_Inflam_mono_mac_per_mm2_bt:.0f} per mm²"}
        rows.append({"core_id": r.core_id, "colour": G_COL[r.esc_2y], "label": lab, "ann": ann,
                     "zoom": (zoom or {}).get(r.core_id)})
    return rows


def map_cols(zoom):
    mc = MAST[0]
    cols = [{"kind": "celltype", "key": "celltype", "title": "Called cell types"},
            {"kind": "label", "key": "Tuft", "title": "Tuft cells", "colour": TUFT_COL},
            {"kind": "label", "key": "Mast_cell", "title": "Mast cells", "colour": mc},
            {"kind": "multi", "key": "mono_mac", "title": "Inflamm. monocytes /\nmacrophages",
             "hl": [("Monocytes / macrophages", "label", MONO_LABELS, MONO_COL)]}]
    if zoom:
        cols.append({"kind": "zoom", "key": "zoom", "title": "Zoom (300 µm)",
                     "hl": [("Tuft cells", "label", ["Tuft"], TUFT_COL), ("Mast cells", "label", ["Mast_cell"], mc),
                            ("Mono / macrophages", "label", MONO_LABELS, MONO_COL)]})
    return cols


MYELOID = ["Mast_cell", "Monocyte", "Macrophage", "IFN_response_macrophage", "mregDC", "pDC", "Eosinophil", "Neutrophil"]
LYMPHOID = ["B_cell", "CD4_T", "CD8_T", "Naive_central_memory_T", "Plasma_cell", "Tfh", "Treg", "Proliferating (Immune)"]


def definition_check(ctx, d, a):
    """Which count in the core's cells does each score column match? Spearman rho and the median relative difference
    between the score value and the count, over the 28 (one core each). Picks the labels of the mono / mac map."""
    from itertools import combinations
    from scipy.stats import spearmanr
    note("== do the score columns match counts in the core's cells? (the 28, one core each)")
    c = ctx.cells[ctx.cells.core_id.isin(d.core_id)]
    if "compartment" in c:
        ck = c.compartment.map({"Epithelium": "epi", "Immune": "imm", "Stroma": "str"}).fillna("other")
    else:
        ck = c.label.map(f3.lineage).map({"epithelial": "epi", "immune": "imm", "stromal": "str"}).fillna("other")
    idx = d.core_id.to_numpy()
    lab = pd.crosstab(c.core_id, c.label).reindex(idx).fillna(0)
    nc = pd.crosstab(c.core_id, ck).reindex(idx).fillna(0)
    ar = ctx.qc.set_index("core_id").area_mm2.reindex(idx).to_numpy(float)
    imm_labels = sorted(set(c.label[ck == "imm"]))

    def L(labels):
        return lab[[l for l in labels if l in lab.columns]].sum(axis=1).to_numpy(float)

    def comp(k):
        return nc[k].to_numpy(float) if k in nc else np.zeros(len(idx))
    n_all = lab.sum(axis=1).to_numpy(float)
    den = {"all cells": n_all, "immune cells": comp("imm"), "epithelial cells": comp("epi"),
           "stromal cells": comp("str"), "non-epithelial cells": n_all - comp("epi"),
           "myeloid cells (" + ", ".join(MYELOID) + ")": L(MYELOID),
           "immune cells without lymphocytes / plasma cells": comp("imm") - L(LYMPHOID)}
    with np.errstate(divide="ignore", invalid="ignore"):
        cand = {"XEN_comp_Tuft_pct": {f"Tuft, % of {k}": (["Tuft"], 100 * L(["Tuft"]) / den[k])
                                      for k in ("all cells", "epithelial cells")},
                "XEN_Mast_per_mm2": {"Mast_cell per mm² of core": (["Mast_cell"], L(["Mast_cell"]) / ar)}}
        mp = {f"Mast_cell, % of {k}": (["Mast_cell"], 100 * L(["Mast_cell"]) / v) for k, v in den.items()}
        cand["XEN_Mast_pct_immune"] = mp
        cand["XEN_comp_Mast_cell_pct"] = mp
        mono = {}
        for k in (1, 2, 3):
            for sub in combinations(["Monocyte", "Macrophage", "IFN_response_macrophage"], k):
                mono[" + ".join(sub) + " per mm²"] = (list(sub), L(sub) / ar)
        for l in imm_labels:
            if l not in ("Monocyte", "Macrophage", "IFN_response_macrophage"):
                mono[l + " per mm²"] = ([l], L([l]) / ar)
        cand["XEN_Inflam_mono_mac_per_mm2"] = mono
    rows, best = [], {}
    for col, cs in cand.items():
        sv = d[col + "_bt"].to_numpy(float)
        for nm, (labels, v) in cs.items():
            ok = np.isfinite(sv) & np.isfinite(v)
            if ok.sum() < 5:
                continue
            rho = spearmanr(sv[ok], v[ok]).correlation if np.ptp(v[ok]) > 0 and np.ptp(sv[ok]) > 0 else np.nan
            mean_ = (np.abs(sv[ok]) + np.abs(v[ok])) / 2
            rel = np.median(np.where(mean_ > 0, np.abs(sv[ok] - v[ok]) / np.where(mean_ > 0, mean_, 1), 0))
            pos = ok & (v > 0)
            ratio = np.median(sv[pos] / v[pos]) if pos.sum() else np.nan
            rows.append({"score_column": col, "count_in_core": nm, "n": int(ok.sum()), "spearman_rho": rho,
                         "median_relative_difference": rel, "median_ratio_score_to_count": ratio,
                         "median_count_MTE_no": np.nanmedian(v[d.esc_2y.to_numpy() == 0]),
                         "median_count_MTE_yes": np.nanmedian(v[d.esc_2y.to_numpy() == 1]),
                         "auc_count": auc(v, d.esc_2y.to_numpy(float)), "_labels": labels})
    t = pd.DataFrame(rows)
    t["matches"] = (t.spearman_rho >= 0.9) & (t.median_relative_difference <= 0.25)
    for col, g in t.groupby("score_column", sort=False):
        g = g.sort_values(["matches", "spearman_rho", "median_relative_difference"], ascending=[False, False, True])
        b = g.iloc[0]
        best[col] = b
        note(f"  {col}: closest = {b.count_in_core} (rho {b.spearman_rho:.2f}, median relative difference "
             f"{100 * b.median_relative_difference:.0f}%, score / count {b.median_ratio_score_to_count:.2f})"
             + ("" if b.matches else " -- NO count in the core's cells matches this column"))
        for _, r in g.iloc[1:3].iterrows():
            note(f"      next: {r.count_in_core} (rho {r.spearman_rho:.2f}, rel. diff. {100 * r.median_relative_difference:.0f}%)")
    t.drop(columns="_labels").to_csv(os.path.join(ctx.out, "fig_v4_definition_check.csv"), index=False,
                                     float_format="%.6g")
    # labels of the mono / mac map column
    b = best.get("XEN_Inflam_mono_mac_per_mm2")
    if a.monomac_labels != "auto":
        MONO_LABELS[:] = [x.strip() for x in a.monomac_labels.split(",") if x.strip()]
        note(f"  mono / mac map: labels from --monomac-labels: {', '.join(MONO_LABELS)}")
    elif b is not None and b.matches:
        MONO_LABELS[:] = list(b._labels)
        note(f"  mono / mac map: the score column matches {' + '.join(MONO_LABELS)} -> these labels are highlighted")
    else:
        flag("XEN_Inflam_mono_mac_per_mm2 matches no label set in the core's cells; the map highlights "
             f"{' + '.join(MONO_LABELS)} (Brief 3 mono_mac), so the map does not show what the score counts")
    for col in ("XEN_Mast_pct_immune", "XEN_comp_Mast_cell_pct", "XEN_comp_Tuft_pct"):
        if col in best and not best[col].matches:
            flag(f"{col} matches no count in the core's cells (closest: {best[col].count_in_core})")
    ctx.mono_counted = dict(zip(idx, L(MONO_LABELS) / ar))
    return t


def figure_maps(a, ctx, d, cf):
    note("== Figure 3M (figK_core_maps_v4)")
    nancy_of = dict(zip(ctx.ab.core_id, ctx.ab.nancy_tma))
    sel, _ = b2.pick_k_cores(a, ctx, "main")
    for _, r in sel.iterrows():
        if not (r.Endo_Mayo == 0 and r.On_steroids == 0):
            flag(f"K core {r.core_id}: eMayo {r.Endo_Mayo}, on steroids {r.On_steroids} -- the brief says both "
                 "cores are eMayo 0 and steroid-free")
    zoom = None if a.no_zoom else b3.zoom_windows(ctx.cells, sel.core_id, a.zoom_um)
    n0, n1 = int((d.esc_2y == 0).sum()), int((d.esc_2y == 1).sum())
    t0, t1 = med(d, "XEN_comp_Tuft_pct_bt", 0), med(d, "XEN_comp_Tuft_pct_bt", 1)
    m0, m1 = med(d, "XEN_Mast_per_mm2_bt", 0), med(d, "XEN_Mast_per_mm2_bt", 1)
    i0, i1 = med(d, "XEN_Inflam_mono_mac_per_mm2_bt", 0), med(d, "XEN_Inflam_mono_mac_per_mm2_bt", 1)
    foot = (f"Group medians, 28 biopsies (MTE no n = {n0} vs MTE yes n = {n1}): tuft cells {t0:.2f}% vs {t1:.2f}% of all "
            f"cells; mast cells {m0:.0f} vs {m1:.0f} per mm²;\ninflammatory monocytes / macrophages {i0:.0f} vs {i1:.0f} per mm² "
            f"(score columns; maps: {', '.join(MONO_LABELS)}).")
    note("  legend line: " + foot)
    dd = d.set_index("core_id")
    c2 = cf.set_index("core_id")
    for cid in dict.fromkeys(list(sel.core_id) + [c.strip() for c in a.supp_cores.split(",") if c.strip()]):
        if cid in dd.index and cid in c2.index:
            note(f"  {cid}: score columns tuft {dd.loc[cid, 'XEN_comp_Tuft_pct_bt']:.2f}% of all cells, mast "
                 f"{dd.loc[cid, 'XEN_Mast_per_mm2_bt']:.0f} per mm², mono / mac {dd.loc[cid, 'XEN_Inflam_mono_mac_per_mm2_bt']:.0f} "
                 f"per mm²; counted in the core's cells: tuft {c2.loc[cid, 'tuft_pct_all']:.2f}%, mast "
                 f"{c2.loc[cid, 'mast_per_mm2']:.0f} per mm², mono / mac ({' + '.join(MONO_LABELS)}) "
                 f"{ctx.mono_counted.get(cid, np.nan):.0f} per mm²")
    hdr = "Spatial transcriptomics, whole core per biopsy (same scale); highlighted cells drawn on top"
    rows = map_rows(sel, d, nancy_of, zoom)
    hl = map_cols(True)[-1]["hl"]
    for i, r in enumerate(rows):          # zoom: tuft + mast cells in the top core, monocytes / macrophages below
        r["zoom_hl"] = hl[:2] if i == 0 else hl[2:]
        r["ann"]["zoom"] = "tuft + mast cells" if i == 0 else "monocytes / macrophages"
    note("  zoom: " + "; ".join(f"{r['core_id']} {r['ann']['zoom']}" for r in rows))
    if zoom:
        for r in rows:
            if r.get("zoom") is None:
                continue
            zx, zy = r["zoom"]
            cz = ctx.cells[(ctx.cells.core_id == r["core_id"]) & ctx.cells.x.between(zx, zx + a.zoom_um)
                           & ctx.cells.y.between(zy, zy + a.zoom_um)]
            shown = {nm for nm, *_ in r["zoom_hl"]}
            parts = [f"{nm} {int(cz.label.isin(keys).sum())}" + ("" if nm in shown else " (not highlighted, drawn grey)")
                     for nm, _, keys, _ in hl]
            note(f"  cells in the {a.zoom_um:.0f} µm zoom window of {r['core_id']}: " + ", ".join(parts))
    b2.draw_grid(ctx.cells, rows, map_cols(not a.no_zoom), ctx.out, "figK_core_maps_v4",
                 header=hdr, footer=foot, pw=1.6, label_w=0.05, row_titles=True)
    supp_sel, _ = b2.pick_k_cores(a, ctx, "supp")
    supp_sel = supp_sel.sort_values("esc_2y", kind="stable")
    b2.draw_grid(ctx.cells, map_rows(supp_sel, d, nancy_of, None), map_cols(False), ctx.out, "figK_core_maps_v4_supp",
                 header=hdr, footer=foot, pw=1.45, label_w=0.05, row_titles=True)


def main(argv=None):
    a = parse_args(argv)
    MAST[0] = a.mast_colour
    import inspect
    if "zoom_hl" not in inspect.getsource(b2.map_block):
        stop(f"{os.path.join(HERE, '06b_uc_fig3_brief2.py')} is an old version (no per-row zoom highlights): copy the "
             "current 06b next to this script (check with md5sum), otherwise both zooms show all three cell types")
    os.makedirs(a.out_dir, exist_ok=True)
    add_fonts(a.font_path)
    ctx = b2.load_all(a)
    if len(ctx.have) != 28 or int(ctx.have.esc_2y.sum()) != 8:
        flag(f"the analysis set has {len(ctx.have)} biopsies ({int(ctx.have.esc_2y.sum())} MTE), not 28 (8)")
    sa = find_single_auc(a)
    d = data28(ctx, a.biopsy_features)
    cf = b3.feature_table(ctx.cells, ctx.qc[ctx.qc.core_id.isin(d.core_id)][["core_id", "area_mm2"]])
    cf = cf.merge(ctx.qc[["core_id", "area_mm2"]].rename(columns={"area_mm2": "core_area_mm2"}), on="core_id", how="left")
    figure_J(d, sa, ctx.out, a.seed)
    definition_check(ctx, d, a)
    figure_maps(a, ctx, d, cf)
    x = figure_mast(d, sa, cf, ctx.out, a.seed)
    keep = ["core_id", "MolRem", "esc_2y", "On_steroids", "Endo_Mayo"] + \
           [c + "_bt" for c, *_ in J_FEATS] + ["XEN_Mast_pct_immune_bt", "XEN_comp_Mast_cell_pct_bt",
                                               "density_all", "imm_pct"]
    v = x[[c for c in keep if c in x.columns]].copy()
    v["MolRem"] = v.MolRem.map(b2.molnum)
    ren = {c + "_bt": (c + "_expm1" if lg else c) for c, _, _, lg, *_ in J_FEATS + MAST_FEATS}
    ren.update({"density_all": "all_cells_per_mm2", "imm_pct": "immune_pct_of_cells"})
    v = v.rename(columns=ren)
    v.to_csv(os.path.join(ctx.out, "fig_v4_values.csv"), index=False, float_format="%.6g")
    note("== differences from the values expected in Brief 4")
    note("none" if not DIFFS else f"{len(DIFFS)}: " + " | ".join(DIFFS))
    b2.write_notes(ctx.out, "fig_v4_notes.txt")


if __name__ == "__main__":
    main()
