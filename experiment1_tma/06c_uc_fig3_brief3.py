#!/usr/bin/env python
"""06c_uc_fig3_brief3.py -- UC biopsy spatial transcriptomics, Brief 3: Figure 3 row 3 built around the
epithelium (panels I, J, K v3), the supplementary figure on the epithelial renewal compartment, and the
Brief 2 outputs again with the fixes of Brief 3 section 1.

One command makes everything (it runs the Brief 2 steps of 06b_uc_fig3_brief2.py first, with the fixes):

    python 06c_uc_fig3_brief3.py --export-dir <project>/data/export/06uc_fig3 \\
        --cdc-scores 10f_CDCgroup_locked_scores_Xenium.csv \\
        --biopsy-features spatial_features_per_biopsy.csv \\
        --core-features <project>/tables/05uc_core_features.csv \\
        --clinical UCbiopsy_Spatial_Metadata_Endpoint.csv \\
        --markers-csv fig3_row3/niche_markers_N1-N8.csv --out-dir <project>/figures/fig3_v3

Definitions of Briefs 1 and 2 are unchanged: the 28 CDC + CDC-like biopsies (8 MTE), core QC, one core per
biopsy (the QC core with most cells), statistics per core / biopsy, never per cell.

OUTPUT (out-dir)
  Main:   fig3I_single_vs_signature, fig3J_epithelium_by_MTE, figK_core_maps_v3, figK_core_maps_v3_supp,
          figK_core_maps_v2_alt (.png/.pdf); fig3IJ_feature_stats.csv
  Supp:   suppEpithelium_renewal.png (A-E) + suppEpithelium_renewal_F.png (F), suppEpithelium_renewal.pdf (2 pages);
          suppEpi_activity.csv, suppEpi_MTE_allbiopsies.csv, suppEpi_steroid_effect.csv, suppEpi_denominator_AUC.csv,
          epithelial_crypt_genes_by_MTE.csv (no figure)
  Fixes:  niche_outcome_*, feature_outcome_*, single_feature_vs_signature_AUC, single_feature_AUC.csv,
          suppN3_inflamed_vs_noninflamed, suppN3_candidate_cores.csv
  Notes:  fig_v3_notes.txt

Patient_ID is used only to cluster standard errors and is never written. No CDC score is computed from the
spatial panel and the genes of the CDC signature are never listed or marked.
"""

import importlib.util
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("brief2", os.path.join(HERE, "06b_uc_fig3_brief2.py"))
b2 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(b2)
f3 = b2.f3
note, stop, bh, fmt_p, signed = f3.note, f3.stop, f3.bh, f3.fmt_p, f3.signed
save, clean_axes, auc, auc_perm, spearman = b2.save, b2.clean_axes, b2.auc, b2.auc_perm, b2.spearman
G_COL, G_NAME = f3.G_COL, f3.G_NAME
GROUP_LEVELS = b2.GROUP_LEVELS

# ---------------------------------------------------------------- Brief 3 section 2: feature definitions
FEATS = [  # id, name, labels, compartment of the "% of compartment" version
    ("tuft", "Tuft cells", ["Tuft"], "epi"),
    ("stem", "Stem cells", ["Stem"], "epi"),
    ("ta", "Transit-amplifying cells", ["Transit_amplifying"], "epi"),
    ("pcm", "Paneth cell metaplasia", ["Paneth_cell_metaplasia"], "epi"),
    ("colo_early", "Early colonocytes", ["Colonocyte_early"], "epi"),
    ("mono_mac", "Inflammatory monocytes / macrophages", ["Monocyte", "Macrophage", "IFN_response_macrophage"], "imm"),
    ("mast", "Mast cells", ["Mast_cell"], "imm"),
]
FNAME = {f: n for f, n, _, _ in FEATS}
FNAME.update({"N8": "Niche N8", "N1": "Niche N1"})
COMP_NAME = {"epi": "% of epithelium", "imm": "% of immune cells"}
VERSIONS = [("pct_all", "% of all cells"), ("pct_comp", "% of compartment"), ("per_mm2", "per mm²")]
# primary version (main figure): % of epithelium / % of immune cells / % of all cells for the niches
PRIMARY = [("tuft", "tuft_pct_comp"), ("stem", "stem_pct_comp"), ("ta", "ta_pct_comp"), ("pcm", "pcm_pct_comp"),
           ("colo_early", "colo_early_pct_comp"), ("mono_mac", "mono_mac_pct_comp"), ("N1", "N1_pct_all"),
           ("N8", "N8_pct_all")]
EPI4 = ["tuft", "stem", "ta", "pcm"]
SEC2 = ["tuft", "stem", "ta", "pcm", "colo_early", "mono_mac", "N8"]   # forest plots C / D
COL = {"tuft": "#6A3D8A", "stem": "#B03060", "ta": "#bc6ead", "pcm": "#27408b", "N8": "#7A4FB0"}
CRYPT_GENES = ["LGR5", "ASCL2", "OLFM4", "SOX9", "RNF43", "ATOH1", "SPDEF", "CLCA1", "ITLN1", "RETNLB", "MKI67"]
N_BOOT = [2000]
EST_STYLE = {"unadjusted": ("o", "#222222"), "adj. eMayo": ("s", "#6b6b6b"),
             "adj. eMayo + steroids": ("^", "#a0a0a0")}


def parse_args(argv=None):
    p = b2.make_parser(__doc__)
    p.set_defaults(out_dir="fig3_v3")
    p.add_argument("--supp-cores", default="A_4m,A_3b,A_3k,A_4c",
                   help="cores of K supp / supp F (MTE no, MTE no, MTE yes, MTE yes)")
    p.add_argument("--n-boot", type=int, default=2000, help="bootstrap resamples for the AUC CI (stratified by MTE)")
    p.add_argument("--no-zoom", action="store_true", help="panel K without the 300 µm zoom column")
    p.add_argument("--zoom-um", type=float, default=300)
    return p.parse_args(argv)


def pname(col):
    """'tuft_pct_comp' -> 'Tuft cells (% of epithelium)'."""
    for f, n, _, comp in FEATS:
        if col.startswith(f + "_"):
            v = col[len(f) + 1:]
            return f"{n} ({COMP_NAME[comp] if v == 'pct_comp' else dict(VERSIONS)[v]})"
    if col.endswith("_pct_all") and col[:2] in ("N1", "N8"):
        return f"{FNAME[col[:2]]} (% of cells)"
    return col


def feature_table(cells, cores):
    """Brief 3 section 2, per core: % of all cells, % of compartment, per mm2 for each feature."""
    c = cells[cells.core_id.isin(cores.core_id)]
    if "compartment" in c:
        comp = c.compartment.map({"Epithelium": "epi", "Immune": "imm", "Stroma": "str"}).fillna("other")
    else:
        comp = c.label.map(f3.lineage).map({"epithelial": "epi", "immune": "imm", "stromal": "str"}).fillna("other")
    n_all = c.groupby("core_id").size()
    n_comp = pd.crosstab(c.core_id, comp)
    lab = pd.crosstab(c.core_id, c.label)
    t = pd.DataFrame({"core_id": n_all.index, "n_all": n_all.to_numpy()}).set_index("core_id")
    for k in ("epi", "imm", "str"):
        t["n_" + k] = n_comp[k].reindex(t.index).fillna(0) if k in n_comp else 0
    area = cores.set_index("core_id").area_mm2.reindex(t.index)
    present = set(c.label.unique())
    for f, n, labs, cp in FEATS:
        have = [l for l in labs if l in present]
        miss = [l for l in labs if l not in present]
        if miss:
            note(f"!! {n}: label(s) {', '.join(miss)} not in the object" +
                 (" -> feature left empty" if not have else f" -> counted from {', '.join(have)} only"))
        if not have:
            for v, _ in VERSIONS:
                t[f"{f}_{v}"] = np.nan
            continue
        k = lab[have].sum(axis=1).reindex(t.index).fillna(0)
        t[f"{f}_n"] = k
        t[f"{f}_pct_all"] = 100 * k / t.n_all
        t[f"{f}_pct_comp"] = np.where(t["n_" + cp] > 0, 100 * k / t["n_" + cp].replace(0, np.nan), np.nan)
        t[f"{f}_per_mm2"] = np.where(area > 0, k / area, np.nan)
    for nn in ("N1", "N8"):
        t[f"{nn}_pct_all_v3"] = 100 * (c.niche == nn).groupby(c.core_id).mean().reindex(t.index)
    return t.reset_index()


# ---------------------------------------------------------------- statistics
def auc_boot_ci(x, y, n_boot, rng, direction_free_of=None):
    """Percentile CI of the AUC, cases resampled within MTE yes and within MTE no. With direction_free_of
    (the observed AUC), the CI is for max(AUC, 1 - AUC) in the observed direction."""
    from scipy.stats import rankdata
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[ok], y[ok].astype(int)
    i1, i0 = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    if not len(i1) or not len(i0) or np.ptp(x) == 0:
        return np.nan, np.nan
    n1, n0 = len(i1), len(i0)
    res = np.empty(n_boot)
    for b in range(n_boot):
        xb = np.r_[x[rng.choice(i1, n1)], x[rng.choice(i0, n0)]]
        r = rankdata(xb)
        res[b] = (r[:n1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    if direction_free_of is not None and direction_free_of < 0.5:
        res = 1 - res
    return float(np.percentile(res, 2.5)), float(np.percentile(res, 97.5))


def ols_cluster(y, X, groups):
    """OLS with cluster-robust SE (CR1, same small-sample factor as the logistic models)."""
    n, k = X.shape
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    e = y - X @ b
    bread = np.linalg.inv(X.T @ X)
    U = X * e[:, None]
    g = pd.factorize(groups)[0]
    G = g.max() + 1
    Ug = np.zeros((G, k))
    np.add.at(Ug, g, U)
    c = G / (G - 1) * (n - 1) / (n - k) if G > 1 and n > k else 1.0
    V = c * bread @ (Ug.T @ Ug) @ bread
    return b, np.sqrt(np.clip(np.diag(V), 0, None))


def logit_or(df, f, y, adj):
    """OR per SD of log1p(feature) (z-scored), clustered SE by patient."""
    from scipy.stats import norm
    sub = df.dropna(subset=[f, y, "cluster"] + adj)
    z = b2.zlog(f, sub[f].to_numpy(float))
    ev = int(sub[y].sum())
    if np.isnan(z).all() or ev < 2 or ev == len(sub):
        return dict(OR=np.nan, lo=np.nan, hi=np.nan, p=np.nan, n=len(sub), events=ev, converged=False)
    X = np.column_stack([np.ones(len(sub)), z] + [sub[c].to_numpy(float) for c in adj])
    bta, se, ok = b2.logit_cluster(sub[y].to_numpy(float), X, sub.cluster.to_numpy())
    if not ok or not se[1] > 0:
        return dict(OR=np.nan, lo=np.nan, hi=np.nan, p=np.nan, n=len(sub), events=ev, converged=False)
    return dict(OR=np.exp(bta[1]), lo=np.exp(bta[1] - 1.96 * se[1]), hi=np.exp(bta[1] + 1.96 * se[1]),
                p=2 * norm.sf(abs(bta[1] / se[1])), n=len(sub), events=ev, converged=True)


# ---------------------------------------------------------------- panels I + J statistics
def feature_stats(d28, n_perm, n_boot, seed, single):
    """All features x versions in the 28: medians, AUC (+ bootstrap CI), permutation p, BH q over the family =
    the single-feature table of 06b + these features."""
    rng = np.random.default_rng(seed + 7)
    y = d28.esc_2y.to_numpy(float)
    cols = [f"{f}_{v}" for f, *_ in FEATS for v, _ in VERSIONS] + ["N1_pct_all", "N8_pct_all"]
    rows = []
    for c in cols:
        if c not in d28 or d28[c].isna().all():
            continue
        A, p, n, ev = auc_perm(d28[c], y, n_perm, rng)
        lo, hi = auc_boot_ci(d28[c], y, n_boot, rng, direction_free_of=A)
        f = c[:2] if c in ("N1_pct_all", "N8_pct_all") else c.rsplit("_", 2)[0] if c.endswith(("_pct_all", "_pct_comp")) else c[:-len("_per_mm2")]
        v = "pct_all" if c.endswith("_pct_all") else "pct_comp" if c.endswith("_pct_comp") else "per_mm2"
        comp = next((cp for ff, _, _, cp in FEATS if ff == f), None)
        rows.append({"feature": FNAME.get(f, f), "feature_id": f, "version": COMP_NAME[comp] if v == "pct_comp" else dict(VERSIONS)[v],
                     "column": c, "median_MTE_no": d28[c][y == 0].median(), "median_MTE_yes": d28[c][y == 1].median(),
                     "n_MTE_no": int(((y == 0) & d28[c].notna()).sum()), "n_MTE_yes": int(((y == 1) & d28[c].notna()).sum()),
                     "auc": A, "auc_direction_free": max(A, 1 - A) if pd.notna(A) else np.nan, "ci_low": lo, "ci_high": hi,
                     "direction": ("higher in MTE yes" if A > 0.5 else "lower in MTE yes") if pd.notna(A) and A != 0.5 else "",
                     "perm_p": p, "primary": c in dict(PRIMARY).values()})
    t = pd.DataFrame(rows)
    # BH family: 06b's single-feature table (without the signature) + these columns; the same quantity counted once
    alias = {"tuft_pct_epithelium": "tuft_pct_comp", "mast_per_mm2": "mast_per_mm2"}
    fam = {alias.get(r.feature_column, r.feature_column): r.perm_p for _, r in single.iloc[1:].iterrows()}
    n_old = len(fam)
    fam.update(dict(zip(t.column, t.perm_p)))
    keys = list(fam)
    q = dict(zip(keys, bh(np.array([fam[k] for k in keys], float))))
    t["q_bh_family"] = t.column.map(q)
    t["family_size"] = len(keys)
    n_q = int(np.sum(np.array(list(q.values()), float) < 0.05))
    note(f"panel I / J statistics: {len(t)} feature versions in the 28; BH family = {len(keys)} features "
         f"({n_old} of the single-feature table + {len(keys) - n_old} new versions); {n_q} with BH q < 0.05 "
         "(brief: 'none significant after correction for 91 features')")
    return t, len(keys), n_q


def panel_I(t, A_sig, p_sig, fam_n, fam_sig, n28, ev28, out):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    d = t.set_index("column").loc[[c for _, c in PRIMARY if c in set(t.column)]].reset_index()
    d = d.sort_values("auc_direction_free", ascending=True).reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(9 / 2.54, 8 / 2.54))
    yy = np.arange(len(d))
    col = np.where(d.auc > 0.5, G_COL[1], G_COL[0])
    ax.hlines(yy, d.ci_low, d.ci_high, color=col, lw=1.1, zorder=2)
    ax.scatter(d.auc_direction_free, yy, s=22, c=col, lw=0, zorder=3)
    sig = max(A_sig, 1 - A_sig)
    ax.axvline(sig, color="#333", ls="--", lw=0.8)
    ax.text(sig, 1.01, f"locked signature\nAUC {sig:.2f}, perm {fmt_p(p_sig)}", transform=ax.get_xaxis_transform(),
            ha="center", va="bottom", fontsize=5.8, color="#333")
    ax.axvline(0.5, color="#BBB", lw=0.6)
    ax.set_yticks(yy)
    short = {"tuft": "Tuft cells", "stem": "Stem cells", "ta": "Transit-amplifying", "pcm": "Paneth cell metaplasia",
             "colo_early": "Early colonocytes", "mono_mac": "Inflamm. mono / macrophages", "N1": "Niche N1",
             "N8": "Niche N8"}
    unit = {"epi": "% epi.", "imm": "% imm."}
    labs = []
    for c, f in zip(d.column, d.feature_id):
        cp = next((x for ff, _, _, x in FEATS if ff == f), None)
        labs.append(f"{short.get(f, f)} ({unit[cp] if cp else '% cells'})")
    ax.set_yticklabels(labs, fontsize=5.8)
    ax.set_ylim(-0.6, len(d) + 0.6)
    ax.set_xlim(min(0.3, float(np.nanmin(d.ci_low)) - 0.02) if d.ci_low.notna().any() else 0.3, 1.01)
    ax.set_xlabel("AUC for MTE (direction-free, 95% bootstrap CI)", fontsize=6.5)
    ax.tick_params(axis="x", labelsize=6)
    clean_axes(ax)
    ax.legend(handles=[Line2D([], [], marker="o", ls="-", lw=1, color=G_COL[0], mec="none", ms=4, label="lower in MTE yes"),
                       Line2D([], [], marker="o", ls="-", lw=1, color=G_COL[1], mec="none", ms=4, label="higher in MTE yes")],
              loc="upper left", bbox_to_anchor=(0.0, 1.02), frameon=False, fontsize=5.8, handlelength=1.2)
    word = "none" if fam_sig == 0 else str(fam_sig)
    fig.text(0.02, 0.015, f"CDC + CDC-like biopsies, n = {n28} ({ev28} MTE). Single features: {word} significant after\n"
             f"correction for {fam_n} features (BH, permutation p). CI: {N_BOOT[0]:,} bootstrap resamples, stratified by MTE.",
             fontsize=5.6, color="#444", va="bottom")
    fig.subplots_adjust(left=0.47, right=0.96, top=0.86, bottom=0.22)
    fig.savefig(os.path.join(out, "fig3I_single_vs_signature.png"), dpi=400, facecolor="white")
    fig.savefig(os.path.join(out, "fig3I_single_vs_signature.pdf"), dpi=400, facecolor="white")
    plt.close(fig)


def panel_J(d28, t, out, seed):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    cols = [("tuft_pct_comp", "Tuft cells", "% of epithelium"), ("stem_pct_comp", "Stem cells", "% of epithelium"),
            ("ta_pct_comp", "Transit-amplifying", "% of epithelium"), ("pcm_pct_comp", "Paneth cell metaplasia", "% of epithelium"),
            ("N8_pct_all", "Niche N8", "% of cells")]
    cols = [c for c in cols if c[0] in d28 and d28[c[0]].notna().any()]
    rng = np.random.default_rng(seed + 3)
    fig, axs = plt.subplots(1, len(cols), figsize=(1.32 * len(cols) + 0.2, 2.35), squeeze=False)
    st = t.set_index("column")
    for ax, (c, nm, unit) in zip(axs[0], cols):
        data = [d28[c][d28.esc_2y == g].dropna() for g in (0, 1)]
        ax.boxplot([v.to_numpy() for v in data], positions=[0, 1], widths=0.55, showfliers=False, patch_artist=True,
                   medianprops=dict(color="black", lw=1), boxprops=dict(fc="#F4F4F4", ec="#888", lw=0.7),
                   whiskerprops=dict(lw=0.7, color="#888"), capprops=dict(lw=0.7, color="#888"))
        for g in (0, 1):
            sub = d28[(d28.esc_2y == g) & d28[c].notna()]
            xj = g + rng.uniform(-0.16, 0.16, len(sub))
            on = (sub.On_steroids == 1).to_numpy()
            ax.scatter(xj[on], sub[c][on], s=13, c=G_COL[g], lw=0.6, edgecolors=G_COL[g], zorder=3)
            ax.scatter(xj[~on], sub[c][~on], s=13, facecolors="white", edgecolors=G_COL[g], lw=0.8, zorder=3)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["MTE\nno", "MTE\nyes"], fontsize=6.5)
        for tl, g in zip(ax.get_xticklabels(), (0, 1)):
            tl.set_color(G_COL[g])
        ax.set_ylabel(unit, fontsize=6.5)
        ax.tick_params(axis="y", labelsize=6)
        ax.set_xlim(-0.6, 1.6)
        r = st.loc[c]
        dig = 1 if max(r.median_MTE_no, r.median_MTE_yes) >= 1 else 2
        ax.set_title(f"{nm}\n{r.median_MTE_no:.{dig}f} vs {r.median_MTE_yes:.{dig}f}\nAUC {r.auc_direction_free:.2f}, "
                     f"{fmt_p(r.perm_p)}", fontsize=6.5, loc="center")
        clean_axes(ax)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc="#555", mec="#555", ms=4, label="on steroids"),
                        Line2D([], [], marker="o", ls="", mfc="white", mec="#555", ms=4, label="steroid-free")],
               loc="lower right", bbox_to_anchor=(0.99, -0.06), ncol=2, frameon=False, fontsize=6)
    fig.text(0.01, -0.03, f"28 CDC + CDC-like biopsies, one core each. Titles: median MTE no vs yes; AUC direction-free; "
             "permutation p (descriptive).", fontsize=5.8, color="#444", va="top")
    fig.subplots_adjust(left=0.07, right=0.99, top=0.74, bottom=0.17, wspace=0.6)
    save(fig, out, "fig3J_epithelium_by_MTE")
    plt.close(fig)


# ---------------------------------------------------------------- panel K v3
def k_rows(sel, have, nancy_of, zoom=None, lines=False):
    rows = []
    h = have.set_index("core_id")
    for _, r in sel.iterrows():
        q = h.loc[r.core_id]
        st = "on steroids" if r.On_steroids == 1 else "steroid-free"
        em = int(r.Endo_Mayo) if pd.notna(r.Endo_Mayo) else "NA"
        nn = nancy_of.get(r.core_id, np.nan)
        nn = f"{nn:.0f}" if pd.notna(nn) else "NA"
        parts = [G_NAME[r.esc_2y], f"eMayo {em}", f"Nancy (TMA) {nn}", st, f"spatial score {signed(r.score_z)}"]
        lab = ("\n".join([parts[0], r.core_id] + parts[1:]) if lines else " · ".join(parts) + f"   ({r.core_id})")
        ann = {"Tuft": f"{q.tuft_pct_comp:.1f}% of epithelium",
               "stem_ta": f"stem {q.stem_pct_comp:.1f}%, TA {q.ta_pct_comp:.1f}%\nof epithelium",
               "Paneth_cell_metaplasia": f"{q.pcm_pct_comp:.1f}% of epithelium",
               "N8": f"{q.N8_pct_all:.1f}% of cells"}
        rows.append({"core_id": r.core_id, "colour": G_COL[r.esc_2y], "label": lab, "ann": ann,
                     "zoom": (zoom or {}).get(r.core_id)})
    return rows


def k_cols(zoom=True, n8=False, narrow=False):
    hl4 = [("Tuft", "label", ["Tuft"], COL["tuft"]), ("Stem", "label", ["Stem"], COL["stem"]),
           ("Transit-amplifying", "label", ["Transit_amplifying"], COL["ta"]),
           ("Paneth cell metaplasia", "label", ["Paneth_cell_metaplasia"], COL["pcm"])]
    cols = [{"kind": "celltype", "key": "celltype", "title": "Called cell types"},
            {"kind": "label", "key": "Tuft", "title": "Tuft cells", "colour": COL["tuft"]},
            {"kind": "multi", "key": "stem_ta", "title": "Stem /\ntransit-amplifying" if narrow else "Stem / transit-amplifying",
             "hl": [hl4[1], hl4[2]]},
            {"kind": "label", "key": "Paneth_cell_metaplasia", "title": "Paneth cell\nmetaplasia" if narrow else "Paneth cell metaplasia",
             "colour": COL["pcm"]}]
    if n8:
        cols.append({"kind": "niche", "key": "N8", "title": "Niche N8", "colour": b2.N8_COL})
    if zoom:
        cols.append({"kind": "zoom", "key": "zoom", "title": "Zoom (300 µm)", "hl": hl4})
    return cols


def zoom_windows(cells, ids, w):
    """The w x w µm window with the most epithelial cells, per core (same rule in every core)."""
    z = {}
    for cid in ids:
        c = cells[cells.core_id == cid]
        e = c[b2.is_epi(c)]
        if len(e) < 10:
            continue
        z[cid] = f3.best_window(e.x.to_numpy(), e.y.to_numpy(), w)
        n = int((e.x.between(z[cid][0], z[cid][0] + w) & e.y.between(z[cid][1], z[cid][1] + w)).sum())
        note(f"  zoom {cid}: {w:.0f} µm window with the most epithelial cells ({n})")
    return z


def k_footer(t, have):
    st = t.set_index("column")
    n0, n1 = int((have.esc_2y == 0).sum()), int((have.esc_2y == 1).sum())
    bits = []
    for c, nm in (("tuft_pct_comp", "tuft"), ("stem_pct_comp", "stem"), ("ta_pct_comp", "transit-amplifying"),
                  ("pcm_pct_comp", "Paneth cell metaplasia"), ("N8_pct_all", "N8 (% of cells)")):
        if c in st.index:
            r = st.loc[c]
            bits.append(f"{nm} {r.median_MTE_no:.1f} vs {r.median_MTE_yes:.1f} (AUC {r.auc_direction_free:.2f})")
    return (f"Group medians, 28 biopsies (MTE no n = {n0} vs MTE yes n = {n1}), % of epithelium:\n" + "; ".join(bits[:3]) +
            ";\n" + "; ".join(bits[3:]) + ". AUC direction-free.")


# ---------------------------------------------------------------- supplementary figure
def box_by(ax, groups, labels, colour, rng, title, ylab=None):
    ax.boxplot(groups, positions=range(len(groups)), widths=0.55, showfliers=False, patch_artist=True,
               medianprops=dict(color="black", lw=1), boxprops=dict(fc="#EEEEEE", ec="#777", lw=0.7),
               whiskerprops=dict(lw=0.7, color="#777"), capprops=dict(lw=0.7, color="#777"))
    for i, v in enumerate(groups):
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=7, c=colour, lw=0, alpha=0.8, zorder=3)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(labels, fontsize=5.8)
    ax.tick_params(axis="y", labelsize=6)
    if ylab:
        ax.set_ylabel(ylab, fontsize=6.5)
    ax.set_title(title, fontsize=6.5)
    clean_axes(ax)


def activity_stats(ab):
    from scipy.stats import kruskal
    rows = []
    for f in EPI4:
        c = f"{f}_pct_comp"
        d = ab[ab[c].notna()]
        rho, p, n = spearman(d.nancy_tma, d[c])
        r = {"feature": FNAME[f], "column": c, "spearman_rho_nancy": rho, "spearman_p": p, "n_cores_nancy": n}
        for k in range(5):
            v = d[c][d.nancy_tma == k]
            r[f"n_nancy{k}"], r[f"median_nancy{k}"] = len(v), v.median()
        gs = [d[c][d.Group == g].to_numpy() for g in GROUP_LEVELS]
        try:
            r["kruskal_p_group"] = kruskal(*[g for g in gs if len(g)]).pvalue
        except ValueError:
            r["kruskal_p_group"] = np.nan
        for g, v in zip(GROUP_LEVELS, gs):
            r[f"n_{g}"], r[f"median_{g}"] = len(v), np.median(v) if len(v) else np.nan
        rows.append(r)
    return pd.DataFrame(rows)


def supp_figure(ab, bb, d28, t, act, mte_all, ster, den, ster_tab, out, cells, rows_f, cols_f, seed):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.lines import Line2D
    rng = np.random.default_rng(seed + 11)
    FW = 7.2
    nC, nE = len(SEC2), den.feature_id.nunique()
    hC, hE = 0.27 * nC + 0.1, 0.24 * nE + 0.1
    pw_, ph_ = 1.38, 1.05
    # vertical plan, distances from the top (in)
    dA = 0.08; dA_ax = dA + 0.5
    dB = dA_ax + ph_ + 0.42; dB_ax = dB + 0.5
    dC = dB_ax + ph_ + 0.42; dC_ax = dC + 0.22
    dE = dC_ax + hC + 0.95; dE_ax = dE + 0.22
    H = dE_ax + hE + 0.62
    fig = plt.figure(figsize=(FW, H))
    top = lambda d: H - d                                     # noqa: E731
    ax_in = lambda x, d_top, w, h: b2.axes_in(fig, x, top(d_top) - h, w, h)   # noqa: E731
    head = lambda x, d, s: fig.text(x / FW, top(d) / H, s, fontsize=7.5, va="top")   # noqa: E731
    a_ = act.set_index("column")
    # ---- A: by Nancy (TMA), all QC cores
    head(0.05, dA, "A  Across activity: TMA Nancy index, all QC cores (Spearman)")
    for i, f in enumerate(EPI4):
        c = f"{f}_pct_comp"
        ax = ax_in(0.55 + i * 1.7, dA_ax, pw_, ph_)
        d = ab[ab[c].notna() & ab.nancy_tma.notna()]
        r = a_.loc[c]
        box_by(ax, [d[c][d.nancy_tma == k].to_numpy() for k in range(5)],
               [f"{k}\n{int(r[f'n_nancy{k}'])}" for k in range(5)], COL[f], rng,
               f"{FNAME[f]}\nρ = {signed(r.spearman_rho_nancy)}, {fmt_p(r.spearman_p)}", "% of epithelium" if i == 0 else None)
    fig.text(0.05 / FW, top(dA_ax + ph_ + 0.04) / H, "Nancy\nn", fontsize=5.8, va="top", ha="left", color="#555")
    # ---- B: by CDC group
    head(0.05, dB, "B  Across CDC groups, all QC cores (Kruskal–Wallis)")
    for i, f in enumerate(EPI4):
        c = f"{f}_pct_comp"
        ax = ax_in(0.55 + i * 1.7, dB_ax, pw_, ph_)
        d = ab[ab[c].notna() & ab.Group.notna()]
        r = a_.loc[c]
        box_by(ax, [d[c][d.Group == g].to_numpy() for g in GROUP_LEVELS],
               [f"{g.replace('non-CDC-like', 'non-CDC-l.')}\n{int(r['n_' + g])}" for g in GROUP_LEVELS], COL[f], rng,
               f"{FNAME[f]}\n{fmt_p(r.kruskal_p_group)}", "% of epithelium" if i == 0 else None)
    # ---- C: OR per SD for MTE, all biopsies (3 estimates)
    head(0.05, dC, "C  Association with MTE, all biopsies (OR per SD)")
    ax = ax_in(1.85, dC_ax, 1.6, hC)
    for j, (est, (mk, colr)) in enumerate(EST_STYLE.items()):
        d = mte_all[mte_all.estimate == est].set_index("feature_id")
        for i, f in enumerate(SEC2):
            if f not in d.index or pd.isna(d.loc[f, "OR"]):
                continue
            yy = i + (j - 1) * 0.24
            ax.hlines(yy, d.loc[f, "ci_low"], d.loc[f, "ci_high"], color=colr, lw=0.9)
            ax.scatter(d.loc[f, "OR"], yy, marker=mk, s=14, c=colr, lw=0, zorder=3)
    ax.axvline(1, color="#BBB", lw=0.6)
    ax.set_xscale("log")
    ax.set_yticks(range(nC))
    ax.set_yticklabels([pname(dict(PRIMARY)[f]) for f in SEC2], fontsize=5.8)
    ax.set_ylim(nC - 0.5, -0.6)
    ax.set_xlabel("OR per SD of log1p(x) (95% CI)", fontsize=6.3)
    ax.tick_params(axis="x", labelsize=6)
    clean_axes(ax)
    fig.legend(handles=[Line2D([], [], marker=mk, ls="", mfc=c_, mec="none", ms=4, label=e) for e, (mk, c_) in EST_STYLE.items()],
               loc="upper left", bbox_to_anchor=(0.15 / FW, top(dC_ax + hC + 0.4) / H), ncol=3, frameon=False, fontsize=5.8,
               handletextpad=0.1, columnspacing=0.8, borderaxespad=0)
    r0 = mte_all[mte_all.estimate == "unadjusted"].iloc[0]
    fig.text(0.15 / FW, top(dC_ax + hC + 0.58) / H, f"n = {r0.n:.0f} biopsies, {r0.events:.0f} MTE (same biopsies in all three "
             "models); clustered SE by patient", fontsize=5.6, color="#444", va="top")
    # ---- D: steroid effect, all QC biopsies
    head(3.75, dC, "D  Do steroids explain it? (all QC biopsies)")
    ax = ax_in(5.35, dC_ax, 1.75, hC)
    s_ = ster.set_index("feature_id") if len(ster) else pd.DataFrame()
    for i, f in enumerate(SEC2):
        if f in s_.index and pd.notna(s_.loc[f, "pct_change"]):
            ax.hlines(i, s_.loc[f, "ci_low"], s_.loc[f, "ci_high"], color=COL.get(f, "#333"), lw=1)
            ax.scatter(s_.loc[f, "pct_change"], i, s=14, c=COL.get(f, "#333"), lw=0, zorder=3)
    ax.axvline(0, color="#BBB", lw=0.6)
    ax.set_yticks(range(nC))
    ax.set_yticklabels([FNAME[f] for f in SEC2], fontsize=5.8)
    ax.set_ylim(nC - 0.5, -0.6)
    ax.set_xlabel("steroids: % change in (1 + x), adj. TMA Nancy (95% CI)", fontsize=6.3)
    ax.tick_params(axis="x", labelsize=6)
    clean_axes(ax)
    if len(ster):
        fig.text(3.75 / FW, top(dC_ax + hC + 0.4) / H, f"n = {ster.n.max():.0f} biopsies ({ster.n_on_steroids.max():.0f} on "
                 "steroids); linear model of log1p(x)\non steroids + TMA Nancy, clustered SE by patient; x as in C",
                 fontsize=5.6, color="#444", va="top")
    # ---- E: denominator robustness (the 28)
    head(0.05, dE, "E  Robustness to the denominator (28 biopsies, AUC for MTE)")
    ax = ax_in(1.85, dE_ax, 1.6, hE)
    vmk = {"pct_all": ("o", "% of all cells"), "pct_comp": ("s", "% of compartment"), "per_mm2": ("^", "per mm²")}
    fids = list(dict.fromkeys(den.feature_id))
    for i, f in enumerate(fids):
        d = den[den.feature_id == f].set_index("version_id")
        v = d.auc.dropna()
        if len(v):
            ax.hlines(i, v.min(), v.max(), color="#999", lw=0.8)
        for vid, (mk, _) in vmk.items():
            if vid in d.index and pd.notna(d.loc[vid, "auc"]):
                ax.scatter(d.loc[vid, "auc"], i, marker=mk, s=16, c=COL.get(f, "#333"), lw=0, zorder=3)
    ax.axvline(0.5, color="#BBB", lw=0.6)
    ax.set_yticks(range(len(fids)))
    ax.set_yticklabels([FNAME[f] for f in fids], fontsize=5.8)
    ax.set_ylim(len(fids) - 0.5, -0.6)
    ax.set_xlim(0, 1)
    ax.set_xlabel("AUC (< 0.5 lower, > 0.5 higher in MTE yes)", fontsize=6.3)
    ax.tick_params(axis="x", labelsize=6)
    clean_axes(ax)
    fig.legend(handles=[Line2D([], [], marker=mk, ls="", mfc="#555", mec="none", ms=4, label=l) for mk, l in vmk.values()],
               loc="upper left", bbox_to_anchor=(0.15 / FW, top(dE_ax + hE + 0.4) / H), ncol=3, frameon=False, fontsize=5.8,
               handletextpad=0.1, columnspacing=0.8, borderaxespad=0)
    # ---- D (cont.): medians by steroid status within MTE no (the 28), descriptive
    tx = 3.75
    head(tx, dE, "D (cont.)  MTE no, 28 biopsies: medians by steroid status (descriptive)")
    if len(ster_tab):
        n_sf, n_on = int(ster_tab.n_steroid_free.iloc[0]), int(ster_tab.n_on_steroids.iloc[0])
        c1, c2 = tx + 2.55, tx + 3.3
        fig.text(c1 / FW, top(dE_ax) / H, f"steroid-free\n(n = {n_sf})", fontsize=5.8, ha="right", va="top", weight="bold")
        fig.text(c2 / FW, top(dE_ax) / H, f"on steroids\n(n = {n_on})", fontsize=5.8, ha="right", va="top", weight="bold")
        dd = dE_ax + 0.32
        for f, (_, r) in zip(SEC2, ster_tab.iterrows()):
            unit = "% of cells" if f == "N8" else COMP_NAME[next(cp for ff, _, _, cp in FEATS if ff == f)]
            fig.text(tx / FW, top(dd) / H, f"{FNAME[f]} ({unit})", fontsize=5.8, va="top")
            fig.text(c1 / FW, top(dd) / H, f"{r.median_steroid_free:.2f}", fontsize=5.8, ha="right", va="top")
            fig.text(c2 / FW, top(dd) / H, f"{r.median_on_steroids:.2f}", fontsize=5.8, ha="right", va="top")
            dd += 0.16
    pdf = PdfPages(os.path.join(out, "suppEpithelium_renewal.pdf"))
    fig.savefig(os.path.join(out, "suppEpithelium_renewal.png"), dpi=400, bbox_inches="tight", facecolor="white")
    pdf.savefig(fig, dpi=400, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    # ---- F: example cores (page 2)
    LW = 1.1
    pw = (FW - LW - 0.15) / len(cols_f)
    bw, bh = b2.block_size(rows_f, cols_f, pw, LW)
    sub = cells[cells.core_id.isin([r["core_id"] for r in rows_f])]
    tmp = plt.figure(figsize=(FW, 12))
    leg_h = b2.celltype_legend(tmp, sub, 0.1, 11.5, fs=7, max_w=FW - LW - 0.1)
    plt.close(tmp)
    HF = 0.35 + bh + 0.12 + leg_h + 0.1
    fig = plt.figure(figsize=(FW, HF))
    fig.text(0.05 / FW, (HF - 0.05) / HF, "F  Example cores (same scale): 2 MTE no, 2 MTE yes; spatial transcriptomics",
             fontsize=7.5, va="top")
    yb = HF - 0.35 - bh
    b2.map_block(fig, cells, rows_f, cols_f, 0.05, yb, pw, label_w=LW, fs=7)
    b2.celltype_legend(fig, sub, LW + 0.05, yb - 0.12, fs=7, max_w=FW - LW - 0.1)
    fig.savefig(os.path.join(out, "suppEpithelium_renewal_F.png"), dpi=400, bbox_inches="tight", facecolor="white")
    pdf.savefig(fig, dpi=400, bbox_inches="tight", facecolor="white")
    pdf.close()
    plt.close(fig)
    note(f"suppEpithelium_renewal: page 1 (A-E) {FW} x {H:.1f} in, page 2 (F) {FW} x {HF:.1f} in")


# ---------------------------------------------------------------- crypt / secretory genes (table only)
def crypt_genes(ad, cells, have, out):
    from scipy.stats import mannwhitneyu
    genes = [g for g in CRYPT_GENES if g in set(ad.var_names)]
    miss = [g for g in CRYPT_GENES if g not in set(ad.var_names)]
    if miss:
        note(f"crypt genes not on the panel: {', '.join(miss)}")
    C = f3.counts_matrix(ad)
    X = C if C is not None else ad.X
    keep = np.flatnonzero(~ad.var_names.str.match(f3.CTRL_RX))
    gi = [list(ad.var_names).index(g) for g in genes]
    rows = []
    epi = b2.is_epi(cells)
    for _, r in have.iterrows():
        idx = np.flatnonzero((cells.core_id == r.core_id).to_numpy() & epi)
        if not len(idx):
            continue
        lib = float(X[idx][:, keep].sum())
        s = np.asarray(X[idx][:, gi].sum(0)).ravel() if gi else np.array([])
        rows.append(dict(core_id=r.core_id, esc_2y=r.esc_2y, n_epithelial=len(idx),
                         **{g: np.log1p(v / lib * 1e4) if lib > 0 else np.nan for g, v in zip(genes, s)}))
    pb = pd.DataFrame(rows)
    res = []
    for g in genes:
        a0, a1 = pb[g][pb.esc_2y == 0].dropna(), pb[g][pb.esc_2y == 1].dropna()
        p = mannwhitneyu(a1, a0, alternative="two-sided").pvalue if len(a0) > 1 and len(a1) > 1 and np.ptp(pd.concat([a0, a1])) > 0 else np.nan
        res.append({"gene": g, "mean_log_MTE_no": a0.mean(), "mean_log_MTE_yes": a1.mean(), "n_MTE_no": len(a0),
                    "n_MTE_yes": len(a1), "wilcoxon_p": p})
    t = pd.DataFrame(res)
    t["q_bh"] = bh(t.wilcoxon_p.to_numpy()) if len(t) else []
    t.to_csv(os.path.join(out, "epithelial_crypt_genes_by_MTE.csv"), index=False, float_format="%.6g")
    hold = t[t.q_bh < 0.05]
    note(f"crypt / secretory genes: pseudobulk of epithelial cells per core (the 28; log1p(counts / library x 1e4)), "
         f"{len(genes)} genes on the panel; BH q < 0.05: " + (", ".join(hold.gene) if len(hold) else "none") +
         " (table only, not plotted -- brief: tell the PI before plotting)")
    return t


# ---------------------------------------------------------------- main
def main(argv=None):
    a = parse_args(argv)
    N_BOOT[0] = a.n_boot
    ctx = b2.load_all(a)
    note("== Brief 2 outputs with the Brief 3 section 1 fixes")
    b2.run_brief2(a, ctx, figk_name="figK_core_maps_v2_alt", figk_supp=False)
    out, cells, ad = ctx.out, ctx.cells, ctx.ad

    note("== Brief 3 section 2: features per core (% of all cells, % of compartment, per mm2)")
    ft = feature_table(cells, ctx.qc[ctx.qc.core_id.isin(ctx.ab.core_id)][["core_id", "area_mm2"]])
    ab = ctx.ab.merge(ft, on="core_id", how="left")
    have = ctx.have.merge(ft, on="core_id", how="left")
    for nn in ("N1", "N8"):
        dif = np.nanmax(np.abs(ab[f"{nn}_pct_all"] - ab[f"{nn}_pct_all_v3"]))
        if dif > 1e-6:
            note(f"!! {nn} % differs from the Brief 1 core table by up to {dif:.3g}")
    note(f"features for {len(ab)} QC cores; the 28: {len(have)}; compartments: "
         f"{'compartment column of the object' if 'compartment' in cells else 'label lineage (no compartment column)'}")
    d28 = have.merge(ctx.outc[["MolRem", "cluster"]], on="MolRem", how="left")
    n28, ev28 = len(d28), int(d28.esc_2y.sum())

    note("== panels I + J")
    t, fam_n, fam_sig = feature_stats(d28, a.n_perm, a.n_boot, a.seed, ctx.single)
    t.drop(columns=["feature_id"]).to_csv(os.path.join(out, "fig3IJ_feature_stats.csv"), index=False, float_format="%.6g")
    panel_I(t, ctx.A_sig, ctx.p_sig, fam_n, fam_sig, n28, ev28, out)
    panel_J(d28, t, out, a.seed)
    if fam_n != 91:
        note(f"panel I footnote: correction over {fam_n} features, not 91 (91 = the Brief 2 single-feature table; here "
             "constant features are left out and the section 2 versions added)")

    note("== panel K v3")
    nancy_of = dict(zip(ab.core_id, ab.nancy_tma))
    sel, _ = b2.pick_k_cores(a, ctx, "main")
    zoom = None if a.no_zoom else zoom_windows(cells, sel.core_id, a.zoom_um)
    foot = k_footer(t, have)
    hdr = "Spatial transcriptomics, whole core per biopsy (same scale); highlighted cells drawn on top"
    b2.draw_grid(cells, k_rows(sel, have, nancy_of, zoom), k_cols(zoom=not a.no_zoom), out, "figK_core_maps_v3",
                 header=hdr, footer=foot, pw=1.6, label_w=0.05, row_titles=True)
    supp_sel, _ = b2.pick_k_cores(a, ctx, "supp")
    supp_sel = supp_sel.sort_values("esc_2y", kind="stable")
    b2.draw_grid(cells, k_rows(supp_sel, have, nancy_of), k_cols(zoom=False, n8=True, narrow=True), out, "figK_core_maps_v3_supp",
                 header=hdr, footer=foot, pw=1.45, label_w=0.05, row_titles=True)

    note("== supplementary figure: epithelial renewal compartment")
    act = activity_stats(ab)
    act.to_csv(os.path.join(out, "suppEpi_activity.csv"), index=False, float_format="%.6g")
    for _, r in act.iterrows():
        note(f"  {r.feature}: rho with Nancy {r.spearman_rho_nancy:+.2f} ({fmt_p(r.spearman_p)}, {r.n_cores_nancy} cores); "
             f"Kruskal-Wallis by group {fmt_p(r.kruskal_p_group)}")
    # C: per biopsy (core with most cells), all biopsies with MTE, eMayo and steroids
    bb = ab[ab.core_id.isin(ctx.best.core_id)].copy()
    if "On_steroids" not in bb:
        bb["On_steroids"] = np.nan
        note("!! no On_steroids in the outcome table -> the eMayo + steroids estimate is empty")
    rows = []
    adjs = {"unadjusted": [], "adj. eMayo": ["Endo_Mayo"], "adj. eMayo + steroids": ["Endo_Mayo", "On_steroids"]}
    base = bb.dropna(subset=["esc_2y", "Endo_Mayo", "On_steroids", "cluster"])
    for f in SEC2:
        c = dict(PRIMARY)[f]
        for est, adj in adjs.items():
            r = logit_or(base, c, "esc_2y", adj)
            rows.append({"feature": pname(c), "feature_id": f, "column": c, "estimate": est, "OR": r["OR"],
                         "ci_low": r["lo"], "ci_high": r["hi"], "p": r["p"], "n": r["n"], "events": r["events"],
                         "converged": r["converged"]})
    mte_all = pd.DataFrame(rows)
    mte_all.to_csv(os.path.join(out, "suppEpi_MTE_allbiopsies.csv"), index=False, float_format="%.6g")
    note(f"supp C: {len(base)} biopsies with MTE, eMayo and steroid data ({int(base.esc_2y.sum())} MTE; "
         f"{base.cluster.nunique()} patients); same set for all three estimates; OR per SD of log1p(x)")
    # D: linear model log1p(feature) ~ steroids + TMA Nancy
    rows = []
    dd = bb.dropna(subset=["On_steroids", "nancy_tma", "cluster"])
    for f in SEC2:
        c = dict(PRIMARY)[f]
        s_ = dd.dropna(subset=[c])
        if len(s_) < 10 or s_.On_steroids.nunique() < 2:
            continue
        X = np.column_stack([np.ones(len(s_)), s_.On_steroids.to_numpy(float), s_.nancy_tma.to_numpy(float)])
        b, se = ols_cluster(np.log1p(s_[c].to_numpy(float)), X, s_.cluster.to_numpy())
        from scipy.stats import norm
        rows.append({"feature": pname(c), "feature_id": f, "column": c, "beta_log1p": b[1], "se": se[1],
                     "pct_change": 100 * np.expm1(b[1]), "ci_low": 100 * np.expm1(b[1] - 1.96 * se[1]),
                     "ci_high": 100 * np.expm1(b[1] + 1.96 * se[1]), "p": 2 * norm.sf(abs(b[1] / se[1])) if se[1] > 0 else np.nan,
                     "n": len(s_), "n_on_steroids": int(s_.On_steroids.sum()), "n_patients": s_.cluster.nunique()})
    ster = pd.DataFrame(rows)
    # within MTE no in the 28: medians by steroid status (descriptive)
    m0 = d28[d28.esc_2y == 0]
    st_rows = []
    for f in SEC2:
        c = dict(PRIMARY)[f]
        st_rows.append({"feature": pname(c), "column": c, "median_steroid_free": m0[c][m0.On_steroids == 0].median(),
                        "median_on_steroids": m0[c][m0.On_steroids == 1].median(),
                        "n_steroid_free": int((m0.On_steroids == 0).sum()), "n_on_steroids": int((m0.On_steroids == 1).sum())})
    ster_tab = pd.DataFrame(st_rows)
    with open(os.path.join(out, "suppEpi_steroid_effect.csv"), "w") as fh:
        fh.write("# part 1: all QC biopsies with steroid data and TMA Nancy (one core each): linear model "
                 "log1p(feature) ~ steroids + TMA Nancy, clustered SE by patient; pct_change = 100 x (exp(beta) - 1) in (1 + x)\n")
        ster.to_csv(fh, index=False, float_format="%.6g")
        fh.write("# part 2: the 28, MTE no only: medians by steroid status (descriptive)\n")
        ster_tab.to_csv(fh, index=False, float_format="%.6g")
    if len(ster):
        note(f"supp D: {ster.n.max()} biopsies ({ster.n_on_steroids.max()} on steroids, {ster.n_patients.max()} patients); "
             "steroid effect: " + "; ".join(f"{FNAME[r.feature_id]} {r['pct_change']:+.0f}% ({fmt_p(r.p)})" for _, r in ster.iterrows()))
    note(f"supp D table: MTE no in the 28 = {ster_tab.n_steroid_free.iloc[0]} steroid-free vs "
         f"{ster_tab.n_on_steroids.iloc[0]} on steroids (brief: 18 vs 2)")
    # E: denominator
    drow = []
    for f, n, _, cp in FEATS:
        for v, vn in VERSIONS:
            c = f"{f}_{v}"
            if c in t.column.values:
                r = t.set_index("column").loc[c]
                drow.append({"feature": n, "feature_id": f, "version_id": v,
                             "version": COMP_NAME[cp] if v == "pct_comp" else vn, "column": c, "auc": r.auc,
                             "ci_low_direction_free": r.ci_low, "ci_high_direction_free": r.ci_high, "perm_p": r.perm_p})
    den = pd.DataFrame(drow)
    same = den.groupby("feature_id").auc.agg(lambda v: bool((v.dropna() > 0.5).all() or (v.dropna() < 0.5).all()))
    den["same_direction_all_versions"] = den.feature_id.map(same)
    den.to_csv(os.path.join(out, "suppEpi_denominator_AUC.csv"), index=False, float_format="%.6g")
    note("supp E (denominator): same direction in all three versions: " +
         ", ".join(f"{FNAME[f]} {'yes' if v else 'NO'}" for f, v in same.items()))
    nancy_rows = dict(zip(ab.core_id, ab.nancy_tma))
    rows_f = k_rows(supp_sel, have, nancy_rows, lines=True)
    supp_figure(ab, bb, d28, t, act, mte_all, ster, den, ster_tab, out, cells, rows_f, k_cols(zoom=False, n8=True, narrow=True),
                a.seed)

    note("== crypt / secretory genes in epithelial cells by MTE (table only)")
    crypt_genes(ad, cells, have, out)
    b2.write_notes(out, "fig_v3_notes.txt")


if __name__ == "__main__":
    main()
