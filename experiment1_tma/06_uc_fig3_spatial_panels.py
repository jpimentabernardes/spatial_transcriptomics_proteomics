#!/usr/bin/env python
"""06_uc_fig3_spatial_panels.py -- Figure 3, row 3 (low-burden mucosa): niches N3 / N8,
mast cells and tuft cells by major therapy escalation (MTE), UC biopsy cohort.

Definitions (fixed by the figure brief -- do not change without the PI):
  biopsies   CDC + CDC-like rows of the 10f locked-score file, joined to
             spatial_features_per_biopsy.csv on MolRem; rows with esc_2y, On_steroids
             and On_biologic present. Expected 28 biopsies, 8 MTE -> stops otherwise.
  MTE        esc_2y == 1 (yes) / 0 (no)
  steroids   On_steroids (1 = not steroid-free at biopsy, incl. topical)
  score      `signature` (10f), z-scored across the analysed biopsies
  cores      05uc_core_features.csv (core_id <-> patient_id = MolRem); QC area_mm2 >= 0.1
             and n_cells >= 500; several cores per biopsy -> the one with most cells
  cell types mast = Mast_cell, tuft = Tuft; niches N3 / N8 (3 / Niche_N3 / "N3: ..." -> N3)
  statistics unit = biopsy / core, never the cell; two-sided Wilcoxon rank-sum,
             descriptive only, n per group shown
  representative cores  eMayo 0-1 only; within MTE no / yes the biopsy whose score is
             closest to the median score of that group's eMayo 0-1 biopsies (the median of
             the whole group is in the candidate table too); --skip-cores CORE:reason takes
             the next one and records why. Supplement: the 2 closest per group.

Nothing here names or marks the genes of the 17-gene CDC signature.

    Rscript 06_uc_fig3_export.R          # Seurat object -> data/export/06uc_fig3 (niches of 05_uc_insights.R)
    python 06_uc_fig3_spatial_panels.py --export-dir <project>/data/export/06uc_fig3 \
        --cdc-scores 10f_CDCgroup_locked_scores_Xenium.csv \
        --biopsy-features spatial_features_per_biopsy.csv \
        --core-features tables/05uc_core_features.csv --out-dir fig3_row3
    (after looking at the maps:  --skip-cores "C12:folded,C40:mostly empty")

OUTPUT (out-dir)  figK_core_maps.png/.pdf, figK_core_maps_supp.png/.pdf, figK_inset_N3.png/.pdf,
  figL_niche_composition_heatmap.pdf/.png (p1 % of niche, p2 scaled per label),
  figL_niche_markers_dotplot.pdf/.png, figL_niche_abundance_by_MTE.pdf/.png,
  figL_neighbourhood_by_MTE.pdf/.png, candidate_cores.csv, niche_composition.csv,
  niche_markers_N1-N8.csv, niche_abundance_per_core.csv, neighbourhood_per_core.csv,
  niche_genes_by_MTE_N3.csv, niche_genes_by_MTE_N8.csv, fig3_row3_notes.txt
"""

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

# ---------------------------------------------------------------- colours (house palette)
PALETTE = {
    "Enterocytes (Mat)": "#b35806", "Enterocytes (Imat)": "#e3a064", "Enterocytes (GFImat)": "#8b6914",
    "Paneth cells": "#27408b", "Paneth cells (Pro)": "#27808b", "Paneth cells (GF)": "#20508b",
    "Goblet cells": "#556b2f", "Enteroendocrine": "#c2426b", "Enteroendocrine (Pro)": "#a2626b",
    "Tuft cells": "#6A3D8A", "TA cells": "#bc6ead", "Stem cells": "#ffe1ff",
    "Paneth-goblet intermediate": "#3d6b5e", "Tumour epithelium": "#e31a1c",
    "T cells": "#B03060", "Proliferating immune cells": "#cd6889", "B cells": "#FFC125",
    "Plasma cells": "#cd9b1d", "Lymphatic node": "#1A3865",
    "Macrophages": "#36648b", "Dendritic cells": "#5f9ea0", "Neutrophils": "#9ac0cd", "Mast cells": "#7a8b8b",
    "Fibroblasts": "#a6bddb", "Tumour-associated fibroblasts": "#fb6a4a", "Myofibroblasts": "#74a9cf",
    "Smooth muscle cells": "#636363", "Pericytes": "#969696", "Interstitial cells": "#bdbdbd",
    "Mesothelial cells": "#c7e9c0", "Blood endothelium": "#e7298a", "Lymphatic endothelium": "#f1b6da",
    "Enteric glia": "#66c2a5", "Enteric neurons": "#1b9e77"}
UC_TO_PALETTE = {
    "Colonocyte_mature": "Enterocytes (Mat)", "Colonocyte_early": "Enterocytes (Imat)",
    "BEST4_OTOP2_colonocyte": "Enterocytes (GFImat)", "Inflamed_colonocyte_DUOX2": "Tumour epithelium",
    "Goblet": "Goblet cells", "Enteroendocrine": "Enteroendocrine", "Epithelial_other": "Enteroendocrine (Pro)",
    "Tuft": "Tuft cells", "Stem": "Stem cells", "Proliferating": "TA cells",
    "Paneth_cell_metaplasia": "Paneth cells", "Pyloric_gastric_metaplasia": "Paneth-goblet intermediate",
    "T_cell": "T cells", "CD8_T": "T cells", "Tfh": "T cells", "Treg": "T cells", "Naive_central_memory_T": "T cells",
    "gd_T": "T cells", "Th17_ILC3": "T cells", "ILC": "T cells",
    "B_cell": "B cells", "Plasma_cell": "Plasma cells",
    "Macrophage": "Macrophages", "IFN_response_macrophage": "Macrophages", "Monocyte": "Macrophages",
    "cDC1": "Dendritic cells", "mregDC": "Dendritic cells", "pDC": "Dendritic cells",
    "Neutrophil": "Neutrophils", "Eosinophil": "Neutrophils", "Mast_cell": "Mast cells",
    "Fibroblast": "Fibroblasts", "Inflammatory_fibroblast": "Tumour-associated fibroblasts",
    "Smooth_muscle_myofibroblast": "Myofibroblasts",
    "Blood_endothelial": "Blood endothelium", "HEV_endothelial": "Lymphatic node",
    "Lymphatic_endothelial": "Lymphatic endothelium"}
EPITHELIAL = ["Colonocyte_mature", "Colonocyte_early", "BEST4_OTOP2_colonocyte", "Inflamed_colonocyte_DUOX2", "Goblet",
              "Enteroendocrine", "Epithelial_other", "Tuft", "Stem", "Proliferating", "Paneth_cell_metaplasia",
              "Pyloric_gastric_metaplasia"]
IMMUNE = ["T_cell", "CD8_T", "Tfh", "Treg", "Naive_central_memory_T", "gd_T", "Th17_ILC3", "ILC", "B_cell", "Plasma_cell",
          "Macrophage", "IFN_response_macrophage", "Monocyte", "cDC1", "mregDC", "pDC", "Neutrophil", "Eosinophil",
          "Mast_cell"]
STROMAL = ["Fibroblast", "Inflammatory_fibroblast", "Smooth_muscle_myofibroblast", "Blood_endothelial",
           "HEV_endothelial", "Lymphatic_endothelial"]
# labels of the object that are not in the brief's mapping (PROPOSED -- confirm with the PI);
# "X (Compartment)" = a label split by compartment in R/uc_helpers.R
EXTRA_UC_TO_PALETTE = {
    "Transit_amplifying": "TA cells", "Regenerative_REG": "Paneth cells (Pro)",
    "FDC_CXCL13": "Interstitial cells", "CD4_T": "T cells", "Neural_PRPH": "Enteric neurons",
    "M_cell_FAE": "Paneth cells (GF)"}
PROLIF_BY_COMPARTMENT = {"epithel": "TA cells", "immune": "Proliferating immune cells",
                         "strom": "Pericytes", "endothel": "Pericytes"}
LABEL_LINEAGE = {}          # label -> epithelial / immune / stromal / other, from the object's compartment column
LINEAGE_COL = {"epithelial": "#b35806", "immune": "#36648b", "stromal": "#a6bddb", "other": "#bdbdbd"}
LAYERS = [("N3", "Niche N3", "#C96A12"), ("N8", "Niche N8", "#7A4FB0"),
          ("Mast_cell", "Mast cells", "#7a8b8b"), ("Tuft", "Tuft cells", "#6A3D8A")]
BG = "#F0F0F0"
G_COL = {0: "#0089B0", 1: "#9E2B25"}
G_NAME = {0: "MTE no", 1: "MTE yes"}
CTRL_RX = r"^(NegControl|BLANK|Unassigned|Deprecated|Intergenic|antisense|Neg_|negcontrol)"
NOTES = []
OUT_DIR = [None]


def note(msg):
    print(msg)
    NOTES.append(msg)


def stop(msg):
    note("STOPPED: " + msg)
    if OUT_DIR[0]:
        with open(os.path.join(OUT_DIR[0], "fig3_row3_notes.txt"), "w") as f:
            f.write("\n".join(NOTES) + "\n")
    raise SystemExit("\n!! " + msg)


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_mutually_exclusive_group(required=True)
    src.add_argument("--export-dir", help="output of 06_uc_fig3_export.R (from the Seurat object): "
                                          "<project>/data/export/06uc_fig3")
    src.add_argument("--h5ad", help="or a per-cell AnnData: labels, niches, core, x/y in um")
    p.add_argument("--cdc-scores", required=True, help="10f_CDCgroup_locked_scores_Xenium.csv")
    p.add_argument("--biopsy-features", required=True, help="spatial_features_per_biopsy.csv")
    p.add_argument("--core-features", required=True, help="05uc_core_features.csv")
    p.add_argument("--out-dir", default="fig3_row3")
    p.add_argument("--label-col", default=None, help="default: first of label / cell_type / celltype / annotation")
    p.add_argument("--niche-col", default=None, help="default: first obs column with 'niche' in its name")
    p.add_argument("--core-col", default="core_id")
    p.add_argument("--nancy-col", default=None, help="Nancy per core in the core features (default nancy / Nancy_TMA / Nancy)")
    p.add_argument("--skip-cores", default="", help='"CORE:reason,CORE:reason" -- damaged / folded / empty cores')
    p.add_argument("--expect", default="28,8", help="expected biopsies,MTE (stops otherwise)")
    p.add_argument("--min-area", type=float, default=0.1)
    p.add_argument("--min-cells", type=int, default=500)
    p.add_argument("--n-sub", type=int, default=200_000, help="cells for the marker test")
    p.add_argument("--n-markers", type=int, default=6, help="marker genes per niche in the dot plot (5-8)")
    p.add_argument("--seed", type=int, default=0)
    return p.parse_args(argv)


# ---------------------------------------------------------------- helpers
def key(v):
    """MolRem / patient_id as a clean string (123.0 -> 123)."""
    if pd.isna(v):
        return np.nan
    s = str(v).strip()
    return s[:-2] if re.fullmatch(r"-?\d+\.0", s) else s


def norm_niche(v):
    m = re.match(r"^\s*(?:niche[ _-]?)?n?\s*(\d+)\b", str(v), re.I)
    return f"N{int(m.group(1))}" if m else np.nan


def lineage(lab):
    if lab in LABEL_LINEAGE:
        return LABEL_LINEAGE[lab]
    return "epithelial" if lab in EPITHELIAL else "immune" if lab in IMMUNE else "stromal" if lab in STROMAL else "other"


def palette_entry(lab):
    """Palette entry of a label: the brief's mapping, else the proposed extras, else None (grey)."""
    if lab in UC_TO_PALETTE:
        return UC_TO_PALETTE[lab]
    if lab in EXTRA_UC_TO_PALETTE:
        return EXTRA_UC_TO_PALETTE[lab]
    m = re.match(r"^(.*?) \((.*)\)$", lab)
    if m:
        base, comp = m.group(1), m.group(2).lower()
        if base == "Proliferating":
            return next((v for k, v in PROLIF_BY_COMPARTMENT.items() if k in comp), None)
        return palette_entry(base)
    return None


def label_colour(lab):
    return PALETTE.get(palette_entry(lab) or "", "#CCCCCC")


def wilcox(a, b):
    from scipy.stats import mannwhitneyu
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[~np.isnan(a)], b[~np.isnan(b)]
    if len(a) < 2 or len(b) < 2 or np.ptp(np.r_[a, b]) == 0:
        return np.nan
    return float(mannwhitneyu(a, b, alternative="two-sided").pvalue)


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum():
        pv = p[ok]
        o = np.argsort(pv)
        r = pv[o] * ok.sum() / np.arange(1, ok.sum() + 1)
        r = np.minimum.accumulate(r[::-1])[::-1]
        qq = np.empty_like(pv)
        qq[o] = np.minimum(r, 1)
        q[ok] = qq
    return q


def fmt_p(p):
    return "p = n/a" if pd.isna(p) else (f"p = {p:.2g}" if p >= 0.001 else "p < 0.001")


def signed(v, nd=2):
    return f"{v:+.{nd}f}".replace("-", "\u2212")


def setup_mpl():
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import font_manager, rcParams
    rcParams.update({"font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
                     "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "legend.fontsize": 7.5, "pdf.fonttype": 42, "ps.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "savefig.dpi": 400})
    try:
        font_manager.findfont(font_manager.FontProperties(family="Arial"), fallback_to_default=False)
        note("Font: Arial")
    except Exception:
        try:
            font_manager.findfont(font_manager.FontProperties(family="Liberation Sans"), fallback_to_default=False)
            note("Font: Arial not installed -> Liberation Sans (same metrics as Arial); swap in Illustrator if needed")
        except Exception:
            note("Font: neither Arial nor Liberation Sans installed -> DejaVu Sans; replace before submission")


def save(fig, out, name, pdf_pages=None):
    fig.savefig(os.path.join(out, name + ".png"), dpi=400, bbox_inches="tight", facecolor="white")
    if pdf_pages is not None:
        pdf_pages.savefig(fig, bbox_inches="tight", dpi=400)
    else:
        fig.savefig(os.path.join(out, name + ".pdf"), bbox_inches="tight", dpi=400)


# ---------------------------------------------------------------- 1. biopsies
def as_num(v):
    """1 / 1.0 / '1' / yes / TRUE -> 1.0; no / FALSE -> 0.0; else numeric or NaN."""
    s = pd.Series(v).astype(str).str.strip().str.lower()
    s = s.replace({"yes": "1", "y": "1", "true": "1", "no": "0", "n": "0", "false": "0",
                   "nan": "", "na": "", "none": ""})
    return pd.to_numeric(s, errors="coerce").to_numpy()


def coalesce(df, col):
    alt = col + "_bf"
    if alt not in df:
        if col in df:
            df[col] = as_num(df[col])
        return
    if col not in df:
        df[col] = as_num(df[alt])
    else:
        a_, b_ = as_num(df[col]), as_num(df[alt])
        both = ~np.isnan(a_) & ~np.isnan(b_)
        diff = both & (a_ != b_)
        if diff.any():
            ex = ", ".join(f"{m}: {x!r} vs {y!r}" for m, x, y in
                           zip(df.MolRem[diff].head(5), df[col][diff].head(5), df[alt][diff].head(5)))
            stop(f"{col} differs between the 10f file and spatial_features_per_biopsy.csv for "
                 f"{int(diff.sum())} biopsies ({ex})")
        df[col] = np.where(np.isnan(a_), b_, a_)
        note(f"  {col}: in both files, identical where both are given")
    df.drop(columns=alt, inplace=True)


def load_biopsies(a):
    sc = pd.read_csv(a.cdc_scores)
    bf = pd.read_csv(a.biopsy_features)
    for d, nm in ((sc, "10f file"), (bf, "spatial_features_per_biopsy.csv")):
        if "MolRem" not in d:
            stop(f"no MolRem column in the {nm} (columns: {', '.join(d.columns[:20])})")
        d["MolRem"] = d["MolRem"].map(key)
        if d["MolRem"].duplicated().any():
            stop(f"MolRem not unique in the {nm}")
    note(f"10f file: {len(sc)} rows")
    gcols = [c for c in sc.columns if re.search(r"group", c, re.I)]
    gcol = next((c for c in gcols if sc[c].astype(str).str.contains("CDC", case=False).any()), None)
    if gcol:
        v = sc[gcol].astype(str).str.strip().str.lower().str.replace(r"[\s_]+", "-", regex=True)
        keep = v.isin(["cdc", "cdc-like", "cdclike"])
        note(f"  group column '{gcol}': {dict(sc[gcol].value_counts())} -> CDC + CDC-like: {int(keep.sum())}")
        sc = sc[keep]
    else:
        note("  no CDC group column in the 10f file -> all its rows are taken as CDC + CDC-like")
    if "signature" not in sc:
        stop("no 'signature' column in the 10f file")
    df = sc.merge(bf, on="MolRem", how="inner", suffixes=("", "_bf"))
    note(f"joined to spatial_features_per_biopsy.csv on MolRem: {len(df)}")
    for c in ("esc_2y", "On_steroids", "On_biologic", "Endo_Mayo"):
        coalesce(df, c)
        if c not in df:
            stop(f"no {c} column")
    df = df[df[["esc_2y", "On_steroids", "On_biologic"]].notna().all(axis=1)].copy()
    for c in ("esc_2y", "On_steroids", "On_biologic"):
        df[c] = df[c].astype(int)
    n, nm = len(df), int((df.esc_2y == 1).sum())
    note(f"with esc_2y, On_steroids, On_biologic: {n} biopsies, {nm} MTE")
    en, em = (int(x) for x in a.expect.split(","))
    if (n, nm) != (en, em):
        stop(f"expected {en} biopsies / {em} MTE, got {n} / {nm} -- check the input files (--expect to override)")
    s = df["signature"].astype(float)
    df["score_z"] = (s - s.mean()) / s.std(ddof=1)
    tab = pd.crosstab(df.esc_2y.map(G_NAME), df.On_steroids.map({0: "steroid-free", 1: "on steroids"}))
    note("MTE x steroids:\n" + tab.to_string())
    return df


# ---------------------------------------------------------------- 2. cores
def load_cores(a, bio):
    cf = pd.read_csv(a.core_features)
    for c in ("core_id", "patient_id", "area_mm2", "n_cells"):
        if c not in cf:
            stop(f"no {c} column in {a.core_features}")
    cf["patient_id"] = cf["patient_id"].map(key)
    cf["core_id"] = cf["core_id"].astype(str)
    qc = cf[(cf.area_mm2 >= a.min_area) & (cf.n_cells >= a.min_cells)].copy()
    note(f"cores: {len(cf)} in core features, {len(qc)} pass QC (area >= {a.min_area} mm2, >= {a.min_cells} cells)")
    best = qc.sort_values("n_cells", ascending=False).drop_duplicates("patient_id")
    m = bio.merge(best[["patient_id", "core_id", "n_cells", "area_mm2"]], left_on="MolRem", right_on="patient_id", how="left")
    miss = m.core_id.isna()
    if miss.any():
        note(f"!! {int(miss.sum())} of the {len(m)} biopsies have no core passing QC: MolRem "
             f"{', '.join(m.loc[miss, 'MolRem'].astype(str))} (MTE: {m.loc[miss, 'esc_2y'].tolist()})")
    several = qc.groupby("patient_id").size()
    k = several[several > 1].index.intersection(bio.MolRem)
    note(f"biopsies with a QC core: {int((~miss).sum())} ({int(((~miss) & (m.esc_2y == 1)).sum())} MTE); "
         f"{len(k)} with several QC cores -> the core with most cells")
    nancy = a.nancy_col or next((c for c in ("nancy", "Nancy_TMA", "Nancy") if c in qc), None)
    return m, qc, nancy


# ---------------------------------------------------------------- 3. cells
class CellData:
    """Minimal stand-in for AnnData (X cells x genes, obs, var_names, obsm, layers) -- no anndata needed."""
    def __init__(self, X, obs, var_names, obsm=None, layers=None):
        self.X, self.obs, self.var_names = X, obs, pd.Index(var_names)
        self.obsm, self.layers = obsm or {}, layers or {}
        self.n_obs, self.n_vars = X.shape


def read_export(d):
    """cells.csv.gz + counts.mtx.gz (genes x cells) of 06_uc_fig3_export.R -> CellData."""
    import gzip
    import scipy.io
    obs = pd.read_csv(os.path.join(d, "cells.csv.gz"), dtype={"cell": str, "core_id": str, "label": str, "niche": str})
    with gzip.open(os.path.join(d, "counts.mtx.gz"), "rb") as f:
        X = scipy.io.mmread(f).T.tocsr().astype(np.float32)
    genes = [g.strip() for g in open(os.path.join(d, "genes.txt"))]
    bc = [c.strip() for c in open(os.path.join(d, "cells.txt"))]
    if bc != obs.cell.tolist():
        obs = obs.set_index("cell").loc[bc].reset_index()
    obs.index = obs.cell.to_numpy()
    return CellData(X, obs.drop(columns=["x_um", "y_um"]), genes, obsm={"spatial": obs[["x_um", "y_um"]].to_numpy(float)})


def read_h5ad(path):
    import anndata          # only for --h5ad
    import scipy.sparse as sp
    ad = anndata.read_h5ad(path)
    X = ad.X if sp.issparse(ad.X) else sp.csr_matrix(ad.X)
    layers = {"counts": sp.csr_matrix(ad.layers["counts"])} if "counts" in ad.layers else {}
    return CellData(X.tocsr(), ad.obs.copy(), ad.var_names, obsm=dict(ad.obsm), layers=layers)


def load_cells(a):
    ad = read_export(a.export_dir) if a.export_dir else read_h5ad(a.h5ad)
    obs = ad.obs
    lab = a.label_col or next((c for c in ("label", "cell_type", "celltype", "annotation", "cell_label") if c in obs), None)
    nic = a.niche_col or next((c for c in obs.columns if re.search("niche", c, re.I)), None)
    if lab is None or nic is None or a.core_col not in obs:
        stop(f"label / niche / core column not found (obs columns: {', '.join(map(str, obs.columns))}); "
             "use --label-col / --niche-col / --core-col")
    if "spatial" in ad.obsm:
        xy = np.asarray(ad.obsm["spatial"])[:, :2].astype(float)
    else:
        xc = next((c for c in ("x_um", "x_centroid", "x", "X") if c in obs), None)
        yc = next((c for c in ("y_um", "y_centroid", "y", "Y") if c in obs), None)
        if xc is None:
            stop("no coordinates (obsm['spatial'] or obs x_um / y_um)")
        xy = obs[[xc, yc]].to_numpy(float)
    cells = pd.DataFrame({"core_id": obs[a.core_col].astype(str).to_numpy(), "label": obs[lab].astype(str).to_numpy(),
                          "niche": obs[nic].map(norm_niche).to_numpy(), "x": xy[:, 0], "y": xy[:, 1]}, index=obs.index)
    if "compartment" in obs:
        cells["compartment"] = obs["compartment"].astype(str).to_numpy()
        lin = {"Epithelium": "epithelial", "Immune": "immune", "Stroma": "stromal"}
        maj = cells.groupby("label").compartment.agg(lambda v: v.value_counts().index[0])
        LABEL_LINEAGE.update({k: lin.get(v, "other") for k, v in maj.items()})
        note("epithelium = compartment 'Epithelium' of the object (R/uc_helpers.R); labels per lineage: " +
             "; ".join(f"{l}: {', '.join(sorted(k for k, v in LABEL_LINEAGE.items() if v == l))}"
                       for l in ("epithelial", "immune", "stromal", "other")))
    note(f"Cells: {ad.n_obs:,} cells x {ad.n_vars:,} genes; label column '{lab}', niche column '{nic}' "
         f"({obs[nic].astype(str).iloc[0]!r} -> {cells.niche.iloc[0]}), core column '{a.core_col}'")
    labs = sorted(cells.label.unique())
    extra = [f"{l} -> {palette_entry(l)}" for l in labs if l not in UC_TO_PALETTE and palette_entry(l)]
    unk = [l for l in labs if not palette_entry(l)]
    note(f"labels: {len(labs)}" + (f"; NOT in the brief's palette mapping, proposed colour: {', '.join(extra)}" if extra else "")
         + (f"; no palette entry (grey #CCCCCC): {', '.join(unk)}" if unk else ""))
    for need in ("Mast_cell", "Tuft"):
        if need not in labs:
            stop(f"label {need} not found")
    nn = cells.niche.value_counts().sort_index()
    note("niches: " + ", ".join(f"{k} {v:,}" for k, v in nn.items()) +
         (f"; {int(cells.niche.isna().sum()):,} cells without niche" if cells.niche.isna().any() else ""))
    return ad, cells


def core_table(cells, cores_df):
    """Per core: n, niche %, mast / mm2, tuft % of epithelium."""
    rows = []
    g = cells.groupby("core_id")
    for _, r in cores_df.iterrows():
        cid = r.core_id
        if cid not in g.groups:
            rows.append({"core_id": cid})
            continue
        c = cells.loc[g.groups[cid]]
        n = len(c)
        epi = (c.compartment == "Epithelium").sum() if "compartment" in c else c.label.isin(EPITHELIAL).sum()
        d = {"core_id": cid, "n_cells_h5ad": n, "N3_pct": 100 * (c.niche == "N3").mean(),
             "N8_pct": 100 * (c.niche == "N8").mean(),
             "mast_per_mm2": (c.label == "Mast_cell").sum() / r.area_mm2 if r.area_mm2 > 0 else np.nan,
             "tuft_pct_epithelium": 100 * (c.label == "Tuft").sum() / epi if epi else np.nan,
             "tuft_pct_cells": 100 * (c.label == "Tuft").mean(), "n_epithelial": int(epi)}
        for k in range(1, 9):
            d[f"N{k}_pct_all"] = 100 * (c.niche == f"N{k}").mean()
        rows.append(d)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- 4. representative cores
def pick_cores(m, skip):
    cand = m[m.core_id.notna()].copy()
    cand["eMayo_0_1"] = cand.Endo_Mayo.isin([0, 1])
    cand["group"] = cand.esc_2y.map(G_NAME)
    cand["median_group_all"] = cand.groupby("esc_2y").score_z.transform("median")
    sub = cand[cand.eMayo_0_1]
    med = sub.groupby("esc_2y").score_z.median()
    cand["median_group_eMayo01"] = cand.esc_2y.map(med)
    cand["dist_to_median"] = (cand.score_z - cand.median_group_eMayo01).abs()
    cand = cand.sort_values(["esc_2y", "eMayo_0_1", "dist_to_median"], ascending=[True, False, True])
    cand["rank_in_group"] = np.where(cand.eMayo_0_1, cand.groupby(["esc_2y", "eMayo_0_1"]).cumcount() + 1, np.nan)
    cand["skipped_reason"] = [skip.get(c, "") for c in cand.core_id]
    cand["chosen_main"] = False
    cand["chosen_supp"] = False
    for gval in (0, 1):
        ok = cand[(cand.esc_2y == gval) & cand.eMayo_0_1 & (cand.skipped_reason == "")]
        if not len(ok):
            note(f"!! no eMayo 0-1 core left for {G_NAME[gval]}")
            continue
        cand.loc[ok.index[0], "chosen_main"] = True
        cand.loc[ok.index[:2], "chosen_supp"] = True
        first = cand[(cand.esc_2y == gval) & cand.eMayo_0_1].index[0]
        if first != ok.index[0]:
            note(f"{G_NAME[gval]}: closest core {cand.loc[first, 'core_id']} skipped "
                 f"({cand.loc[first, 'skipped_reason']}) -> {cand.loc[ok.index[0], 'core_id']}")
    return cand


# ---------------------------------------------------------------- Fig K
def draw_maps(cells, rows, ab, out, name, inset=True):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    rows = list(rows)
    spans = []
    for r in rows:
        c = cells[cells.core_id == r.core_id]
        spans.append(max(np.ptp(c.x), np.ptp(c.y)))
    half = max(spans) / 2 + 30
    nr = len(rows)
    pw = 1.72
    fig, axs = plt.subplots(nr, 4, figsize=(4 * pw + 0.9, nr * pw + 0.35), squeeze=False)
    fig.subplots_adjust(left=0.13, right=0.995, top=0.86 if nr <= 2 else 0.93, bottom=0.01, wspace=0.04, hspace=0.08)
    pt_per_um = pw * 72 / (2 * half)
    s_bg, s_fg = max((7 * pt_per_um) ** 2, 0.05), max((11 * pt_per_um) ** 2, 0.6)
    inset_box = None
    for i, r in enumerate(rows):
        c = cells[cells.core_id == r.core_id]
        cx, cy = (c.x.min() + c.x.max()) / 2, (c.y.min() + c.y.max()) / 2
        a_ = ab.set_index("core_id").loc[r.core_id]
        for j, (lay, title, col) in enumerate(LAYERS):
            ax = axs[i, j]
            hit = (c.niche == lay) if lay.startswith("N") else (c.label == lay)
            ax.scatter(c.x[~hit], c.y[~hit], s=s_bg, c=BG, lw=0, rasterized=True)
            ax.scatter(c.x[hit], c.y[hit], s=s_fg, c=col, lw=0, rasterized=True)
            ax.set_xlim(cx - half, cx + half)
            ax.set_ylim(cy + half, cy - half)
            ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([])
            for s in ax.spines.values():
                s.set_visible(False)
            if lay == "N3":
                txt = f"{a_.N3_pct:.1f}% of cells"
            elif lay == "N8":
                txt = f"{a_.N8_pct:.1f}% of cells"
            elif lay == "Mast_cell":
                txt = f"{a_.mast_per_mm2:.0f} per mm²"
            else:
                txt = f"{a_.tuft_pct_cells:.2f}% of cells\n({a_.tuft_pct_epithelium:.1f}% of epithelium)"
            ax.text(0.02, 0.98, txt, transform=ax.transAxes, va="top", ha="left", fontsize=7.5,
                    bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.8))
            if i == 0:
                ax.set_title(title, fontsize=9, color=col, fontweight="bold")
            if j == 0:
                L = 200
                x0, y0 = cx - half + 0.06 * half, cy + half - 0.06 * half
                ax.plot([x0, x0 + L], [y0, y0], color="black", lw=1.5, solid_capstyle="butt")
                ax.text(x0 + L / 2, y0 - 0.03 * half, "200 µm", ha="center", va="bottom", fontsize=7)
            if lay == "N3" and inset and r.esc_2y == 1 and hit.sum() >= 5 and inset_box is None:
                inset_box = best_window(c.x[hit].to_numpy(), c.y[hit].to_numpy(), 300)
                ax.add_patch(Rectangle((inset_box[0], inset_box[1]), 300, 300, fill=False, ec="black", lw=0.8))
                inset_box = (r, inset_box)
        steroid = "on steroids" if r.On_steroids == 1 else "steroid-free"
        lab = f"{G_NAME[r.esc_2y]}\neMayo {int(r.Endo_Mayo) if pd.notna(r.Endo_Mayo) else 'NA'}\n{steroid}\nspatial score {signed(r.score_z)}"
        axs[i, 0].text(-0.06, 0.5, lab, transform=axs[i, 0].transAxes, ha="right", va="center", fontsize=8,
                       color=G_COL[r.esc_2y], fontweight="bold", linespacing=1.3)
    fig.text(0.13, 0.995, "Spatial transcriptomics, whole core per biopsy (same scale)", ha="left", va="top",
             fontsize=8, color="#555")
    save(fig, out, name)
    plt.close(fig)
    return inset_box


def best_window(x, y, w, step=25):
    best, bx, by = -1, x.min(), y.min()
    for x0 in np.arange(x.min() - w + step, x.max() + step, step):
        mx = (x >= x0) & (x < x0 + w)
        if not mx.any():
            continue
        for y0 in np.arange(y.min() - w + step, y.max() + step, step):
            n = int((mx & (y >= y0) & (y < y0 + w)).sum())
            if n > best:
                best, bx, by = n, x0, y0
    return bx, by


def draw_inset(cells, r, box, out):
    import matplotlib.pyplot as plt
    x0, y0 = box
    c = cells[(cells.core_id == r.core_id) & cells.x.between(x0, x0 + 300) & cells.y.between(y0, y0 + 300)]
    hit = c.niche == "N3"
    fig, ax = plt.subplots(figsize=(1.9, 2.05))
    ax.scatter(c.x[~hit], c.y[~hit], s=7, c="#D9D9D9", lw=0, rasterized=True)
    ax.scatter(c.x[hit], c.y[hit], s=11, c="#C96A12", lw=0, rasterized=True)
    ax.set_xlim(x0, x0 + 300); ax.set_ylim(y0 + 300, y0); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_linewidth(0.8)
    ax.plot([x0 + 15, x0 + 115], [y0 + 285, y0 + 285], color="black", lw=1.5, solid_capstyle="butt")
    ax.text(x0 + 65, y0 + 278, "100 µm", ha="center", va="bottom", fontsize=7)
    ax.set_title("Niche N3, MTE yes (300 µm)", fontsize=8, color="#C96A12")
    save(fig, out, "figK_inset_N3")
    plt.close(fig)


# ---------------------------------------------------------------- Fig L1 heatmap
def composition(cells, qc_cores, nancy_col, out):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.patches import Rectangle
    from scipy.cluster.hierarchy import leaves_list, linkage
    from scipy.stats import spearmanr
    d = cells[cells.niche.notna()]
    n = pd.crosstab(d.niche, d.label)
    n = n.loc[sorted(n.index, key=lambda s: int(s[1:]))]
    pct = n.div(n.sum(axis=1), axis=0) * 100
    order = []
    for lin in ("epithelial", "immune", "stromal", "other"):
        cols = [c for c in pct.columns if lineage(c) == lin]
        if len(cols) > 2:
            cols = [cols[k] for k in leaves_list(linkage(pct[cols].T.to_numpy(), "average", metric="euclidean"))]
        order += cols
    pct, n = pct[order], n[order]
    long = pd.DataFrame({"niche": np.repeat(pct.index, pct.shape[1]), "label": np.tile(pct.columns, pct.shape[0]),
                         "lineage": np.tile([lineage(c) for c in pct.columns], pct.shape[0]),
                         "pct_of_niche": pct.to_numpy().ravel().round(3), "n_cells": n.to_numpy().ravel()})
    long.to_csv(os.path.join(out, "niche_composition.csv"), index=False)
    size = d.niche.value_counts(normalize=True).reindex(pct.index) * 100
    # Spearman rho niche % vs Nancy over the QC cores
    rho = pd.Series(np.nan, index=pct.index)
    if nancy_col:
        q = qc_cores.set_index("core_id")
        nan_ = pd.to_numeric(q[nancy_col], errors="coerce")
        cc = d[d.core_id.isin(q.index)]
        npct = pd.crosstab(cc.core_id, cc.niche, normalize="index") * 100
        for k in pct.index:
            v = npct[k] if k in npct else pd.Series(0.0, index=npct.index)
            ok = nan_.reindex(v.index).notna()
            if ok.sum() > 5:
                rho[k] = spearmanr(v[ok], nan_.reindex(v.index)[ok]).correlation
        note(f"Spearman rho niche % vs Nancy ('{nancy_col}') over {int(nan_.reindex(npct.index).notna().sum())} QC cores: "
             + ", ".join(f"{k} {v:+.2f}" for k, v in rho.items()))
    else:
        note("!! no Nancy column in the core features -> rho not shown")
    pd.DataFrame({"niche": pct.index, "size_pct_all_cells": size.round(2).to_numpy(),
                  "spearman_rho_nancy": rho.round(3).to_numpy()}).to_csv(os.path.join(out, "niche_size_rho_nancy.csv"), index=False)
    z = (pct - pct.mean()) / pct.std(ddof=0).replace(0, np.nan)
    with PdfPages(os.path.join(out, "figL_niche_composition_heatmap.pdf")) as pdf:
        for kind, M, cmap, vmin, vmax, clab in (
                ("pct", pct, "Blues", 0, np.nanpercentile(pct.to_numpy(), 99), "% of the niche's cells"),
                ("scaled", z, "RdBu_r", -2.5, 2.5, "scaled per cell type (z)")):
            nc = M.shape[1]
            fig = plt.figure(figsize=(7.2, 3.3))
            ax = fig.add_axes([0.07, 0.30, 0.72, 0.50])
            im = ax.imshow(M.to_numpy(float), cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto", interpolation="nearest")
            ax.set_yticks(range(len(M.index))); ax.set_yticklabels(M.index)
            ax.set_xticks(range(nc)); ax.set_xticklabels(M.columns, rotation=60, ha="right", fontsize=6.5)
            ax.tick_params(length=0)
            for k in ("N3", "N8"):
                if k in M.index:
                    yi = list(M.index).index(k)
                    ax.add_patch(Rectangle((-0.5, yi - 0.5), nc, 1, fill=False, ec="black", lw=1.3, clip_on=False))
            # column annotation: palette colour + lineage
            ca = fig.add_axes([0.07, 0.815, 0.72, 0.035], sharex=ax)
            ca.imshow(np.array([[matplotlib_rgb(label_colour(c)) for c in M.columns]]), aspect="auto")
            ca.set_yticks([0]); ca.set_yticklabels(["cell type"], fontsize=6.5); ca.tick_params(length=0, labelbottom=False)
            la = fig.add_axes([0.07, 0.855, 0.72, 0.035], sharex=ax)
            la.imshow(np.array([[matplotlib_rgb(LINEAGE_COL[lineage(c)]) for c in M.columns]]), aspect="auto")
            la.set_yticks([0]); la.set_yticklabels(["lineage"], fontsize=6.5); la.tick_params(length=0, labelbottom=False)
            for lin in ("epithelial", "immune", "stromal"):
                idx = [i for i, c in enumerate(M.columns) if lineage(c) == lin]
                if idx:
                    la.text(np.mean(idx), -0.9, lin, ha="center", va="bottom", fontsize=7)
            for s in list(ca.spines.values()) + list(la.spines.values()):
                s.set_visible(False)
            # row annotation: niche size + rho with Nancy
            ra = fig.add_axes([0.80, 0.30, 0.10, 0.50], sharey=ax)
            ra.barh(range(len(M.index)), size.to_numpy(), color="#9A9A9A", height=0.7)
            ra.set_xlabel("niche size\n(% of cells)", fontsize=6.5); ra.tick_params(labelleft=False, labelsize=6.5)
            for s in ("top", "right"):
                ra.spines[s].set_visible(False)
            rb = fig.add_axes([0.915, 0.30, 0.07, 0.50], sharey=ax)
            rb.set_xlim(0, 1); rb.axis("off")
            for yi, k in enumerate(M.index):
                rb.text(0.5, yi, "" if pd.isna(rho[k]) else signed(rho[k]), ha="center", va="center", fontsize=7)
            rb.text(0.5, -0.9, "ρ Nancy", ha="center", va="bottom", fontsize=6.5)
            cb = fig.add_axes([0.80, 0.05, 0.17, 0.025])
            fig.colorbar(im, cax=cb, orientation="horizontal").set_label(clab, fontsize=6.5)
            cb.tick_params(labelsize=6.5)
            fig.text(0.07, 1.0, "Spatial transcriptomics: cell-type composition of niches N1–N8 (N3, N8 outlined)",
                     fontsize=8.5, va="top")
            fig.savefig(os.path.join(out, f"figL_niche_composition_heatmap_{kind}.png"), dpi=400, bbox_inches="tight")
            pdf.savefig(fig, bbox_inches="tight", dpi=400)
            plt.close(fig)
    return size, rho


def matplotlib_rgb(c):
    from matplotlib.colors import to_rgb
    return to_rgb(c)


# ---------------------------------------------------------------- Fig L2 markers
def counts_matrix(ad):
    """Raw counts if available (layer 'counts' or integer X), else None."""
    import scipy.sparse as sp
    if "counts" in ad.layers:
        return ad.layers["counts"]
    X = ad.X
    v = X.data[:100000] if sp.issparse(X) else np.asarray(X[:2000]).ravel()
    return X if np.allclose(v, np.round(v)) else None


def wilcoxon_one_vs_rest(X, grp, K):
    """Two-sided Wilcoxon rank-sum of each group vs all other cells, per gene (normal approximation
    with tie correction). X dense cells x genes, grp codes 0..K-1. Returns z, p (K x genes)."""
    from scipy.stats import norm, rankdata
    n, G = X.shape
    n1 = np.bincount(grp, minlength=K).astype(float)
    n2 = n - n1
    z = np.zeros((K, G))
    for g in range(G):
        r = rankdata(X[:, g])
        R1 = np.bincount(grp, weights=r, minlength=K)
        _, t = np.unique(X[:, g], return_counts=True)
        tie = (t ** 3 - t).sum() / (n * (n - 1)) if n > 1 else 0
        sd = np.sqrt(n1 * n2 / 12 * ((n + 1) - tie))
        U = R1 - n1 * (n1 + 1) / 2
        z[:, g] = np.where(sd > 0, (U - n1 * n2 / 2) / np.where(sd > 0, sd, 1), 0)
    return z, 2 * norm.sf(np.abs(z))


def markers(ad, cells, a, out):
    import matplotlib.pyplot as plt
    keep = np.flatnonzero(~ad.var_names.str.match(CTRL_RX))
    gnames = np.asarray(ad.var_names[keep])
    idx = np.flatnonzero(cells.niche.notna().to_numpy())
    rng = np.random.default_rng(a.seed)
    if len(idx) > a.n_sub:
        idx = np.sort(rng.choice(idx, a.n_sub, replace=False))
    C = counts_matrix(ad)
    M = (C if C is not None else ad.X)[idx][:, keep]
    M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
    M = M.astype(np.float32)
    if C is not None:
        lib = M.sum(1, keepdims=True)
        M = np.log1p(M / np.where(lib > 0, lib, 1) * 1e4)
        note(f"markers: {len(idx):,} random cells (seed {a.seed}), {len(keep)} genes, counts -> normalised to 1e4 + log1p")
    else:
        note(f"markers: {len(idx):,} random cells; X is not integer counts -> used as log-normalised")
    cats_all = [f"N{k}" for k in range(1, 9)]
    nich = cells.niche.to_numpy()[idx]
    cats = [k for k in cats_all if (nich == k).any()]
    grp = np.array([cats.index(v) for v in nich])
    zsc, pv = wilcoxon_one_vs_rest(M, grp, len(cats))
    tabs = []
    for i, k in enumerate(cats):
        A, B = M[grp == i], M[grp != i]
        mi, mo = A.mean(0), B.mean(0)
        t = pd.DataFrame({"niche": k, "gene": gnames, "scores": zsc[i], "p": pv[i], "p_adj": bh(pv[i]),
                          "logFC": np.log2((np.expm1(mi) + 1e-9) / (np.expm1(mo) + 1e-9)),
                          "pct_in": 100 * (A > 0).mean(0), "pct_out": 100 * (B > 0).mean(0)})
        tabs.append(t.sort_values("scores", ascending=False))
    mk = pd.concat(tabs, ignore_index=True)
    top = mk[mk.logFC > 0].groupby("niche").head(50)
    top[["niche", "gene", "logFC", "p", "p_adj", "pct_in", "pct_out", "scores"]].round(
        {"logFC": 3, "pct_in": 1, "pct_out": 1, "scores": 2}).to_csv(os.path.join(out, "niche_markers_N1-N8.csv"), index=False)
    genes, used = [], set()
    for k in cats:
        g = [x for x in mk[(mk.niche == k) & (mk.logFC > 0)].gene if x not in used][:a.n_markers]
        used.update(g)
        genes += [(k, x) for x in g]
    gl = [x for _, x in genes]
    X = M[:, [list(gnames).index(g) for g in gl]]
    mean = np.array([X[nich == k].mean(0) for k in cats])
    frac = np.array([(X[nich == k] > 0).mean(0) for k in cats]) * 100
    rng_ = mean.max(0) - mean.min(0)
    scl = (mean - mean.min(0)) / np.where(rng_ > 0, rng_, 1)
    fig, ax = plt.subplots(figsize=(max(5.5, 0.15 * len(gl) + 1.6), 2.6))
    yy, xx = np.meshgrid(range(len(cats)), range(len(gl)), indexing="ij")
    sz = (frac / 100) * 48
    scat = ax.scatter(xx.ravel(), yy.ravel(), s=sz.ravel(), c=scl.ravel(), cmap="Reds", vmin=0, vmax=1, lw=0.2,
                      edgecolors="#777777")
    ax.set_xticks(range(len(gl))); ax.set_xticklabels(gl, rotation=90, fontsize=6.5, style="italic")
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(cats)
    ax.set_xlim(-0.7, len(gl) - 0.3); ax.set_ylim(len(cats) - 0.5, -0.5)
    start = 0
    for k in cats:
        nk = sum(1 for kk, _ in genes if kk == k)
        if nk:
            ax.axvspan(start - 0.5, start + nk - 0.5, color="#F4F4F4" if cats.index(k) % 2 else "white", zorder=0)
            ax.text(start + nk / 2 - 0.5, -0.75, k, ha="center", va="bottom", fontsize=7,
                    fontweight="bold" if k in ("N3", "N8") else "normal")
        start += nk
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    cb = fig.colorbar(scat, ax=ax, fraction=0.025, pad=0.01)
    cb.set_label("mean expression\n(scaled per gene)", fontsize=6.5); cb.ax.tick_params(labelsize=6.5)
    for p_ in (25, 50, 75):
        ax.scatter([], [], s=p_ / 100 * 48, c="#999999", label=f"{p_}%")
    ax.legend(title="% of cells\nexpressing", loc="upper left", bbox_to_anchor=(1.07, 0.35), frameon=False,
              fontsize=6.5, title_fontsize=6.5)
    ax.set_title("Spatial transcriptomics: top marker genes per niche (each niche vs all other cells, Wilcoxon)",
                 fontsize=8.5, loc="left", pad=14)
    save(fig, out, "figL_niche_markers_dotplot")
    plt.close(fig)
    return None, C is not None


# ---------------------------------------------------------------- Fig L3 boxes
def box_panels(df, feats, out, name, title):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    rng = np.random.default_rng(1)
    fig, axs = plt.subplots(1, len(feats), figsize=(1.9 * len(feats) + 0.5, 2.7))
    axs = np.atleast_1d(axs)
    stats = []
    for ax, (col, lab) in zip(axs, feats):
        groups = [df.loc[df.esc_2y == g, col].dropna() for g in (0, 1)]
        p = wilcox(*groups)
        stats.append({"feature": col, "n_MTE_no": len(groups[0]), "n_MTE_yes": len(groups[1]),
                      "median_MTE_no": groups[0].median(), "median_MTE_yes": groups[1].median(), "wilcoxon_p": p})
        bp = ax.boxplot([g.to_numpy() for g in groups], positions=[0, 1], widths=0.55, showfliers=False,
                        patch_artist=True, medianprops=dict(color="black", lw=1), whiskerprops=dict(lw=0.7),
                        capprops=dict(lw=0.7), boxprops=dict(lw=0.7))
        for patch, g in zip(bp["boxes"], (0, 1)):
            patch.set_facecolor(G_COL[g] + "33"); patch.set_edgecolor(G_COL[g])
        for g in (0, 1):
            sub = df[(df.esc_2y == g) & df[col].notna()]
            x = g + rng.uniform(-0.16, 0.16, len(sub))
            st = sub.On_steroids.to_numpy() == 1
            ax.scatter(x[st], sub[col][st], s=16, facecolors=G_COL[g], edgecolors=G_COL[g], lw=0.8, zorder=3)
            ax.scatter(x[~st], sub[col][~st], s=16, facecolors="white", edgecolors=G_COL[g], lw=0.8, zorder=3)
        ax.set_xticks([0, 1])
        ax.set_xticklabels([f"MTE no\n(n = {len(groups[0])})", f"MTE yes\n(n = {len(groups[1])})"])
        ax.set_title(f"{lab}\nWilcoxon {fmt_p(p)} (descriptive)", fontsize=7.5)
        ax.set_xlim(-0.6, 1.6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axs[-1].legend(handles=[Line2D([0], [0], marker="o", ls="", mfc="#555", mec="#555", ms=4.5, label="on steroids"),
                            Line2D([0], [0], marker="o", ls="", mfc="white", mec="#555", ms=4.5, label="steroid-free")],
                   loc="upper left", bbox_to_anchor=(1.0, 1.0), frameon=False)
    fig.suptitle(title, fontsize=8.5, x=0.02, ha="left", y=0.99)
    fig.tight_layout()
    save(fig, out, name)
    plt.close(fig)
    return pd.DataFrame(stats)


# ---------------------------------------------------------------- neighbourhood
def neighbourhood(cells, ab):
    from scipy.spatial import cKDTree
    rows = []
    for cid in ab.core_id.dropna():
        c = cells[cells.core_id == cid]
        r = {"core_id": cid}
        for nk in ("N3", "N8"):
            src = c[c.niche == nk][["x", "y"]].to_numpy()
            tree = cKDTree(src) if len(src) else None
            for lab, short in (("Mast_cell", "mast"), ("Tuft", "tuft")):
                q = c[c.label == lab][["x", "y"]].to_numpy()
                r[f"{short}_median_dist_to_{nk}_um"] = (np.median(tree.query(q)[0]) if tree is not None and len(q) else np.nan)
                r[f"n_{short}"] = len(q)
            r[f"n_{nk}"] = len(src)
        rows.append(r)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- within-niche genes
def niche_genes(ad, cells, ab, has_counts, out):
    genes = ad.var_names[~ad.var_names.str.match(CTRL_RX)]
    gi = np.flatnonzero(ad.var_names.isin(genes))
    X = ad.layers["counts"] if "counts" in ad.layers else ad.X
    for nk in ("N3", "N8"):
        prof, meta = [], []
        for _, r in ab.dropna(subset=["core_id"]).iterrows():
            sel = np.flatnonzero(((cells.core_id == r.core_id) & (cells.niche == nk)).to_numpy())
            if len(sel) < 20:
                continue
            M = X[sel][:, gi]
            if has_counts:
                v = np.asarray(M.sum(0)).ravel().astype(float)
                v = np.log1p(v / max(v.sum(), 1) * 1e4)
            else:
                v = np.asarray(M.mean(0)).ravel().astype(float)
            prof.append(v)
            meta.append((r.core_id, r.esc_2y, len(sel)))
        P = np.array(prof) if prof else np.zeros((0, len(gi)))
        g = np.array([m_[1] for m_ in meta])
        n0, n1 = int((g == 0).sum()), int((g == 1).sum())
        note(f"within-niche genes {nk}: cores with >= 20 {nk} cells: {len(meta)} (MTE no {n0}, MTE yes {n1})")
        res = pd.DataFrame({"gene": genes})
        res["n_cores_MTE_no"], res["n_cores_MTE_yes"] = n0, n1
        res["mean_log_MTE_no"] = P[g == 0].mean(0) if n0 else np.nan
        res["mean_log_MTE_yes"] = P[g == 1].mean(0) if n1 else np.nan
        res["diff_yes_minus_no"] = res.mean_log_MTE_yes - res.mean_log_MTE_no
        res["wilcoxon_p"] = [wilcox(P[g == 0, k], P[g == 1, k]) for k in range(len(genes))] if n0 and n1 else np.nan
        res["bh_q"] = bh(res.wilcoxon_p.to_numpy())
        res = res.sort_values(["wilcoxon_p", "diff_yes_minus_no"], na_position="last")
        res.round(4).to_csv(os.path.join(out, f"niche_genes_by_MTE_{nk}.csv"), index=False)


# ---------------------------------------------------------------- main
def main(argv=None):
    a = parse_args(argv)
    out = a.out_dir
    os.makedirs(out, exist_ok=True)
    OUT_DIR[0] = out
    setup_mpl()
    skip = {}
    for kv in filter(None, (s.strip() for s in a.skip_cores.split(","))):
        k, _, why = kv.partition(":")
        skip[k.strip()] = why.strip() or "excluded by inspection"

    note("== 1. biopsies")
    bio = load_biopsies(a)
    note("== 2. cores")
    m, qc, nancy = load_cores(a, bio)
    note("== 3. cells")
    ad, cells = load_cells(a)
    missing = set(m.core_id.dropna()) - set(cells.core_id)
    if missing:
        note(f"!! cores in the core table but not in the AnnData: {', '.join(sorted(missing))}")
    ab = core_table(cells, m[m.core_id.notna()][["core_id", "area_mm2"]])
    m = m.merge(ab, on="core_id", how="left")
    cols = ["MolRem", "core_id", "esc_2y", "On_steroids", "On_biologic", "Endo_Mayo", "score_z", "signature",
            "n_cells", "n_cells_h5ad", "area_mm2", "N3_pct", "N8_pct", "mast_per_mm2", "tuft_pct_epithelium",
            "tuft_pct_cells"]
    abund = m[cols].rename(columns={"esc_2y": "MTE", "On_steroids": "steroids", "On_biologic": "biologic",
                                    "Endo_Mayo": "eMayo", "score_z": "spatial_score_z"})
    abund.round(4).to_csv(os.path.join(out, "niche_abundance_per_core.csv"), index=False)
    have = m[m.n_cells_h5ad.notna()]
    note(f"per-core analyses: {len(have)} biopsies / cores ({int((have.esc_2y == 1).sum())} MTE)")

    note("== 4. representative cores")
    cand = pick_cores(m[m.n_cells_h5ad.notna()], skip)
    ct = cand[["group", "MolRem", "core_id", "Endo_Mayo", "On_steroids", "On_biologic", "score_z", "median_group_eMayo01",
               "median_group_all", "dist_to_median", "n_cells", "eMayo_0_1", "rank_in_group", "chosen_main", "chosen_supp",
               "skipped_reason"]].rename(columns={"Endo_Mayo": "eMayo", "On_steroids": "steroids", "On_biologic": "biologic",
                                                   "score_z": "spatial_score_z"})
    ct.round(3).to_csv(os.path.join(out, "candidate_cores.csv"), index=False)
    with pd.option_context("display.width", 200, "display.max_columns", 30):
        print(ct[ct.eMayo_0_1].round(2).to_string(index=False))
    main_rows = [r for _, r in cand[cand.chosen_main].sort_values("esc_2y").iterrows()]
    supp_rows = [r for _, r in cand[cand.chosen_supp].sort_values(["esc_2y", "dist_to_median"]).iterrows()]
    note("chosen (main): " + "; ".join(f"{G_NAME[r.esc_2y]} {r.core_id} (MolRem {r.MolRem})" for r in main_rows))
    note("chosen (supp): " + "; ".join(f"{G_NAME[r.esc_2y]} {r.core_id}" for r in supp_rows))

    note("== Fig K")
    if main_rows:
        ins = draw_maps(cells, main_rows, ab, out, "figK_core_maps", inset=True)
        if ins:
            draw_inset(cells, ins[0], ins[1], out)
        else:
            note("no N3 inset (fewer than 5 N3 cells in the MTE-yes core)")
    if supp_rows:
        draw_maps(cells, supp_rows, ab, out, "figK_core_maps_supp", inset=False)

    note("== Fig L1 composition")
    composition(cells, qc, nancy, out)

    note("== Fig L2 markers")
    _, has_counts = markers(ad, cells, a, out)

    note("== Fig L3 abundance by MTE")
    st = box_panels(have, [("N3_pct", "Niche N3 (% of cells)"), ("N8_pct", "Niche N8 (% of cells)"),
                           ("mast_per_mm2", "Mast cells (per mm²)"), ("tuft_pct_epithelium", "Tuft cells (% of epithelium)")],
                    out, "figL_niche_abundance_by_MTE",
                    f"Spatial transcriptomics, CDC + CDC-like biopsies (one core per biopsy, n = {len(have)})")
    note("abundance by MTE:\n" + st.round(4).to_string(index=False))

    note("== neighbourhood")
    nb = neighbourhood(cells, have[["core_id"]])
    nb = have[["MolRem", "core_id", "esc_2y", "On_steroids"]].merge(nb, on="core_id")
    nb.round(2).to_csv(os.path.join(out, "neighbourhood_per_core.csv"), index=False)
    st2 = box_panels(nb, [("mast_median_dist_to_N3_um", "Mast cell → nearest N3 cell (µm)"),
                          ("mast_median_dist_to_N8_um", "Mast cell → nearest N8 cell (µm)"),
                          ("tuft_median_dist_to_N3_um", "Tuft cell → nearest N3 cell (µm)"),
                          ("tuft_median_dist_to_N8_um", "Tuft cell → nearest N8 cell (µm)")],
                     out, "figL_neighbourhood_by_MTE",
                     "Spatial transcriptomics: median distance per core (cores without N3 / mast / tuft cells left out)")
    note("neighbourhood by MTE:\n" + st2.round(4).to_string(index=False))

    note("== within-niche genes by MTE")
    niche_genes(ad, cells, have, has_counts, out)

    import importlib.metadata as md
    vers = []
    for pkg in ("numpy", "pandas", "scipy", "matplotlib"):
        try:
            vers.append(f"{pkg} {md.version(pkg)}")
        except Exception:
            pass
    note("software: python " + sys.version.split()[0] + ", " + ", ".join(vers) +
         "; scanpy / squidpy not used (marker Wilcoxon = scipy rank-sum, one niche vs rest, "
         "tie-corrected normal approximation, BH; neighbourhood = nearest-neighbour distances, scipy cKDTree)")
    with open(os.path.join(out, "fig3_row3_notes.txt"), "w") as f:
        f.write("\n".join(NOTES) + "\n")
    print(f"\nDone -> {out}")


if __name__ == "__main__":
    main()
