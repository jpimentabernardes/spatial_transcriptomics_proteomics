#!/usr/bin/env python
"""06b_uc_fig3_brief2.py -- UC biopsy spatial transcriptomics, Brief 2: revised panel K,
Supplementary N3 figure, niches / cell-type features vs outcomes, single feature vs signature.
With the Brief 3 section 1 fixes: hosp / surgery joined on the MolRem number (stops if < 95% match),
log1p(x) for % / per-mm2 features in every logistic model, constant features left out, no steroid-free
panel, N3 figure without title and with panel C full width (legend 7 pt) + a 75th-percentile inflamed row.
06c_uc_fig3_brief3.py runs these steps and the Brief 3 panels in one go.

All Brief 1 definitions are taken unchanged from 06_uc_fig3_spatial_panels.py (imported):
the 28 CDC + CDC-like biopsies (8 MTE; stops otherwise), core QC (area >= 0.1 mm2, >= 500 cells),
one core per biopsy = the QC core with most cells, statistics per core / biopsy (never per cell),
the palette mapping and the representative-core rule of panel K.

Inputs: the same as 06_uc_fig3_spatial_panels.py, plus
  --outcomes      spatial_outcomes_per_biopsy.csv (made on the laptop, Brief 2 section 1)
  --markers-csv   niche_markers_N1-N8.csv of the Brief 1 run (for panel E; recomputed if missing)

    python 06b_uc_fig3_brief2.py --export-dir <project>/data/export/06uc_fig3 \\
        --cdc-scores 10f_CDCgroup_locked_scores_Xenium.csv \\
        --biopsy-features spatial_features_per_biopsy.csv \\
        --core-features <project>/tables/05uc_core_features.csv \\
        --outcomes spatial_outcomes_per_biopsy.csv \\
        --markers-csv fig3_row3/niche_markers_N1-N8.csv --out-dir fig3_brief2

OUTPUT (out-dir)
  figK_core_maps_v2.png/.pdf, figK_core_maps_v2_supp.png/.pdf
  suppN3_inflamed_vs_noninflamed.png/.pdf, suppN3_candidate_cores.csv, suppN3_per_core.csv
  niche_outcome_heatmap.png/.pdf, niche_outcome_stats.csv
  feature_outcome_heatmap.png/.pdf, feature_outcome_stats.csv
  single_feature_vs_signature_AUC.png/.pdf, single_feature_AUC.csv
  fig3_brief2_notes.txt

Patient_ID is used only to cluster standard errors; it is never written to any output.
Nothing here names or marks the genes of the 17-gene CDC signature; a CDC score is never
computed from the spatial panel (CDC_score is the bulk score per biopsy, used as a number).
"""

import argparse
import glob
import importlib.util
import os
import re
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("fig3", os.path.join(HERE, "06_uc_fig3_spatial_panels.py"))
f3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(f3)
note, stop, key, as_num, bh, fmt_p, signed = f3.note, f3.stop, f3.key, f3.as_num, f3.bh, f3.fmt_p, f3.signed

N3_COL, N8_COL = "#C96A12", "#7A4FB0"
G_COL, G_NAME = f3.G_COL, f3.G_NAME
ZERO_GREY = "#E3E3E3"
ALLOWED_GENES = {"KRT7", "CXCL1", "SLC6A14"}
NICHES = [f"N{k}" for k in range(1, 9)]
GROUP_LEVELS = ["CDC", "CDC-like", "non-CDC-like"]
N_PERM = 2000


def make_parser(doc=None):
    p = argparse.ArgumentParser(description=doc or __doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--export-dir", required=True)
    p.add_argument("--cdc-scores", required=True)
    p.add_argument("--biopsy-features", required=True)
    p.add_argument("--core-features", required=True)
    p.add_argument("--outcomes", default=None,
                   help="spatial_outcomes_per_biopsy.csv (Brief 2 section 1, made on the laptop). Without it the "
                        "outcome table is built here from --biopsy-features + --cdc-scores; only hosp / surgery "
                        "(hs, hs_L1) then stay empty, because they come from the clinical file")
    p.add_argument("--clinical", default=None,
                   help="UCbiopsy_Spatial_Metadata_Endpoint.csv: only Study.ID (MolRem_<n>) and the hospitalisation / "
                        "surgery columns are read, to make hs / hs_L1 as in Brief 2 section 1")
    p.add_argument("--markers-csv", default=None, help="niche_markers_N1-N8.csv of the Brief 1 run")
    p.add_argument("--out-dir", default="fig3_brief2")
    p.add_argument("--main-cores", default="A_4m,A_3k",
                   help="panel K cores (MTE no, MTE yes); checked against the Brief 1 rule")
    p.add_argument("--skip-cores", default="", help='"CORE:reason,..." -- also used for the N3 representative cores')
    p.add_argument("--expect", default="28,8")
    p.add_argument("--min-area", type=float, default=0.1)
    p.add_argument("--min-cells", type=int, default=500)
    p.add_argument("--n-perm", type=int, default=N_PERM)
    p.add_argument("--seed", type=int, default=0)
    # used by the imported Brief 1 loaders
    p.add_argument("--label-col", default=None)
    p.add_argument("--niche-col", default=None)
    p.add_argument("--core-col", default="core_id")
    p.add_argument("--nancy-col", default=None)
    return p


def parse_args(argv=None):
    return make_parser().parse_args(argv)


# ---------------------------------------------------------------- style
def setup_font():
    """Arial from ~/.fonts (copied from the Mac) if there, else the Brief 1 fallback."""
    from matplotlib import font_manager
    found = []
    for d in ("~/.fonts", "~/.local/share/fonts", "~/fonts"):
        found += glob.glob(os.path.join(os.path.expanduser(d), "Arial*.ttf"))
    for f in found:
        font_manager.fontManager.addfont(f)
    if found:
        note(f"Arial added from {os.path.dirname(found[0])} ({len(found)} file(s)); matplotlib font list refreshed in memory")
    f3.setup_mpl()


def save(fig, out, name):
    fig.savefig(os.path.join(out, name + ".png"), dpi=400, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(out, name + ".pdf"), dpi=400, bbox_inches="tight", facecolor="white")


def clean_axes(ax, keep=("left", "bottom")):
    for s in ("top", "right", "left", "bottom"):
        if s not in keep:
            ax.spines[s].set_visible(False)


# ---------------------------------------------------------------- statistics
def auc(x, y):
    """P(x of a y == 1 case > x of a y == 0 case), ties 1/2."""
    from scipy.stats import rankdata
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[ok], y[ok].astype(int)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(x)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def auc_perm(x, y, n_perm, rng):
    """AUC + two-sided permutation p on |AUC - 0.5| (label permutations)."""
    from scipy.stats import rankdata
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~np.isnan(x) & ~np.isnan(y)
    x, y = x[ok], y[ok].astype(int)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    if n1 == 0 or n0 == 0 or np.ptp(x) == 0:
        return np.nan, np.nan, n1 + n0, n1
    r = rankdata(x)
    obs = (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    perm = np.array([rng.permutation(y) for _ in range(n_perm)])
    a = ((perm * r).sum(1) - n1 * (n1 + 1) / 2) / (n1 * n0)
    p = (1 + np.sum(np.abs(a - 0.5) >= abs(obs - 0.5) - 1e-12)) / (n_perm + 1)
    return float(obs), float(p), n1 + n0, n1


def logit_cluster(y, X, groups):
    """Logistic regression (Newton) with cluster-robust SE (sandwich, small-sample factor
    G/(G-1) x (N-1)/(N-K), as Stata). Returns beta, se, converged."""
    from scipy.special import expit
    n, k = X.shape
    b = np.zeros(k)
    conv = False
    for _ in range(100):
        p = expit(X @ b)
        W = p * (1 - p)
        H = (X * W[:, None]).T @ X
        try:
            step = np.linalg.solve(H, X.T @ (y - p))
        except np.linalg.LinAlgError:
            break
        b = b + step
        if np.max(np.abs(step)) < 1e-9:
            conv = True
            break
    if not conv or np.max(np.abs(b)) > 15:
        return np.full(k, np.nan), np.full(k, np.nan), False
    p = expit(X @ b)
    H = (X * (p * (1 - p))[:, None]).T @ X
    bread = np.linalg.inv(H)
    U = X * (y - p)[:, None]
    g = pd.factorize(groups)[0]
    G = g.max() + 1
    Ug = np.zeros((G, k))
    np.add.at(Ug, g, U)
    meat = Ug.T @ Ug
    c = G / (G - 1) * (n - 1) / (n - k) if G > 1 and n > k else 1.0
    V = c * bread @ meat @ bread
    return b, np.sqrt(np.clip(np.diag(V), 0, None)), True


def spearman(x, y):
    from scipy.stats import spearmanr
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~np.isnan(x) & ~np.isnan(y)
    if ok.sum() < 5 or np.ptp(x[ok]) == 0 or np.ptp(y[ok]) == 0:
        return np.nan, np.nan, int(ok.sum())
    r = spearmanr(x[ok], y[ok])
    return float(r.correlation), float(r.pvalue), int(ok.sum())


# ---------------------------------------------------------------- data
def build_outcomes(a):
    """Brief 2 section 1 without the clinical file: spatial_features_per_biopsy.csv + the 10f groups."""
    sf = pd.read_csv(a.biopsy_features)
    grp = pd.read_csv(a.cdc_scores)
    for d in (sf, grp):
        d["MolRem"] = d["MolRem"].map(key)
    keep = [c for c in ("MolRem", "Patient_ID", "Endo_Mayo", "Nancy", "Prior_biologics", "On_steroids", "On_biologic",
                        "esc_2y", "y_L1", "CDC_score") if c in sf]
    gcol = next((c for c in grp.columns if re.search("group", c, re.I)), None)
    if gcol is None or "signature" not in grp:
        stop(f"{a.cdc_scores} needs a Group and a signature column to build the outcome table")
    o = sf[keep].merge(grp[["MolRem", gcol, "signature"]].rename(columns={gcol: "Group"}), on="MolRem", how="left")
    if "CDC_score" in o:
        o.loc[o.Group.isna() & o.CDC_score.notna(), "Group"] = "non-CDC-like"
    if a.clinical:
        hs = clinical_hs(a.clinical)
        # join on the number only ("MolRem_211" / "MolRem211" / "211" / 211.0 -> "211") on both sides
        o["_num"] = o.MolRem.map(molnum)
        hs["_num"] = hs.MolRem.map(molnum)
        o = o.merge(hs.drop(columns="MolRem"), on="_num", how="left").drop(columns="_num")
        n, k = len(o), int(o.hs_known.notna().sum())
        mt = o[o.hs_known.notna()]
        note(f"outcome table built from {os.path.basename(a.biopsy_features)} + {os.path.basename(a.cdc_scores)} + "
             f"hs / hs_L1 from {os.path.basename(a.clinical)} (Brief 2 section 1), joined on the MolRem number: "
             f"{k} of {n} biopsies matched ({100 * k / max(n, 1):.1f}%); among them hs {int(np.nansum(mt.hs))} events / "
             f"{int((mt.hs == 0).sum())} without / {int(mt.hs.isna().sum())} unknown, hs_L1 {int(np.nansum(mt.hs_L1))} events")
        if k < 0.95 * n:
            ex_o = sorted(set(re.sub(r"\d", "9", str(v)) for v in o.MolRem.dropna()))[:3]
            stop(f"only {k} of {n} biopsies found in the clinical file (< 95%); MolRem formats in the biopsy table: {ex_o}")
        o = o.drop(columns="hs_known")
    else:
        o["hs"], o["hs_L1"] = np.nan, np.nan
        note(f"outcome table built from {os.path.basename(a.biopsy_features)} + {os.path.basename(a.cdc_scores)} "
             "(as Brief 2 section 1, without the clinical file): hs / hs_L1 not available -> those two columns stay empty")
    return o


def molnum(v):
    """The MolRem number as a string without leading zeros: 'MolRem_211' / 'MolRem211' / '211' / 211.0 -> '211'."""
    if pd.isna(v):
        return np.nan
    s = str(v).strip()
    s = s[:-2] if re.fullmatch(r"\d+\.0", s) else s
    m = re.search(r"\d+", s)
    return str(int(m.group(0))) if m else np.nan


def clinical_hs(path):
    """hs / hs_L1 per MolRem, exactly as the R code of Brief 2 section 1. Reads only the key and the
    hospitalisation / surgery columns; nothing of this file is written anywhere."""
    first = open(path, encoding="utf-8-sig").readline()
    sep = ";" if first.count(";") > first.count(",") else ","
    hdr = pd.read_csv(path, sep=sep, nrows=0, encoding="utf-8-sig").columns
    def col(*pats):
        for pt in pats:
            hit = [c for c in hdr if re.fullmatch(pt, c)]
            if hit:
                return hit[0]
        stop(f"{os.path.basename(path)}: no column matching {pats}")
    c_id = next((c for c in hdr if c in ("Molrem_number", "MolRem")), None) or col(r"Study[._ ]ID")
    c_h, c_s = col(r"Hospitalisation_due_to_IBD"), col(r"IBD_surgery")
    c_hm = col(r"Time_Till_Hospitalisation.*Months.*")
    c_sm = col(r"Months_till_Surgery")
    d = pd.read_csv(path, sep=sep, usecols=[c_id, c_h, c_s, c_hm, c_sm], encoding="utf-8-sig", dtype=str)
    d["MolRem"] = d[c_id].astype(str).str.strip().str.replace(r"^MolRem[_ ]?", "", regex=True, case=False).map(key)
    d = d[d[c_id].notna() & d.MolRem.str.fullmatch(r"\d+").fillna(False)]
    d = d.drop_duplicates("MolRem")
    h, sg = d[c_h].str.strip(), d[c_s].str.strip()
    hs = np.where((h == "Yes") | (sg == "Yes"), 1.0, np.where((h == "No") & (sg == "No"), 0.0, np.nan))
    hm = pd.to_numeric(d[c_hm], errors="coerce").to_numpy()
    sm = pd.to_numeric(d[c_sm], errors="coerce").to_numpy()
    with np.errstate(all="ignore"):
        mon = np.fmin(hm, sm)                       # pmin(na.rm = TRUE)
    mon = np.where(hs == 1, mon, np.nan)
    hs_l1 = np.where((hs == 1) & (np.isnan(mon) | (mon < 1)), np.nan, hs)
    out = pd.DataFrame({"MolRem": d.MolRem.to_numpy(), "hs": hs, "hs_L1": hs_l1, "hs_known": 1})
    note(f"clinical file: {len(out)} MolRem biopsies (key column '{c_id}'); hs: {int(np.nansum(hs))} events, "
         f"{int(np.sum(hs == 0))} without, {int(np.isnan(hs).sum())} unknown; hs_L1 events {int(np.nansum(hs_l1))} "
         f"({int(np.sum((hs == 1) & np.isnan(hs_l1)))} events in month 0 / without a month removed)")
    return out


def load_outcomes(path, bio28, a=None):
    o = pd.read_csv(path) if path else build_outcomes(a)
    path = path or "the built outcome table"
    if "MolRem" not in o:
        stop(f"no MolRem column in {path}")
    o["MolRem"] = o["MolRem"].map(key)
    if o.MolRem.duplicated().any():
        stop(f"MolRem not unique in {path}")
    for c in ("esc_2y", "y_L1", "hs", "hs_L1", "Endo_Mayo", "Nancy", "On_steroids", "CDC_score", "signature"):
        if c in o:
            o[c] = as_num(o[c])
    need = ["esc_2y", "y_L1", "hs", "hs_L1", "Endo_Mayo", "CDC_score", "Group", "signature", "Patient_ID"]
    miss = [c for c in need if c not in o]
    if miss:
        stop(f"{path} lacks columns {miss}")
    g = o.Group.astype(str).str.strip().str.lower().str.replace(r"[\s_]+", "-", regex=True)
    o["Group"] = np.select([g == "cdc", g.isin(["cdc-like", "cdclike"]), g.isin(["non-cdc-like", "noncdc-like", "non-cdclike"])],
                           GROUP_LEVELS, None)
    o["cluster"] = o.Patient_ID.astype(str).where(o.Patient_ID.notna(), "MolRem_" + o.MolRem.astype(str))
    note(f"outcomes: {len(o)} biopsies; Group {o.Group.value_counts(dropna=False).to_dict()}; "
         f"{o.Patient_ID.nunique()} patients (Patient_ID used only for clustered SE)")
    note("  MTE x hosp/surgery:\n" + pd.crosstab(o.esc_2y, o.hs, dropna=False).to_string())
    # Brief 1's 28 must be the CDC + CDC-like biopsies of this table
    in28 = set(bio28.MolRem)
    cdc = set(o.MolRem[o.Group.isin(["CDC", "CDC-like"]) & o.esc_2y.notna()])
    if in28 - cdc:
        stop(f"{len(in28 - cdc)} of the 28 biopsies are not CDC / CDC-like with esc_2y in the outcome table")
    if cdc - in28:
        note(f"!! {len(cdc - in28)} CDC / CDC-like biopsies with esc_2y in the outcome table are not among the 28 "
             "(no steroid / biologic data or not in the 10f file) -- they stay in the 'all QC cores' analyses")
    chk = bio28.merge(o[["MolRem", "esc_2y", "signature"]], on="MolRem", suffixes=("", "_o"))
    if (chk.esc_2y != chk.esc_2y_o).any():
        stop("esc_2y differs between the outcome table and the Brief 1 inputs for the 28 biopsies")
    if np.nanmax(np.abs(chk.signature.astype(float) - chk.signature_o)) > 1e-6:
        note("!! 'signature' differs between the outcome table and the 10f file -- the 10f value is used for the 28")
    return o


def core_level(cells, qc, nancy_col, outc):
    """One row per QC core (all of them): niche %, tuft / mast, Nancy (TMA), biopsy outcomes."""
    ab = f3.core_table(cells, qc[["core_id", "area_mm2"]])
    ab = ab[ab.n_cells_h5ad.notna()].copy()
    gone = sorted(set(qc.core_id) - set(ab.core_id))
    if gone:
        note(f"{len(gone)} QC cores have no cells in the export (tonsil / lymph node or not UC): {', '.join(gone[:12])}")
    cc = cells[cells.core_id.isin(ab.core_id)]
    n3n = cc[cc.niche == "N3"].groupby("core_id").size()
    ab["n_N3"] = ab.core_id.map(n3n).fillna(0).astype(int)
    q = qc.set_index("core_id")
    ab["MolRem"] = ab.core_id.map(q.patient_id)
    ab["n_cells"] = ab.core_id.map(q.n_cells)
    ab["area_mm2"] = ab.core_id.map(q.area_mm2)
    ab["nancy_tma"] = pd.to_numeric(ab.core_id.map(q[nancy_col]), errors="coerce") if nancy_col else np.nan
    ab = ab.merge(outc.drop(columns=[c for c in ("Nancy",) if c in outc]), on="MolRem", how="left")
    note(f"all QC cores with cells: {len(ab)} cores from {ab.MolRem.nunique()} biopsies; with an outcome row: "
         f"{int(ab.esc_2y.notna().sum())} cores; Nancy (TMA) given: {int(ab.nancy_tma.notna().sum())}")
    return ab


# ---------------------------------------------------------------- maps
def label_order(cells_sub):
    """Labels present, grouped by lineage, most frequent first."""
    vc = cells_sub.label.value_counts()
    out = []
    for lin in ("epithelial", "immune", "stromal", "other"):
        labs = [l for l in vc.index if f3.lineage(l) == lin]
        if labs:
            out.append((lin, labs))
    return out


def colour_of(lab):
    return "#CCCCCC" if lab.lower().startswith("unclear") else f3.label_colour(lab)


def axes_in(fig, x, y, w, h):
    """Axes placed in inches (lower-left x, y; width, height)."""
    W, H = fig.get_size_inches()
    return fig.add_axes([x / W, y / H, w / W, h / H])


def spec_hl(spec):
    """Highlight groups of a map column: [(name, 'label' | 'niche', [keys], colour), ...]."""
    if spec["kind"] == "niche":
        return [(spec["title"], "niche", [spec["key"]], spec["colour"])]
    if spec["kind"] == "label":
        return [(spec["title"], "label", [spec["key"]], spec["colour"])]
    return spec.get("hl", [])


def is_hit(c, kind, keys):
    return (c.niche.isin(keys) if kind == "niche" else c.label.isin(keys)).to_numpy()


def is_epi(c):
    return (c.compartment == "Epithelium").to_numpy() if "compartment" in c else c.label.map(f3.lineage).eq("epithelial").to_numpy()


def block_size(rows, cols, pw, label_w, row_titles=False):
    """Width / height (in) of a map block: column titles, rows of panels, colour bars / mini-legends underneath."""
    under = any(c["kind"] == "gene" or len(spec_hl(c)) > 1 for c in cols)
    rt = 0.2 if row_titles else 0.0
    return label_w + len(cols) * pw, 0.26 + len(rows) * (pw + rt) + (0.42 if under else 0.04)


def map_block(fig, cells, rows, cols, x0, y0, pw, label_w=1.05, gene_counts=None, fs=7, row_titles=False,
              zoom_w=300):
    """Core maps drawn into `fig`, block's lower-left corner at (x0, y0) inches.
    rows: dict(core_id, label, colour, ann={column key: text}, zoom=(x, y) of the zoom window)
    cols: dict(kind = celltype | niche | label | multi | gene | zoom, key, title, colour, hl=[...])
    Highlighted cells are drawn on top of the other cells (#F0F0F0) and slightly larger."""
    import matplotlib.colors as mcolors
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle
    sub = cells[cells.core_id.isin([r["core_id"] for r in rows])]
    spans = [max(np.ptp(sub.x[sub.core_id == r["core_id"]]), np.ptp(sub.y[sub.core_id == r["core_id"]])) for r in rows]
    half = max(spans) / 2 + 30
    nr, nc = len(rows), len(cols)
    bw, bh = block_size(rows, cols, pw, label_w, row_titles)
    under = bh - 0.26 - nr * (pw + (0.2 if row_titles else 0))
    side = pw - 0.04
    ppu = side * 72 / (2 * half)                      # points per µm, full core
    s_bg, s_fg = max((7 * ppu) ** 2, 0.05), max((10 * ppu) ** 2, 0.5)
    s_ct = max((8 * ppu) ** 2, 0.3)
    ppz = side * 72 / zoom_w                          # points per µm, zoom window
    vmax = {}
    if gene_counts is not None:
        for g, v in gene_counts.items():
            nz = v[sub.index][v[sub.index] > 0]
            vmax[g] = max(float(np.percentile(nz, 99)), 1.0) if len(nz) else 1.0
    seq = mcolors.LinearSegmentedColormap.from_list("seq", ["#fcd5bf", "#f08a5d", "#c0392b", "#5e0d0d"])
    axs = np.empty((nr, nc), dtype=object)
    for i, r in enumerate(rows):
        c = sub[sub.core_id == r["core_id"]]
        cx, cy = (c.x.min() + c.x.max()) / 2, (c.y.min() + c.y.max()) / 2
        yb = y0 + under + (nr - 1 - i) * (pw + (0.2 if row_titles else 0))
        for j, spec in enumerate(cols):
            ax = axes_in(fig, x0 + label_w + j * pw + 0.02, yb + 0.02, side, side)
            axs[i, j] = ax
            k = spec["kind"]
            if k == "celltype":
                ax.scatter(c.x, c.y, s=s_ct, c=c.label.map(colour_of).to_numpy(), lw=0, rasterized=True)
            elif k in ("niche", "label", "multi"):
                hits = [is_hit(c, kd, keys) for _, kd, keys, _ in spec_hl(spec)]
                anyhit = np.any(hits, axis=0)
                ax.scatter(c.x[~anyhit], c.y[~anyhit], s=s_bg, c=f3.BG, lw=0, rasterized=True)
                for h, (_, _, _, col) in zip(hits, spec_hl(spec)):
                    ax.scatter(c.x[h], c.y[h], s=s_fg, c=col, lw=0, rasterized=True, zorder=3)
            elif k == "gene":
                v = gene_counts[spec["key"]][c.index]
                z = (v <= 0).to_numpy()
                ax.scatter(c.x[z], c.y[z], s=s_bg, c=ZERO_GREY, lw=0, rasterized=True)
                o = np.argsort(v[~z].to_numpy())
                spec["_sc"] = ax.scatter(c.x[~z].to_numpy()[o], c.y[~z].to_numpy()[o], s=s_fg, c=v[~z].to_numpy()[o],
                                         cmap=seq, vmin=1, vmax=vmax[spec["key"]], lw=0, rasterized=True)
            elif k == "zoom":
                zx, zy = r["zoom"]
                cz = c[c.x.between(zx, zx + zoom_w) & c.y.between(zy, zy + zoom_w)]
                zhl = r.get("zoom_hl") or spec_hl(spec)      # a row can highlight its own cell types in the zoom
                hits = [is_hit(cz, kd, keys) for _, kd, keys, _ in zhl]
                anyhit = np.any(hits, axis=0) if hits else np.zeros(len(cz), bool)
                ep = is_epi(cz) & ~anyhit
                rest = ~ep & ~anyhit
                ax.scatter(cz.x[rest], cz.y[rest], s=(7 * ppz) ** 2, c=f3.BG, lw=0, rasterized=True)
                ax.scatter(cz.x[ep], cz.y[ep], s=(7 * ppz) ** 2, c="#D2D2D2", lw=0, rasterized=True)
                for h, (_, _, _, col) in zip(hits, zhl):
                    ax.scatter(cz.x[h], cz.y[h], s=(9 * ppz) ** 2, c=col, lw=0, rasterized=True, zorder=3)
            if k == "zoom":
                zx, zy = r["zoom"]
                ax.set_xlim(zx, zx + zoom_w)
                ax.set_ylim(zy + zoom_w, zy)
                for s_ in ax.spines.values():
                    s_.set_linewidth(0.8)
                    s_.set_color("#333")
                ax.plot([zx + 0.05 * zoom_w, zx + 0.05 * zoom_w + 100], [zy + 0.94 * zoom_w] * 2, color="black", lw=1.4,
                        solid_capstyle="butt")
                ax.text(zx + 0.05 * zoom_w + 50, zy + 0.895 * zoom_w, "100 µm", ha="center", va="bottom", fontsize=fs - 1)
            else:
                ax.set_xlim(cx - half, cx + half)
                ax.set_ylim(cy + half, cy - half)
                for s_ in ax.spines.values():
                    s_.set_visible(False)
            ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([])
            txt = r.get("ann", {}).get(spec.get("key") or k)
            if txt:
                ax.text(0.02, 0.98, txt, transform=ax.transAxes, va="top", ha="left", fontsize=fs - 0.5,
                        bbox=dict(fc="white", ec="none", alpha=0.8, pad=0.8), zorder=5)
            if i == 0:
                single = spec_hl(spec)
                tc = single[0][3] if len(single) == 1 else "black"
                ty = 1.0 + (0.24 if row_titles else 0.04) / side
                ax.text(0.5, ty, spec["title"], transform=ax.transAxes, ha="center", va="bottom", fontsize=fs + 0.5,
                        color=tc, fontweight="bold")
            if j == 0 and k != "zoom":
                L = 200
                xs, ys = cx - half + 0.06 * half, cy + half - 0.06 * half
                ax.plot([xs, xs + L], [ys, ys], color="black", lw=1.4, solid_capstyle="butt")
                ax.text(xs + L / 2, ys - 0.03 * half, "200 µm", ha="center", va="bottom", fontsize=fs - 1)
        # the zoom window, outlined on the cell-type map of the same row
        zj = [j for j, s_ in enumerate(cols) if s_["kind"] == "zoom"]
        if zj and r.get("zoom") is not None:
            for j, s_ in enumerate(cols):
                if s_["kind"] == "celltype":
                    axs[i, j].add_patch(Rectangle(r["zoom"], zoom_w, zoom_w, fill=False, ec="black", lw=0.8, zorder=6))
        if row_titles:
            axs[i, 0].text(0.0, 1.02, r["label"], transform=axs[i, 0].transAxes, ha="left", va="bottom",
                           fontsize=fs + 0.5, color=r.get("colour", "black"), fontweight="bold")
        else:
            axs[i, 0].text(-0.05, 0.5, r["label"], transform=axs[i, 0].transAxes, ha="right", va="center", fontsize=fs,
                           color=r.get("colour", "black"), fontweight="bold", linespacing=1.3)
    # under the bottom row: colour bars (gene columns, shared between rows) or mini-legends (multi columns)
    for j, spec in enumerate(cols):
        xl = x0 + label_w + j * pw
        if spec["kind"] == "gene" and "_sc" in spec:
            cax = axes_in(fig, xl + 0.18, y0 + under - 0.16, pw - 0.36, 0.07)
            cb = fig.colorbar(spec["_sc"], cax=cax, orientation="horizontal")
            cb.set_label(f"{spec['key']} transcripts per cell (grey = 0)", fontsize=fs - 1)
            cb.ax.tick_params(labelsize=fs - 1, length=2)
        elif len(spec_hl(spec)) > 1:
            lax = axes_in(fig, xl, y0, pw, under - 0.02)
            lax.axis("off")
            hs_ = [Line2D([], [], ls="", marker="o", ms=4, mfc=col, mec="none", label=nm) for nm, _, _, col in spec_hl(spec)]
            if spec["kind"] == "zoom":
                hs_ += [Line2D([], [], ls="", marker="o", ms=4, mfc="#D2D2D2", mec="none", label="other epithelium"),
                        Line2D([], [], ls="", marker="o", ms=4, mfc=f3.BG, mec="#CCCCCC", mew=0.3, label="other cells")]
            lax.legend(handles=hs_, loc="upper center", frameon=False, fontsize=fs - 0.5, ncol=2 if len(hs_) > 4 else 1,
                       handletextpad=0.2, labelspacing=0.2, columnspacing=0.6, borderaxespad=0)
    return axs


def celltype_legend(fig, sub, x, y_top, fs=7, max_w=7.0, vertical=False):
    """'Called cell types' legend, one block per lineage (bold title). Horizontal: blocks side by side,
    wrapping to a new line at max_w inches. Returns the height used (in)."""
    from matplotlib.lines import Line2D
    W, H = fig.get_size_inches()
    rend = fig.canvas.get_renderer()
    cx, cy, line_h, used = x, y_top, 0.0, 0.0
    names = {"epithelial": "Epithelial", "immune": "Immune", "stromal": "Stromal", "other": "Other / unclear"}
    for lin, labs in label_order(sub):
        hs = [Line2D([], [], ls="", marker="o", ms=4.5, mfc=colour_of(l), mec="none", label=l.replace("_", " "))
              for l in labs]
        per_col = 30 if vertical else 9
        ncol = max(1, int(np.ceil(len(hs) / per_col)))

        def put(px, py):
            lg = fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(px / W, py / H), frameon=False, fontsize=fs,
                            title=names[lin], title_fontsize=fs, ncol=ncol, handletextpad=0.2, labelspacing=0.25,
                            columnspacing=0.8, borderaxespad=0, borderpad=0)
            lg.get_title().set_fontweight("bold")
            lg._legend_box.align = "left"
            bb = lg.get_window_extent(rend)
            return lg, bb.width / fig.dpi, bb.height / fig.dpi
        lg, w, h = put(cx, cy)
        if vertical:
            cy -= h + 0.08
            used = y_top - cy
            continue
        if cx + w > x + max_w and cx > x:
            lg.remove()
            cx, cy = x, cy - line_h - 0.1
            line_h = 0.0
            lg, w, h = put(cx, cy)
        cx += w + 0.25
        line_h = max(line_h, h)
        used = y_top - cy + line_h
    return used


def draw_grid(cells, rows, cols, out, name, gene_counts=None, header=None, footer=None, legend=True, pw=1.72,
              label_w=1.05, row_titles=False, fs=7, extra_save=None):
    """Stand-alone map figure: map block + cell-type legend on the right + header / footer lines."""
    import matplotlib.pyplot as plt
    bw, bh = block_size(rows, cols, pw, label_w, row_titles)
    leg_w = 2.0 if legend else 0.1
    foot = footer.split("\n") if footer else []
    hdr_h = 0.3 if header else 0.05
    foot_h = 0.06 + 0.15 * len(foot)
    gap = 0.15 + (0.35 if cols and len(spec_hl(cols[-1])) > 1 else 0)   # room for a mini-legend under the last column
    W, H = bw + leg_w + gap, bh + hdr_h + foot_h
    fig = plt.figure(figsize=(W, H))
    map_block(fig, cells, rows, cols, 0.05, foot_h, pw, label_w=label_w, gene_counts=gene_counts, fs=fs,
              row_titles=row_titles)
    if legend:
        sub = cells[cells.core_id.isin([r["core_id"] for r in rows])]
        celltype_legend(fig, sub, 0.05 + bw + gap, H - hdr_h - 0.02, fs=fs - 1, vertical=True)
    if header:
        fig.text(0.05 / W + label_w / W, 1 - 0.06 / H, header, ha="left", va="top", fontsize=fs + 0.5, color="#555")
    for k, line in enumerate(foot):
        fig.text(0.05 / W, (foot_h - 0.04 - 0.15 * (k + 1) + 0.15) / H, line, ha="left", va="top", fontsize=fs - 0.5,
                 color="#333")
    save(fig, out, name)
    if extra_save:
        save(fig, out, extra_save)
    plt.close(fig)


def figk_rows(sel, ab):
    rows = []
    a_ = ab.set_index("core_id")
    for _, r in sel.iterrows():
        q = a_.loc[r.core_id]
        steroid = "on steroids" if r.On_steroids == 1 else "steroid-free"
        rows.append({"core_id": r.core_id, "colour": G_COL[r.esc_2y],
                     "label": f"{G_NAME[r.esc_2y]}\neMayo {int(r.Endo_Mayo) if pd.notna(r.Endo_Mayo) else 'NA'}\n"
                              f"{steroid}\nspatial score {signed(r.score_z)}",
                     "ann": {"N8": f"{q.N8_pct:.1f}% of cells", "Mast_cell": f"{q.mast_per_mm2:.0f} per mm²",
                             "Tuft": f"{q.tuft_pct_cells:.2f}% of cells\n({q.tuft_pct_epithelium:.1f}% of epithelium)"}})
    return rows


FIGK_COLS = [{"kind": "celltype", "key": "celltype", "title": "Called cell types"},
             {"kind": "niche", "key": "N8", "title": "Niche N8", "colour": N8_COL},
             {"kind": "label", "key": "Tuft", "title": "Tuft cells", "colour": "#6A3D8A"},
             {"kind": "label", "key": "Mast_cell", "title": "Mast cells", "colour": "#7a8b8b"}]


# ---------------------------------------------------------------- N3 supplementary figure
def gene_vector(ad, gene):
    gi = list(ad.var_names).index(gene)
    C = f3.counts_matrix(ad)
    v = (C if C is not None else ad.X)[:, gi]
    v = np.asarray(v.toarray()).ravel() if hasattr(v, "toarray") else np.asarray(v).ravel()
    return pd.Series(v, index=ad.obs.index)


def n3_markers(a, ad, cells):
    """Top 8 N3 marker genes (N3 vs all other cells) + pct / mean log-normalised expression per group."""
    f = a.markers_csv or os.path.join(os.path.dirname(os.path.abspath(a.out_dir)), "fig3_row3", "niche_markers_N1-N8.csv")
    if os.path.isfile(f):
        mk = pd.read_csv(f)
        top = mk[(mk.niche == "N3") & (mk.logFC > 0)].sort_values("scores", ascending=False).head(8)
        note(f"panel E: top 8 N3 markers from {f} (Brief 1 marker table, N3 vs all other cells, Wilcoxon)")
    else:
        note(f"panel E: {f} not found -> N3 vs rest recomputed on a 200,000-cell subsample")
        ns = argparse.Namespace(seed=a.seed, n_sub=200_000, n_markers=8)
        keep = np.flatnonzero(~ad.var_names.str.match(f3.CTRL_RX))
        idx = np.flatnonzero(cells.niche.notna().to_numpy())
        rng = np.random.default_rng(ns.seed)
        if len(idx) > ns.n_sub:
            idx = np.sort(rng.choice(idx, ns.n_sub, replace=False))
        M = ad.X[idx][:, keep].toarray().astype(np.float32)
        lib = M.sum(1, keepdims=True)
        M = np.log1p(M / np.where(lib > 0, lib, 1) * 1e4)
        grp = (cells.niche.to_numpy()[idx] == "N3").astype(int)
        z, p = f3.wilcoxon_one_vs_rest(M, 1 - grp, 2)
        mi, mo = M[grp == 1].mean(0), M[grp == 0].mean(0)
        lfc = np.log2((np.expm1(mi) + 1e-9) / (np.expm1(mo) + 1e-9))
        t = pd.DataFrame({"gene": np.asarray(ad.var_names[keep]), "scores": z[0], "logFC": lfc})
        top = t[t.logFC > 0].sort_values("scores", ascending=False).head(8)
    genes = top.gene.tolist()
    # mean log-normalised expression + % expressing, N3 vs all other cells (all cells with a niche)
    C = f3.counts_matrix(ad)
    X = (C if C is not None else ad.X)
    keep = ~ad.var_names.str.match(f3.CTRL_RX)
    lib = np.asarray(X[:, np.flatnonzero(keep)].sum(1)).ravel()
    gi = [list(ad.var_names).index(g) for g in genes]
    G = X[:, gi].toarray().astype(np.float64)
    L = np.log1p(G / np.where(lib > 0, lib, 1)[:, None] * 1e4) if C is not None else G
    has = cells.niche.notna().to_numpy()
    n3 = (cells.niche == "N3").to_numpy()
    res = []
    for nm, m in (("N3", n3 & has), ("all other cells", ~n3 & has)):
        res.append(pd.DataFrame({"group": nm, "gene": genes, "mean_log": L[m].mean(0), "pct": 100 * (G[m] > 0).mean(0),
                                 "n_cells": int(m.sum())}))
    return pd.concat(res, ignore_index=True)


def n3_figure(a, ad, cells, ab, skip, out):
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec
    from scipy.stats import kruskal
    d = ab.copy()
    d["N3_pct"] = d["N3_pct_all"]
    rng = np.random.default_rng(1)
    # ---- A: by Nancy (TMA)
    dn = d[d.nancy_tma.notna()]
    rho, p_rho, n_rho = spearman(dn.nancy_tma, dn.N3_pct)
    cats = [0, 1, 2, 3, 4]
    nan_n = {k: int((dn.nancy_tma == k).sum()) for k in cats}
    odd = sorted(set(dn.nancy_tma) - set(cats))
    if odd:
        note(f"!! Nancy (TMA) values outside 0-4: {odd} -- not in panel A boxes (but in rho)")
    note(f"N3 vs Nancy (TMA): {n_rho} QC cores, n per Nancy {nan_n}; Spearman rho {rho:+.2f}, {fmt_p(p_rho)}")
    # ---- B: by CDC group
    dg = d[d.Group.notna()]
    groups = [dg.N3_pct[dg.Group == g].to_numpy() for g in GROUP_LEVELS]
    try:
        p_kw = kruskal(*[g for g in groups if len(g)]).pvalue
    except ValueError:
        p_kw = np.nan
    anyn3 = {g: (int((dg[dg.Group == g].n_N3 > 0).sum()), int((dg.Group == g).sum())) for g in GROUP_LEVELS}
    ge1 = {g: int((dg[dg.Group == g].N3_pct >= 1).sum()) for g in GROUP_LEVELS}
    note(f"N3 by CDC group ({len(dg)} QC cores with a group; {int(d.Group.isna().sum())} without): Kruskal-Wallis {fmt_p(p_kw)}; "
         "cores with any N3 cell: " + ", ".join(f"{g} {k}/{n} ({100 * k / n:.0f}%)" if n else f"{g} 0/0"
                                                 for g, (k, n) in anyn3.items())
         + "; with N3 >= 1% of cells: " + ", ".join(f"{g} {ge1[g]}/{anyn3[g][1]}" for g in GROUP_LEVELS))
    # ---- C: representative cores (Brief 2 rule + Brief 3 1.5: a second inflamed row at the 75th percentile)
    n0 = d[(d.nancy_tma == 0)].copy()
    hi = d[(d.nancy_tma >= 3)].copy()
    hi_any = hi[hi.n_N3 > 0]
    med_cells0 = n0.n_cells.median()
    med_n3hi = hi.N3_pct.median()
    p75_n3hi = hi_any.N3_pct.quantile(0.75) if len(hi_any) else np.nan
    KN, KI, K75 = ("non-inflamed (Nancy 0, N3 = 0)", "inflamed, median (Nancy >= 3)",
                   "inflamed, 75th percentile (Nancy >= 3, any N3)")
    parts = []
    for k, dd, elig, val, ref, rule in (
            (KN, n0, n0.n_N3 == 0, n0.n_cells, med_cells0,
             f"Nancy 0 and no N3 cell; total cells closest to the median of the {len(n0)} Nancy 0 cores"),
            (KI, hi, pd.Series(True, index=hi.index), hi.N3_pct, med_n3hi,
             f"Nancy >= 3; N3 % closest to the median of the {len(hi)} Nancy >= 3 cores"),
            (K75, hi.copy(), hi.n_N3 > 0, hi.N3_pct, p75_n3hi,
             f"Nancy >= 3 with any N3 cell; N3 % closest to the 75th percentile of the {len(hi_any)} Nancy >= 3 "
             "cores with any N3 (not the core of the median row)")):
        dd = dd.copy()
        dd["candidate_for"], dd["rule"], dd["eligible"] = k, rule, elig.to_numpy()
        dd["rule_value"], dd["rule_reference"] = val.to_numpy(), ref
        parts.append(dd)
    cand = pd.concat(parts, ignore_index=True)
    cand["dist_to_reference"] = (cand.rule_value - cand.rule_reference).abs()
    cand["skipped_reason"] = [skip.get(c, "") for c in cand.core_id]
    cand = cand.sort_values(["candidate_for", "eligible", "dist_to_reference"], ascending=[True, False, True])
    cand["chosen"] = False
    taken = set()
    for k in (KN, KI, K75):
        ok = cand[(cand.candidate_for == k) & cand.eligible & (cand.skipped_reason == "") & ~cand.core_id.isin(taken)]
        if len(ok):
            cand.loc[ok.index[0], "chosen"] = True
            taken.add(ok.core_id.iloc[0])
    keepc = ["candidate_for", "rule", "core_id", "MolRem", "nancy_tma", "Group", "n_cells", "area_mm2", "n_N3", "N3_pct",
             "eligible", "rule_value", "rule_reference", "dist_to_reference", "skipped_reason", "chosen"]
    cand[keepc].round(3).to_csv(os.path.join(out, "suppN3_candidate_cores.csv"), index=False)
    with pd.option_context("display.width", 220, "display.max_columns", 20):
        print(cand[[c for c in keepc if c != "rule"]].groupby("candidate_for").head(5).round(2).to_string(index=False))
    note(f"N3 representative cores: non-inflamed = Nancy 0 and no N3 cell, total cells closest to the median of the "
         f"{len(n0)} Nancy 0 cores ({med_cells0:.0f}); inflamed (median) = Nancy >= 3, N3 % closest to the median of the "
         f"{len(hi)} Nancy >= 3 cores ({med_n3hi:.1f}%); inflamed (75th percentile) = Nancy >= 3 with any N3, N3 % closest "
         f"to the 75th percentile of the {len(hi_any)} such cores ({p75_n3hi:.1f}%)")
    ch = cand[cand.chosen].set_index("candidate_for")
    note("  chosen: " + "; ".join(f"{k}: {r.core_id} (Nancy {r.nancy_tma:.0f}, {r.n_cells:.0f} cells, N3 {r.N3_pct:.1f}%)"
                                  for k, r in ch.iterrows()))
    # ---- D: N3 composition
    c3 = cells[cells.niche == "N3"].label.value_counts()
    comp = (100 * c3 / c3.sum())
    top = comp.head(10)
    comp_bar = pd.concat([top, pd.Series({"other": comp.iloc[10:].sum()})]) if len(comp) > 10 else top
    note("N3 composition (% of N3 cells): " + ", ".join(f"{k} {v:.1f}" for k, v in comp_bar.items()))
    # ---- E: markers
    mk = n3_markers(a, ad, cells)

    gene_counts = {}
    for g in ("CXCL1", "SLC6A14"):
        if g in list(ad.var_names):
            gene_counts[g] = gene_vector(ad, g)
        else:
            note(f"!! {g} not on the panel -- column left empty")
    rows = []
    for k, title, colr in ((KN, "Non-inflamed", "#333333"), (KI, "Inflamed\n(median N3)", N3_COL),
                           (K75, "Inflamed\n(75th pct N3)", N3_COL)):
        if k not in ch.index:
            note(f"!! no {k} core")
            continue
        r = ch.loc[k]
        rows.append({"core_id": r.core_id, "colour": colr,
                     "label": f"{title}\n{r.core_id}\nNancy {r.nancy_tma:.0f}\n{r.n_cells:.0f} cells",
                     "ann": {"N3": f"{r.N3_pct:.1f}% of cells"}})
    cols = [{"kind": "celltype", "key": "celltype", "title": "Called cell types"},
            {"kind": "niche", "key": "N3", "title": "Niche N3", "colour": N3_COL}]
    cols += [{"kind": "gene", "key": g, "title": g} for g in gene_counts]

    # ---- the figure, laid out in inches; panel C drawn directly (real font sizes), full width
    import matplotlib.pyplot as plt
    FW, LW, FS = 7.2, 1.0, 7
    pw = (FW - LW - 0.15) / max(len(cols), 1)
    bw, bh = block_size(rows, cols, pw, LW) if rows else (0, 0)
    sub = cells[cells.core_id.isin([r["core_id"] for r in rows])]
    tmp = plt.figure(figsize=(FW, 12))
    leg_h = celltype_legend(tmp, sub, 0.1, 11.5, fs=FS, max_w=FW - 0.2) if rows else 0
    plt.close(tmp)
    row1_h = 1.15
    H = 0.08 + 0.22 + row1_h + 0.66 + 0.12 + bh + 0.12 + leg_h + 0.32 + 0.5 + 0.55
    fig = plt.figure(figsize=(FW, H))
    yA = H - 0.08 - 0.22 - row1_h
    box = dict(medianprops=dict(color="black", lw=1), boxprops=dict(fc="#EEEEEE", ec="#777", lw=0.7),
               whiskerprops=dict(lw=0.7, color="#777"), capprops=dict(lw=0.7, color="#777"))
    # A
    ax = axes_in(fig, 0.5, yA, 1.85, row1_h)
    data = [dn.N3_pct[dn.nancy_tma == k].to_numpy() for k in cats]
    ax.boxplot(data, positions=range(5), widths=0.55, showfliers=False, patch_artist=True, **box)
    for i, v in enumerate(data):
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=9, c=N3_COL, lw=0, alpha=0.85, zorder=3)
    ax.set_xticks(range(5))
    ax.set_xticklabels([f"{k}\n(n={nan_n[k]})" for k in cats], fontsize=6.5)
    ax.set_xlabel("Nancy index (TMA core)")
    ax.set_ylabel("Niche N3 (% of cells)")
    ax.set_title(f"A  Spearman ρ = {rho:+.2f}, {fmt_p(p_rho)}".replace("-", "−"), fontsize=7.5, loc="left")
    clean_axes(ax)
    # B
    ax = axes_in(fig, 2.95, yA, 1.55, row1_h)
    ax.boxplot(groups, positions=range(3), widths=0.55, showfliers=False, patch_artist=True, **box)
    for i, v in enumerate(groups):
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=9, c=N3_COL, lw=0, alpha=0.85, zorder=3)
    ax.set_xticks(range(3))
    glab = {"CDC": "CDC", "CDC-like": "CDC-like", "non-CDC-like": "non-CDC-\nlike"}
    ax.set_xticklabels([glab[g] + f"\nn={anyn3[g][1]}\nany N3 {anyn3[g][0]}" for g in GROUP_LEVELS], fontsize=6)
    ax.set_ylabel("Niche N3 (% of cells)")
    ax.set_title(f"B  Kruskal–Wallis {fmt_p(p_kw)}", fontsize=7.5, loc="left")
    clean_axes(ax)
    # D
    ax = axes_in(fig, 4.85, yA + row1_h - 0.2, 2.2, 0.2)
    left_ = 0
    for lab, v in comp_bar.items():
        ax.barh(0, v, left=left_, color="#BDBDBD" if lab == "other" else colour_of(lab), ec="white", lw=1.0, height=0.8)
        left_ += v
    ax.set_xlim(0, 100); ax.set_ylim(-0.5, 0.5)
    ax.set_yticks([]); ax.set_xlabel("% of N3 cells", fontsize=6.5, labelpad=1)
    ax.tick_params(labelsize=6)
    clean_axes(ax, keep=("bottom",))
    ax.set_title("D  Composition of niche N3", fontsize=7.5, loc="left")
    from matplotlib.patches import Patch
    W_, H_ = fig.get_size_inches()
    fig.legend(handles=[Patch(fc="#BDBDBD" if l == "other" else colour_of(l), ec="none",
                              label=f"{l.replace('_', ' ')} {v:.0f}%") for l, v in comp_bar.items()],
               loc="upper left", bbox_to_anchor=(4.8 / W_, (yA + row1_h - 0.55) / H_), ncol=2, frameon=False,
               fontsize=6, handlelength=0.9, handletextpad=0.3, columnspacing=0.6, labelspacing=0.25, borderaxespad=0)
    # C
    yC_top = yA - 0.66
    fig.text(0.08 / FW, (yC_top) / H, "C  Representative cores (same scale)", fontsize=7.5, va="top")
    yC = yC_top - 0.12 - bh
    if rows:
        map_block(fig, cells, rows, cols, 0.05, yC, pw, label_w=LW, gene_counts=gene_counts, fs=FS)
        celltype_legend(fig, sub, LW + 0.05, yC - 0.12, fs=FS, max_w=FW - LW - 0.1)
    # E
    yE = yC - 0.12 - leg_h - 0.32 - 0.5
    ax = axes_in(fig, 1.05, yE, 3.6, 0.5)
    genes = mk.gene.unique().tolist()
    rows_e = ["N3", "all other cells"]
    mean = mk.pivot(index="group", columns="gene", values="mean_log").loc[rows_e, genes]
    pct = mk.pivot(index="group", columns="gene", values="pct").loc[rows_e, genes]
    rngm = mean.max(axis=0) - mean.min(axis=0)
    scl = (mean - mean.min(axis=0)) / rngm.replace(0, 1)
    yy, xx = np.meshgrid(range(2), range(len(genes)), indexing="ij")
    sc = ax.scatter(xx.ravel(), yy.ravel(), s=(pct.to_numpy() / 100 * 70).ravel(), c=scl.to_numpy().ravel(),
                    cmap="Reds", vmin=0, vmax=1, lw=0.3, edgecolors="#777")
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes, rotation=45, ha="right", style="italic", fontsize=6.5)
    ax.set_yticks([0, 1]); ax.set_yticklabels(rows_e, fontsize=6.5)
    ax.set_xlim(-0.6, len(genes) - 0.4); ax.set_ylim(1.5, -0.5)
    clean_axes(ax, keep=())
    ax.set_title("E  Top 8 N3 marker genes (N3 vs all other cells, Wilcoxon)", fontsize=7.5, loc="left")
    axl = axes_in(fig, 4.9, yE - 0.1, 2.2, 0.6); axl.axis("off")
    for p_ in (25, 50, 75):
        axl.scatter([], [], s=p_ / 100 * 70, c="#999", label=f"{p_}%")
    axl.legend(title="% expressing", loc="upper left", frameon=False, fontsize=6, title_fontsize=6, ncol=3)
    cax = axes_in(fig, 4.95, yE - 0.35, 1.6, 0.07)
    cb = fig.colorbar(sc, cax=cax, orientation="horizontal")
    cb.set_label("mean expression (scaled per gene)", fontsize=6); cb.ax.tick_params(labelsize=6)
    save(fig, out, "suppN3_inflamed_vs_noninflamed")
    plt.close(fig)
    note(f"suppN3 figure: {FW} x {H:.1f} in; no figure title (caption: niche N3 in inflamed vs non-inflamed mucosa, "
         f"all QC cores, n = {len(d)}); panel C full width, legend {FS} pt")
    per = d[["core_id", "MolRem", "nancy_tma", "Group", "n_cells", "area_mm2", "n_N3", "N3_pct"]]
    per.round(3).to_csv(os.path.join(out, "suppN3_per_core.csv"), index=False)
    return rho, p_rho, anyn3


# ---------------------------------------------------------------- outcome heatmaps
COLS = [  # key, label, kind, outcome, adjust, set
    ("nancy", "Nancy (TMA)\nρ", "spearman", "nancy_tma", None, "all"),
    ("cdc_score", "Bulk CDC\nscore ρ", "spearman", "CDC_score", None, "all"),
    ("cdc_group", "CDC + CDC-like\nvs non-CDC-like r", "rankbiserial", "cdc_bin", None, "all"),
    ("mte", "MTE\nOR / SD", "logit", "esc_2y", None, "all"),
    ("mte_adj", "MTE, adj.\neMayo OR / SD", "logit", "esc_2y", "Endo_Mayo", "all"),
    ("mte_L1", "MTE from\nmonth 1 OR / SD", "logit", "y_L1", None, "all"),
    ("mte_28", "MTE in CDC +\nCDC-like AUC", "auc28", "esc_2y", None, "28"),
    ("hs", "Hosp / surgery\nOR / SD", "logit", "hs", None, "all"),
    ("hs_L1", "Hosp / surgery\nfrom month 1 OR / SD", "logit", "hs_L1", None, "all"),
]


LOG1P_RX = r"(pct|percent|frac|prop|per_?mm2|_mm2|density|per_area)"


def use_log1p(col, values):
    """Brief 3 1.2: % and per-mm2 features enter every logistic model as log1p(x), then z-scored."""
    v = pd.to_numeric(pd.Series(values), errors="coerce")
    return bool(re.search(LOG1P_RX, str(col), re.I)) and v.notna().any() and float(v.min()) >= 0


def zlog(col, x):
    """log1p (if a % / per-mm2 feature) and z-score."""
    x = np.asarray(x, float)
    if use_log1p(col, x):
        x = np.log1p(x)
    sd = np.nanstd(x, ddof=1)
    return (x - np.nanmean(x)) / sd if sd > 0 else np.full_like(x, np.nan)


CONSTANT_RX = r"comp.*(Treg|Eosinophil|Naive_central_memory_T).*pct"


def drop_constant(df, feats, label, sub=None, sub_label="the 28"):
    """Brief 3 1.3: features constant across the units analysed, and comp Treg / Eosinophil / Naive central
    memory T pct (named in the brief), are left out. sub: optional subset of df (e.g. the 28) where the named
    features are also checked, so the notes say where they are constant."""
    def nuniq(d, f):
        return pd.to_numeric(d[f], errors="coerce").dropna().nunique()
    const = [f for f in feats if nuniq(df, f) <= 1]
    named = [f for f in feats if re.search(CONSTANT_RX, f) and f not in const]
    if const:
        note(f"{label}: {len(const)} constant feature(s) left out: " + ", ".join(sorted(const)))
    if named:
        parts = []
        for f in sorted(named):
            v = pd.to_numeric(df[f], errors="coerce").dropna()
            t = f"{f} ({v.nunique()} distinct values, non-zero in {int((v != 0).sum())} of {len(v)} units"
            if sub is not None:
                w = pd.to_numeric(sub[f], errors="coerce").dropna()
                t += (f"; in {sub_label}: " + ("constant" if w.nunique() <= 1 else
                      f"{w.nunique()} distinct, non-zero in {int((w != 0).sum())} of {len(w)}"))
            parts.append(t + ")")
        note(f"{label}: {len(named)} feature(s) left out because Brief 3 section 1.3 names them as constant, "
             "but they are NOT constant here: " + "; ".join(parts))
    gone = set(const) | set(named)
    return [f for f in feats if f not in gone]


def outcome_stats(df, d28, feats, feat_label):
    """df: one row per unit (core or biopsy) with the features + outcomes + cluster; d28: the 28."""
    from scipy.stats import mannwhitneyu
    rows = []
    for f in feats:
        for key_, lab, kind, y, adj, st in COLS:
            r = {"feature": feat_label.get(f, f), "feature_column": f, "column": key_, "test": kind}
            if kind == "spearman":
                rho, p, n = spearman(df[f], df[y])
                sub = df[df[f].notna() & df[y].notna()]
                r.update(effect=rho, effect_name="Spearman rho", colour_value=rho, se=np.nan, p=p, n_units=n,
                         n_biopsies=sub.MolRem.nunique(), n_events=np.nan)
            elif kind == "rankbiserial":
                sub = df[df[f].notna() & df[y].notna()]
                a_, b_ = sub[f][sub[y] == 1], sub[f][sub[y] == 0]
                if len(a_) and len(b_) and np.ptp(sub[f]) > 0:
                    U = mannwhitneyu(a_, b_, alternative="two-sided")
                    rb = 2 * U.statistic / (len(a_) * len(b_)) - 1
                    p = U.pvalue
                else:
                    rb, p = np.nan, np.nan
                r.update(effect=rb, effect_name="rank-biserial r (+ = higher in CDC + CDC-like)", colour_value=rb,
                         se=np.nan, p=p, n_units=len(sub), n_biopsies=sub.MolRem.nunique(),
                         n_events=int(sub[sub[y] == 1].MolRem.nunique()))
            elif kind == "logit":
                need = [f, y, "cluster"] + ([adj] if adj else [])
                sub = df.dropna(subset=need)
                x = sub[f].to_numpy(float)
                lg = use_log1p(f, df[f])
                if lg:
                    x = np.log1p(x)
                r["log1p"] = lg
                sd = x.std(ddof=1) if len(x) > 1 else 0
                ev = int(sub.groupby("MolRem")[y].first().sum())
                if sd > 0 and 0 < sub[y].sum() < len(sub) and ev >= 2:
                    X = np.column_stack([np.ones(len(sub)), (x - x.mean()) / sd] +
                                        ([sub[adj].to_numpy(float)] if adj else []))
                    b, se, ok = logit_cluster(sub[y].to_numpy(float), X, sub.cluster.to_numpy())
                    z = b[1] / se[1] if ok and se[1] > 0 else np.nan
                    from scipy.stats import norm
                    p = 2 * norm.sf(abs(z)) if pd.notna(z) else np.nan
                    r.update(effect=np.exp(b[1]) if ok else np.nan, effect_name="OR per SD", log_or=b[1], se=se[1], z=z,
                             colour_value=z, p=p, converged=ok)
                else:
                    r.update(effect=np.nan, effect_name="OR per SD", se=np.nan, z=np.nan, colour_value=np.nan, p=np.nan,
                             converged=False)
                r.update(n_units=len(sub), n_biopsies=sub.MolRem.nunique(), n_events=ev,
                         n_clusters=sub.cluster.nunique())
            elif kind == "auc28":
                sub = d28.dropna(subset=[f, y])
                A = auc(sub[f], sub[y])
                p = f3.wilcox(sub[f][sub[y] == 1], sub[f][sub[y] == 0])
                r.update(effect=A, effect_name="AUC (> 0.5 = higher in MTE yes)", colour_value=A - 0.5 if pd.notna(A) else np.nan,
                         se=np.nan, p=p, n_units=len(sub), n_biopsies=sub.MolRem.nunique(), n_events=int(sub[y].sum()))
            rows.append(r)
    st = pd.DataFrame(rows)
    st["q_bh"] = np.nan
    for c in st.column.unique():
        m = st.column == c
        st.loc[m, "q_bh"] = bh(st.loc[m, "p"].to_numpy())
    return st


def heatmap(st, feats, feat_label, size, out, name, title):
    import matplotlib.pyplot as plt
    import matplotlib.colors as mcolors
    cmap = mcolors.LinearSegmentedColormap.from_list("div", ["#2166ac", "#92c5de", "#f2f2f2", "#f4a582", "#b2182b"])
    scale = {"spearman": 1.0, "rankbiserial": 1.0, "logit": 3.0, "auc28": 0.5}
    rows = [feat_label.get(f, f) for f in feats]
    nr, nc = len(rows), len(COLS)
    lw_ = max(1.6, 0.055 * max(len(r) for r in rows) + 0.3)
    W = lw_ + nc * 0.72 + (0.9 if size is not None else 0.2)
    H = 1.0 + nr * 0.24 + 0.68
    fig = plt.figure(figsize=(W, H))
    ax = fig.add_axes([lw_ / W, 1.0 / H, nc * 0.72 / W, nr * 0.24 / H])
    M = np.full((nr, nc), np.nan)
    T = [["" for _ in range(nc)] for _ in range(nr)]
    for j, (key_, lab, kind, *_r) in enumerate(COLS):
        for i, f in enumerate(feats):
            r = st[(st.feature_column == f) & (st.column == key_)]
            if not len(r):
                continue
            r = r.iloc[0]
            if pd.notna(r.colour_value):
                M[i, j] = np.clip(r.colour_value / scale[kind], -1, 1)
            if pd.notna(r.effect):
                txt = f"{r.effect:.2f}" if kind in ("logit", "auc28") else signed(r.effect)
                T[i][j] = txt + ("*" if pd.notna(r.q_bh) and r.q_bh < 0.05 else "")
    ax.imshow(np.ma.masked_invalid(M), cmap=cmap, vmin=-1, vmax=1, aspect="auto", interpolation="nearest")
    ax.set_facecolor("#FFFFFF")
    for i in range(nr):
        for j in range(nc):
            if T[i][j]:
                ax.text(j, i, T[i][j], ha="center", va="center", fontsize=6,
                        color="white" if abs(M[i, j]) > 0.65 else "#222")
            elif np.isnan(M[i, j]):
                ax.text(j, i, "–", ha="center", va="center", fontsize=6, color="#999")
    ax.set_xticks(range(nc)); ax.set_xticklabels([c[1] for c in COLS], fontsize=6, rotation=0)
    ax.xaxis.tick_top()
    ax.set_yticks(range(nr)); ax.set_yticklabels(rows, fontsize=6.5)
    ax.tick_params(length=0)
    ax.set_xticks(np.arange(-0.5, nc), minor=True); ax.set_yticks(np.arange(-0.5, nr), minor=True)
    ax.grid(which="minor", color="white", lw=1.2)
    for s in ax.spines.values():
        s.set_visible(False)
    for xline in (2.5, 5.5, 6.5):
        ax.axvline(xline, color="#555", lw=0.6)
    # footer: n per column
    for j, (key_, *_r) in enumerate(COLS):
        s = st[st.column == key_]
        nu, nb, ne = s.n_units.max(), s.n_biopsies.max(), s.n_events.max()
        unit = "cores" if st.attrs.get("unit") == "core" and key_ != "mte_28" else "biopsies"
        t = (f"{nu:.0f} {unit}" + (f"\n{nb:.0f} biopsies" if unit == "cores" else "") +
             (("\n" + (f"{ne:.0f} CDC + CDC-like" if key_ == "cdc_group" else f"{ne:.0f} events")) if pd.notna(ne) else ""))
        ax.text(j, nr - 0.5 + 0.25, t, ha="center", va="top", fontsize=5.4, color="#444")
    if size is not None:
        sa = fig.add_axes([(lw_ + nc * 0.72 + 0.12) / W, 1.0 / H, 0.65 / W, nr * 0.24 / H], sharey=ax)
        sa.barh(range(nr), [size.get(f, np.nan) for f in feats], color="#9A9A9A", height=0.65)
        sa.set_xlabel("niche size\n(% of cells)", fontsize=6)
        sa.tick_params(labelleft=False, labelsize=6, length=2)
        clean_axes(sa, keep=("bottom",))
    cax = fig.add_axes([lw_ / W, 0.48 / H, min(2.4, nc * 0.72) / W, 0.08 / H])
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=mcolors.Normalize(-1, 1))
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", ticks=[-1, 0, 1])
    cb.ax.set_xticklabels(["−", "0", "+"], fontsize=6)
    cb.set_label("colour: ρ / r (±1), logistic z = log OR / clustered SE (±3), AUC − 0.5 (±0.5); text: effect; "
                 "* BH q < 0.05 within the column", fontsize=5.8)
    nlog = int(st[st.test == "logit"].groupby("feature_column").log1p.first().fillna(False).sum()) if "log1p" in st else 0
    fig.text(lw_ / W, 0.02 / H, f"Logistic models: % and per-mm² features as log1p(x), then z-scored (OR per SD of "
             f"log1p; {nlog} of {nr} rows); clustered SE by patient.", fontsize=5.8, color="#444", va="bottom")
    fig.text(lw_ / W, 1 - 0.08 / H, title, fontsize=8, va="top")
    save(fig, out, name)
    plt.close(fig)


# ---------------------------------------------------------------- single feature vs signature
def single_feature_auc(d28, feats, feat_label, sig_col, n_perm, seed, out):
    """AUC for MTE of each single feature in the 28 (permutation p, BH across all features) vs the locked
    signature. Brief 3 1.4: no steroid-free panel (1 event)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    rng = np.random.default_rng(seed)
    y = d28.esc_2y.to_numpy(float)
    rows = []
    for f in feats:
        A, p, n, ev = auc_perm(d28[f], y, n_perm, rng)
        rows.append({"feature": feat_label.get(f, f), "feature_column": f, "auc": A,
                     "auc_direction_free": max(A, 1 - A) if pd.notna(A) else np.nan,
                     "direction": ("higher in MTE yes" if A > 0.5 else "lower in MTE yes" if A < 0.5 else "none") if pd.notna(A) else "",
                     "perm_p": p, "n": n, "events": ev})
    t = pd.DataFrame(rows)
    t["q_bh"] = bh(t.perm_p.to_numpy())
    A_sig, p_sig, n_sig, ev_sig = auc_perm(d28[sig_col], y, n_perm, rng)
    t = t.sort_values("auc_direction_free", ascending=False)
    t["reaches_signature_auc"] = t.auc_direction_free >= max(A_sig, 1 - A_sig) - 1e-12
    sig = pd.DataFrame([{"feature": "Locked signature (10f)", "feature_column": sig_col, "auc": A_sig,
                         "auc_direction_free": max(A_sig, 1 - A_sig),
                         "direction": "higher in MTE yes" if A_sig > 0.5 else "lower in MTE yes",
                         "perm_p": p_sig, "n": n_sig, "events": ev_sig, "q_bh": np.nan, "reaches_signature_auc": np.nan}])
    allt = pd.concat([sig, t], ignore_index=True)
    allt.to_csv(os.path.join(out, "single_feature_AUC.csv"), index=False, float_format="%.6g")
    n_reach = int(t.reaches_signature_auc.sum())
    n_sig_q = int((t.q_bh < 0.05).sum())
    note(f"single features vs signature (28 biopsies, {int(y.sum())} MTE; {n_perm} permutations, two-sided on |AUC - 0.5|): "
         f"signature AUC {A_sig:.2f} (perm p {p_sig:.3g}); {n_reach} of {len(t)} single features reach it "
         f"(direction-free AUC >= {max(A_sig, 1 - A_sig):.2f}); {n_sig_q} with BH q < 0.05 across all {len(t)} features")
    n = len(t)
    fig, ax = plt.subplots(figsize=(4.6, max(2.6, 0.16 * n + 1.0)))
    yy = np.arange(n)
    colr = np.where(t.auc > 0.5, G_COL[1], G_COL[0])
    ax.scatter(t.auc_direction_free, yy, s=20, c=colr, lw=0, zorder=3)
    ax.axvline(max(A_sig, 1 - A_sig), color="#333", ls="--", lw=0.8)
    ax.text(max(A_sig, 1 - A_sig), -1.2, f"locked signature {A_sig:.2f}", ha="center", va="bottom", fontsize=6.5)
    ax.axvline(0.5, color="#BBB", lw=0.6)
    for i, (_, r) in enumerate(t.iterrows()):
        if pd.notna(r.q_bh) and r.q_bh < 0.05:
            ax.text(r.auc_direction_free + 0.01, i, "*", va="center", fontsize=7)
    ax.set_yticks(yy); ax.set_yticklabels(t.feature, fontsize=6)
    ax.set_ylim(n - 0.5, -1.6)
    ax.set_xlim(0.45, 1.02)
    ax.set_xlabel("AUC for MTE (direction-free)")
    ax.set_title(f"CDC + CDC-like biopsies (n = {len(d28)}, {int(y.sum())} MTE)", fontsize=7.5, loc="left")
    clean_axes(ax)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc=G_COL[1], mec="none", ms=4.5, label="higher in MTE yes"),
                       Line2D([], [], marker="o", ls="", mfc=G_COL[0], mec="none", ms=4.5, label="lower in MTE yes")],
              loc="lower right", frameon=False, fontsize=6)
    fig.text(0.01, -0.04, f"Permutation p: {n_perm} label permutations; * BH q < 0.05 across all {n} features. "
             f"{n_reach} of {n} single features reach the signature's AUC.", fontsize=6, color="#444")
    save(fig, out, "single_feature_vs_signature_AUC")
    plt.close(fig)
    return allt, A_sig, p_sig


# ---------------------------------------------------------------- main
def load_all(a):
    """Brief 1 biopsies / cores / cells + the outcome table, as a namespace."""
    out = a.out_dir
    os.makedirs(out, exist_ok=True)
    f3.OUT_DIR[0] = out
    setup_font()
    skip = {}
    for kv in filter(None, (s.strip() for s in a.skip_cores.split(","))):
        k, _, why = kv.partition(":")
        skip[k.strip()] = why.strip() or "excluded by inspection"
    note("== 1. biopsies (Brief 1 definitions)")
    bio = f3.load_biopsies(a)
    note("== 2. cores")
    m, qc, nancy = f3.load_cores(a, bio)
    note(f"Nancy (TMA) column of the core features: {nancy}")
    note("== 3. cells")
    ad, cells = f3.load_cells(a)
    ab28 = f3.core_table(cells, m[m.core_id.notna()][["core_id", "area_mm2"]])
    m = m.merge(ab28, on="core_id", how="left")
    have = m[m.n_cells_h5ad.notna()].copy()
    if nancy:
        have["nancy_tma"] = pd.to_numeric(have.core_id.map(qc.set_index("core_id")[nancy]), errors="coerce")
    note(f"per-core analyses of the 28: {len(have)} biopsies / cores ({int((have.esc_2y == 1).sum())} MTE)")
    note("== 4. outcomes")
    outc = load_outcomes(a.outcomes, bio, a)
    note("== 5. all QC cores")
    ab = core_level(cells, qc, nancy, outc)
    ab["cdc_bin"] = np.where(ab.Group.isin(["CDC", "CDC-like"]), 1.0, np.where(ab.Group == "non-CDC-like", 0.0, np.nan))
    best = qc.sort_values("n_cells", ascending=False).drop_duplicates("patient_id")
    import types
    return types.SimpleNamespace(out=out, skip=skip, bio=bio, m=m, qc=qc, nancy=nancy, ad=ad, cells=cells, have=have,
                                 outc=outc, ab=ab, best=best)


def pick_k_cores(a, ctx, arg):
    """The panel K cores named in the brief, checked against the Brief 1 rule."""
    cand = f3.pick_cores(ctx.have, ctx.skip)
    rule = cand[cand.chosen_main if arg == "main" else cand.chosen_supp].sort_values(["esc_2y", "dist_to_median"])
    rule_ids = rule.core_id.tolist()
    want = [c.strip() for c in (a.main_cores if arg == "main" else getattr(a, "supp_cores", "")).split(",") if c.strip()]
    if want and sorted(want) != sorted(rule_ids):
        note(f"!! Brief 1 rule picks {rule_ids} ({arg}), the brief names {want} -- the brief's cores are used")
    ids = want or rule_ids
    miss = [c for c in ids if c not in set(ctx.have.core_id)]
    if miss:
        stop(f"panel K core(s) {miss} are not among the 28 one-per-biopsy cores")
    sel = ctx.have.set_index("core_id").loc[ids].reset_index()
    note(f"  K cores ({arg}): " + ", ".join(f"{G_NAME[r.esc_2y]} {r.core_id}" for _, r in sel.iterrows()))
    return sel, cand


def run_brief2(a, ctx, figk_name="figK_core_maps_v2", figk_supp=True):
    out, cells, ad, have, outc, ab, qc = ctx.out, ctx.cells, ctx.ad, ctx.have, ctx.outc, ctx.ab, ctx.qc
    # ---------------- Fig K v2
    note(f"== Fig K v2 ({figk_name})")
    sel, cand = pick_k_cores(a, ctx, "main")
    med = have.groupby("esc_2y")[["mast_per_mm2", "tuft_pct_epithelium", "tuft_pct_cells", "N8_pct"]].median()
    n_g = have.esc_2y.value_counts()
    legend_line = (f"Group medians (MTE no n = {n_g.get(0, 0)} vs MTE yes n = {n_g.get(1, 0)}): mast cells "
                   f"{med.loc[0, 'mast_per_mm2']:.0f} vs {med.loc[1, 'mast_per_mm2']:.0f} per mm²; tuft cells "
                   f"{med.loc[0, 'tuft_pct_epithelium']:.1f}% vs {med.loc[1, 'tuft_pct_epithelium']:.1f}% of epithelium; "
                   f"N8 {med.loc[0, 'N8_pct']:.1f}% vs {med.loc[1, 'N8_pct']:.1f}% of cells.")
    note("Fig K legend line: " + legend_line + " (brief: mast 115 vs 84 per mm², tuft 2.2% vs 1.1%)")
    hdr = "Spatial transcriptomics, whole core per biopsy (same scale)"
    draw_grid(cells, figk_rows(sel, have), FIGK_COLS, out, figk_name, header=hdr, footer=legend_line)
    if figk_supp:
        supp = cand[cand.chosen_supp].sort_values(["esc_2y", "dist_to_median"])
        draw_grid(cells, figk_rows(supp, have), FIGK_COLS, out, figk_name + "_supp", header=hdr, footer=legend_line)
        note("  supplement: " + ", ".join(f"{G_NAME[r.esc_2y]} {r.core_id}" for _, r in supp.iterrows()))

    note("== Supplementary N3 figure")
    rho, p_rho, anyn3 = n3_figure(a, ad, cells, ab, ctx.skip, out)
    k28 = int((have.N3_pct > 0).sum())
    supported = (rho > 0 and p_rho < 0.05)
    note(f"legend check: '... increases with histological activity' -> rho {rho:+.2f}, {fmt_p(p_rho)} "
         f"({'supported' if supported else 'NOT supported as worded'}); '... almost absent from CDC and CDC-like mucosa "
         f"(3/28 cores)' -> {k28}/{len(have)} of the 28 one-per-biopsy cores have any N3 cell "
         f"({int((have.N3_pct >= 1).sum())} with >= 1%); over all QC cores CDC {anyn3['CDC'][0]}/{anyn3['CDC'][1]}, "
         f"CDC-like {anyn3['CDC-like'][0]}/{anyn3['CDC-like'][1]}")

    # ---------------- niche heatmap (per core)
    note("== niche heatmap (one row per QC core)")
    size = cells.niche.value_counts(normalize=True) * 100
    nfe = [f"N{k}_pct_all" for k in range(1, 9)]
    nlab = {f"N{k}_pct_all": f"N{k}" for k in range(1, 9)}
    d28 = have.merge(outc[["MolRem", "Patient_ID"]], on="MolRem", how="left")
    for c in nfe:
        if c not in d28:
            d28[c] = np.nan
    st = outcome_stats(ab, d28, nfe, nlab)
    st.attrs["unit"] = "core"
    st.to_csv(os.path.join(out, "niche_outcome_stats.csv"), index=False, float_format="%.6g")
    heatmap(st, nfe, nlab, {f"N{k}_pct_all": size.get(f"N{k}", np.nan) for k in range(1, 9)}, out,
            "niche_outcome_heatmap", "Niches N1–N8 vs histology, CDC group and outcomes (spatial transcriptomics, niche % per core)")
    hs_n = st[st.column == "hs"]
    note(f"niche heatmap, hosp / surgery column: {hs_n.n_units.max():.0f} cores, {hs_n.n_biopsies.max():.0f} biopsies, "
         f"{hs_n.n_events.max():.0f} events; from month 1: {st[st.column == 'hs_L1'].n_events.max():.0f} events")
    bad = st[(st.test == "logit") & (st.converged == False)]   # noqa: E712
    if len(bad):
        note(f"!! logistic models not fitted (separation / < 2 events / no variance): "
             + ", ".join(f"{r.feature}:{r.column}" for _, r in bad.iterrows()))

    # ---------------- feature heatmap (per biopsy)
    note("== cell-type feature heatmap (one row per biopsy)")
    bf = pd.read_csv(a.biopsy_features)
    bf["MolRem"] = bf["MolRem"].map(key)
    xen = [c for c in bf.columns if c.startswith("XEN_")]
    genes = set(ad.var_names)
    def gene_named(c):
        toks = c[4:].split("_")
        return toks[0] in genes and toks[0] not in ALLOWED_GENES and (len(toks) == 1 or toks[1].lower() in
                                                                       ("expr", "mean", "pct", "frac", "counts", "log", "z"))
    hidden = [c for c in xen if gene_named(c)]
    xen = [c for c in xen if c not in hidden and pd.to_numeric(bf[c], errors="coerce").notna().sum() > 5]
    if hidden:
        note(f"{len(hidden)} XEN_ column(s) named after a single panel gene left out (confidentiality; names not printed)")
    # one core per biopsy (Brief 1 rule) for Nancy (TMA), tuft, mast
    bc = ab[ab.core_id.isin(ctx.best.core_id)][["MolRem", "core_id", "nancy_tma", "tuft_pct_epithelium", "mast_per_mm2"]]
    bb = outc.merge(bc, on="MolRem", how="inner").merge(bf[["MolRem"] + xen], on="MolRem", how="left")
    for c in xen:
        bb[c] = pd.to_numeric(bb[c], errors="coerce")
    xen = drop_constant(bb, xen, "feature heatmap", sub=bb[bb.MolRem.isin(d28.MolRem)])
    note(f"XEN_ features: {len(xen)}")
    bb["cdc_bin"] = np.where(bb.Group.isin(["CDC", "CDC-like"]), 1.0, np.where(bb.Group == "non-CDC-like", 0.0, np.nan))
    feats = xen + ["tuft_pct_epithelium", "mast_per_mm2"]
    flab = {c: c[4:].replace("_", " ") for c in xen}
    flab.update({"tuft_pct_epithelium": "Tuft cells, % of epithelium (this analysis)",
                 "mast_per_mm2": "Mast cells per mm² (this analysis)"})
    note(f"feature heatmap: {len(bb)} biopsies with a QC core (Nancy (TMA), tuft and mast from the biopsy's core with "
         "most cells, as in Brief 1 -- the XEN_ features are per biopsy, so this heatmap is per biopsy, not per core)")
    d28f = d28[["MolRem", "esc_2y", "On_steroids"]].merge(bb.drop(columns=["esc_2y", "On_steroids"], errors="ignore"),
                                                          on="MolRem", how="left")
    stf = outcome_stats(bb, d28f, feats, flab)
    stf.attrs["unit"] = "biopsy"
    stf.to_csv(os.path.join(out, "feature_outcome_stats.csv"), index=False, float_format="%.6g")
    heatmap(stf, feats, flab, None, out, "feature_outcome_heatmap",
            "Cell-type features vs histology, CDC group and outcomes (spatial transcriptomics, per biopsy)")
    lg = stf[stf.test == "logit"].groupby("feature_column").log1p.first()
    note(f"logistic models: log1p(x) for {int(lg.sum())} of {len(lg)} features (% / per-mm2 by name); not transformed: "
         + (", ".join(sorted(lg.index[~lg.astype(bool)])) or "none"))
    big = stf[(stf.test == "logit") & (stf.effect > 20)]
    if len(big):
        note("!! OR per SD > 20 after log1p: " + ", ".join(f"{r.feature}:{r.column} {r.effect:.0f}" for _, r in big.iterrows()))

    # ---------------- single feature vs combination
    note("== single feature vs locked signature (28 biopsies)")
    s28 = d28.drop(columns=[c for c in d28.columns if c.startswith("XEN_")]).merge(bb[["MolRem"] + xen], on="MolRem", how="left")
    sf_feats = drop_constant(s28, nfe + xen + ["tuft_pct_epithelium", "mast_per_mm2"], "single features (the 28)")
    sflab = dict(nlab); sflab.update(flab)
    sflab.update({f"N{k}_pct_all": f"Niche N{k} (% of cells)" for k in range(1, 9)})
    single, A_sig, p_sig = single_feature_auc(s28, sf_feats, sflab, "signature", a.n_perm, a.seed, out)
    ctx.d28, ctx.bb, ctx.s28, ctx.single, ctx.A_sig, ctx.p_sig = d28, bb, s28, single, A_sig, p_sig
    return ctx


def write_notes(out, name):
    import importlib.metadata as md
    vers = []
    for pkg in ("numpy", "pandas", "scipy", "matplotlib"):
        try:
            vers.append(f"{pkg} {md.version(pkg)}")
        except Exception:
            pass
    note("software: python " + sys.version.split()[0] + ", " + ", ".join(vers) +
         "; logistic regression = Newton-Raphson with cluster-robust (sandwich) SE by Patient_ID, small-sample factor "
         "G/(G-1)(N-1)/(N-K); % and per-mm2 features as log1p(x), then z-scored; AUC permutation p = "
         "(1 + #|AUC_perm - 0.5| >= |AUC_obs - 0.5|) / (n_perm + 1)")
    with open(os.path.join(out, name), "w") as f:
        f.write("\n".join(f3.NOTES) + "\n")
    print(f"\nDone -> {out}")


def main(argv=None):
    a = parse_args(argv)
    ctx = load_all(a)
    run_brief2(a, ctx)
    write_notes(ctx.out, "fig3_brief2_notes.txt")


if __name__ == "__main__":
    main()
