#!/usr/bin/env python
"""05f_annotation_check_pdf.py -- look at the cells whose label is least certain.

After 05e_annotation_confidence.R (which cells) and 07c_he_autoalign.py (H&E in
the Xenium frame). One page per cell:

  top row     core overview (DAPI, cell circled, zoom window boxed)
              CONTEXT zoom (--zoom-um, default 120 um): every cell outlined (hull of the
                molecules Segger gave it): same label as the cell = yellow, the runner-up
                label = cyan, other labels grey (counts in the legend); the cell checked white
              H&E, the same window (same section, so the same cells)
              the call: label, runner-up, margin, transcripts, marker genes
  bottom row  MOLECULES close up (--close-um, default 40 um) on DAPI (neighbours dashed): filled = assigned by
                Segger to the cell, hollow = nearby but not in the cell;
                yellow = markers of its label, cyan = markers of the runner-up,
                white = other genes; bigger = higher quality (qv)
              H&E close up, the same window, cell outline
              transcripts per gene in the cell (what the call was made from)

    python 05f_annotation_check_pdf.py --project-dir /work/.../work_NTA_MTA \
        [--input-dir /work/.../NTA_MTA_input] [--cores TUM_j1,A_4F] [--top-only]

OUTPUT figures/05f_annotation_check/00_hardest_cells.pdf   the overall top list (05e, hardest first)
       figures/05f_annotation_check/00_easiest_cells.pdf   for comparison: the clearest cells of every label
       figures/05f_annotation_check/<slide>_<core>.pdf       per core: 1-3 cells per compartment
                                                              (first page: the core with the cells numbered)
       With --cores the overall list is not rewritten (add --top-only to get it for those cores only).
"""

import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "py"))
from xenium_io import PyramidImage, find_morphology_channels, pixel_size_um  # noqa: E402
from he_io import HEImage, he_matrix, load_he_transform, warp_he  # noqa: E402

OWN, RUN, OTHER = "#FFD21F", "#33D6FF", "#F2F2F2"
CTRL_RX = r"^(NegControl|BLANK|Unassigned|Deprecated|Intergenic|antisense)"


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--project-dir", required=True)
    p.add_argument("--segmentation", default="segger")
    p.add_argument("--slides-csv", default=os.path.join(HERE, "config", "slides.csv"))
    p.add_argument("--input-dir", default=None, help="folder holding the Xenium output folders, if slides.csv paths moved")
    p.add_argument("--xenium-dirs", default=None, help="SLIDE=path,SLIDE=path (overrides slides.csv)")
    p.add_argument("--segger-raw", default=None, help="default <project>/data/segmentation/segger_raw (<slide>/segger_segmentation.parquet)")
    p.add_argument("--cores", default=None, help="only these cores (comma separated)")
    p.add_argument("--top-only", action="store_true", help="only the overall top list")
    p.add_argument("--compartments", default=None, help="only these compartments, e.g. Immune")
    p.add_argument("--cores-csv", default=None, help="default <project>/tables/02_cores_all.csv (core circles)")
    p.add_argument("--zoom-um", type=float, default=120.0)
    p.add_argument("--close-um", type=float, default=40.0)
    p.add_argument("--dpi", type=float, default=150, help="image resolution in the PDF (higher = sharper, bigger files)")
    return p.parse_args(argv)


# --------------------------------------------------------------------------
def xenium_dirs(a):
    d = {}
    if os.path.exists(a.slides_csv):
        sl = pd.read_csv(a.slides_csv)
        for _, r in sl.iterrows():
            p = str(r["xenium_dir"])
            if not os.path.isabs(p):
                p = os.path.join(a.project_dir, p)
            if not os.path.isdir(p) and a.input_dir and os.path.isdir(os.path.join(a.input_dir, os.path.basename(p))):
                p = os.path.join(a.input_dir, os.path.basename(p))
            d[r["slide_id"]] = p
    if a.xenium_dirs:
        for kv in a.xenium_dirs.split(","):
            k, v = kv.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def segger_file(a, slide):
    base = a.segger_raw or os.path.join(a.project_dir, "data", "segmentation", "segger_raw")
    f = os.path.join(base, slide, "segger_segmentation.parquet")
    if os.path.exists(f):
        return f
    hits = sorted(glob.glob(os.path.join(base, slide, "**", "segger_segmentation.parquet"), recursive=True))
    return hits[0] if hits else None


def as_str(col):
    v = col.to_numpy(zero_copy_only=False) if hasattr(col, "to_numpy") else np.asarray(col)
    if v.dtype == object and len(v) and isinstance(v[0], (bytes, bytearray)):
        v = np.array([b.decode() for b in v], dtype=object)
    return v.astype(str)


def read_windows(path, windows, bin_um=50.0):
    """Rows of a (segger or transcripts) parquet inside any window (x0, y0, x1, y1): one pass."""
    import pyarrow.parquet as pq
    pf = pq.ParquetFile(path)
    names = pf.schema_arrow.names
    xc = "x" if "x" in names else "x_location"
    yc = "y" if "y" in names else "y_location"
    want = [c for c in (xc, yc, "feature_name", "segger_cell_id", "filtered", "qv", "transcript_id") if c in names]
    keys = set()
    for x0, y0, x1, y1 in windows:
        for bx in range(int(np.floor(x0 / bin_um)), int(np.floor(x1 / bin_um)) + 1):
            for by in range(int(np.floor(y0 / bin_um)), int(np.floor(y1 / bin_um)) + 1):
                keys.add(bx * 1_000_003 + by)
    keys = np.array(sorted(keys), dtype=np.int64)
    out = []
    for b in pf.iter_batches(columns=want, batch_size=2_000_000):
        x = b.column(xc).to_numpy(zero_copy_only=False).astype(float)
        y = b.column(yc).to_numpy(zero_copy_only=False).astype(float)
        k = np.floor(x / bin_um).astype(np.int64) * 1_000_003 + np.floor(y / bin_um).astype(np.int64)
        m = np.isin(k, keys)
        if not m.any():
            continue
        d = {"x": x[m], "y": y[m]}
        idx = np.nonzero(m)[0]
        if "feature_name" in want:
            d["gene"] = as_str(b.column("feature_name").take(idx))
        if "segger_cell_id" in want:
            d["cell"] = as_str(b.column("segger_cell_id").take(idx))
        if "filtered" in want:
            d["filtered"] = b.column("filtered").take(idx).to_numpy(zero_copy_only=False)
        if "qv" in want:
            d["qv"] = b.column("qv").take(idx).to_numpy(zero_copy_only=False).astype(float)
        out.append(pd.DataFrame(d))
    df = pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=["x", "y", "gene", "cell", "filtered", "qv"])
    if "cell" in df:
        ok = df["cell"].notna() & ~df["cell"].isin(["", "nan", "None", "-1", "UNASSIGNED"])
        if "filtered" in df:
            ok &= pd.Series(df["filtered"]).fillna(False).astype(bool).to_numpy()
        df.loc[~ok, "cell"] = None
    else:
        df["cell"] = None
    if "qv" not in df:
        df["qv"] = np.nan
    return df[~df["gene"].str.match(CTRL_RX)].reset_index(drop=True)


def stretch(a, lo=1, hi=99.7):
    a = a.astype(np.float32)
    nz = a[a > 0]
    if nz.size < 10:
        return np.zeros_like(a)
    l, h = np.percentile(nz, [lo, hi])
    return np.clip((a - l) / max(h - l, 1e-6), 0, 1) ** 0.8


def dapi_crop(img, px, x0, y0, x1, y1):
    r0, r1, c0, c1 = int(y0 / px), int(np.ceil(y1 / px)), int(x0 / px), int(np.ceil(x1 / px))
    a = img.read(max(r0, 0), max(r1, 0), max(c0, 0), max(c1, 0))
    return a, (max(c0, 0) * px, max(c0, 0) * px + a.shape[1] * px, max(r0, 0) * px + a.shape[0] * px, max(r0, 0) * px)


def hull(xy):
    from scipy.spatial import ConvexHull
    if len(xy) >= 3:
        try:
            h = ConvexHull(xy)
            v = xy[h.vertices]
            return np.vstack([v, v[:1]])
        except Exception:
            pass
    c = xy.mean(0) if len(xy) else np.array([0, 0])
    t = np.linspace(0, 2 * np.pi, 25)
    return np.c_[c[0] + 3 * np.cos(t), c[1] + 3 * np.sin(t)]


def scalebar(ax, x0, x1, y1, um, colour="white"):
    L = 10 if um <= 60 else (20 if um <= 150 else 100)
    xs = x0 + 0.05 * (x1 - x0)
    ys = y1 - 0.05 * um
    ax.plot([xs, xs + L], [ys, ys], color=colour, lw=2.5, solid_capstyle="butt")
    ax.text(xs + L / 2, ys - 0.025 * um, f"{L} um", color=colour, ha="center", va="bottom", fontsize=7)


# --------------------------------------------------------------------------
def page(pdf, r, ctx, a, tag=None):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, Rectangle

    x, y = float(r.x_um), float(r.y_um)
    own = [g for g in str(r.own_markers or "").split(";") if g]
    run = [g for g in str(r.runner_markers or "").split(";") if g and g not in own]
    seg_id = str(r.segger_cell_id)
    tx = ctx["tx"]
    Z, C = a.zoom_um / 2, a.close_um / 2
    win = tx[(tx.x.between(x - Z, x + Z)) & (tx.y.between(y - Z, y + Z))]
    mine = win[win.cell == seg_id]
    outline = hull(mine[["x", "y"]].to_numpy()) if len(mine) else hull(np.array([[x, y]]))

    fig = plt.figure(figsize=(17, 9.4), facecolor="black")
    outer = fig.add_gridspec(2, 1, height_ratios=[1, 1.3], hspace=0.13, left=0.02, right=0.985, top=0.91, bottom=0.07)
    top_gs = outer[0].subgridspec(1, 4, width_ratios=[1, 1, 1, 1.05], wspace=0.08)
    bot_gs = outer[1].subgridspec(1, 3, width_ratios=[1, 1, 0.8], wspace=0.1)
    if tag is None:
        tag = f"#{int(r.global_rank)} overall  |  " if pd.notna(r.get("global_rank")) else ""
    verdict = (f"but its transcripts look more like {r.runner_up}" if r.margin < 0
               else f"closest other label {r.runner_up}")
    fig.suptitle(f"{tag}{r.slide_id}  core {r.core_id}  |  {r.compartment}: called {r.label}, {verdict}  "
                 f"(margin {r.margin:+.2f})", color="white", fontsize=14, fontweight="bold")

    def dark(ax, title):
        ax.set_facecolor("black"); ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values():
            s.set_color("#444")
        ax.set_title(title, color="white", fontsize=9.5)

    # core overview
    ax = fig.add_subplot(top_gs[0]); dark(ax, f"core {r.core_id} (DAPI; dashed = core circle from 02)")
    ov, ext = ctx["core_img"].get(r.core_id, (None, None))
    if ov is not None:
        ax.imshow(stretch(ov), cmap="gray", extent=ext)
    circ = ctx["core_circle"].get(r.core_id)
    if circ is not None:
        ax.add_patch(Circle(circ[:2], circ[2], fill=False, ec="#5BE37D", lw=1, ls=(0, (4, 3))))
    ax.add_patch(Rectangle((x - Z, y - Z), 2 * Z, 2 * Z, fill=False, ec="#FF5A5A", lw=1))
    ax.add_patch(Circle((x, y), Z * 0.18, fill=False, ec="#FF5A5A", lw=1.6))
    if ext:                                               # widened if the cell lies outside its core
        ax.set_xlim(min(ext[0], x - Z), max(ext[1], x + Z)); ax.set_ylim(max(ext[2], y + Z), min(ext[3], y - Z))
    ax.set_aspect("equal")

    # context zoom: neighbours outlined -- same label yellow, runner-up label cyan, others grey
    ax = fig.add_subplot(top_gs[1]); dark(ax, f"context {a.zoom_um:.0f} um: neighbours by label (cell checked = white)")
    d, e = dapi_crop(ctx["dapi"], ctx["dpx"], x - Z, y - Z, x + Z, y + Z)
    ax.imshow(stretch(d) * 0.55, cmap="gray", extent=e, vmin=0, vmax=1)
    labs_here, hulls = {}, []
    for cid, g in win[win.cell.notna()].groupby("cell"):
        lab = ctx["labels"].get(f"{r.slide_id}_{cid}")
        if lab is None or cid == seg_id:
            continue
        col, lw = (OWN, 1.1) if lab == r.label else (RUN, 1.1) if lab == r.runner_up else ("#8C8C8C", 0.7)
        h = hull(g[["x", "y"]].to_numpy())
        hulls.append(h)
        ax.plot(h[:, 0], h[:, 1], color=col, lw=lw)
        labs_here[lab] = labs_here.get(lab, 0) + 1
    ax.plot(outline[:, 0], outline[:, 1], color="black", lw=3.6)
    ax.plot(outline[:, 0], outline[:, 1], color="white", lw=2.0)
    ax.set_xlim(x - Z, x + Z); ax.set_ylim(y + Z, y - Z); ax.set_aspect("equal")
    scalebar(ax, x - Z, x + Z, y + Z, a.zoom_um)
    others = sorted(((l, n) for l, n in labs_here.items() if l not in (r.label, r.runner_up)), key=lambda kv: -kv[1])
    hand = [Line2D([0], [0], color=OWN, lw=2.5), Line2D([0], [0], color=RUN, lw=2.5)]
    names = [f"{r.label} ({labs_here.get(r.label, 0)}) = same label", f"{r.runner_up} ({labs_here.get(r.runner_up, 0)}) = runner-up"]
    for l, n in others[:6]:
        hand.append(Line2D([0], [0], color="#8C8C8C", lw=1.5)); names.append(f"{l} ({n})")
    if len(others) > 6:
        hand.append(Line2D([0], [0], color="#8C8C8C", lw=1.5)); names.append(f"{len(others) - 6} more labels ({sum(n for _, n in others[6:])})")
    ax.legend(hand, names, loc="upper left", fontsize=6.5, framealpha=0.65,
              facecolor="black", labelcolor="white", edgecolor="#555")

    # H&E zoom
    ax = fig.add_subplot(top_gs[2]); dark(ax, f"H&E, same {a.zoom_um:.0f} um window")
    if ctx["he"] is not None:
        M = he_matrix(ctx["G"], ctx["cores_tf"], r.core_id)
        ax.imshow(warp_he(ctx["he"], M, x - Z, y - Z, x + Z, y + Z, out_um=0.25), extent=(x - Z, x + Z, y + Z, y - Z))
        ax.plot(outline[:, 0], outline[:, 1], color="black", lw=1.6, ls=(0, (3, 2)))
        scalebar(ax, x - Z, x + Z, y + Z, a.zoom_um, colour="black")
    else:
        ax.text(0.5, 0.5, ctx["he_msg"], color="white", ha="center", va="center", transform=ax.transAxes, fontsize=9)
    ax.set_xlim(x - Z, x + Z); ax.set_ylim(y + Z, y - Z); ax.set_aspect("equal")

    # info
    ax = fig.add_subplot(top_gs[3]); dark(ax, "the call")
    lines = [f"label        {r.label}", f"runner-up    {r.runner_up}",
             f"r(label)     {r.r_own:.2f}", f"r(runner-up) {r.r_runner:.2f}", f"margin       {r.margin:+.2f}",
             "", f"transcripts  {int(r.n_tx)}", f"genes        {int(r.n_genes)}"]
    if pd.notna(r.get("cell_area")):
        lines.append(f"area         {r.cell_area:.0f} um2")
    lines += ["", "markers of the label:", "  " + ", ".join(own) if own else "  -",
              "markers of the runner-up:", "  " + ", ".join(run) if run else "  -", "",
              f"cell {r.cell}", f"position {x:.0f}, {y:.0f} um",
              f"rank in core/{r.compartment}: {int(r.rank_in_core_compartment)}" if pd.notna(r.get("rank_in_core_compartment")) else ""]
    ax.text(0.03, 0.97, "\n".join(lines), color="white", va="top", ha="left", family="monospace", fontsize=8.6,
            transform=ax.transAxes)
    chk = str(r.get("core_check", "") or "")
    if chk and chk not in ("ok", "nan"):
        ax.text(0.03, 0.14, f"core: {chk}", color="#FF5A5A", fontsize=8.6, fontweight="bold", transform=ax.transAxes)
    ax.text(0.03, 0.03, "margin = similarity to own label - to runner-up\n< 0: the cell looks more like the runner-up",
            color="#AAAAAA", fontsize=7, transform=ax.transAxes)

    # molecules close up
    ax = fig.add_subplot(bot_gs[0]); dark(ax, f"molecules, {a.close_um:.0f} um: filled = assigned to this cell, hollow = not")
    d, e = dapi_crop(ctx["dapi"], ctx["dpx"], x - C, y - C, x + C, y + C)
    ax.imshow(stretch(d) * 0.6, cmap="gray", extent=e, vmin=0, vmax=1)
    for h in hulls:                                       # neighbour outlines: spill-over from them?
        ax.plot(h[:, 0], h[:, 1], color="#9A9A9A", lw=0.7, ls=(0, (2, 2)), zorder=1)
    near = win[(win.x.between(x - C, x + C)) & (win.y.between(y - C, y + C))]
    qv = near["qv"].to_numpy(float)
    size = np.where(np.isnan(qv), 14, np.clip((qv - 10) / 2, 4, 22))
    ins = (near.cell == seg_id).to_numpy()
    for genes, col, z, lab in ((None, OTHER, 2, "other genes"), (run, RUN, 3, "runner-up markers"), (own, OWN, 4, "label markers")):
        sel = ~near.gene.isin(own + run) if genes is None else near.gene.isin(genes)
        sel = sel.to_numpy()
        f = sel & ins
        h = sel & ~ins
        s = 0.55 if genes is None else 1.0
        if h.any() and genes is not None:
            ax.scatter(near.x[h], near.y[h], s=size[h] * s, facecolors="none", edgecolors=col, linewidths=0.8, zorder=z, alpha=0.8)
        if f.any():
            ax.scatter(near.x[f], near.y[f], s=size[f] * s, c=col, edgecolors="black", linewidths=0.4, zorder=z + 1)
    ax.plot(outline[:, 0], outline[:, 1], color="white", lw=1.4, zorder=6)
    ax.set_xlim(x - C, x + C); ax.set_ylim(y + C, y - C); ax.set_aspect("equal")
    scalebar(ax, x - C, x + C, y + C, a.close_um)
    ax.legend(handles=[Line2D([0], [0], marker="o", ls="", mfc=OWN, mec="black", ms=7, label="label markers"),
                       Line2D([0], [0], marker="o", ls="", mfc=RUN, mec="black", ms=7, label="runner-up markers"),
                       Line2D([0], [0], marker="o", ls="", mfc=OTHER, mec="black", ms=5, label="other genes"),
                       Line2D([0], [0], marker="o", ls="", mfc="none", mec="#CCCCCC", ms=7, label="not in this cell")],
              loc="upper center", bbox_to_anchor=(0.5, -0.01), ncol=4, fontsize=7.5, facecolor="black",
              labelcolor="white", edgecolor="#555", framealpha=0.7)

    # H&E close up
    ax = fig.add_subplot(bot_gs[1]); dark(ax, f"H&E close up, {a.close_um:.0f} um")
    if ctx["he"] is not None:
        M = he_matrix(ctx["G"], ctx["cores_tf"], r.core_id)
        ax.imshow(warp_he(ctx["he"], M, x - C, y - C, x + C, y + C, out_um=0.1), extent=(x - C, x + C, y + C, y - C))
        ax.plot(outline[:, 0], outline[:, 1], color="black", lw=1.4, ls=(0, (3, 2)))
        scalebar(ax, x - C, x + C, y + C, a.close_um, colour="black")
    ax.set_xlim(x - C, x + C); ax.set_ylim(y + C, y - C); ax.set_aspect("equal")

    # transcripts per gene in the cell
    ax = fig.add_subplot(bot_gs[2]); ax.set_facecolor("black")
    gc = mine.gene.value_counts() if len(mine) else pd.Series(dtype=int)
    if not len(gc) and isinstance(r.genes_in_cell, str):
        gc = pd.Series({kv.split(":")[0]: int(kv.split(":")[1]) for kv in r.genes_in_cell.split(";") if ":" in kv})
    gc = gc.sort_values(ascending=False).head(20)[::-1]
    cols = [OWN if g in own else RUN if g in run else "#9A9A9A" for g in gc.index]
    ax.barh(range(len(gc)), gc.to_numpy(), color=cols)
    ax.set_yticks(range(len(gc))); ax.set_yticklabels(gc.index, fontsize=7.5, color="white")
    ax.tick_params(colors="white", labelsize=7.5)
    for s in ax.spines.values():
        s.set_color("#666")
    ax.set_title("transcripts per gene in this cell (top 20)\nyellow = label markers, cyan = runner-up markers",
                 color="white", fontsize=9.5)
    pdf.savefig(fig, facecolor="black", dpi=a.dpi)
    plt.close(fig)


COMP_COL = {"Epithelial": "#FF9F1C", "Immune": "#FF4FD8", "Stroma": "#5BE37D"}


def cover(pdf, title, rows, ctx=None, a=None):
    """Table of the cells (with their page) and, for a single core, the core with the cells numbered."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    fig = plt.figure(figsize=(17, 9.4))
    fig.text(0.03, 0.95, title, fontsize=16, fontweight="bold", va="top")
    t = rows[["core_id", "compartment", "label", "runner_up", "margin", "n_tx"]].copy()
    t.insert(0, "page", range(2, len(t) + 2))
    t["margin"] = t["margin"].map(lambda v: f"{v:+.2f}")
    fig.text(0.03, 0.89, t.head(60).to_string(index=False), family="monospace", fontsize=8, va="top")
    fig.text(0.03, 0.06, "One page per cell.   margin = how much more the cell's transcripts resemble its own label than "
             "the runner-up (Pearson r over the marker genes of the compartment, 05e); < 0: looks more like the "
             "runner-up -> check.   H&E: same section, aligned by 07c.", fontsize=9, va="bottom", wrap=True)
    one_core = ctx is not None and rows.core_id.nunique() == 1
    if one_core and ctx["core_img"].get(rows.core_id.iloc[0], (None, None))[0] is not None:
        ov, ext = ctx["core_img"][rows.core_id.iloc[0]]
        ax = fig.add_axes([0.47, 0.1, 0.5, 0.8])
        ax.imshow(stretch(ov) * 0.7, cmap="gray", extent=ext, vmin=0, vmax=1)
        circ = ctx["core_circle"].get(rows.core_id.iloc[0])
        if circ is not None:
            from matplotlib.patches import Circle
            ax.add_patch(Circle(circ[:2], circ[2], fill=False, ec="#5BE37D", lw=1, ls=(0, (4, 3))))
        for k, (_, r) in enumerate(rows.iterrows()):
            col = COMP_COL.get(r.compartment, "white")
            ax.scatter([r.x_um], [r.y_um], s=160, facecolors="none", edgecolors=col, linewidths=1.6)
            ax.annotate(str(k + 2), (r.x_um, r.y_um), xytext=(7, 7), textcoords="offset points", color=col,
                        fontsize=9, fontweight="bold")
        ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_aspect("equal")
        ax.set_xticks([]); ax.set_yticks([]); ax.set_facecolor("black")
        ax.set_title("where the cells are (number = page)", fontsize=10)
        ax.legend(handles=[Line2D([0], [0], marker="o", ls="", mfc="none", mec=c, mew=1.6, ms=9, label=k)
                           for k, c in COMP_COL.items()], loc="upper right", fontsize=8,
                  facecolor="black", labelcolor="white", edgecolor="#555")
    pdf.savefig(fig, dpi=a.dpi if a else 150); plt.close(fig)


# --------------------------------------------------------------------------
def main(argv=None):
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib.backends.backend_pdf import PdfPages

    a = parse_args(argv)
    seg = a.segmentation
    exp = os.path.join(a.project_dir, "data", "export")
    hard = pd.read_csv(os.path.join(exp, f"05e_hard_cells_{seg}.csv"), dtype={"segger_cell_id": str, "cell": str})
    lab = pd.read_csv(os.path.join(exp, f"05e_cell_labels_{seg}.csv.gz"), dtype={"cell": str})
    colours = dict(pd.read_csv(os.path.join(exp, f"05e_label_colours_{seg}.csv")).values)
    if a.cores:
        keep = set(c.strip() for c in a.cores.split(","))
        hard = hard[hard.core_id.isin(keep)]
    if a.compartments:
        hard = hard[hard.compartment.isin([c.strip() for c in a.compartments.split(",")])]
    cf = a.cores_csv or os.path.join(a.project_dir, "tables", "02_cores_all.csv")
    cores_all = pd.read_csv(cf) if os.path.exists(cf) else pd.DataFrame()
    out_dir = os.path.join(a.project_dir, "figures", "05f_annotation_check")
    os.makedirs(out_dir, exist_ok=True)
    xd = xenium_dirs(a)
    ctxs = {}
    for slide in sorted(hard.slide_id.unique()):
        h = hard[hard.slide_id == slide]
        xdir = xd.get(slide)
        if not xdir or not os.path.isdir(xdir):
            print(f"!! Xenium folder of {slide} not found ({xdir}) -- skipped. Use --input-dir or --xenium-dirs.")
            continue
        print(f"{slide}: {len(h)} cells, Xenium folder {xdir}")
        dpath = find_morphology_channels(xdir)["dapi"]
        dpx = pixel_size_um(xdir)
        ctx = {"dapi": PyramidImage(dpath, level=0, channel=0), "dpx": dpx, "colours": colours}
        # core overviews at ~2 um
        k = 0
        while True:
            im = PyramidImage(dpath, level=k, channel=0)
            if dpx * im.downsample >= 1.7 or k >= im.n_levels - 1:
                break
            k += 1
        lvl_px = dpx * im.downsample
        ctx["core_img"] = {}
        ls = lab[lab.slide_id == slide]
        ctx["core_circle"] = {}
        cc = cores_all[cores_all.slide_id == slide] if len(cores_all) else cores_all
        for cid in ls.core_id.dropna().unique():
            k = cc[cc.core_id == cid] if len(cc) else cc
            if len(k):
                ctx["core_circle"][cid] = (float(k.x_center.iloc[0]), float(k.y_center.iloc[0]), float(k.radius.iloc[0]))
        for cid in h.core_id.unique():
            if cid in ctx["core_circle"]:
                cx, cy, rr = ctx["core_circle"][cid]
                x0, x1, y0, y1 = cx - 1.3 * rr, cx + 1.3 * rr, cy - 1.3 * rr, cy + 1.3 * rr
            else:
                c = ls[ls.core_id == cid]
                x0, x1, y0, y1 = c.x_um.min() - 30, c.x_um.max() + 30, c.y_um.min() - 30, c.y_um.max() + 30
            ctx["core_img"][cid] = dapi_crop(im, lvl_px, x0, y0, x1, y1)
        ctx["labels"] = dict(zip(ls.cell, ls.label))
        # H&E
        tf = os.path.join(a.project_dir, "data", "registration", f"transforms_he_{slide}.json")
        ctx["he"], ctx["G"], ctx["cores_tf"] = None, None, {}
        ctx["he_msg"] = f"no H&E transform\n({os.path.basename(tf)})\nrun 07c_he_autoalign.py first"
        if os.path.exists(tf):
            G, cores_tf, meta = load_he_transform(tf)
            try:
                ctx["he"] = HEImage(meta.get("he_image"), meta.get("he_pixel_size_um"))
                ctx["G"], ctx["cores_tf"] = G, cores_tf
            except Exception as e:  # moved image
                ctx["he_msg"] = f"H&E image not readable:\n{e}"
        # molecules in all windows of this slide
        Z = a.zoom_um / 2 + 5
        wins = [(x - Z, y - Z, x + Z, y + Z) for x, y in zip(h.x_um, h.y_um)]
        sf = segger_file(a, slide)
        if sf:
            print(f"  reading molecules from {sf}")
            ctx["tx"] = read_windows(sf, wins)
        else:
            tp = os.path.join(xdir, "transcripts.parquet")
            print(f"  !! no segger_segmentation.parquet for {slide} -- molecules from {tp}, no cell assignment shown")
            ctx["tx"] = read_windows(tp, wins)
        print(f"  {len(ctx['tx']):,} molecules in the windows")
        ctxs[slide] = ctx

    # overall top list
    top = hard[hard.global_rank.notna()].sort_values("global_rank")
    top = top[top.slide_id.isin(ctxs)]
    if len(top) and (a.top_only or not a.cores):     # --cores: the overall list is left as it is
        f = os.path.join(out_dir, "00_hardest_cells.pdf")
        with PdfPages(f) as pdf:
            cover(pdf, f"The {len(top)} hardest calls overall ({seg})", top, a=a)
            for _, r in top.iterrows():
                page(pdf, r, ctxs[r.slide_id], a)
        print(f"-> {f}")
    # the clearest calls per label, for comparison
    easy = hard[hard.easy_rank.notna()].sort_values("easy_rank") if "easy_rank" in hard else hard.iloc[:0]
    easy = easy[easy.slide_id.isin(ctxs)]
    if "easy_rank" not in hard:
        print("!! no easiest-cells PDF: the 05e output has no 'easy_rank' column -- it was made by an older "
              "05e_annotation_confidence.R; re-run the current 05e, then 05f")
    elif not len(easy):
        print("!! no easiest-cells PDF: no cell with easy_rank in the selected slides / cores / compartments")
    if len(easy) and (a.top_only or not a.cores):
        f = os.path.join(out_dir, "00_easiest_cells.pdf")
        with PdfPages(f) as pdf:
            cover(pdf, f"The clearest calls: the {len(easy)} cells with the highest margin, per label ({seg})", easy, a=a)
            for _, r in easy.iterrows():
                page(pdf, r, ctxs[r.slide_id], a, tag=f"clearest {r.label}  |  ")
        print(f"-> {f}")
    if a.top_only:
        return
    per = hard[hard.rank_in_core_compartment.notna() & hard.slide_id.isin(ctxs)]
    for (slide, cid), g in per.groupby(["slide_id", "core_id"]):
        g = g.sort_values(["compartment", "rank_in_core_compartment"])
        f = os.path.join(out_dir, f"{slide}_{str(cid).replace('/', '-')}.pdf")
        with PdfPages(f) as pdf:
            cover(pdf, f"{slide} core {cid}: the least certain calls per compartment", g, ctxs[slide], a)
            for _, r in g.iterrows():
                page(pdf, r, ctxs[slide], a)
    print(f"-> {per.groupby(['slide_id', 'core_id']).ngroups} core PDFs in {out_dir}")


if __name__ == "__main__":
    main()
