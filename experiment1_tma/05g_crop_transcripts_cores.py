#!/usr/bin/env python
"""05g_crop_transcripts_cores.py -- Xenium transcripts of the TMA cores, for an outside
comparison (e.g. RNA-FISH dot counts in the same masks).

One row per transcript inside a core box (the same box 03b uses to give segger cells
their core: centre +/- radius x CORE_MAX_DIST_FACTOR, from tables/02_cores_all.csv).
ALL transcripts are kept, whatever their qv, so the receiver can choose the threshold.

Columns of <slide>_transcripts_in_cores.parquet (and .csv.gz with --csv):
  core_id            core of the transcript (core box, first match)
  core_dist_rel      distance to the core centre / core radius (<= 1 = inside the 02 core circle)
  x_um, y_um, z_um   Xenium microns (x = column, y = row, y grows downwards)
  gene               feature name
  feature_type       "Gene Expression" or the control class (negative control probe, blank, ...)
  qv                 Xenium quality value (Phred-like; 10x uses qv >= 20)
  overlaps_nucleus   Xenium's flag (if present in transcripts.parquet)
  xenium_assigned    True if 10x's own segmentation assigned it to a cell
  segger_kept        True if segger assigned it to a cell and kept it (filtered == True)
  in_analysed_cell   True if that segger cell is in the analysed object, i.e. counted in 05c
  cell_label, compartment, lineage   of that cell (from 05c's per-cell export; empty otherwise)
  cellscape_core     CellScape name of the core (e.g. C_1-j), when 02 used the 02b grid
  x_cellscape_um, y_cellscape_um   the same position in the CellScape scan (microns, file orientation;
                     CellScape pixel = micron / 0.18). From 02b's transform: per core, the core's
                     CellScape centre + the 02b rotation/scale applied to the offset from the core's
                     Xenium centre (serial sections: exact to the core, approximate inside it)

No patient or sample identifiers are written (05c's patient_id column is NOT carried over).
The cell ids themselves are left out unless --with-cell-ids.

Also writes
  <slide>_per_core_summary.csv   per core: transcripts (genes) at qv >= 0 / 20, kept by segger,
                                 in analysed cells, per compartment
  <slide>_README.txt             the column list above + the qv check below

The qv check: segger's output is joined to transcripts.parquet, and the script reports how
many qv < 20 transcripts segger kept. That answers whether segger itself filtered on qv.

Usage (NTA/MTA project, on a node with enough memory, ~3x the transcripts.parquet size):
  python 05g_crop_transcripts_cores.py --project-dir /work_ikmb/sukmb430/Spatial_TMA/work_NTA_MTA \\
      --slide-id TMA_TUMOR [--xenium-dir <its Xenium outs folder>] [--cores C_1-a,C_1-b] [--csv]
"""

import argparse
import glob
import json
import os
import sys

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.dataset as ds

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "py"))
from xenium_io import _as_str, feature_type  # noqa: E402

QV_REF = 20.0


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--project-dir", required=True)
    p.add_argument("--slide-id", required=True)
    p.add_argument("--xenium-dir", default=None,
                   help="the slide's Xenium outs folder (holds transcripts.parquet); "
                        "default: xenium_dir of the slide in config/slides.csv")
    p.add_argument("--cores-csv", default=None, help="default: <project>/tables/02_cores_all.csv")
    p.add_argument("--cores", default=None, help="comma-separated core ids (default: all cores of the slide)")
    p.add_argument("--segger-parquet", default=None,
                   help="default: <project>/data/segmentation/segger_raw/<slide>/segger_segmentation.parquet")
    p.add_argument("--cells-csv", default=None,
                   help="05c per-cell export; default: <project>/data/export/05c_checkpoint_cells_segger_<slide>.csv.gz")
    p.add_argument("--out-dir", default=None, help="default: <project>/data/export/05g_transcripts_cores")
    p.add_argument("--cellscape-json", default=None,
                   help="02b transform; default: <scripts>/config/core_grid/<slide>_cellscape_to_xenium.json")
    p.add_argument("--csv", action="store_true", help="also write a .csv.gz (large)")
    p.add_argument("--with-cell-ids", action="store_true", help="add the segger cell id column")
    return p.parse_args(argv)


def find_xenium_dir(a):
    """--xenium-dir, else the slide's xenium_dir in config/slides.csv (relative to the project dir)."""
    if a.xenium_dir and os.path.isfile(os.path.join(a.xenium_dir, "transcripts.parquet")):
        return a.xenium_dir
    if a.xenium_dir:
        print(f"NOTE: no transcripts.parquet in {a.xenium_dir} -- looking the slide up in config/slides.csv")
    here = os.path.dirname(os.path.abspath(__file__))
    for f in (os.path.join(here, "config", "slides.csv"), os.path.join(a.project_dir, "config", "slides.csv")):
        if not os.path.isfile(f):
            continue
        sl = pd.read_csv(f)
        row = sl[sl["slide_id"].astype(str) == a.slide_id]
        if row.empty:
            continue
        d = str(row["xenium_dir"].iloc[0])
        if not os.path.isabs(d):
            d = os.path.join(a.project_dir, d)
        if os.path.isfile(os.path.join(d, "transcripts.parquet")):
            print(f"Xenium folder of {a.slide_id} (from {f}): {d}")
            return d
        hits = sorted(glob.glob(os.path.join(d, "**", "transcripts.parquet"), recursive=True))
        if len(hits) == 1:
            print(f"Xenium folder of {a.slide_id} (from {f}): {os.path.dirname(hits[0])}")
            return os.path.dirname(hits[0])
        raise FileNotFoundError(f"slides.csv gives {d} for {a.slide_id}, but there is no transcripts.parquet "
                                f"there -- give --xenium-dir <the Xenium outs folder>")
    # last resort: <project>/input/**/transcripts.parquet, the one whose path names the slide
    hits = sorted(glob.glob(os.path.join(a.project_dir, "input", "**", "transcripts.parquet"), recursive=True))
    mine = [h for h in hits if a.slide_id.lower() in h.lower()]
    pick = mine if mine else hits
    if len(pick) == 1:
        print(f"Xenium folder of {a.slide_id} (found under {a.project_dir}/input): {os.path.dirname(pick[0])}")
        return os.path.dirname(pick[0])
    listing = "\n  ".join(hits) if hits else "(none under <project>/input)"
    raise FileNotFoundError("the Xenium outs folder of the slide (the folder with transcripts.parquet) is "
                            "needed: give --xenium-dir <that folder>. transcripts.parquet files found:\n  " + listing)


def cellscape_coords(a, cores, tx):
    """Per transcript CellScape microns: core's CellScape centre + A^-1 (xenium - core's Xenium centre)."""
    here = os.path.dirname(os.path.abspath(__file__))
    jf = a.cellscape_json or os.path.join(here, "config", "core_grid", f"{a.slide_id}_cellscape_to_xenium.json")
    if not os.path.isfile(jf):
        print(f"NOTE: {jf} not found -- no CellScape coordinates (give --cellscape-json)")
        return None, None, None
    info = json.load(open(jf))
    A = np.asarray(info["A"], dtype=np.float64)
    t = np.asarray(info["t"], dtype=np.float64)
    Ai = np.linalg.inv(A)
    xc = cores["x_center"].to_numpy(dtype=np.float64)
    yc = cores["y_center"].to_numpy(dtype=np.float64)
    # default centre: global inverse of the Xenium centre
    cs_c = (np.column_stack([xc, yc]) - t) @ Ai.T
    how = "global 02b transform"
    if "cellscape_core" in cores.columns:
        cs = []
        for f in info.get("cellscape_cores_csv", []) or []:
            if os.path.isfile(f):
                cs.append(pd.read_csv(f, usecols=lambda c: c in ("core", "centroid_x_um", "centroid_y_um")))
        if cs:
            cs = pd.concat(cs, ignore_index=True).drop_duplicates("core").set_index("core")
            name = cores["cellscape_core"].astype(str)
            hit = name.isin(cs.index).to_numpy()
            cs_c[hit, 0] = cs.loc[name[hit], "centroid_x_um"].to_numpy()
            cs_c[hit, 1] = cs.loc[name[hit], "centroid_y_um"].to_numpy()
            how = f"per core (CellScape centre of {hit.sum()}/{len(cores)} cores) + 02b rotation/scale"
        else:
            print("NOTE: CellScape core table of 02b not found -- CellScape coordinates from the global transform")
    k = tx["core_k"].to_numpy()
    d = np.column_stack([tx["x_um"].to_numpy() - xc[k], tx["y_um"].to_numpy() - yc[k]]) @ Ai.T
    print(f"CellScape coordinates: {how} ({jf})")
    return (cs_c[k, 0] + d[:, 0]).round(2), (cs_c[k, 1] + d[:, 1]).round(2), how


def assign_core(x, y, cores):
    out = np.full(len(x), -1, dtype=np.int32)
    for k, c in enumerate(cores.itertuples(index=False)):
        m = (out < 0) & (x >= c.xmin) & (x < c.xmax) & (y >= c.ymin) & (y < c.ymax)
        out[m] = k
    return out


def read_transcripts(path, cores):
    """Transcripts inside the core boxes, all qv."""
    dset = ds.dataset(path)
    names = dset.schema.names
    want = [c for c in ["transcript_id", "x_location", "y_location", "z_location", "feature_name", "qv",
                        "cell_id", "overlaps_nucleus"] if c in names]
    for need in ("x_location", "y_location", "feature_name", "qv"):
        if need not in want:
            raise ValueError(f"{path} lacks column {need}")
    bbox = ((ds.field("x_location") >= float(cores.xmin.min())) & (ds.field("x_location") < float(cores.xmax.max())) &
            (ds.field("y_location") >= float(cores.ymin.min())) & (ds.field("y_location") < float(cores.ymax.max())))
    parts, row0, n_all, n_all_q = [], 0, 0, 0
    for batch in dset.to_batches(columns=want, batch_size=5_000_000):
        n = batch.num_rows
        x = batch.column("x_location").to_numpy().astype(np.float64)
        y = batch.column("y_location").to_numpy().astype(np.float64)
        k = assign_core(x, y, cores)
        sel = np.flatnonzero(k >= 0)
        n_all += n
        n_all_q += int(np.sum(batch.column("qv").to_numpy() >= QV_REF))
        if len(sel):
            d = {"row_index": (row0 + sel).astype(np.int64), "core_k": k[sel], "x_um": x[sel], "y_um": y[sel]}
            take = pa.array(sel)
            for c in want:
                if c in ("x_location", "y_location"):
                    continue
                col = batch.column(c).take(take)
                if c in ("feature_name", "transcript_id", "cell_id") and (pa.types.is_binary(col.type) or
                                                                          pa.types.is_large_binary(col.type)):
                    col = _as_str(col)
                d[c] = col.to_numpy(zero_copy_only=False)
            parts.append(pd.DataFrame(d))
        row0 += n
    del bbox
    tx = pd.concat(parts, ignore_index=True)
    print(f"transcripts.parquet: {n_all:,} rows ({n_all_q:,} with qv >= {QV_REF:g}); "
          f"{len(tx):,} inside the {len(cores)} core boxes")
    return tx, n_all


def xenium_assigned(cid):
    s = pd.Series(cid)
    if pd.api.types.is_integer_dtype(s):
        return (s >= 0).to_numpy()
    s = s.astype(str)
    return ((s != "UNASSIGNED") & (s != "") & (s != "None") & (s != "nan")).to_numpy()


def _pos_key(x, y, f):
    return (np.round(np.asarray(x, dtype=np.float64), 2).astype(str).astype(object) + "|" +
            np.round(np.asarray(y, dtype=np.float64), 2).astype(str).astype(object) + "|" +
            pd.Series(f).astype(str).to_numpy(dtype=object))


def join_segger(tx, seg_path, n_all):
    """segger_cell_id + filtered for every transcript of tx; checks the join on x/y/gene."""
    sset = ds.dataset(seg_path)
    cols = sset.schema.names
    print(f"segger output columns: {', '.join(cols)}")
    take = [c for c in ["row_index", "transcript_id", "segger_cell_id", "filtered", "x", "y", "feature_name"] if c in cols]
    seg = sset.to_table(columns=take).to_pandas()
    print(f"segger output: {len(seg):,} rows (transcripts.parquet has {n_all:,})")
    if "transcript_id" in seg.columns and "transcript_id" in tx.columns:
        key = "transcript_id"
    elif "row_index" in seg.columns:
        key = "row_index"
    else:
        raise ValueError("segger output has neither transcript_id nor row_index -- cannot join")
    seg = seg.drop_duplicates(key)
    m = tx[[key, "x_um", "y_um", "feature_name"]].merge(seg, on=key, how="left", indicator=True)
    found = (m["_merge"] == "both").to_numpy()
    if {"x", "y"}.issubset(m.columns) and found.any():
        ok = (np.abs(m["x"].to_numpy() - m["x_um"].to_numpy()) < 0.05) & \
             (np.abs(m["y"].to_numpy() - m["y_um"].to_numpy()) < 0.05)
        if "feature_name_y" in m.columns:
            ok &= m["feature_name_x"].astype(str).to_numpy() == m["feature_name_y"].astype(str).to_numpy()
        bad = float(np.mean(~ok[found]))
        print(f"join on {key}: {found.mean():.1%} of the core transcripts found in segger's output; "
              f"position/gene mismatch among them: {bad:.2%}")
        if bad > 0.01 and {"x", "y", "feature_name"}.issubset(seg.columns):
            # segger numbered a filtered input (e.g. qv-filtered): join on position + gene instead
            print(f"  {key} does not line up -- joining on x/y/gene instead")
            seg = seg.assign(_k=_pos_key(seg["x"], seg["y"], seg["feature_name"])).drop_duplicates("_k")
            m = pd.DataFrame({"_k": _pos_key(tx["x_um"], tx["y_um"], tx["feature_name"])}).merge(
                seg, on="_k", how="left", indicator=True)
            found = (m["_merge"] == "both").to_numpy()
            print(f"  join on x/y/gene: {found.mean():.1%} of the core transcripts found in segger's output")
        elif bad > 0.01:
            raise RuntimeError(f"segger rows do not line up with transcripts.parquet on {key} "
                               f"({bad:.1%} mismatches) -- stop; tell Claude the column list above")
    in_seg = found
    filt = m["filtered"].fillna(False).astype(bool).to_numpy() if "filtered" in m.columns else found
    scell = m["segger_cell_id"].to_numpy(dtype=object)
    kept = in_seg & filt & pd.notna(scell)
    return in_seg, kept, scell


def main(argv=None):
    a = parse_args(argv)
    pd_ = a.project_dir
    cores_csv = a.cores_csv or os.path.join(pd_, "tables", "02_cores_all.csv")
    seg_path = a.segger_parquet or os.path.join(pd_, "data", "segmentation", "segger_raw", a.slide_id,
                                                "segger_segmentation.parquet")
    if os.path.isdir(seg_path):
        hits = sorted(glob.glob(os.path.join(seg_path, "**", "segger_segmentation.parquet"), recursive=True))
        seg_path = hits[0] if hits else seg_path
    cells_csv = a.cells_csv or os.path.join(pd_, "data", "export", f"05c_checkpoint_cells_segger_{a.slide_id}.csv.gz")
    out_dir = a.out_dir or os.path.join(pd_, "data", "export", "05g_transcripts_cores")
    os.makedirs(out_dir, exist_ok=True)

    a.xenium_dir = find_xenium_dir(a)
    cores = pd.read_csv(cores_csv)
    cores = cores[(cores["slide_id"] == a.slide_id) & cores["core_id"].notna()].reset_index(drop=True)
    if a.cores:
        want = [c.strip() for c in a.cores.split(",") if c.strip()]
        short = cores["core_id"].astype(str).str.replace(f"^{a.slide_id}_", "", regex=True)
        cores = cores[cores["core_id"].isin(want) | short.isin(want)].reset_index(drop=True)
    if cores.empty:
        raise ValueError(f"no cores of slide {a.slide_id} in {cores_csv} (check --slide-id / --cores)")
    print(f"{len(cores)} cores of {a.slide_id}")

    tx, n_all = read_transcripts(os.path.join(a.xenium_dir, "transcripts.parquet"), cores)
    tx["core_id"] = cores["core_id"].to_numpy()[tx["core_k"].to_numpy()]
    cx = cores["x_center"].to_numpy()[tx["core_k"].to_numpy()] if "x_center" in cores else np.nan
    cy = cores["y_center"].to_numpy()[tx["core_k"].to_numpy()] if "y_center" in cores else np.nan
    rad = cores["radius"].to_numpy()[tx["core_k"].to_numpy()] if "radius" in cores else np.nan
    tx["core_dist_rel"] = np.round(np.hypot(tx["x_um"] - cx, tx["y_um"] - cy) / rad, 3)
    tx["feature_type"] = tx["feature_name"].astype(str).map(feature_type)
    if "cellscape_core" in cores.columns:
        tx["cellscape_core"] = cores["cellscape_core"].astype(str).to_numpy()[tx["core_k"].to_numpy()]
    cs_how = None
    if {"x_center", "y_center"}.issubset(cores.columns):
        xs, ys, cs_how = cellscape_coords(a, cores, tx)
        if xs is not None:
            tx["x_cellscape_um"], tx["y_cellscape_um"] = xs, ys

    # ---- segger
    if not os.path.isfile(seg_path):
        raise FileNotFoundError(f"segger output not found: {seg_path} (give --segger-parquet)")
    in_seg, kept, scell = join_segger(tx, seg_path, n_all)
    tx["segger_kept"] = kept
    tx["segger_cell"] = np.where(kept, pd.Series(scell).astype(str).radd(f"{a.slide_id}_").to_numpy(), None)

    # ---- qv check: did segger drop low-qv transcripts?
    gene = (tx["feature_type"] == "Gene Expression").to_numpy()
    lowq = (tx["qv"].to_numpy() < QV_REF)
    qv_lines = [
        f"Transcripts of genes in the core boxes: {gene.sum():,}; with qv < {QV_REF:g}: {(gene & lowq).sum():,}",
        f"  present in segger's output: {(gene & in_seg).sum():,}; of these qv < {QV_REF:g}: {(gene & in_seg & lowq).sum():,}",
        f"  kept by segger in a cell (filtered == True): {(gene & kept).sum():,}; of these qv < {QV_REF:g}: "
        f"{(gene & kept & lowq).sum():,}",
    ]
    if (gene & in_seg).any():
        qmin = float(np.min(tx["qv"].to_numpy()[gene & in_seg]))
        qv_lines.append(f"  lowest qv among the transcripts in segger's output: {qmin:.2f}")
        qv_lines.append("  => segger DID drop qv < 20 transcripts" if (gene & in_seg & lowq).sum() == 0 and (gene & lowq).sum() > 0
                        else "  => segger did NOT filter on qv: low-qv transcripts were assigned and counted")
    print("\n".join(qv_lines))

    # ---- analysed cells (05c export): labels + compartment, and a check against 05c's counts
    tx["in_analysed_cell"] = False
    for c in ("cell_label", "compartment", "lineage"):
        tx[c] = None
    check_lines = []
    if os.path.isfile(cells_csv):
        hdr = pd.read_csv(cells_csv, nrows=0).columns
        use = [c for c in ["cell", "label", "compartment", "lineage", "core_id"] if c in hdr]
        genes05 = [g for g in hdr if g in set(tx["feature_name"].astype(str)) and not g.endswith("_norm")]
        cdf = pd.read_csv(cells_csv, usecols=use + genes05)
        cdf["cell"] = cdf["cell"].astype(str)
        idx = pd.Series(np.arange(len(cdf)), index=cdf["cell"])
        pos = tx["segger_cell"].map(idx)
        hit = pos.notna().to_numpy()
        p = pos[hit].astype(int).to_numpy()
        tx.loc[hit, "in_analysed_cell"] = True
        tx.loc[hit, "cell_label"] = cdf["label"].to_numpy()[p] if "label" in cdf else None
        tx.loc[hit, "compartment"] = cdf["compartment"].to_numpy()[p] if "compartment" in cdf else None
        tx.loc[hit, "lineage"] = cdf["lineage"].to_numpy()[p] if "lineage" in cdf else None
        print(f"{hit.sum():,} transcripts in {pd.unique(tx.loc[hit, 'segger_cell']).size:,} analysed cells "
              f"(05c export: {len(cdf):,} cells)")
        # recount 05c's per-cell gene counts from the transcripts (all qv) -- they must agree
        # NB: a cell's transcripts outside its core box are not in this file, so a few cells at the box edge may differ
        for g in genes05:
            sub = tx.loc[hit & (tx["feature_name"].astype(str) == g).to_numpy(), "segger_cell"]
            rec = sub.value_counts().reindex(cdf["cell"]).fillna(0).to_numpy()
            ref = cdf[g].to_numpy()
            agree = float(np.mean(rec == ref))
            check_lines.append(f"  {g}: 05c total {int(ref.sum()):,}, recounted from transcripts {int(rec.sum()):,}, "
                               f"cells identical {agree:.2%}")
        if check_lines:
            print("Recount of 05c's per-cell counts (all qv) from this file:")
            print("\n".join(check_lines))
    else:
        print(f"NOTE: {cells_csv} not found -- no labels / compartments (run 05c first, or give --cells-csv)")

    # ---- per-core summary
    g = tx[gene].copy()
    g["q20"] = g["qv"] >= QV_REF
    summ = g.groupby("core_id").agg(n_tx_genes=("qv", "size"), n_tx_genes_qv20=("q20", "sum"),
                                    n_segger_kept=("segger_kept", "sum"),
                                    n_in_analysed_cells=("in_analysed_cell", "sum")).reset_index()
    if g["compartment"].notna().any():
        comp = (g[g["in_analysed_cell"]].groupby(["core_id", "compartment"]).size()
                .unstack(fill_value=0).add_prefix("n_tx_in_").reset_index())
        summ = summ.merge(comp, on="core_id", how="left")
    summ = cores[["core_id"]].merge(summ, on="core_id", how="left").fillna(0)
    summ.to_csv(os.path.join(out_dir, f"{a.slide_id}_per_core_summary.csv"), index=False)

    # ---- write
    keep_cols = ["core_id", "cellscape_core", "core_dist_rel", "x_um", "y_um", "z_um", "feature_name", "feature_type", "qv",
                 "overlaps_nucleus", "xenium_assigned", "segger_kept", "in_analysed_cell",
                 "cell_label", "compartment", "lineage", "x_cellscape_um", "y_cellscape_um"]
    if "cell_id" in tx.columns:
        tx["xenium_assigned"] = xenium_assigned(tx["cell_id"].to_numpy())
    if a.with_cell_ids:
        keep_cols.insert(keep_cols.index("segger_kept"), "segger_cell")
    out = tx[[c for c in keep_cols if c in tx.columns]].rename(columns={"feature_name": "gene"})
    for c in ("x_um", "y_um", "z_um"):
        if c in out:
            out[c] = out[c].astype(np.float32).round(3)
    out["core_id"] = out["core_id"].astype(str)
    f_pq = os.path.join(out_dir, f"{a.slide_id}_transcripts_in_cores.parquet")
    out.to_parquet(f_pq, index=False)
    print(f"Wrote {len(out):,} transcripts -> {f_pq}")
    if a.csv:
        f_csv = os.path.join(out_dir, f"{a.slide_id}_transcripts_in_cores.csv.gz")
        out.to_csv(f_csv, index=False)
        print(f"Wrote {f_csv}")

    doc = __doc__.split("Usage")[0]
    with open(os.path.join(out_dir, f"{a.slide_id}_README.txt"), "w") as fh:
        fh.write(doc + "\nqv check\n" + "\n".join(qv_lines) + "\n")
        if cs_how:
            fh.write(f"\nCellScape coordinates: {cs_how}\n")
        if check_lines:
            fh.write("\nRecount of the 05c per-cell counts from this file (all qv):\n" + "\n".join(check_lines) + "\n")
    print(f"Wrote {out_dir}/{a.slide_id}_per_core_summary.csv and _README.txt")


if __name__ == "__main__":
    main()
