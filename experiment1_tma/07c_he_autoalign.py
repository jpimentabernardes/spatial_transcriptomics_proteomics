#!/usr/bin/env python
"""07c_he_autoalign.py -- align the post-Xenium H&E (same section) to the Xenium
DAPI automatically, no landmarks or Xenium Explorer alignment needed.

    python 07c_he_autoalign.py --project-dir /work/.../work_NTA_MTA --slide-id TMA_TUMOR \
        --xenium-dir /work/.../NTA_MTA_input/output-XETG00669__0102639__... [--he slide.ndpi]

The H&E is the .ndpi / .svs in the Xenium output folder unless --he is given.

  1. COARSE (--coarse-um, 8 um pixels): tissue on the H&E (dark on white) vs tissue
     on the DAPI. All 8 orientations (0/90/180/270 degrees, mirrored or not) are
     tried with a similarity transform (shift, rotation, scale) by mutual
     information; the best one is kept.
  2. FINE (--fine-um, 3.4 um): affine on the whole slide, started from step 1.
  3. PER CORE (--core-um, 0.85 um): haematoxylin (nuclei) vs DAPI around each core
     (tables/02_cores_all.csv), rigid correction (shift + small rotation); kept only
     if it improves the match and stays within --max-shift-um / --max-rot-deg.

OUTPUT  data/registration/transforms_he_<slide>.json   (H&E level-0 px -> Xenium um; the
        format of 07_register_modalities.py --mode he, read by 09 and 05f)
        data/registration/registration_qc_he_<slide>.csv  per core: shift, rotation, match before / after
        figures/07c_he_align_<slide>_slide.png   whole slide: DAPI (green) over H&E tissue (magenta)
        figures/07c_he_align_<slide>_cores.png   cores up close: before / after the per-core step
CHECK the figures: DAPI nuclei (green) should sit on the haematoxylin nuclei (magenta) -> white.
"""

import argparse
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "py"))
from xenium_io import PyramidImage, find_morphology_channels, pixel_size_um  # noqa: E402
from he_io import HEImage, find_he_image, haematoxylin, to_rgb, warp_he  # noqa: E402


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--project-dir", required=True)
    p.add_argument("--slide-id", required=True)
    p.add_argument("--xenium-dir", required=True)
    p.add_argument("--he", default=None, help="H&E image (default: the .ndpi / .svs in --xenium-dir)")
    p.add_argument("--he-pixel-size-um", type=float, default=None, help="if not in the file")
    p.add_argument("--cores-csv", default=None, help="default <project>/tables/02_cores_all.csv")
    p.add_argument("--coarse-um", type=float, default=8.0)
    p.add_argument("--fine-um", type=float, default=3.4)
    p.add_argument("--core-um", type=float, default=0.85)
    p.add_argument("--max-shift-um", type=float, default=25.0)
    p.add_argument("--max-rot-deg", type=float, default=3.0)
    p.add_argument("--orientation", default=None,
                   help="skip the search: rotK (K = 0..3 quarter turns) with optional 'flip', e.g. rot1 or flip_rot2")
    p.add_argument("--no-core-refine", action="store_true")
    return p.parse_args(argv)


# --------------------------------------------------------------------------
def norm01(a, lo=1, hi=99.5):
    a = a.astype(np.float32)
    l, h = np.percentile(a, [lo, hi])
    return np.clip((a - l) / max(h - l, 1e-6), 0, 1)


def dapi_level(xdir, target_um):
    path = find_morphology_channels(xdir)["dapi"]
    base = pixel_size_um(xdir)
    best = None
    k = 0
    while True:
        im = PyramidImage(path, level=k, channel=0)
        px = base * im.downsample
        if px <= target_um * 1.0001 or best is None:
            best = (im, px)
        if k >= im.n_levels - 1:
            break
        k += 1
    return best[0], best[1], path, base


def tissue_from_he(rgb):
    """Tissue = not white: 1 - brightness, smoothed."""
    from scipy.ndimage import gaussian_filter
    g = rgb[..., :3].astype(np.float32).mean(-1) / 255.0
    return norm01(gaussian_filter(1 - g, 1.0))


def tissue_from_dapi(a):
    from scipy.ndimage import gaussian_filter
    return norm01(gaussian_filter(np.log1p(a.astype(np.float32)), 1.0))


def orient(a, flip, k):
    b = np.fliplr(a) if flip else a
    return np.rot90(b, k)


def orient_affine(shape, flip, k):
    """3x3: oriented pixel (x, y) -> original pixel (x, y) of an array of `shape` (h, w)."""
    h, w = shape[:2]
    X, Y = np.meshgrid(np.arange(w, dtype=float), np.arange(h, dtype=float))
    ox, oy = orient(X, flip, k), orient(Y, flip, k)
    H, W = ox.shape
    src = np.array([[0, 0], [W - 1, 0], [0, H - 1]], float)            # oriented (x, y)
    dst = np.array([[ox[0, 0], oy[0, 0]], [ox[0, W - 1], oy[0, W - 1]], [ox[H - 1, 0], oy[H - 1, 0]]])
    A = np.linalg.lstsq(np.c_[src, np.ones(3)], dst, rcond=None)[0].T
    return np.vstack([A, [0, 0, 1]])


def sitk_image(a, spacing, origin=(0.0, 0.0)):
    import SimpleITK as sitk
    im = sitk.GetImageFromArray(a.astype(np.float32))
    im.SetSpacing((float(spacing), float(spacing)))
    im.SetOrigin((float(origin[0]), float(origin[1])))
    return im


def register(fixed, moving, init, shrink=(4, 2, 1), smooth=(2, 1, 0), iters=300, sampling=0.25):
    import SimpleITK as sitk
    R = sitk.ImageRegistrationMethod()
    R.SetMetricAsMattesMutualInformation(numberOfHistogramBins=48)
    R.SetMetricSamplingStrategy(R.RANDOM)
    R.SetMetricSamplingPercentage(sampling, seed=1)
    R.SetInterpolator(sitk.sitkLinear)
    R.SetOptimizerAsRegularStepGradientDescent(learningRate=1.0, minStep=1e-4, numberOfIterations=iters,
                                               gradientMagnitudeTolerance=1e-8)
    R.SetOptimizerScalesFromPhysicalShift()
    R.SetShrinkFactorsPerLevel(list(shrink))
    R.SetSmoothingSigmasPerLevel(list(smooth))
    R.SmoothingSigmasAreSpecifiedInPhysicalUnitsOff()
    R.SetInitialTransform(init, inPlace=False)
    t = R.Execute(fixed, moving)
    if t.GetName() == "CompositeTransform":           # inPlace=False wraps the result
        t = sitk.CompositeTransform(t).GetNthTransform(0)
    return t, R.GetMetricValue()


def metric_of(fixed, moving, transform):
    import SimpleITK as sitk
    R = sitk.ImageRegistrationMethod()
    R.SetMetricAsMattesMutualInformation(numberOfHistogramBins=48)
    R.SetMetricSamplingStrategy(R.NONE)
    R.SetInterpolator(sitk.sitkLinear)
    R.SetInitialTransform(transform)
    return R.MetricEvaluate(fixed, moving)


def he_px_from_sitk(transform, pts_um, he_level_px_um, he_ds, orient_A):
    """Xenium um points -> H&E level-0 px through a sitk transform fitted on an oriented level."""
    out = []
    for x, y in pts_um:
        mx, my = transform.TransformPoint((float(x), float(y)))       # oriented-level physical um
        ox, oy = mx / he_level_px_um, my / he_level_px_um               # oriented-level px
        lx, ly, _ = orient_A @ [ox, oy, 1.0]                            # level px
        out.append((lx * he_ds[0], ly * he_ds[1]))
    return np.array(out)


def fit_affine(src, dst):
    A = np.linalg.lstsq(np.c_[src, np.ones(len(src))], dst, rcond=None)[0].T
    return np.vstack([A, [0, 0, 1]])


def overlay(dapi01, he01):
    """green = DAPI, magenta = H&E signal; overlap -> white."""
    return np.dstack([he01, dapi01, he01])


# --------------------------------------------------------------------------
def main(argv=None):
    import SimpleITK as sitk
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    a = parse_args(argv)
    reg_dir = os.path.join(a.project_dir, "data", "registration")
    fig_dir = os.path.join(a.project_dir, "figures")
    os.makedirs(reg_dir, exist_ok=True)
    os.makedirs(fig_dir, exist_ok=True)
    he_path = find_he_image(a.xenium_dir, a.he)
    he = HEImage(he_path, a.he_pixel_size_um)
    print(f"H&E: {he_path}\n  {he.width} x {he.height} px, {he.px0:.4f} um/px, {len(he.levels)} levels")

    # ---- 1. coarse orientation + similarity
    dimg, dpx, dapi_path, dbase = dapi_level(a.xenium_dir, a.coarse_um)
    F = tissue_from_dapi(dimg.read(0, dimg.height, 0, dimg.width))
    kh = he.level_for(a.coarse_um)
    hl = he.levels[kh]
    hpx = he.px0 * he.width / hl.width
    he_ds = (he.width / hl.width, he.height / hl.height)
    Hc = tissue_from_he(to_rgb(he.read_level(kh)))
    print(f"coarse: DAPI {F.shape[1]}x{F.shape[0]} at {dpx:.2f} um, H&E {Hc.shape[1]}x{Hc.shape[0]} at {hpx:.2f} um")
    fixed = sitk_image(F, dpx)
    cands = []
    orients = [(f, k) for f in (False, True) for k in range(4)]
    if a.orientation:
        o = a.orientation.lower()
        orients = [("flip" in o, int(o.split("rot")[-1]))]
    for flip, k in orients:
        Mo = orient(Hc, flip, k)
        moving = sitk_image(Mo, hpx)
        init = sitk.CenteredTransformInitializer(fixed, moving, sitk.Similarity2DTransform(),
                                                 sitk.CenteredTransformInitializerFilter.MOMENTS)
        try:
            t, m = register(fixed, moving, init, shrink=(4, 2, 1), smooth=(2, 1, 0), iters=200)
        except RuntimeError as e:
            print(f"  {'flip_' if flip else ''}rot{k}: failed ({e})")
            continue
        cands.append((m, flip, k, t))
        print(f"  orientation {'flip_' if flip else ''}rot{k}: mutual information {m:.4f}")
    if not cands:
        sys.exit("coarse registration failed for every orientation")
    cands.sort(key=lambda c: c[0])
    m0, flip, k, t_sim = cands[0]
    if len(cands) > 1:
        print(f"best orientation: {'flip_' if flip else ''}rot{k} (MI {m0:.4f}; next best {cands[1][0]:.4f})")
    orient_A_coarse = orient_affine(Hc.shape, flip, k)

    # ---- 2. fine affine on the whole slide
    dimg2, dpx2, _, _ = dapi_level(a.xenium_dir, a.fine_um)
    F2 = tissue_from_dapi(dimg2.read(0, dimg2.height, 0, dimg2.width))
    kh2 = he.level_for(a.fine_um)
    hl2 = he.levels[kh2]
    hpx2 = he.px0 * he.width / hl2.width
    he_ds2 = (he.width / hl2.width, he.height / hl2.height)
    H2 = tissue_from_he(to_rgb(he.read_level(kh2)))
    fixed2, moving2 = sitk_image(F2, dpx2), sitk_image(orient(H2, flip, k), hpx2)
    # the coarse transform maps um -> oriented-coarse um; oriented physical um are the same
    # at both levels up to the level scale, so re-express it as an affine on the fine level
    ext_w, ext_h = F.shape[1] * dpx, F.shape[0] * dpx
    gx, gy = np.meshgrid(np.linspace(0.1, 0.9, 9) * ext_w, np.linspace(0.1, 0.9, 9) * ext_h)
    pts = np.c_[gx.ravel(), gy.ravel()]
    he0 = he_px_from_sitk(t_sim, pts, hpx, he_ds, orient_A_coarse)           # level-0 px
    orient_A_fine = orient_affine(H2.shape, flip, k)
    inv_o = np.linalg.inv(orient_A_fine)
    phys = np.array([(inv_o @ [x / he_ds2[0], y / he_ds2[1], 1.0])[:2] * hpx2 for x, y in he0])
    A0 = fit_affine(pts, phys)                                               # Xenium um -> oriented-fine um
    init2 = sitk.AffineTransform(2)
    init2.SetMatrix(A0[:2, :2].ravel().tolist())
    init2.SetTranslation(A0[:2, 2].tolist())
    m_before = metric_of(fixed2, moving2, init2)
    try:
        t_aff, m_aff = register(fixed2, moving2, init2, shrink=(2, 1), smooth=(1, 0), iters=300, sampling=0.1)
    except RuntimeError as e:
        print(f"fine affine failed ({e}) -- keeping the coarse similarity")
        t_aff, m_aff = init2, m_before
    if m_aff > m_before:
        print("fine affine did not improve the match -- keeping the coarse similarity")
        t_aff, m_aff = init2, m_before
    print(f"fine affine: mutual information {m_before:.4f} -> {m_aff:.4f}")
    he0 = he_px_from_sitk(t_aff, pts, hpx2, he_ds2, orient_A_fine)
    G = fit_affine(he0, pts)                                                 # H&E level-0 px -> Xenium um
    sx = np.sqrt(abs(np.linalg.det(G[:2, :2])))
    print(f"H&E level-0 px -> Xenium um: scale {sx:.4f} um/px (file says {he.px0:.4f}), "
          f"rotation {np.degrees(np.arctan2(G[1, 0], G[0, 0])):.1f} deg, mirrored {np.linalg.det(G[:2, :2]) < 0}")

    # whole-slide QC figure
    Hw = warp_he(he, G, 0, 0, F2.shape[1] * dpx2, F2.shape[0] * dpx2, out_um=dpx2)
    ov = overlay(F2, tissue_from_he(Hw))
    fig, ax = plt.subplots(1, 1, figsize=(12, 12 * F2.shape[0] / max(F2.shape[1], 1) + 0.6))
    ax.imshow(ov, extent=(0, F2.shape[1] * dpx2, F2.shape[0] * dpx2, 0))
    ax.set_title(f"{a.slide_id}: DAPI (green) over H&E tissue (magenta) after the global affine -- "
                 "aligned tissue looks white", fontsize=10)
    ax.set_xlabel("x (um)"); ax.set_ylabel("y (um)")
    f1 = os.path.join(fig_dir, f"07c_he_align_{a.slide_id}_slide.png")
    fig.savefig(f1, dpi=120, bbox_inches="tight"); plt.close(fig)
    print(f"QC figure -> {f1}")

    # ---- 3. per-core rigid refinement on nuclei
    core_tf, qc = {}, []
    cores_csv = a.cores_csv or os.path.join(a.project_dir, "tables", "02_cores_all.csv")
    cores = pd.read_csv(cores_csv) if os.path.exists(cores_csv) else pd.DataFrame()
    if len(cores):
        cores = cores[(cores["slide_id"] == a.slide_id) & cores["core_id"].notna()]
    if a.no_core_refine or not len(cores):
        if not len(cores):
            print(f"no cores for {a.slide_id} in {cores_csv} -- global transform only")
    else:
        dimg3, dpx3, _, _ = dapi_level(a.xenium_dir, a.core_um)
        examples = []
        for _, c in cores.iterrows():
            pad = 30.0
            x0, x1, y0, y1 = c.xmin - pad, c.xmax + pad, c.ymin - pad, c.ymax + pad
            r0, r1, c0, c1 = int(y0 / dpx3), int(y1 / dpx3), int(x0 / dpx3), int(x1 / dpx3)
            D = dimg3.read(max(r0, 0), r1, max(c0, 0), c1).astype(np.float32)
            if D.size == 0 or D.max() == 0:
                continue
            x0r, y0r = max(c0, 0) * dpx3, max(r0, 0) * dpx3
            Dn = norm01(np.log1p(D))
            Hrgb = warp_he(he, G, x0r, y0r, x0r + D.shape[1] * dpx3, y0r + D.shape[0] * dpx3, out_um=dpx3)
            Hn = haematoxylin(Hrgb)
            fi, mo = sitk_image(Dn, dpx3, (x0r, y0r)), sitk_image(Hn, dpx3, (x0r, y0r))
            ident = sitk.Euler2DTransform()
            ident.SetCenter(((x0r + x1) / 2, (y0r + y1) / 2))
            mb = metric_of(fi, mo, ident)
            try:
                t, ma = register(fi, mo, ident, shrink=(4, 2, 1), smooth=(4, 2, 0), iters=200, sampling=0.2)
            except RuntimeError:
                t, ma = ident, mb
            e = sitk.Euler2DTransform(t)
            ma = metric_of(fi, mo, e)                      # same (full) sampling as mb
            shift = float(np.hypot(*e.GetTranslation()))
            rot = float(np.degrees(e.GetAngle()))
            # keep a correction only if it clearly improves the nuclei match
            ok = ma < mb - 0.01 * abs(mb) and shift <= a.max_shift_um and abs(rot) <= a.max_rot_deg
            if ok:
                # sitk maps fixed (true Xenium um) -> moving (warped-H&E um); the correction
                # applied after G is its inverse
                Mt = np.eye(3)
                Mt[:2, :2] = np.array(e.GetMatrix()).reshape(2, 2)
                cx, cy = e.GetCenter()
                tx, ty = e.GetTranslation()
                Mt[:2, 2] = np.array([cx + tx, cy + ty]) - Mt[:2, :2] @ np.array([cx, cy])
                core_tf[str(c.core_id)] = np.linalg.inv(Mt).tolist()
            qc.append(dict(core_id=c.core_id, mi_before=round(mb, 4), mi_after=round(ma, 4),
                           shift_um=round(shift, 2), rotation_deg=round(rot, 2), refinement_accepted=ok))
            if len(examples) < 12:
                examples.append((c.core_id, Dn, Hn, Hrgb, (x0r, y0r), e if ok else None))
        qcd = pd.DataFrame(qc)
        qcd.to_csv(os.path.join(reg_dir, f"registration_qc_he_{a.slide_id}.csv"), index=False)
        if len(qcd):
            print(f"per-core refinement accepted for {int(qcd.refinement_accepted.sum())} / {len(qcd)} cores; "
                  f"median shift {qcd.shift_um[qcd.refinement_accepted].median() if qcd.refinement_accepted.any() else 0:.1f} um")
        # core QC figure: H&E | whole core overlay | 120 um close-up before | after the per-core step
        if examples:
            n = len(examples)
            fig, axs = plt.subplots(n, 4, figsize=(14, 3.5 * n))
            axs = np.atleast_2d(axs)
            nuc = lambda v: norm01(v, 60, 99.8)                       # nuclei only, background dark
            for r, (cid, Dn, Hn, Hrgb, (ox, oy), e) in enumerate(examples):
                ext = (ox, ox + Dn.shape[1] * dpx3, oy + Dn.shape[0] * dpx3, oy)
                cx, cy = (ext[0] + ext[1]) / 2, (ext[2] + ext[3]) / 2
                axs[r, 0].imshow(Hrgb, extent=ext); axs[r, 0].set_title(f"{cid}: H&E (aligned)", fontsize=8)
                axs[r, 1].imshow(overlay(nuc(Dn), nuc(Hn)), extent=ext)
                axs[r, 1].add_patch(plt.Rectangle((cx - 60, cy - 60), 120, 120, fill=False, ec="yellow", lw=0.8))
                axs[r, 1].set_title("DAPI green / haematoxylin magenta (white = match)", fontsize=8)
                for j, M in ((2, G), (3, (np.array(core_tf[str(cid)]) @ G) if e is not None else None)):
                    ax = axs[r, j]
                    if M is None:
                        ax.text(0.5, 0.5, "no per-core correction\n(global kept)", ha="center", va="center", transform=ax.transAxes)
                        continue
                    z0, z1, w0, w1 = cx - 60, cx + 60, cy - 60, cy + 60
                    d, _, _, _ = dimg3.read(int(w0 / dpx3), int(w1 / dpx3), int(z0 / dpx3), int(z1 / dpx3)).astype(np.float32), 0, 0, 0
                    h = haematoxylin(warp_he(he, M, z0, w0, z0 + d.shape[1] * dpx3, w0 + d.shape[0] * dpx3, out_um=dpx3))
                    ax.imshow(overlay(nuc(np.log1p(d)), nuc(h[:d.shape[0], :d.shape[1]])), extent=(z0, z1, w1, w0))
                    ax.set_title("120 um, global transform" if j == 2 else "120 um, after per-core correction", fontsize=8)
                for ax in axs[r]:
                    ax.set_xticks([]); ax.set_yticks([])
            f2 = os.path.join(fig_dir, f"07c_he_align_{a.slide_id}_cores.png")
            fig.tight_layout(); fig.savefig(f2, dpi=110); plt.close(fig)
            print(f"QC figure -> {f2}")

    out = os.path.join(reg_dir, f"transforms_he_{a.slide_id}.json")
    with open(out, "w") as fh:
        json.dump({"moving": "he_px_level0", "fixed": "xenium_um", "global_model": "auto_mi_affine",
                   "global": G.tolist(), "cores": core_tf, "he_image": he_path, "he_pixel_size_um": he.px0,
                   "orientation": f"{'flip_' if flip else ''}rot{k}"}, fh, indent=1)
    print(f"Wrote {out} ({len(core_tf)} per-core corrections)")


if __name__ == "__main__":
    main()
