"""he_io.py -- H&E whole-slide images (.ndpi, .svs, OME-TIFF) in the Xenium frame.

Shared by 07c_he_autoalign.py (finds the H&E -> Xenium transform) and
05f_annotation_check_pdf.py (cuts H&E windows that line up with the molecules).

Transform convention (same as 07_register_modalities.py, transforms_he_<slide>.json):
    xenium_um = M @ [he_px_level0_x, he_px_level0_y, 1]
    M = global                  (3x3)
    M = cores[core_id] @ global (per-core correction, Xenium um -> Xenium um)
"""

import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from xenium_io import PyramidImage  # noqa: E402


def find_he_image(xenium_dir, he=None):
    """The H&E of a slide: the given path, else the one .ndpi / .svs in the Xenium output folder."""
    if he:
        if not os.path.exists(he):
            raise FileNotFoundError(f"H&E image not found: {he}")
        return he
    hits = sorted(glob.glob(os.path.join(xenium_dir, "*.ndpi")) + glob.glob(os.path.join(xenium_dir, "*.svs")))
    if not hits:
        raise FileNotFoundError(f"no .ndpi / .svs in {xenium_dir} -- give the H&E with --he")
    if len(hits) > 1:
        print(f"several H&E images in {xenium_dir}, using {hits[0]}: {hits}")
    return hits[0]


def he_pixel_size_um(path):
    """Level-0 pixel size from the TIFF resolution tags (NDPI / SVS / OME), or None."""
    import re
    import tifffile
    with tifffile.TiffFile(path) as tif:
        if tif.ome_metadata:
            m = re.search(r'PhysicalSizeX="([0-9.eE+-]+)"', tif.ome_metadata)
            if m:
                return float(m.group(1))
        p = tif.series[0].levels[0].pages[0]
        if getattr(tif, "is_svs", False) and p.description:
            m = re.search(r"MPP\s*=\s*([0-9.]+)", p.description)
            if m:
                return float(m.group(1))
        t = p.tags
        if "XResolution" in t:
            num, den = t["XResolution"].value
            unit = t["ResolutionUnit"].value if "ResolutionUnit" in t else 2
            unit = int(getattr(unit, "value", unit))
            if num > 0:
                per = {3: 1e4, 2: 25400.0}.get(unit)
                if per:
                    return per * den / num
    return None


class HEImage:
    """All pyramid levels of an H&E, RGB, read lazily by window."""

    def __init__(self, path, pixel_size_um=None):
        self.path = path
        self.levels = []
        lvl = 0
        while True:
            im = PyramidImage(path, level=lvl, channel=None)
            self.levels.append(im)
            if lvl >= im.n_levels - 1:
                break
            lvl += 1
        self.width, self.height = self.levels[0].width, self.levels[0].height
        self.px0 = pixel_size_um or he_pixel_size_um(path)
        if not self.px0:
            print("WARNING: H&E pixel size not in the file, assuming 0.23 um (NDPI 40x) -- set --he-pixel-size-um")
            self.px0 = 0.23

    def level_for(self, target_um):
        """Coarsest level whose pixels are still <= target_um (or level 0)."""
        best = 0
        for k, im in enumerate(self.levels):
            if self.px0 * (self.width / im.width) <= target_um * 1.0001:
                best = k
        return best

    def read_level(self, k):
        im = self.levels[k]
        return im.read(0, im.height, 0, im.width)


def to_rgb(a):
    a = np.asarray(a)
    if a.ndim == 2:
        a = np.stack([a] * 3, -1)
    a = a[..., :3]
    if a.dtype != np.uint8:
        a = np.clip(a / max(1, np.percentile(a, 99.9)) * 255, 0, 255).astype(np.uint8)
    return a


def load_he_transform(path):
    with open(path) as fh:
        t = json.load(fh)
    G = np.array(t["global"], float)
    cores = {k: np.array(v, float) for k, v in (t.get("cores") or {}).items()}
    return G, cores, t


def he_matrix(G, cores, core_id=None):
    """3x3 H&E level-0 px -> Xenium um for a core (its correction if it has one)."""
    if core_id is not None and str(core_id) in cores:
        return cores[str(core_id)] @ G
    return G


def warp_he(he, M, x0, y0, x1, y1, out_um=0.25, order=1):
    """H&E resampled onto a Xenium-aligned grid: rows = y (x0..x1, y0..y1 in Xenium um),
    pixel size out_um. Returns uint8 RGB (white where the H&E has no data)."""
    from scipy.ndimage import map_coordinates
    nx = max(2, int(round((x1 - x0) / out_um)))
    ny = max(2, int(round((y1 - y0) / out_um)))
    xs = x0 + (np.arange(nx) + 0.5) * out_um
    ys = y0 + (np.arange(ny) + 0.5) * out_um
    X, Y = np.meshgrid(xs, ys)
    Minv = np.linalg.inv(M)
    hx = Minv[0, 0] * X + Minv[0, 1] * Y + Minv[0, 2]
    hy = Minv[1, 0] * X + Minv[1, 1] * Y + Minv[1, 2]
    # level: H&E pixels per output pixel
    he_um_per_out = out_um / np.sqrt(abs(np.linalg.det(M[:2, :2])))       # level-0 px per output px
    k = he.level_for(he.px0 * he_um_per_out)
    im = he.levels[k]
    dsx, dsy = he.width / im.width, he.height / im.height
    lx, ly = hx / dsx, hy / dsy
    c0, c1 = int(np.floor(lx.min())) - 2, int(np.ceil(lx.max())) + 3
    r0, r1 = int(np.floor(ly.min())) - 2, int(np.ceil(ly.max())) + 3
    out = np.full((ny, nx, 3), 255, np.uint8)
    rr0, cc0 = max(0, r0), max(0, c0)
    rr1, cc1 = min(im.height, r1), min(im.width, c1)
    if rr1 <= rr0 or cc1 <= cc0:
        return out
    a = to_rgb(im.read(rr0, rr1, cc0, cc1))
    coords = np.array([ly - rr0, lx - cc0])
    for ch in range(3):
        out[..., ch] = np.clip(map_coordinates(a[..., ch].astype(np.float32), coords, order=order,
                                               mode="constant", cval=255), 0, 255).astype(np.uint8)
    return out


def haematoxylin(rgb):
    """Haematoxylin (nuclei) channel of an RGB H&E, scaled 0..1 -- comparable to DAPI."""
    from skimage.color import rgb2hed
    h = rgb2hed(np.clip(rgb[..., :3].astype(np.float32) / 255.0, 1e-4, 1))[..., 0]
    lo, hi = np.percentile(h, [1, 99.5])
    return np.clip((h - lo) / max(hi - lo, 1e-6), 0, 1).astype(np.float32)
