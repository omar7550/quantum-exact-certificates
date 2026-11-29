#!/usr/bin/env python3
"""Render three 16:9 launch figures for the certified bound K_G(3) < 1.4503918.

Outputs (2880 x 1620 px PNG, written next to this script):

* ``option1_quanta_editorial.png``  warm editorial layout: a studio-lit render of the pol406
  polytope with a precision ruler of certified bounds and a magnified view of the final step.
* ``option2_obsidian_flagship.png`` dark hero layout: a rim-lit render of pol406 with the exact
  distributions of the radial function, the support function and the 1,620 facet distances.
* ``option3_visual_explainer.png``  three-step explainer: inradius only -> exact integration over
  the facet cones and normal cones -> the new certified record.

Every geometric element is computed from ``data/grothendieck/pol406_dib23_rational.txt`` (406
exact rational unit vectors; +-V gives the 812 vertices) and the 1,620 certified facets stored in
``data/grothendieck/kg3_upper_rotation_certificate.json``. Every bound printed on a figure is read
from that certificate or is a cited literature value, and is cross-checked at start-up.

The polytope renders use an orthographic rasterizer written for this script (numpy + Pillow,
3x supersampled): flat facet normals for the faceted specular highlights, analytic distances to
the facet edges for the seams, and compositing for shadows and glow. Text and charts are drawn
with matplotlib at the final pixel size, so nothing is resampled.

Run from the release root:

    uv run --with matplotlib --with numpy --with pillow --with scipy python figures/make_three_options.py

Fonts: Spectral, Poppins and IBM Plex Mono (SIL Open Font License 1.1). They are fetched once from
a pinned google/fonts commit into ``figures/fonts/`` and verified by SHA-256; licence texts are
stored alongside them.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import time
import urllib.request
import warnings
from dataclasses import dataclass
from decimal import ROUND_CEILING, ROUND_FLOOR, Decimal, getcontext
from fractions import Fraction
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib import font_manager, patheffects  # noqa: E402
from matplotlib.ft2font import FT2Font, LoadFlags  # noqa: E402
from matplotlib.patches import Circle, FancyBboxPatch, Polygon  # noqa: E402

getcontext().prec = 60

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
DATA = ROOT / "data" / "grothendieck"
FONT_DIR = HERE / "fonts"

W, H, DPI = 2880, 1620, 200

# ------------------------------------------------------------------------------------------------
# Fonts (OFL), pinned to one google/fonts commit and verified by hash
# ------------------------------------------------------------------------------------------------

FONT_COMMIT = "5026800714d07231937d92eb4cceabf06e05d74e"
FONT_FILES = {
    "spectral/Spectral-Light.ttf": "a2a530303d326473b69ab7863b879e9203ec747e51d5fa7c7b19e0e975e00740",
    "spectral/Spectral-LightItalic.ttf": "4cb424aeb1d6b822e9ce6213789afeabd403c6765fc7339e184c27ae4d6a6b01",
    "spectral/Spectral-Regular.ttf": "c89021dc20720c8d0dcf40b0b2f6e00c13665fa8041717f581396f51b8c78f5d",
    "spectral/Spectral-Italic.ttf": "7ec97244259db4008c4b1224c7914e5371c797c0044af9d85c2d761ba0e5f787",
    "spectral/Spectral-Medium.ttf": "f385bc588599c879112272711d4acecc126674009d747a27284f59e93a240e83",
    "spectral/Spectral-MediumItalic.ttf": "82388c41e76d6417ce9947418fa2cda1ed99f24d4ff295b2f05572178127663f",
    "spectral/Spectral-SemiBold.ttf": "5f86915a744832ecf6e4a17ab04bea091b9fa992ef5164ff65ae34c1da2fe94b",
    "poppins/Poppins-Light.ttf": "650ba57fa99d12ec40c31ccfb680be656be4497fbe14164617d67e32ffe9cd46",
    "poppins/Poppins-Regular.ttf": "7e65201e9b79159e2300267cc885e16c8dcef2424cdfa09a29bfb0980a94a7ba",
    "poppins/Poppins-Medium.ttf": "90373e7d838d32468438fc3e152dca0bdb12edcab99ea639f158790b1ba1fd05",
    "poppins/Poppins-SemiBold.ttf": "d3bf1bdaf0550e83da9ac0b1d1d9fe6db086835a83aa28578e609a394b9a0286",
    "poppins/Poppins-Bold.ttf": "983676516167748b74de6f4771fb384c664fd913acb8b471122ecacf5da5ea6c",
    "poppins/Poppins-ExtraBold.ttf": "f2ab17c1a63a0ecc12c2461848fc8a469395e3cd2d641803e889c643d9f958e1",
    "ibmplexmono/IBMPlexMono-Regular.ttf": "6a3412f058c7d8dfd9170c41e85ade48e5156ecb89356110ca57a0a27734af46",
    "ibmplexmono/IBMPlexMono-Medium.ttf": "a9b4c49bb299e05b5f6c481e7fb5e78943d2793249a0c8874ab574a2d1ea6755",
    "ibmplexmono/IBMPlexMono-SemiBold.ttf": "d3c38e55c78f5b0f28009fddba4834ec503278936a5986032424c9bd2d23aa46",
}
FONT_LICENSES = {
    "spectral/OFL.txt": ("OFL-Spectral.txt", "501d6ceca8e552630fe3aa9442b9a818565680a1a2f79f3fb8c13d6f309a9e98"),
    "poppins/OFL.txt": ("OFL-Poppins.txt", "6be04893d770899a015649c7aa3b582f871b272f8747a92b78b17c3e5c8b2573"),
    "ibmplexmono/OFL.txt": ("OFL-IBMPlexMono.txt", "7e6b2818edbd8f6a01ae80641cc8f16a51080d08fb4e532be3a0b6f74adb07da"),
}


def _fetch_pinned(rel: str, dest: Path, sha: str) -> bool:
    if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest() == sha:
        return True
    url = f"https://raw.githubusercontent.com/google/fonts/{FONT_COMMIT}/ofl/{rel}"
    try:
        blob = urllib.request.urlopen(url, timeout=60).read()  # noqa: S310 - pinned https URL
    except OSError as exc:
        warnings.warn(f"could not fetch {url}: {exc}")
        return False
    if hashlib.sha256(blob).hexdigest() != sha:
        warnings.warn(f"hash mismatch for {url}; not used")
        return False
    dest.write_bytes(blob)
    return True


def setup_fonts() -> None:
    FONT_DIR.mkdir(exist_ok=True)
    for rel, (name, sha) in FONT_LICENSES.items():
        _fetch_pinned(rel, FONT_DIR / name, sha)
    missing = []
    for rel, sha in FONT_FILES.items():
        dest = FONT_DIR / Path(rel).name
        if _fetch_pinned(rel, dest, sha):
            font_manager.fontManager.addfont(str(dest))
        else:
            missing.append(dest.name)
    if missing:
        warnings.warn("fonts unavailable, falling back to DejaVu: " + ", ".join(missing))


def rc_params(math_weight: str = "") -> dict:
    """Math in Spectral (italic for symbols); Greek falls back to Computer Modern italics."""
    w = f":{math_weight}" if math_weight else ""
    return {
        "mathtext.fontset": "custom",
        "mathtext.rm": f"Spectral{w}",
        "mathtext.it": f"Spectral:italic{w}",
        "mathtext.bf": "Spectral:semibold",
        "mathtext.cal": "Spectral:italic",
        "mathtext.sf": "Poppins",
        "mathtext.tt": "IBM Plex Mono",
        "mathtext.fallback": "cm",
        "axes.unicode_minus": True,
        "font.family": ["Poppins", "DejaVu Sans"],
    }


# ------------------------------------------------------------------------------------------------
# Numbers: everything printed is read from the certificate (or cited) and cross-checked here
# ------------------------------------------------------------------------------------------------


def _dec(q: str | Fraction) -> Decimal:
    if isinstance(q, Fraction):
        return Decimal(q.numerator) / Decimal(q.denominator)
    if "/" in q:
        a, b = q.split("/")
        return Decimal(int(a)) / Decimal(int(b))
    return Decimal(q)


def _floor(x: Decimal, digits: int) -> str:
    return str(x.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_FLOOR))


def _ceil(x: Decimal, digits: int) -> str:
    return str(x.quantize(Decimal(1).scaleb(-digits), rounding=ROUND_CEILING))


@dataclass(frozen=True)
class Numbers:
    thm1: str  # claim, Theorem 1 (L^2 remainder + Krivine)
    thm1_exact: str
    thm2: str  # claim, Theorem 2 (Krivine-free three-dimensional deviation)
    thm2_exact: str
    prev_claim: str  # Pokutta, lemmata 2611.00009, Theorem 3
    prev7: str
    dib23_upper7: str
    lower_best7: str
    gain1: str  # in units of 1e-4
    gain2: str
    alpha7: str
    beta7: str
    mu2_7: str
    eta7: str
    eta5: str
    vis7: str
    alpha_hat7: str  # inradius-only estimate (1+eta)/2 used by 2611.00009
    beta_hat7: str  # inradius-only estimate eta + eta^3 (1-eta)/4 used by 2611.00009
    floor4: str  # rotation-method floor 1/(w_D alpha^2) on pol406 (numerical indication, note Sec. 8)
    winv4: str  # 1/w_D, hard limit of any rotation argument with this finite model
    facets: int
    edges: int
    points: int
    cones: int
    prec_bits: int
    eps: str
    # float versions for plotting
    f: dict


# Literature values that are not part of the certificate (see paper/note.md, References).
HIRSCH2017_UPPER = "1.4644"  # Hirsch, Quintino, Vertesi, Navascues, Brunner, Quantum 1, 3 (2017)
VERTESI2008_LOWER = "1.4172"  # Vertesi, PRA 78, 032112 (2008): K_G(3) >= 1.417241
DIB23_LOWER5 = "1.43665"  # Designolle et al., PRR 5, 043059 (2023): Q/L = 1.43665497... (note, Sec. 7)


def load_numbers() -> Numbers:
    cert = json.loads((DATA / "kg3_upper_rotation_certificate.json").read_text(encoding="utf-8"))
    claim, res, means, base = cert["claim"], cert["results"], cert["means"], cert["baselines"]
    thm1, thm2 = claim["kg3_upper_l2_krivine"], claim["kg3_upper_krivine_free"]
    t1x = res["l2_krivine_robust"]["decimal_upper"]
    t2x = res["deviation_krivine_free_robust"]["decimal_upper"]
    prev = claim["previous_record_upper"]
    assert _dec(t1x) < _dec(thm1) and _dec(t2x) < _dec(thm2) < _dec(prev)
    assert res["l2_krivine_robust"]["beats_pokutta_2611_upper"] is True
    g1 = _dec(res["l2_krivine_robust"]["improvement_over_pokutta_2611"]) * 10000
    g2 = _dec(res["deviation_krivine_free_robust"]["improvement_over_pokutta_2611"]) * 10000
    gain1, gain2 = f"{g1:.2f}", f"{g2:.2f}"
    assert (gain1, gain2) == ("8.72", "7.56")
    alpha = _dec(means["alpha_lower_decimal"])
    beta = _dec(means["beta_lower_decimal"])
    mu2 = _dec(means["E_rho_squared_upper_decimal"])
    eta = _dec(Fraction(cert["hull"]["eta_lower"]))
    eta_f = Fraction(cert["hull"]["eta_lower"])
    vis = Decimal(1) / _dec(thm1)
    winv = _dec(res["l2_krivine_robust"]["inverse_visibility_upper"])
    floor = winv / (alpha * alpha)
    h = Decimal("0.9967561175483381")  # the inradius value used in 2611.00009 (verify.py)
    assert abs(h - eta) < Decimal("1e-15")
    alpha_hat = (1 + h) / 2
    beta_hat = h + h**3 * (1 - h) / 4
    dib = _dec(base["dib23_upper_decimal"])
    lower = _dec(claim["best_published_lower"])
    nums = Numbers(
        thm1=thm1,
        thm1_exact=t1x,
        thm2=thm2,
        thm2_exact=t2x,
        prev_claim=prev,
        prev7=_ceil(_dec(prev), 7),
        dib23_upper7=_ceil(dib, 7),
        lower_best7=_floor(lower, 7),
        gain1=gain1,
        gain2=gain2,
        alpha7=_floor(alpha, 7),
        beta7=_floor(beta, 7),
        mu2_7=_ceil(mu2, 7),
        eta7=_floor(eta, 7),
        eta5=f"{eta:.5f}",
        vis7=_floor(vis, 7),
        alpha_hat7=_floor(alpha_hat, 7),
        beta_hat7=_floor(beta_hat, 7),
        floor4=f"{floor:.4f}",
        winv4=f"{winv:.4f}",
        facets=cert["hull"]["facets_certified"],
        edges=cert["hull"]["edges"],
        points=cert["hull"]["points"],
        cones=cert["series"]["normal_cone_triangles"],
        prec_bits=cert["series"]["prec_bits"],
        eps=cert["parameters"]["epsilon"],
        f={
            "thm1": float(thm1), "thm2": float(thm2), "prev": float(prev), "dib23": float(dib),
            "lower": float(lower), "alpha": float(alpha), "beta": float(beta), "eta": float(eta_f),
            "alpha_hat": float(alpha_hat), "beta_hat": float(beta_hat), "floor": float(floor),
            "winv": float(winv), "hirsch": float(HIRSCH2017_UPPER), "vertesi": float(VERTESI2008_LOWER),
            "dib23_lower": float(DIB23_LOWER5),
        },
    )
    # The printed strings below are the ones quoted in paper/note.md and README.md.
    assert (nums.thm1, nums.thm2, nums.prev7, nums.dib23_upper7) == ("1.4503918", "1.4505072", "1.4512636", "1.4546337")
    assert (nums.alpha7, nums.beta7, nums.mu2_7, nums.eta7) == ("0.9987405", "0.9977261", "0.9954579", "0.9967561")
    assert (nums.vis7, nums.lower_best7, nums.eps) == ("0.6894688", "1.4397098", "1/1000000")
    assert (nums.facets, nums.edges, nums.points, nums.cones, nums.prec_bits) == (1620, 2430, 812, 4860, 320)
    assert nums.floor4 == "1.4489" and nums.winv4 == "1.4452"
    return nums


# ------------------------------------------------------------------------------------------------
# Geometry of P = conv(+-V)
# ------------------------------------------------------------------------------------------------


@dataclass
class Poly:
    pts: np.ndarray  # (812, 3) vertices +-V (rows 0..405 are V, 406..811 are -V)
    facets: np.ndarray  # (1620, 3) outward-oriented certified triangles
    normal: np.ndarray  # (1620, 3) unit outward normals
    dist: np.ndarray  # (1620,) facet distances d_F = beta_F / |a_F|
    polar: np.ndarray  # (1620, 3) q_F = a_F / beta_F (vertices of the polar polytope)
    edges: np.ndarray  # (2430, 2)
    degree: np.ndarray  # (812,)
    links: list  # facets around each vertex, counterclockwise seen from outside


def load_polytope() -> Poly:
    rows = [ln.split() for ln in (DATA / "pol406_dib23_rational.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
    v = np.array([[float(Fraction(t)) for t in r] for r in rows], dtype=np.float64)
    pts = np.vstack([v, -v])
    cert = json.loads((DATA / "kg3_upper_rotation_certificate.json").read_text(encoding="utf-8"))
    tri = np.array(cert["hull_facets"], dtype=np.int64)
    p1, p2, p3 = pts[tri[:, 0]], pts[tri[:, 1]], pts[tri[:, 2]]
    a = np.cross(p2 - p1, p3 - p1)
    off = np.einsum("ij,ij->i", a, p1)
    assert len(v) == 406 and len(tri) == 1620 and (off > 0).all()
    na = np.linalg.norm(a, axis=1)
    edges = np.unique(np.sort(np.concatenate([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]]), axis=1), axis=0)
    nxt: list[dict] = [dict() for _ in range(len(pts))]
    for idx, (i, j, k) in enumerate(tri):
        for p, q, r in ((i, j, k), (j, k, i), (k, i, j)):
            nxt[p][q] = (r, idx)
    links = []
    for p in range(len(pts)):
        start = next(iter(nxt[p]))
        cur, order = start, []
        while True:
            r, idx = nxt[p][cur]
            order.append(idx)
            cur = r
            if cur == start:
                break
        links.append(order)
    poly = Poly(pts, tri, a / na[:, None], off / na, a / off[:, None], edges, np.bincount(tri.ravel(), minlength=len(pts)), links)
    assert len(edges) == 2430 and sum(len(o) for o in links) == 4860
    return poly


def fibonacci_sphere(n: int) -> np.ndarray:
    i = np.arange(n, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / n)
    th = np.pi * (1.0 + 5.0**0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], axis=1)


def sphere_functions(poly: Poly, n: int = 1_000_000) -> tuple[np.ndarray, np.ndarray]:
    """rho(z) = 1/max_F <q_F, z> and h_P(z) = max_v <v, z> on n quasi-uniform directions."""
    cache = _cache_path(f"sphere_{n}.npz")
    if cache and cache.exists():
        d = np.load(cache)
        return d["rho"], d["h"]
    z_all = fibonacci_sphere(n)
    rho, h = np.empty(n), np.empty(n)
    for s in range(0, n, 25000):
        z = z_all[s : s + 25000]
        rho[s : s + 25000] = 1.0 / (z @ poly.polar.T).max(axis=1)
        h[s : s + 25000] = (z @ poly.pts.T).max(axis=1)
    if cache:
        np.savez(cache, rho=rho, h=h)
    return rho, h


def _cache_path(name: str) -> Path | None:
    root = os.environ.get("KG3_FIG_CACHE")  # optional, development only
    if not root:
        return None
    Path(root).mkdir(parents=True, exist_ok=True)
    return Path(root) / name


# ------------------------------------------------------------------------------------------------
# Orthographic rasterizer
# ------------------------------------------------------------------------------------------------


def unit(v) -> np.ndarray:
    v = np.asarray(v, dtype=np.float64)
    return v / np.linalg.norm(v)


def look_at(view: np.ndarray, up=(0.0, 0.0, 1.0), roll_deg: float = 0.0) -> np.ndarray:
    """Rotation whose rows are the camera axes (x right, y up, z toward the viewer) in world
    coordinates; ``view`` points from the polytope toward the camera."""
    w = unit(view)
    u = unit(np.cross(up, w))
    v = np.cross(w, u)
    c, s = np.cos(np.deg2rad(roll_deg)), np.sin(np.deg2rad(roll_deg))
    return np.stack([c * u + s * v, -s * u + c * v, w])


@dataclass
class Raster:
    S: int
    ss: int
    rad: float
    fid: np.ndarray  # (S, S) facet id, -1 off the polytope
    edge: np.ndarray  # (S, S) distance (supersampled px) to the nearest edge of the pixel's facet
    xx: np.ndarray  # camera x of each column
    yy: np.ndarray  # camera y of each row
    ncam: np.ndarray  # (1620, 3) camera-space normals
    vcam: np.ndarray  # (812, 3) camera-space vertices


def rasterize(poly: Poly, R: np.ndarray, size: int, ss: int = 3, fill: float = 1.0) -> Raster:
    key = _cache_path(f"raster_{hashlib.sha1(R.tobytes()).hexdigest()[:12]}_{size}_{ss}_{fill}.npz")
    S = size * ss
    rad = 0.5 * S * fill
    vc = poly.pts @ R.T
    nc = poly.normal @ R.T
    if key and key.exists():
        d = np.load(key)
        fid, edge = d["fid"], d["edge"]
    else:
        X = 0.5 * S + rad * vc[:, 0]
        Y = 0.5 * S - rad * vc[:, 1]
        img = Image.new("I", (S, S), -1)
        draw = ImageDraw.Draw(img)
        for f in np.nonzero(nc[:, 2] > 0.0)[0]:
            i, j, k = poly.facets[f]
            draw.polygon([(X[i], Y[i]), (X[j], Y[j]), (X[k], Y[k])], fill=int(f), outline=int(f))
        fid = np.array(img, dtype=np.int32)
        tri = poly.facets
        PX, PY = X[tri], Y[tri]
        coef = np.zeros((len(tri), 3, 3))
        for e, (a, b) in enumerate(((1, 2), (2, 0), (0, 1))):
            dx, dy = PX[:, b] - PX[:, a], PY[:, b] - PY[:, a]
            L = np.hypot(dx, dy) + 1e-12
            coef[:, e, 0], coef[:, e, 1] = -dy / L, dx / L
            coef[:, e, 2] = (dy * PX[:, a] - dx * PY[:, a]) / L
        edge = np.full((S, S), np.inf, dtype=np.float32)
        for r0 in range(0, S, 192):
            blk = fid[r0 : r0 + 192]
            rr, cc = np.nonzero(blk >= 0)
            if rr.size == 0:
                continue
            c = coef[blk[rr, cc]]
            px, py = cc + 0.5, rr + r0 + 0.5
            d = np.abs(c[:, :, 0] * px[:, None] + c[:, :, 1] * py[:, None] + c[:, :, 2]).min(axis=1)
            edge[r0 + rr, cc] = d
        if key:
            np.savez(key, fid=fid, edge=edge)
    xx = ((np.arange(S) + 0.5) - 0.5 * S) / rad
    yy = (0.5 * S - (np.arange(S) + 0.5)) / rad
    return Raster(S, ss, rad, fid, edge, xx, yy, nc, vc)


@dataclass
class Surf:
    """Per-pixel surface attributes on the covered pixels of a raster."""

    rr: np.ndarray
    cc: np.ndarray
    f: np.ndarray
    n: np.ndarray  # flat facet normal (camera space)
    ns: np.ndarray  # smooth radial normal
    p: np.ndarray  # surface point
    edge: np.ndarray


def surface(r: Raster, poly: Poly) -> Surf:
    rr, cc = np.nonzero(r.fid >= 0)
    f = r.fid[rr, cc]
    n = r.ncam[f]
    x, y = r.xx[cc], r.yy[rr]
    nz = np.maximum(n[:, 2], 1e-3)
    z = (poly.dist[f] - n[:, 0] * x - n[:, 1] * y) / nz
    p = np.stack([x, y, z], axis=1)
    ns = p / np.linalg.norm(p, axis=1, keepdims=True)
    return Surf(rr, cc, f, n, ns, p, r.edge[rr, cc].astype(np.float64))


def to_image(r: Raster, s: Surf, rgb: np.ndarray, alpha: np.ndarray | None = None) -> np.ndarray:
    """Premultiplied RGBA at the final resolution (box filter over the supersampled grid)."""
    S, k = r.S, r.ss
    out = np.zeros((S, S, 4), dtype=np.float32)
    a = np.ones(len(s.rr)) if alpha is None else alpha
    out[s.rr, s.cc, :3] = (rgb * a[:, None]).astype(np.float32)
    out[s.rr, s.cc, 3] = a
    return out.reshape(S // k, k, S // k, k, 4).mean(axis=(1, 3))


def smoothstep(e0, e1, x):
    t = np.clip((x - e0) / (e1 - e0), 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)


def hexrgb(h: str) -> np.ndarray:
    h = h.lstrip("#")
    return np.array([int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4)])


def over(bg: np.ndarray, rgba: np.ndarray, x0: int, y0: int) -> None:
    """Composite premultiplied ``rgba`` onto ``bg`` (H, W, 3) with its top-left at (x0, y0)."""
    h, w = rgba.shape[:2]
    ys, xs = slice(max(y0, 0), min(y0 + h, bg.shape[0])), slice(max(x0, 0), min(x0 + w, bg.shape[1]))
    sub = rgba[ys.start - y0 : ys.stop - y0, xs.start - x0 : xs.stop - x0]
    bg[ys, xs] = sub[..., :3] + bg[ys, xs] * (1.0 - sub[..., 3:4])


def blur(a: np.ndarray, sigma: float) -> np.ndarray:
    if a.ndim == 3:
        return np.stack([ndimage.gaussian_filter(a[..., c], sigma) for c in range(a.shape[2])], axis=-1)
    return ndimage.gaussian_filter(a, sigma)


def ellipse_mask(shape, cx, cy, rx, ry) -> np.ndarray:
    yy, xx = np.mgrid[0 : shape[0], 0 : shape[1]]
    return ((((xx - cx) / rx) ** 2 + ((yy - cy) / ry) ** 2) <= 1.0).astype(np.float64)


# ------------------------------------------------------------------------------------------------
# Matplotlib canvas helpers (pixel coordinates, origin top-left)
# ------------------------------------------------------------------------------------------------


def pt(px: float) -> float:
    return px * 72.0 / DPI


def canvas(bg: np.ndarray):
    fig = plt.figure(figsize=(W / DPI, H / DPI), dpi=DPI)
    fig.patch.set_alpha(0.0)
    fig.figimage((np.clip(bg, 0, 1) * 255 + 0.5).astype(np.uint8), xo=0, yo=0, origin="upper", zorder=-100)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, W)
    ax.set_ylim(H, 0)
    ax.axis("off")
    ax.patch.set_alpha(0.0)
    return fig, ax


def T(ax, x, y, s, px, family="Poppins", weight=400, color="#000000", ha="left", va="baseline", style="normal", alpha=1.0, z=6, **kw):
    return ax.text(x, y, s, fontsize=pt(px), family=family, weight=weight, color=color, ha=ha, va=va,
                   style=style, alpha=alpha, zorder=z, **kw)


def width_of(fig, artist) -> float:
    return artist.get_window_extent(renderer=fig.canvas.get_renderer()).width


def bbox_of(fig, artist):
    """Bounding box in canvas pixel coordinates (x0, y0, x1, y1), y measured from the top."""
    bb = artist.get_window_extent(renderer=fig.canvas.get_renderer())
    return bb.x0, H - bb.y1, bb.x1, H - bb.y0


def text_w(fig, ax, s, px, **kw) -> float:
    t = T(ax, 0, 0, s, px, **kw)
    w = width_of(fig, t)
    t.remove()
    return w


def wrap(fig, ax, s, px, max_w, **kw) -> list[str]:
    lines, cur = [], ""
    for word in s.split(" "):
        trial = (cur + " " + word).strip()
        if cur and text_w(fig, ax, trial, px, **kw) > max_w:
            lines.append(cur)
            cur = word
        else:
            cur = trial
    lines.append(cur)
    return lines


def paragraph(fig, ax, x, y, s, px, max_w, leading=1.32, **kw) -> float:
    """Draw wrapped text with its first baseline at y; returns the baseline of the last line."""
    lines = wrap(fig, ax, s, px, max_w, **kw)
    for i, ln in enumerate(lines):
        T(ax, x, y + i * px * leading, ln, px, **kw)
    return y + (len(lines) - 1) * px * leading


def tracked(ax, x, y, s, px, family="Poppins", weight=600, color="#000", tracking=0.16, ha="left", z=6, alpha=1.0) -> float:
    """Letter-spaced caps: glyphs placed one by one from their unhinted advance widths."""
    fp = font_manager.FontProperties(family=family, weight=weight)
    ft = FT2Font(font_manager.findfont(fp))
    ft.set_size(pt(px), DPI)
    adv = [ft.load_char(ord(ch), flags=LoadFlags.NO_HINTING).linearHoriAdvance / 65536.0 for ch in s]
    gap = tracking * px
    total = sum(adv) + gap * (len(s) - 1)
    x0 = {"left": x, "center": x - total / 2.0, "right": x - total}[ha]
    for ch, a in zip(s, adv):
        if ch != " ":
            ax.text(x0, y, ch, fontsize=pt(px), family=family, weight=weight, color=color, va="baseline",
                    zorder=z, alpha=alpha)
        x0 += a + gap
    return total


def line(ax, xs, ys, px=2.0, color="#000", alpha=1.0, z=4, cap="butt", **kw):
    return ax.plot(xs, ys, lw=pt(px), color=color, alpha=alpha, zorder=z, solid_capstyle=cap,
                   dash_capstyle=cap, **kw)[0]


def poly_patch(ax, xy, fc="none", ec="none", px=0.0, alpha=1.0, z=3, **kw):
    p = Polygon(np.asarray(xy), closed=True, fc=fc, ec=ec, lw=pt(px), alpha=alpha, zorder=z, **kw)
    ax.add_patch(p)
    return p


def rounded(ax, x, y, w, h, r, fc="none", ec="none", px=0.0, alpha=1.0, z=2):
    p = FancyBboxPatch((x + r, y + r), w - 2 * r, h - 2 * r, boxstyle=f"round,pad={r}", fc=fc, ec=ec,
                       lw=pt(px), alpha=alpha, zorder=z, mutation_aspect=1.0)
    ax.add_patch(p)
    return p


def save(fig, path: Path) -> None:
    fig.savefig(path, dpi=DPI)
    plt.close(fig)
    im = Image.open(path).convert("RGB")
    assert im.size == (W, H), im.size
    im.save(path, optimize=True)


# ------------------------------------------------------------------------------------------------
# Option 1 - warm editorial (Quanta / Nature register)
# ------------------------------------------------------------------------------------------------

O1 = dict(paper="#FAF8F3", ink="#1E1B17", ink2="#4F483F", muted="#8B8378", hair="#D5CCBE", accent="#B4472C",
          porcelain="#ECE6DC", seam="#7A6F60")


def render_porcelain(poly: Poly, R: np.ndarray, size: int, eta_mask: np.ndarray) -> np.ndarray:
    r = rasterize(poly, R, size, ss=2)
    s = surface(r, poly)
    n, ns = s.n, s.ns
    alb = np.tile(hexrgb(O1["porcelain"]), (len(poly.facets), 1))
    alb[eta_mask] = hexrgb("#C2573A")
    alb = alb[s.f]
    key, fil = unit([-0.50, 0.64, 0.58]), unit([0.92, -0.08, 0.38])
    hk = unit(key + np.array([0.0, 0.0, 1.0]))
    lam = np.clip((n @ key + 0.22) / 1.22, 0.0, 1.0)
    lam_f = np.clip(n @ fil, 0.0, 1.0)
    up = 0.5 + 0.5 * ns[:, 1]
    amb = np.outer(up, hexrgb("#F6F3EE")) + np.outer(1.0 - up, hexrgb("#B9AC98"))
    col = alb * (0.40 * amb + 0.74 * lam[:, None] * hexrgb("#FFF8EE") + 0.20 * lam_f[:, None] * hexrgb("#DCE6F5"))
    spec = 0.50 * np.clip(n @ hk, 0.0, 1.0) ** 110 + 0.07 * np.clip(ns @ hk, 0.0, 1.0) ** 12
    col += spec[:, None] * hexrgb("#FFFDF8")
    fres = (1.0 - np.clip(ns[:, 2], 0.0, 1.0)) ** 3
    col += (0.10 * fres * np.clip(ns @ unit([0.55, 0.75, 0.0]), 0.0, 1.0))[:, None] * hexrgb("#FFF6E8")
    ao = 1.0 - 0.20 * smoothstep(-0.45, -1.0, ns[:, 1])
    col *= ao[:, None]
    seam = smoothstep(1.7, 0.6, s.edge)
    col = col * (1.0 - 0.30 * seam[:, None]) + 0.30 * seam[:, None] * col * hexrgb(O1["seam"]) * 0.9
    return to_image(r, s, np.clip(col, 0.0, 1.0))


def option1(poly: Poly, nums: Numbers, out: Path) -> None:
    c = O1
    paper = hexrgb(c["paper"])
    bg = np.ones((H, W, 3)) * paper
    yy, xx = np.mgrid[0:H, 0:W]
    cx, cy, R = 790, 735, 515
    pool = np.exp(-(((xx - cx) / 900.0) ** 2 + ((yy - cy) / 760.0) ** 2))
    bg = bg * (0.985 + 0.015 * pool[..., None]) + 0.012 * pool[..., None]
    vig = np.clip(np.hypot((xx - W / 2) / (W * 0.62), (yy - H / 2) / (H * 0.62)), 0, 1.5)
    bg *= (1.0 - 0.035 * smoothstep(0.55, 1.25, vig))[..., None]
    # Soft ground shadow (penumbra + contact)
    sh = 0.42 * blur(ellipse_mask((H, W), cx + 0.10 * R, cy + 0.95 * R, 0.86 * R, 0.17 * R), 0.085 * R)
    sh += 0.55 * blur(ellipse_mask((H, W), cx + 0.03 * R, cy + 0.985 * R, 0.40 * R, 0.045 * R), 0.022 * R)
    tint = hexrgb("#5B4F42")
    bg = bg * (1.0 - sh[..., None]) + sh[..., None] * bg * tint
    # The sculpture: a 5-fold rosette sits above-left, in the key light.
    eta = poly.dist.min()
    eta_mask = poly.dist - eta < 1e-12
    Rv = look_at(np.array([0.36, -0.86, 0.42]), up=(0.0, 0.0, 1.0), roll_deg=-8.0)
    img = render_porcelain(poly, Rv, 2 * R, eta_mask)
    over(bg, img, cx - R, cy - R)

    with plt.rc_context(rc_params()):
        fig, ax = canvas(bg)
        X0, X1 = 1540, 2760
        # Kicker, headline, deck
        tracked(ax, X0, 196, "GROTHENDIECK’S CONSTANT  ·  ORDER THREE", 30, weight=600, color=c["accent"], tracking=0.2)
        head = T(ax, X0 - 6, 372, r"$K_G(3)$ < " + nums.thm1, 158, family="Spectral", weight=400, color=c["ink"])
        assert bbox_of(fig, head)[2] < X1 + 10
        deck = ("A new certified upper bound, from exact integration over all 1,620 facets "
                "of the same 406-direction polytope as the previous record.")
        yb = paragraph(fig, ax, X0, 468, deck, 42, X1 - X0, family="Spectral", weight=300, style="italic", color=c["ink2"], leading=1.28)
        # Three stats
        ys = yb + 118
        col_w = (X1 - X0) / 3.0
        stats = [
            (r"$-$" + nums.gain1 + r"$\,\times\,10^{-4}$", f"below the previous record, {nums.prev_claim} (Pokutta, Nov 2026)"),
            (r"$>$" + nums.vis7, r"two-qubit Werner critical visibility $v^{\,c}_{\mathrm{proj}}=1/K_G(3)$"),
            ("0 floats", f"exact rationals and {nums.prec_bits}-bit dyadic intervals; about 20 s of stdlib Python"),
        ]
        for i, (val, lab) in enumerate(stats):
            x = X0 + i * col_w
            if i:
                line(ax, [x - 26, x - 26], [ys - 64, ys + 92], 1.4, c["hair"])
            T(ax, x, ys, val, 58, family="Spectral", weight=400, color=c["ink"])
            paragraph(fig, ax, x, ys + 50, lab, 25, col_w - 64, family="Poppins", weight=400, color=c["ink2"], leading=1.4)
        # --- Precision ruler of certified bounds ---
        y_sec = ys + 205
        line(ax, [X0, X1], [y_sec - 52, y_sec - 52], 1.4, c["hair"])
        tracked(ax, X0, y_sec, "SELECTED CERTIFIED BOUNDS, 2008 – 2026", 23, weight=600, color=c["muted"], tracking=0.2)
        draw_ruler_main(fig, ax, nums, X0, X1, y_sec + 300, c)
        # Museum label under the sculpture
        lx = cx
        T(ax, lx, 1437, "pol406, the polytope behind the bound", 42, family="Spectral", weight=400, style="italic", color=c["ink"], ha="center")
        tracked(ax, lx, 1490, f"{nums.points} VERTICES  ·  {nums.edges:,} EDGES  ·  {nums.facets:,} TRIANGULAR FACETS", 21, weight=500, color=c["ink2"], tracking=0.16, ha="center")
        sw = T(ax, lx + 22, 1540, rf"the 120 facets that touch the inscribed sphere, radius $\eta={nums.eta7}$", 25, color=c["ink2"], ha="center")
        bx0 = bbox_of(fig, sw)[0]
        ax.add_patch(Polygon([[bx0 - 44, 1540], [bx0 - 16, 1540], [bx0 - 30, 1516]], closed=True, fc="#C2573A", ec="none", zorder=6))
        # Footer
        T(ax, X1, 1580, "Upper bounds: Hirsch et al., Quantum 1, 3 (2017); Designolle et al., PRR 5, 043059 (2023); Pokutta, lemmata 2611.00009 (2026).   "
          "Lower bounds: Vértesi, PRA 78, 032112 (2008); Designolle et al. (2023); Pokutta (2026).", 18.5, color=c["muted"], ha="right")
        save(fig, out)


def draw_ruler_main(fig, ax, nums: Numbers, X0, X1, y, c) -> None:
    f = nums.f
    v0, v1 = 1.410, 1.470
    X = lambda v: X0 + (v - v0) / (v1 - v0) * (X1 - X0)  # noqa: E731
    # Certified window wash
    xa, xb = X(f["lower"]), X(f["thm1"])
    ax.add_patch(Polygon([[xa, y - 30], [xb, y - 30], [xb, y + 30], [xa, y + 30]], closed=True, fc=c["accent"], alpha=0.10, ec="none", zorder=2))
    # Ticks
    for k in range(0, 601):
        v = v0 + k * 0.0001
        if k % 100 == 0:
            L, w = 30, 2.2
        elif k % 50 == 0:
            L, w = 20, 1.6
        elif k % 10 == 0:
            L, w = 12, 1.3
        else:
            continue
        line(ax, [X(v), X(v)], [y - L / 2, y + L / 2], w, c["ink"] if k % 100 == 0 else c["ink2"], z=4)
    line(ax, [X0, X1], [y, y], 2.0, c["ink"], z=4)
    for k in range(0, 7):
        v = v0 + 0.01 * k
        T(ax, X(v), y + 64, f"{v:.2f}", 24, family="IBM Plex Mono", weight=500, color=c["muted"], ha="center")
    # Markers: upper bounds above (pointing down), lower bounds below (pointing up)
    def mark(v, up, colr, size=15):
        x = X(v)
        if up:
            poly_patch(ax, [[x - size * 0.62, y - 22 - size], [x + size * 0.62, y - 22 - size], [x, y - 22]], fc=colr, z=7)
        else:
            poly_patch(ax, [[x - size * 0.62, y + 22 + size], [x + size * 0.62, y + 22 + size], [x, y + 22]], fc=colr, z=7)
    def label(xa, ytxt, who, val, ha, bold=False):
        fam_w = 600 if bold else 400
        size = 26 if bold else 23
        tv = T(ax, 0, 0, val, size, family="IBM Plex Mono", weight=fam_w + 100 if bold else 500, color=c["accent"] if bold else c["ink"])
        vw = width_of(fig, tv); tv.remove()
        tw = text_w(fig, ax, who + "  ", size, weight=fam_w)
        x0 = xa + 10 if ha == "left" else xa - 10 - tw - vw
        T(ax, x0, ytxt, who + "  ", size, weight=fam_w, color=c["ink"] if bold else c["ink2"])
        T(ax, x0 + tw, ytxt, val, size, family="IBM Plex Mono", weight=600 if bold else 500, color=c["accent"] if bold else c["ink"])
    uppers = [
        (f["hirsch"], "Hirsch et al. 2017", HIRSCH2017_UPPER, 3, False),
        (f["dib23"], "Designolle et al. 2023", nums.dib23_upper7, 2, False),
        (f["prev"], "Pokutta, Nov 2026", nums.prev7, 1, False),
        (f["thm1"], "This work", nums.thm1, 0, True),
    ]
    for v, who, val, row, bold in uppers:
        mark(v, True, c["accent"] if bold else c["ink2"], size=19 if bold else 15)
        ytxt = y - 66 - row * 50
        line(ax, [X(v), X(v)], [y - 40, ytxt - 8], 1.6 if bold else 1.2, c["accent"] if bold else c["muted"], z=3)
        label(X(v), ytxt, who, val, "right", bold)
    lowers = [
        (f["vertesi"], "Vértesi 2008", VERTESI2008_LOWER, 0, "left"),
        (f["dib23_lower"], "Designolle et al. 2023", DIB23_LOWER5, 1, "right"),
        (f["lower"], "Pokutta, Nov 2026", nums.lower_best7, 0, "left"),
    ]
    for v, who, val, row, ha in lowers:
        mark(v, False, c["ink2"])
        ytxt = y + 132 + row * 50
        line(ax, [X(v), X(v)], [y + 84, ytxt + 6], 1.2, c["muted"], z=3)
        label(X(v), ytxt, who, val, ha)
    T(ax, (xa + xb) / 2, y - 40, "", 10)
    T(ax, X1, y + 230, f"shaded: today's certified window ({nums.lower_best7}, {nums.thm1})", 22, color=c["muted"], ha="right")



# ------------------------------------------------------------------------------------------------
# Option 2 - obsidian hero with the exact distributions
# ------------------------------------------------------------------------------------------------

O2 = dict(bg="#060A14", ink="#F1F5F9", ink2="#A9B3C4", muted="#6E7A8E", hair="#1E2A40",
          rho="#0A9AB3", h="#8B6CF0", eta="#D9772B", glow="#38D6F5")


def render_obsidian(poly: Poly, R: np.ndarray, size: int) -> tuple[np.ndarray, np.ndarray]:
    r = rasterize(poly, R, size, ss=2)
    s = surface(r, poly)
    n, ns = s.n, s.ns
    rosette = poly.dist > 0.9971  # the 540 facets clustered around the 12 five-fold vertices
    base = np.where(rosette[s.f, None], hexrgb("#0B1730"), hexrgb("#070D1C"))
    key = unit([-0.55, 0.62, 0.56])
    hk = unit(key + np.array([0.0, 0.0, 1.0]))
    dif = np.clip(n @ key, 0.0, 1.0)
    fres = (1.0 - np.clip(ns[:, 2], 0.0, 1.0)) ** 2.2
    th = np.arctan2(ns[:, 1], ns[:, 0])
    stops = np.array([hexrgb("#22D3EE"), hexrgb("#6D7CF7"), hexrgb("#C04FE0"), hexrgb("#3B82F6"), hexrgb("#22D3EE")])
    t = (th + np.pi) / (2 * np.pi) * 4.0
    i0 = np.floor(t).astype(int) % 4
    fr = (t - np.floor(t))[:, None]
    irid = stops[i0] * (1 - fr) + stops[i0 + 1] * fr
    spec = np.clip(n @ hk, 0.0, 1.0) ** 160
    col = base * (0.55 + 1.6 * dif[:, None]) + 1.15 * fres[:, None] * irid + 0.95 * spec[:, None] * hexrgb("#EAF8FF")
    edge = np.exp(-((s.edge / 1.1) ** 2))
    ew = (0.22 + 0.9 * fres + 0.5 * dif) * edge
    col += ew[:, None] * hexrgb("#5FE3FF") * 0.75
    img = to_image(r, s, np.clip(col, 0.0, 1.0))
    eimg = to_image(r, s, np.clip(ew[:, None] * hexrgb("#5FE3FF"), 0, 1))
    return img, eimg


def option2(poly: Poly, nums: Numbers, out: Path) -> None:
    c = O2
    bg = np.ones((H, W, 3)) * hexrgb(c["bg"])
    yy, xx = np.mgrid[0:H, 0:W]
    cx, cy, R = 700, 700, 470
    d = np.hypot(xx - cx, yy - cy)
    bg += np.exp(-(d / 760.0) ** 2)[..., None] * (hexrgb("#0E1E3D") - hexrgb(c["bg"]))
    halo = np.exp(-((d - R) / 46.0) ** 2) * (d > R * 0.98)
    bg += halo[..., None] * hexrgb("#1B5E8A") * 0.45
    Rv = look_at(np.array([-0.30, -0.80, 0.52]), roll_deg=12.0)
    img, eimg = render_obsidian(poly, Rv, 2 * R)
    over(bg, img, cx - R, cy - R)
    glow = np.zeros_like(bg)
    glow[cy - R : cy + R, cx - R : cx + R] = eimg[..., :3]
    bg += 0.55 * blur(glow, 6.0) + 0.35 * blur(glow, 22.0)
    bg = np.clip(bg, 0, 1)

    rho, h = sphere_functions(poly, 400_000)
    f = nums.f
    with plt.rc_context(rc_params()):
        fig, ax = canvas(bg)
        X0, X1 = 1330, 2760
        tracked(ax, X0, 170, "NEW CERTIFIED UPPER BOUND  ·  GROTHENDIECK’S CONSTANT", 27, weight=600, color="#7FDBF0", tracking=0.2)
        hero = T(ax, X0 - 4, 330, r"$K_G(3)<$" + nums.thm1, 150, weight=600, color=c["ink"],
                 path_effects=[patheffects.withStroke(linewidth=pt(w), foreground="#38D6F5", alpha=a) for w, a in ((44, 0.04), (26, 0.06), (12, 0.08))] + [patheffects.Normal()])
        assert bbox_of(fig, hero)[2] < X1 + 10
        T(ax, X0, 410, "Rounder than its worst facet: the exact means of the real 406-direction", 34, weight=300, color=c["ink2"])
        T(ax, X0, 458, r"polytope replace the worst-case inradius $\eta$ and lower the certified bound.", 34, weight=300, color=c["ink2"])
        # Ridgeline chart in canvas pixel coordinates
        v0, v1 = 0.99665, 1.00000
        cx0, cx1 = X0 + 10, X1 - 10
        Xv = lambda v: cx0 + (v - v0) / (v1 - v0) * (cx1 - cx0)  # noqa: E731
        bins = np.arange(v0, v1 + 1e-9, 1e-5)
        mids = 0.5 * (bins[1:] + bins[:-1])
        hr, _ = np.histogram(rho, bins)
        hh, _ = np.histogram(h, bins)
        top = max(hr.max(), hh.max())
        rows = [(700, hr, c["rho"], r"radial function $\rho(z)$ over the sphere", f["beta_hat"], f["beta"], r"$\beta=\mathrm{E}[\rho]\geq$" + nums.beta7, nums.beta_hat7),
                (900, hh, c["h"], r"support function $h_P(z)$ over the sphere", f["alpha_hat"], f["alpha"], r"$\alpha=\mathrm{E}[h_P]\geq$" + nums.alpha7, nums.alpha_hat7)]
        for base, hist, col, lab, vhat, vex, exlab, hatlab in rows:
            hgt = 150.0
            ys = base - hist / top * hgt
            xs = Xv(mids)
            poly_patch(ax, np.concatenate([[[xs[0], base]], np.c_[xs, ys], [[xs[-1], base]]]), fc=col, alpha=0.22, z=3)
            line(ax, xs, ys, 2.6, col, z=4, cap="round")
            line(ax, [cx0, cx1], [base, base], 1.2, c["hair"], z=2)
            yk = np.interp(vex, mids, ys)
            line(ax, [Xv(vex), Xv(vex)], [base, yk], 3.0, c["ink"], z=5)
            line(ax, [Xv(vhat), Xv(vhat)], [base, np.interp(vhat, mids, ys)], 2.0, c["ink2"], z=5, linestyle=(0, (2, 2)))
            ax.annotate("", xy=(Xv(vex) - 4, base - hgt - 22), xytext=(Xv(vhat), base - hgt - 22),
                        arrowprops=dict(arrowstyle="-|>", color=c["ink"], lw=pt(2), mutation_scale=pt(40)), zorder=6)
            T(ax, Xv(vex) + 14, base - hgt - 12, exlab + r"  (exact)", 25, color=c["ink"])
            T(ax, Xv(vhat) - 14, base - hgt - 12, "inradius-only  " + hatlab, 22, color=c["ink2"], ha="right")
            if col == c["rho"]:
                ax.add_patch(Circle((cx1 - 14, base - 61), 9, fc=col, ec="none", zorder=6))
                T(ax, cx1 - 34, base - 52, lab, 25, color=c["ink2"], ha="right")
            else:
                ax.add_patch(Circle((cx0 + 60, base - 101), 9, fc=col, ec="none", zorder=6))
                T(ax, cx0 + 80, base - 92, lab, 25, color=c["ink2"])
        # Facet distances d_F (all 1,620 facets)
        base = 1060
        hf, _ = np.histogram(poly.dist, bins)
        for m, k in zip(mids, hf):
            if k:
                line(ax, [Xv(m), Xv(m)], [base, base - 90 * k / hf.max()], 3.0, c["ink2"], z=4)
        line(ax, [cx0, cx1], [base, base], 1.2, c["hair"], z=2)
        T(ax, cx1, base - 21, r"all 1,620 facet distances $d_F$ — every one between $\eta$ and 0.99744", 25, color=c["ink2"], ha="right")
        # eta wall
        xe = Xv(f["eta"])
        line(ax, [xe, xe], [520, base + 8], 3.0, c["eta"], z=6)
        T(ax, xe + 16, 950, r"worst case $\eta=$" + nums.eta7 + "  (the inradius: all an inradius-only bound sees)", 24, color=c["ink"])
        for k in range(7):
            v = 0.9970 + 0.0005 * k
            line(ax, [Xv(v), Xv(v)], [base + 8, base + 18], 1.4, c["muted"])
            T(ax, Xv(v), base + 54, f"{v:.4f}", 22, family="IBM Plex Mono", color=c["muted"], ha="center")
        T(ax, cx1, base + 96, "distance from the centre of pol406 (unit sphere = 1)", 22, color=c["muted"], ha="right")
        # Stat strip
        tiles = [(r"$v^{\,c}_{\mathrm{proj}}>$" + nums.vis7, "two-qubit Werner critical visibility"),
                 (r"$-$" + nums.gain1 + r"$\times10^{-4}$", f"below the Nov 2026 record {nums.prev_claim}"),
                 ("1,620 + 4,860", "facet cones + normal-cone triangles, exact"),
                 ("0 floats · ~20 s", f"Fraction + {nums.prec_bits}-bit dyadic intervals")]
        tx, tw_, ty, th_ = 120, (W - 240 - 3 * 28) / 4, 1300, 210
        for i, (val, lab) in enumerate(tiles):
            x = tx + i * (tw_ + 28)
            rounded(ax, x, ty, tw_, th_, 22, fc="#0D1526", ec="#22304A", px=1.6, z=2)
            T(ax, x + 40, ty + 104, val, 64, weight=500, color=c["ink"])
            T(ax, x + 40, ty + 162, lab, 25, color=c["ink2"])
        T(ax, W - 120, 1580, rf"Theorem 1 $\leq${nums.thm1_exact} ($L^2$ remainder + Krivine)  ·  Theorem 2, Krivine-free: $K_G(3)<${nums.thm2}  ·  densities from 400,000 quasi-uniform directions; means certified exactly",
          19, color=c["muted"], ha="right")
        save(fig, out)


# ------------------------------------------------------------------------------------------------
# Option 3 - three-step explainer
# ------------------------------------------------------------------------------------------------

O3 = dict(bg="#FFFFFF", card="#F5F7FA", ink="#0F172A", ink2="#475569", muted="#94A3B8", hair="#E2E8F0",
          old="#D97706", new="#2563EB", rec="#059669")


def render_clean(poly: Poly, R: np.ndarray, size: int, star: set) -> np.ndarray:
    r = rasterize(poly, R, size, ss=2)
    s = surface(r, poly)
    key = unit([-0.5, 0.6, 0.62])
    dif = np.clip(s.n @ key, 0, 1)
    base = np.tile(hexrgb("#DCE4F0"), (len(s.f), 1))
    m = np.isin(s.f, list(star))
    base[m] = hexrgb("#93B4F5")
    col = base * (0.62 + 0.42 * dif[:, None])
    e = smoothstep(1.6, 0.5, s.edge)
    col = col * (1 - e[:, None]) + e[:, None] * hexrgb("#FFFFFF")
    return to_image(r, s, np.clip(col, 0, 1))


def option3(poly: Poly, nums: Numbers, out: Path) -> None:
    c = O3
    bg = np.ones((H, W, 3)) * hexrgb(c["bg"])
    f = nums.f
    cards = [(120, 870), (1005, 870), (1890, 870)]
    CY0, CY1 = 330, 1430
    # Step-2 polytope render (composited into the background)
    Rv = look_at(np.array([0.25, -0.88, 0.40]), roll_deg=-6.0)
    vc = poly.pts @ Rv.T
    cand = np.nonzero((poly.degree == 6) & (vc[:, 2] > 0.8))[0]
    v = cand[np.argmin((vc[cand, 0] - 0.30) ** 2 + (vc[cand, 1] + 0.25) ** 2)]
    star = set(poly.links[v])
    PR, pcx, pcy = 280, 1005 + 330, 790
    yy, xx = np.mgrid[0:H, 0:W]
    for x, w in cards:
        rx = np.clip(np.maximum(np.maximum(x + 30 - xx, xx - (x + w - 30)), 0), 0, None)
        ry = np.clip(np.maximum(np.maximum(CY0 + 30 - yy, yy - (CY1 - 30)), 0), 0, None)
        m = np.clip(30.5 - np.hypot(rx, ry), 0, 1)
        bg = bg * (1 - m[..., None]) + m[..., None] * hexrgb(c["card"])
    sh = 0.18 * blur(ellipse_mask((H, W), pcx, pcy + 0.97 * PR, 0.75 * PR, 0.10 * PR), 18)
    bg *= (1 - sh[..., None])
    over(bg, render_clean(poly, Rv, 2 * PR, star), pcx - PR, pcy - PR)
    with plt.rc_context(rc_params()):
        fig, ax = canvas(bg)
        T(ax, 120, 150, "Same polytope. Exact geometry. New record.", 84, weight=700, color=c["ink"])
        T(ax, 120, 222, r"How the certified upper bound on Grothendieck’s constant $K_G(3)$ moved, using the same 406-direction polytope (pol406) as the previous record.", 32, color=c["ink2"])
        heads = [("1", c["old"], "Inradius only", "previous record · Pokutta, Nov 2026"),
                 ("2", c["new"], "Exact polytope integration", "this work · zero floating point"),
                 ("3", c["rec"], "A new certified record", "this work · two theorems")]
        for (x, w), (num, col, hd, sub) in zip(cards, heads):
            ax.add_patch(Circle((x + 76, CY0 + 82), 40, fc=col, ec="none", zorder=3))
            T(ax, x + 76, CY0 + 82, num, 44, weight=700, color="#FFFFFF", ha="center", va="center_baseline")
            T(ax, x + 140, CY0 + 76, hd, 44, weight=600, color=c["ink"], va="center_baseline")
            T(ax, x + 140, CY0 + 148, sub, 25, color=c["ink2"])
        for x in (990, 1875):
            ax.add_patch(Circle((x + 7, 880), 34, fc="#FFFFFF", ec=c["hair"], lw=pt(2), zorder=8))
            T(ax, x + 9, 880, "›", 60, weight=600, color=c["ink2"], ha="center", va="center_baseline", z=9)
        # --- Step 1: exaggerated real cross-section vs inscribed circle ---
        fe = int(np.argmin(poly.dist))
        u1 = poly.normal[fe]
        five = poly.pts[poly.degree == 5]
        cvec = five[np.argmax(five @ u1)]
        u2 = unit(cvec - (cvec @ u1) * u1)
        th = np.linspace(0, 2 * np.pi, 6000, endpoint=False)
        Z = np.cos(th)[:, None] * u1 + np.sin(th)[:, None] * u2
        rho = 1.0 / (Z @ poly.polar.T).max(axis=1)
        K, RR, ox, oy = 110.0, 330, 120 + 435, 800
        r_disp = RR * (1 - K * (1 - rho))
        r_eta = RR * (1 - K * (1 - f["eta"]))
        ang = th + np.pi / 2
        bx, by = ox + r_disp * np.cos(ang), oy - r_disp * np.sin(ang)
        ex, ey = ox + r_eta * np.cos(ang), oy - r_eta * np.sin(ang)
        ring = np.concatenate([np.c_[bx, by], np.c_[ex, ey][::-1]])
        poly_patch(ax, ring, fc=c["old"], alpha=0.22, z=2)
        poly_patch(ax, np.c_[ex, ey], fc="#FFFFFF", ec=c["old"], px=3.2, z=3, linestyle=(0, (4, 3)))
        line(ax, np.r_[bx, bx[0]], np.r_[by, by[0]], 2.6, c["ink"], z=4)
        ax.add_patch(Circle((ox, oy), RR, fc="none", ec=c["muted"], lw=pt(1.4), zorder=1, linestyle=(0, (1, 3))))
        T(ax, ox, oy - 18, r"inscribed sphere", 27, weight=600, color=c["ink"], ha="center")
        T(ax, ox, oy + 22, r"radius $\eta=$" + nums.eta7, 27, color=c["ink"], ha="center")
        T(ax, 120 + 60, 1240, "Real slice of pol406 (black) vs. its inscribed sphere (dashed).", 23, color=c["ink2"])
        T(ax, 120 + 60, 1276, "Shaded: geometry the bound ignores. Radial gaps magnified ×110.", 23, color=c["ink2"])
        rounded(ax, 180, 1310, 750, 92, 20, fc="#FFFFFF", ec=c["hair"], px=1.6, z=2)
        T(ax, 220, 1372, r"$K_G(3)<$ " + nums.prev7, 46, weight=600, color=c["ink2"])
        # --- Step 2: facet cone and normal-cone fan on the render ---
        sx = lambda p: pcx + PR * p[0]  # noqa: E731
        sy = lambda p: pcy - PR * p[1]  # noqa: E731
        ff = poly.links[v][0]
        for k in poly.facets[ff]:
            line(ax, [sx(vc[k]), pcx], [sy(vc[k]), pcy], 1.8, c["new"], z=5, linestyle=(0, (3, 3)))
        ax.add_patch(Circle((pcx, pcy), 7, fc=c["ink"], zorder=6))
        T(ax, pcx - 14, pcy + 34, "centre", 21, color=c["ink2"], ha="right")
        # loupe: gnomonic view of the vertex star (primal) and its normal cone (dual)
        vw = poly.pts[v]
        t1 = unit(Rv[0] - (Rv[0] @ vw) * vw)
        t2 = np.cross(vw, t1)
        LX, LY, LR, sc = 1005 + 640, 925, 190, 1160.0
        g = lambda w: ((w / (w @ vw) - vw) @ t1 * sc + LX, -(w / (w @ vw) - vw) @ t2 * sc + LY)  # noqa: E731
        ax.add_patch(Circle((LX, LY), LR + 8, fc="#FFFFFF", ec=c["ink"], lw=pt(3), zorder=6))
        line(ax, [sx(vc[v]), LX - LR * 0.72], [sy(vc[v]), LY - LR * 0.72], 2.0, c["ink"], z=6)
        ax.add_patch(Circle((sx(vc[v]), sy(vc[v])), 16, fc="none", ec=c["ink"], lw=pt(2.4), zorder=7))
        clip = Circle((LX, LY), LR, transform=ax.transData)
        near = np.nonzero(poly.normal @ vw > np.cos(0.30))[0]
        for fi in near:
            xy = np.array([g(poly.pts[k]) for k in poly.facets[fi]])
            p = poly_patch(ax, xy, fc="#93B4F5" if fi in star else "#E5EBF5", ec="#FFFFFF", px=2.0, z=7)
            p.set_clip_path(clip)
        lk = poly.links[v]
        q = [g(poly.polar[fi]) for fi in lk]
        for i in range(len(lk)):
            poly_patch(ax, [g(vw), q[i], q[(i + 1) % len(lk)]], fc=c["rec"] if i % 2 else "#34D399", ec="#FFFFFF", px=2.0, z=8, alpha=0.95)
        ff_xy = np.array([g(poly.pts[k]) for k in poly.facets[ff]])
        poly_patch(ax, ff_xy, fc="none", ec=c["new"], px=4.0, z=9)
        T(ax, 1005 + 60, 1180, r"Dashed: one of 1,620 facet cones (gives $\beta$ and $\mathrm{E}[\rho^2]$).", 23, color=c["ink2"])
        T(ax, 1005 + 60, 1216, "Green: a vertex’s normal cone, cut into triangles;", 23, color=c["ink2"])
        T(ax, 1005 + 60, 1252, r"4,860 of them in all (gives $\alpha$).", 23, color=c["ink2"])
        rounded(ax, 1065, 1310, 750, 92, 20, fc="#FFFFFF", ec=c["hair"], px=1.6, z=2)
        T(ax, 1105, 1372, r"$\alpha\geq$" + nums.alpha7 + r"   $\beta\geq$" + nums.beta7, 38, weight=600, color=c["new"])
        # --- Step 3: dial from DIB23 to the pol406 floor ---
        gx, gy, gr = 1890 + 420, 1010, 300
        span = f["dib23"] - f["floor"]
        angf = lambda val: np.pi * (1 - (f["dib23"] - val) / span)  # noqa: E731
        def arc(a0, a1, r0, r1, col, z=3):
            a = np.linspace(a0, a1, 200)
            pts_ = np.r_[np.c_[gx + r1 * np.cos(a), gy - r1 * np.sin(a)], np.c_[gx + r0 * np.cos(a[::-1]), gy - r0 * np.sin(a[::-1])]]
            poly_patch(ax, pts_, fc=col, z=z)
        arc(0, np.pi, gr - 34, gr, c["hair"])
        arc(angf(f["thm1"]), np.pi, gr - 34, gr, c["rec"], z=4)
        for val, lab, num, side, rr_ in [(f["dib23"], "Designolle et al. 2023", nums.dib23_upper7, "l", 0),
                                          (f["prev"], "Pokutta 2026", nums.prev7, "l", 0),
                                          (f["thm2"], "Thm 2 (no Krivine)", nums.thm2, "l", 1),
                                          (f["thm1"], "Thm 1", nums.thm1, "r", 0)]:
            a = angf(val)
            line(ax, [gx + (gr - 44) * np.cos(a), gx + (gr + 12) * np.cos(a)], [gy - (gr - 44) * np.sin(a), gy - (gr + 12) * np.sin(a)], 3.0, c["ink"], z=5)
        lab_pos = [(f["dib23"], gx - gr, gy + 50, "center", "Designolle et al. 2023", nums.dib23_upper7),
                   (f["prev"], gx - 120, gy - gr - 70, "right", "Pokutta, Nov 2026", nums.prev7),
                   (f["thm2"], gx + 150, gy - gr - 70, "right", "Thm 2 (no Krivine)", nums.thm2),
                   (f["thm1"], 2735, gy - gr - 10, "right", "Thm 1", nums.thm1)]
        for val, lx, ly, ha, lab, num in lab_pos:
            a = angf(val)
            if ha != "center":
                line(ax, [gx + (gr + 14) * np.cos(a), lx], [gy - (gr + 14) * np.sin(a), ly + 22], 1.2, c["muted"], z=4)
            yl = ly if ha != "center" else ly + 30
            T(ax, lx, yl - 22, lab, 22, color=c["ink2"], ha=ha)
            T(ax, lx, yl + 14, num, 28, family="IBM Plex Mono", weight=600, color=c["rec"] if lab == "Thm 1" else c["ink"], ha=ha)
        T(ax, gx + gr + 10, gy + 50, f"≈ {nums.floor4}", 28, family="IBM Plex Mono", weight=600, color=c["ink"], ha="right")
        T(ax, gx + gr + 10, gy + 84, "limit of this method on pol406", 21, color=c["ink2"], ha="right")
        a = angf(f["thm1"])
        line(ax, [gx, gx + (gr - 60) * np.cos(a)], [gy, gy - (gr - 60) * np.sin(a)], 6.0, c["ink"], z=6, cap="round")
        ax.add_patch(Circle((gx, gy), 18, fc=c["ink"], zorder=7))
        T(ax, gx - 20, gy + 150, "tighter", 24, weight=600, color=c["ink2"], ha="right")
        ax.annotate("", xy=(gx + 90, gy + 141), xytext=(gx, gy + 141), arrowprops=dict(arrowstyle="-|>", color=c["ink2"], lw=pt(2.4), mutation_scale=pt(40)), zorder=6)
        rounded(ax, 1950, 1310, 750, 92, 20, fc=c["rec"], z=2)
        T(ax, 1990, 1372, r"$K_G(3)<$ " + nums.thm1, 46, weight=700, color="#FFFFFF")
        T(ax, 120, 1530, rf"Two-qubit Werner states: $v^{{\,c}}_{{\mathrm{{proj}}}}=1/K_G(3)>${nums.vis7}   ·   improvement over the previous record: $-${nums.gain1}$\times10^{{-4}}$   ·   verify in about 20 s with stdlib Python",
          27, color=c["ink2"])
        save(fig, out)


# ------------------------------------------------------------------------------------------------
# main
# ------------------------------------------------------------------------------------------------


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", choices=["1", "2", "3"], help="render a single option")
    args = ap.parse_args()
    t0 = time.time()
    setup_fonts()
    nums = load_numbers()
    poly = load_polytope()
    jobs = {"1": ("option1_quanta_editorial.png", option1), "2": ("option2_obsidian_flagship.png", option2), "3": ("option3_visual_explainer.png", option3)}
    for key, (name, fn) in jobs.items():
        if args.only and args.only != key:
            continue
        t = time.time()
        fn(poly, nums, HERE / name)
        print(f"wrote {name}  ({(HERE / name).stat().st_size / 1e6:.2f} MB, {time.time() - t:.0f} s)")
    print(f"done in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
