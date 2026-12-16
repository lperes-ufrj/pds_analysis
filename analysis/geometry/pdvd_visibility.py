"""Geometric visibility of the ProtoDUNE-VD X-ARAPUCAs to a muon track.

Every symbol used below, with its unit and where its value comes from:

    r          point on the track where light is emitted, cm (LArSoft PDVD frame)
    c_i        centre of module i's window, cm (pdvd_xa_geometry.json)
    n_i        unit normal of the window, pointing into the LAr it sees
    a, b       half sides of the window, cm; a = b = 65.3/2 = 32.65 cm
               (active surface 65.3 x 65.3 cm2, slide 36 of the March 2025 workshop)
    h          perpendicular distance from r to the window plane, cm
    d_k        distance from r to the centre of tile k of the window, cm
    theta_k    incidence angle on tile k, cos(theta_k) = h / d_k
    Omega_k    exact solid angle of tile k seen from r, sr
    lambda_R   Rayleigh scattering length, cm; 99.1 cm at 128 nm
               (Babicz et al. 2020, arXiv:2002.09346); scales roughly as wavelength^4
    lambda_abs absorption length, cm; purity dependent, default infinite (no absorption)
    A(theta)   angular acceptance of the window beyond the projected area, dimensionless;
               default 1 (unknown for the dichroic filter + WLS stack)
    T_FC       field-cage bar transparency in front of membrane modules, dimensionless
    T_cath     cathode transparency for light crossing x = 0, dimensionless (0 = opaque)

Point visibility, the fraction of photons emitted isotropically at r that reach
module i on a straight (direct) path:

    v_i(r) = sum_k Omega_k(r) / (4 pi) * exp(-d_k/lambda_R - d_k/lambda_abs) * A(theta_k) * T_FC * T_cath

Track visibility, in cm, for a straight segment from p0 to p1 (s = path length, cm):

    G_i = integral over the segment of v_i(r(s)) ds

Expected photoelectrons on module i:

    N_i = Y_gamma * (dE/dx) * eps_i * G_i

    Y_gamma   scintillation yield, photons/MeV; about 4e4 at zero field for a MIP,
              lower with field (recombination)
    dE/dx     mean energy loss, MeV/cm; 2.1 MeV/cm for a minimum-ionising muon in LAr
              (PDG), within ~10 % for crossing cosmic muons of 1-100 GeV
    eps_i     photon detection efficiency of module i, dimensionless (~2-3 %)

So S_i / (G_i * dE/dx), with S_i the measured light of module i in PE, estimates
Y_gamma * eps_i and is the geometry-corrected quantity to compare between modules.

With lambda_R = lambda_abs = inf and A = 1, v_i is the pure solid-angle fraction.
Rayleigh-scattered photons are not lost in the real detector: they reach some module
later and from another direction. v_i with finite lambda_R is the DIRECT light only.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_GEOMETRY = HERE / "pdvd_xa_geometry.json"

RAYLEIGH_128NM_CM = 99.1   # Babicz et al. 2020 (arXiv:2002.09346), at 128 nm


def rayleigh_length_cm(wavelength_nm, l128=RAYLEIGH_128NM_CM):
    """Rayleigh length scaled as wavelength^4 from its 128 nm value.

    lambda_R(w) = l128 * (w / 128 nm)^4, w in nm, result in cm. The lambda^4 law
    ignores the dispersion of the refractive index near the 128 nm resonance, so
    it underestimates the growth just above 128 nm; good to a factor ~2 at 200 nm.
    """
    return l128 * (np.asarray(wavelength_nm, float) / 128.0) ** 4


@dataclass
class Module:
    name: str
    center: np.ndarray          # cm
    normal: np.ndarray          # unit, into the LAr it sees
    u: np.ndarray               # unit, first in-plane axis
    v: np.ndarray               # unit, second in-plane axis
    half_u: float               # cm
    half_v: float               # cm
    double_sided: bool = False
    side_volume: int = 0        # +1 top (x>0), -1 bottom (x<0), 0 both


@dataclass
class Detector:
    modules: dict
    active_volume: dict
    cathode_x: float = 0.0
    cathode_transparency: float = 0.0
    field_cage_transparency: float = 1.0
    meta: dict = field(default_factory=dict)


def load_geometry(path=DEFAULT_GEOMETRY, **overrides):
    """Detector from the JSON geometry file. overrides replace top-level keys
    (e.g. membrane_gap_cm=10) before the modules are built."""
    cfg = json.loads(Path(path).read_text())
    cfg.update(overrides)
    half = cfg["xa_active_side_cm"] / 2.0
    y_face = cfg["active_volume"]["y"]
    modules = {}
    for name, m in cfg["modules"].items():
        if m["wall"] in ("+y", "-y"):
            sign = 1.0 if m["wall"] == "+y" else -1.0
            y = (y_face[1] if sign > 0 else y_face[0]) + sign * cfg["membrane_gap_cm"]
            modules[name] = Module(
                name=name, center=np.array([m["x"], y, m["z"]], float),
                normal=np.array([0.0, -sign, 0.0]), u=np.array([1.0, 0, 0]),
                v=np.array([0, 0, 1.0]), half_u=half, half_v=half,
                side_volume=1 if m["x"] > cfg.get("cathode_x", 0.0) else -1)
        elif m["wall"] == "cathode":
            modules[name] = Module(
                name=name, center=np.array([cfg.get("cathode_x", 0.0), m["y"], m["z"]], float),
                normal=np.array([1.0, 0, 0]), u=np.array([0, 1.0, 0]), v=np.array([0, 0, 1.0]),
                half_u=half, half_v=half, double_sided=True, side_volume=0)
        else:
            raise ValueError(f"unknown wall {m['wall']!r} for {name}")
    return Detector(modules=modules, active_volume=cfg["active_volume"],
                    cathode_x=cfg.get("cathode_x", 0.0),
                    cathode_transparency=cfg.get("cathode_transparency", 0.0),
                    field_cage_transparency=cfg.get("field_cage_transparency", 1.0),
                    meta={k: v for k, v in cfg.items() if k.startswith("_")})


def _F(x, y, h):
    # Corner term of the rectangle solid angle: arctan(x y / (h sqrt(x^2+y^2+h^2))).
    return np.arctan2(x * y, h * np.sqrt(x * x + y * y + h * h))


def rectangle_solid_angle(px, py, h, x1, x2, y1, y2):
    """Exact solid angle (sr) of the rectangle [x1,x2] x [y1,y2] in the plane z=0,
    seen from the point (px, py, h) with h > 0 (all cm):

        Omega = F(x2-px, y2-py) - F(x1-px, y2-py) - F(x2-px, y1-py) + F(x1-px, y1-py)
        F(x, y) = arctan( x y / (h sqrt(x^2 + y^2 + h^2)) )

    Limits: Omega -> 2 pi when h -> 0 over the inside of the rectangle;
    Omega -> area * h / d^3 far away (d = distance to the centre)."""
    X1, X2, Y1, Y2 = x1 - px, x2 - px, y1 - py, y2 - py
    return _F(X2, Y2, h) - _F(X1, Y2, h) - _F(X2, Y1, h) + _F(X1, Y1, h)


def point_visibility(points, module, det, n_tiles=6, rayleigh_cm=np.inf,
                     absorption_cm=np.inf, acceptance=None):
    """v_i(r) for an (N, 3) array of points (cm). See the module docstring.

    n_tiles   the window is split into n_tiles x n_tiles tiles, each with its exact
              solid angle, so distance and angle factors are evaluated per tile
    acceptance  callable cos(theta) -> A, or None for A = 1
    """
    P = np.atleast_2d(np.asarray(points, float))
    rel = P - module.center
    h = rel @ module.normal
    pu, pv = rel @ module.u, rel @ module.v
    if module.double_sided:
        h = np.abs(h)
    vis = np.zeros(len(P))
    ok = h > 1e-6
    if not ok.any():
        return vis
    h_, pu_, pv_ = h[ok], pu[ok], pv[ok]
    edges_u = np.linspace(-module.half_u, module.half_u, n_tiles + 1)
    edges_v = np.linspace(-module.half_v, module.half_v, n_tiles + 1)
    out = np.zeros(ok.sum())
    for i in range(n_tiles):
        for j in range(n_tiles):
            om = rectangle_solid_angle(pu_, pv_, h_, edges_u[i], edges_u[i + 1],
                                       edges_v[j], edges_v[j + 1])
            cu, cv = 0.5 * (edges_u[i] + edges_u[i + 1]), 0.5 * (edges_v[j] + edges_v[j + 1])
            d = np.sqrt((pu_ - cu) ** 2 + (pv_ - cv) ** 2 + h_ ** 2)
            w = om / (4 * np.pi) * np.exp(-d / rayleigh_cm - d / absorption_cm)
            if acceptance is not None:
                w = w * acceptance(h_ / d)
            out += w
    vis[ok] = out
    # occlusion: field cage for membrane modules, cathode for light from the other volume
    if not module.double_sided:
        vis *= det.field_cage_transparency
        other = np.sign(P[:, 0] - det.cathode_x) != module.side_volume
        vis[other] *= det.cathode_transparency
    return vis


def light_weighted_distance(points, module):
    """Distance from each point to the window centre, cm (for light-weighted averages)."""
    return np.linalg.norm(np.atleast_2d(points) - module.center, axis=1)


def clip_segment(p0, p1, box):
    """Liang-Barsky clipping of segments p0->p1 (N,3) to the axis-aligned box
    {'x':[lo,hi],'y':..,'z':..}. Returns (q0, q1, inside) with inside False when
    the segment misses the box."""
    p0, p1 = np.atleast_2d(p0).astype(float), np.atleast_2d(p1).astype(float)
    d = p1 - p0
    t0, t1 = np.zeros(len(p0)), np.ones(len(p0))
    for k, ax in enumerate("xyz"):
        lo, hi = box[ax]
        for p, q in ((-d[:, k], p0[:, k] - lo), (d[:, k], hi - p0[:, k])):
            with np.errstate(divide="ignore", invalid="ignore"):
                r = q / p
            par = p == 0
            t0 = np.where(~par & (p < 0), np.maximum(t0, r), t0)
            t1 = np.where(~par & (p > 0), np.minimum(t1, r), t1)
            t1 = np.where(par & (q < 0), -1.0, t1)
    inside = t1 > t0
    return p0 + t0[:, None] * d, p0 + t1[:, None] * d, inside


def track_visibility(p0, p1, det, modules=None, step_cm=2.0, **kw):
    """G_i (cm) and the light-weighted mean distance <d>_i (cm) for one straight
    track p0->p1 (cm), clipped to the active volume. Light from outside the active
    volume (LAr behind the field cage, which is at zero field) is NOT included.

    <d>_i = integral of v_i d ds / integral of v_i ds: the mean source-to-module
    distance of the photons that reach module i, the quantity that sets how much
    Rayleigh scattering (and so the wavelength mix) matters for that module.
    Returns {module: (G, mean_d, d_min)} with d_min the closest approach (cm)."""
    q0, q1, ok = clip_segment(p0, p1, det.active_volume)
    names = modules or list(det.modules)
    if not ok[0]:
        return {m: (0.0, np.nan, np.nan) for m in names}
    L = np.linalg.norm(q1[0] - q0[0])
    n = max(int(np.ceil(L / step_cm)), 1)
    t = (np.arange(n) + 0.5) / n
    pts = q0[0] + t[:, None] * (q1[0] - q0[0])
    ds = L / n
    res = {}
    for m in names:
        mod = det.modules[m]
        v = point_visibility(pts, mod, det, **kw)
        d = light_weighted_distance(pts, mod)
        G = v.sum() * ds
        res[m] = (G, (v * d).sum() / v.sum() if v.sum() > 0 else np.nan, d.min())
    return res


def tracks_csv_visibility(csv_path, det=None, **kw):
    """G_i for every track of the tracks.csv written by
    analysis/EvalSelectionWithCharge/plot_tracks_PDS_coincSelection.C
    (columns start_x_cm ... end_z_cm). Returns a pandas DataFrame with one
    G_<module> and dmean_<module> column per module."""
    import pandas as pd
    det = det or load_geometry()
    df = pd.read_csv(csv_path)
    rows = []
    for _, r in df.iterrows():
        p0 = [r.start_x_cm, r.start_y_cm, r.start_z_cm]
        p1 = [r.end_x_cm, r.end_y_cm, r.end_z_cm]
        out = track_visibility(p0, p1, det, **kw)
        rows.append({**{f"G_{m}": g for m, (g, _, _) in out.items()},
                     **{f"dmean_{m}": dm for m, (_, dm, _) in out.items()},
                     **{f"dmin_{m}": dn for m, (_, _, dn) in out.items()}})
    return pd.concat([df, pd.DataFrame(rows)], axis=1)


def sample_cosmic_muons(n, det, rng, plane_margin_cm=1500.0, max_zenith_deg=85.0):
    """Straight through-going cosmic-muon lines. Directions follow the flux through
    a horizontal plane, dN/dcos(theta) ~ cos^3(theta) (cos^2 angular flux times the
    cos projection), theta the zenith angle measured from +x (up). Entry points are
    uniform on the plane x = top of the active volume, enlarged by plane_margin_cm
    on each side so inclined tracks entering through the side faces are included.
    Returns (p0, p1, cos_theta) with p0 above and p1 below the detector."""
    box = det.active_volume
    cmin = np.cos(np.radians(max_zenith_deg))
    u = rng.random(n)
    c = (cmin ** 4 + u * (1 - cmin ** 4)) ** 0.25           # inverse CDF of cos^3
    phi = rng.random(n) * 2 * np.pi
    s = np.sqrt(1 - c * c)
    direction = np.stack([-c, s * np.cos(phi), s * np.sin(phi)], axis=1)   # going down
    y = rng.uniform(box["y"][0] - plane_margin_cm, box["y"][1] + plane_margin_cm, n)
    z = rng.uniform(box["z"][0] - plane_margin_cm, box["z"][1] + plane_margin_cm, n)
    x_top = box["x"][1]
    p_plane = np.stack([np.full(n, x_top), y, z], axis=1)
    big = 4000.0
    return p_plane - big * direction, p_plane + big * direction, c
