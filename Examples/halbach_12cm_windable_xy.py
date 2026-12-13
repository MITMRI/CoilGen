"""Windable X and Y gradient coils for the 12 cm Halbach set (dBx/dx and dBx/dy, x = B0, z = bore), one layer of
14 AWG heavy build each, with the rules of the windable Z (Examples/halbach_12cm_windable_z.py, whose wire, groove,
stacking, depth and check code this reuses):

  * every bend of the wire centreline has a radius of at least BEND_R (0.3 in is the tightest that can be wound);
  * grooves twice the wire, 1 mm of plastic between them (PITCH between neighbouring wire centres);
  * the wire never passes under wire that is already wound; where two wires stack, the one wound first is in a slot.

Current pattern: Bx = G u (u = x or y) on the 120 mm sphere. Y (Bx = G y, potential G x y) is pure m = 2:
psi = f2(z) cos 2(phi - 45 deg). X (Bx = G x) can use any mix of x^2 - y^2 and x^2 - z^2; the least-power one has
an m = 0 part: psi = f0(z) + f2(z) cos 2 phi. f0 and f2 are even cosine series on |z| <= Z_EXT, solved by least squares
on the sphere with a power weight. Either way there are four lobes around the former, alternately clockwise and
anticlockwise, each centred at z = 0 and running the whole length.

Layout (unrolled: s = a phi to the right, z up, seen from outside):
  * each lobe is a spiral of its contours (rounded to BEND_R, at least PITCH apart), wound from its centre out;
  * a bus runs round the former at the +z end, at z = Z_BUS, in the direction +s (anticlockwise seen from +z). The
    wire starts at T1 on the bus, and for each lobe in turn (A, B, C, D in the +s direction; A and C anticlockwise,
    B and D clockwise) leaves the bus along a
    straight lead to the lobe's innermost turn (in a slot under the lobe's turns, laid before them), winds the lobe
    from the centre out with every lane change along the lead (their radial current cancels the lead's), and steps
    out of the outer turn back onto the bus. Clockwise lobes leave a turn after the lead crossing (their top runs
    +s, like the bus); anticlockwise lobes leave on their right side just before it (their right side runs up into
    the bus). After D the wire ends at T2 on the bus, PITCH short of T1.
  * Nothing is stacked on the bus, so it is one wire everywhere; the coil as a whole makes one net turn round the
    former along the bus (included in every field number below).

Run with mri_cad's .venv (numpy, scipy, shapely, contourpy, matplotlib):

    python Examples/halbach_12cm_windable_xy.py            # both coils
    python Examples/halbach_12cm_windable_xy.py --coil Y   # one
    python Examples/halbach_12cm_windable_xy.py --sweep    # power-weight sweep, no outputs

Outputs (designs/12cm/): wire_paths/{X,Y}_wire_path.csv, windable_{x,y}_summary.txt, figures/{X,Y}_windable_unrolled.png.
"""
import argparse
import math
import sys
from pathlib import Path

import contourpy
import numpy as np
import shapely
from shapely.geometry import LineString, Polygon

sys.path.insert(0, str(Path(__file__).resolve().parent))
import halbach_12cm_windable_z as zc  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "designs" / "12cm"

WIRE_D, WIRE_BARE, PITCH, BEND_R, GROOVE_W = zc.WIRE_D, zc.WIRE_BARE, zc.PITCH, zc.BEND_R, zc.GROOVE_W
MU0 = zc.MU0

# per coil: former outer radius, half length; bus centre z (former end minus 2.5); stream function extent
COILS = {
    "Y": dict(axis="y", RO=75.0, HALF=162.0, phi0=math.pi / 4, LAM=0.1),
    "X": dict(axis="x", RO=80.0, HALF=159.0, phi0=0.0, LAM=0.03),   # 0.03: 2.1 % at 120 mm (0.1: 3.4 %), 2 % less efficient
}
BUS_END = 2.5                 # bus centre this far inside the former's +z end
N_BASIS = 16
Z_CLIP = 60.0                 # turns kept (k + 1) PITCH from the gaps between lobes from |z| = Z_CLIP out
LINK_R = 10.0                 # radius of the branches off the bus and of the exits onto it
EXIT_SHIFT_CW = 12.0          # clockwise lobes: exit lane change this far past the previous one (as the Z)
EXIT_BACK_CCW = 65.0          # anticlockwise lobes: exit lane change this far before the previous one (a turn later),
                              # more than its length, so it ends before the lane change onto the outer turn begins
JOIN_LEN = 3.0
EXIT_MARGIN = 6.0             # anticlockwise lobes: the outer turn ends this far short of where its lane change began
EXIT_S = 24.0                 # ... and the S bend out into the gap is this long
BRIDGE_R = 25.0               # a contour level that splits into islands is replaced by one turn round them all
STAR_R = 30.0                 # turns are closed with this radius (fills the necks of the dumbbell-shaped inner turns),
                              # so every turn is star-shaped about the lobe's centre (the spiral is built in polar form)


def setup(coil):
    c = COILS[coil]
    zc.RO = c["RO"]
    zc.A = c["RO"] - zc.DEPTH
    g = dict(c)
    g["A"] = zc.A
    g["Z_BUS"] = c["HALF"] - BUS_END
    g["Z_EXT"] = g["Z_BUS"] - 0.5 * PITCH
    return g


# ---------------------------------------------------------------- stream function
def basis(z, n, zext):
    k = (2 * np.arange(1, n + 1) - 1) * math.pi / (2 * zext)
    return np.cos(np.outer(z, k)), -np.sin(np.outer(z, k)) * k


def field_matrix(pts, g, nphi=180, nz=400):
    """Bx (T per unit coefficient) at pts from psi = f0(z) + f2(z) cos 2(phi - phi0). K_phi = -dpsi/dz,
    K_z = (1/a) dpsi/dphi [A/mm]."""
    a, zext, n, phi0 = g["A"], g["Z_EXT"], N_BASIS, g["phi0"]
    phi = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi
    z = -zext + (np.arange(nz) + 0.5) * 2 * zext / nz
    dA = a * (2 * math.pi / nphi) * (2 * zext / nz)
    F, Fp = basis(z, n, zext)
    cp, sp = np.cos(phi), np.sin(phi)
    src = np.stack(np.broadcast_arrays(a * cp[:, None], a * sp[:, None], z[None, :]), axis=-1)
    cols = []
    for gg, gp in ((np.ones(nphi), np.zeros(nphi)), (np.cos(2 * (phi - phi0)), -2 * np.sin(2 * (phi - phi0)))):
        M1, M2 = np.zeros((len(pts), nz)), np.zeros((len(pts), nz))
        for i, p in enumerate(pts):
            R = p - src
            r3 = np.linalg.norm(R, axis=-1) ** 3
            # Bx = (K_y R_z - K_z R_y) / r^3, K_y = K_phi cos(phi)
            M1[i] = np.sum((-gg * cp)[:, None] * R[..., 2] / r3, axis=0)          # times f'
            M2[i] = np.sum((-(gp / a))[:, None] * R[..., 1] / r3, axis=0)       # times f
        cols.append(MU0 / (4 * math.pi) * dA * 1e3 * (M1 @ Fp + M2 @ F))
    return np.hstack(cols)


def power_matrix(g):
    a, zext, n = g["A"], g["Z_EXT"], N_BASIS
    z = np.linspace(-zext, zext, 4001)
    F, Fp = basis(z, n, zext)
    w = np.full(len(z), z[1] - z[0])
    w[[0, -1]] *= 0.5
    P0 = 2 * math.pi * a * (Fp * w[:, None]).T @ Fp
    P2 = math.pi * a * ((Fp * w[:, None]).T @ Fp + 4 * (F * w[:, None]).T @ F / a ** 2)
    Zr = np.zeros_like(P0)
    return np.block([[P0, Zr], [Zr, P2]])


def solve_sf(g, lam):
    pts = zc.sphere_surface(zc.SPHERE_D, 1000, 1)
    M, P = field_matrix(pts, g), power_matrix(g)
    t = pts[:, 0 if g["axis"] == "x" else 1] * 1e-3
    s = np.trace(M.T @ M) / np.trace(P)
    b = np.linalg.solve(M.T @ M + lam * s * P, M.T @ t)
    zz = np.linspace(-g["Z_EXT"], g["Z_EXT"], 201)
    F, _ = basis(zz, N_BASIS, g["Z_EXT"])
    if np.sum(F @ b[N_BASIS:]) < 0:       # the lobe at phi0 positive (clockwise)
        b = -b
    return b


def psi_grid(g, b, s, z):
    F, Fp = basis(z, N_BASIS, g["Z_EXT"])
    f0, f0p, f2, f2p = F @ b[:N_BASIS], Fp @ b[:N_BASIS], F @ b[N_BASIS:], Fp @ b[N_BASIS:]
    ph = s[None, :] / g["A"] - g["phi0"]
    psi = f0[:, None] + f2[:, None] * np.cos(2 * ph)
    kp = -(f0p[:, None] + f2p[:, None] * np.cos(2 * ph))
    kz = -2 * f2[:, None] * np.sin(2 * ph) / g["A"]
    return psi, np.hypot(kp, kz)


# ---------------------------------------------------------------- lobes
def to_poly(lines):
    polys = [Polygon(ln).buffer(0) for ln in lines if len(ln) > 3]
    polys = [p for p in polys if p.area > 1.0]
    if not polys:
        return None
    u = shapely.unary_union(polys)
    if u.geom_type != "Polygon":       # islands: one turn round them all
        u = u.buffer(BRIDGE_R, quad_segs=64).buffer(-BRIDGE_R, quad_segs=64)
        if u.geom_type != "Polygon":
            u = max(u.geoms, key=lambda p: p.area)
    return Polygon(u.exterior)


def round_poly(P):
    P = P.buffer(BEND_R, quad_segs=64).buffer(-BEND_R, quad_segs=64)       # closing: concave corners
    P = P.buffer(-BEND_R, quad_segs=64).buffer(BEND_R, quad_segs=64)       # opening: convex corners
    if P.is_empty:
        return None
    if P.geom_type != "Polygon":
        P = max(P.geoms, key=lambda p: p.area)
    return P if P.area > 1.0 else None


def lobe_rings(g, b):
    """The turns of the two kinds of lobe, outermost first, as polygons in a window centred on the lobe (s = 0
    at its centre): 'P' (psi > 0, clockwise, centred at phi0) and 'N' (psi < 0, anticlockwise, phi0 + 90 deg). Each
    turn k is kept (k + 1) PITCH inside the bus clearance at both ends and, from |z| = Z_CLIP out, inside the gaps
    between lobes (psi = 0), and PITCH inside the turn outside it."""
    a = g["A"]
    s = np.linspace(-math.pi * a, math.pi * a, 2001)
    z = np.linspace(-g["Z_EXT"], g["Z_EXT"], 1201)
    psi, kk = psi_grid(g, b, s, z)
    kmax = kk.max()
    dpsi = kmax * PITCH
    gen = contourpy.contour_generator(s, z, psi)
    gaps = [ln for ln in gen.lines(0.0) if len(ln) > 10]
    gap_lines = shapely.MultiLineString([ln for ln in gaps])
    clip_band = shapely.box(-1e4, -Z_CLIP, 1e4, Z_CLIP)
    out = {}
    for kind, sign, sc in (("P", 1.0, a * g["phi0"]), ("N", -1.0, a * (g["phi0"] + math.pi / 2))):
        sc = (sc + math.pi * a) % (2 * math.pi * a) - math.pi * a
        n = int(math.floor(sign * psi.max() / dpsi + 0.5)) if sign > 0 else int(math.floor(-psi.min() / dpsi + 0.5))
        win = shapely.box(sc - math.pi * a / 2, -1e4, sc + math.pi * a / 2, 1e4)
        rings, prev = [], None
        for j in range(1, n + 1):
            lines = [ln for ln in gen.lines(sign * (j - 0.5) * dpsi)]
            lines = [ln for ln in lines if win.contains(shapely.Point(ln.mean(axis=0)))]
            P = to_poly(lines)
            if P is None:
                break
            P = P.buffer(STAR_R, quad_segs=64).buffer(-STAR_R, quad_segs=64)
            k = len(rings)
            lim_z = g["Z_BUS"] - (k + 1) * PITCH
            P = P.intersection(shapely.box(-1e4, -lim_z, 1e4, lim_z))
            band = gap_lines.buffer((k + 1) * PITCH, quad_segs=32).difference(clip_band)
            P = P.difference(band).difference(gap_lines.buffer((k + 0.5) * PITCH, quad_segs=32))
            if prev is not None:
                P = P.intersection(prev.buffer(-PITCH, quad_segs=64))
            P = round_poly(P) if not P.is_empty else None
            if P is None:
                break
            if not star_shaped(np.asarray(P.exterior.coords)[:-1], np.array([sc, 0.0])):
                # still not star-shaped (a dumbbell whose neck is wider than STAR_R): its convex hull, kept PITCH
                # inside the turn outside it
                H = P.convex_hull
                if prev is not None:
                    H = H.intersection(prev.buffer(-PITCH, quad_segs=64))
                P = round_poly(H)
                if P is None or not star_shaped(np.asarray(P.exterior.coords)[:-1], np.array([sc, 0.0])):
                    break
            rings.append(P)
            prev = P
        rings = [zc.resample_closed(np.asarray(P.exterior.coords)[:-1] - [sc, 0], 0.5) for P in rings]
        c = np.array(Polygon(rings[-1]).centroid.coords[0])
        for k, r in enumerate(rings):
            if not star_shaped(r, c):
                raise ValueError(f"lobe {kind}: turn {k} (from outside) is not star-shaped about the centre")
        out[kind] = (sc, rings)
    return out, dpsi, gap_lines


def star_shaped(ring, c):
    """Every ray from c crosses the ring once: the polar angle about c only ever turns one way along it."""
    d = ring - c
    ang = np.unwrap(np.arctan2(d[:, 1], d[:, 0]))
    da = np.diff(np.concatenate([ang, [ang[0] + 2 * math.pi * np.sign(ang[-1] - ang[0])]]))
    return bool(np.all(da > -1e-9) or np.all(da < 1e-9))


# ---------------------------------------------------------------- wire
def left(h):
    return np.array([-h[1], h[0]])


def ccw_exit(lb, inf):
    """An anticlockwise lobe (its top runs -s, against the bus): the spiral up to the end of the lane change onto
    the outer turn, then the outer turn round until just before that lane change began (on the lobe's right side,
    running up), then out by PITCH into the gap with an S bend and straight on up the gap, ready to turn onto the
    bus. Polar lane changes are long on these narrow lobes, so this is measured along the turns."""
    sp = lb.spiral(inf["th_q"], inf["alphas"], None, exit_jog=True)
    outer = lb.rings[-1]
    d_out = np.min(np.linalg.norm(sp[:, None, :] - outer[None, ::2, :], axis=2), axis=1)
    # going back from the end: on the outer turn, then the lane change, then the turn inside it
    i = len(sp) - 1
    while i > 0 and d_out[i] < 0.05:
        i -= 1
    while i > 0 and d_out[i] < PITCH - 0.05:
        i -= 1
    js = int(np.argmin(np.linalg.norm(outer - sp[i], axis=1)))
    je = int(np.argmin(np.linalg.norm(outer - sp[-1], axis=1)))
    n = len(outer)
    stop = (js - int(EXIT_MARGIN / 0.5)) % n
    # leave where the turn runs up the lobe's right side (on small lobes the lane change is on the top)
    tang = np.roll(outer, -2, axis=0) - np.roll(outer, 2, axis=0)
    tang /= np.linalg.norm(tang, axis=1)[:, None]
    for _ in range(n):
        if tang[stop, 1] > 0.95 and outer[stop, 1] < inf["H"][1] - 2 * LINK_R - EXIT_S:
            break
        stop = (stop - 1) % n
    k = (stop - je) % n
    lap = outer[(je + 1 + np.arange(k)) % n]
    path = np.vstack([sp, lap])
    p = path[-1]
    h = (path[-1] - path[-3]) / np.linalg.norm(path[-1] - path[-3])
    # S bend out into the gap (to the right of the heading, away from the lobe), then up to below the bus
    out_n = np.array([h[1], -h[0]])
    q = p + PITCH * out_n + EXIT_S * h
    sb = zc.dubins(p, h, q, h, LINK_R)
    top = q + h * max(0.0, (inf["H"][1] - LINK_R - 4.0 - q[1]) / max(h[1], 0.2))
    return np.vstack([path, sb[1:], zc.line(q, top)[1:]])


def build_wire(g, lr):
    """The whole wire in the unrolled plane (s, z), lobes A, B, C, D in the +s direction from
    the gap between D and A, where both terminals are; s runs from that gap over one circumference. A and C are
    anticlockwise (psi < 0), B and D clockwise."""
    a = g["A"]
    C = 2 * math.pi * a
    zb = g["Z_BUS"]
    scP, ringsP = lr["P"]
    scN, ringsN = lr["N"]
    # winding order A (ccw, an N lobe), B (cw), C (ccw), D (cw) in the +s direction: the anticlockwise lobes leave
    # on their right side, which would be past T2 for the last lobe
    sA = scP
    centres = [sA + C / 4, sA + C / 2, sA + 3 * C / 4, sA + C]
    kinds = ["N", "P", "N", "P"]
    names = ["A", "B", "C", "D"]
    lobes = []
    for nm, sc, kd in zip(names, centres, kinds):
        rings = ringsP if kd == "P" else ringsN
        lobes.append(zc.Lobe(nm, [r + [sc, 0] for r in rings], cw=(kd == "P")))
    # the gap between D and A: where psi = 0 is, at the top, half way between the outer turns
    rA, rD = lobes[0].rings[-1], lobes[3].rings[-1] - [C, 0]   # first lobe and the last one, a turn back
    top = lambda r: r[r[:, 1] > zb - 40]
    s_T = 0.5 * (top(rA)[:, 0].min() + top(rD)[:, 0].max())
    h_bus = np.array([1.0, 0.0])

    def branch_point(base, d, r=LINK_R):
        sig = 1.0 if h_bus[0] * d[1] - h_bus[1] * d[0] > 0 else -1.0
        t = r * sig * (left(h_bus)[1] - left(d)[1]) / d[1]
        c = base + t * d + r * sig * left(d)
        return c[0], c, sig, base + t * d

    def lead(lb, s_at):
        """The lead into lobe lb, its line chosen so the branch leaves the bus at s = s_at."""
        sb = s_at
        for _ in range(40):
            H = np.array([sb, zb])
            th_q, Q, alphas = lb.entry(H)
            d = (Q - H) / np.linalg.norm(Q - H)
            s_s, c, sig, q = branch_point(H, d)
            if abs(s_s - s_at) < 0.01:
                break
            sb += s_at - s_s
        return dict(H=H, th_q=th_q, Q=Q, alphas=alphas, d=d, s_s=s_s, c=c, sig=sig, q=q)

    def branch(inf, r=LINK_R):
        c, sig, q = inf["c"], inf["sig"], inf["q"]
        p_s = np.array([inf["s_s"], zb])
        a0 = math.atan2(p_s[1] - c[1], p_s[0] - c[0])
        a1 = math.atan2(q[1] - c[1], q[0] - c[0])
        sweep = ((a1 - a0) * sig) % (2 * math.pi)
        ang = a0 + sig * np.linspace(0, sweep, max(int(r * sweep / 0.25), 2))
        arc = c + r * np.stack([np.cos(ang), np.sin(ang)], axis=1)
        return np.vstack([arc, zc.line(q, inf["Q"])])

    def lead_s(lb):
        """Where the lead leaves the bus: cw lobes from above their top-left corner, ccw from above the top-right
        (the lead then meets the innermost turn in the current's sense)."""
        r = lb.rings[-1]
        t = r[r[:, 1] > zb - 60]
        return (t[:, 0].min() + 0.25 * (t[:, 0].max() - t[:, 0].min())) if lb.cw else \
            (t[:, 0].max() - 0.05 * (t[:, 0].max() - t[:, 0].min()))

    parts = []
    p_cur = np.array([s_T + PITCH / 2, zb])          # T1
    info = {}
    for i, lb in enumerate(lobes):
        inf = info[lb.name] = lead(lb, lead_s(lb))
        if inf["s_s"] < p_cur[0] + 1.0:
            raise ValueError(f"lead into {lb.name} leaves the bus at s {inf['s_s']:.1f}, before the wire gets there "
                             f"({p_cur[0]:.1f})")
        parts.append((zc.line(p_cur, np.array([inf["s_s"], zb])), 1, "T1" if i == 0 else "bus"))
        parts.append((branch(inf), 1, f"lead {lb.name}"))
        if lb.cw:
            sp = lb.spiral_out(inf["th_q"], inf["alphas"], EXIT_SHIFT_CW)
        else:
            sp = ccw_exit(lb, inf)
        p, h = sp[-1], (sp[-1] - sp[-3]) / np.linalg.norm(sp[-1] - sp[-3])
        off = min(abs(zb - p[1]), LINK_R)
        ahead = max(JOIN_LEN, 2 * math.sqrt(max(off * (2 * LINK_R - off), 0)) + 2.0)
        if h[0] < 0.3:      # heading up (ccw right side): one arc onto the bus needs about LINK_R
            ahead = max(ahead, LINK_R + 2.0)
        tgt = np.array([p[0] + ahead, zb])
        # cw lobes step onto the bus heading +s already; ccw lobes leave their right side heading up: turn right
        j = zc.dubins(p, h, tgt, h_bus, LINK_R, first=(1, -1) if lb.cw else (-1,))
        parts += [(sp, 0, lb.name), (j, 1, f"{lb.name} exit")]
        p_cur = tgt
    end = np.array([s_T + C - PITCH / 2, zb])          # T2
    if end[0] < p_cur[0] + 1.0:
        raise ValueError("D's exit joins the bus past T2")
    parts.append((zc.line(p_cur, end), 1, "T2"))
    pts, kind, part, pnames = [], [], [], []
    for i, (p, k, name) in enumerate(parts):
        q = zc.resample_open(p, 0.5)
        if pts:
            gap = np.linalg.norm(q[0] - pts[-1][-1])
            if gap > 0.05:
                raise ValueError(f"gap before {name}: {gap:.2f} mm")
            q = q[1:]
        pts.append(q)
        kind.append(np.full(len(q), k))
        part.append(np.full(len(q), i))
        pnames.append(name)
    return np.vstack(pts), np.concatenate(kind), np.concatenate(part), lobes, pnames, s_T


# ---------------------------------------------------------------- depth
def depth_profile(uv, kind):
    """As the Z's depth_profile (earlier wire in a slot, later wire over it), but a slot (or a lift) that stops and
    starts again within two ramp lengths is kept down (up) all the way, so a lead under a row of turns does not bob
    up between them."""
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(uv, axis=0), axis=1))])
    period = 2 * math.pi * zc.A
    under = np.zeros(len(uv), bool)
    over = np.zeros(len(uv), bool)
    sep = 2 * math.pi * BEND_R
    for i0 in range(0, len(uv), 1500):
        q = uv[i0:i0 + 1500, None, :] - uv[None, :, :]
        q[..., 0] = (q[..., 0] + period / 2) % period - period / 2
        close = (np.hypot(q[..., 0], q[..., 1]) < zc.STACK_D) & (np.abs(s[i0:i0 + 1500, None] - s[None, :]) > sep)
        later = s[None, :] > s[i0:i0 + 1500, None]
        under[i0:i0 + 1500] |= np.any(close & later, axis=1)
        over[i0:i0 + 1500] |= np.any(close & ~later, axis=1)

    def fill(mask, other):
        idx = np.nonzero(mask)[0]
        for a_, b_ in zip(idx[:-1], idx[1:]):
            if b_ > a_ + 1 and s[b_] - s[a_] < 2 * zc.RAMP and not other[a_ + 1:b_].any():
                mask[a_ + 1:b_] = True
        return mask

    under = fill(under, over)
    over = fill(over, under)

    def ramped(mask):
        out = np.zeros(len(uv))
        if not mask.any():
            return out
        sm = s[mask]
        idx = np.searchsorted(sm, s)
        d = np.full(len(s), np.inf)
        ok = idx < len(sm)
        d[ok] = np.abs(sm[idx[ok]] - s[ok])
        ok = idx > 0
        d[ok] = np.minimum(d[ok], np.abs(s[ok] - sm[idx[ok] - 1]))
        x = np.clip(d / zc.RAMP, 0, 1)
        return 0.5 * (1 + np.cos(math.pi * x))

    D, LD, LIFT = zc.DEPTH, zc.LEAD_DEPTH, zc.LIFT
    dive, lift = ramped(under), ramped(over)
    depth = D + dive * (LD - D) - lift * LIFT
    hi = D - LIFT
    depth[under & ~over] = LD
    depth[over & ~under] = hi
    ev = np.nonzero(under | over)[0]
    if len(ev):
        typ = np.where(under[ev] & over[ev], 0, np.where(under[ev], 1, -1))
        k = np.searchsorted(ev, np.arange(len(uv)))
        mid = (k > 0) & (k < len(ev)) & ~(under | over)
        i = np.nonzero(mid)[0]
        pv, nx = ev[k[i] - 1], ev[k[i]]
        tp, tn = typ[k[i] - 1], typ[k[i]]
        gap = s[nx] - s[pv]
        ok = (tp * tn == -1) & (gap < 2 * zc.RAMP)
        i, pv, gap, tp = i[ok], pv[ok], gap[ok], tp[ok]
        x = (s[i] - s[pv]) / gap
        x = np.where(tp == 1, x, 1 - x)
        depth[i] = hi + (LD - hi) * 0.5 * (1 + np.cos(math.pi * x))
    return depth, np.clip(D - depth, 0, None), under, over


# ---------------------------------------------------------------- field
def evaluate_field(xyz, axis):
    """Efficiency (T/m per A, fit of Bx over a 40 mm ball to 1, x, y, z), the other two gradients of Bx as a share
    of it, and nonlinearity max|Bx - c - G u| / (G R) on spheres (max on the surface: Bx is harmonic)."""
    rng = np.random.default_rng(3)
    v = rng.normal(size=(600, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    ball = v * 20.0 * rng.uniform(0, 1, (600, 1)) ** (1 / 3)
    bx = zc.biot_savart(xyz, ball)[:, 0]
    M = np.column_stack([np.ones(len(ball)), ball * 1e-3])
    coef = np.linalg.lstsq(M, bx, rcond=None)[0]
    iu = 1 if axis == "x" else 2
    g = coef[iu]
    other = {ax: coef[k] / g for ax, k in (("x", 1), ("y", 2), ("z", 3)) if k != iu}
    lin = {}
    for d in (60, 80, 100, 110, 120):
        pts = zc.sphere_surface(d, 1500, 7)
        b = zc.biot_savart(xyz, pts)[:, 0]
        lin[d] = np.max(np.abs(b - coef[0] - g * pts[:, iu - 1] * 1e-3)) / abs(g * d / 2 * 1e-3) * 100
    return g, lin, other, coef[0]


# ---------------------------------------------------------------- one design
def design(coil, lam=None, full=False):
    g = setup(coil)
    lam = g["LAM"] if lam is None else lam
    b = solve_sf(g, lam)
    lr, dpsi, gaps = lobe_rings(g, b)
    uv, kind, part, lobes, names, s_T = build_wire(g, lr)
    depth, lifted, under, over = depth_profile(uv, kind)
    xyz = zc.to_xyz(uv, depth)
    gr, lin, other, b0 = evaluate_field(xyz, g["axis"])
    sign = 1
    if gr < 0:
        gr, sign = -gr, -1
    R, s = zc.bend_radius(xyz)
    ln = zc.wire_length(xyz)
    res = dict(coil=coil, g_=g, lam=lam, turns=(len(lr["P"][1]), len(lr["N"][1])), dpsi=dpsi, g=gr * 1e3, sign=sign,
               lin=lin, other=other, b0=b0, length=ln / 1e3, r20=zc.resistance(ln), r80=zc.resistance(ln, 80.0),
               rmin=float(np.min(R)), uv=uv, kind=kind, part=part, names=names, depth=depth, lifted=lifted,
               under=under, over=over, xyz=xyz, s=s, bendR=R, lobes=lobes, s_T=s_T, triple=int(np.sum(under & over)))
    res["per_sqrtW"] = res["g"] / math.sqrt(res["r20"])
    if full:
        res["L"] = zc.inductance(xyz)
        mp, m3, bo, worst, mg = zc.spacing_check(uv, xyz, kind, under, s, over)
        res.update(min_plane=mp, min_3d=m3, bad_order=bo, worst=worst, merged=mg)
    return res


def fmt_lin(lin):
    return "  ".join(f"{lin[d]:5.2f}" for d in (60, 80, 100, 110, 120))


# ---------------------------------------------------------------- outputs
def write_csv(r, path):
    xyz, depth, lifted, under = r["xyz"], r["depth"], r["lifted"], r["under"]
    rr = np.hypot(xyz[:, 0], xyz[:, 1])
    th = np.degrees(np.arctan2(xyz[:, 1], xyz[:, 0])) % 360
    with open(path, "w") as f:
        f.write("x_mm,y_mm,z_mm,r_mm,theta_deg,centre_depth_mm,crossing,lifted_mm\n")
        for i in range(len(xyz)):
            f.write(f"{xyz[i,0]:.15g},{xyz[i,1]:.15g},{xyz[i,2]:.15g},{rr[i]:.15g},{th[i]:.15g},"
                    f"{depth[i]:.15g},{int(under[i])},{lifted[i]:.15g}\n")


def plot(r, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    uv, kind, under = r["uv"], r["kind"], r["under"]
    g = r["g_"]
    a = g["A"]
    fig, ax = plt.subplots(1, 2, figsize=(20, 11), gridspec_kw=dict(width_ratios=[1.3, 1]))
    segs = np.stack([uv[:-1, ::-1], uv[1:, ::-1]], axis=1)
    col = np.where(under[:-1], "k", np.where(kind[:-1] == 1, "tab:blue", "tab:red"))
    a0 = ax[0]
    a0.add_collection(LineCollection(segs, colors=col, linewidths=0.8))
    a0.plot(uv[[0, -1], 1], uv[[0, -1], 0], "o", ms=8, mfc="gold", mec="k")
    for nm, lb in zip("ABCD", r["lobes"]):
        a0.text(0, lb.c[0], nm + (" cw" if lb.cw else " ccw"), ha="center", va="center", fontsize=14,
                fontweight="bold", color="0.4")
    a0.set_xlim(-g["HALF"] - 3, g["HALF"] + 3)
    a0.set_ylim(r["s_T"] - 5, r["s_T"] + 2 * math.pi * a + 5)
    a0.set_aspect("equal")
    a0.set_xlabel("z along bore [mm]")
    a0.set_ylabel(f"arc around former at r = {a:.2f} [mm] (theta = arc / r, from +x = B0)")
    a0.grid(alpha=0.3)
    a0.set_title(f"Windable {r['coil']}, unrolled: {r['turns'][0]} / {r['turns'][1]} turns per cw / ccw lobe, "
                 f"{r['length']:.1f} m 14 AWG\nred turns, blue leads and bus, black: in a slot under later wire, "
                 "gold: terminals; seen from outside, +z end (bus) on the right")
    # zoom: the bus over lobes A and B, wire and groove at true width
    a2 = ax[1]
    lbA, lbB = r["lobes"][0], r["lobes"][1]
    cz, cs = g["Z_BUS"] - 40, 0.5 * (lbA.c[0] + lbB.c[0])
    hw_z, hw_s = 50, 75
    m = (np.abs(uv[:, 1] - cz) < hw_z) & (np.abs(uv[:, 0] - cs) < hw_s)
    mm = m[:-1] & m[1:]
    a2.add_collection(LineCollection(segs[mm], colors="0.85", linewidths=GROOVE_W * 1.6))
    a2.add_collection(LineCollection(segs[mm], colors=col[mm], linewidths=WIRE_D * 1.6))
    a2.set_xlim(cz - hw_z, cz + hw_z)
    a2.set_ylim(cs - hw_s, cs + hw_s)
    a2.set_aspect("equal")
    a2.grid(alpha=0.3)
    a2.set_title(f"+z end between A and B: the bus, leads and exits\nwire {WIRE_D} in a {GROOVE_W:.2f} groove "
                 "(grey), widths approximate; black: in a slot under later wire")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def summary_text(r):
    g = r["g_"]
    oth = ", ".join(f"dBx/d{k} {v * 100:+.2f} %" for k, v in r["other"].items())
    lines = [
        f"Windable {r['coil']} gradient coil (Examples/halbach_12cm_windable_xy.py), Bx = G {g['axis']}; replaces the "
        "CoilGen contour layout",
        "Magnet frame: x = B0, z = bore. mm, copper at 20 C unless noted.",
        "",
        f"former: inner radius {g['RO'] - 4:g}, outer radius {g['RO']:g}, length {2 * g['HALF']:g}",
        f"wire: 14 AWG heavy build, {WIRE_D} over the enamel, {WIRE_BARE} bare; centre radius {g['A']:.2f} (flush)",
        f"grooves {GROOVE_W:.2f} wide (2 x wire), {zc.WALL:.1f} plastic between them: wire centres >= {PITCH:.2f} apart",
        f"bend radius of the centreline >= {BEND_R:.1f} on the surface; smallest 3D bend radius over 4 mm of wire "
        f"{r['rmin']:.1f} (0.3 in = 7.62)",
        ("stream function psi = f0(z) + f2(z) cos 2 phi" if g["axis"] == "x" else
         "stream function psi = f2(z) cos 2(phi - 45 deg)") +
        f", cosine series of {N_BASIS} terms on |z| <= {g['Z_EXT']:.1f}, power weight {r['lam']:.2g}",
        f"turns: {r['turns'][0]} per clockwise lobe (B, D), {r['turns'][1]} per anticlockwise lobe (A, C), each a "
        "spiral wound from its centre out",
        f"bus at the +z end, z = {g['Z_BUS']:.1f}, running +theta (anticlockwise seen from +z): T1 -> A -> B -> C -> D "
        "-> T2, each lobe off and back onto it",
        f"wire extent along z: {r['xyz'][:,2].min():.1f} to {r['xyz'][:,2].max():.1f}",
        f"terminals (on the bus): start ({r['xyz'][0,0]:.1f}, {r['xyz'][0,1]:.1f}, {r['xyz'][0,2]:.1f}), "
        f"end ({r['xyz'][-1,0]:.1f}, {r['xyz'][-1,1]:.1f}, {r['xyz'][-1,2]:.1f}), "
        f"{np.linalg.norm(r['xyz'][0]-r['xyz'][-1]):.1f} apart, at theta "
        f"{math.degrees(math.atan2(r['xyz'][0,1], r['xyz'][0,0])) % 360:.1f}",
        f"stacking: where two wires come within {zc.STACK_D:g} of each other, the one wound first lies in a slot",
        f"  (centre {zc.LEAD_DEPTH} below the surface, slot {zc.SLOT_DEPTH:.2f} deep) and the later one goes over it "
        f"{zc.LIFT} proud; depth changes ramp over {zc.RAMP:g} mm",
        f"  (the leads under their lobes' turns; a slot that stops and starts within {2 * zc.RAMP:g} mm is kept down "
        f"between); points both under and over (three high): {r['triple']}",
        f"wire length {r['length']:.2f} m (+ leads to the amplifier)",
        f"efficiency {r['g']:.3f} mT/m/A, {r['per_sqrtW']:.2f} mT/m per sqrt(W); other gradients of Bx: {oth}",
        f"R {r['r20']:.3f} ohm at 20 C, {r['r80']:.3f} ohm at 80 C, L {r.get('L', float('nan'))*1e6:.0f} uH",
        f"closest approach of wire parts side by side: {r.get('min_plane', float('nan')):.2f} centre to centre "
        f"(>= {zc.STACK_D:g}); {r.get('merged', float('nan')):.0f} mm of wire is closer than a groove width to a "
        "neighbour (shares a widened groove)",
        f"wire on wire in 3D {r.get('min_3d', float('nan')):.2f} (>= {WIRE_D} wanted)",
        f"crossings in the wrong order (wire under wire already wound): {r.get('bad_order', -1)}",
        f"max nonlinearity max|Bx - c - G {g['axis']}| / (G R) on spheres of diameter 60 80 100 110 120 mm, %:",
        f"  {fmt_lin(r['lin'])}",
    ]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--coil", choices=["X", "Y"], action="append")
    ap.add_argument("--sweep", action="store_true")
    ap.add_argument("--lam", type=float)
    ap.add_argument("--no-write", action="store_true")
    args = ap.parse_args()
    coils = args.coil or ["Y", "X"]
    if args.sweep:
        for c in coils:
            for lam in (0.03, 0.1, 0.3, 1.0):
                try:
                    r = design(c, lam)
                except Exception as e:  # noqa
                    print(c, lam, "failed:", e)
                    continue
                print(f"{c} lam {lam:5.2f}  turns {r['turns']}  {r['g']:.3f} mT/m/A  {r['length']:.2f} m  "
                      f"R {r['r20']:.3f}  {r['per_sqrtW']:.2f} /sqrtW  bend {r['rmin']:.1f}  triple {r['triple']}  "
                      f"| {fmt_lin(r['lin'])}")
                sys.stdout.flush()
        return
    for c in coils:
        r = design(c, args.lam, full=True)
        txt = summary_text(r)
        print(txt + "\n")
        if not args.no_write:
            write_csv(r, OUT / "wire_paths" / f"{c}_wire_path.csv")
            (OUT / f"windable_{c.lower()}_summary.txt").write_text(txt + "\n")
            plot(r, OUT / "figures" / f"{c}_windable_unrolled.png")
        else:
            plot(r, Path("/private/tmp/claude-501/s/095529776917/scratchpad") / f"{c}_windable_unrolled.png")


if __name__ == "__main__":
    main()
