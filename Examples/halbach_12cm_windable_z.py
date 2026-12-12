"""Windable Z gradient coil for the 12 cm Halbach set (dBx/dz, x = B0, z = bore), one layer of 14 AWG heavy build.

Replaces the CoilGen contour layout of designs/12cm/wire_paths/Z_wire_path.csv with one that can be wound by hand:

  * every bend of the wire centreline has a radius of at least BEND_R (0.3 in is the tightest that can be wound);
  * grooves are GROOVE_W wide (twice the wire, the wire is not straight), with WALL of plastic between them, so
    neighbouring wire centres are at least PITCH apart;
  * the wire never has to pass under wire that is already wound. Each lobe is a spiral wound from its centre
    outwards; the lead that reaches its centre lies in a slot under the lobe's (not yet wound) turns, laid before
    them. Each lead is a straight line (a helix on the former) that joins the lobe's innermost turn tangentially.
    The lobes are joined along a bus in the gap at phi = 90 deg, with the return to the terminal stacked over it
    (see build_wire).

The current pattern is exact for this target: Bx = G z is the m = 1 field of the potential G x z, so the
minimum-power stream function on the cylinder is psi = cos(phi) f(z) (lobes at phi = 0 and 180 deg, z > 0 and z < 0).
f(z) is a sine series on the wire's z extent, solved by least squares on the 120 mm sphere with a power weight.
Its contours, spaced so that the densest place is one PITCH apart, are rounded to BEND_R by a morphological opening
and closing (which keeps their spacing), turned into four spirals and joined by the leads.

Every candidate is checked with the real wire: Biot-Savart field, nonlinearity on spheres, bend radius (3D, over
4 mm of wire), spacing of all wire parts, crossing order, resistance and inductance.

Run with any Python with numpy, scipy, shapely and contourpy (e.g. mri_cad's .venv):

    python Examples/halbach_12cm_windable_z.py            # write the design (power weight LAM)
    python Examples/halbach_12cm_windable_z.py --sweep    # sweep the power weight only

Outputs (designs/12cm/): wire_paths/Z_wire_path.csv, windable_z_summary.txt, figures/Z_windable_unrolled.png.
"""
import argparse
import math
import sys
from pathlib import Path

import contourpy
import numpy as np
import shapely
from shapely.geometry import LineString, Polygon

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "designs" / "12cm"

# ---------------------------------------------------------------- inputs (mm, A, T)
RO = 70.0                     # former outer radius (Z former 66-70)
WIRE_D = 1.732                # 14 AWG heavy build over the enamel (NEMA MW1000 max)
WIRE_BARE = 1.628
DEPTH = WIRE_D / 2            # wire centre below the surface on a normal turn (flush)
A = RO - DEPTH                # wire centre radius
GROOVE_W = 2 * WIRE_D         # 3.46: twice the wire
WALL = 1.0                    # plastic between grooves
PITCH = GROOVE_W + WALL       # 4.46: least centre-to-centre distance of neighbouring wires
BEND_R = 8.0                  # least geodesic bend radius on the surface (with the former's own 69 mm curvature the
                              # 3D radius is >= 7.95 mm, above 0.3 in = 7.62 mm)
Z_EXT = 159.0                 # stream function lives on |z| <= Z_EXT (former is 330 long: |z| <= 165)
Z_TERM = 163.0                # terminals: the wire leaves the coil here and runs axially to the former end
SPHERE_D = 120.0
LAM = 0.1                     # power weight of the stream function. The sweep (--sweep): 11 turns from 0.1 up; 0.1 has
                              # the best linearity inside 100 mm, 0.3 is 9 % more efficient but worse inside 100 mm

# crossings (as the CoilGen export): lead in a slot under the turns, the turns over it lifted a little
LEAD_DEPTH = 2.25             # lead centre below the surface (slot 3.11 deep, 0.89 plastic left inside a 4 mm wall)
LIFT = 0.40                   # turns over a lead stand this proud
STACK_D = 2.4                 # wires closer than this in the plane are stacked; further apart they lie side by side
                              # (in one widened groove where they are closer than a groove width)
RAMP = 20.0                   # length of the depth changes (lead dive, turn lift), cosine shaped: radius >= 20 mm
SLOT_DEPTH = LEAD_DEPTH + WIRE_D / 2 + 0.0
LEVEL_OFFSET = 0.0            # turns at psi = (j - 1/2 + LEVEL_OFFSET) dpsi: 0.5 leaves two pitches between lobes,
                              # room for the leads at the hub and the terminal runs in the gap
LANE_MIN = 30.0               # a lane change (one turn to the next) is at least this long ...
LANE_R = 25.0                 # ... and long enough that it adds no more than 1/LANE_R to the curvature
LANE_GAP = 4.0                # first lane change ends this far before the wire comes back to its start
Z_BRANCH_A = 155.0            # T1 leaves the bus for A's lead here
Z_TURN = -138.0               # the bus turns round here into C's lead (under C's corner, not yet wound)
EXIT_SHIFT = 12.0             # a lobe's last lane change (onto the bus) is this far along its outer turn past its lead
LANE_EXIT = 60.0              # the last lane change onto the outer turn and the exit lane change are this long
C_BACK = 20.0                 # C's last turn leaves C this far (along it) before C's lead
Z_CB = -157.0                 # C's exit crosses the gap into B's lead here (below the end of the bus)
BUS_GAP = 3.0                 # the next branch leaves the bus this far after the previous lobe's exit joins it
JOIN_LEN = 3.0                # a lobe's last lane change joins the bus about this far on
Z_CLIP = 15.0                 # the gap for the terminal runs is kept from here up
LINK_R = 10.0                 # arcs of the links between lobes and of the terminal runs
TURN_R = 13.0                 # the bus turning round into C's lead (it dives as it turns)

RHO20 = 1.724e-8              # ohm m
ALPHA = 0.00393
MU0 = 4e-7 * math.pi


# ---------------------------------------------------------------- stream function f(z)
def basis(z, n_basis):
    """f(z) = sum b_n sin(n pi z / Z_EXT): odd in z, zero at the ends. Returns F, F' (len(z) x n_basis)."""
    n = np.arange(1, n_basis + 1)
    k = n * math.pi / Z_EXT
    return np.sin(np.outer(z, k)), np.cos(np.outer(z, k)) * k


def sphere_surface(d, n, seed):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    return v * d / 2


def field_matrix(pts, n_basis, nphi=180, nz=400):
    """Bx (T per unit b_n) at pts from the surface current of each basis function, by Biot-Savart over a grid.
    psi = cos(phi) f(z) [A]; K = n x grad psi: K_phi = -cos(phi) f'(z), K_z = -sin(phi) f(z) / a  [A/mm]."""
    a = A
    phi = (np.arange(nphi) + 0.5) * 2 * math.pi / nphi
    z = -Z_EXT + (np.arange(nz) + 0.5) * 2 * Z_EXT / nz
    dA = a * (2 * math.pi / nphi) * (2 * Z_EXT / nz)          # mm^2
    F, Fp = basis(z, n_basis)
    cp, sp = np.cos(phi), np.sin(phi)
    src = np.stack(np.broadcast_arrays(a * cp[:, None], a * sp[:, None], z[None, :]), axis=-1)   # nphi x nz x 3
    M1 = np.zeros((len(pts), nz))     # multiplies f'(z'): from K_phi
    M2 = np.zeros((len(pts), nz))     # multiplies f(z'): from K_z
    for i, p in enumerate(pts):
        R = p - src
        r3 = np.linalg.norm(R, axis=-1) ** 3
        # Bx = (K x R)_x / r^3 = (K_y R_z - K_z R_y) / r^3, K_y = K_phi cos(phi)
        M1[i] = np.sum((-cp[:, None] * cp[:, None]) * R[..., 2] / r3, axis=0)
        M2[i] = np.sum((sp[:, None] / a) * R[..., 1] / r3, axis=0)
    c = MU0 / (4 * math.pi) * dA * 1e-3   # A/mm * mm^2 / mm^2 -> T needs: mu0/4pi [T m/A] * K[A/mm]*dA[mm2]/r^2[mm2]
    # units: mu0/(4 pi) * (K dA) [A mm] * R / r^3 [1/mm^2] = mu0/(4pi) A / mm = 1e3 * mu0/(4pi) A/m  -> T
    c = MU0 / (4 * math.pi) * dA * 1e3
    return c * (M1 @ Fp + M2 @ F)


def power_matrix(n_basis):
    """integral |K|^2 dA = pi a int (f^2 / a^2 + f'^2) dz (up to the sheet resistance)."""
    z = np.linspace(-Z_EXT, Z_EXT, 4001)
    F, Fp = basis(z, n_basis)
    w = np.full(len(z), z[1] - z[0])
    w[[0, -1]] *= 0.5
    return math.pi * A * ((F * w[:, None]).T @ F / A ** 2 + (Fp * w[:, None]).T @ Fp)


def solve_sf(lam, n_basis, cache={}):
    key = n_basis
    if key not in cache:
        pts = sphere_surface(SPHERE_D, 1200, 1)
        cache[key] = (pts, field_matrix(pts, n_basis), power_matrix(n_basis))
    pts, M, P = cache[key]
    target = 1.0 * pts[:, 2] * 1e-3            # 1 T/m, z in mm
    s = np.trace(M.T @ M) / np.trace(P)
    b = np.linalg.solve(M.T @ M + lam * s * P, M.T @ target)
    z = np.linspace(0, Z_EXT, 200)
    if np.sum(basis(z, n_basis)[0] @ b) < 0:    # lobe A (z > 0, phi = 0) a maximum; the sign of G is set at the end
        b = -b
    return b


# ---------------------------------------------------------------- contours of lobe A (phi = 0, z > 0), rounded
def lobe_turns(b, n_basis, pitch):
    """Closed turns of lobe A as (n, 2) arrays in the unrolled plane (s = a phi, z), outermost first, plus
    the turn spacing dpsi [A] (one turn carries the coil current)."""
    s = np.linspace(-math.pi * A / 2, math.pi * A / 2, 1401)
    z = np.linspace(0, Z_EXT, 1201)
    F, Fp = basis(z, n_basis)
    f, fp = F @ b, Fp @ b
    S, Zg = np.meshgrid(s, z)
    psi = np.cos(S / A) * f[:, None]
    # |K| = |grad psi|, over the whole cylinder (lobe A is representative by symmetry)
    kz = np.sin(S / A) * f[:, None] / A
    kp = np.cos(S / A) * fp[:, None]
    kmax = np.max(np.hypot(kz, kp))
    dpsi = kmax * pitch
    n = int(math.floor(psi.max() / dpsi + 0.5 - LEVEL_OFFSET))
    gen = contourpy.contour_generator(s, z, psi)
    turns = []
    for j in range(1, n + 1):
        c = (j - 0.5 + LEVEL_OFFSET) * dpsi
        lines = gen.lines(c)
        if not lines:
            continue
        ln = max(lines, key=len)
        poly = Polygon(ln).buffer(0)
        poly = poly.buffer(-BEND_R, quad_segs=64).buffer(BEND_R, quad_segs=64)      # opening: convex corners
        if poly.is_empty:
            break
        poly = poly.buffer(BEND_R, quad_segs=64).buffer(-BEND_R, quad_segs=64)      # closing: concave corners
        if poly.geom_type != "Polygon" or poly.area < 1:
            break
        ring = np.asarray(poly.exterior.coords)[:-1]
        turns.append(resample_closed(ring, 0.5))
    return turns, dpsi, kmax


def resample_closed(p, ds):
    q = np.vstack([p, p[:1]])
    seg = np.linalg.norm(np.diff(q, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(seg)])
    n = max(int(s[-1] / ds), 8)
    t = np.linspace(0, s[-1], n, endpoint=False)
    return np.stack([np.interp(t, s, q[:, k]) for k in range(2)], axis=1)


def resample_open(p, ds):
    seg = np.linalg.norm(np.diff(p, axis=0), axis=1)
    keep = np.concatenate([[True], seg > 1e-9])
    p = p[keep]
    seg = np.linalg.norm(np.diff(p, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(seg)])
    n = max(int(math.ceil(s[-1] / ds)), 1)
    t = np.linspace(0, s[-1], n + 1)
    return np.stack([np.interp(t, s, p[:, k]) for k in range(p.shape[1])], axis=1)


def orient(ring, cw):
    """Ring in the traversal sense: cw = clockwise seen from outside the former (s right, z up)."""
    x, y = ring[:, 0], ring[:, 1]
    area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
    return ring if (area < 0) == cw else ring[::-1]


# ---------------------------------------------------------------- lobes, spirals and leads
class Lobe:
    """Turns inner (index 0) to outer, in polar form about the innermost turn's centre. cw: the current runs
    clockwise seen from outside the former (s to the right, z up)."""

    def __init__(self, name, rings, cw):
        self.name = name
        self.cw = cw
        self.sig = -1.0 if cw else 1.0          # sign of d(polar angle) along the wire
        self.rings = [orient(r, cw) for r in rings[::-1]]       # inner first
        self.n = len(self.rings)
        self.c = np.array(Polygon(self.rings[0]).centroid.coords[0])
        self.th = np.linspace(-math.pi, math.pi, 8192, endpoint=False)
        self.rho = np.array([self._polar(r) for r in self.rings])

    def _polar(self, r):
        d = r - self.c
        ang = np.arctan2(d[:, 1], d[:, 0])
        rad = np.hypot(d[:, 0], d[:, 1])
        o = np.argsort(ang)
        ang, rad = ang[o], rad[o]
        ang = np.concatenate([ang - 2 * math.pi, ang, ang + 2 * math.pi])
        return np.interp(self.th, ang, np.tile(rad, 3))

    def rho_at(self, k, th):
        th = (np.asarray(th) + math.pi) % (2 * math.pi) - math.pi
        return np.interp(th, self.th, self.rho[k], period=2 * math.pi)

    def angle(self, p):
        return math.atan2(p[1] - self.c[1], p[0] - self.c[0])

    def point(self, k, th):
        r = self.rho_at(k, th)
        return self.c + r * np.array([math.cos(th), math.sin(th)])

    def tangent(self, k, th):
        """Unit tangent of turn k along the wire at polar angle th."""
        e = 1e-4
        d = self.point(k, th + self.sig * e) - self.point(k, th - self.sig * e)
        return d / np.linalg.norm(d)

    def entry(self, H):
        """The lead into the lobe: the straight line from H that meets the innermost turn tangentially, in the
        current's sense. Returns the tangent angle and the angles where the line crosses every turn."""
        th = self.th
        P = self.c + self.rho[0][:, None] * np.stack([np.cos(th), np.sin(th)], axis=1)
        e = 1e-4
        T = np.stack([self.point(0, a + self.sig * e) - self.point(0, a - self.sig * e) for a in th])
        T /= np.linalg.norm(T, axis=1)[:, None]
        d = P - H
        d /= np.linalg.norm(d, axis=1)[:, None]
        cr = d[:, 0] * T[:, 1] - d[:, 1] * T[:, 0]
        ok = np.sum(d * T, axis=1) > 0.5
        i = np.where(ok)[0][np.argmin(np.abs(cr[ok]))]
        th_q = th[i]
        Q = self.point(0, th_q)
        seg = LineString([H, Q])
        alphas = [th_q]
        for k in range(1, self.n):
            x = seg.intersection(LineString(np.vstack([self.rings[k], self.rings[k][:1]])))
            pts = np.array([g.coords[0] for g in getattr(x, "geoms", [x])]) if not x.is_empty else None
            if pts is None:
                raise ValueError(f"lead into {self.name} misses turn {k}")
            p = pts[np.argmin(np.linalg.norm(pts - Q, axis=1))]
            alphas.append(self.angle(p))
        return th_q, Q, np.array(alphas)

    def spiral(self, th_in, alphas, th_out, exit_jog=False, tail_lane=None, exit_shift=None):
        """Centreline from th_in on the innermost turn to th_out on the outermost. The lane change from turn j-1 to
        turn j is a cosine blend of the radius centred where the lead (polar angles alphas) passes between them,
        so the lane changes run back along the lead and their radial current cancels the lead's."""
        sig, n = self.sig, self.n

        def amod(x):
            return x % (2 * math.pi)

        tj, wj = [], []
        for j in range(1, n):
            a0, a1 = alphas[j - 1], alphas[j]
            c = a0 + 0.5 * ((a1 - a0 + math.pi) % (2 * math.pi) - math.pi)
            r0, r1 = self.rho_at(j - 1, c), self.rho_at(j, c)
            lane = max(LANE_MIN, math.sqrt(abs(r1 - r0) * math.pi ** 2 * LANE_R / 2))
            if tail_lane and j >= n - 2:
                lane = max(lane, tail_lane)
            w = lane / (0.5 * (r0 + r1))
            t = amod((c - th_in) * sig) + 2 * math.pi * (j - 1)
            if exit_shift is not None and j == n - 1 and tj:
                # the exit: the lane change before it a turn later, shifted exit_shift along, as long
                t, w = tj[-1] + 2 * math.pi + exit_shift / r0, wj[-1]
            if j == 1:
                t = min(t, 2 * math.pi - w / 2 - LANE_GAP / r0)      # done before the wire comes back to its start
                t = max(t, w / 2)
            if tj and t - w / 2 < tj[-1] + wj[-1] / 2:
                t = tj[-1] + wj[-1] / 2 + w / 2
            tj.append(t)
            wj.append(w)
        if exit_jog:
            t_end = tj[-1] + wj[-1] / 2 + 2.0 / self.rho_at(n - 1, th_in + sig * tj[-1])
        else:
            # once round the outermost turn after the lane change onto it, to th_out
            t0 = tj[-1] if tj else 0.0
            t_end = t0 + 2 * math.pi + ((th_out - (th_in + sig * t0)) * sig + math.pi) % (2 * math.pi) - math.pi
        t = np.linspace(0, t_end, int(t_end / 0.001) + 2)
        u = np.zeros_like(t)
        for c, w in zip(tj, wj):
            x = np.clip((t - c) / w + 0.5, 0, 1)
            u += 0.5 * (1 - np.cos(math.pi * x))
        k0 = np.clip(np.floor(u).astype(int), 0, n - 1)
        k1 = np.clip(k0 + 1, 0, n - 1)
        w = u - np.floor(u)
        th = th_in + sig * t
        rho = np.zeros_like(t)
        for k in range(n):
            m0, m1 = k0 == k, k1 == k
            rho[m0] += (1 - w[m0]) * self.rho_at(k, th[m0])
            rho[m1] += w[m1] * self.rho_at(k, th[m1])
        return np.stack([self.c[0] + rho * np.cos(th), self.c[1] + rho * np.sin(th)], axis=1)


def _spiral_out(self, th_in, alphas, shift=0.0):
    """The spiral, then one more lane change onto a ring PITCH outside the outermost turn (towards the bus): a copy
    of the lane change onto the outermost turn, a turn later and shift further along. The last two lane changes are
    LANE_EXIT long, so the shift narrows the space between them only a little. Ends just after it."""
    outer = Polygon(self.rings[-1]).buffer(PITCH, quad_segs=64)
    ring = orient(resample_closed(np.asarray(outer.exterior.coords)[:-1], 0.5), self.cw)
    ext = Lobe(self.name, [ring] + self.rings[::-1], self.cw)     # rings are given outermost first
    ext.c, ext.th = self.c, self.th
    ext.rho = np.vstack([self.rho, ext._polar(ring)[None, :]])
    step = (alphas[-1] - alphas[-2] + math.pi) % (2 * math.pi) - math.pi
    a_ext = np.concatenate([alphas, [alphas[-1] + step]])
    return ext.spiral(th_in, a_ext, None, exit_jog=True, tail_lane=LANE_EXIT, exit_shift=shift)


Lobe.spiral_out = _spiral_out


def dubins(p0, h0, p1, h1, r, first=(1, -1)):
    """Shortest arc-line-arc path (radius r) from point p0 heading h0 (unit) to p1 heading h1; first: the
    allowed senses of the first arc (+1 left, -1 right)."""
    def left(h):
        return np.array([-h[1], h[0]])

    best = None
    for s0 in first:            # +1 left (ccw) turn, -1 right
        for s1 in (1, -1):
            c0 = p0 + s0 * r * left(h0)
            c1 = p1 + s1 * r * left(h1)
            d = c1 - c0
            L = np.linalg.norm(d)
            if s0 == s1:
                if L < 1e-9:
                    continue
                u = d / L
                n = -s0 * left(u)            # from the centre to the tangent point
                t0, t1 = c0 + r * n, c1 + r * n
            else:
                if L < 2 * r:
                    continue
                # inner tangent
                ang = math.acos(2 * r / L)
                base = math.atan2(d[1], d[0])
                best_inner = None
                for sg in (1, -1):
                    a = base + sg * ang
                    n0 = np.array([math.cos(a), math.sin(a)])
                    t0, t1 = c0 + r * n0, c1 - r * n0
                    hd = t1 - t0
                    hd /= np.linalg.norm(hd)
                    # the heading at t0 on circle 0 must be hd
                    if np.dot(s0 * left(n0), hd) > 0.999:
                        best_inner = (t0, t1)
                if best_inner is None:
                    continue
                t0, t1 = best_inner
            seg = t1 - t0
            ls = np.linalg.norm(seg)
            hs = seg / ls if ls > 1e-9 else h0

            def arc(c, pa, ha, hb, s):
                a0 = math.atan2(pa[1] - c[1], pa[0] - c[0])
                sweep = (math.atan2(hb[1], hb[0]) - math.atan2(ha[1], ha[0])) * s
                sweep %= 2 * math.pi
                return a0, sweep

            a0, sw0 = arc(c0, p0, h0, hs, s0)
            a1, sw1 = arc(c1, t1, hs, h1, s1)
            total = r * sw0 + ls + r * sw1
            if best is None or total < best[0]:
                best = (total, c0, a0, sw0, s0, t0, t1, c1, a1, sw1, s1)
    total, c0, a0, sw0, s0, t0, t1, c1, a1, sw1, s1 = best

    def arc_pts(c, a0, sw, s):
        n = max(int(r * sw / 0.25), 1)
        a = a0 + s * np.linspace(0, sw, n + 1)
        return c + r * np.stack([np.cos(a), np.sin(a)], axis=1)

    return np.vstack([arc_pts(c0, a0, sw0, s0), line(t0, t1, 0.25), arc_pts(c1, a1, sw1, s1)])


def line(p, q, ds=0.5):
    n = max(int(np.linalg.norm(q - p) / ds), 1)
    t = np.linspace(0, 1, n + 1)[:, None]
    return p + t * (q - p)


def clip_gap(rings):
    """Keep the outer turns of lobe A at least PITCH from s = +-pi a / 2 (from Z_CLIP up), turn k (outermost
    k = 0) at least (k + 1) PITCH, so the terminal runs fit in the gap between lobes A and D. Done on both sides,
    so all four lobes keep the same shape (the field keeps its symmetry). Costs nothing measurable."""
    sa = math.pi * A
    out = []
    for k, r in enumerate(rings):
        P = Polygon(r)
        lim = sa / 2 - (k + 1) * PITCH
        P = P.difference(shapely.box(lim, Z_CLIP, 1e3, 1e3)).difference(shapely.box(-1e3, Z_CLIP, -lim, 1e3))
        P = P.buffer(-BEND_R, quad_segs=64).buffer(BEND_R, quad_segs=64)
        P = P.buffer(BEND_R, quad_segs=64).buffer(-BEND_R, quad_segs=64)
        if P.geom_type != "Polygon":
            P = max(P.geoms, key=lambda g: g.area)
        out.append(resample_closed(np.asarray(P.exterior.coords)[:-1], 0.5))
    return out


def build_wire(rings_A):
    """The whole wire in the unrolled plane (s, z), s in [-pi a / 2, 3 pi a / 2): lobes A (s = 0, z > 0),
    B (0, z < 0), C (pi a, z < 0), D (pi a, z > 0).

    A 'bus' runs along the gap between the lobes at s = pi a / 2 (phi = 90 deg). Winding order T1 -> A -> D -> C ->
    B -> T2:
      T1 comes down the bus from the +z end and branches into A's lead; A's last turn steps out onto the bus and
      runs down it to D's lead; D's last turn steps out onto the bus and runs down it, turns round (TURN_R) under the
      corner of C (not yet wound) into C's lead; C's last turn leaves C on its bottom edge, passes below that turn
      and crosses the gap below the end of the bus into B's lead; B's last turn steps out onto the bus and runs up
      it all the way to T2, over everything wound before it.
    Each lead is a straight line from the bus to the lobe's innermost turn, laid in a slot before the lobe's turns,
    which are wound from the centre out, every lane change on top of the lead. A lobe steps out onto the bus with
    one more lane change EXIT_SHIFT past its lead, so it is over its lead and under T2 at places far enough apart for
    the wire to change depth between them. The wire going down the bus lies in the slot and T2 coming back up lies
    over it, so the bus carries no net current. Nothing passes under a wire that is already wound, and no place has
    three wires stacked (the former's 4 mm wall holds two)."""
    sa = math.pi * A
    sg = sa / 2
    flipz = lambda r: r * np.array([1, -1])
    shift = lambda r: r + np.array([sa, 0])
    lobes = {
        "A": Lobe("A", rings_A, cw=True),
        "B": Lobe("B", [flipz(r) for r in rings_A], cw=False),
        "C": Lobe("C", [shift(flipz(r)) for r in rings_A], cw=True),
        "D": Lobe("D", [shift(r) for r in rings_A], cw=False),
    }
    down, up = np.array([0.0, -1.0]), np.array([0.0, 1.0])

    def left(h):
        return np.array([-h[1], h[0]])

    def lead(k, zb):
        th_q, Q, alphas = lobes[k].entry(np.array([sg, zb]))
        d = (Q - np.array([sg, zb])) / np.linalg.norm(Q - np.array([sg, zb]))
        return dict(base=np.array([sg, zb]), th_q=th_q, Q=Q, alphas=alphas, d=d)

    def branch_point(inf, h_bus, r=LINK_R):
        """The single arc (radius LINK_R) from the bus, heading h_bus, onto the lead line: returns the z where it
        leaves the bus, the arc's centre and sense, and where it meets the lead."""
        d = inf["d"]
        sig = 1.0 if h_bus[0] * d[1] - h_bus[1] * d[0] > 0 else -1.0
        t = r * sig * (left(h_bus)[0] - left(d)[0]) / d[0]
        c = inf["base"] + t * d + r * sig * left(d)
        return c[1], c, sig, inf["base"] + t * d

    def lead_from(k, h_bus, z_at, r=LINK_R):
        """Lobe k's lead, its line chosen so the branch leaves the bus at z_at."""
        zb = z_at
        for _ in range(30):
            inf = lead(k, zb)
            z_s = branch_point(inf, h_bus, r)[0]
            if abs(z_s - z_at) < 0.01:
                break
            zb += z_at - z_s
        inf["z_s"] = z_s
        return inf

    def branch(inf, h_bus, r=LINK_R):
        z_s, c, sig, q = branch_point(inf, h_bus, r)
        p_s = np.array([sg, z_s])
        a0 = math.atan2(p_s[1] - c[1], p_s[0] - c[0])
        a1 = math.atan2(q[1] - c[1], q[0] - c[0])
        sweep = ((a1 - a0) * sig) % (2 * math.pi)
        a = a0 + sig * np.linspace(0, sweep, max(int(r * sweep / 0.25), 2))
        arc = c + r * np.stack([np.cos(a), np.sin(a)], axis=1)
        return np.vstack([arc, line(q, inf["Q"])])

    def exit_to_bus(k, inf, h_bus):
        """Lobe k's spiral, ending with a lane change out of the outer turn EXIT_SHIFT past its lead (so the
        wire is over nothing when it steps onto the bus), then onto the bus heading h_bus."""
        lb = lobes[k]
        sp = lb.spiral_out(inf["th_q"], inf["alphas"], EXIT_SHIFT)
        p, h = sp[-1], (sp[-1] - sp[-3]) / np.linalg.norm(sp[-1] - sp[-3])
        off = min(abs(p[0] - sg), LINK_R)     # an S bend onto the bus needs this much length
        tgt = np.array([sg, p[1] + h_bus[1] * max(JOIN_LEN, 2 * math.sqrt(off * (2 * LINK_R - off)) + 2.0)])
        return sp, dubins(p, h, tgt, h_bus, LINK_R), tgt

    parts = []
    info = {}
    # T1 down the bus, into A
    inf = info["A"] = lead_from("A", down, Z_BRANCH_A)
    parts += [(line(np.array([sg, Z_TERM]), np.array([sg, inf["z_s"]])), 1, "T1"), (branch(inf, down), 1, "lead A")]
    sp, j, tgt = exit_to_bus("A", inf, down)
    parts += [(sp, 0, "A"), (j, 1, "A exit")]
    inf = info["D"] = lead_from("D", down, tgt[1] - BUS_GAP)
    parts += [(line(tgt, np.array([sg, inf["z_s"]])), 1, "bus"), (branch(inf, down), 1, "lead D")]
    sp, j, tgt = exit_to_bus("D", inf, down)
    parts += [(sp, 0, "D"), (j, 1, "D exit")]
    inf = info["C"] = lead_from("C", down, Z_TURN, TURN_R)
    parts += [(line(tgt, np.array([sg, inf["z_s"]])), 1, "bus"), (branch(inf, down, TURN_R), 1, "lead C")]
    # C's last turn leaves C on its bottom edge, C_BACK before it would reach C's lead again, passes below the
    # bus's turn into C's lead and crosses the gap where no bus runs, into B's lead (which so crosses nothing on
    # its way into its slot)
    lb = lobes["C"]
    r_out = lb.rho_at(lb.n - 1, inf["alphas"][-1])
    sp = lb.spiral(inf["th_q"], inf["alphas"], inf["alphas"][-1] - lb.sig * C_BACK / r_out)
    p, h = sp[-1], (sp[-1] - sp[-3]) / np.linalg.norm(sp[-1] - sp[-3])
    infB = info["B"] = lead("B", Z_CB)
    parts += [(sp, 0, "C"), (dubins(p, h, infB["base"], infB["d"], LINK_R), 1, "C exit"),
              (line(infB["base"], infB["Q"]), 1, "lead B")]
    sp, j, tgt = exit_to_bus("B", infB, up)
    parts += [(sp, 0, "B"), (j, 1, "B exit"), (line(tgt, np.array([sg, Z_TERM])), 1, "T2")]
    pts, kind, part, names = [], [], [], []
    for i, (p, k, name) in enumerate(parts):
        q = resample_open(p, 0.5)
        if pts:
            if np.linalg.norm(q[0] - pts[-1][-1]) > 0.05:
                raise ValueError(f"gap before {name}: {np.linalg.norm(q[0] - pts[-1][-1]):.2f} mm")
            q = q[1:]
        pts.append(q)
        kind.append(np.full(len(q), k))
        part.append(np.full(len(q), i))
        names.append(name)
    return np.vstack(pts), np.concatenate(kind), np.concatenate(part), lobes, names


# ---------------------------------------------------------------- crossings, depth, 3D
def depth_profile(uv, kind):
    """Where two pieces of wire cross (within a groove width in the plane, far apart along the wire), the one
    wound first lies in a slot (centre LEAD_DEPTH below the surface) and the one wound later goes over it, LIFT
    proud. Depth changes ramp over RAMP (cosine). Returns centre depth, lift and the slot flag."""
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(uv, axis=0), axis=1))])
    period = 2 * math.pi * A
    under = np.zeros(len(uv), bool)
    over = np.zeros(len(uv), bool)
    sep = 2 * math.pi * BEND_R
    for i0 in range(0, len(uv), 1500):
        q = uv[i0:i0 + 1500, None, :] - uv[None, :, :]
        q[..., 0] = (q[..., 0] + period / 2) % period - period / 2
        close = (np.hypot(q[..., 0], q[..., 1]) < STACK_D) & \
                (np.abs(s[i0:i0 + 1500, None] - s[None, :]) > sep)
        later = s[None, :] > s[i0:i0 + 1500, None]
        under[i0:i0 + 1500] |= np.any(close & later, axis=1)     # something wound later passes over this point
        over[i0:i0 + 1500] |= np.any(close & ~later, axis=1)     # this point passes over something wound before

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
        x = np.clip(d / RAMP, 0, 1)
        return 0.5 * (1 + np.cos(math.pi * x))

    dive, lift = ramped(under), ramped(over)
    depth = DEPTH + dive * (LEAD_DEPTH - DEPTH) - lift * LIFT
    hi = DEPTH - LIFT
    depth[under & ~over] = LEAD_DEPTH
    depth[over & ~under] = hi
    # between a slot (under) and a crossing (over) closer than two ramps: one cosine straight from one to the other
    ev = np.nonzero(under | over)[0]
    if len(ev):
        typ = np.where(under[ev] & over[ev], 0, np.where(under[ev], 1, -1))
        k = np.searchsorted(ev, np.arange(len(uv)))
        mid = (k > 0) & (k < len(ev)) & ~(under | over)
        i = np.nonzero(mid)[0]
        pv, nx = ev[k[i] - 1], ev[k[i]]
        tp, tn = typ[k[i] - 1], typ[k[i]]
        gap = s[nx] - s[pv]
        ok = (tp * tn == -1) & (gap < 2 * RAMP)
        i, pv, gap, tp = i[ok], pv[ok], gap[ok], tp[ok]
        x = (s[i] - s[pv]) / gap                       # 0 at the previous event, 1 at the next
        x = np.where(tp == 1, x, 1 - x)                # 0 at the slot end, 1 at the crossing end
        depth[i] = hi + (LEAD_DEPTH - hi) * 0.5 * (1 + np.cos(math.pi * x))
    return depth, np.clip(DEPTH - depth, 0, None), under, over


def to_xyz(uv, depth):
    r = RO - depth
    phi = uv[:, 0] / A
    return np.stack([r * np.cos(phi), r * np.sin(phi), uv[:, 1]], axis=1)


# ---------------------------------------------------------------- checks
def bend_radius(p, span=2.0):
    """3D bend radius from the circle through points span before and after each point (4 mm of wire)."""
    s = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))])
    i = np.arange(len(p))
    j0 = np.searchsorted(s, s - span)
    j1 = np.minimum(np.searchsorted(s, s + span), len(p) - 1)
    ok = (s - span >= 0) & (s + span <= s[-1])
    a, b, c = p[j0[ok]], p[i[ok]], p[j1[ok]]
    ab, bc, ca = np.linalg.norm(b - a, axis=1), np.linalg.norm(c - b, axis=1), np.linalg.norm(a - c, axis=1)
    cr = np.linalg.norm(np.cross(b - a, c - a), axis=1)
    R = np.full(len(p), np.inf)
    R[ok] = ab * bc * ca / np.maximum(2 * cr, 1e-12)
    return R, s


def spacing_check(uv, xyz, kind, under, s, over=None):
    """Closest approach of wire parts that are not neighbours along the wire: in the plane for parts that are not
    stacked, and in 3D (wire on wire) everywhere; the length of wire that shares a widened groove with a neighbour
    (side by side, closer than a groove width). Also the crossing order: the wire under must come before the wire
    over it."""
    period = 2 * math.pi * A
    n = len(uv)
    min_plane, min_3d, bad_order = np.inf, np.inf, 0
    worst = None
    sep = 4 * PITCH + math.pi * BEND_R    # along-wire separation below which two points are neighbours
    step = 2
    idx = np.arange(0, n, step)
    U, X, S, UND, K = uv[idx], xyz[idx], s[idx], under[idx], kind[idx]
    STK = UND if over is None else (under | over)[idx]
    merged = np.zeros(len(idx), bool)
    for i0 in range(0, len(idx), 1500):
        du = U[i0:i0 + 1500, None, :] - U[None, :, :]
        du[..., 0] = (du[..., 0] + period / 2) % period - period / 2
        dp = np.hypot(du[..., 0], du[..., 1])
        d3 = np.linalg.norm(X[i0:i0 + 1500, None, :] - X[None, :, :], axis=2)
        far = np.abs(S[i0:i0 + 1500, None] - S[None, :]) > sep
        cross = STK[i0:i0 + 1500, None] | STK[None, :]
        # leads also run alongside turns before they dive: treat any lead point within a groove of a turn as crossing
        m = far & ~cross
        merged[i0:i0 + 1500] |= np.any(m & (dp < GROOVE_W), axis=1)
        if m.any():
            v = np.where(m, dp, np.inf)
            k = np.unravel_index(np.argmin(v), v.shape)
            if v[k] < min_plane:
                min_plane = v[k]
                worst = (S[i0 + k[0]], S[k[1]])
        v3 = np.where(far, d3, np.inf).min()
        min_3d = min(min_3d, v3)
        # order: where a lead point (under) is within a wire diameter of another part, that part must come later
        bo = far & UND[i0:i0 + 1500, None] & (dp < WIRE_D) & (S[None, :] < S[i0:i0 + 1500, None])
        bad_order += int(bo.sum())
    return min_plane, min_3d, bad_order, worst, merged.sum() * step * 0.5


def biot_savart(p, pts):
    """B (T per A) at pts (mm) from polyline p (mm)."""
    p = p * 1e-3
    pts = pts * 1e-3
    a, b = p[:-1], p[1:]
    out = np.zeros_like(pts)
    for i0 in range(0, len(pts), 100):
        q = pts[i0:i0 + 100, None, :]
        r1, r2 = q - a, q - b
        n1, n2 = np.linalg.norm(r1, axis=2), np.linalg.norm(r2, axis=2)
        cr = np.cross(r1, r2)
        den = n1 * n2 * (n1 * n2 + np.sum(r1 * r2, axis=2))
        out[i0:i0 + 100] = MU0 / (4 * math.pi) * np.sum(cr * ((n1 + n2) / den)[..., None], axis=1)
    return out


def inductance(p, ds=4.0, sub=8):
    """Neumann's formula on ~4 mm segments, self term of each straight round segment (low frequency)."""
    q = resample_open(p, ds) * 1e-3
    a, b = q[:-1], q[1:]
    dl, mid = b - a, 0.5 * (a + b)
    ln = np.linalg.norm(dl, axis=1)
    n = len(dl)
    rw = WIRE_BARE * 1e-3 / 2
    total = np.sum(MU0 * ln / (2 * math.pi) * (np.log(2 * ln / rw) - 0.75))
    for i0 in range(0, n, 500):
        d = np.linalg.norm(mid[i0:i0 + 500, None, :] - mid[None, :, :], axis=2)
        dot = dl[i0:i0 + 500] @ dl.T
        ii = np.arange(i0, min(i0 + 500, n))
        far = np.abs(ii[:, None] - np.arange(n)[None, :]) > 1
        total += MU0 / (4 * math.pi) * np.sum(np.where(far, dot / np.where(far, d, 1.0), 0.0))
    u = (np.arange(sub) + 0.5) / sub
    for i in range(n - 1):
        pa = a[i] + u[:, None] * dl[i]
        pb = a[i + 1] + u[:, None] * dl[i + 1]
        dd = np.linalg.norm(pa[:, None] - pb[None], axis=2)
        total += 2 * MU0 / (4 * math.pi) * np.dot(dl[i], dl[i + 1]) / sub ** 2 * np.sum(1 / dd)
    return total


def evaluate_field(xyz):
    """Efficiency (T/m per A, from a fit of Bx over a 40 mm ball) and nonlinearity max|Bx - G z| / (G R) on
    spheres of several diameters (max on the surface: Bx is harmonic)."""
    rng = np.random.default_rng(3)
    v = rng.normal(size=(600, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    ball = v * 20.0 * rng.uniform(0, 1, (600, 1)) ** (1 / 3)
    b = biot_savart(xyz, ball)
    M = np.column_stack([np.ones(len(ball)), ball * 1e-3])
    coef = np.linalg.lstsq(M, b[:, 0], rcond=None)[0]
    g = coef[3]
    lin = {}
    for d in (60, 80, 100, 110, 120):
        pts = sphere_surface(d, 1500, 7)
        bx = biot_savart(xyz, pts)[:, 0]
        lin[d] = np.max(np.abs(bx - coef[0] - g * pts[:, 2] * 1e-3)) / abs(g * d / 2 * 1e-3) * 100
    return g, lin


def wire_length(p):
    return float(np.sum(np.linalg.norm(np.diff(p, axis=0), axis=1)))


def resistance(length_mm, t=20.0):
    area = math.pi * (WIRE_BARE * 1e-3) ** 2 / 4
    return RHO20 * (1 + ALPHA * (t - 20)) * length_mm * 1e-3 / area


# ---------------------------------------------------------------- one design
def design(lam, n_basis=24, full=False):
    b = solve_sf(lam, n_basis)
    rings, dpsi, kmax = lobe_turns(b, n_basis, PITCH)
    rings = clip_gap(rings)
    uv, kind, part, lobes, names = build_wire(rings)
    depth, lifted, under, over = depth_profile(uv, kind)
    xyz = to_xyz(uv, depth)
    g, lin = evaluate_field(xyz)
    if g < 0:      # the current enters at the first terminal: wind in the sense that makes G positive
        g = -g     # (reversing the current only flips G; the CSV keeps the winding order, start = T1)
        sign = -1
    else:
        sign = 1
    R, s = bend_radius(xyz)
    ln = wire_length(xyz)
    res = dict(lam=lam, n_basis=n_basis, turns=len(rings), dpsi=dpsi, g=g * 1e3, sign=sign, lin=lin,
               length=ln / 1e3, r20=resistance(ln), r80=resistance(ln, 80.0), rmin=float(np.min(R)),
               uv=uv, kind=kind, part=part, names=names, depth=depth, lifted=lifted, under=under, over=over,
               xyz=xyz, rings=rings, s=s, bendR=R, lobes=lobes)
    res["per_sqrtW"] = res["g"] / math.sqrt(res["r20"])
    if full:
        res["L"] = inductance(xyz)
        mp, m3, bo, worst, mg = spacing_check(uv, xyz, kind, under, s, over)
        res.update(min_plane=mp, min_3d=m3, bad_order=bo, worst=worst, merged=mg)
    return res


def fmt_lin(lin):
    return "  ".join(f"{lin[d]:5.2f}" for d in (60, 80, 100, 110, 120))


def sweep(lams, n_basis=24):
    print(f"pitch {PITCH:.2f} mm (groove {GROOVE_W:.2f} + wall {WALL:.2f}), bend radius >= {BEND_R} mm")
    print(" lambda    turns/lobe  mT/m/A   wire m   R20     mT/m/sqrtW  min bend  | nonlinearity % at 60 80 100 110 120 mm")
    out = []
    for lam in lams:
        try:
            r = design(lam, n_basis)
        except Exception as e:  # noqa
            print(f" {lam:8.1e}  failed: {e}")
            continue
        out.append(r)
        print(f" {lam:8.1e}  {r['turns']:5d}       {r['g']:6.3f}   {r['length']:5.1f}   {r['r20']:.3f}   "
              f"{r['per_sqrtW']:6.3f}     {r['rmin']:5.1f}    | {fmt_lin(r['lin'])}")
        sys.stdout.flush()
    return out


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
    period = 2 * math.pi * A
    # plot s from -pi a/2 .. 3 pi a/2 as arc (deg -> mm) vertical, z horizontal (as the CoilGen figures)
    s = uv[:, 0]
    fig, ax = plt.subplots(1, 2, figsize=(19, 10), gridspec_kw=dict(width_ratios=[1.25, 1]))
    for a_, lw_scale in ((ax[0], 1.0),):
        segs = np.stack([uv[:-1, ::-1], uv[1:, ::-1]], axis=1)
        jump = np.abs(np.diff(s)) > period / 4
        segs = segs[~jump]
        col = np.where(under[:-1][~jump], "k", np.where(kind[:-1][~jump] == 1, "tab:blue", "tab:red"))
        a_.add_collection(LineCollection(segs, colors=col, linewidths=0.8))
        a_.plot(uv[[0, -1], 1], uv[[0, -1], 0], "o", ms=8, mfc="gold", mec="k")
        a_.set_xlim(-170, 170)
        a_.set_ylim(-math.pi * A / 2 - 5, 3 * math.pi * A / 2 + 5)
        a_.set_aspect("equal")
        a_.set_xlabel("z along bore [mm]")
        a_.set_ylabel("arc around former from +x (B0) [mm]")
        a_.grid(alpha=0.3)
    ax[0].set_title(f"Windable Z, unrolled: {r['turns']} turns/lobe, {r['length']:.1f} m 14 AWG\n"
                    "red turns, blue leads and bus, black: in a slot under later wire, gold: terminals")
    # zoom on the junction of A and D (the bus, where lobes step on and off it), wire and groove at true width
    a2 = ax[1]
    cz, cs = 110.0, math.pi * A / 2
    m = (np.abs(uv[:, 1] - cz) < 58) & (np.abs(uv[:, 0] - cs) < 48)
    segs = np.stack([uv[:-1, ::-1], uv[1:, ::-1]], axis=1)
    mm = m[:-1] & m[1:]
    col = np.where(under[:-1], "k", np.where(kind[:-1] == 1, "tab:blue", "tab:red"))[mm]
    a2.add_collection(LineCollection(segs[mm], colors="0.85", linewidths=GROOVE_W * 2.2))
    a2.add_collection(LineCollection(segs[mm], colors=col, linewidths=WIRE_D * 2.2))
    a2.set_xlim(cz - 58, cz + 58)
    a2.set_ylim(cs - 48, cs + 48)
    a2.set_aspect("equal")
    a2.set_title(f"junction of A and D: wire {WIRE_D} in a {GROOVE_W:.2f} groove (grey), {WALL} mm walls\n"
                 "(widths approximate); black: in a slot under later wire")
    a2.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def summary_text(r):
    lin = r["lin"]
    lines = [
        "Windable Z gradient coil (Examples/halbach_12cm_windable_z.py), replaces the CoilGen contour layout",
        "Magnet frame: x = B0, z = bore. mm, copper at 20 C unless noted.",
        "",
        f"former: inner radius 66, outer radius {RO:g}, length 330",
        f"wire: 14 AWG heavy build, {WIRE_D} over the enamel, {WIRE_BARE} bare; centre radius {A:.2f} (flush)",
        f"grooves {GROOVE_W:.2f} wide (2 x wire), {WALL:.1f} plastic between them: wire centres >= {PITCH:.2f} apart",
        f"bend radius of the centreline >= {BEND_R:.1f} on the surface; smallest 3D bend radius over 4 mm of wire "
        f"{r['rmin']:.1f} (0.3 in = 7.62)",
        f"stream function psi = cos(phi) f(z), sine series of {r['n_basis']} terms on |z| <= {Z_EXT:g}, "
        f"power weight {r['lam']:.2g}",
        f"turns: {r['turns']} per lobe, 4 lobes, each a spiral wound from its centre out",
        f"wire extent along z: {r['xyz'][:,2].min():.1f} to {r['xyz'][:,2].max():.1f} (terminals at z = {Z_TERM:g})",
        f"terminals: start ({r['xyz'][0,0]:.1f}, {r['xyz'][0,1]:.1f}, {r['xyz'][0,2]:.1f}), "
        f"end ({r['xyz'][-1,0]:.1f}, {r['xyz'][-1,1]:.1f}, {r['xyz'][-1,2]:.1f}), "
        f"{np.linalg.norm(r['xyz'][0]-r['xyz'][-1]):.1f} apart",
        f"stacking: where two wires come within {STACK_D:g} of each other, the one wound first lies in a slot",
        f"  (centre {LEAD_DEPTH} below the surface, slot {SLOT_DEPTH:.2f} deep) and the later one goes over it "
        f"{LIFT} proud;",
        f"  depth changes ramp over {RAMP:g} mm, or over the whole gap between a slot and a crossing where that is "
        f"shorter",
        f"  (the leads under their lobes, the bus under T2, and short stretches where a lobe steps onto the bus)",
        f"wire length {r['length']:.2f} m (+ leads to the amplifier)",
        f"efficiency {r['g']:.3f} mT/m/A, {r['per_sqrtW']:.2f} mT/m per sqrt(W)",
        f"R {r['r20']:.3f} ohm at 20 C, {r['r80']:.3f} ohm at 80 C, L {r.get('L', float('nan'))*1e6:.0f} uH",
        f"closest approach of wire parts side by side: {r.get('min_plane', float('nan')):.2f} centre to centre "
        f"(>= {STACK_D:g}); {r.get('merged', float('nan')):.0f} mm of wire is closer than a groove width to a",
        f"  neighbour and shares a widened groove with it (beside the lead crossings, and where a lobe steps onto "
        f"the bus)",
        f"wire on wire in 3D {r.get('min_3d', float('nan')):.2f} (>= {WIRE_D} wanted)",
        f"crossings in the wrong order (wire under wire already wound): {r.get('bad_order', -1)}",
        "max nonlinearity max|Bx - G z| / (G R) on spheres of diameter 60 80 100 110 120 mm, %:",
        f"  {fmt_lin(lin)}",
    ]
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sweep", action="store_true")
    ap.add_argument("--lam", type=float, default=LAM)
    args = ap.parse_args()
    if args.sweep:
        sweep([1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 1e-1, 3e-1, 1.0, 3.0])
        return
    lam = args.lam
    r = design(lam, full=True)
    print(summary_text(r))
    write_csv(r, OUT / "wire_paths" / "Z_wire_path.csv")
    (OUT / "windable_z_summary.txt").write_text(summary_text(r) + "\n")
    plot(r, OUT / "figures" / "Z_windable_unrolled.png")


if __name__ == "__main__":
    main()
