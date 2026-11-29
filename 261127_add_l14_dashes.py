"""Add Layer-14 dashes along every Layer-10 edge of one cell (the 2607_loss pattern) and write a
copy of the GDS with only those BOUNDARY records inserted (every other byte unchanged).

Dashes: DASH_LENGTH x DASH_WIDTH, PERIOD apart along the outline, GAP from the nearest Layer-10 edge;
dashes that cannot keep GAP from every Layer-10 shape, or MIN_DASH_GAP from another dash, are left out.

usage (from the Cading root):
    python 261127_add_l14_dashes.py [IN.gds OUT.gds CELL]
defaults: gds/261127_LN_Si_loss.gds -> gds/261127_LN_Si_loss_L14.gds, cell Unnamed_31151
"""
import math
import struct
import sys

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage
import contourpy

from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from gdsio_min import Library  # noqa: E402

DASH_LENGTH = 12.0      # um, along the waveguide
DASH_WIDTH = 2.0        # um, across
PERIOD = 20.0           # um, centre to centre along the outline
GAP = 3.5               # um, dash edge to nearest Layer-10 edge
MIN_DASH_GAP = 1.0      # um, between two dashes
SRC_LAYER, NEW_LAYER = (10, 0), (14, 0)
PX = 0.25               # um raster for tracing the offset outline (the gap itself is set exactly)
TILE = 1000.0           # um tile core; margin below keeps outlines whole near tile edges
MARGIN = 20.0


# --- exact rectangle-to-segment distance
def rect_corners(c, t, hl, hw):
    n = np.array([-t[1], t[0]])
    return np.array([c + t * hl + n * hw, c - t * hl + n * hw, c - t * hl - n * hw, c + t * hl - n * hw])

def _pt_seg(P, A, B):
    # P (k,2) points vs segments A,B (m,2): (k,m) distances
    AB = B - A
    L2 = (AB ** 2).sum(1)
    L2[L2 == 0] = 1e-30
    t = (((P[:, None, :] - A[None]) * AB[None]).sum(2) / L2[None]).clip(0, 1)
    proj = A[None] + t[..., None] * AB[None]
    return np.sqrt(((P[:, None, :] - proj) ** 2).sum(2))

def _cross(o, a, b):
    return (a[..., 0] - o[..., 0]) * (b[..., 1] - o[..., 1]) - (a[..., 1] - o[..., 1]) * (b[..., 0] - o[..., 0])

def rect_seg_dist(c, t, hl, hw, A, B):
    """Minimum distance from the rectangle to segments A->B (0 if touching/overlapping)."""
    if len(A) == 0:
        return np.inf
    n = np.array([-t[1], t[0]])
    R = rect_corners(c, t, hl, hw)
    # segment endpoints to rectangle
    out = np.inf
    for P in (A, B):
        u = (P - c) @ t
        v = (P - c) @ n
        out = min(out, np.hypot(np.maximum(np.abs(u) - hl, 0), np.maximum(np.abs(v) - hw, 0)).min())
    # rectangle corners to segments
    out = min(out, _pt_seg(R, A, B).min())
    if out > 0:
        # proper crossings of rectangle edges with segments
        for k in range(4):
            p, q = R[k][None], R[(k + 1) % 4][None]
            d1 = _cross(p, q, A); d2 = _cross(p, q, B); d3 = _cross(A, B, p); d4 = _cross(A, B, q)
            if np.any((d1 * d2 < 0) & (d3 * d4 < 0)):
                return 0.0
    return float(out)


def l10_polygons(lib, cell):
    polys = [np.array(p, float) / 1000 for l, d, p in lib.cells[cell].polygons if (l, d) == SRC_LAYER]
    assert polys, 'no Layer-10 shapes in %s' % cell
    return polys


class Edges:
    """Layer-10 polygon edges in a bucket grid for exact distance queries."""
    def __init__(self, polys, cell=20.0):
        A = np.vstack(polys)
        B = np.vstack([np.roll(p, -1, 0) for p in polys])
        self.A, self.B, self.cell = A, B, cell
        lo = np.minimum(A, B); hi = np.maximum(A, B)
        self.grid = {}
        for k, (a, b) in enumerate(zip(lo, hi)):
            for i in range(int(a[0] // cell), int(b[0] // cell) + 1):
                for j in range(int(a[1] // cell), int(b[1] // cell) + 1):
                    self.grid.setdefault((i, j), []).append(k)

    def near(self, c, r):
        s = set()
        for i in range(int((c[0] - r) // self.cell), int((c[0] + r) // self.cell) + 1):
            for j in range(int((c[1] - r) // self.cell), int((c[1] + r) // self.cell) + 1):
                s.update(self.grid.get((i, j), ()))
        idx = np.fromiter(s, int)
        return self.A[idx], self.B[idx]

    def dist(self, c, t):
        A, B = self.near(c, DASH_LENGTH / 2 + GAP + 5)
        return rect_seg_dist(c, t, DASH_LENGTH / 2, DASH_WIDTH / 2, A, B)


def candidates(polys):
    """Dash centres and tangents along the outline DASH_WIDTH/2 + GAP away from Layer 10."""
    allb = np.array([[p[:, 0].min(), p[:, 1].min(), p[:, 0].max(), p[:, 1].max()] for p in polys])
    x0, y0 = allb[:, 0].min() - MARGIN, allb[:, 1].min() - MARGIN
    x1, y1 = allb[:, 2].max() + MARGIN, allb[:, 3].max() + MARGIN
    level = GAP + DASH_WIDTH / 2
    out = []
    for tx in np.arange(x0, x1, TILE):
        for ty in np.arange(y0, y1, TILE):
            core = (tx, ty, min(tx + TILE, x1), min(ty + TILE, y1))
            ox, oy = tx - MARGIN, ty - MARGIN
            nx = int(math.ceil((core[2] - tx + 2 * MARGIN) / PX)); ny = int(math.ceil((core[3] - ty + 2 * MARGIN) / PX))
            sel = [p for p, b in zip(polys, allb)
                   if b[2] >= ox and b[0] <= ox + nx * PX and b[3] >= oy and b[1] <= oy + ny * PX]
            if not sel:
                continue
            img = Image.new('1', (nx, ny), 0)
            dr = ImageDraw.Draw(img)
            for p in sel:
                dr.polygon([((x - ox) / PX, (y - oy) / PX) for x, y in p], fill=1)
            mask = np.array(img, bool)
            dist = ndimage.distance_transform_edt(~mask) * PX
            gx = ox + (np.arange(nx) + 0.5) * PX
            gy = oy + (np.arange(ny) + 0.5) * PX
            for line in contourpy.contour_generator(gx, gy, dist).lines(level):
                if len(line) < 3:
                    continue
                seg = np.diff(line, axis=0)
                s = np.concatenate([[0], np.cumsum(np.hypot(seg[:, 0], seg[:, 1]))])
                for sk in np.arange(PERIOD / 2, s[-1] - DASH_LENGTH / 2, PERIOD):
                    c = np.array([np.interp(sk, s, line[:, 0]), np.interp(sk, s, line[:, 1])])
                    if not (core[0] <= c[0] < core[2] and core[1] <= c[1] < core[3]):
                        continue
                    a = np.array([np.interp(sk - DASH_LENGTH / 2, s, line[:, k]) for k in (0, 1)])
                    b = np.array([np.interp(sk + DASH_LENGTH / 2, s, line[:, k]) for k in (0, 1)])
                    t = (b - a) / np.linalg.norm(b - a)
                    out.append((c, t))
    return out


def place(cands, edges):
    """Set each dash exactly GAP from Layer 10 (moving across the dash), drop those that cannot fit."""
    kept, grid = [], {}
    for c, t in cands:
        n = np.array([-t[1], t[0]])
        if edges.dist(c + 0.2 * n, t) < edges.dist(c - 0.2 * n, t):
            n = -n                                         # n points away from the nearest Layer 10
        for _ in range(6):
            d = edges.dist(c, t)
            if abs(d - GAP) < 1e-4:
                break
            c = c + (GAP - d) * n
        if abs(edges.dist(c, t) - GAP) > 1e-3:
            continue                                       # squeezed between two Layer-10 shapes
        key = (int(c[0] // 30), int(c[1] // 30))
        R = rect_corners(c, t, DASH_LENGTH / 2, DASH_WIDTH / 2)
        clash = False
        for i in (key[0] - 1, key[0], key[0] + 1):
            for j in (key[1] - 1, key[1], key[1] + 1):
                for c2, t2 in grid.get((i, j), ()):
                    R2 = rect_corners(c2, t2, DASH_LENGTH / 2, DASH_WIDTH / 2)
                    if rect_seg_dist(c, t, DASH_LENGTH / 2, DASH_WIDTH / 2, R2, np.roll(R2, -1, 0)) < MIN_DASH_GAP:
                        clash = True
        if clash:
            continue
        grid.setdefault(key, []).append((c, t))
        kept.append(R)
    return kept


def insert_boundaries(src, dst, cell, rects):
    data = open(src, 'rb').read()
    i, cur, pos = 0, None, None
    while i < len(data):
        ln, rt, dt = struct.unpack('>HBB', data[i:i + 4])
        if rt == 0x06:
            cur = data[i + 4:i + ln].rstrip(b'\x00').decode()
        if rt == 0x07 and cur == cell:
            pos = i                                         # ENDSTR of the target structure
            break
        i += ln
    assert pos is not None, 'cell %s not found' % cell
    recs = bytearray()
    for R in rects:
        pts = [(int(round(x * 1000)), int(round(y * 1000))) for x, y in R]
        pts.append(pts[0])
        recs += struct.pack('>HBB', 4, 0x08, 0x00)
        recs += struct.pack('>HBBh', 6, 0x0D, 0x02, NEW_LAYER[0])
        recs += struct.pack('>HBBh', 6, 0x0E, 0x02, NEW_LAYER[1])
        recs += struct.pack('>HBB', 4 + 8 * len(pts), 0x10, 0x03) + struct.pack('>%di' % (2 * len(pts)), *[v for p in pts for v in p])
        recs += struct.pack('>HBB', 4, 0x11, 0x00)
    open(dst, 'wb').write(data[:pos] + bytes(recs) + data[pos:])
    return pos, len(recs)


if __name__ == '__main__':
    src, dst, cell = sys.argv[1:4] if len(sys.argv) > 3 else (
        ROOT / 'gds' / '261127_LN_Si_loss.gds', ROOT / 'gds' / '261127_LN_Si_loss_L14.gds', 'Unnamed_31151')
    lib = Library.read(str(src))
    assert not any(l == NEW_LAYER[0] for l, d, p in lib.cells[cell].polygons), 'cell already has Layer 14'
    polys = l10_polygons(lib, cell)
    edges = Edges(polys)
    cands = candidates(polys)
    rects = place(cands, edges)
    pos, n = insert_boundaries(src, dst, cell, rects)
    print('candidates %d, placed %d dashes, inserted %d bytes at %d' % (len(cands), len(rects), n, pos))
