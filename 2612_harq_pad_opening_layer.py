"""Pad-opening / extra-deposition layer for the 2608 HARQ single-pad layout: the square launch pads
(350 x 350 um metal1 squares) shrunk by LAUNCH_PAD_INSET per side, plus a UBEND_PAD square on both grounds at every
waveguide U bend: one on the electrode inside the U, one on the ground block just outside it,
centred between the outermost U rail and the block edge. Also adds GROUND_LINES on the same layer and a
copy of the whole device COPY_SHIFT_Y up. Writes a copy of the GDS with only those
BOUNDARY records inserted (every other byte unchanged).

usage (from the Cading root):
    python 2612_harq_pad_opening_layer.py [IN.gds OUT.gds]
defaults: gds/2608_harq_duv_single_pad.gds -> gds/2608_harq_duv_single_pad_pad_opening.gds
"""
import struct

import numpy as np
from matplotlib.path import Path as MPath
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from gdsio_min import Library  # noqa: E402

SRC_LAYER, NEW_LAYER = (20, 0), (21, 0)     # metal1 -> metal2 (layers.py)
PAD_SIZE = 350.0                             # um, square launch pad side (metal1)
LAUNCH_PAD_INSET = 25.0                      # um per side: opening on the launch pads = 300 x 300 um
TOL = 0.01                                   # um
UBEND_PAD = 100.0                            # um, bond pads at the U bends
# ground lines on NEW_LAYER (with the pad openings): (y, x0, x1, width) in um, from the electrode inside a
# U bend on one side to the ground block on the other (>= 15 um into the metal at both ends over the full
# width; nothing else in between). The +1170 line is 60 um wide so its block end stays below the block's
# top edge (y = 1200).
GROUND_LINES = [(-600.0, -2960.0, 3130.0, 80.0), (600.0, -3130.0, 2960.0, 80.0),
                (-1200.0, -3130.0, 2960.0, 80.0), (1170.0, -3000.0, 3130.0, 60.0)]
# a second copy of the whole device cell, shifted in y (um), placed next to the first in PARENT
COPY_PARENT, COPY_CHILD = '2608_harq', 'S500_Qe10000__layer=metal1__width=10000__height=3500'
COPY_SHIFT_Y = 5000.0


def square_pads(lib):
    """{cell: [polygon in DBU]}: the axis-aligned PAD_SIZE squares on SRC_LAYER, inset by LAUNCH_PAD_INSET."""
    out = {}
    for name, c in lib.cells.items():
        for l, d, p in c.polygons:
            xs, ys = [x for x, _ in p], [y for _, y in p]
            if ((l, d) == SRC_LAYER and len(set(p)) == 4 and len(set(xs)) == 2 and len(set(ys)) == 2
                    and abs((max(xs) - min(xs)) / 1000 - PAD_SIZE) < TOL and abs((max(ys) - min(ys)) / 1000 - PAD_SIZE) < TOL):
                i = int(round(LAUNCH_PAD_INSET * 1000))
                x0, x1, y0, y1 = min(xs) + i, max(xs) - i, min(ys) + i, max(ys) - i
                out.setdefault(name, []).append([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
    return out


def _clearance(sq, poly):
    """Smallest distance from the square's outline (sampled) to the polygon's outline."""
    a, b = poly, np.roll(poly, -1, 0)
    ab = b - a
    L = (ab ** 2).sum(1) + 1e-12
    t = np.linspace(0, 1, 21)[:, None]
    pts = np.vstack([sq[k] + (sq[(k + 1) % 4] - sq[k]) * t for k in range(4)])
    return min(np.hypot(*(a + np.clip(((q - a) * ab).sum(1) / L, 0, 1)[:, None] * ab - q).T).min() for q in pts)


def _square(cx, cy, s=UBEND_PAD):
    h = s / 2
    return np.array([(cx - h, cy - h), (cx + h, cy - h), (cx + h, cy + h), (cx - h, cy + h)])


def ubend_pads(lib):
    """{cell: [polygon in DBU]}: two UBEND_PAD squares per U bend, and a report per bend."""
    out, report = {}, []
    for name, c in lib.cells.items():
        P = [np.array(p) / 1000 for l, d, p in c.polygons if (l, d) == SRC_LAYER]
        # the electrode inside each U: a ~264 x 170 um rounded shape
        for E in [p for p in P if 250 < np.ptp(p[:, 0]) < 280 and 160 < np.ptp(p[:, 1]) < 180]:
            yc, sd = E[:, 1].mean(), (1 if E[:, 0].mean() > 0 else -1)
            xs = np.linspace(E[:, 0].min() + UBEND_PAD / 2, E[:, 0].max() - UBEND_PAD / 2, 121)
            xi = max(xs, key=lambda x: _clearance(_square(x, yc), E)
                     if MPath(E).contains_points(_square(x, yc)).all() else -1)
            rails = [p for p in P if np.ptp(p[:, 0]) > 300 and np.ptp(p[:, 1]) < 300 and abs(p[:, 1].mean() - yc) < 5]
            rx = max(p[:, 0].max() for p in rails) if sd > 0 else min(p[:, 0].min() for p in rails)
            B = max([p for p in P if np.ptp(p[:, 1]) > 500 and MPath(p).contains_point((rx + sd * 20, yc))],
                    key=lambda p: np.ptp(p[:, 1]))
            x = rx + sd * 20
            while MPath(B).contains_point((x, yc)):
                x += sd * 0.5
            xo = (rx + x - sd * 0.5) / 2
            sqi, sqo = _square(xi, yc), _square(xo, yc)
            assert MPath(E).contains_points(sqi).all() and MPath(B).contains_points(sqo).all()
            report.append(dict(cell=name, y=round(yc, 3), inner_x=round(float(xi), 3), outer_x=round(xo, 3),
                               inner_clearance=round(_clearance(sqi, E), 1),
                               outer_clearance=round(min([_clearance(sqo, B)] + [_clearance(sqo, r) for r in rails]), 1)))
            out.setdefault(name, []).extend([[(int(round(u * 1000)), int(round(v * 1000))) for u, v in q] for q in (sqi, sqo)])
    return out, report


def _endstr(data, cell):
    i, cur = 0, None
    while i < len(data):
        ln, rt, dt = struct.unpack('>HBB', data[i:i + 4])
        if rt == 0x06:
            cur = data[i + 4:i + ln].rstrip(b'\x00').decode()
        if rt == 0x07 and cur == cell:
            return i
        i += ln
    raise KeyError(cell)


def insert_sref(data, parent, child, x, y):
    i = _endstr(data, parent)
    name = child.encode() + (b'\x00' if len(child) % 2 else b'')
    rec = (struct.pack('>HBB', 4, 0x0A, 0x00) + struct.pack('>HBB', 4 + len(name), 0x12, 0x06) + name
           + struct.pack('>HBBii', 12, 0x10, 0x03, int(round(x * 1000)), int(round(y * 1000)))
           + struct.pack('>HBB', 4, 0x11, 0x00))
    return data[:i] + rec + data[i:]


def insert_boundaries(data, cell, polys, layer=NEW_LAYER):
    i = _endstr(data, cell)
    recs = bytearray()
    for p in polys:
        pts = list(p) + ([p[0]] if p[0] != p[-1] else [])
        recs += struct.pack('>HBB', 4, 0x08, 0x00)
        recs += struct.pack('>HBBh', 6, 0x0D, 0x02, layer[0])
        recs += struct.pack('>HBBh', 6, 0x0E, 0x02, layer[1])
        recs += struct.pack('>HBB', 4 + 8 * len(pts), 0x10, 0x03) + struct.pack('>%di' % (2 * len(pts)), *[v for q in pts for v in q])
        recs += struct.pack('>HBB', 4, 0x11, 0x00)
    return data[:i] + bytes(recs) + data[i:]


if __name__ == '__main__':
    src, dst = sys.argv[1:3] if len(sys.argv) > 2 else (
        ROOT / 'gds' / '2608_harq_duv_single_pad.gds', ROOT / 'gds' / '2608_harq_duv_single_pad_pad_opening.gds')
    lib = Library.read(str(src))
    pads = square_pads(lib)
    ub, report = ubend_pads(lib)
    data = open(src, 'rb').read()
    for cell in sorted(set(pads) | set(ub)):
        data = insert_boundaries(data, cell, pads.get(cell, []) + ub.get(cell, []))
        print('%s: %d launch pads + %d U-bend pads (%d bends) on layer %d/%d'
              % (cell, len(pads.get(cell, [])), len(ub.get(cell, [])), len(ub.get(cell, [])) // 2, *NEW_LAYER))
    lines = [[(int(round(x * 1000)), int(round(v * 1000))) for x, v in ((x0, y - w / 2), (x1, y - w / 2), (x1, y + w / 2), (x0, y + w / 2))]
             for y, x0, x1, w in GROUND_LINES]
    data = insert_boundaries(data, 'Unnamed_7589', lines)
    print('Unnamed_7589: %d ground lines on layer %d/%d' % (len(lines), *NEW_LAYER))
    ref = next(r for r in lib.cells[COPY_PARENT].refs if r['name'] == COPY_CHILD)
    cx, cy = ref['xy'][0] / 1000, ref['xy'][1] / 1000 + COPY_SHIFT_Y
    data = insert_sref(data, COPY_PARENT, COPY_CHILD, cx, cy)
    print('%s: copy of %s at (%g, %g) um' % (COPY_PARENT, COPY_CHILD, cx, cy))
    for r in report:
        print('  U bend y=%8.1f: pads at x=%8.1f / %8.1f, clearance %.1f / %.1f um'
              % (r['y'], r['inner_x'], r['outer_x'], r['inner_clearance'], r['outer_clearance']))
    open(dst, 'wb').write(data)
