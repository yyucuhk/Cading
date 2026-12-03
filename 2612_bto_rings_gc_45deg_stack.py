"""BTO chip: grating-coupled ring sweep (2 x 2 identical sets) and a stack of 45 deg, 10 mm
straight waveguides with 0 deg edge-coupled input/output.

Rings: widths RING_WIDTHS x gaps RING_GAPS per set (one device per pair), ring radius RING_RADIUS
(centreline), BUS_WIDTH bus under the ring, a fixed focusing grating coupler at each bus end.
Sets sit on a SET_PITCH grid. Stack: STACK_WIDTHS, each a 10 mm straight at 45 deg between two
concentric bends (inner radius >= MIN_BEND_RADIUS), STACK_PITCH apart everywhere, with ~2.5 mm 0 deg
straights; the output ends at the right chip edge, the input at the dicing line to the ring sets. Labels use the stencil font of the 2611 sweep.
Needs only the bundled gdsio_min.py.  Run from the Cading root:
    python 2612_bto_rings_gc_45deg_stack.py
"""
import importlib.util

import cv2
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from gdsio_min import Library, Cell  # noqa: E402

OUTPUT = ROOT / 'gds' / '2612_bto_rings_gc_45deg_stack.gds'

# layers (layers.py: outline, label, globalmarker, wg)
OUTLINE, LABEL, MARKER, WG = (0, 0), (1, 0), (2, 0), (10, 0)

CHIP = (20000.0, 10000.0)               # um, x by y, centred on the origin
OUTLINE_WIDTH = 1.0
MARKER_INSET, MARKER_ARM, MARKER_ARM_WIDTH = 200.0, 150.0, 2.0

# rings
RING_WIDTHS = (1.5, 2.0, 3.0)
RING_GAPS = (0.7, 0.8, 0.9, 1.0, 1.1)   # bus edge to ring edge
RING_RADIUS = 120.0                     # ring centreline
BUS_WIDTH = 0.8
BUS_LENGTH = 400.0                      # straight bus between the two grating tapers
DEVICE_PITCH = (600.0, 350.0)           # x: ring widths, y: gaps
SET_PITCH = 3000.0
SETS_ORIGIN = (-8300.0, -1600.0)        # centre of the lower-left set

# fixed grating coupler (2608_bto_Ian_yue.py settings, no bias)
GC_PERIOD, GC_TEETH, GC_FILL = 1.05, 20, 0.5
GC_TAPER_LENGTH, GC_ANGLE = 20.0, 40.0  # um, full opening angle (deg)

# 45 deg stack
STACK_WIDTHS = (1.0, 1.5, 2.0, 2.5, 3.0)
STACK_PITCH = 170.0
DIAGONAL_LENGTH = 10000.0
MIN_BEND_RADIUS = 120.0
STACK_STRAIGHT_LENGTH = 2500.0          # reference (middle) waveguide: 0 deg input and output straights
STACK_Y_IN = -3670.0                    # reference input height

LABEL_HEIGHT = 20.0

# coordinate QR codes (as add_coordinate_qrcode in the 2608 BTO scripts: scale 4.5 um, label layer),
# one centred inside every ring: pattern, set, device index, ring centre on the chip and ring parameters
QR_PATTERN = '2612BTO'
QR_MODULE = 4.5
ARC_STEP = 0.5                          # um, max chord on arcs

DBU = 1000.0


def um(v):
    return int(round(v * DBU))


def poly(pts):
    return [(um(x), um(y)) for x, y in pts]


def arc(cx, cy, r, a0, a1):
    n = max(2, int(math.ceil(abs(a1 - a0) * r / ARC_STEP)))
    return [(cx + r * math.cos(a0 + (a1 - a0) * k / n), cy + r * math.sin(a0 + (a1 - a0) * k / n))
            for k in range(n + 1)]


def path_polygon(line, width):
    """Polygon of a path [(x, y, heading)] of constant width."""
    h = width / 2
    left = [(x - h * math.sin(a), y + h * math.cos(a)) for x, y, a in line]
    right = [(x + h * math.sin(a), y - h * math.cos(a)) for x, y, a in line]
    return left + right[::-1]


def ring(cx, cy, r, w):
    """Ring as two half annuli (no keyhole)."""
    ro, ri = r + w / 2, r - w / 2
    return [arc(cx, cy, ro, 0, math.pi) + arc(cx, cy, ri, math.pi, 0),
            arc(cx, cy, ro, math.pi, 2 * math.pi) + arc(cx, cy, ri, 2 * math.pi, math.pi)]


def grating(x, y, direction):
    """Focusing grating whose taper starts (BUS_WIDTH wide) at (x, y), opening towards +x or -x."""
    half = math.radians(GC_ANGLE / 2)
    s = 1 if direction > 0 else -1
    a0, a1 = (-half, half) if s > 0 else (math.pi - half, math.pi + half)
    taper = [(x, y - BUS_WIDTH / 2)] + arc(x, y, GC_TAPER_LENGTH, a0, a1) + [(x, y + BUS_WIDTH / 2)]
    if s < 0:
        taper = [(x, y + BUS_WIDTH / 2)] + arc(x, y, GC_TAPER_LENGTH, a0, a1) + [(x, y - BUS_WIDTH / 2)]
    out = [taper]
    for k in range(GC_TEETH):
        r0 = GC_TAPER_LENGTH + GC_PERIOD * (k + 1 - GC_FILL)      # gap first, then the tooth
        r1 = r0 + GC_PERIOD * GC_FILL
        out.append(arc(x, y, r1, a0, a1) + arc(x, y, r0, a1, a0))
    return out


def ring_device(width, gap):
    """Bus along y = 0 from -BUS_LENGTH/2 to +BUS_LENGTH/2, ring above it, gratings at both ends."""
    xb = BUS_LENGTH / 2
    shapes = [path_polygon([(-xb, 0.0, 0.0), (xb, 0.0, 0.0)], BUS_WIDTH)]
    cy = BUS_WIDTH / 2 + gap + width / 2 + RING_RADIUS
    shapes += ring(0.0, cy, RING_RADIUS, width)
    shapes += grating(-xb, 0.0, -1) + grating(xb, 0.0, 1)
    return shapes, cy


def stack_line(offset):
    """Centreline of one stack waveguide: the reference path offset `offset` to its left."""
    rc = MIN_BEND_RADIUS + STACK_PITCH * (len(STACK_WIDTHS) - 1) / 2   # reference bend radius
    q = math.pi / 4
    span = 2 * STACK_STRAIGHT_LENGTH + 2 * rc * math.sin(q) + DIAGONAL_LENGTH * math.cos(q)
    x0, y0 = CHIP[0] / 2 - span, STACK_Y_IN
    pts = [(x0, y0, 0.0)]
    xb = x0 + STACK_STRAIGHT_LENGTH
    pts.append((xb, y0, 0.0))
    q = math.pi / 4
    for k in range(1, 91):                                         # left bend, centre above
        a = q * k / 90
        pts.append((xb + rc * math.sin(a), y0 + rc * (1 - math.cos(a)), a))
    x1, y1, _ = pts[-1]
    x2, y2 = x1 + DIAGONAL_LENGTH * math.cos(q), y1 + DIAGONAL_LENGTH * math.sin(q)
    pts.append((x2, y2, q))
    cx, cy = x2 + rc * math.sin(q), y2 - rc * math.cos(q)       # right bend, centre below
    for k in range(1, 91):
        a = q * (1 - k / 90)
        pts.append((cx - rc * math.sin(a), cy + rc * math.cos(a), a))
    xe, ye, _ = pts[-1]
    pts.append((CHIP[0] / 2, ye, 0.0))
    line = [(x - offset * math.sin(a), y + offset * math.cos(a), a) for x, y, a in pts]
    # densify the bends of the offset path so chords stay <= ARC_STEP
    dense = [line[0]]
    for p, q2 in zip(line, line[1:]):
        if p[2] != q2[2]:
            n = max(1, int(math.ceil(math.hypot(q2[0] - p[0], q2[1] - p[1]) / ARC_STEP)))
            for k in range(1, n):
                t = k / n
                a = p[2] + (q2[2] - p[2]) * t
                # points on the arc through p and q2 with the interpolated heading
                r = math.hypot(q2[0] - p[0], q2[1] - p[1]) / (2 * math.sin(abs(q2[2] - p[2]) / 2))
                sgn = 1 if q2[2] > p[2] else -1
                ccx, ccy = p[0] - sgn * r * math.sin(p[2]), p[1] + sgn * r * math.cos(p[2])
                dense.append((ccx + sgn * r * math.sin(a), ccy - sgn * r * math.cos(a), a))
        dense.append(q2)
    return dense, rc


def qr_polygons(payload, cx, cy):
    """Dark modules of the QR code for `payload` (quiet zone dropped), centred on (cx, cy),
    merged into one rectangle per horizontal run."""
    m = cv2.QRCodeEncoder.create().encode(payload)
    dark = np.argwhere(m == 0)
    r0, c0 = dark.min(0)
    n = m.shape[0] - 2 * r0
    out = []
    for r in range(n):
        row = m[r0 + r, c0:c0 + n] == 0
        c = 0
        while c < n:
            if row[c]:
                e = c
                while e < n and row[e]:
                    e += 1
                x0, x1 = cx + (c - n / 2) * QR_MODULE, cx + (e - n / 2) * QR_MODULE
                y1, y0 = cy - (r - n / 2) * QR_MODULE, cy - (r + 1 - n / 2) * QR_MODULE
                out.append([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])
                c = e
            else:
                c += 1
    return out, n * QR_MODULE


def load_font(height):
    spec = importlib.util.spec_from_file_location('sweep', ROOT / '2611_straight_coupler_taper_sweep.py')
    sweep = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sweep)
    sweep.LABEL_HEIGHT, sweep.LABEL_LINE_WIDTH = height, height / 5     # font strokes are 1/5 of the height
    sweep.LABEL_GAP = height / 10
    glyphs = sweep.extract_glyphs(Library.read(str(sweep.SOURCE_GDS)))
    return lambda text, x, y: sweep.label_polygons(text, glyphs, x, y)


def main():
    text = load_font(LABEL_HEIGHT)
    lib = Library('LIB')
    top = Cell('BTO_RINGS_GC_45DEG_STACK')
    report = dict(chip_um=list(CHIP), ring_sets=[], stack=[])

    # ring device cells, one per (width, gap), reused by the four sets
    dev_cells = {}
    for w in RING_WIDTHS:
        for g in RING_GAPS:
            name = 'RING_W%s_G%s' % (str(w).replace('.', 'p'), str(g).replace('.', 'p'))
            c = Cell(name)
            shapes, cy = ring_device(w, g)
            c.polygons += [(WG[0], WG[1], poly(p)) for p in shapes]
            label = 'W%.1f_%.1f' % (w, g)
            polys, _ = text(label, -BUS_LENGTH / 2, -45.0)
            c.polygons += [(LABEL[0], LABEL[1], p) for p in polys]
            lib.add(c)
            dev_cells[(w, g)] = (name, cy)
    nx, ny = len(RING_WIDTHS), len(RING_GAPS)
    set_cell = Cell('RING_SET')
    for i, w in enumerate(RING_WIDTHS):
        for j, g in enumerate(RING_GAPS):
            x = (i - (nx - 1) / 2) * DEVICE_PITCH[0]
            y = (j - (ny - 1) / 2) * DEVICE_PITCH[1] - RING_RADIUS / 2
            set_cell.refs.append(dict(name=dev_cells[(w, g)][0], xy=(um(x), um(y)), angle=0, mag=1.0, reflect=False))
    lib.add(set_cell)
    report['qr_codes'] = []
    for si in range(2):
        for sj in range(2):
            x, y = SETS_ORIGIN[0] + si * SET_PITCH, SETS_ORIGIN[1] + sj * SET_PITCH
            top.refs.append(dict(name='RING_SET', xy=(um(x), um(y)), angle=0, mag=1.0, reflect=False))
            report['ring_sets'].append(dict(centre_um=[x, y]))
            qr = Cell('QR_SET%d%d' % (si, sj))
            for i, w in enumerate(RING_WIDTHS):
                for j, g in enumerate(RING_GAPS):
                    rx = x + (i - (nx - 1) / 2) * DEVICE_PITCH[0]
                    ry = y + (j - (ny - 1) / 2) * DEVICE_PITCH[1] - RING_RADIUS / 2 + dev_cells[(w, g)][1]
                    payload = '%s S%d%d D%d%d X%.0f Y%.0f R%g W%g G%g B%g' % (
                        QR_PATTERN, si, sj, i, j, rx, ry, RING_RADIUS, w, g, BUS_WIDTH)
                    polys, size = qr_polygons(payload, rx, ry)
                    qr.polygons += [(LABEL[0], LABEL[1], poly(p)) for p in polys]
                    report['qr_codes'].append(dict(payload=payload, centre_um=[rx, ry], size_um=size))
            lib.add(qr)
            top.refs.append(dict(name=qr.name, xy=(0, 0), angle=0, mag=1.0, reflect=False))

    # 45 deg stack
    stack = Cell('STACK_45DEG')
    n = len(STACK_WIDTHS)
    for k, w in enumerate(STACK_WIDTHS):
        off = (k - (n - 1) / 2) * STACK_PITCH
        line, rc = stack_line(off)
        stack.polygons.append((WG[0], WG[1], poly(path_polygon(line, w))))
        polys, _ = text('W%.1f' % w, line[0][0] + 400.0, line[0][1] + 20.0)
        stack.polygons += [(LABEL[0], LABEL[1], p) for p in polys]
        report['stack'].append(dict(width_um=w, offset_um=off, input_y_um=round(line[0][1], 3),
                                    output_y_um=round(line[-1][1], 3), bend_radii_um=[rc - off, rc + off]))
    lib.add(stack)
    top.refs.append(dict(name='STACK_45DEG', xy=(0, 0), angle=0, mag=1.0, reflect=False))

    # outline (four thin rails) and corner crosses
    frame = Cell('OUTLINE_MARKERS')
    hx, hy, t = CHIP[0] / 2, CHIP[1] / 2, OUTLINE_WIDTH
    for x0, y0, x1, y1 in ((-hx, -hy, hx, -hy + t), (-hx, hy - t, hx, hy),
                           (-hx, -hy + t, -hx + t, hy - t), (hx - t, -hy + t, hx, hy - t)):
        frame.polygons.append((OUTLINE[0], OUTLINE[1], poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])))
    a, b = MARKER_ARM / 2, MARKER_ARM_WIDTH / 2
    for sx in (-1, 1):
        for sy in (-1, 1):
            mx, my = sx * (hx - MARKER_INSET), sy * (hy - MARKER_INSET)
            for x0, y0, x1, y1 in ((mx - a, my - b, mx + a, my + b), (mx - b, my - a, mx - b + 2 * b, my - b),
                                   (mx - b, my + b, mx + b, my + a)):
                frame.polygons.append((MARKER[0], MARKER[1], poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])))
    lib.add(frame)
    top.refs.append(dict(name='OUTLINE_MARKERS', xy=(0, 0), angle=0, mag=1.0, reflect=False))
    lib.add(top)
    lib.write(str(OUTPUT))

    report.update(ring_widths_um=list(RING_WIDTHS), ring_gaps_um=list(RING_GAPS), ring_radius_um=RING_RADIUS,
                  bus_width_um=BUS_WIDTH, bus_length_um=BUS_LENGTH, device_pitch_um=list(DEVICE_PITCH),
                  set_pitch_um=SET_PITCH, grating=dict(period_um=GC_PERIOD, teeth=GC_TEETH, fill=GC_FILL,
                                                       taper_length_um=GC_TAPER_LENGTH, angle_deg=GC_ANGLE),
                  stack_pitch_um=STACK_PITCH, diagonal_length_um=DIAGONAL_LENGTH,
                  layers=dict(outline=OUTLINE, label=LABEL, marker=MARKER, wg=WG))
    OUTPUT.with_suffix('.json').write_text(json.dumps(report, indent=2))
    print('wrote', OUTPUT)


if __name__ == '__main__':
    main()
