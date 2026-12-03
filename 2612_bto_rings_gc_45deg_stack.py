"""BTO chip: grating-coupled ring sweep (2 x 2 identical sets) and a stack of 45 deg, 10 mm
straight waveguides with 0 deg edge-coupled input/output.

Rings: widths RING_WIDTHS x gaps RING_GAPS per set (one device per pair), ring radius RING_RADIUS
(centreline), BUS_WIDTH bus under the ring, a fixed focusing grating coupler at each bus end.
Sets sit on a SET_PITCH grid. Stack: STACK_WIDTHS, each a 10 mm straight at 45 deg between two
concentric bends (inner radius >= MIN_BEND_RADIUS), STACK_PITCH apart everywhere, with ~2.5 mm 0 deg
straights; the output ends at the right chip edge, the input at the dicing line to the ring sets.
Dies, markers, logos, QR codes and labels follow gds/2607_loss.gds (see the house-style note below).
Needs only the bundled gdsio_min.py.  Run from the Cading root:
    python 2612_bto_rings_gc_45deg_stack.py
"""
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
OUTLINE, LABEL, WG = (0, 0), (1, 0), (10, 0)

CHIP = (20000.0, 10000.0)               # um, x by y, centred on the origin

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

# 2607_loss house style (gds/2607_loss.gds): every die is a filled rectangle on layer 0, with a
# calipermarker (arm 100, width 2, on wg) 200 um in from each corner and the cal / mj logos on the
# label layer; QR codes are 5 um hatched pixels on the label layer with a '__qr__' TEXT (1, 1); the
# device label is a TEXT on (10, 1). Payload = the 2607 one ('<pattern>\nn=\ns=\nd=\nv=3', ECC H)
# followed by the position and the ring parameters.
PATTERN = '2612_bto'
QR_PIXEL = 5.0
QR_OFFSET = (300.0, 175.0)              # QR centre from the device origin (bus centre): beside the ring
RING_DIE = (3000.0, 3000.0)             # one die per ring set, centred on the set
DIE_MARKER_INSET = 200.0
LOGO_X = 1250.0                         # cal / mj logos at (LOGO_X, +-LOGO_Y) in a ring die
LOGO_Y = 350.0
STACK_QR_XY = (2500.0, 2500.0)
STYLE_GDS = ROOT / 'gds' / '2607_loss.gds'
LABEL_TEXT = (10, 1)
QR_TEXT = (1, 1)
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


def rect(cx, cy, w, h):
    return [(cx - w / 2, cy - h / 2), (cx + w / 2, cy - h / 2), (cx + w / 2, cy + h / 2), (cx - w / 2, cy + h / 2)]


def ref(name, x=0.0, y=0.0):
    return dict(name=name, xy=(um(x), um(y)), angle=0, mag=1.0, reflect=False)


def qr_modules(text):
    """Module matrix (True = dark) of `text`, ECC H as in the 2607 codes, quiet zone dropped."""
    p = cv2.QRCodeEncoder.Params()
    p.correction_level = cv2.QRCodeEncoder_CORRECT_LEVEL_H
    m = cv2.QRCodeEncoder.create(p).encode(text) == 0
    r = np.argwhere(m).min(0)[0]
    return m[r:m.shape[0] - r, r:m.shape[0] - r]


def qr_payload(n, extra):
    d = 0
    while True:
        text = '%s\nn=%d\ns=%g\nd=%d\nv=3\n%s' % (PATTERN, n, QR_PIXEL, d, extra)
        size = len(qr_modules(text))
        if size == d:
            return text, size
        d = size


def qr_cell(lib, n, extra):
    """2607-style QR cell: a hatched pixel per dark module, centred on the cell origin."""
    text, d = qr_payload(n, extra)
    c = Cell('qrcode_%s_n%d_s5_d%d_v3' % (PATTERN, n, d))
    c.texts.append((QR_TEXT[0], QR_TEXT[1], (0, 0), '__qr__\n' + text, 1.0))
    m = qr_modules(text)
    for r, k in np.argwhere(m):
        c.refs.append(ref('pixel_S5_Llabel_PThatch', (k - (d - 1) / 2) * QR_PIXEL, ((d - 1) / 2 - r) * QR_PIXEL))
    lib.add(c)
    return c.name, text, d * QR_PIXEL


def style_cells(lib):
    """Pixel, calipermarker and logo cells copied from the 2607_loss layout."""
    src = Library.read(str(STYLE_GDS))
    names = ['pixel_S5_Llabel_PThatch', 'get_cal_W100_Llabel', 'get_mj_W150_Llabel',
             'calipermarker_AL100_AW2_NNNone_Lwg_LNone']
    names += sorted({r['name'] for r in src.cells[names[-1]].refs})
    for n in names:
        c = Cell(n)
        c.polygons, c.texts = list(src.cells[n].polygons), list(src.cells[n].texts)
        c.refs = [dict(r) for r in src.cells[n].refs]
        lib.add(c)


def die(lib, name, x0, y0, x1, y1):
    """Filled outline on layer 0 and a calipermarker DIE_MARKER_INSET in from each corner."""
    c = Cell(name)
    c.polygons.append((OUTLINE[0], OUTLINE[1], poly([(x0, y0), (x1, y0), (x1, y1), (x0, y1)])))
    for x in (x0 + DIE_MARKER_INSET, x1 - DIE_MARKER_INSET):
        for y in (y0 + DIE_MARKER_INSET, y1 - DIE_MARKER_INSET):
            c.refs.append(ref('calipermarker_AL100_AW2_NNNone_Lwg_LNone', x, y))
    lib.add(c)
    return name


def main():
    lib = Library('LIB')
    style_cells(lib)
    top = Cell('BTO_RINGS_GC_45DEG_STACK')
    report = dict(chip_um=list(CHIP), ring_sets=[], stack=[], qr_codes=[])
    nx, ny = len(RING_WIDTHS), len(RING_GAPS)

    # ring device cells, one per (width, gap), shared by the four sets
    dev = {}
    for i, w in enumerate(RING_WIDTHS):
        for j, g in enumerate(RING_GAPS):
            c = Cell('RING_W%s_G%s' % (str(w).replace('.', 'p'), str(g).replace('.', 'p')))
            shapes, cy = ring_device(w, g)
            c.polygons += [(WG[0], WG[1], poly(p)) for p in shapes]
            n = i * ny + j
            c.texts.append((LABEL_TEXT[0], LABEL_TEXT[1], (um(-BUS_LENGTH / 2), 0),
                            '%s\ndev=%d\ngap=%.3f\nwidth=%.3f' % (PATTERN, n, g, w), 1.0))
            lib.add(c)
            dev[(i, j)] = (c.name, cy, (i - (nx - 1) / 2) * DEVICE_PITCH[0],
                           (j - (ny - 1) / 2) * DEVICE_PITCH[1] - RING_RADIUS / 2)
    set_cell = Cell('RING_SET')
    set_cell.refs = [ref(name, x, y) for name, _, x, y in dev.values()]
    set_cell.refs += [ref('get_cal_W100_Llabel', LOGO_X, LOGO_Y), ref('get_mj_W150_Llabel', LOGO_X, -LOGO_Y)]
    lib.add(set_cell)

    qn = 0
    for si in range(2):
        for sj in range(2):
            sx, sy = SETS_ORIGIN[0] + si * SET_PITCH, SETS_ORIGIN[1] + sj * SET_PITCH
            top.refs.append(ref('RING_SET', sx, sy))
            top.refs.append(ref(die(lib, 'DIE_RING_SET%d%d' % (si, sj), sx - RING_DIE[0] / 2, sy - RING_DIE[1] / 2,
                                    sx + RING_DIE[0] / 2, sy + RING_DIE[1] / 2)))
            report['ring_sets'].append(dict(set=[si, sj], centre_um=[sx, sy], die_um=list(RING_DIE)))
            for (i, j), (_, cy, x, y) in dev.items():
                qn += 1
                w, g = RING_WIDTHS[i], RING_GAPS[j]
                rx, ry = sx + x, sy + y + cy
                name, text, size = qr_cell(lib, qn, 'set=%d,%d\ndev=%d\nx=%.0f\ny=%.0f\nR=%g\nw=%g\ng=%g\nbw=%g'
                                          % (si, sj, i * ny + j, rx, ry, RING_RADIUS, w, g, BUS_WIDTH))
                qx, qy = sx + x + QR_OFFSET[0], sy + y + QR_OFFSET[1]
                top.refs.append(ref(name, qx, qy))
                report['qr_codes'].append(dict(payload=text, centre_um=[qx, qy], size_um=size, ring_centre_um=[rx, ry]))

    # 45 deg stack, on its own die from the input ends to the right chip edge
    stack = Cell('STACK_45DEG')
    n = len(STACK_WIDTHS)
    for k, w in enumerate(STACK_WIDTHS):
        off = (k - (n - 1) / 2) * STACK_PITCH
        line, rc = stack_line(off)
        stack.polygons.append((WG[0], WG[1], poly(path_polygon(line, w))))
        stack.texts.append((LABEL_TEXT[0], LABEL_TEXT[1], (um(line[0][0]), um(line[0][1])),
                            '%s\nstack=%d\nwidth=%.3f' % (PATTERN, k, w), 1.0))
        report['stack'].append(dict(width_um=w, offset_um=off, input_xy_um=[round(line[0][0], 3), round(line[0][1], 3)],
                                    output_y_um=round(line[-1][1], 3), bend_radii_um=[rc - off, rc + off]))
    lib.add(stack)
    top.refs.append(ref('STACK_45DEG'))
    x_in = report['stack'][0]['input_xy_um'][0]
    top.refs.append(ref(die(lib, 'DIE_STACK', x_in, -CHIP[1] / 2, CHIP[0] / 2, CHIP[1] / 2)))
    qn += 1
    name, text, size = qr_cell(lib, qn, 'stack\nx=%.0f\ny=%.0f\nw=%s\npitch=%g\nL45=%g' % (
        x_in, report['stack'][len(STACK_WIDTHS) // 2]['input_xy_um'][1],
        ','.join('%g' % w for w in STACK_WIDTHS), STACK_PITCH, DIAGONAL_LENGTH))
    top.refs.append(ref(name, *STACK_QR_XY))
    report['qr_codes'].append(dict(payload=text, centre_um=list(STACK_QR_XY), size_um=size))
    top.refs += [ref('get_cal_W100_Llabel', STACK_QR_XY[0], STACK_QR_XY[1] + 300),
                 ref('get_mj_W150_Llabel', STACK_QR_XY[0], STACK_QR_XY[1] - 300)]

    lib.add(top)
    lib.write(str(OUTPUT))
    report.update(ring_widths_um=list(RING_WIDTHS), ring_gaps_um=list(RING_GAPS), ring_radius_um=RING_RADIUS,
                  bus_width_um=BUS_WIDTH, bus_length_um=BUS_LENGTH, device_pitch_um=list(DEVICE_PITCH),
                  set_pitch_um=SET_PITCH, grating=dict(period_um=GC_PERIOD, teeth=GC_TEETH, fill=GC_FILL,
                                                       taper_length_um=GC_TAPER_LENGTH, angle_deg=GC_ANGLE),
                  stack_pitch_um=STACK_PITCH, diagonal_length_um=DIAGONAL_LENGTH,
                  layers=dict(outline=OUTLINE, label=LABEL, wg=WG, label_text=LABEL_TEXT, qr_text=QR_TEXT))
    OUTPUT.with_suffix('.json').write_text(json.dumps(report, indent=2))
    print('wrote', OUTPUT)


if __name__ == '__main__':
    main()
