"""Copy the square launch pads (350 x 350 um metal1 squares) of the 2608 HARQ single-pad layout to a
second layer for the pad opening / extra deposition, and write a copy of the GDS with only those
BOUNDARY records inserted (every other byte unchanged).

usage (from the Cading root):
    python 2612_harq_pad_opening_layer.py [IN.gds OUT.gds]
defaults: gds/2608_harq_duv_single_pad.gds -> gds/2608_harq_duv_single_pad_pad_opening.gds
"""
import struct
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from gdsio_min import Library  # noqa: E402

SRC_LAYER, NEW_LAYER = (20, 0), (21, 0)     # metal1 -> metal2 (layers.py)
PAD_SIZE = 350.0                             # um, square launch pad side
TOL = 0.01                                   # um


def square_pads(lib):
    """{cell: [polygon]} of the axis-aligned PAD_SIZE squares on SRC_LAYER, in DBU as stored."""
    out = {}
    for name, c in lib.cells.items():
        for l, d, p in c.polygons:
            xs, ys = [x for x, _ in p], [y for _, y in p]
            if ((l, d) == SRC_LAYER and len(set(p)) == 4 and len(set(xs)) == 2 and len(set(ys)) == 2
                    and abs((max(xs) - min(xs)) / 1000 - PAD_SIZE) < TOL and abs((max(ys) - min(ys)) / 1000 - PAD_SIZE) < TOL):
                out.setdefault(name, []).append(p)
    return out


def insert_boundaries(data, cell, polys):
    i, cur = 0, None
    while i < len(data):
        ln, rt, dt = struct.unpack('>HBB', data[i:i + 4])
        if rt == 0x06:
            cur = data[i + 4:i + ln].rstrip(b'\x00').decode()
        if rt == 0x07 and cur == cell:
            break
        i += ln
    recs = bytearray()
    for p in polys:
        pts = list(p) + ([p[0]] if p[0] != p[-1] else [])
        recs += struct.pack('>HBB', 4, 0x08, 0x00)
        recs += struct.pack('>HBBh', 6, 0x0D, 0x02, NEW_LAYER[0])
        recs += struct.pack('>HBBh', 6, 0x0E, 0x02, NEW_LAYER[1])
        recs += struct.pack('>HBB', 4 + 8 * len(pts), 0x10, 0x03) + struct.pack('>%di' % (2 * len(pts)), *[v for q in pts for v in q])
        recs += struct.pack('>HBB', 4, 0x11, 0x00)
    return data[:i] + bytes(recs) + data[i:]


if __name__ == '__main__':
    src, dst = sys.argv[1:3] if len(sys.argv) > 2 else (
        ROOT / 'gds' / '2608_harq_duv_single_pad.gds', ROOT / 'gds' / '2608_harq_duv_single_pad_pad_opening.gds')
    pads = square_pads(Library.read(str(src)))
    data = open(src, 'rb').read()
    for cell, polys in pads.items():
        data = insert_boundaries(data, cell, polys)
        print('%s: %d pads copied to layer %d/%d' % (cell, len(polys), *NEW_LAYER))
    open(dst, 'wb').write(data)
