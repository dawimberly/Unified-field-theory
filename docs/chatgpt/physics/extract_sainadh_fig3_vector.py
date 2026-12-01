#!/usr/bin/env python3
"""Extract Fig. 3 of Sainadh et al., Nature 568, 75 (2019) from the vector
graphics of the accepted manuscript (NSF Public Access Repository,
https://par.nsf.gov/servlets/purl/10094702, PDF page 2), fetched 2026-11-30.

The figure is embedded as vector paths, so marker centres and error-bar end
points are read exactly (to PDF float precision), not pixel-estimated.
Axis calibration from the plotted tick marks:
  left axis: 0 deg at y=191.194 pt, 20 deg at y=60.325 pt (11 ticks, 2 deg step)
  bottom axis: I=0.5 at x=319.559 pt, I=4.0 at x=534.063 pt (0.5 step)
  right axis: 0 as at y=191.194, 140 as at y=62.711 (cross-check 7.13 as/deg)
Usage: python extract_sainadh_fig3_vector.py PDF > data/sainadh2019_fig3_vector.csv
Requires PyMuPDF.
"""
import sys
import pymupdf

Y0, Y20 = 191.194, 60.325
X05, X40 = 319.559, 534.063
deg = lambda y: (Y0 - y) / ((Y0 - Y20) / 20)
inten = lambda x: 0.5 + (x - X05) / ((X40 - X05) / 3.5)


def main(path):
    pg = pymupdf.open(path)[1]
    fills, bars = [], {}
    for d in pg.get_drawings():
        r = d["rect"]
        if not (r.x0 > 300 and r.y1 < 300):
            continue
        f = tuple(round(v, 2) for v in (d.get("fill") or ()))
        c = tuple(round(v, 2) for v in (d.get("color") or ()))
        if f:
            kind = {(0.0, 0.0, 0.0): "exp", (0.9, 0.4, 0.0): "orange", (0.0, 0.4, 0.9): "blue"}.get(f)
            tri = len(d["items"]) == 3
            fills.append((kind + ("_yuk" if tri else ""), (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
        elif len(d["items"]) > 5 and c in [(0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0)]:
            for it in d["items"]:
                p, q = it[1], it[2]
                if abs(p.x - q.x) < 1e-3 and abs(p.y - q.y) > 0.5:   # vertical bar
                    bars.setdefault(c, []).append((p.x, min(p.y, q.y), max(p.y, q.y)))
    # legend markers sit at x~492, y<96; drop them
    fills = [m for m in fills if not (489 < m[1] < 494.5 and m[2] < 97)]
    colmap = {"exp": (0.0, 0.0, 0.0), "orange": (1.0, 0.0, 0.0), "blue": (0.0, 0.0, 1.0),
              "orange_yuk": (1.0, 0.0, 0.0), "blue_yuk": (0.0, 0.0, 1.0)}
    print("series,intensity_1e14Wcm2,offset_deg,err_deg,marker_offset_deg")
    for kind, x, y in sorted(fills, key=lambda m: (m[0], m[1])):
        b = [bb for bb in bars.get(colmap[kind], []) if abs(bb[0] - x) < 0.6 and bb[1] - 3 < y < bb[2] + 3]
        if b:
            _, top, bot = b[0]
            mid = deg((top + bot) / 2); err = (deg(top) - deg(bot)) / 2
        else:
            mid, err = deg(y), float("nan")
        print(f"{kind},{inten(x):.4f},{mid:.4f},{err:.4f},{deg(y):.4f}")


if __name__ == "__main__":
    main(sys.argv[1])
