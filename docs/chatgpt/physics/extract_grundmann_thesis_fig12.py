#!/usr/bin/env python3
"""Extract Fig. 12.4C and Fig. 12.5C of S. Grundmann, PhD thesis, Goethe-Universitaet
Frankfurt (2022), "Nondipolar photoionization of atoms and molecules",
https://www.atom.uni-frankfurt.de/publications/files/Grundmann_Diss_2022.pdf
(fetched 2026-11-30; PDF page index 129 = printed p.124, 132 = printed p.127).

The panels are vector graphics: blue squares (experiment), blue vertical lines
(error bars, "statistical and systematic errors"), red polyline (TDSE of Liang
et al., PRA 104, L021101 (2021)), black polylines (models), blue filled band
(systematic range).  Calibration from the drawn tick marks:
 Fig 12.4C: cos(beta) -1..1 at x=321.72..445.09; cos(alpha0) 0 at y=292.02,
            +0.044 at y=245.91 (ticks every 0.022); right axis tau = cos(a0) R/v_ph
            with R=1.4 au, v_ph=0.027c (caption).
 Fig 12.5C: cos(beta) -1..1 at x=234.92..360.35; cos(alpha0) 0 at y=414.93,
            +0.045 at y=367.41 (ticks every 0.0225); v_ph=0.028c.
Output CSV columns: fig, series, cos_beta, cos_alpha0, err_cos_alpha0
Requires PyMuPDF.
"""
import sys
import pymupdf

PANELS = {
    "12.4C": dict(page=129, x=(321.72, 445.09), y0=292.02, ytop=245.91, vtop=0.044,
                  box=(321.0, 225.0, 446.0, 360.0)),
    "12.5C": dict(page=132, x=(234.92, 360.35), y0=414.93, ytop=367.41, vtop=0.045,
                  box=(234.0, 351.0, 361.0, 479.0)),
}


def main(path):
    doc = pymupdf.open(path)
    print("fig,series,cos_beta,cos_alpha0,err_cos_alpha0")
    for name, P in PANELS.items():
        pg = doc[P["page"]]
        X = lambda x: -1 + 2 * (x - P["x"][0]) / (P["x"][1] - P["x"][0])
        Y = lambda y: (P["y0"] - y) / (P["y0"] - P["ytop"]) * P["vtop"]
        b = P["box"]
        squares, bars, polys = [], [], []
        for d in pg.get_drawings():
            r = d["rect"]
            if not (b[0] - 1 < r.x0 < b[2] and b[1] - 30 < r.y0 < b[3]):
                continue
            f = tuple(round(v, 2) for v in (d.get("fill") or ()))
            c = tuple(round(v, 2) for v in (d.get("color") or ()))
            n = len(d["items"])
            if f == (0.0, 0.0, 1.0) and n == 1 and r.width < 4:
                squares.append(((r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2))
            elif not f and c == (0.0, 0.0, 1.0) and n == 1 and r.width < 0.01:
                bars.append((r.x0, r.y0, r.y1))
            elif not f and c in [(1.0, 0.0, 0.0), (0.0, 0.0, 0.0)] and n > 40:
                pts = [d["items"][0][1]] + [it[-1] for it in d["items"]]
                polys.append(("TDSE_red" if c == (1.0, 0.0, 0.0) else "model_black", pts))
        for sx, sy in sorted(squares):
            bb = [q for q in bars if abs(q[0] - sx) < 0.2]
            err = (Y(bb[0][1]) - Y(bb[0][2])) / 2 if bb else float("nan")
            mid = Y((bb[0][1] + bb[0][2]) / 2) if bb else Y(sy)
            print(f"{name},exp,{X(sx):.5f},{mid:.6f},{err:.6f}")
        k = 0
        for lab, pts in polys:
            k += 1
            for q in pts:
                print(f"{name},{lab}{k},{X(q.x):.5f},{Y(q.y):.6f},")


if __name__ == "__main__":
    main(sys.argv[1])
