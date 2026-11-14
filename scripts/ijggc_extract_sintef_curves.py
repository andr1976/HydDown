"""Extract the ECCSEL/SINTEF model curves (and the plotted measurements) from the vector graphics
of Hoydalsvik et al. (2026), Fig. 6 (Tests 53 and 71), for a like-for-like comparison with HydDown.

The figure is vector graphics: each curve is a filled outline path in a matplotlib colour.
Axes are calibrated from the gridline positions; tick values are those printed on the figure.
Each path's outline is reduced to its midline by taking the median y in narrow x bins. The
model lines are dashed and are recognised by their sub-path breaks; the measurements are solid.

Writes validation/ijggc/sintef_fig6_curves.json: {test: {series: {"exp": [[t_s, y]...],
"model": [[t_s, y]...]}}} with time in seconds, pressure in bar, mass in kg, temperature in C.
Run from the repo root:  python scripts/ijggc_extract_sintef_curves.py
"""
import json
import os

import fitz
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDF = os.path.join(REPO, "background", "Munkejord_2026.pdf")
OUT = os.path.join(REPO, "validation", "ijggc", "sintef_fig6_curves.json")

# panel: (test, x tick values [min], y tick values top->bottom, colour -> series)
RED, GREEN, BLACK = (1.0, 0.0, 0.0), (0.0, 0.5, 0.0), (0.0, 0.0, 0.0)
BLUE_T, ORANGE_T, GREEN_T, RED_T = (0.12, 0.47, 0.71), (1.0, 0.5, 0.05), (0.17, 0.63, 0.17), (0.84, 0.15, 0.16)
PANELS = [
    ("Exp53", (0.0, 0.5, 1.0, 1.5, 2.0), (60, 50, 40, 30, 20, 10, 0),
     {RED: "P_vessel", GREEN: "P_choke", BLACK: "mass"}),
    ("Exp71", (0, 1, 2, 3), (60, 50, 40, 30, 20, 10, 0),
     {RED: "P_vessel", GREEN: "P_choke", BLACK: "mass"}),
    ("Exp53", (0.0, 0.5, 1.0, 1.5, 2.0), (20, 0, -20, -40, -60, -80),
     {BLUE_T: "TT111", ORANGE_T: "TT112", GREEN_T: "TT113", RED_T: "TT114"}),
    ("Exp71", (0, 1, 2, 3), (20, 0, -20, -40, -60, -80),
     {BLUE_T: "TT111", ORANGE_T: "TT112", GREEN_T: "TT113", RED_T: "TT114"}),
    ("Exp53", (0.0, 0.5, 1.0, 1.5, 2.0), (20, 0, -20, -40, -60, -80),
     {BLUE_T: "TT151", ORANGE_T: "TT152", GREEN_T: "TT153", RED_T: "TT154"}),
    ("Exp71", (0, 1, 2, 3), (20, 0, -20, -40, -60, -80),
     {BLUE_T: "TT151", ORANGE_T: "TT152", GREEN_T: "TT153", RED_T: "TT154"}),
]


def _near(c1, c2, tol=0.02):
    return c1 is not None and all(abs(a - b) < tol for a, b in zip(c1, c2))


def _points(path):
    pts = []
    for it in path["items"]:
        if it[0] == "l":
            pts += [it[1], it[2]]
        elif it[0] == "c":
            pts += [it[1], it[4]]
        elif it[0] == "re":
            r = it[1]; pts += [r.tl, r.br]
    return np.array([(p.x, p.y) for p in pts])


def _breaks(path):
    """Number of sub-path breaks: a dashed (model) line is drawn as many separate dashes."""
    n, prev = 0, None
    for it in path["items"]:
        if it[0] not in ("l", "c"):
            continue
        if prev is not None and abs(it[1].x - prev.x) + abs(it[1].y - prev.y) > 1e-3:
            n += 1
        prev = it[2] if it[0] == "l" else it[4]
    return n


def midline(xy, nbins=400):
    x, y = xy[:, 0], xy[:, 1]
    edges = np.linspace(x.min(), x.max(), nbins + 1)
    idx = np.digitize(x, edges) - 1
    out = []
    for b in range(nbins):
        m = idx == b
        if m.sum():
            out.append((0.5 * (edges[b] + edges[b + 1]), float(np.median(y[m]))))
    return np.array(out)


def main():
    page = fitz.open(PDF)[9]
    dr = page.get_drawings()
    axes = sorted([x["rect"] for x in dr if x.get("fill") == (1.0, 1.0, 1.0)
                   and 120 < x["rect"].width < 200 and 100 < x["rect"].height < 160],
                  key=lambda r: (round(r.y0), r.x0))
    assert len(axes) == 6, len(axes)
    res = {}
    for ax, (test, xt, yt, colours) in zip(axes, PANELS):
        grey = [x["rect"] for x in dr if x.get("fill") and abs(x["fill"][0] - 0.69) < 0.01]
        gx = sorted({round(r.x0, 3) for r in grey if r.width < 1 and ax.x0 - 1 <= r.x0 <= ax.x1 + 1
                     and r.y0 >= ax.y0 - 1 and r.y1 <= ax.y1 + 1})
        gy = sorted({round(r.y0, 3) for r in grey if r.height < 1 and ax.y0 - 1 <= r.y0 <= ax.y1 + 1
                     and r.x0 >= ax.x0 - 1 and r.x1 <= ax.x1 + 1})
        assert len(gx) == len(xt) and len(gy) == len(yt), (test, gx, gy)
        fx = np.polyfit(gx, np.array(xt, float) * 60.0, 1)       # pdf x -> seconds
        fy = np.polyfit(gy, np.array(yt, float), 1)              # pdf y -> value
        for col, name in colours.items():
            paths = [x for x in dr if _near(x.get("fill"), col) and ax.intersects(x["rect"])
                     and x["rect"].width > 20 and len(x["items"]) > 20]
            series = {}
            for pth in paths:
                role = "model" if _breaks(pth) else "exp"
                ml = midline(_points(pth))
                inside = (ml[:, 0] >= ax.x0) & (ml[:, 0] <= ax.x1)
                ml = ml[inside]
                series[role] = [[round(float(np.polyval(fx, a)), 2), round(float(np.polyval(fy, b)), 3)] for a, b in ml]
            res.setdefault(test, {})[name] = series
            print(test, name, {k: len(v) for k, v in series.items()})
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, "w"))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
