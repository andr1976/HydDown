"""Extract the ECCSEL/SINTEF model curves (and the plotted measurements) from the vector graphics of
the appendix figures of Hoydalsvik et al. (2026), Figs. A.9 to A.12 (Tests 57, 72, 46, 75, 45, 56
and 52), complementing ijggc_extract_sintef_curves.py (Fig. 6, Tests 53 and 71).

The appendix figures are drawn in two ways: as stroked lines, the model dashed (Figs. A.9, A.10,
A.12), or as filled outline paths as in Fig. 6, the model recognised by its sub-path breaks
(Fig. A.11). The tick labels are glyph outlines, not text, so the tick values were read from the
rendered figures and are listed below; the axes are calibrated from the gridline positions, the
gridlines being identified as the arithmetic progression of grey lines that matches the ticks.

Writes validation/ijggc/sintef_appendix_curves.json in the format of sintef_fig6_curves.json:
{test: {series: {"exp": [[t_s, y]...], "model": [[t_s, y]...]}}}, time in seconds, pressure in bar,
mass in kg, temperature in C. Run from the repo root (needs PyMuPDF):
    python scripts/ijggc_extract_sintef_appendix.py
"""
import json
import os

import fitz
import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PDF = os.path.join(REPO, "background", "Munkejord_2026.pdf")
OUT = os.path.join(REPO, "validation", "ijggc", "sintef_appendix_curves.json")

P_TICKS = (60, 50, 40, 30, 20, 10, 0)          # pressure/mass panels, top to bottom
T_TICKS = (20, 0, -20, -40, -60, -80)          # temperature panels, top to bottom
# page index: [(test, x ticks [min], row kind) per axis, sorted by (row, column)]
PAGES = {
    14: [("Exp57", (0, 0.5, 1.0, 1.5, 2.0), "P"), ("Exp72", (0, 1, 2, 3, 4, 5), "P"),
         ("Exp57", (0, 0.5, 1.0, 1.5, 2.0), "T11"), ("Exp72", (0, 1, 2, 3, 4, 5), "T11"),
         ("Exp57", (0, 0.5, 1.0, 1.5, 2.0), "T15"), ("Exp72", (0, 1, 2, 3, 4, 5), "T15")],
    15: [("Exp46", (0, 1, 2, 3), "P"), ("Exp75", (0, 2.5, 5.0, 7.5, 10.0), "P"),
         ("Exp46", (0, 1, 2, 3), "T11"), ("Exp75", (0, 2.5, 5.0, 7.5, 10.0), "T11"),
         ("Exp46", (0, 1, 2, 3), "T15"), ("Exp75", (0, 2.5, 5.0, 7.5, 10.0), "T15")],
    16: [("Exp45", (0, 1, 2, 3), "P"), ("Exp56", (0, 0.5, 1.0, 1.5, 2.0), "P"),
         ("Exp45", (0, 1, 2, 3), "T11"), ("Exp56", (0, 0.5, 1.0, 1.5, 2.0), "T11"),
         ("Exp45", (0, 1, 2, 3), "T15"), ("Exp56", (0, 0.5, 1.0, 1.5, 2.0), "T15")],
    17: [("Exp52", (0, 0.5, 1.0, 1.5), "P"), ("Exp52", (0, 0.5, 1.0, 1.5), "T11"),
         ("Exp52", (0, 0.5, 1.0, 1.5), "T15")],
}
# series colours (stroke pages / fill page); TT1x3 (near-wall fluid) has no model curve
STROKE = {"P": {"P_vessel": (0.93, 0.12, 0.14), "mass": (0.13, 0.13, 0.13)},
          "T": {"1": (0.12, 0.47, 0.71), "2": (0.96, 0.49, 0.13), "4": (0.84, 0.16, 0.16)}}
FILL = {"P": {"P_vessel": (1.0, 0.0, 0.0), "mass": (0.0, 0.0, 0.0)},
        "T": {"1": (0.12, 0.47, 0.71), "2": (1.0, 0.5, 0.05), "4": (0.84, 0.15, 0.16)}}


def _near(c1, c2, tol=0.03):
    return c1 is not None and all(abs(a - b) < tol for a, b in zip(c1, c2))


def _points(path):
    pts = []
    for it in path["items"]:
        if it[0] == "l":
            pts += [it[1], it[2]]
        elif it[0] == "c":
            pts += [it[1], it[4]]
    return np.array([(p.x, p.y) for p in pts]) if pts else np.zeros((0, 2))


def _breaks(path):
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
    idx = np.clip(np.digitize(x, edges) - 1, 0, nbins - 1)
    return np.array([(0.5 * (edges[b] + edges[b + 1]), float(np.median(y[idx == b])))
                     for b in range(nbins) if np.any(idx == b)])


def gridlines(dr, ax):
    """Positions of the grey gridlines inside an axis (vertical, horizontal)."""
    gx, gy = set(), set()
    for x in dr:
        col = x.get("fill") if x.get("type") == "f" else x.get("color")
        if col is None or not (abs(col[0] - col[1]) < 0.01 and abs(col[1] - col[2]) < 0.01 and 0.6 < col[0] < 0.8):
            continue
        r = x["rect"]
        if r.width < 1.2 and r.height > 0.8 * ax.height and ax.x0 - 1 <= r.x0 <= ax.x1 + 1:
            gx.add(round(0.5 * (r.x0 + r.x1), 2))
        if r.height < 1.2 and r.width > 0.8 * ax.width and ax.y0 - 1 <= r.y0 <= ax.y1 + 1 \
                and r.x0 >= ax.x0 - 1 and r.x1 <= ax.x1 + 1:
            gy.add(round(0.5 * (r.y0 + r.y1), 2))
    return sorted(gx), sorted(gy)


def progression(cands, n, tol=0.6):
    """The n candidate lines forming an arithmetic progression from the first candidate."""
    c = np.array(cands)
    for s in c[1:] - c[0]:
        want = c[0] + s * np.arange(n)
        hit = [c[np.argmin(np.abs(c - w))] for w in want]
        if s > 1 and np.all(np.abs(np.array(hit) - want) < tol):
            return np.array(hit)
    raise ValueError(f"no progression of {n} in {cands}")


def main():
    doc = fitz.open(PDF)
    res = {}
    for pno, panels in PAGES.items():
        page = doc[pno]
        dr = page.get_drawings()
        axes = sorted([x["rect"] for x in dr if x.get("fill") == (1.0, 1.0, 1.0)
                       and 140 < x["rect"].width < 170 and 125 < x["rect"].height < 150],
                      key=lambda r: (round(r.y0), r.x0))[:len(panels)]
        fill_page = pno == 16
        for ax, (test, xt, kind) in zip(axes, panels):
            gx, gy = gridlines(dr, ax)
            yt = P_TICKS if kind == "P" else T_TICKS
            fx = np.polyfit(progression(gx, len(xt)), np.array(xt, float) * 60.0, 1)  # pdf x -> s
            fy = np.polyfit(progression(gy, len(yt)), np.array(yt, float), 1)         # pdf y -> value
            cols = (FILL if fill_page else STROKE)["P" if kind == "P" else "T"]
            for key, col in cols.items():
                name = key if kind == "P" else f"TT{kind[1:]}{key}"  # e.g. T11 + 4 -> TT114
                series = {}
                for pth in dr:
                    c = pth.get("fill") if fill_page else (pth.get("color") if pth.get("type") == "s" else pth.get("fill"))
                    if not _near(c, col) or not ax.intersects(pth["rect"]) or pth["rect"].width < 25:
                        continue
                    if pth.get("type") == "s":
                        role = "model" if pth.get("dashes") not in (None, "[] 0") else "exp"
                    else:
                        role = "model" if _breaks(pth) else "exp"
                    xy = _points(pth)
                    xy = xy[(xy[:, 0] >= ax.x0) & (xy[:, 0] <= ax.x1) & (xy[:, 1] >= ax.y0 - 1) & (xy[:, 1] <= ax.y1 + 1)]
                    if len(xy) < 10:
                        continue
                    ml = midline(xy)
                    pts = [[round(float(np.polyval(fx, a)), 2), round(float(np.polyval(fy, b)), 3)] for a, b in ml]
                    if role in series:  # keep the longer path if a series is split
                        if len(pts) <= len(series[role]):
                            continue
                    series[role] = pts
                res.setdefault(test, {})[name] = series
                print(pno, test, name, {k: len(v) for k, v in series.items()})
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    json.dump(res, open(OUT, "w"))
    print("wrote", OUT)


if __name__ == "__main__":
    main()
