"""Wall cross-section temperature field (2-D wall) of the ECCSEL/SINTEF tests Exp53 (riser, top row)
and Exp72 (no riser, bottom row) at the three times of the wall-profile figure (wall2d_profiles), for
the Supporting Information.

Each row runs the case from its paper input file (paper/supplementary/sintef/<case>_2dwall.yml),
captures the r-z steel-temperature field at the snapshot times and draws mirrored axisymmetric
cross-sections at physical scale (equal aspect) with a per-row colour bar. The cavity and exterior
are blank, the modelled condensate level is dashed, and the heights of the six wall thermocouples are
marked outside the shell. SciencePlots style, no figure title.

Writes paper/figures/wall2d_field.pdf (+ .png).  Run from the repo root with PYTHONPATH=src.
"""
import copy
import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import scienceplots  # noqa: F401
import yaml
from matplotlib.colors import Normalize

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
import CoolProp  # noqa: E402,F401  (load CoolProp before pandas/pyarrow)
from hyddown.hdclass import HydDown  # noqa: E402

FIGDIR = os.path.join(REPO, "paper", "figures"); os.makedirs(FIGDIR, exist_ok=True)
SINTEF = os.path.join(REPO, "paper", "supplementary", "sintef")
NAVY = "#002D40"
HEIGHTS = np.array([0.95, 0.77, 0.59, 0.41, 0.23, 0.05])   # wall thermocouples TT10y ... TT15y [m]

plt.style.use(["science", "nature"])
matplotlib.rcParams.update({
    "text.usetex": True, "font.size": 9, "axes.labelsize": 10, "figure.dpi": 150,
})

# case, snapshot times [s] (those of wall2d_profiles), row label
CASES = [
    ("Exp53", [10.0, 25.0, 60.0], "Exp53 (riser, liquid)"),
    ("Exp72", [80.0, 200.0, 350.0], "Exp72 (no riser, vapour)"),
]


def run(case, snaps):
    d = yaml.safe_load(open(os.path.join(SINTEF, case + "_2dwall.yml")))
    d["calculation"]["end_time"] = max(float(d["calculation"]["end_time"]), max(snaps) + 1.0)
    for dt in (d["calculation"]["time_step"], 0.02):
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.wall2d_snap_times = list(snaps); hd.run(disable_pbar=True)
            return hd
        except Exception:  # noqa: BLE001
            if dt == 0.02:
                raise
    return hd


def field_grid(W, Tvec):
    fld = np.full((W.nr, W.nz), np.nan)
    for n, (ir, iz) in enumerate(W.steel_cells):
        fld[ir, iz] = Tvec[n]
    return np.ma.masked_invalid(fld)


def main():
    ncol = max(len(c[1]) for c in CASES)
    fig, axes = plt.subplots(len(CASES), ncol, figsize=(5.2, 6.4))
    cmap = plt.get_cmap("RdYlBu_r")
    for row, (case, snaps, rowlab) in enumerate(CASES):
        hd = run(case, snaps)
        W = hd._wall2d
        snapshots = sorted(hd.wall2d_snapshots, key=lambda r: r["t"])
        re, ze, g = W.re, W.ze, W.geom
        r_full = np.concatenate([-re[::-1], re[1:]])
        Tmin = min(np.nanmin(field_grid(W, s["T"])) for s in snapshots) - 273.15
        Tmax = max(np.nanmax(field_grid(W, s["T"])) for s in snapshots) - 273.15
        norm = Normalize(vmin=np.floor(Tmin / 5) * 5, vmax=np.ceil(Tmax / 5) * 5)
        for j, ax in enumerate(axes[row, :]):
            if j >= len(snapshots):
                ax.axis("off")
                continue
            s = snapshots[j]
            fld = field_grid(W, s["T"]) - 273.15
            fld_full = np.ma.concatenate([fld[::-1, :], fld], axis=0)
            # rasterised: a vector mesh shows hairline seams between the cells in PDF viewers
            ax.pcolormesh(r_full, ze, fld_full.T, cmap=cmap, norm=norm, shading="flat", rasterized=True)
            lvl = s["level"]
            if lvl and lvl > 1e-3:
                ax.plot([-g["r_in"], g["r_in"]], [lvl, lvl], color="k", lw=0.9, ls="--")
            # wall thermocouple heights, marked outside the right-hand shell
            ax.plot(np.full(HEIGHTS.size, g["r_out"] + 0.025), HEIGHTS, ls="none", marker="<", ms=2.5,
                    color="k")
            ax.set_title(r"$t=%.0f$\,s, $P=%.1f$\,bar" % (s["t"], s["P"] / 1e5), fontsize=7.5)
            ax.set_aspect("equal")
            ax.set_xlim(-g["r_lid"] * 1.03, g["r_lid"] * 1.03)
            if row == len(CASES) - 1:
                ax.set_xticks([-0.2, 0.0, 0.2])
                ax.set_xlabel(r"$r$ [m]", fontsize=8)
            else:
                ax.set_xticks([])
            if j == 0:
                ax.set_ylabel(r"$z$ [m]")
            else:
                ax.set_yticklabels([])
            ax.tick_params(labelsize=7)
        sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
        cb = fig.colorbar(sm, ax=axes[row, :].tolist(), fraction=0.03, pad=0.02)
        cb.set_label(r"steel $T$ [$^\circ$C]", fontsize=8)
        cb.ax.tick_params(labelsize=7)
        axes[row, 0].annotate(rowlab, xy=(-0.75, 0.5), xycoords="axes fraction",
                              rotation=90, ha="center", va="center", fontsize=8.5, color=NAVY)
    for e in ("pdf", "png"):
        fig.savefig(os.path.join(FIGDIR, "wall2d_field.%s" % e), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("wrote paper/figures/wall2d_field.pdf/png")


if __name__ == "__main__":
    main()
