"""IJGGC revision (WP4): HydDown and the ECCSEL/SINTEF model against the measurements of Tests 53
(riser) and 71 (no riser), on the sensors of Fig. 6 of Hoydalsvik et al. (2026).

The SINTEF model curves are those extracted from the vector graphics of their Fig. 6
(ijggc_extract_sintef_curves.py); HydDown is shown with the lumped two-node wall (paper default)
and the opt-in 2-D conjugate wall (runs of ijggc_compare.py). Sensor equivalents as in
ijggc_compare.sensor_equivalents. One quantity per panel (no twin axes).

Output: paper/figures/si_sintef_model_comparison.pdf (Supporting Information). Run from the repo root with CoolProp
8.0.0 after ijggc_compare.py; needs scienceplots and a LaTeX toolchain.
"""
import json
import os
import sys
import zipfile

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import CoolProp  # noqa: E402,F401  (load before pandas/pyarrow)
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import scienceplots  # noqa: E402,F401
import ijggc_compare as cmp  # noqa: E402
import ijggc_results as res  # noqa: E402
import validate_munkejord as vm  # noqa: E402

plt.style.use(["science", "nature"])
matplotlib.rcParams.update({"text.usetex": True, "font.size": 9, "axes.labelsize": 9,
                            "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8})
OUT = os.path.join(REPO, "paper", "figures")
ROWS = [("P_vessel", r"Pressure [bar]"), ("mass", r"Inventory [kg]"),
        ("TT114", r"Fluid, 77\,cm [$^\circ$C]"), ("TT154", r"Fluid, 5\,cm [$^\circ$C]"),
        ("TT112", r"Inner wall, 77\,cm [$^\circ$C]"), ("TT152", r"Inner wall, 5\,cm [$^\circ$C]")]
STYLE = {"meas": dict(color="k", lw=1.1, ls="-", label="Measured"),
         "sintef": dict(color=vm.RED, lw=1.1, ls="--", label=r"SINTEF model (H{\o}ydalsvik et al., 2026)"),
         "lumped": dict(color=vm.NAVY, lw=1.1, ls="-.", label="HydDown, lumped wall"),
         "wall2d": dict(color=vm.AMBER, lw=1.3, ls=":", label="HydDown, 2-D wall")}


def main():
    C = json.load(open(cmp.FIG6))
    z = zipfile.ZipFile(os.path.join(REPO, "background", "19589510.zip"))
    fig, axes = plt.subplots(len(ROWS), 2, figsize=(7.0, 9.0), sharex="col")
    for j, (test, title) in enumerate((("Exp53", "Test 53, riser, 8.0 mm"),
                                       ("Exp71", "Test 71, no riser, 8.0 mm"))):
        d = dict(np.load(os.path.join(res.CACHE, test + ".npz")))
        d2 = dict(np.load(os.path.join(res.CACHE, test + "_2d_h.npz")))
        end = min(d["time_array"][-1], C[test]["P_vessel"]["model"][-1][0])
        g, P, W, fluid, iwall = vm.measured(z, test, end)
        meas = {"P_vessel": P, "mass": W, "TT114": fluid[1], "TT154": fluid[5],
                "TT112": iwall[1], "TT152": iwall[5]}
        hyd, hyd2 = cmp.sensor_equivalents(d, g), cmp.sensor_equivalents(d2, g)
        for i, (s, ylab) in enumerate(ROWS):
            ax = axes[i, j]
            off = 0.0 if s in ("P_vessel", "mass") else 273.15
            a = np.array(C[test][s]["model"])
            ax.plot(g, meas[s], **STYLE["meas"])
            ax.plot(a[:, 0], a[:, 1], **STYLE["sintef"])
            ax.plot(g, hyd[s] - off, **STYLE["lumped"])
            ax.plot(g, hyd2[s] - off, **STYLE["wall2d"])
            ax.set_xlim(0, end)
            if s == "P_vessel":
                ax.set_ylim(0, 60)
                ax.set_title(title)
            if j == 0:
                ax.set_ylabel(ylab)
            ax.set_title(f"({'abcdefghijkl'[2 * i + j]})", loc="left", fontsize=8, pad=2)
        axes[-1, j].set_xlabel("Time from discharge onset [s]")
    h, lab = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=[0, 0.045, 1, 1])
    os.makedirs(OUT, exist_ok=True)
    fig.savefig(os.path.join(OUT, "si_sintef_model_comparison.pdf"))
    if len(sys.argv) > 1:  # optional PNG preview path
        fig.savefig(sys.argv[1], dpi=150)
    print("wrote", os.path.join(OUT, "si_sintef_model_comparison.pdf"))


if __name__ == "__main__":
    main()
