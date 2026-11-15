"""IJGGC revision (WP8, R1.S11): axial wall-temperature profiles of the 2-D conjugate wall against
the lumped two-node wall and the measured wall thermocouples, ECCSEL/SINTEF Exp53 (riser) and Exp72
(no riser). Replaces the cell-grid colour map of the submitted Fig. 10.

Each panel shows, at three times, the temperature of the inner and outer surface of the cylindrical
shell along its height from the 2-D model (paper input files paper/supplementary/sintef/*_2dwall.yml),
the lumped two-node wall at the same time (condensate-contact node below the modelled level,
gas-contact node above it), and the measured inner-wall (TT1x2) and outer-wall (TT1x1)
thermocouples at their six heights. The modelled condensate level is marked for each time.

2-D runs are cached as validation/ijggc/runs/<case>_2d_profiles.npz; the lumped runs are those of
ijggc_results.py. Output: paper/figures/wall2d_profiles.pdf. Run from the repo root with
CoolProp 8.0.0; needs scienceplots and a LaTeX toolchain.
"""
import copy
import io
import os
import sys
import zipfile
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import CoolProp  # noqa: E402,F401  (load before pandas/pyarrow)
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
import scienceplots  # noqa: E402,F401
import ijggc_results as res  # noqa: E402

plt.style.use(["science", "nature"])
matplotlib.rcParams.update({"text.usetex": True, "font.size": 9, "axes.labelsize": 9,
                            "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8})
OUT = os.path.join(REPO, "paper", "figures")
CASES = {"Exp53": ("Exp53, riser (liquid release)", [10.0, 25.0, 60.0]),
         "Exp72": ("Exp72, no riser (vapour release)", [80.0, 200.0, 350.0])}
# temperature axis [C] where the automatic range hides the detail: Exp53 cools by only about 13 K
XLIM = {"Exp53": (10.0, 30.0)}
SHADES = ["#8FB3D3", "#3A78A8", "#002D40"]          # one hue, light to dark with time
HEIGHTS = np.array([0.95, 0.77, 0.59, 0.41, 0.23, 0.05])   # TT10y ... TT15y [m]


def run_2d(case):
    from hyddown.hdclass import HydDown
    d = yaml.safe_load(open(os.path.join(res.SUPP, "sintef", case + "_2dwall.yml")))
    snaps = CASES[case][1]
    for dt in (d["calculation"]["time_step"], 0.02):
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.wall2d_snap_times = list(snaps)
            hd.run(disable_pbar=True); break
        except Exception:  # noqa: BLE001
            if dt == 0.02:
                raise
    W = hd._wall2d
    S = sorted(hd.wall2d_snapshots, key=lambda s: s["t"])
    np.savez_compressed(
        os.path.join(res.CACHE, case + "_2d_profiles.npz"),
        t=np.array([s["t"] for s in S]), P=np.array([s["P"] for s in S]),
        level=np.array([s["level"] for s in S]),
        z_in=W.shell_inner_z, T_in=np.array([W.shell_inner_T(s["T"]) for s in S]),
        z_out=W.shell_outer_z, T_out=np.array([s["T"][W.shell_outer_n] for s in S]))
    return case


def measured_wall(case, times):
    """Inner (TT1x2) and outer (TT1x1) wall thermocouples [C] at the six heights and the given times
    [s from discharge onset], onset as in validate_munkejord.measured."""
    z = zipfile.ZipFile(os.path.join(REPO, "background", "19589510.zip"))
    xlsx = [n for n in z.namelist() if n.split("/")[-1].startswith(case + "_")][0]
    D = pd.read_excel(io.BytesIO(z.read(xlsx)), sheet_name="Data", header=None, engine="calamine")
    col = {str(n): i for i, n in enumerate(D.iloc[0].tolist())}
    dat = D.iloc[3:].reset_index(drop=True)

    def raw(tn, vn):
        t = pd.to_numeric(dat[col[tn]], errors="coerce").values
        v = pd.to_numeric(dat[col[vn]], errors="coerce").values
        m = np.isfinite(t) & np.isfinite(v)
        return t[m], v[m]
    sensor = "PT163" if np.nanmax(raw("tPT163", "PT163")[1]) > 5.0 else "PT162"
    tp, p = raw("t" + sensor, sensor)
    p0 = np.nanmax(p[:200]); t0 = tp[np.where(p < p0 - 5.0)[0][0]]
    out = {}
    for y, key in (("2", "inner"), ("1", "outer")):
        out[key] = np.array([[np.interp(t, raw("tTT", f"TT1{x}{y}")[0] - t0, raw("tTT", f"TT1{x}{y}")[1])
                              for x in range(6)] for t in times])
    return out


def main():
    todo = [c for c in CASES if not os.path.exists(os.path.join(res.CACHE, c + "_2d_profiles.npz"))]
    if todo:
        with ProcessPoolExecutor(len(todo)) as ex:
            print("2-D runs:", list(ex.map(run_2d, todo)), flush=True)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.9), sharey=True)
    for ax, (case, (title, times)) in zip(axes, CASES.items()):
        p = dict(np.load(os.path.join(res.CACHE, case + "_2d_profiles.npz")))
        lum = dict(np.load(os.path.join(res.CACHE, case + ".npz")))
        lvl_l = res.condensate_level(lum)
        meas = measured_wall(case, p["t"])
        H = 1.0
        for k, (t, col) in enumerate(zip(p["t"], SHADES)):
            ax.plot(p["T_in"][k] - 273.15, p["z_in"], color=col, lw=1.3, ls="-")
            ax.plot(p["T_out"][k] - 273.15, p["z_out"], color=col, lw=1.1, ls="--")
            i = int(np.argmin(np.abs(lum["time_array"] - t)))
            zl = float(np.clip(lvl_l[i], 0.0, H))
            ax.plot([lum["T_vessel_wetted"][i] - 273.15] * 2, [0.05, max(zl, 0.05)], color=col, lw=1.1, ls=":")
            ax.plot([lum["T_vessel"][i] - 273.15] * 2, [max(zl, 0.05), 0.95], color=col, lw=1.1, ls=":")
            ax.plot(meas["inner"][k], HEIGHTS, "o", ms=3.2, color=col)
            ax.plot(meas["outer"][k], HEIGHTS, "s", ms=3.2, mfc="white", color=col)
            if p["level"][k] > 0.0:
                ax.annotate("", xy=(1.0, p["level"][k]), xycoords=("axes fraction", "data"),
                            xytext=(1.06, p["level"][k]), textcoords=("axes fraction", "data"),
                            arrowprops=dict(arrowstyle="-|>", color=col, lw=0.8))
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(r"Wall temperature [$^\circ$C]")
        ax.set_ylim(0.0, H)
        if case in XLIM:
            ax.set_xlim(*XLIM[case])
    axes[0].set_ylabel("Height above the vessel floor [m]")
    axes[0].set_title("(a)", loc="left", fontsize=9); axes[1].set_title("(b)", loc="left", fontsize=9)
    h = [plt.Line2D([], [], color=c, lw=1.3) for c in SHADES]
    lab = [rf"$t = {t:.0f}$\,s" for t in CASES["Exp53"][1]]
    for ax, (case, (_, times)) in zip(axes, CASES.items()):
        ax.legend([plt.Line2D([], [], color=c, lw=1.3) for c in SHADES],
                  [rf"$t = {t:.0f}$\,s" for t in times], loc="upper left", frameon=False)
    del h, lab
    style = [plt.Line2D([], [], color="0.3", lw=1.3), plt.Line2D([], [], color="0.3", lw=1.1, ls="--"),
             plt.Line2D([], [], color="0.3", lw=1.1, ls=":"),
             plt.Line2D([], [], color="0.3", marker="o", ls="", ms=3.2),
             plt.Line2D([], [], color="0.3", marker="s", mfc="white", ls="", ms=3.2)]
    fig.legend(style, ["2-D wall, inner surface", "2-D wall, outer surface", "lumped two-node wall",
                       "measured inner wall (TT1x2)", "measured outer wall (TT1x1)"],
               loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.5, 0.0))
    fig.tight_layout(rect=[0, 0.11, 1, 1])
    fig.savefig(os.path.join(OUT, "wall2d_profiles.pdf"))
    if len(sys.argv) > 1:
        fig.savefig(sys.argv[1], dpi=200)
    print("wrote", os.path.join(OUT, "wall2d_profiles.pdf"))
    summary()


def summary():
    """RMS against the twelve wall thermocouples (inner and outer, six heights) for the 2-D and the
    lumped wall, and the largest inner-outer difference, at each snapshot time."""
    import json
    out = {}
    for case in CASES:
        p = dict(np.load(os.path.join(res.CACHE, case + "_2d_profiles.npz")))
        lum = dict(np.load(os.path.join(res.CACHE, case + ".npz")))
        lvl = res.condensate_level(lum)
        meas = measured_wall(case, p["t"])
        for k, t in enumerate(p["t"]):
            Ti = np.interp(HEIGHTS, p["z_in"], p["T_in"][k]) - 273.15
            To = np.interp(HEIGHTS, p["z_out"], p["T_out"][k]) - 273.15
            i = int(np.argmin(np.abs(lum["time_array"] - t)))
            lumped = np.where(HEIGHTS > lvl[i], lum["T_vessel"][i], lum["T_vessel_wetted"][i]) - 273.15
            rms = lambda e: float(np.sqrt(np.mean(np.square(e))))  # noqa: E731
            dr = np.interp(p["z_in"], p["z_out"], p["T_out"][k]) - p["T_in"][k]
            out[f"{case}_t{t:.0f}"] = {
                "rms_2d_K": rms(np.concatenate([Ti - meas["inner"][k], To - meas["outer"][k]])),
                "rms_lumped_K": rms(np.concatenate([lumped - meas["inner"][k], lumped - meas["outer"][k]])),
                "max_outer_minus_inner_2d_K": float(dr[np.argmax(np.abs(dr))]),
                "max_outer_minus_inner_meas_K": float(np.max(meas["outer"][k] - meas["inner"][k]))}
    json.dump(out, open(os.path.join(res.OUT, "wall2d_profiles.json"), "w"), indent=1)
    for k, v in out.items():
        print(k, {a: round(b, 1) for a, b in v.items()})


if __name__ == "__main__":
    main()
