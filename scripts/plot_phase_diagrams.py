"""IJGGC revision (WP8, R1.2): pressure-temperature and pressure-specific volume diagrams of CO2
with the modelled paths of the four main-text tests (CARDICE 7 and 8, ECCSEL/SINTEF Exp72 and Exp53).

(a) P-T: vaporisation (CoolProp, Span-Wagner), sublimation (solid table) and melting (CoolProp)
lines, triple and critical points; vapour-zone (solid) and condensate-zone (dashed) temperatures of
each test against the vessel pressure.
(b) P-v: saturated liquid and vapour, solid and vapour along the sublimation line, the three-phase
line at the triple-point pressure; the mean vessel state v = V/M of each test, annotated with the
regimes P1-P3 and L1-L3 of the phase decision tree (Fig. 1).

Reads the cached runs of ijggc_results.py. Output: paper/figures/phase_diagrams.pdf.
Run from the repo root with CoolProp 8.0.0; needs scienceplots and a LaTeX toolchain.
"""
import os
import sys

import numpy as np
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import CoolProp.CoolProp as CP  # noqa: E402  (load before pandas/pyarrow)
import matplotlib  # noqa: E402
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import scienceplots  # noqa: E402,F401
from hyddown import co2_solid  # noqa: E402
from hyddown.co2_release_cp import CO2ReleaseModelCP  # noqa: E402
import ijggc_results as res  # noqa: E402
import validate_munkejord as vm  # noqa: E402

plt.style.use(["science", "nature"])
matplotlib.rcParams.update({"text.usetex": True, "font.size": 9, "axes.labelsize": 9,
                            "legend.fontsize": 7.5, "xtick.labelsize": 8, "ytick.labelsize": 8})
OUT = os.path.join(REPO, "paper", "figures")
BLUE = "#2a78d6"  # T7: kept distinct from the black phase boundaries
# case: (label, colour, regime labels)
TESTS = {"T7": ("CARDICE 7, gas", BLUE, "P"), "T8": ("CARDICE 8, liquid", vm.GREEN, "L"),
         "Exp72": ("Exp72, gas", vm.RED, None), "Exp53": ("Exp53, liquid", vm.AMBER, None)}
K0 = 273.15


def vessel_volume(case):
    v = yaml.safe_load(open(res.CASES[case][0]))["vessel"]
    D, L = v["diameter"], v.get("length", 0.0)
    if v["type"] == "Flat-end":
        return np.pi * D ** 2 / 4.0 * L
    if v["type"] == "Hemispherical":
        return np.pi * D ** 2 / 4.0 * L + np.pi * D ** 3 / 6.0
    raise ValueError(v["type"])


def boundaries(rm):
    Ttp, Ptp = co2_solid.T_TRIPLE, co2_solid.P_TRIPLE
    Tc, Pc = CP.PropsSI("Tcrit", "CO2"), CP.PropsSI("pcrit", "CO2")
    Tv = np.linspace(CP.PropsSI("Ttriple", "CO2") + 1e-3, Tc - 1e-3, 300)
    sat = {k: np.array([CP.PropsSI(k, "T", T, "Q", q, "CO2") for T in Tv]) for k, q in (("P", 0), ("Dmass", 0))}
    rho_g = np.array([CP.PropsSI("Dmass", "T", T, "Q", 1, "CO2") for T in Tv])
    Ts = np.linspace(185.0, Ttp, 120)
    Ps = np.array([co2_solid.P_sub(T) for T in Ts])
    vs_s = np.array([co2_solid.v_solid(T) for T in Ts])
    vs_g = np.array([rm._gasp(T, P)[2] for T, P in zip(Ts, Ps)])
    AS = CP.AbstractState("HEOS", "CO2")
    Pm = np.geomspace(1.0001 * Ptp, 200e5, 60)   # CoolProp's melting line starts at 5.1795 bar
    Tm = np.array([AS.melting_line(CP.iT, CP.iP, P) for P in Pm])
    return dict(Ttp=Ttp, Ptp=Ptp, Tc=Tc, Pc=Pc, Tv=Tv, Pv=sat["P"], vl=1 / sat["Dmass"], vg=1 / rho_g,
                Ts=Ts, Ps=Ps, vs_s=vs_s, vs_g=vs_g, Tm=Tm, Pm=Pm)


def main():
    rm = CO2ReleaseModelCP()
    B = boundaries(rm)
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.4))
    for ax in (a, b):
        ax.set_yscale("log"); ax.set_ylim(0.8, 150)
        ax.set_ylabel("Pressure [bar]")
    # (a) P-T
    a.plot(B["Tv"] - K0, B["Pv"] / 1e5, color="k", lw=0.9)
    a.plot(B["Ts"] - K0, B["Ps"] / 1e5, color="k", lw=0.9)
    a.plot(B["Tm"] - K0, B["Pm"] / 1e5, color="k", lw=0.9)
    a.plot(B["Ttp"] - K0, B["Ptp"] / 1e5, "o", ms=3.5, color="k")
    a.plot(B["Tc"] - K0, B["Pc"] / 1e5, "o", ms=3.5, mfc="w", color="k")
    for x, y, s in ((-75, 30, "solid"), (-20, 60, "liquid"), (5, 3, "vapour")):
        a.text(x, y, s, fontsize=7.5, color="0.35", ha="center")
    a.annotate("triple point", xy=(B["Ttp"] - K0, B["Ptp"] / 1e5), xytext=(-82, 9), fontsize=7.5,
               color="0.35", arrowprops=dict(arrowstyle="-", color="0.5", lw=0.5))
    a.annotate("critical\npoint", xy=(B["Tc"] - K0, B["Pc"] / 1e5), xytext=(24, 22), fontsize=7.5,
               color="0.35", ha="center", arrowprops=dict(arrowstyle="-", color="0.5", lw=0.5))
    a.set_xlim(-85, 35); a.set_xlabel(r"Temperature [$^\circ$C]")
    # (b) P-v
    b.plot(B["vl"], B["Pv"] / 1e5, color="k", lw=0.9)
    b.plot(B["vg"], B["Pv"] / 1e5, color="k", lw=0.9)
    b.plot(B["vs_s"], B["Ps"] / 1e5, color="k", lw=0.9)
    b.plot(B["vs_g"], B["Ps"] / 1e5, color="k", lw=0.9)
    b.plot([B["vs_s"][-1], B["vs_g"][-1]], [B["Ptp"] / 1e5] * 2, color="k", lw=0.9)
    for x, y, s in ((4e-3, 20, "L+V"), (1.5e-2, 2.0, "S+V"), (0.15, 25, "vapour")):
        b.text(x, y, s, fontsize=7.5, color="0.35", ha="center")
    b.set_xscale("log"); b.set_xlim(5e-4, 0.8); b.set_xlabel(r"Specific volume [m$^3$\,kg$^{-1}$]")
    # model paths
    for case, (lab, col, reg) in TESTS.items():
        d = dict(np.load(os.path.join(res.CACHE, case + ".npz")))
        P = d["P"] / 1e5; M = d["mass_fluid"]
        gas = d["m_gas"] > 1e-3 * M[0]
        cond = (np.nan_to_num(d["m_liquid"]) + np.nan_to_num(d["m_solid"])) > 1e-3 * M[0]
        a.plot(np.where(gas, d["T_gas"] - K0, np.nan), P, color=col, lw=1.1, label=lab)
        a.plot(np.where(cond, d["T_liquid"] - K0, np.nan), P, color=col, lw=1.1, ls="--")
        v = vessel_volume(case) / M
        b.plot(v, P, color=col, lw=1.1)
        b.plot(v[0], P[0], "o", ms=3, color=col)
        if reg:
            annotate_regimes(b, d, v, P, reg, col)
    h, l = a.get_legend_handles_labels()
    h += [plt.Line2D([], [], color="0.3", lw=1.1), plt.Line2D([], [], color="0.3", lw=1.1, ls="--")]
    l += ["vapour zone", "condensate zone"]
    fig.legend(h, l, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(0.5, 0.0),
               handlelength=1.8, columnspacing=1.2)
    a.set_title("(a)", loc="left", fontsize=9); b.set_title("(b)", loc="left", fontsize=9)
    fig.tight_layout(rect=[0, 0.07, 1, 1])
    fig.savefig(os.path.join(OUT, "phase_diagrams.pdf"))
    if len(sys.argv) > 1:
        fig.savefig(sys.argv[1], dpi=200)
    print("wrote", os.path.join(OUT, "phase_diagrams.pdf"))


def annotate_regimes(ax, d, v, P, reg, col):
    """Regime labels of Fig. 1 at representative points of the mean-state path."""
    t = d["time_array"]; ml = np.nan_to_num(d["m_liquid"]); ms = np.nan_to_num(d["m_solid"])
    on_tp = np.abs(P - 5.18) < 0.05
    if reg == "P":
        i_tp = np.argmax(on_tp); i_end = len(t) - 1 - np.argmax(on_tp[::-1])
        pts = {"P1": i_tp // 2, "P2": (i_tp + i_end) // 2, "P3": i_end + (len(t) - i_end) // 3}
    else:
        i_dry = np.argmax(ml < 1e-3 * ml[0]) if (ml < 1e-3 * ml[0]).any() else len(t) - 1
        pts = {"L1": i_dry // 3, "L2": int(0.95 * i_dry), "L3": i_dry + (len(t) - i_dry) // 3}
    del ms
    for s, i in pts.items():
        ax.annotate(s, xy=(v[i], P[i]), xytext=(4, 4), textcoords="offset points", fontsize=7,
                    color=col)
        ax.plot(v[i], P[i], ".", ms=3, color=col)


if __name__ == "__main__":
    main()
