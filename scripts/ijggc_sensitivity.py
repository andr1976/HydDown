"""IJGGC revision: time-step convergence and sensitivity studies (paper Section 5).

Re-runs, from the paper inputs (``paper/supplementary``), and writes to ``paper/figures``:
  * time-step convergence: CARDICE test 7 (40/20/10/5/2 s) and Exp72 (0.2/0.1/0.05/0.02 s)
    -> paper/revision/metrics/table_timestep.tex
  * plateau gas-liquid interphase coefficient ``release.solid_h_gas_liquid``: CARDICE test 7
    (vapour T at 3.5 h) and Exp72 (vapour T at 200 s) -> sens_htc.pdf, sens_htc_munke.pdf
  * residual liquid heel (draw level ``release.discharge_location``): CARDICE test 8 -> sens_heel.pdf
  * uniform wall thickness: Exp72 -> sens_wall_thickness.pdf

Measured references use the same alignment and sensor selection as ``ijggc_results.py``.
Model runs are cached in validation/ijggc/runs/sens/ (git-ignored).

Run from the repo root with CoolProp 8.0.0:  python scripts/ijggc_sensitivity.py [--rerun]
"""
import argparse
import copy
import json
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import CoolProp  # noqa: F401  (load CoolProp before pandas/pyarrow, see the dev-wheel crash)
import numpy as np
import yaml

warnings.filterwarnings("ignore")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import ijggc_results as res  # noqa: E402

CACHE = os.path.join(REPO, "validation", "ijggc", "runs", "sens")
FIG = os.path.join(REPO, "paper", "figures")

# variant name -> (base case, overrides, allow dt fall-back)
VARIANTS = {}
for dt in (40, 20, 10, 5, 2):
    VARIANTS[f"T7_dt{dt}"] = ("T7", {"calculation.time_step": dt}, False)
for dt in (0.2, 0.1, 0.05, 0.02):
    VARIANTS[f"Exp72_dt{dt}"] = ("Exp72", {"calculation.time_step": dt}, False)
HGL = (0.0, 1.0, 3.0, 10.0, 30.0)
for h in HGL:
    VARIANTS[f"T7_hgl{h:g}"] = ("T7", {"release.solid_h_gas_liquid": h}, True)
    VARIANTS[f"Exp72_hgl{h:g}"] = ("Exp72", {"release.solid_h_gas_liquid": h}, True)
HEEL = (0.0, 0.06, 0.08, 0.12)
for z in HEEL:
    VARIANTS[f"T8_heel{z * 1000:g}"] = ("T8", {"release.discharge_location": z}, True)
WALL = (0.0254, 0.05, 0.08, 0.12)
for w in WALL:
    VARIANTS[f"Exp72_wall{w * 1000:g}"] = ("Exp72", {"vessel.thickness": w}, True)

# --- discharge and interphase parameters (WP2: R2.2, R4.4, R5.5) ---
CDG = (0.76, 0.84, 0.89, 0.92)          # gas C_d (0.84 adopted; 0.87-0.92 inferred from the data)
for cd in CDG:
    VARIANTS[f"T7_cdg{cd:g}"] = ("T7", {"release.discharge_coef": cd}, True)
for c in ("T5", "T9"):
    VARIANTS[f"{c}_cdg0.89"] = (c, {"release.discharge_coef": 0.89}, True)
# liquid non-equilibrium factor N fitted with the full model (ijggc_fit_n.py), as in the paper inputs
N_FIT = {c: yaml.safe_load(open(res.CASES[c][0]))["release"]["liquid_nonequilibrium"] for c in ("T6", "T8", "T10")}
N_GLOBAL = float(np.mean(list(N_FIT.values())))
for f_ in (0.0, 0.5, 2.0):  # doubling is capped at the frozen limit N = 1
    VARIANTS[f"T8_Nx{f_:g}"] = ("T8", {"release.liquid_nonequilibrium": min(N_FIT["T8"] * f_, 1.0)}, True)
for cd in (0.56, 0.68):
    VARIANTS[f"T8_cdl{cd:g}"] = ("T8", {"release.discharge_coef": cd}, True)
VARIANTS["T8_nofade"] = ("T8", {"release.liquid_ne_pressure_scaled": False}, True)
for c in N_FIT:
    VARIANTS[f"{c}_Nglob"] = (c, {"release.liquid_nonequilibrium": N_GLOBAL}, True)
    loo = float(np.mean([v for k, v in N_FIT.items() if k != c]))
    VARIANTS[f"{c}_Nloo"] = (c, {"release.liquid_nonequilibrium": loo}, True)
for c in ("T5", "T7", "T9"):
    for h in (0.04, 1.0, 3.0, 10.0):  # the paper inputs use h_gs = 0; 0.04 = conduction estimate (Jamois 2023)
        VARIANTS[f"{c}_hgs{h:g}"] = (c, {"release.solid_h_gas_solid": h}, True)
for c in ("Exp71", "Exp72", "Exp75"):
    for h in (3.0, 10.0):
        VARIANTS[f"{c}_hgs{h:g}"] = (c, {"release.solid_h_gas_solid": h}, True)
for c in ("Exp72", "Exp53"):
    VARIANTS[f"{c}_cd0.9"] = (c, {"release.discharge_coef": 0.9}, True)
for n in (0.1, 0.2):
    VARIANTS[f"Exp45_N{n:g}"] = ("Exp45", {"release.liquid_nonequilibrium": n}, True)

# --- solid property perturbations (WP1: R5.1 propagation) ---
SOLID_PERT = {"Lp2": {"_dL_frac": 0.02}, "Lm2": {"_dL_frac": -0.02},
              "cpp5": {"_cp_scale": 1.05}, "cpm5": {"_cp_scale": 0.95}}
for c in ("T7", "T9", "Exp72"):
    for tag, ov in SOLID_PERT.items():
        VARIANTS[f"{c}_{tag}"] = (c, ov, True)


def _set(d, dotted, val):
    keys = dotted.split(".")
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = val


def _perturb_solid(dL_frac=0.0, cp_scale=1.0):
    """Perturb the solid-CO2 table in this process (WP1 propagation): shift the solid enthalpy so
    the latent heat of sublimation changes by the fraction dL_frac, and scale the solid heat
    capacity by cp_scale about the triple point. Returns a restore() callable."""
    from hyddown import co2_solid
    hs0 = co2_solid._HS.copy()
    h_tp = float(np.interp(co2_solid.T_TRIPLE, co2_solid._T, hs0))
    L_tp = 552.0e3  # latent heat of sublimation at the triple point [J/kg] (model value)
    co2_solid._HS[:] = h_tp + cp_scale * (hs0 - h_tp) - dL_frac * L_tp

    def restore():
        co2_solid._HS[:] = hs0
    return restore


def run_variant(name):
    import CoolProp  # noqa: F401
    sys.path.insert(0, os.path.join(REPO, "src"))
    from hyddown.hdclass import HydDown
    base, ov, fallback = VARIANTS[name]
    d = yaml.safe_load(open(res.CASES[base][0]))
    ov = dict(ov)
    solid = {k: ov.pop(k) for k in ("_dL_frac", "_cp_scale") if k in ov}
    for k, v in ov.items():
        _set(d, k, v)
    dts = [d["calculation"]["time_step"]]
    if fallback and res.CASES[base][1] == "sintef" and dts[0] > 0.02:
        dts.append(0.02)
    err = None
    restore = _perturb_solid(solid.get("_dL_frac", 0.0), solid.get("_cp_scale", 1.0)) if solid else None
    try:
        for dt in dts:
            d["calculation"]["time_step"] = dt
            try:
                hd = HydDown(copy.deepcopy(d)); hd.run(disable_pbar=True); err = None; break
            except Exception as e:  # noqa: BLE001
                err = repr(e)
    finally:
        if restore:
            restore()  # worker processes are reused: never leave the table perturbed
    if err:
        return name, err
    out = {k: np.asarray(getattr(hd, k), dtype=float) for k in res.KEEP if hasattr(hd, k)}
    out["dt"] = np.array(dt)
    out["wall_mass"] = np.array(hd.vessel_density * hd.vol_solid)
    np.savez_compressed(os.path.join(CACHE, name + ".npz"), **out)
    return name, None


def run_all(rerun=False, workers=20):
    os.makedirs(CACHE, exist_ok=True)
    todo = [v for v in VARIANTS if rerun or not os.path.exists(os.path.join(CACHE, v + ".npz"))]
    if todo:
        with ProcessPoolExecutor(max_workers=min(workers, len(todo))) as ex:
            for f in as_completed([ex.submit(run_variant, v) for v in todo]):
                v, err = f.result()
                print(f"  run {v}: {'ok' if err is None else 'FAILED ' + err}", flush=True)


def load(name):
    f = os.path.join(CACHE, name + ".npz")
    return dict(np.load(f)) if os.path.exists(f) else None


# ------------------------------------------------------------------------------ figures style
def style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import scienceplots  # noqa: F401
    plt.style.use(["science", "nature"])
    matplotlib.rcParams.update({"text.usetex": True, "font.size": 10, "axes.labelsize": 12,
                                "legend.fontsize": 9, "xtick.labelsize": 10, "ytick.labelsize": 10})
    return plt


def gas_reference_at(case, d, m, t_query):
    """Measured vapour band (min, max, mean) at a model time, with the ijggc_results selection."""
    (fg, fgl, fgh, *_), _ = res.references(case, d, m, np.array([t_query]))
    return float(fgl[0]), float(fgh[0]), float(np.nan if not np.isfinite(fg[0]) else fg[0])


def two_sided_range(d, t0, t1):
    """Range of the two-sided natural-convection h_gl over the plateau of a run (h_gl = 0)."""
    import CoolProp.CoolProp as CP
    sys.path.insert(0, os.path.join(REPO, "src"))
    from hyddown import transport as tp
    from hyddown import co2_solid
    Ptp, Ttp = co2_solid.P_TRIPLE, co2_solid.T_TRIPLE
    gas = CP.AbstractState("HEOS", "CO2"); liq = CP.AbstractState("HEOS", "CO2")
    gas.specify_phase(CP.iphase_gas)
    liq.update(CP.PQ_INPUTS, Ptp * 1.0001, 0.0)
    D = d["L_char"]
    t = d["time_array"]; sel = (t >= t0) & (t <= t1)
    hs = []
    for Tg in d["T_gas"][sel][::max(1, sel.sum() // 40)]:
        gas.update(CP.PT_INPUTS, Ptp, max(Tg, Ttp + 0.2))
        hs.append(tp.h_gas_liquid_interface_two_sided(Tg, Ttp, Ptp, D, gas, liq))
    return float(np.min(hs)), float(np.max(hs))


def plateau_window(d):
    P = d["P"] / 1e5; t = d["time_array"]
    on = np.where(np.abs(P - 5.18) < 0.02)[0]
    return (float(t[on[0]]), float(t[on[-1]])) if len(on) else (np.nan, np.nan)


def fig_htc(plt, base, t_eval, out, ylabel, lchar):
    xs, ys = [], []
    for h in HGL:
        d = load(f"{base}_hgl{h:g}")
        if d is None:
            continue
        xs.append(h); ys.append(float(np.interp(t_eval, d["time_array"], d["T_gas"])) - 273.15)
    d0 = load(f"{base}_hgl0"); d0["L_char"] = lchar
    m = res.measured(base, d0)
    lo, hi, avg = gas_reference_at(base, d0, m, t_eval)
    p0, p1 = plateau_window(d0)
    hmin, hmax = two_sided_range(d0, p0, p1)
    fig, ax = plt.subplots(figsize=(3.5, 2.9))
    ax.axhspan(lo, hi, color="#82979F", alpha=0.3, lw=0, label="meas. band")
    ax.axhline(avg, color="#4a4a4a", lw=1.2, label="meas. avg.")
    ax.axvspan(hmin, hmax, color="#E6A740", alpha=0.35, lw=0, label=r"two-sided $h_{gl}$")
    ax.plot(xs, ys, "-o", color="#D61F39", ms=3.5, lw=1.4, label="model")
    ax.set_xlabel(r"$h_{gl}$ (plateau) [W\,m$^{-2}$K$^{-1}$]"); ax.set_ylabel(ylabel)
    ax.legend(loc="best"); fig.tight_layout(); fig.savefig(out); plt.close(fig)
    return dict(h=xs, T=ys, meas=(lo, hi, avg), two_sided=(hmin, hmax),
                dryice=[float(load(f"{base}_hgl{h:g}")["m_solid"][-1]) for h in xs])


def fig_heel(plt, out):
    xs, ys = [], []
    for z in HEEL:
        d = load(f"T8_heel{z * 1000:g}")
        if d is not None:
            xs.append(z * 1000); ys.append(float(d["m_solid"][-1]))
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    ax.plot(xs, ys, "-o", color="#002D40", ms=3.5, lw=1.4, label="model")
    ax.axhline(0.0, color="#D61F39", ls="--", lw=1.2, label="meas.: none")
    ax.set_xlabel("Residual liquid heel [mm]"); ax.set_ylabel("In-vessel dry ice [kg]")
    ax.legend(loc="upper left"); fig.tight_layout(); fig.savefig(out); plt.close(fig)
    return dict(heel_mm=xs, dryice=ys)


def fig_wall(plt, out):
    cols = ["#D61F39", "#E6A740", "#118a6b", "#7b2d8e"]
    d0 = load("Exp72_wall25.4")
    m = res.measured("Exp72", d0)
    t = d0["time_array"]
    (fg, fgl, fgh, *_), _ = res.references("Exp72", d0, m, t)
    fig, ax = plt.subplots(figsize=(3.5, 2.8))
    ax.fill_between(t, fgl, fgh, color="#82979F", alpha=0.3, lw=0, label="meas. band")
    ax.plot(t, fg, color="#4a4a4a", lw=1.2, label="meas. median")
    summ = {}
    for w, c in zip(WALL, cols):
        d = load(f"Exp72_wall{w * 1000:g}")
        if d is None:
            continue
        ax.plot(d["time_array"], d["T_gas"] - 273.15, color=c, ls="--", lw=1.2, label=f"{w * 1000:.1f}\\,mm")
        summ[f"{w * 1000:.1f}"] = dict(dryice=float(d["m_solid"][-1]), wall_mass=float(d["wall_mass"]),
                                       T_end=float(d["T_gas"][-1] - 273.15))
    ax.set_xlabel("Time [s]"); ax.set_ylabel(r"Gas T [$^\circ$C]"); ax.set_xlim(0, t[-1])
    ax.legend(ncol=3, loc="upper center", fontsize=7.5); fig.tight_layout(); fig.savefig(out); plt.close(fig)
    return summ


def timestep_table():
    rows = []
    for dt in (40, 20, 10, 5, 2):
        d = load(f"T7_dt{dt}")
        if d is None:
            rows.append((f"{dt}", None)); continue
        cond = (d["m_liquid"] + d["m_solid"]) > 0.1
        rows.append((f"{dt}", (float(d["m_solid"][-1]), float(np.nanmin(np.where(cond, d["T_vessel_wetted"], np.nan))) - 273.15,
                               float(np.nanmin(d["T_gas"])) - 273.15)))
    ex = {}
    for dt in (0.2, 0.1, 0.05, 0.02):
        d = load(f"Exp72_dt{dt}")
        ex[dt] = None if d is None else float(d["m_solid"][-1])
    lines = [r"\begin{tabular}{cccc}", r"\toprule",
             r"$\Delta t$ (s) & Dry ice (kg) & Wall min ($^\circ$C) & Gas min ($^\circ$C) \\", r"\midrule"]
    for dt, v in rows:
        lines.append(f"{dt} & " + (" & ".join(["--"] * 3) if v is None else f"{v[0]:.1f} & ${v[1]:.2f}$ & ${v[2]:.2f}$") + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    os.makedirs(res.OUT, exist_ok=True)
    open(os.path.join(res.OUT, "table_timestep.tex"), "w").write("\n".join(lines) + "\n")
    return dict(T7=rows, Exp72=ex)


def discharge_summary():
    """Score the discharge / interphase variants with ijggc_results (same alignment and
    references as the validation metrics); base runs come from the main results cache."""
    import functools
    import validate_cardice_reconciled as vcr
    vcr.rd = functools.lru_cache(None)(vcr.rd)  # read each CARDICE workbook once

    def score(case, name):
        d = load(name) if name else dict(np.load(os.path.join(res.CACHE, case + ".npz")))
        if d is None:
            return None
        r = res.compute(case, d, res.measured(case, d))
        return {k: r.get(k) for k in ("t_tp_model", "t_tp_meas", "t_2bar_model", "t_2bar_meas",
                                       "t_drain_model", "t_drain_meas", "m_end_model", "m_end_meas",
                                       "dryice_model", "P_rmse", "M_rmse", "Tgas_rmse", "t_cmp_s")}

    out = {}
    out["T7_cdg"] = {f"{cd:g}": score("T7", f"T7_cdg{cd:g}") for cd in CDG}
    out["cdg0.89"] = {c: {"0.84": score(c, None), "0.89": score(c, f"{c}_cdg0.89")} for c in ("T5", "T7", "T9")}
    out["cdg0.89"]["T7"]["0.89"] = out["T7_cdg"]["0.89"]
    out["T8_N"] = {"0": score("T8", "T8_Nx0"), "0.5": score("T8", "T8_Nx0.5"), "1": score("T8", None),
                   "2": score("T8", "T8_Nx2"), "cdl0.56": score("T8", "T8_cdl0.56"),
                   "cdl0.68": score("T8", "T8_cdl0.68"), "nofade": score("T8", "T8_nofade")}
    out["N_predictive"] = {c: {"fitted": score(c, None), "global": score(c, f"{c}_Nglob"),
                               "loo": score(c, f"{c}_Nloo")} for c in N_FIT}
    out["N_values"] = {"fitted": N_FIT, "global": N_GLOBAL,
                       "loo": {c: float(np.mean([v for k, v in N_FIT.items() if k != c])) for c in N_FIT}}
    out["hgs"] = {c: {f"{h:g}": score(c, f"{c}_hgs{h:g}") for h in (0.04, 1.0, 3.0, 10.0)} for c in ("T5", "T7", "T9")}
    out["hgs"].update({c: {f"{h:g}": score(c, f"{c}_hgs{h:g}") for h in (3.0, 10.0)}
                       for c in ("Exp71", "Exp72", "Exp75")})
    for c in out["hgs"]:
        out["hgs"][c]["0"] = score(c, None)
    out["sintef_cd"] = {c: {"1.0": score(c, None), "0.9": score(c, f"{c}_cd0.9")} for c in ("Exp72", "Exp53")}
    out["Exp45_N"] = {"0": score("Exp45", None), "0.1": score("Exp45", "Exp45_N0.1"),
                      "0.2": score("Exp45", "Exp45_N0.2")}
    json.dump(out, open(os.path.join(res.OUT, "discharge_sensitivity.json"), "w"), indent=1, default=float)

    f = res.f
    L = [r"\begin{tabular}{llccccc}", r"\toprule",
         r"Case & Variation & $t_\text{tp}$ & $t_\text{drain}$ & $t_\text{2 bar}$ & Inventory at $t$ (kg)"
         r" & $T_g$ RMS (K) \\",
         r"\midrule"]

    def tt(x, sc, n):
        return f(x / sc, n) if x is not None and x == x else "--"

    def row(case, lab, s, meas=False, sec=False):
        if s is None:
            return f"{case} & {lab} & -- & -- & -- & -- & -- \\\\"
        k = "_meas" if meas else "_model"
        sc, n, nm = (1.0, 0, 1) if sec else (3600.0, 2, 0)
        tg = "--" if meas else f(s["Tgas_rmse"], 1)
        return (f"{case} & {lab} & {tt(s['t_tp' + k], sc, n)} & {tt(s.get('t_drain' + k), sc, n)} & "
                f"{tt(s['t_2bar' + k], sc, n)} & {f(s['m_end' + k], nm)} & {tg} \\\\")
    for cd in CDG:
        L.append(row("CARDICE 7 (gas)", f"$C_{{d,\\mathrm{{gas}}}} = {cd:g}$", out["T7_cdg"][f"{cd:g}"]))
    L.append(row("CARDICE 7 (gas)", "measured", out["T7_cdg"]["0.84"], meas=True))
    L.append(r"\midrule")
    for lab, key in (("$N = 0$", "0"), ("$N = 0.5\\,N_\\text{fit}$", "0.5"), ("$N = N_\\text{fit}$", "1"),
                     ("$N = \\min(2\\,N_\\text{fit}, 1)$", "2"), ("$C_{d,\\mathrm{liq}} = 0.56$", "cdl0.56"),
                     ("$C_{d,\\mathrm{liq}} = 0.68$", "cdl0.68"), ("no pressure fade", "nofade")):
        L.append(row("CARDICE 8 (liquid)", lab, out["T8_N"][key]))
    L.append(row("CARDICE 8 (liquid)", "measured", out["T8_N"]["1"], meas=True))
    L.append(r"\midrule")
    for c in N_FIT:
        for lab, key in (("fitted $N$", "fitted"), ("common $N$", "global"), ("leave-one-out $N$", "loo")):
            L.append(row(f"CARDICE {c[1:]} (liquid)", lab, out["N_predictive"][c][key]))
        L.append(row(f"CARDICE {c[1:]} (liquid)", "measured", out["N_predictive"][c]["fitted"], meas=True))
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_discharge_sensitivity.tex"), "w").write("\n".join(L) + "\n")
    # second table: vapour-solid coefficient (CARDICE) and the ECCSEL/SINTEF discharge variants
    L = L[:4]
    for c in ("T5", "T7", "T9"):
        for h in ("0", "0.04", "1", "3", "10"):
            L.append(row(f"CARDICE {c[1:]} (gas)", f"$h_{{gs}} = {h}$\\,W\\,m$^{{-2}}$K$^{{-1}}$", out["hgs"][c][h]))
        L.append(row(f"CARDICE {c[1:]} (gas)", "measured", out["hgs"][c]["0"], meas=True))
    L.append(r"\midrule")
    for c in ("Exp72", "Exp53"):
        rel = "gas" if c == "Exp72" else "liquid"
        for cd in ("1.0", "0.9"):
            L.append(row(f"{c} ({rel})", f"$C_d = {cd}$", out["sintef_cd"][c][cd], sec=True))
        L.append(row(f"{c} ({rel})", "measured", out["sintef_cd"][c]["1.0"], meas=True, sec=True))
    for n_, key in (("0", "0"), ("0.1", "0.1"), ("0.2", "0.2")):
        L.append(row("Exp45 (liquid)", f"$N = {n_}$", out["Exp45_N"][key], sec=True))
    L.append(row("Exp45 (liquid)", "measured", out["Exp45_N"]["0"], meas=True, sec=True))
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_interphase_sensitivity.tex"), "w").write("\n".join(L) + "\n")
    return out


def solid_perturbation_summary():
    """Propagation of solid-property perturbations (latent heat +/-2 %, solid c_p +/-5 %) into the
    plateau discharge rate, the descent sublimation rate and the retained dry ice."""
    out = {}
    for c in ("T7", "T9", "Exp72"):
        rows = {}
        for tag in ("base",) + tuple(SOLID_PERT):
            d = (dict(np.load(os.path.join(res.CACHE, c + ".npz"))) if tag == "base" else load(f"{c}_{tag}"))
            if d is None:
                continue
            r = res.compute(c, d, res.measured(c, d))
            t, P, ms, mdot = d["time_array"], d["P"], d["m_solid"], d["mass_rate"]
            plat = (P > 5.10e5) & (P < 5.25e5)
            ip = int(np.argmax(ms))
            tc = r["t_cmp_s"]
            rows[tag] = dict(dryice=r["dryice_model"], t_tp=r["t_tp_model"],
                             mdot_plateau=float(np.mean(mdot[plat])) if plat.any() else float("nan"),
                             sublimation_rate=float((ms[ip] - np.interp(tc, t, ms)) / max(tc - t[ip], 1.0)),
                             peak=float(ms[ip]))
        out[c] = rows
    json.dump(out, open(os.path.join(res.OUT, "solid_perturbation.json"), "w"), indent=1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rerun", action="store_true")
    a = ap.parse_args()
    run_all(rerun=a.rerun)
    plt = style()
    out = {"timestep": timestep_table()}
    out["htc_T7"] = fig_htc(plt, "T7", 3.5 * 3600, os.path.join(FIG, "sens_htc.pdf"),
                            r"Plateau gas T [$^\circ$C]", 1.571)
    out["htc_Exp72"] = fig_htc(plt, "Exp72", 200.0, os.path.join(FIG, "sens_htc_munke.pdf"),
                               r"Gas T at 200\,s [$^\circ$C]", 0.273)
    out["heel_T8"] = fig_heel(plt, os.path.join(FIG, "sens_heel.pdf"))
    out["wall_Exp72"] = fig_wall(plt, os.path.join(FIG, "sens_wall_thickness.pdf"))
    json.dump(out, open(os.path.join(res.OUT, "sensitivity.json"), "w"), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str))
    discharge_summary()
    print("wrote", os.path.join(res.OUT, "discharge_sensitivity.json"))
    print(json.dumps(solid_perturbation_summary(), indent=1))


if __name__ == "__main__":
    main()
