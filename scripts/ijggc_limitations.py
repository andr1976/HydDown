"""IJGGC revision (WP6): numbers for the Limitations subsection (R2.5, R5.1, R5.4, R5.6).

  1. Vapour stratification (CARDICE gas tests): vertical spread of the three vapour-space
     thermocouples, the single vapour node against each of them, and the vapour enthalpy error
     of a 5 K bias against the latent heat of the retained dry ice.
  2. Vapour-side wall heat: CARDICE tests 5 and 7 rerun with the vapour-side Churchill-Chu
     coefficient (above and below the triple point) scaled by 0.5, 1 and 2; share of the wall
     heat delivered to the vapour and the effect on the robust outputs.
  3. Downstream solid fraction: saturated vapour and liquid throttled to 1 atm; the pressure above
     which a throttled saturated vapour forms solid; the modelled solid fraction of the vapour
     releases, also with the vapour 5 K colder.
  4. Level-swell indicator for vapour-space releases: superficial vapour velocity at the liquid
     surface over the churn-turbulent bubble-rise velocity, j_g/U_inf, with
     U_inf = 1.53 (sigma g (rho_l - rho_g) / rho_l^2)^(1/4) (DIERS; Fisher et al., 1992).
  5. Measured pressure undershoot below the triple point at the plateau onset.
  6. Wall conduction time delta^2/alpha against the blowdown time (time to 2 bar).
  7. Impurities: upper bound of the shift of the three-phase plateau for CO2 to the Northern Lights
     cargo specification (individual limits on N2, O2, Ar, H2, CH4 and CO summing to 410 ppm-mol),
     assuming all of them are held in the vapour at the triple point (none vented), and for 1 mol %;
     ideal freezing-point depression R T_tp^2 x / dh_fus.
  8. Vapour supersaturation below the triple point: largest modelled T_frost(P) - T_gas while vapour
     is present, and the time above 0.5 K; measured, the coldest fluid thermocouple against the
     frost point at the measured pressure (liquid releases, which end in a vapour-only expansion).

Outputs: paper/revision/metrics/wp6_limitations.json and table_limitations.tex (Supporting
Information; ``--table`` rebuilds the table from the saved JSON). Run from the repo root with CoolProp 8.0.0
after ijggc_results.py; the vapour-side runs are cached as validation/ijggc/runs/T*_hvap*.npz.
"""
import copy
import csv
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import CoolProp  # noqa: E402,F401  (load before pandas/pyarrow)
import CoolProp.CoolProp as CP  # noqa: E402
import ijggc_results as res  # noqa: E402

GAS_CARDICE = ("T5", "T7", "T9")
GAS_SINTEF = ("Exp71", "Exp72", "Exp75")
HVAP = (0.5, 1.0, 2.0)
# Northern Lights (2025), Table 1: light non-condensable components [ppm-mol]
NC_SPEC = {"N2": 50, "O2": 10, "Ar": 100, "H2": 50, "CH4": 100, "CO": 100}
WALLS = {"cardice": dict(delta=0.054, k=45.0, rho=7800.0, cp=450.0),    # P355GH, documented mean shell; k typical carbon steel
         "sintef": dict(delta=0.0254, k=16.2, rho=7950.0, cp=500.0)}    # 316 stainless steel at 298 K


def cached(case):
    return dict(np.load(os.path.join(res.CACHE, case + ".npz")))


def run_hvap(args):
    """CARDICE test with the vapour-side wall coefficient scaled by f."""
    case, f = args
    import yaml
    import hyddown.transport as tp
    from hyddown.hdclass import HydDown
    a, b = tp.h_inside_churchill, tp.h_inner_churchill_chu
    tp.h_inside_churchill = lambda *x, **k: f * a(*x, **k)
    tp.h_inner_churchill_chu = lambda *x, **k: f * b(*x, **k)
    hd = HydDown(copy.deepcopy(yaml.safe_load(open(res.CASES[case][0]))))
    hd.run(disable_pbar=True)
    keep = {k: np.asarray(getattr(hd, k), float) for k in res.KEEP if hasattr(hd, k)}
    keep["Q_inner"] = np.asarray(hd.Q_inner, float)
    np.savez_compressed(os.path.join(res.CACHE, f"{case}_hvap{f}.npz"), **keep)
    return case, f


def main():
    from hyddown.co2_release_cp import CO2ReleaseModelCP
    rm = CO2ReleaseModelCP()
    rows = {r["case"]: r for r in csv.DictReader(open(os.path.join(res.OUT, "metrics_per_test.csv")))}
    out = {}

    # 1. vapour stratification
    s = {}
    for c in GAS_CARDICE:
        d = cached(c); m = res.measured(c, d); t = d["time_array"]
        g = (t > 600.0) & (t <= float(rows[c]["t_cmp_s"]))
        up = np.vstack([np.interp(t, m["tF"], m["F"][k], left=np.nan, right=np.nan) for k in m["F_up"]])
        tp_ = (t >= float(rows[c]["t_tp_model"])) & (t <= float(rows[c]["t_tpend_model"]))
        m_gas = float(np.nanmean(d["m_gas"][tp_]))
        dE5 = m_gas * CP.PropsSI("Cpmass", "P", 5.2e5, "T", 230.0, "CO2") * 5.0
        s[c] = {"vapour_tc_spread_K": float(np.nanmean(np.nanmax(up[:, g], 0) - np.nanmin(up[:, g], 0))),
                "node_minus_tc_low_mid_top_K": [float(np.nanmean(d["T_gas"][g] - 273.15 - up[k, g])) for k in range(3)],
                "plateau_vapour_mass_kg": m_gas,
                "enthalpy_5K_over_latent_solid_pct": 100 * dE5 / (rm.L_sub * float(rows[c]["dryice_model"]))}
    for c in GAS_SINTEF:
        s[c] = {"Tgas_bias_K": float(rows[c]["Tgas_bias"]), "Tgas_rmse_K": float(rows[c]["Tgas_rmse"])}
    out["vapour_stratification"] = s

    # 2. vapour-side wall coefficient
    todo = [(c, f) for c in ("T5", "T7") for f in HVAP
            if not os.path.exists(os.path.join(res.CACHE, f"{c}_hvap{f}.npz"))]
    if todo:
        with ProcessPoolExecutor(len(todo)) as ex:
            list(ex.map(run_hvap, todo))
    h = {}
    for c in ("T5", "T7"):
        for f in HVAP:
            d = cached(f"{c}_hvap{f}"); d["dt"] = cached(c)["dt"]
            r = res.compute(c, d, res.measured(c, d))
            t = d["time_array"]; dt = np.diff(t, prepend=t[0])
            wall = (d["E_wall"][0] - d["E_wall"][-1]) + d["Q_ext_cum"][-1]
            h[f"{c}_x{f}"] = {"dryice_kg": r["dryice_model"], "P_rmse_bar": r["P_rmse"],
                              "M_rmse_pct": 100 * r["M_rmse_rel"], "Tgas_bias_K": r["Tgas_bias"],
                              "Tgas_rmse_K": r["Tgas_rmse"], "Twg_rmse_K": r["Twg_rmse"],
                              "t_tp_s": r["t_tp_model"], "plateau_s": r["t_tpend_model"] - r["t_tp_model"],
                              "vapour_share_of_wall_heat_pct": 100 * float(np.nansum(d["Q_inner"] * dt)) / wall}
    out["vapour_side_coefficient"] = h

    # 3. downstream solid fraction
    sat_h = lambda T, q: CP.PropsSI("Hmass", "T", T, "Q", q, "CO2")  # noqa: E731
    Ts = np.arange(217.0, 304.0, 0.25)
    xv = np.array([rm.atm_split(sat_h(T, 1))["solid_frac"] for T in Ts])
    T_on = float(Ts[np.argmax(xv > 0)])
    liq = {}
    for TC in (-56.0, -40.0, -20.0, 0.0, 15.0, 25.0):
        T = TC + 273.15
        x0, x1 = rm.atm_split(sat_h(T, 0))["solid_frac"], rm.atm_split(sat_h(T + 1, 0))["solid_frac"]
        liq[f"{TC:.0f}C"] = {"x_solid": x0, "per_K_pct": 100 * (x1 - x0)}
    gas = {}
    for c in GAS_CARDICE + GAS_SINTEF:
        d = cached(c); t = d["time_array"]; x = d["x_solid_atm"]
        sel = np.where((t >= 5.0) & (d["mass_rate"] > 0))[0]
        x5 = []
        for i in sel[np.linspace(0, len(sel) - 1, 300).astype(int)]:
            P, T = d["P"][i], d["T_gas"][i] - 5.0
            Tsat = CP.PropsSI("T", "P", P, "Q", 1, "CO2") if P > rm.P_TRIPLE_EOS else 0.0
            hh = CP.PropsSI("Hmass", "P", P, "Q", 1, "CO2") if T < Tsat else rm._gasp(T, P)[0]
            x5.append(rm.atm_split(hh)["solid_frac"])
        gas[c] = {"max_x_solid_after_5s": float(np.nanmax(np.where(t >= 5.0, x, np.nan))),
                  "max_x_solid_vapour_5K_colder": float(max(x5)),
                  "max_x_solid_incl_dense_flash": float(np.nanmax(x))}
    out["downstream_solid"] = {"sat_vapour_forms_solid_above_C": T_on - 273.15,
                               "sat_vapour_forms_solid_above_bar": CP.PropsSI("P", "T", T_on, "Q", 1, "CO2") / 1e5,
                               "sat_liquid": liq, "vapour_releases": gas}

    # 4. level-swell indicator (vapour-space releases, two-phase period before the plateau)
    sw = {}
    for c in GAS_CARDICE + GAS_SINTEF:
        d = cached(c); t = d["time_array"]
        sel = np.where((t > 1.0) & (t < float(rows[c]["t_tp_model"])) & (d["m_liquid"] > 0.1))[0]
        R = []
        for i in sel[np.linspace(0, len(sel) - 1, 200).astype(int)]:
            P = d["P"][i]
            rl = CP.PropsSI("Dmass", "P", P, "Q", 0, "CO2"); rg = CP.PropsSI("Dmass", "P", P, "Q", 1, "CO2")
            sig = CP.PropsSI("surface_tension", "P", P, "Q", 0, "CO2")
            U = 1.53 * (sig * 9.81 * (rl - rg) / rl ** 2) ** 0.25
            if c.startswith("Exp"):
                A = np.pi * 0.273 ** 2 / 4.0
            else:
                Rs, hl = 1.571 / 2.0, d["liquid_level"][i]; A = np.pi * max(2 * Rs * hl - hl * hl, 1e-6)
            R.append((d["mass_rate"][i] / (rg * A), U))
        R = np.array(R)
        sw[c] = {"jg_over_U_median": float(np.median(R[:, 0] / R[:, 1])),
                 "jg_over_U_max": float(np.max(R[:, 0] / R[:, 1])), "U_inf_m_s": float(np.median(R[:, 1]))}
    out["level_swell"] = sw

    # 5. pressure undershoot at the plateau onset (measured)
    us = {}
    for c in GAS_CARDICE + GAS_SINTEF:
        d = cached(c); m = res.measured(c, d); tP, P = m["tP"], res.running_median(m["P"], 5)
        a, b = float(rows[c]["t_tp_meas"]), float(rows[c]["t_tpend_meas"])
        w = (tP >= a) & (tP <= a + 0.4 * (b - a))
        j = int(np.nanargmin(np.where(w, P, np.inf))); below = w & (P < 5.0)
        rec = tP[(tP > tP[j]) & (P >= 5.0)]
        us[c] = {"P_min_bar": float(P[j]), "below_triple_bar": rm.P_TRIPLE_EOS / 1e5 - float(P[j]),
                 "time_below_5bar_s": float(rec[0] - tP[below][0]) if below.any() and len(rec) else 0.0,
                 "plateau_s": b - a}
    out["plateau_undershoot"] = us

    # 6. wall conduction time against the blowdown time
    wl = {}
    for camp, w in WALLS.items():
        tau = w["delta"] ** 2 * w["rho"] * w["cp"] / w["k"]
        t2 = [float(r["t_2bar_model"]) for r in rows.values()
              if r["campaign"] == camp and not r["case"].endswith("_2d") and r["t_2bar_model"] not in ("", "nan")]
        wl[camp] = {"tau_wall_s": tau, "t_2bar_s": [min(t2), max(t2)],
                    "ratio": [min(t2) / tau, max(t2) / tau], **w}
    out["wall_time_scale"] = wl

    # 7. impurities: worst-case plateau shift (all non-condensables held in the vapour at the triple point)
    M, R, Ttp, Ptp = 0.0440098, 8.314462, rm.T_TRIPLE_EOS, rm.P_TRIPLE_EOS
    dh_fus = (rm.h_l - rm.h_s) * M
    imp = {"spec_ppm_mol": NC_SPEC, "dh_fus_kJ_mol": dh_fus / 1e3}
    for x_label, x in (("spec", sum(NC_SPEC.values()) * 1e-6), ("1mol%", 0.01)):
        imp[x_label] = {"x": x, "dT_fus_K": R * Ttp ** 2 * x / dh_fus}
        for c in GAS_CARDICE + GAS_SINTEF:
            d = cached(c); t = d["time_array"]
            i = int(np.searchsorted(t, float(rows[c]["t_tp_model"])))
            V_vap = d["m_gas"][i] / M * R * Ttp / Ptp
            imp[x_label][c] = {"dP_worst_bar": x * d["mass_fluid"][0] / M * R * Ttp / V_vap / 1e5,
                               "vented_vapour_inventories": float((d["mass_fluid"][0] - d["mass_fluid"][i]) / d["m_gas"][i])}
    out["impurities"] = imp

    # 8. vapour supersaturation below the triple point (model and measured)
    from hyddown import co2_solid
    ss = {}
    for c in [k for k in res.CASES if not k.endswith("_2d")]:
        d = cached(c); t = d["time_array"]; P = d["P"]
        on = (d["m_gas"] > 1e-3 * d["mass_fluid"][0]) & (P < co2_solid.P_TRIPLE)
        rec = {"release": res.CASES[c][2]}
        if on.any():
            dT = np.array([co2_solid.T_sub(p) for p in P[on]]) - d["T_gas"][on]
            j = int(np.argmax(dT)); i = np.where(on)[0][j]
            rec.update(model_max_K=float(dT[j]), t_s=float(t[i]), P_bar=float(P[i] / 1e5),
                       model_time_above_0p5K_s=float(np.sum(np.diff(t[on], prepend=t[on][0])[dT > 0.5])))
            if dT[j] > 0:
                # solid that deposition back to the frost point would form: m_gas cp dT / L_sub, with the
                # vapour c_p from CoolProp with the gas phase imposed (as in the model below the triple point)
                AS = CP.AbstractState("HEOS", "CO2"); AS.specify_phase(CP.iphase_gas)
                AS.update(CP.PT_INPUTS, P[i], d["T_gas"][i])
                rec["vapour_kg"] = float(d["m_gas"][i])
                rec["deposit_g"] = 1e3 * float(d["m_gas"][i] * AS.cpmass() * dT[j] / rm.L_sub)
        if res.CASES[c][2] == "liquid":
            m = res.measured(c, d)
            Pm = np.interp(m["tF"], m["tP"], m["P"])
            s = Pm < 5.1
            if s.any():
                Tf = np.array([co2_solid.T_sub(p * 1e5) - 273.15 for p in Pm[s]])
                rec["meas_max_K"] = float(np.nanmax(Tf - np.nanmin(m["F"][:, s], 0)))
        ss[c] = rec
    out["vapour_supersaturation"] = ss

    json.dump(out, open(os.path.join(res.OUT, "wp6_limitations.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
    write_si_table(out)


def write_si_table(out):
    """Supporting-information table of the numbers quoted in the Limitations subsection, with the
    residual-heel results of ijggc_sensitivity.py (sensitivity.json)."""
    f = res.f
    vs = out["vapour_side_coefficient"]
    pct = lambda a, b: f"${100 * (a / b - 1):+.1f}$"  # noqa: E731
    L = [r"\begin{tabularx}{\textwidth}{@{}>{\raggedright\arraybackslash}Xcccccc@{}}", r"\toprule",
         r"Vapour-space releases & 5 & 7 & 9 & Exp71 & Exp72 & Exp75 \\", r"\midrule"]
    cases = GAS_CARDICE + GAS_SINTEF
    ls = out["level_swell"]

    def swell(c):  # median, with the maximum where it differs
        n = 3 if c.startswith("T") else 2
        med, mx = f(ls[c]["jg_over_U_median"], n), f(ls[c]["jg_over_U_max"], n)
        return med if med == mx else f"{med} ({mx})"
    L.append(r"$j_g/U_\infty$, median (max) & " + " & ".join(swell(c) for c in cases) + r" \\")
    pu = out["plateau_undershoot"]
    L.append(r"Plateau-onset undershoot (bar) & " + " & ".join(f(pu[c]["below_triple_bar"], 2) for c in cases) + r" \\")
    L.append(r"\quad time below 5.0\,bar (s) & " + " & ".join(f(pu[c]["time_below_5bar_s"], 0) for c in cases) + r" \\")
    sp = out["impurities"]["spec"]
    L.append(r"Plateau pressure rise, specification (bar) & " + " & ".join(f(sp[c]["dP_worst_bar"], 2) for c in cases) + r" \\")
    one = out["impurities"]["1mol%"]
    L.append(r"\quad with 1\,mol\,\% non-condensables (bar) & " + " & ".join(f(one[c]["dP_worst_bar"], 1) for c in cases) + r" \\")
    L.append(r"Vapour inventories vented before $t_\text{tp}$ & " + " & ".join(f(sp[c]["vented_vapour_inventories"], 0) for c in cases) + r" \\")
    for fac in ("0.5", "2.0"):
        cells = []
        for c in cases:
            if f"{c}_x{fac}" in vs:
                r, b = vs[f"{c}_x{fac}"], vs[f"{c}_x1.0"]
                cells.append(f"{pct(r['dryice_kg'], b['dryice_kg'])} / {pct(r['t_tp_s'], b['t_tp_s'])}")
            else:
                cells.append("--")
        L.append(rf"Vapour-side $h \times {float(fac):g}$: dry ice / $t_\text{{tp}}$ (\%) & " + " & ".join(cells) + r" \\")
    dp = lambda c, fac: vs[f"{c}_x{fac}"]["P_rmse_bar"] - vs[f"{c}_x1.0"]["P_rmse_bar"]  # noqa: E731
    L.append(r"\quad $P$ RMS, $h \times 0.5$ / $h \times 2$ (bar) & " + " & ".join(
        f"${dp(c, '0.5'):+.2f}$ / ${dp(c, '2.0'):+.2f}$" if f"{c}_x1.0" in vs else "--" for c in cases) + r" \\")
    L.append(r"Vapour share of the wall heat (\%) & " + " & ".join(
        f(vs[f'{c}_x1.0']['vapour_share_of_wall_heat_pct'], 0) if f"{c}_x1.0" in vs else "--" for c in cases) + r" \\")
    L += [r"\midrule", r"Riser releases & Exp52 & Exp53 & Exp56 & Exp57 & Exp45 & Exp46 \\", r"\midrule"]
    ss = out["vapour_supersaturation"]
    riser = ("Exp52", "Exp53", "Exp56", "Exp57", "Exp45", "Exp46")
    L.append(r"Modelled vapour below $T_\text{sub}(P)$, max (K) & " + " & ".join(
        f(max(ss[c]["model_max_K"], 0.0), 1) for c in riser) + r" \\")
    L.append(r"\quad time more than 0.5\,K below (s) & " + " & ".join(f(ss[c]["model_time_above_0p5K_s"], 0) for c in riser) + r" \\")
    L.append(r"Measured coldest fluid below $T_\text{sub}(P)$ (K) & " + " & ".join(f(ss[c]["meas_max_K"], 1) for c in riser) + r" \\")
    L.append(r"Solid that deposition would form (g) & " + " & ".join(
        f(ss[c]["deposit_g"], 1) if "deposit_g" in ss[c] else "--" for c in riser) + r" \\")
    heel = json.load(open(os.path.join(res.OUT, "sensitivity.json")))["heel_T8"]
    L += [r"\midrule", r"Residual heel, CARDICE test~8 & \multicolumn{2}{c}{draw point raised} & 60\,mm & 80\,mm & 120\,mm & \\",
          r"\quad retained dry ice (kg) & & & " + " & ".join(f(x, 1) for x in heel["dryice"][1:]) + r" & \\",
          r"\bottomrule", r"\end{tabularx}"]
    open(os.path.join(res.OUT, "table_limitations.tex"), "w").write("\n".join(L) + "\n")
    print("wrote table_limitations.tex")


if __name__ == "__main__":
    if "--table" in sys.argv:  # rebuild the table from the saved results only
        write_si_table(json.load(open(os.path.join(res.OUT, "wp6_limitations.json"))))
    else:
        main()
