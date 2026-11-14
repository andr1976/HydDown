"""IJGGC revision (WP2): model parameters, their basis, and the discharge calibration.

1. Re-derives the CARDICE discharge parameters from the raw 1 Hz data with the CoolProp release
   model used in the paper: the gas discharge coefficient implied by the measured vapour-release
   rate (pure HEM), and the liquid non-equilibrium factor N for C_d,liq = 0.62 (Darby, 2004),
   by inverting  m_dot = C_d A sqrt((1 - N) G_HEM^2 + N G_frozen^2)  at the initial pressure for
   the measured steady drain rate (median of rolling 61 s inventory slopes). Test 8 is evaluated
   at the documented orifice diameters.
2. Writes the parameter table (every input with its basis: measured, literature, correlation,
   adjusted or calibrated) and a per-test input table.
3. Estimates the plateau gas-liquid interphase coefficient from first principles (conduction-
   limited stably stratified vapour) next to the two-sided natural-convection correlation.

Outputs in paper/revision/metrics/: calibration.json, table_parameters.tex,
table_inputs_per_test.tex, hgl_estimate.json.

Run from the repo root with CoolProp 8.0.0:  python scripts/ijggc_parameters.py
"""
import json
import math
import os
import sys

import numpy as np
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
sys.path.insert(0, os.path.join(REPO, "src"))
import ijggc_results as res  # noqa: E402

PB = 101325.0
CD_LIQ = 0.62
DOC_ORIFICE = {"T5": 3.0, "T6": 3.0, "T7": 4.0, "T8": 4.0, "T9": 4.0, "T10": 4.0}  # Drescher et al.
A = lambda d_mm: math.pi * (d_mm / 1000.0) ** 2 / 4.0


# ------------------------------------------------------------------------------- calibration
def _raw(case):
    import validate_cardice_reconciled as vcr
    n = int(case[1:]); pfx = vcr.TESTMAP[n]
    P = vcr.rd(pfx, "pressures"); M = vcr.rd(pfx, "mass-flowrate")
    okp = np.isfinite(P.iloc[:, 0].values) & np.isfinite(P.iloc[:, 1].values)
    tP, ps = vcr.merge_across_gaps(P.iloc[:, 0].values[okp], P.iloc[:, 1].values[okp])
    tM, mm = vcr.merge_across_gaps(M.iloc[:, 0].values, M.iloc[:, 1].values)
    return tP, ps * 1e5, tM, mm


def _slope_rate(t, M, centres, h=30.0):
    out = []
    for tc in centres:
        k = (t >= tc - h) & (t <= tc + h) & np.isfinite(M)
        if k.sum() >= 10:
            out.append(-np.polyfit(t[k], M[k], 1)[0])
    return float(np.nanmedian(out))


def calibration():
    from hyddown.co2_release_cp import CO2ReleaseModelCP
    rm = CO2ReleaseModelCP(back_pressure=PB, atm_pressure=PB)
    out = {"gas": {}, "liquid": {}}
    for c in ("T5", "T7", "T9"):
        tP, P, tM, M = _raw(c)
        t0 = res.onset_2kg(tM, M)
        a, b = t0 + 100.0, t0 + 400.0               # early vapour release (as the original recipe)
        mg = _slope_rate(tM, M, np.arange(a, b, 20.0))
        Pw = float(np.median(P[(tP >= a) & (tP <= b)]))
        G = rm.hem_rate(Pw, "gas", 1.0, 1.0)["G"]
        out["gas"][c] = {"P_bar": Pw / 1e5, "m_dot": mg, "d_mm": DOC_ORIFICE[c], "Cd_gas": mg / (A(DOC_ORIFICE[c]) * G)}
    out["gas"]["mean_Cd"] = float(np.mean([out["gas"][c]["Cd_gas"] for c in ("T5", "T7", "T9")]))
    for c, d_used in (("T6", 3.0), ("T8", 4.0), ("T10", 4.0)):
        tP, P, tM, M = _raw(c)
        t0 = res.onset_2kg(tM, M)
        m0 = float(np.nanmedian(M[tM < t0][-60:]))
        # steady liquid drain: from 2 min after onset until 40 % of the inventory has left
        t_end = tM[np.where(M < 0.6 * m0)[0][0]]
        mliq = _slope_rate(tM, M, np.arange(t0 + 120.0, t_end, 20.0))
        P0 = float(np.median(P[tP < t0][-30:]))
        h0, s0, rho0, T0 = rm.stagnation(P0, "liquid")
        G_hem = rm.hem_rate_from_stagnation(h0, s0, rho0, T0, P0, 1.0, 1.0)["G"]
        G_fr = math.sqrt(2.0 * rho0 * max(P0 - PB, 0.0))
        rec = {"P0_bar": P0 / 1e5, "m_dot": mliq, "window_s": [120.0, float(t_end - t0)],
               "G_HEM": G_hem, "G_frozen": G_fr}
        for d in sorted({DOC_ORIFICE[c], d_used}):
            Gb = mliq / (CD_LIQ * A(d))
            rec[f"N_at_{d:g}mm"] = (Gb ** 2 - G_hem ** 2) / (G_fr ** 2 - G_hem ** 2)
            rec[f"max_rate_frozen_{d:g}mm"] = CD_LIQ * A(d) * G_fr  # N = 1 upper bound
        rec["d_used_mm"] = d_used
        out["liquid"][c] = rec
    return out


# ------------------------------------------------------------------------------- parameter table
def inputs_per_test():
    rows = []
    for c in ("T5", "T6", "T7", "T8", "T9", "T10", "Exp71", "Exp72", "Exp75", "Exp52", "Exp53",
              "Exp56", "Exp57", "Exp45", "Exp46"):
        d = yaml.safe_load(open(res.CASES[c][0]))
        run = os.path.join(res.CACHE, c + ".npz")  # time step actually used (0.02 s fall-back)
        if os.path.exists(run):
            d["calculation"]["time_step"] = float(np.load(run)["dt"])
        rel, ini, cal = d["release"], d["initial"], d["calculation"]
        rows.append(dict(case=c, P0=ini["pressure"] / 1e5, T0=ini["temperature"] - 273.15,
                         Tg0=ini.get("gas_temperature", float("nan")) - 273.15 if "gas_temperature" in ini else float("nan"),
                         level=d["vessel"].get("liquid_level", float("nan")), release=rel["type"],
                         d_mm=rel["diameter"] * 1000, Cd=rel["discharge_coef"],
                         Cd_gas=rel.get("discharge_coef_gas", rel["discharge_coef"]),
                         N=rel.get("liquid_nonequilibrium", 0.0), dt=cal["time_step"], t_end=cal["end_time"]))
    return rows


def write_tables(cal, rows):
    f = res.f
    os.makedirs(res.OUT, exist_ok=True)
    L = [r"\begin{tabular}{lcccccccccc}", r"\toprule",
         r"Test & $P_0$ (bar) & $T_0$ ($^\circ$C) & $T_{g,0}$ ($^\circ$C) & Level (m) & Release & $d$ (mm) & "
         r"$C_{d,\mathrm{liq}}$ & $C_{d,\mathrm{gas}}$ & $N$ & $\Delta t$ (s) \\", r"\midrule"]
    for r in rows:
        lab = f"CARDICE {r['case'][1:]}" if r["case"].startswith("T") else r["case"]
        cdl = f(r["Cd"], 2) if r["release"] == "liquid" else "--"
        L.append(f"{lab} & {f(r['P0'], 1)} & {f(r['T0'], 1)} & {f(r['Tg0'], 1)} & {f(r['level'], 3)} & "
                 f"{r['release']} & {f(r['d_mm'], 1)} & {cdl} & {f(r['Cd_gas'], 2)} & {f(r['N'], 3)} & {f(r['dt'], 2)} \\\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_inputs_per_test.tex"), "w").write("\n".join(L) + "\n")

    g = cal["gas"]; lq = cal["liquid"]
    P = [  # parameter, CARDICE, ECCSEL/SINTEF, basis
        ("Vessel geometry", "sphere, $D = 1.571$\\,m ($V = 2.030$\\,m$^3$)", "cylinder, 0.273\\,m $\\times$ 1.0\\,m",
         "measured (documented volume)"),
        ("Wall thickness", "72.7\\,mm (total mass 4.8\\,t incl.\\ flanges)", "25.4\\,mm shell",
         "CARDICE: adjusted to the documented vessel mass (mean shell 54\\,mm, as sensitivity in the "
         "Supporting Information); SINTEF: measured"),
        ("Wall $c_p$, $\\rho$", "450\\,J\\,kg$^{-1}$K$^{-1}$, 7800\\,kg\\,m$^{-3}$", "500, 7950",
         "literature (P355GH; SS316)"),
        ("External coefficient", "4.3\\,W\\,K$^{-1}$ (0.465\\,W\\,m$^{-2}$K$^{-1}$), $T_\\text{amb} = 10\\,^\\circ$C",
         "0 (adiabatic)",
         "measured in a cooling test \\citep{Jamois2023}, $T_\\text{amb}$ assumed; ECCSEL/SINTEF: insulated, "
         "outer boundary adiabatic"),
        ("$P_0$, $T_0$", "per test", "per test", "measured; CARDICE liquid initialised saturated at $P_0$ "
         "(within 0.9\\,K of $T_0$)"),
        ("Initial vapour superheat", "per test", "--", "measured (uppermost thermocouples)"),
        ("Initial liquid level", "per test", "-- (vessel full of dense liquid)",
         "set to the initial inventory of the load cells"),
        ("Orifice / nozzle diameter", "3 or 4\\,mm", "8.0, 6.5, 4.5\\,mm", "measured (documented)"),
        ("$C_{d,\\mathrm{gas}}$", "0.84", "1.0",
         "fixed in advance (not fitted); data imply "
         f"{min(g[c]['Cd_gas'] for c in ('T5','T7','T9')):.2f}--"
         f"{max(g[c]['Cd_gas'] for c in ('T5','T7','T9')):.2f}; "
         "ECCSEL/SINTEF: smooth nozzle, frictionless HEM"),
        ("$C_{d,\\mathrm{liq}}$", "0.62", "1.0", "literature \\citep{Darby2004}; ECCSEL/SINTEF as above"),
        ("$N$ (liquid)", "0.185, 0.584, 0.025 (tests 6, 8, 10)", "0",
         "fitted with the full model: measured steady liquid drain rate"),
        ("$N$ pressure dependence", "linear fade to 0 at $P_\\text{tp}$", "--", "model assumption"),
        ("Gas--wall coefficient", "Churchill--Chu", "Churchill--Chu", "correlation"),
        ("Wall--liquid above the triple point", "Rohsenow, $C_{sf} = 0.013$, $n = 1.7$, or liquid free "
         "convection if larger; capped at 3000\\,W\\,m$^{-2}$K$^{-1}$", "same (both wall models)",
         "correlation (literature constants)"),
        ("Wall--liquid on the plateau", "Cooper at $P_\\text{tp}$, capped at 3000\\,W\\,m$^{-2}$K$^{-1}$",
         "same (both wall models)", "correlation"),
        ("Wall--dry ice in the descent, $h_{ws}$", "20\\,W\\,m$^{-2}$K$^{-1}$ (sublimation film)",
         "same (both wall models)",
         "assumption (no liquid boils against the dry ice), chosen with the ECCSEL/SINTEF data in view and "
         "adopted for the lumped wall after comparison with both campaigns; "
         "Cooper boiling coefficient as sensitivity (Supporting Information)"),
        ("Energy carried by the evaporated and condensed mass", "enthalpy of the saturated phase, with "
         "the boundary work between the zones", "same", "first law for each zone as an open system with a "
         "moving boundary; without the boundary work, and with $(h+u)/2$, as sensitivities (Supporting "
         "Information)"),
        ("$h_{gl}$ above triple", "two-sided natural convection", "same", "correlation"),
        ("$h_{gl}$ on the plateau", "0", "0", "lower bound (not fitted): conduction across the stably stratified "
         "vapour gives 0.04 \\citep{Jamois2023} to 0.1\\,W\\,m$^{-2}$K$^{-1}$; consistent with the vapour superheat "
         "of CARDICE test 7"),
        ("$h_{gs}$ in the descent", "0", "0",
         "not used (vapour--dry-ice exchange neglected); sensitivity in the Supporting Information"),
        ("Time step", "20\\,s (gas), 5\\,s (liquid)", "0.1\\,s (0.02\\,s fall-back)", "numerical (convergence study)"),
    ]
    # main paper: the parameters that are fitted, assumed or chosen; Supporting Information: all of them
    MAIN = ("Wall thickness", "External coefficient", "$C_{d,\\mathrm{gas}}$", "$C_{d,\\mathrm{liq}}$",
            "$N$ (liquid)", "$N$ pressure dependence", "Wall--dry ice in the descent, $h_{ws}$",
            "Energy carried by the evaporated and condensed mass", "$h_{gl}$ on the plateau",
            "$h_{gs}$ in the descent")
    assert all(any(p[0] == k for p in P) for k in MAIN)
    for name, sel in (("table_parameters.tex", [p for p in P if p[0] in MAIN]), ("table_parameters_full.tex", P)):
        L = [r"\begin{tabular}{p{0.20\textwidth}p{0.24\textwidth}p{0.16\textwidth}p{0.32\textwidth}}", r"\toprule",
             r"Parameter & CARDICE & ECCSEL/SINTEF & Basis \\", r"\midrule"]
        for p in sel:
            L.append(" & ".join(p) + r" \\")
        L += [r"\bottomrule", r"\end{tabular}"]
        open(os.path.join(res.OUT, name), "w").write("\n".join(L) + "\n")


# ------------------------------------------------------------------------------- h_gl estimate
def hgl_estimate():
    """Plateau gas-liquid coefficient scales for CARDICE test 7 (mid-plateau)."""
    import CoolProp.CoolProp as CP
    from hyddown import transport as tp
    from hyddown import co2_solid
    Ptp, Ttp = co2_solid.P_TRIPLE, co2_solid.T_TRIPLE
    Tg = 273.15 - 29.7            # measured vapour band average at 3.5 h (Fig. 6)
    Tf = 0.5 * (Tg + Ttp)         # film temperature
    gas = CP.AbstractState("HEOS", "CO2"); gas.specify_phase(CP.iphase_gas)
    gas.update(CP.PT_INPUTS, Ptp, Tf)
    k, rho, cp = gas.conductivity(), gas.rhomass(), gas.cpmass()
    alpha = k / (rho * cp)
    out = {"T_gas_C": Tg - 273.15, "T_interface_C": Ttp - 273.15, "k": k, "alpha": alpha}
    # transient conduction into a stably stratified (quiescent) vapour layer
    for th in (0.5, 1.5, 3.0):
        out[f"h_conduction_{th:g}h"] = k / math.sqrt(math.pi * alpha * th * 3600.0)
    # the model's two-sided correlation (stable, lower surface of a heated plate), L = D
    g2 = CP.AbstractState("HEOS", "CO2"); g2.specify_phase(CP.iphase_gas); g2.update(CP.PT_INPUTS, Ptp, Tg)
    liq = CP.AbstractState("HEOS", "CO2"); liq.update(CP.PQ_INPUTS, Ptp * 1.0001, 0.0)
    out["h_two_sided_corr"] = tp.h_gas_liquid_interface_two_sided(Tg, Ttp, Ptp, 1.571, g2, liq)
    return out


def main():
    cal = calibration()
    rows = inputs_per_test()
    write_tables(cal, rows)
    hgl = hgl_estimate()
    json.dump(cal, open(os.path.join(res.OUT, "calibration.json"), "w"), indent=1)
    json.dump(hgl, open(os.path.join(res.OUT, "hgl_estimate.json"), "w"), indent=1)
    print(json.dumps(cal, indent=1)); print(json.dumps(hgl, indent=1))


if __name__ == "__main__":
    main()
