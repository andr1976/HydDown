"""IJGGC revision (WP1): independent check of the thermodynamics below the CO2 triple point.

The model evaluates (i) the vapour below the triple point by imposing the gas phase on the
Span-Wagner EOS in CoolProp (formally valid only for T >= T_tp) and (ii) the solid from a table
generated with the Hammer et al. (2013) method (Span-Wagner vapour + sublimation-pressure
correlation + Clapeyron, solid density polynomial). This script compares what the model
actually uses with references that do not come from the Span-Wagner fit:

  * vapour density and residual enthalpy vs a virial equation with the Tsonopoulos (1974)
    corresponding-states second virial coefficient (and tabulated B(T) where available);
  * Clapeyron consistency of the latent heat of sublimation with the tabulated sublimation curve;
  * latent heat of sublimation, solid heat capacity and solid density vs calorimetric /
    experimental data (REFERENCE dict below, with sources).

Outputs paper/revision/metrics/thermo_check.json and table_thermo_check.tex.
Run from the repo root with CoolProp 8.0.0:  python scripts/ijggc_thermo_check.py
"""
import json
import math
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import CoolProp.CoolProp as CP  # noqa: E402
from hyddown import co2_solid  # noqa: E402

OUT = os.path.join(REPO, "paper", "revision", "metrics")
R = 8.314462618
M = CP.PropsSI("molar_mass", "CO2")          # kg/mol
TC, PC, OMEGA = 304.1282, 7.3773e6, 0.22394   # Span & Wagner (1996) critical point, acentric factor

# Independent references (values as published; see the source strings)
REFERENCE = {
    # calorimetric enthalpy of sublimation: 6030 +/- 5 cal/mol at 194.67 K
    "dH_sub": dict(T=194.67, value=25230.0, u=21.0,
                   source="Giauque and Egan (1937), J. Chem. Phys. 5, 45; uncertainty as quoted by "
                          "Azreg-Ainou (2005), Monatsh. Chem. 136, 2017"),
    # triple-point enthalpy of sublimation derived from calorimetry (two routes)
    "dH_sub_tp": dict(T=216.592, values=(24227.0, 24267.0),
                      source="Lemmon, Harvey and Hellmann (2026), NIST IR 8608, Sect. 10.2"),
    # solid heat capacity, cal/(K mol), Giauque and Egan (1937) as reproduced by Azreg-Ainou (2005)
    "cp_solid": dict(data=[(167.62, 12.07), (173.36, 12.32), (179.12, 12.57), (184.58, 12.82),
                           (189.78, 13.05)], unit="cal/(K mol)", source="Giauque and Egan (1937)"),
    # solid density
    "rho_solid": dict(tp_molar_volume_cm3=28.56, source_tp="Krupskii et al. (1982), via NIST IR 8608 Sect. 10.1",
                      fit="Mangan et al. (2017), Icarus 294, 201, Eq. 1 (fit incl. Maass and Barnes 1926)"),
    # sublimation curve
    "p_sub": dict(form="Span and Wagner (1996) Eq. 3.12", a=(-14.740846, 2.4327015, -5.3061778),
                  t=(1.0, 1.9, 2.9), Tt=216.592, pt=517950.0, u_Pa="+/-250 Pa for 185 K <= T <= T_t",
                  T_nsp=194.6857, u_T_nsp=0.003, source_nsp="Bedford et al. (1984), Metrologia 20, 145"),
    # ab initio second virial coefficient, cm3/mol, expanded uncertainty (k = 2)
    "B_virial": dict(data=[(190, -352.70, 2.4), (195, -330.70, 2.2), (200, -310.82, 2.1),
                           (205, -292.78, 2.0), (210, -276.34, 1.8), (215, -261.32, 1.7),
                           (220, -247.53, 1.6), (225, -234.85, 1.5), (230, -223.14, 1.5)],
                     source="Hellmann (2014), Chem. Phys. Lett. 613, 133 (supplementary data)"),
}
CAL = 4.184


def p_sub_sw(T):
    """Span and Wagner (1996) sublimation-pressure equation (Eq. 3.12) [Pa]."""
    r = REFERENCE["p_sub"]
    th = 1.0 - T / r["Tt"]
    return r["pt"] * math.exp(r["Tt"] / T * sum(a * th ** t for a, t in zip(r["a"], r["t"])))


def rho_solid_mangan(T):
    """Mangan et al. (2017) solid density fit [kg/m3], 80-195 K."""
    return 1000.0 * (1.72391 - 2.53e-4 * T - 2.87e-6 * T ** 2)


def B_sw(T):
    """Second virial coefficient [cm3/mol] of the Span-Wagner EOS, from the zero-density limit."""
    st = CP.AbstractState("HEOS", "CO2"); st.specify_phase(CP.iphase_gas)
    st.update(CP.DmolarT_INPUTS, 1e-3, T)
    return st.Bvirial() * 1e6


def tsonopoulos_B(T):
    """Second virial coefficient [m3/mol] from the Tsonopoulos (1974) correlation (non-polar)."""
    tr = T / TC
    f0 = 0.1445 - 0.330 / tr - 0.1385 / tr ** 2 - 0.0121 / tr ** 3 - 0.000607 / tr ** 8
    f1 = 0.0637 + 0.331 / tr ** 2 - 0.423 / tr ** 3 - 0.008 / tr ** 8
    return (f0 + OMEGA * f1) * R * TC / PC


def dBdT(T, h=0.01):
    return (tsonopoulos_B(T + h) - tsonopoulos_B(T - h)) / (2 * h)


def gas_state():
    st = CP.AbstractState("HEOS", "CO2"); st.specify_phase(CP.iphase_gas)
    return st


def sublimation_line(Ts):
    g = gas_state()
    rows = []
    for T in Ts:
        P = co2_solid.P_sub(T)
        g.update(CP.PT_INPUTS, P, T)
        rho, h, cp = g.rhomass(), g.hmass(), g.cpmass()
        hs, vs, cps = co2_solid.h_solid(T), co2_solid.v_solid(T), co2_solid.cp_solid(T)
        L = h - hs
        # Clapeyron with the tabulated sublimation curve and the model's vapour volume
        dPdT = (co2_solid.P_sub(T + 0.05) - co2_solid.P_sub(T - 0.05)) / 0.1
        L_cc = T * (1.0 / rho - vs) * dPdT
        # virial (Tsonopoulos) vapour: Z = 1 + B P / R T, residual enthalpy P (B - T dB/dT)
        B = tsonopoulos_B(T)
        Z_vir = 1.0 + B * P / (R * T)
        rho_vir = P * M / (Z_vir * R * T)
        g.update(CP.PT_INPUTS, P, T)
        h_res_sw = g.hmass() - _h_ideal(T)
        h_res_vir = P * (B - T * dBdT(T)) / M
        rows.append(dict(T=T, P_bar=P / 1e5, rho_g=rho, Z_sw=P * M / (rho * R * T), Z_vir=Z_vir,
                         d_rho_pct=100 * (rho / rho_vir - 1), h_res_sw=h_res_sw, h_res_vir=h_res_vir,
                         L_kJkg=L / 1e3, L_kJmol=L * M / 1e3, L_cc_kJkg=L_cc / 1e3,
                         d_L_cc_pct=100 * (L / L_cc - 1), cp_g=cp, cp_s=cps, cp_s_molar=cps * M,
                         rho_s=1.0 / vs))
    return rows


_ID = None


def _h_ideal(T):
    """Ideal-gas enthalpy [J/kg] in the same reference as CoolProp (zero-density limit)."""
    global _ID
    if _ID is None:
        _ID = CP.AbstractState("HEOS", "CO2"); _ID.specify_phase(CP.iphase_gas)
    _ID.update(CP.DmassT_INPUTS, 1e-6, T)
    return _ID.hmass()


def extrapolation_continuity():
    """Isobars across T_tp: SW vapour properties in the valid (T > T_tp) and extrapolated range."""
    g = gas_state()
    out = {}
    for P in (1.0e5, 2.0e5, 5.0e5):
        Tl = max(co2_solid.T_sub(P) + 0.05, 186.0)
        Ts = np.linspace(Tl, 240.0, 60)
        cp, rho = [], []
        for T in Ts:
            g.update(CP.PT_INPUTS, P, T); cp.append(g.cpmass()); rho.append(g.rhomass())
        out[f"{P / 1e5:g}bar"] = dict(T=Ts.tolist(), cp=cp, rho=rho)
    return out


def comparisons():
    """Model vs independent reference: list of dicts (quantity, T, model, ref, dev %, u_ref, source)."""
    g = gas_state()
    C = []

    def add(q, T, model, ref, u, src, unit):
        C.append(dict(quantity=q, T=T, model=model, ref=ref, dev_pct=100 * (model / ref - 1),
                      u_ref=u, unit=unit, source=src))
    # latent heat of sublimation (model: vapour h from the imposed-gas Span-Wagner EOS minus solid table)
    r = REFERENCE["dH_sub"]
    T = r["T"]; P = co2_solid.P_sub(T); g.update(CP.PT_INPUTS, P, T)
    L = (g.hmass() - co2_solid.h_solid(T)) * M
    add("Enthalpy of sublimation", T, L / 1e3, r["value"] / 1e3, r["u"] / 1e3, r["source"], "kJ/mol")
    r = REFERENCE["dH_sub_tp"]
    T = 216.5; P = co2_solid.P_sub(T); g.update(CP.PT_INPUTS, P, T)
    L = (g.hmass() - co2_solid.h_solid(T)) * M
    lo, hi = r["values"]
    add("Enthalpy of sublimation", co2_solid.T_TRIPLE, L / 1e3, 0.5 * (lo + hi) / 1e3, 0.5 * (hi - lo) / 1e3,
        r["source"], "kJ/mol")
    # solid heat capacity
    for T, cp in REFERENCE["cp_solid"]["data"]:
        add("Solid heat capacity", T, co2_solid.cp_solid(T) * M, cp * CAL, None,
            REFERENCE["cp_solid"]["source"], "J/(mol K)")
    # solid density
    rr = REFERENCE["rho_solid"]
    add("Solid density", co2_solid.T_TRIPLE, 1.0 / co2_solid.v_solid(co2_solid.T_TRIPLE),
        M / (rr["tp_molar_volume_cm3"] * 1e-6), None, rr["source_tp"], "kg/m3")
    for T in (170.0, 195.0):
        add("Solid density", T, 1.0 / co2_solid.v_solid(T), rho_solid_mangan(T), None, rr["fit"], "kg/m3")
    # sublimation curve
    ps = REFERENCE["p_sub"]
    for T in (170.0, 185.0, ps["T_nsp"], 205.0, 215.0):
        add("Sublimation pressure", T, co2_solid.P_sub(T) / 1e3, p_sub_sw(T) / 1e3, 0.25,
            ps["form"], "kPa")
    add("Normal sublimation temperature", 194.69, co2_solid.T_sub(101325.0), ps["T_nsp"], ps["u_T_nsp"],
        ps["source_nsp"], "K")
    # second virial coefficient of the vapour EOS (low-density limit of the extrapolated EOS)
    for T, B, u in REFERENCE["B_virial"]["data"]:
        add("Second virial coefficient", T, B_sw(T), B, u, REFERENCE["B_virial"]["source"], "cm3/mol")
    return C


def write_table(C):
    L = [r"\begin{tabular}{lcrrrr}", r"\toprule",
         r"Quantity & $T$ (K) & Model & Reference & Dev.\ (\%) & $U_\text{ref}$ \\", r"\midrule"]
    num = lambda x: f"${x:.4g}$" if x < 0 else f"{x:.4g}"  # noqa: E731  (minus sign in math mode)
    for c in C:
        u = "--" if c["u_ref"] is None else f"{c['u_ref']:.3g}"
        dev = 0.0 if abs(c["dev_pct"]) < 0.005 else c["dev_pct"]   # no "-0.00"
        L.append(f"{c['quantity']} ({c['unit']}) & {c['T']:.2f} & {num(c['model'])} & {num(c['ref'])} & "
                 f"${dev:+.2f}$ & {u} \\\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(OUT, "table_thermo_check.tex"), "w").write("\n".join(L) + "\n")


def main():
    Ts = [194.7, 200.0, 205.0, 210.0, 214.0, 216.5]
    rows = sublimation_line(Ts)
    C = comparisons()
    for c in C:
        print(f"{c['quantity']:32s} T={c['T']:7.2f}  model {c['model']:10.4f}  ref {c['ref']:10.4f} {c['unit']:9s} "
              f"dev {c['dev_pct']:+6.2f}%  u_ref {c['u_ref']}")
    res = dict(rows=rows, comparisons=C, triple=dict(T=co2_solid.T_TRIPLE, P=co2_solid.P_TRIPLE),
               T_frost_1atm=co2_solid.T_sub(101325.0), reference=REFERENCE,
               continuity=extrapolation_continuity())
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, "thermo_check.json"), "w"), indent=1, default=float)
    write_table(C)
    for r in rows:
        print(f"T={r['T']:6.1f} P={r['P_bar']:6.3f} bar  Z_sw={r['Z_sw']:.4f} Z_vir={r['Z_vir']:.4f} "
              f"drho={r['d_rho_pct']:+.2f}%  hres sw/vir={r['h_res_sw']/1e3:7.2f}/{r['h_res_vir']/1e3:7.2f} kJ/kg  "
              f"L={r['L_kJkg']:.1f} kJ/kg ({r['L_kJmol']:.3f} kJ/mol) Lcc={r['L_cc_kJkg']:.1f} ({r['d_L_cc_pct']:+.2f}%)  "
              f"cp_s={r['cp_s_molar']:.2f} J/mol/K rho_s={r['rho_s']:.1f}")
    print("T_frost(1 atm) =", res["T_frost_1atm"])


if __name__ == "__main__":
    main()
