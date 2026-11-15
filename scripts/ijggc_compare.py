"""IJGGC revision (WP4): HydDown vs the published ECCSEL/SINTEF model errors, on their basis.

Hoydalsvik et al. (2026, Sect. 4.3, Table 7) compare a homogeneous-equilibrium (HEM) nozzle
model, fed with the MEASURED nozzle-inlet state (PT160, TT160), with the measured mass flux in
time windows where the inlet is single-phase (liquid with the riser, vapour without), the
measured flux being the slope of a line through the five nearest weight samples divided by the
throat area. They report mean absolute deviations of 3.9 % without the riser and 9.6, 16.0 and
23.4 % with the riser for the 8.0, 6.5 and 4.5 mm nozzles, and 8.6 kg retained dry ice in Exp71
(measured 8.4 kg). This script computes the same quantities for HydDown:

  * nozzle level: HydDown's HEM (C_d = 1) from the measured inlet state (like for like);
  * full model: HydDown's own blowdown run (mass flow / throat area) over the same windows;
  * the choke (throat) pressure of the nozzle-level HEM vs the measured PT166.

The mean absolute deviation weights every weight sample equally, so the long low-flux tail of
the tests without a riser dominates it; the flux-weighted deviation sum|G - G_meas| / sum G_meas
is reported alongside.

Second comparison (Fig. 6 of Hoydalsvik et al., Tests 53 and 71): the ECCSEL/SINTEF model curves,
extracted from the vector graphics by ijggc_extract_sintef_curves.py, and HydDown's run are both
compared with the measured data on the same sensors and time grid (from 5 s; HydDown's sensor
equivalent is the gas or condensate zone, and the gas- or condensate-contact wall, according to
the modelled level at the sensor height; HydDown's lumped wall has no through-wall gradient, so
its wall temperature stands for both TT1x2 and TT1x1). The digitisation error, from the
extracted measured curves against the raw data, is reported with it.

Output: paper/revision/metrics/wp4_massflux.json, table_wp4_massflux.tex, wp4_fig6.json and
table_wp4_fig6.tex. Run from the repo root with CoolProp 8.0.0 (needs the cached runs of
ijggc_results.py and validation/ijggc/sintef_fig6_curves.json).
"""
import io
import json
import math
import os
import sys
import zipfile

import CoolProp.CoolProp as CP  # load CoolProp before pandas/pyarrow, see the dev-wheel crash
import numpy as np
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "src"))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import ijggc_results as res  # noqa: E402

# Table 7 of Hoydalsvik et al. (2026): single-phase-inlet windows [min]
WINDOWS = {"Exp52": (0, 0.56), "Exp56": (0, 0.76), "Exp45": (0, 1.34),
           "Exp53": (0, 0.47), "Exp57": (0, 0.65), "Exp46": (0, 1.17),
           "Exp71": (0.28, 3.3), "Exp72": (0.28, 5.0), "Exp75": (0.28, 11.0)}
NOZZLE = {"Exp52": 8.0, "Exp53": 8.0, "Exp71": 8.0, "Exp56": 6.5, "Exp57": 6.5, "Exp72": 6.5,
          "Exp45": 4.5, "Exp46": 4.5, "Exp75": 4.5}
RISER = {k: k[3] in "45" for k in WINDOWS}   # Exp4x/5x riser (liquid), Exp7x no riser (vapour)
PUBLISHED = {"no riser": 3.9, "riser 8.0 mm": 9.6, "riser 6.5 mm": 16.0, "riser 4.5 mm": 23.4,
             "Exp71 dry ice model/meas": (8.6, 8.4)}


def load(name):
    z = zipfile.ZipFile(os.path.join(REPO, "background", "19589510.zip"))
    xlsx = [n for n in z.namelist() if n.split("/")[-1].startswith(name + "_")][0]
    D = pd.read_excel(io.BytesIO(z.read(xlsx)), sheet_name="Data", header=None, engine="calamine")
    col = {str(n): i for i, n in enumerate(D.iloc[0].tolist())}
    dat = D.iloc[3:].reset_index(drop=True)

    def raw(tn, vn):
        t = pd.to_numeric(dat[col[tn]], errors="coerce").values
        v = pd.to_numeric(dat[col[vn]], errors="coerce").values
        m = np.isfinite(t) & np.isfinite(v)
        return t[m], v[m]
    # discharge onset as in validate_munkejord.measured (valid vessel sensor, first 5 bar drop)
    sensor = "PT163" if np.nanmax(raw("tPT163", "PT163")[1]) > 5.0 else "PT162"
    tp, p = raw("t" + sensor, sensor)
    p0 = np.nanmax(p[:200]); t0 = tp[np.where(p < p0 - 5.0)[0][0]]
    tw, w = raw("tWeight", "Weight")
    t160, p160 = raw("tPT160", "PT160")
    tT, T160 = raw("tTT", "TT160")
    t166, p166 = raw("tPT166", "PT166")
    out = dict(tw=tw - t0, w=w, t160=t160 - t0, p160=p160, tT=tT - t0, T160=T160,
               t166=t166 - t0, p166=p166)
    for ch in ("TT111", "TT151"):   # outer wall, 77 and 5 cm
        tt, v = raw("tTT", ch)
        out["t" + ch], out[ch] = tt - t0, v
    return out


def measured_flux(tw, w, area):
    """Mass flux [kg/m2/s] at each weight sample: line through the five nearest samples."""
    G = np.full(len(tw), np.nan)
    for i in range(2, len(tw) - 2):
        G[i] = -np.polyfit(tw[i - 2:i + 3], w[i - 2:i + 3], 1)[0] / area
    return G


def hem_from_inlet(rm, P, T, liquid, area):
    """HEM (C_d = 1) mass flux and throat pressure from a measured single-phase inlet state."""
    Tc = 304.1282
    if P >= 73.77e5 or T >= Tc:
        r = rm.dense_leak_rate(T, P, 1.0, area)
    else:
        Tsat = CP.PropsSI("T", "P", P, "Q", 0, "CO2")
        if liquid:
            if T < Tsat - 0.05:
                r = rm.dense_leak_rate(T, P, 1.0, area)
            else:  # at or above saturation: saturated liquid feed
                h0, s0, rho0, T0 = rm.stagnation(P, "liquid")
                r = rm.hem_rate_from_stagnation(h0, s0, rho0, T0, P, 1.0, area)
        else:
            if T > Tsat + 0.05:
                r = rm.gas_leak_rate(T, P, 1.0, area)
            else:  # at or below saturation: saturated vapour feed
                h0, s0, rho0, T0 = rm.stagnation(P, "gas")
                r = rm.hem_rate_from_stagnation(h0, s0, rho0, T0, P, 1.0, area)
    return r["mdot"] / area, r.get("P_throat", np.nan)


def main():
    from hyddown.co2_release_cp import CO2ReleaseModelCP
    rm = CO2ReleaseModelCP(back_pressure=101325.0, atm_pressure=101325.0)
    out = {"published": PUBLISHED, "tests": {}}
    for name, (a_min, b_min) in WINDOWS.items():
        d = load(name)
        area = math.pi * (NOZZLE[name] / 1000.0) ** 2 / 4.0
        Gm = measured_flux(d["tw"], d["w"], area)
        a, b = 60.0 * a_min, 60.0 * b_min
        sel = (d["tw"] >= a) & (d["tw"] <= b) & np.isfinite(Gm) & (Gm > 0)
        ts = d["tw"][sel]; Gs = Gm[sel]
        Pin = np.interp(ts, d["t160"], d["p160"]) * 1e5
        Tin = np.interp(ts, d["tT"], d["T160"]) + 273.15
        Gh, Pth = [], []
        for P, T in zip(Pin, Tin):
            try:
                g, pt = hem_from_inlet(rm, P, T, RISER[name], area)
            except Exception:  # noqa: BLE001
                g, pt = np.nan, np.nan
            Gh.append(g); Pth.append(pt)
        Gh = np.array(Gh); Pth = np.array(Pth)
        Pch = np.interp(ts, d["t166"], d["p166"]) * 1e5
        # full HydDown run over the same window (where the run extends)
        run = dict(np.load(os.path.join(res.CACHE, name + ".npz")))
        inrun = ts <= run["time_array"][-1]
        Gfull = np.interp(ts[inrun], run["time_array"], run["mass_rate"]) / area
        ok = np.isfinite(Gh)
        wad = lambda G, M: float(100 * np.sum(np.abs(G - M)) / np.sum(M))  # noqa: E731
        rec = dict(window_s=[a, b], n=int(ok.sum()),
                   aad_nozzle=float(100 * np.mean(np.abs(Gh[ok] / Gs[ok] - 1))),
                   bias_nozzle=float(100 * np.mean(Gh[ok] / Gs[ok] - 1)),
                   wad_nozzle=wad(Gh[ok], Gs[ok]),
                   aad_full=float(100 * np.mean(np.abs(Gfull / Gs[inrun] - 1))) if inrun.any() else None,
                   bias_full=float(100 * np.mean(Gfull / Gs[inrun] - 1)) if inrun.any() else None,
                   wad_full=wad(Gfull, Gs[inrun]) if inrun.any() else None,
                   full_coverage=float(inrun.mean()),
                   aad_choke=float(100 * np.nanmean(np.abs(Pth[ok] / Pch[ok] - 1))),
                   G_meas_mean=float(np.mean(Gs)))
        out["tests"][name] = rec
        print(f"{name}: window {a:.0f}-{b:.0f} s  n={rec['n']}  nozzle AAD {rec['aad_nozzle']:.1f}% "
              f"(bias {rec['bias_nozzle']:+.1f}%, flux-weighted {rec['wad_nozzle']:.1f}%)  "
              f"full AAD {rec['aad_full']:.1f}% (flux-weighted {rec['wad_full']:.1f}%)  "
              f"choke AAD {rec['aad_choke']:.1f}%", flush=True)
    groups = {"no riser": ("Exp71", "Exp72", "Exp75"), "riser 8.0 mm": ("Exp52", "Exp53"),
              "riser 6.5 mm": ("Exp56", "Exp57"), "riser 4.5 mm": ("Exp45", "Exp46")}
    out["groups"] = {g: {k: float(np.mean([out["tests"][c][k] for c in cs if out["tests"][c][k] is not None]))
                         for k in ("aad_nozzle", "bias_nozzle", "wad_nozzle", "aad_full", "bias_full",
                                   "wad_full", "aad_choke")}
                     for g, cs in groups.items()}
    # retained dry ice, Exp71 (theirs 8.6 vs 8.4 kg measured)
    run71 = dict(np.load(os.path.join(res.CACHE, "Exp71.npz")))
    out["Exp71_dryice_hyddown"] = float(run71["m_solid"][-1])
    os.makedirs(res.OUT, exist_ok=True)
    json.dump(out, open(os.path.join(res.OUT, "wp4_massflux.json"), "w"), indent=1)
    L = [r"\begin{tabular}{lccccc}", r"\toprule",
         r" & \multicolumn{4}{c}{Mass-flux deviation (\%)} & Choke $P$ (\%) \\",
         r" & \multicolumn{2}{c}{HEM, measured inlet} & \multicolumn{2}{c}{HydDown full model} & \\",
         r"Tests & SINTEF & HydDown & mean abs. & flux-weighted & HydDown HEM \\", r"\midrule"]
    for g in groups:
        G = out["groups"][g]
        L.append(f"{g} & {PUBLISHED[g]:.1f} & {G['aad_nozzle']:.1f} & {G['aad_full']:.1f} & "
                 f"{G['wad_full']:.1f} & {G['aad_choke']:.1f} \\\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_wp4_massflux.tex"), "w").write("\n".join(L) + "\n")
    print(json.dumps(out["groups"], indent=1), "\nExp71 dry ice HydDown", out["Exp71_dryice_hyddown"])


# ----------------------------------------------------------------------------- Fig. 6 comparison
FIG6 = os.path.join(REPO, "validation", "ijggc", "sintef_fig6_curves.json")
APPX = os.path.join(REPO, "validation", "ijggc", "sintef_appendix_curves.json")  # Figs. A.9-A.12
ALL_TESTS = ("Exp71", "Exp72", "Exp75", "Exp52", "Exp53", "Exp56", "Exp57", "Exp45", "Exp46")
FIG6_SENSORS = {"P_vessel": None, "mass": None, "TT114": 0.77, "TT154": 0.05,
                "TT112": 0.77, "TT152": 0.05, "TT111": 0.77, "TT151": 0.05}
FIG6_LABEL = {"P_vessel": r"Vessel pressure (bar)", "mass": r"Inventory (kg)",
              "TT114": r"Fluid, 77\,cm, TT114 (K)", "TT154": r"Fluid, 5\,cm, TT154 (K)",
              "TT112": r"Inner wall, 77\,cm, TT112 (K)", "TT152": r"Inner wall, 5\,cm, TT152 (K)",
              "TT111": r"Outer wall, 77\,cm, TT111 (K)", "TT151": r"Outer wall, 5\,cm, TT151 (K)"}


def plateau(t, P, smooth=1):
    """Start and end [s] of the triple-point plateau, as in the WP3 metrics: first time at or
    below 5.4 bar, last time at or above 5.0 bar (running median of `smooth` samples)."""
    return res.first_time(t, P, 5.4), res.last_time(t, res.running_median(P, smooth), 5.0)


def run_2d(test):
    """Test with the opt-in 2-D conjugate wall (geometry of the paper's Exp53_2dwall.yml), wall
    temperatures sampled at the thermocouple heights; cached as <test>_2d_h.npz."""
    import copy
    import yaml
    import CoolProp  # noqa: F401
    from hyddown.hdclass import HydDown
    d = yaml.safe_load(open(os.path.join(res.SUPP, "sintef", test + ".yml")))
    d["vessel"].update(yaml.safe_load(open(os.path.join(res.SUPP, "sintef", "Exp53_2dwall.yml")))["vessel"])
    for dt in (d["calculation"]["time_step"], 0.02):
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.wall2d_report_heights = [0.77, 0.05]
            hd.run(disable_pbar=True); break
        except Exception:  # noqa: BLE001
            if dt == 0.02:
                raise
    keep = {k: np.asarray(getattr(hd, k), float) for k in res.KEEP if hasattr(hd, k)}
    keep.update(T_wall_h_in=np.asarray(hd.T_wall_h_in), T_wall_h_out=np.asarray(hd.T_wall_h_out))
    np.savez_compressed(os.path.join(res.CACHE, test + "_2d_h.npz"), **keep)
    return test


def sensor_equivalents(d, g):
    """HydDown sensor equivalents on the time grid g: zone by the modelled level at each height;
    with the 2-D wall, TT1x2/TT1x1 are the inner/outer wall at the sensor height."""
    tm = d["time_array"]
    lvl = np.interp(g, tm, res.condensate_level(d))
    on = lambda k: np.interp(g, tm, d[k])  # noqa: E731
    out = {"P_vessel": on("P") / 1e5, "mass": on("mass_fluid")}
    for s, zs in FIG6_SENSORS.items():
        if zs is None:
            continue
        gas = zs > lvl
        if s.endswith("4"):
            out[s] = np.where(gas, on("T_gas"), on("T_liquid"))
        elif "T_wall_h_in" in d:
            k = 0 if zs > 0.5 else 1
            out[s] = np.interp(g, tm, d["T_wall_h_in" if s.endswith("2") else "T_wall_h_out"][:, k])
        else:
            out[s] = np.where(gas, on("T_vessel"), on("T_vessel_wetted"))
    return out


def fig6():
    import validate_munkejord as vm
    from concurrent.futures import ProcessPoolExecutor
    C = json.load(open(FIG6))
    if os.path.exists(APPX):
        C.update(json.load(open(APPX)))
    tests = [t for t in ALL_TESTS if t in C]
    z = zipfile.ZipFile(os.path.join(REPO, "background", "19589510.zip"))
    todo = [t for t in tests if not os.path.exists(os.path.join(res.CACHE, t + "_2d_h.npz"))]
    if todo:
        with ProcessPoolExecutor(max_workers=len(todo)) as ex:
            print("2-D wall runs:", list(ex.map(run_2d, todo)), flush=True)
    out = {}
    for test in tests:
        d = dict(np.load(os.path.join(res.CACHE, test + ".npz")))
        d2 = dict(np.load(os.path.join(res.CACHE, test + "_2d_h.npz")))
        tm = d["time_array"]
        end = min(tm[-1], max(C[test]["P_vessel"]["model"][-1][0], C[test]["P_vessel"]["exp"][-1][0]))
        g, P, W, fluid, iwall = vm.measured(z, test, end)
        raw = load(test)
        owall = np.vstack([np.interp(g, raw["t" + c], raw[c]) for c in ("TT111", "TT151")])
        meas = {"P_vessel": P, "mass": W, "TT114": fluid[1] + 273.15, "TT154": fluid[5] + 273.15,
                "TT112": iwall[1] + 273.15, "TT152": iwall[5] + 273.15,
                "TT111": owall[0] + 273.15, "TT151": owall[1] + 273.15}
        hyd, hyd2 = sensor_equivalents(d, g), sensor_equivalents(d2, g)
        sel = g >= 5.0
        rec = {"window_s": [5.0, float(g[-1])]}
        for s in FIG6_SENSORS:
            unit = 0.0 if s in ("P_vessel", "mass") else 273.15
            ser = {}
            for who in ("model", "exp"):
                a = np.array(C[test][s][who])
                ser[who] = np.interp(g, a[:, 0], a[:, 1] + unit, left=np.nan, right=np.nan)
            # a measured series plotted with a constant offset from the dataset (the Exp72 mass in
            # Fig. A.9 lies 3.4 kg below it throughout): the SINTEF/NTNU model is compared with the
            # measurement as they plotted it
            off = float(np.nanmedian((ser["exp"] - meas[s])[sel]))
            spread = float(np.nanstd((ser["exp"] - meas[s])[sel]))
            ref_sintef = meas[s] + off if abs(off) > 1.0 and spread < 0.5 * abs(off) else meas[s]
            if ref_sintef is not meas[s]:
                rec.setdefault("plot_offsets", {})[s] = off
            r = {}
            for who, y, ref in (("sintef", ser["model"], ref_sintef), ("hyddown", hyd[s], meas[s]),
                                ("hyddown_2d", hyd2[s], meas[s]), ("digitisation", ser["exp"], meas[s])):
                e = (y - ref)[sel]
                r[who] = {"rms": res.rms(e), "bias": res.bias(e)}
            rec[s] = r
            print(f"{test} {s:8s} RMS SINTEF {r['sintef']['rms']:6.2f} ({r['sintef']['bias']:+6.2f})  "
                  f"HydDown {r['hyddown']['rms']:6.2f} ({r['hyddown']['bias']:+6.2f})  "
                  f"2-D {r['hyddown_2d']['rms']:6.2f} ({r['hyddown_2d']['bias']:+6.2f})  "
                  f"digitisation {r['digitisation']['rms']:5.2f}", flush=True)
        if test == "Exp71":
            a = np.array(C[test]["P_vessel"]["model"])
            rec["plateau_s"] = {"measured": plateau(g, P, 21), "sintef": plateau(a[:, 0], a[:, 1]),
                                "hyddown": plateau(tm, d["P"] / 1e5),
                                "hyddown_2d": plateau(d2["time_array"], d2["P"] / 1e5)}
            rec["dry_ice_kg"] = {"measured": 8.4, "sintef": 8.6, "hyddown": float(d["m_solid"][-1]),
                                 "hyddown_2d": float(d2["m_solid"][-1])}
            print("Exp71 plateau [s]", rec["plateau_s"], "dry ice", rec["dry_ice_kg"])
        out[test] = rec
    json.dump(out, open(os.path.join(res.OUT, "wp4_fig6.json"), "w"), indent=1)
    L = [r"\begin{tabular}{lcccccc}", r"\toprule",
         r" & \multicolumn{3}{c}{Test 53 (riser)} & \multicolumn{3}{c}{Test 71 (no riser)} \\",
         r" & & \multicolumn{2}{c}{HydDown} & & \multicolumn{2}{c}{HydDown} \\",
         r"RMS deviation & SINTEF & lumped & 2-D wall & SINTEF & lumped & 2-D wall \\", r"\midrule"]
    for s in FIG6_SENSORS:
        row = [FIG6_LABEL[s]]
        for test in ("Exp53", "Exp71"):
            row += [f"{out[test][s][w]['rms']:.1f}" for w in ("sintef", "hyddown", "hyddown_2d")]
        L.append(" & ".join(row) + r" \\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_wp4_fig6.tex"), "w").write("\n".join(L) + "\n")

    # all nine tests (their Figs. 6 and A.9-A.12): RMS per quantity, temperatures averaged over the
    # two heights (77 and 5 cm)
    groups = {"P": ("P_vessel",), "M": ("mass",), "F": ("TT114", "TT154"), "I": ("TT112", "TT152"),
              "O": ("TT111", "TT151")}
    rm = lambda t, k, w: float(np.mean([out[t][s][w]["rms"] for s in groups[k]]))  # noqa: E731
    L = [r"\begin{tabular}{lccccccccccc}", r"\toprule",
         r" & \multicolumn{2}{c}{$P$ (bar)} & \multicolumn{2}{c}{$M$ (kg)} & \multicolumn{2}{c}{Fluid (K)} & "
         r"\multicolumn{3}{c}{Inner wall (K)} & \multicolumn{2}{c}{Outer wall (K)} \\",
         r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}\cmidrule(lr){8-10}\cmidrule(lr){11-12}",
         r"Test & S & H & S & H & S & H & S & H & H 2-D & S & H 2-D \\", r"\midrule"]
    for t in tests:
        lab = t + (" (riser)" if RISER[t] else "")
        L.append(f"{lab} & {rm(t, 'P', 'sintef'):.1f} & {rm(t, 'P', 'hyddown'):.1f} & {rm(t, 'M', 'sintef'):.1f} & "
                 f"{rm(t, 'M', 'hyddown'):.1f} & {rm(t, 'F', 'sintef'):.1f} & {rm(t, 'F', 'hyddown'):.1f} & "
                 f"{rm(t, 'I', 'sintef'):.1f} & {rm(t, 'I', 'hyddown'):.1f} & {rm(t, 'I', 'hyddown_2d'):.1f} & "
                 f"{rm(t, 'O', 'sintef'):.1f} & {rm(t, 'O', 'hyddown_2d'):.1f} \\\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_wp4_all.tex"), "w").write("\n".join(L) + "\n")


# ----------------------------------------------------------------------- VessFire, CARDICE test 5
# Read from Vaillant et al. (2021), Fig. 5 (raster; temperature axis -20 to -80 C at 5.33 px/K).
# The time axis is unlabelled; its evenly spaced gridlines, calibrated with the measured plateau
# onset and end of our test 5 record, are ~10 000 s apart and place the origin within 5 px of
# the first gridline. "EXPERIMENT_MIDDLE" in that figure is the fourth fluid thermocouple from the
# bottom (lowest in the vapour space): -35.9 C on the plateau and -39.3 C after it in our data.
VESSFIRE_T5 = {
    "gas_plateau_C": [-46.9, -49.2],          # start and end of the plateau
    "gas_after_C": [-68.1, -71.6],            # 45 000 to 55 000 s
    "exp_middle_plateau_C": [-34.3, -38.5],   # the measured trace plotted with it
    "plateau_px": {"measured": [252, 455], "vessfire": [252, 471]},
    "wall_gap_after_plateau_K": 10.0,         # stated in the text: a gap of 10 C, direction not given
}


# LedaFlow (Teberikler et al., 2022; text): test 5 run with the measured mass flow imposed and
# stopped at the triple point (no solid phase); test 6 to the end of the liquid release.
LEDAFLOW = {"T5": {"P_bar": "+1 (high)", "T_K": "+3 to +7 (high)", "window": "to the triple point"},
            "T6": {"P_bar": "up to -1.5 (low)", "T_K": "-3 to -7 (low)", "window": "whole test"}}


def cardice_tools():
    """HydDown on the basis of the VessFire (test 5) and LedaFlow (tests 5, 6) comparisons."""
    import csv
    rows = {r["case"]: r for r in csv.DictReader(open(os.path.join(res.OUT, "metrics_per_test.csv")))}

    def mean(tt, y, lo, hi):
        w = (tt >= lo) & (tt <= hi); return float(np.nanmean(y[w]))

    def runs(case):
        d = dict(np.load(os.path.join(res.CACHE, case + ".npz"))); return d, res.measured(case, d)
    # VessFire, test 5: plateau and post-plateau levels, plateau length
    d, m = runs("T5"); t = d["time_array"]; row = rows["T5"]
    a, b = float(row["t_tp_meas"]), float(row["t_tpend_meas"])
    vf = {"digitised": VESSFIRE_T5, "plateau_meas_s": [a, b]}
    for lab, (lo, hi) in (("plateau", (a, b)), ("after", (45000.0, 55000.0))):
        vf[lab] = {"meas_middle_C": mean(m["tF"], m["F"][3], lo, hi),
                   "meas_upper3_median_C": mean(m["tF"], np.nanmedian(m["F"][3:6], 0), lo, hi),
                   "hyddown_gas_C": mean(t, d["T_gas"], lo, hi) - 273.15,
                   "meas_wall_lowest_C": mean(m["tW"], m["W"][0], lo, hi),
                   "hyddown_wall_cond_C": mean(t, d["T_vessel_wetted"], lo, hi) - 273.15}
    px = VESSFIRE_T5["plateau_px"]
    vf["plateau_duration_ratio"] = {
        "vessfire": (px["vessfire"][1] - px["vessfire"][0]) / (px["measured"][1] - px["measured"][0]),
        "hyddown": (float(row["t_tpend_model"]) - float(row["t_tp_model"])) / (b - a)}
    # LedaFlow basis: pressure deviation and per-sensor mean fluid-temperature deviations
    lf = {"reported": LEDAFLOW}
    for case in ("T5", "T6"):
        d, m = runs(case); t = d["time_array"]
        hi = float(rows[case]["t_tp_meas"]) if case == "T5" else float(rows[case]["t_cmp_s"])
        Pm = np.interp(t, m["tP"], m["P"], left=np.nan, right=np.nan)
        w = (t >= 0) & (t <= hi)
        dP = d["P"][w] / 1e5 - Pm[w]
        dT = []
        for k in range(m["F"].shape[0]):   # vapour zone for the upper thermocouples
            Fm = np.interp(t, m["tF"], m["F"][k], left=np.nan, right=np.nan)
            model = d["T_gas"] if k in m["F_up"] else d["T_liquid"]
            dT.append(float(np.nanmean(model[w] - 273.15 - Fm[w])))
        j = int(np.nanargmax(np.abs(dP)))
        lf[case] = {"window_s": [0.0, hi], "P_bias_bar": float(np.nanmean(dP)), "P_rms_bar": res.rms(dP),
                    "P_maxdev_bar": float(dP[j]), "P_maxdev_t_s": float(t[w][j]),
                    "T_bias_per_sensor_K": dT, "upper_sensors": list(m["F_up"])}
    out = {"vessfire_T5": vf, "ledaflow": lf}
    json.dump(out, open(os.path.join(res.OUT, "wp4_cardice_tools.json"), "w"), indent=1)
    print(json.dumps({"vessfire_T5": {k: v for k, v in vf.items() if k != "digitised"},
                      "ledaflow": {k: v for k, v in lf.items() if k != "reported"}}, indent=1))
    table_cardice_tools(out)


def table_cardice_tools(out):
    """SI table: HydDown against VessFire (test 5) and LedaFlow (tests 5, 6) on their bases."""
    C = lambda x: f"${x:+.1f}$".replace("+-", "-")  # noqa: E731
    n = lambda x: f"${x:.1f}$"  # noqa: E731
    rng = lambda a, b: f"${a:.0f}$ to ${b:.0f}$"  # noqa: E731
    vf, lf, V = out["vessfire_T5"], out["ledaflow"], VESSFIRE_T5
    t5, t6 = lf["T5"], lf["T6"]
    lo5 = [x for k, x in enumerate(t5["T_bias_per_sensor_K"]) if k not in t5["upper_sensors"]]
    up5 = [x for k, x in enumerate(t5["T_bias_per_sensor_K"]) if k in t5["upper_sensors"]]
    col = lambda w: r">{\raggedright\arraybackslash}p{" + w + "}"  # noqa: E731
    L = [r"\begin{tabular}{" + "".join(col(w) for w in ("4.4cm", "1.7cm", "2.3cm", "3.5cm")) + "}", r"\toprule",
         r" & Measured & Other tool & HydDown \\", r"\midrule",
         r"\multicolumn{4}{l}{\emph{VessFire, test 5} \citep{Vaillant2021}} \\",
         rf"Vapour on the plateau ($^\circ$C) & {n(vf['plateau']['meas_middle_C'])} & "
         rf"{rng(*V['gas_plateau_C'])} & {n(vf['plateau']['hyddown_gas_C'])} \\",
         rf"Vapour, 45--55\,ks ($^\circ$C) & {n(vf['after']['meas_middle_C'])} & "
         rf"{rng(*V['gas_after_C'])} & {n(vf['after']['hyddown_gas_C'])} \\",
         rf"Plateau duration, relative to measured & 1 & ${vf['plateau_duration_ratio']['vessfire']:.2f}$ & "
         rf"${vf['plateau_duration_ratio']['hyddown']:.2f}$ \\",
         rf"Condensate-side wall, 45--55\,ks ($^\circ$C) & {n(vf['after']['meas_wall_lowest_C'])} & "
         rf"gap of 10\,K, computed minimum above (their Fig.~5) & {n(vf['after']['hyddown_wall_cond_C'])} \\",
         r"\midrule",
         r"\multicolumn{4}{l}{\emph{LedaFlow} \citep{Teberikler2022}} \\",
         rf"Test 5 to the triple point: pressure (bar) & & about $+1$ & mean {C(t5['P_bias_bar'])}, "
         rf"RMS {n(t5['P_rms_bar'])} \\",
         rf"Test 5 to the triple point: fluid temperatures (K) & & $+3$ to $+7$ & "
         rf"liquid {C(min(lo5))} to {C(max(lo5))}; vapour {C(max(up5))} to {C(min(up5))} \\",
         rf"Test 6: pressure (bar) & & down to $-1.5$ & mean {C(t6['P_bias_bar'])}, "
         rf"RMS {n(t6['P_rms_bar'])}; down to {C(t6['P_maxdev_bar'])} with gas only \\",
         rf"Test 6: fluid temperatures (K) & & $-3$ to $-7$ & "
         rf"{C(min(t6['T_bias_per_sensor_K']))} to {C(max(t6['T_bias_per_sensor_K']))} \\",
         r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_wp4_cardice_tools.tex"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    if "--fig6-only" not in sys.argv:
        main()
    fig6()
    cardice_tools()
