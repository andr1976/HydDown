"""IJGGC revision: model runs, quantitative validation metrics and result tables.

Runs every paper input (``paper/supplementary/{cardice,sintef}/*.yml``), compares each run with
the measured data and writes:

  paper/revision/metrics/metrics_per_test.csv   all metrics, one row per test
  paper/revision/metrics/table_cardice.tex      CARDICE results (revised Table 5)
  paper/revision/metrics/table_sintef.tex       ECCSEL/SINTEF results (new table)
  paper/revision/metrics/table_metrics.tex      RMS deviations, all 15 tests

Alignment: CARDICE measured traces are shifted so that the measured and the modelled
inventory have fallen by 2 kg at the same time (discharge onset); the ECCSEL/SINTEF traces are
already referenced to the onset of the depressurisation (``validate_munkejord.measured``).

Measured references. CARDICE: as in the paper, vapour = three uppermost fluid thermocouples,
liquid/solid = three lowest; gas-contact wall = three uppermost inside-wall thermocouples,
condensate-contact wall = four lowest. ECCSEL/SINTEF (thermocouples at 0.95, 0.77, 0.59, 0.41,
0.23 and 0.05 m): level-aware, i.e. the sensors above the modelled condensate level are the
reference for the gas zone and gas-contact wall, those below for the condensate zone and wall;
sensors within the thermocouple position uncertainty (+/-3.4 cm) of the level are left out. At
and below the triple point (porous dry-ice bed of unknown height) the three uppermost sensors
are the gas reference and the lowest the condensate reference. The
SINTEF time-series metrics start at 5 s (the dense-phase flash is not resolved at 0.5 Hz).
RMS deviations are taken against the median of the reference sensors; the "in band" fraction
is the share of time the model lies within the reference min-max band widened by the
thermocouple uncertainty.

Instrument uncertainties: CARDICE pressure +/-0.2 bar, type-K class-1 thermocouples +/-1.5 K,
load cells 4 x +/-0.1 kg (Jamois et al., 2023); ECCSEL/SINTEF pressure +/-0.15 bar,
temperature +/-1.1 K, weight 0.3 % (Hoydalsvik et al., 2026).

Run from the repo root with CoolProp 8.0.0:  python scripts/ijggc_results.py [--rerun]
Model runs are cached in validation/ijggc/runs/ (git-ignored).
"""
import argparse
import copy
import csv
import os
import sys
import warnings
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from decimal import ROUND_HALF_UP, Decimal

import numpy as np
import yaml

warnings.filterwarnings("ignore")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
sys.path.insert(0, os.path.join(REPO, "src"))
SUPP = os.path.join(REPO, "paper", "supplementary")
# trial variants: alternative CARDICE inputs, run cache and output directory (environment)
CARDICE_DIR = os.environ.get("IJGGC_CARDICE_DIR", os.path.join(SUPP, "cardice"))
CACHE = os.environ.get("IJGGC_CACHE", os.path.join(REPO, "validation", "ijggc", "runs"))
OUT = os.environ.get("IJGGC_OUT", os.path.join(REPO, "paper", "revision", "metrics"))

# case: (input file, campaign, release, label)
CASES = {}
for n, rel in ((5, "gas"), (6, "liquid"), (7, "gas"), (8, "liquid"), (9, "gas"), (10, "liquid")):
    CASES[f"T{n}"] = (os.path.join(CARDICE_DIR, f"CARDICE_test{n}.yml"), "cardice", rel, f"{n}")
for e, rel in (("Exp71", "gas"), ("Exp72", "gas"), ("Exp75", "gas"), ("Exp52", "liquid"),
               ("Exp53", "liquid"), ("Exp56", "liquid"), ("Exp57", "liquid"), ("Exp45", "liquid"),
               ("Exp46", "liquid")):
    CASES[e] = (os.path.join(SUPP, "sintef", f"{e}.yml"), "sintef", rel, e)
CASES["Exp71_2d"] = (os.path.join(SUPP, "sintef", "Exp71_2dwall.yml"), "sintef", "gas", "Exp71 (2-D wall)")
CASES["Exp72_2d"] = (os.path.join(SUPP, "sintef", "Exp72_2dwall.yml"), "sintef", "gas", "Exp72 (2-D wall)")
CASES["Exp53_2d"] = (os.path.join(SUPP, "sintef", "Exp53_2dwall.yml"), "sintef", "liquid", "Exp53 (2-D wall)")

KEEP = ["time_array", "P", "T_gas", "T_liquid", "T_vessel", "T_vessel_wetted", "m_gas", "m_liquid",
        "m_solid", "mass_fluid", "mass_rate", "liquid_level", "x_solid_atm", "T_cyl_in_dry",
        "T_cyl_in_wet", "E_fluid", "E_wall", "H_out_cum", "Q_ext_cum", "E_leak_cum"]

U = {"cardice": {"P": 0.2, "T": 1.5, "M": 0.4}, "sintef": {"P": 0.15, "T": 1.1, "M": None}}
SINTEF_Z = np.array([0.95, 0.77, 0.59, 0.41, 0.23, 0.05])  # thermocouple heights [m]
SINTEF_A = np.pi * 0.1365 ** 2                            # vessel cross-section [m2]
SINTEF_DZ = 0.034                                         # thermocouple position uncertainty [m]
RHO_SOLID = 1565.0                                        # dry ice density near the triple point


# ----------------------------------------------------------------------------------- model runs
def run_one(case):
    import CoolProp  # noqa: F401  (load CoolProp before pandas/pyarrow, see the dev-wheel crash)
    sys.path.insert(0, os.path.join(REPO, "src"))
    from hyddown.hdclass import HydDown
    d = yaml.safe_load(open(CASES[case][0]))
    dts = [d["calculation"]["time_step"]]
    if CASES[case][1] == "sintef" and dts[0] > 0.02:
        dts.append(0.02)  # near-triple flash fall-back, as documented in the input files
    err = None
    for dt in dts:
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.run(disable_pbar=True); err = None; break
        except Exception as e:  # noqa: BLE001
            err = repr(e)
    if err:
        return case, err
    out = {k: np.asarray(getattr(hd, k), dtype=float) for k in KEEP if hasattr(hd, k)}
    out["dt"] = np.array(dt)
    np.savez_compressed(os.path.join(CACHE, case + ".npz"), **out)
    return case, None


def run_all(cases, rerun=False, workers=17):
    os.makedirs(CACHE, exist_ok=True)
    todo = [c for c in cases if rerun or not os.path.exists(os.path.join(CACHE, c + ".npz"))]
    if not todo:
        return
    with ProcessPoolExecutor(max_workers=min(workers, len(todo))) as ex:
        for f in as_completed([ex.submit(run_one, c) for c in todo]):
            c, err = f.result()
            print(f"  run {c}: {'ok' if err is None else 'FAILED ' + err}", flush=True)


# ----------------------------------------------------------------------------------- measured data
def measured(case, model):
    camp = CASES[case][1]
    if camp == "cardice":
        import validate_cardice_reconciled as vcr
        n = int(case[1:]); pfx = vcr.TESTMAP[n]
        P = vcr.rd(pfx, "pressures"); M = vcr.rd(pfx, "mass-flowrate")
        IT = vcr.rd(pfx, "internal-temperatures"); WT = vcr.rd(pfx, "inside-wall-temperatures")
        okp = np.isfinite(P.iloc[:, 0].values) & np.isfinite(P.iloc[:, 1].values)
        c = n in vcr.COLLAPSE_GAPS
        tP, ps = vcr.merge_across_gaps(P.iloc[:, 0].values[okp], P.iloc[:, 1].values[okp], collapse=c)
        tM, mm = vcr.merge_across_gaps(M.iloc[:, 0].values, M.iloc[:, 1].values, collapse=c)
        tF, Tc = vcr.merge_across_gaps(IT.iloc[:, 0].values, IT.iloc[:, 1:7].values.T, destep=True, collapse=c)
        tW, Wc = vcr.merge_across_gaps(WT.iloc[:, 0].values, WT.iloc[:, 1:8].values.T, destep=True, collapse=c)
        shift = onset_2kg(tM, mm) - onset_2kg(model["time_array"], model["mass_fluid"])
        return dict(camp=camp, shift=shift, tP=tP - shift, P=ps, tM=tM - shift, M=mm,
                    tF=tF - shift, F=Tc, F_up=[3, 4, 5], F_lo=[0, 1, 2],
                    tW=tW - shift, W=Wc, W_up=[4, 5, 6], W_lo=[0, 1, 2, 3])
    import validate_munkejord as vm
    name = case.replace("_2d", "")
    ET = float(model["time_array"][-1])
    z = zipfile.ZipFile(os.path.join(REPO, "background", "19589510.zip"))
    g, Pavg, W, fluid, iwall = vm.measured(z, name, ET)
    return dict(camp=camp, shift=0.0, tP=g, P=Pavg, tM=g, M=W, tF=g, F=fluid, tW=g, W=iwall)


def onset_2kg(t, m):
    m0 = np.nanmedian(m[:5]) if len(m) > 5 else m[0]
    i = np.where(m < m0 - 2.0)[0]
    return float(t[i[0]]) if len(i) else float(t[0])


# ----------------------------------------------------------------------------------- metrics
def rms(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.sqrt(np.mean(x ** 2))) if len(x) else np.nan


def bias(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.mean(x)) if len(x) else np.nan


def running_median(y, n):
    y = np.asarray(y, float)
    pad = np.pad(y, n // 2, mode="edge")
    return np.nanmedian(np.lib.stride_tricks.sliding_window_view(pad, n), axis=1)


def last_time(t, y, thr):
    i = np.where(np.asarray(y) >= thr)[0]
    return float(t[i[-1]]) if len(i) else np.nan


def first_time(t, y, thr, below=True, after=None):
    ok = (y <= thr) if below else (y >= thr)
    if after is not None:
        ok &= t > after
    i = np.where(ok & np.isfinite(y))[0]
    return float(t[i[0]]) if len(i) else np.nan


def condensate_level(d):
    """Modelled condensate (liquid + dry ice) level [m] in the vertical SINTEF cylinder."""
    lvl = np.nan_to_num(d["liquid_level"]) + d["m_solid"] / (RHO_SOLID * SINTEF_A)
    return lvl


def references(case, d, m, t):
    """Measured reference series on the model time grid: (gas median, gas min, gas max,
    cond. median, cond. min, cond. max) for the fluid and the inside wall."""
    on = lambda tt, yy: np.vstack([np.interp(t, tt, y, left=np.nan, right=np.nan) for y in np.atleast_2d(yy)])
    F, W = on(m["tF"], m["F"]), on(m["tW"], m["W"])
    if m["camp"] == "cardice":
        def stats(A, idx):
            S = A[idx]; return np.nanmedian(S, 0), np.nanmin(S, 0), np.nanmax(S, 0)
        return stats(F, m["F_up"]) + stats(F, m["F_lo"]), stats(W, m["W_up"]) + stats(W, m["W_lo"])
    lvl = condensate_level(d)
    # sensors within the thermocouple position uncertainty of the level are not attributed
    above = SINTEF_Z[:, None] > lvl[None, :] + SINTEF_DZ
    below = SINTEF_Z[:, None] < lvl[None, :] - SINTEF_DZ
    # at and below the triple point the porous dry-ice bed stands higher than its dense-solid
    # volume and its height is not known: use the three uppermost sensors for the gas and the
    # lowest for the bed
    sub = (d["P"] / 1e5 < 5.3)[None, :]
    above = np.where(sub, (SINTEF_Z >= 0.59)[:, None], above)
    below = np.where(sub, (SINTEF_Z <= 0.05)[:, None], below)

    def split(A):
        up = np.where(above, A, np.nan); lo = np.where(below, A, np.nan)
        return (np.nanmedian(up, 0), np.nanmin(up, 0), np.nanmax(up, 0),
                np.nanmedian(lo, 0), np.nanmin(lo, 0), np.nanmax(lo, 0))
    return split(F), split(W)


def compute(case, d, m):
    camp, rel = CASES[case][1], CASES[case][2]
    u = U[camp]
    t = d["time_array"]
    on = lambda tt, yy: np.interp(t, tt, yy, left=np.nan, right=np.nan)
    Pm, Mm = d["P"] / 1e5, d["mass_fluid"]
    Pe, Me = on(m["tP"], m["P"]), on(m["tM"], m["M"])
    alive = Mm > 0.02
    cond = (d["m_liquid"] + d["m_solid"]) > (0.1 if camp == "cardice" else 0.05)
    two_d = case.endswith("_2d") and "T_cyl_in_dry" in d and np.any(np.isfinite(d["T_cyl_in_dry"]))
    Tgw = (d["T_cyl_in_dry"] if two_d else d["T_vessel"]) - 273.15
    Tww = (d["T_cyl_in_wet"] if two_d else d["T_vessel_wetted"]) - 273.15
    Tg = np.where(alive, d["T_gas"] - 273.15, np.nan)
    Tl = np.where(alive & cond, d["T_liquid"] - 273.15, np.nan)
    if rel == "liquid":
        # liquid-space releases: the condensate is compared up to the modelled drain time, as the
        # coldest wall below; after it the condensate zone is a heel of a few grams (or its dry ice)
        # that the thermocouples do not represent
        Tl = np.where(t <= first_time(t, Mm, 0.1 * Mm[0]), Tl, np.nan)
    Tww = np.where(cond, Tww, np.nan)
    # ECCSEL/SINTEF: the dense-phase flash (120 -> ~50 bar) completes within ~1 s, which the 0.5 Hz
    # record cannot resolve, so the time-series metrics start at 5 s
    if camp == "sintef":
        late = t >= 5.0
        Pm, Mm_s = np.where(late, Pm, np.nan), np.where(late, Mm, np.nan)
        Tg, Tl, Tgw, Tww = (np.where(late, x, np.nan) for x in (Tg, Tl, Tgw, Tww))
    else:
        Mm_s = Mm
    (fg, fgl, fgh, fl, fll, flh), (wg, wgl, wgh, wl, wll, wlh) = references(case, d, m, t)

    def inband(model, lo, hi):
        ok = np.isfinite(model) & np.isfinite(lo) & np.isfinite(hi)
        return float(np.mean((model[ok] >= lo[ok] - u["T"]) & (model[ok] <= hi[ok] + u["T"]))) if ok.any() else np.nan

    r = dict(case=case, campaign=camp, release=rel, dt=float(d["dt"]), align_shift_s=m["shift"],
             P_rmse=rms(Pm - Pe), P_bias=bias(Pm - Pe), M_rmse=rms(Mm_s - Me), M_bias=bias(Mm_s - Me),
             Tgas_rmse=rms(Tg - fg), Tgas_bias=bias(Tg - fg), Tgas_inband=inband(Tg, fgl, fgh),
             Tcond_rmse=rms(Tl - fl), Tcond_bias=bias(Tl - fl), Tcond_inband=inband(Tl, fll, flh),
             Twg_rmse=rms(Tgw - wg), Twg_bias=bias(Tgw - wg), Twg_inband=inband(Tgw, wgl, wgh),
             Twc_rmse=rms(Tww - wl), Twc_bias=bias(Tww - wl), Twc_inband=inband(Tww, wll, wlh))
    r["P0"] = float(d["P"][0] / 1e5); r["P_rmse_rel"] = r["P_rmse"] / r["P0"]
    r["m0_model"] = float(Mm[0])
    r["m0_meas"] = float(np.nanmedian(m["M"][(m["tM"] > -60) & (m["tM"] < 0)])) if np.any((m["tM"] > -60) & (m["tM"] < 0)) else float(Me[np.isfinite(Me)][0])
    r["M_rmse_rel"] = r["M_rmse"] / r["m0_model"]
    # retained inventory: model and measurement compared at the same time, the earlier of the
    # end of the simulation and the end of the measured record
    tend = float(t[-1])
    t_last = float(m["tM"][np.isfinite(m["M"])][-1])
    t_cmp = min(tend, t_last)
    r["t_end_s"] = tend
    r["t_cmp_s"] = t_cmp
    r["m_end_model"] = float(np.interp(t_cmp, t, Mm))
    r["m_end_meas"] = float(np.nanmedian(m["M"][(m["tM"] > t_cmp - 30) & (m["tM"] <= t_cmp)]))
    r["dryice_model"] = float(np.interp(t_cmp, t, d["m_solid"]))
    r["dryice_peak_model"] = float(np.max(d["m_solid"]))
    if rel == "liquid":
        r["t_drain_model"] = first_time(t, Mm, 0.1 * Mm[0])
        r["t_drain_meas"] = first_time(m["tM"], m["M"], 0.1 * r["m0_meas"], after=0.0)
    # coldest condensate-contact wall: model while condensate present; measured: lowest sensor.
    # Liquid-space releases: model and measurement each up to their drain time, since after the
    # drain the modelled condensate-contact node is a strip under a heel of a few grams, below the
    # lowest thermocouple
    Twm = np.where(t <= r["t_drain_model"], Tww, np.nan) if rel == "liquid" else Tww
    r["Twc_min_model"] = float(np.nanmin(Twm)) if np.any(np.isfinite(Twm)) else np.nan
    lo_idx = m.get("W_lo")
    Wsel = m["W"][lo_idx] if lo_idx else m["W"]  # SINTEF: coldest inside-wall sensor of all six
    win = (m["tW"] >= 0) & (m["tW"] <= (r["t_drain_meas"] if rel == "liquid" else tend))
    r["Twc_min_meas"] = float(np.nanmin(Wsel[:, win]))
    r["Tgas_min_model"] = float(np.nanmin(Tg))
    # events (time from discharge onset)
    tP = m["tP"]
    for lab, thr in (("t_tp", 5.4), ("t_2bar", 2.0)):
        r[lab + "_model"] = first_time(t, d["P"] / 1e5, thr)
        r[lab + "_meas"] = first_time(tP, m["P"], thr, after=0.0)
    # plateau end: last time at or above 5.0 bar (running median of 21 samples). The measured
    # pressure undershoots the triple point for 10-20 s at the plateau onset (delayed dry-ice
    # nucleation), so the first crossing of 5.0 bar after the onset is not the plateau end.
    r["t_tpend_model"] = last_time(t, d["P"] / 1e5, 5.0) if rel == "gas" else np.nan
    r["t_tpend_meas"] = last_time(tP, running_median(m["P"], 21), 5.0) if rel == "gas" else np.nan
    L = d.get("E_leak_cum")
    if L is not None and np.any(np.isfinite(L)):
        j = np.where(np.isfinite(L))[0][-1]
        r["energy_residual_pct"] = float(100 * L[j] / max(abs(d["H_out_cum"][j]) + abs(d["Q_ext_cum"][j]), 1.0))
    return r


# ----------------------------------------------------------------------------------- tables
def f(x, n=1):
    if x is None or not np.isfinite(x):
        return "--"
    # half-up on the decimal value (the format rounds the binary value half-to-even: 0.25 -> 0.2);
    # round to 9 decimals first so that time-grid noise (104.49999999999 for 104.5) does not round down
    s = str(Decimal(repr(round(float(x), 9))).quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP))
    if s.startswith("-") and float(s) == 0.0:
        return s[1:]  # no "-0.0" (load-cell zero)
    return f"${s}$" if s.startswith("-") else s  # typeset negatives with a minus sign


def write_tables(rows):
    os.makedirs(OUT, exist_ok=True)
    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(OUT, "metrics_per_test.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys); w.writeheader(); w.writerows(rows)
    R = {r["case"]: r for r in rows}

    def tm(r, k, sc=1.0, n=0):  # model / measured time pair
        return f"{f(r[k + '_model'] / sc, n)} / {f(r[k + '_meas'] / sc, n)}"

    def plateau(r, sc, n):  # plateau duration, model / measured (vapour-space releases)
        if r["release"] != "gas":
            return "--"
        return (f"{f((r['t_tpend_model'] - r['t_tp_model']) / sc, n)} / "
                f"{f((r['t_tpend_meas'] - r['t_tp_meas']) / sc, n)}")

    def gas(r, k, sc, n):  # event of the vapour-space releases only
        return tm(r, k, sc, n) if r["release"] == "gas" else "--"

    def liq(r, k, sc, n):  # event of the liquid-space releases only
        return tm(r, k, sc, n) if r["release"] != "gas" else "--"

    head2 = (r"Test & model/meas. & & model/meas. & model & model/meas. & model/meas. & model/meas. & "
             r"model/meas. & model/meas. \\")

    # CARDICE (Table 7)
    lines = [r"\begin{tabular}{lccccccccc}", r"\toprule",
             r" & $m_0$ (kg) & $t$ (h) & Inventory at $t$ (kg) & Dry ice (kg) & $T_{w,\min}^{w}$ ($^\circ$C) & "
             r"$t_\text{tp}$ (h) & Plateau (h) & $t_\text{drain}$ (h) & $t_\text{2 bar}$ (h) \\", head2, r"\midrule"]
    for c in ("T5", "T6", "T7", "T8", "T9", "T10"):
        r = R[c]
        lines.append(f"{c[1:]} ({r['release']}) & {f(r['m0_model'],0)} / {f(r['m0_meas'],0)} & "
                     f"{f(r['t_cmp_s'] / 3600, 1)} & "
                     f"{f(r['m_end_model'],0)} / {f(r['m_end_meas'],0)} & {f(r['dryice_model'],0)} & "
                     f"{f(r['Twc_min_model'],0)} / {f(r['Twc_min_meas'],0)} & "
                     f"{gas(r, 't_tp', 3600, 2)} & {plateau(r, 3600, 2)} & "
                     f"{liq(r, 't_drain', 3600, 2)} & {tm(r, 't_2bar', 3600, 2)} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(OUT, "table_cardice.tex"), "w").write("\n".join(lines) + "\n")

    # ECCSEL/SINTEF (Table 8)
    lines = [r"\begin{tabular}{lccccccccc}", r"\toprule",
             r" & $m_0$ (kg) & $t$ (s) & Inventory at $t$ (kg) & Dry ice (kg) & $T_{w,\min}^{w}$ ($^\circ$C) & "
             r"$t_\text{tp}$ (s) & Plateau (s) & $t_\text{drain}$ (s) & $t_\text{2 bar}$ (s) \\", head2, r"\midrule"]
    for c in ("Exp71", "Exp72", "Exp75", "Exp52", "Exp53", "Exp56", "Exp57", "Exp45", "Exp46"):
        r = R[c]
        lines.append(f"{c} ({r['release']}) & "
                     f"{f(r['m0_model'],1)} / {f(r['m0_meas'],1)} & {f(r['t_cmp_s'],0)} & "
                     f"{f(r['m_end_model'],1)} / {f(r['m_end_meas'],1)} & {f(r['dryice_model'],1)} & "
                     f"{f(r['Twc_min_model'],0)} / {f(r['Twc_min_meas'],0)} & "
                     f"{gas(r, 't_tp', 1, 0)} & {plateau(r, 1, 0)} & {liq(r, 't_drain', 1, 1)} & "
                     f"{tm(r, 't_2bar', 1, 0)} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(OUT, "table_sintef.tex"), "w").write("\n".join(lines) + "\n")

    # group means (CARDICE gas / liquid, SINTEF no riser / riser), lumped-wall runs only
    import json
    groups = {"cardice_gas": ("T5", "T7", "T9"), "cardice_liquid": ("T6", "T8", "T10"),
              "sintef_gas": ("Exp71", "Exp72", "Exp75"),
              "sintef_riser": ("Exp52", "Exp53", "Exp56", "Exp57", "Exp45", "Exp46")}
    keys_g = ["P_rmse", "M_rmse", "M_rmse_rel", "Tgas_rmse", "Tcond_rmse", "Twg_rmse", "Twc_rmse",
              "Tgas_inband", "Tcond_inband", "Twg_inband", "Twc_inband", "energy_residual_pct"]
    summ = {g: {k: float(np.nanmean([R[c].get(k, np.nan) for c in cs if c in R])) for k in keys_g}
            for g, cs in groups.items()}
    json.dump(summ, open(os.path.join(OUT, "summary_groups.json"), "w"), indent=1)

    # RMS metrics, all tests
    lines = [r"\begin{tabular}{lcccccc}", r"\toprule",
             r"Test & $P$ (bar) & $M$ (kg) & $T_g$ (K) & $T_{l/s}$ (K) & $T_w$ (K) & $T_w^{w}$ (K) \\", r"\midrule"]
    for c in ("T5", "T6", "T7", "T8", "T9", "T10", "Exp71", "Exp72", "Exp75", "Exp52", "Exp53", "Exp56",
              "Exp57", "Exp45", "Exp46"):
        r = R[c]; lab = f"CARDICE {c[1:]}" if r["campaign"] == "cardice" else c
        lines.append(f"{lab} & {f(r['P_rmse'],2)} & {f(r['M_rmse'],1)} & {f(r['Tgas_rmse'])} & "
                     f"{f(r['Tcond_rmse'])} & {f(r['Twg_rmse'])} & {f(r['Twc_rmse'])} \\\\")
    lines.append(r"\midrule")
    for c in ("Exp71_2d", "Exp72_2d", "Exp53_2d"):  # two-dimensional wall
        if c in R:
            r = R[c]
            lines.append(f"{c.replace('_2d', ' (2-D)')} & {f(r['P_rmse'],2)} & {f(r['M_rmse'],1)} & "
                         f"{f(r['Tgas_rmse'])} & {f(r['Tcond_rmse'])} & {f(r['Twg_rmse'])} & {f(r['Twc_rmse'])} \\\\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(OUT, "table_metrics.tex"), "w").write("\n".join(lines) + "\n")
    # the energy-ledger table of the Supporting Information is written by ijggc_energy_options.py


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rerun", action="store_true", help="re-run all models (ignore the cache)")
    ap.add_argument("--cases", default=",".join(CASES))
    a = ap.parse_args()
    cases = a.cases.split(",")
    run_all(cases, rerun=a.rerun)
    rows = []
    for c in cases:
        f_ = os.path.join(CACHE, c + ".npz")
        if not os.path.exists(f_):
            print(f"  {c}: no run"); continue
        d = dict(np.load(f_))
        m = measured(c, d)
        r = compute(c, d, m)
        rows.append(r)
        print(f"{c:9s} P {r['P_rmse']:.2f} bar  M {r['M_rmse']:.1f} kg  Tg {r['Tgas_rmse']:.1f}  Tl {r['Tcond_rmse']:.1f}"
              f"  Twg {r['Twg_rmse']:.1f}  Twc {r['Twc_rmse']:.1f} K | m0 {r['m0_model']:.1f}/{r['m0_meas']:.1f}"
              f"  end {r['m_end_model']:.1f}/{r['m_end_meas']:.1f}  DI {r['dryice_model']:.1f}"
              f" | t2bar {r['t_2bar_model']:.0f}/{r['t_2bar_meas']:.0f} s | shift {r['align_shift_s']:.0f} s"
              f" | res {r.get('energy_residual_pct', np.nan):.2f} %", flush=True)
    write_tables(rows)
    print("wrote", OUT)


if __name__ == "__main__":
    main()
