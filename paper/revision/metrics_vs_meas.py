"""RMS deviation of model runs (runner .npz) from the measured data, per test, using the
paper's loaders and time alignment (CARDICE: gas = mid-blowdown pressure, liquid =
inventory-decline onset; SINTEF: blowdown onset).

Columns: P [bar], inventory [kg], gas T vs upper fluid band median [K], gas-contact wall vs
upper inside-wall median [K], condensate-contact wall vs lower inside-wall median [K]
(the last only while condensate is present in the model).

python metrics_vs_meas.py tagA tagB ...
"""
import os, sys, zipfile, warnings
import numpy as np

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = r"C:\Users\AndersAndreasen\Documents\GitHub\HydDown"
sys.path.insert(0, os.path.join(REPO, "scripts"))
import validate_cardice_reconciled as vcr  # noqa: E402
import validate_munkejord as vm            # noqa: E402

CARD = {"T5": (5, "gas"), "T6": (6, "liquid"), "T7": (7, "gas"), "T8": (8, "liquid"),
        "T9": (9, "gas"), "T10": (10, "liquid")}
SINT = {n: (P0, T0, noz, riser) for (n, P0, T0, noz, riser) in vm.TESTS}
_cache = {}


def rms(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.sqrt(np.mean(x ** 2))) if len(x) else np.nan


def cardice_meas(case):
    if case in _cache:
        return _cache[case]
    n, kind = CARD[case]; pfx = vcr.TESTMAP[n]
    P = vcr.rd(pfx, "pressures"); M = vcr.rd(pfx, "mass-flowrate")
    IT = vcr.rd(pfx, "internal-temperatures"); WT = vcr.rd(pfx, "inside-wall-temperatures")
    okp = np.isfinite(P.iloc[:, 0].values) & np.isfinite(P.iloc[:, 1].values)
    tP, ps = vcr.merge_across_gaps(P.iloc[:, 0].values[okp], P.iloc[:, 1].values[okp])
    tM, mm = vcr.merge_across_gaps(M.iloc[:, 0].values, M.iloc[:, 1].values)
    tIT, Tc = vcr.merge_across_gaps(IT.iloc[:, 0].values, IT.iloc[:, 1:7].values.T, destep=True)
    tWT, Wc = vcr.merge_across_gaps(WT.iloc[:, 0].values, WT.iloc[:, 1:8].values.T, destep=True)
    _cache[case] = dict(kind=kind, tP=tP, ps=ps, tM=tM, mm=mm, tIT=tIT,
                        Tup=np.nanmedian(Tc[3:6], 0), tWT=tWT,
                        Wup=np.nanmedian(Wc[4:7], 0), Wlo=np.nanmedian(Wc[0:4], 0))
    return _cache[case]


def cardice_metrics(case, d):
    m = cardice_meas(case)
    tm = d["time_array"]; Pm = d["P"] / 1e5; Mm = d["mass_fluid"]
    if m["kind"] == "gas":
        p0 = np.nanmax(m["ps"][:120]); Pref = p0 - max(1.0, 0.15 * (p0 - 1.0))
        cross = lambda tt, pp: tt[np.where(pp < Pref)[0][0]] if np.any(pp < Pref) else tt[-1]
        shift = cross(m["tP"], m["ps"]) - cross(tm, Pm)
    else:
        def onset(tt, yy):
            y0 = np.nanmax(yy[:120]); thr = max(3.0, 0.005 * y0)
            idx = np.where(yy < y0 - thr)[0]; return tt[idx[0]] if len(idx) else tt[0]
        shift = onset(m["tM"], m["mm"]) - onset(tm, Mm)
    on = lambda tt, yy: np.interp(tm, np.asarray(tt) - shift, yy, left=np.nan, right=np.nan)
    alive = Mm > 0.02
    cond = (d["m_liquid"] + d["m_solid"]) > 0.1
    return [rms(Pm - on(m["tP"], m["ps"])), rms(Mm - on(m["tM"], m["mm"])),
            rms(np.where(alive, d["T_gas"] - 273.15 - on(m["tIT"], m["Tup"]), np.nan)),
            rms(d["T_vessel"] - 273.15 - on(m["tWT"], m["Wup"])),
            rms(np.where(cond, d["T_vessel_wetted"] - 273.15 - on(m["tWT"], m["Wlo"]), np.nan))]


def sintef_meas(case, ET):
    key = (case, ET)
    if key not in _cache:
        z = zipfile.ZipFile(os.path.join(REPO, "background", "19589510.zip"))
        _cache[key] = vm.measured(z, case, ET)
    return _cache[key]


def sintef_metrics(case, d):
    name = case.replace("_2d", "")
    tm = d["time_array"]; ET = float(tm[-1])
    g, Pavg, W, fluid, iwall = sintef_meas(name, ET)
    on = lambda yy: np.interp(tm, g, yy, left=np.nan, right=np.nan)
    alive = d["mass_fluid"] > 0.02
    cond = (d["m_liquid"] + d["m_solid"]) > 0.05
    # heights: index 0 = 0.95 m (top) ... 5 = 0.05 m (bottom)
    up_f = np.nanmedian(fluid[0:3], 0); up_w = np.nanmedian(iwall[0:3], 0); lo_w = np.nanmedian(iwall[3:6], 0)
    Tgw = d["T_cyl_in_dry"] if ("_2d" in case and "T_cyl_in_dry" in d) else d["T_vessel"]
    Tww = d["T_cyl_in_wet"] if ("_2d" in case and "T_cyl_in_wet" in d) else d["T_vessel_wetted"]
    return [rms(d["P"] / 1e5 - on(Pavg)), rms(d["mass_fluid"] - on(W)),
            rms(np.where(alive, d["T_gas"] - 273.15 - on(up_f), np.nan)),
            rms(Tgw - 273.15 - on(up_w)),
            rms(np.where(cond, Tww - 273.15 - on(lo_w), np.nan))]


def main(tags):
    cases = ["T5", "T6", "T7", "T8", "T9", "T10", "Exp71", "Exp72", "Exp75", "Exp52", "Exp53",
             "Exp56", "Exp57", "Exp45", "Exp46", "Exp72_2d", "Exp53_2d"]
    hdr = "  ".join(f"{t[:11]:>34s}" for t in tags)
    print(f"{'':9s}  {hdr}")
    print(f"{'case':9s}  " + "  ".join(f"{'P':>6s}{'M':>6s}{'Tg':>6s}{'Tgw':>6s}{'Tww':>6s}  " for _ in tags))
    for c in cases:
        row = []
        for t in tags:
            f = os.path.join(HERE, "runs", t, c + ".npz")
            if not os.path.exists(f):
                row.append("   (missing)" + " " * 22); continue
            d = np.load(f)
            v = cardice_metrics(c, d) if c in CARD else sintef_metrics(c, d)
            row.append("".join(f"{x:6.2f}" for x in v) + "  ")
        print(f"{c:9s}  " + "  ".join(row), flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
