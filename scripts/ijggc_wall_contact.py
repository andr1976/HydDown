"""IJGGC revision (R1/R4/R5 wall model): separates the wall resolution from the wall--dry-ice contact law
in the fast ECCSEL/SINTEF vapour-space releases Exp71 and Exp72.

Four runs per test, from the paper inputs (paper/supplementary/sintef), the wall--dry-ice contact
acting in the descent only:
  * lumped two-node wall, 20 W/m2K sublimation-film contact (paper);
  * lumped two-node wall, Rohsenow boiling coefficient (solid_descent_contact = boiling);
  * two-dimensional wall, 20 W/m2K sublimation-film contact (paper);
  * two-dimensional wall, 3000 W/m2K contact (the cap of the boiling coefficient).
Reports the RMS deviation from the twelve wall thermocouples at three times (as Fig. 8), the
time-series RMS of the condensate-contact wall, the retained dry ice and the plateau duration.

Outputs: paper/revision/metrics/wall_contact.json and table_wall_contact.tex. Runs are cached in
validation/ijggc/runs/contact/ (git-ignored). Run from the repo root with CoolProp 8.0.0.
"""
import copy
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
sys.path.insert(0, os.path.join(REPO, "src"))
import ijggc_results as res  # noqa: E402

CACHE = os.path.join(res.CACHE, "contact")
SNAPS = {"Exp72": [80.0, 200.0, 350.0], "Exp71": [50.0, 120.0, 220.0]}
HEIGHTS = np.array([0.95, 0.77, 0.59, 0.41, 0.23, 0.05])  # wall thermocouples TT10y ... TT15y [m]
VARIANTS = {}  # name -> (test, 2-D wall, overrides, label)
for c in ("Exp72", "Exp71"):
    VARIANTS[f"{c}_L20"] = (c, False, {}, "lumped, 20\\,W\\,m$^{-2}$K$^{-1}$ (paper)")
    VARIANTS[f"{c}_Lboil"] = (c, False, {"solid_descent_contact": "boiling"}, "lumped, boiling")
    VARIANTS[f"{c}_D20_2d"] = (c, True, {}, "2-D, 20\\,W\\,m$^{-2}$K$^{-1}$ (paper)")
    VARIANTS[f"{c}_D3000_2d"] = (c, True, {"solid_h_wall_solid": 3000.0}, "2-D, 3000\\,W\\,m$^{-2}$K$^{-1}$")


def make_input(name):
    case, two_d, ov, _ = VARIANTS[name]
    d = yaml.safe_load(open(res.CASES[case][0]))
    if two_d:
        d["vessel"].update(yaml.safe_load(open(res.CASES["Exp72_2d"][0]))["vessel"])
    d["release"].update(ov)
    return d


def run(name):
    import CoolProp  # noqa: F401  (load CoolProp before pandas/pyarrow)
    from hyddown.hdclass import HydDown
    case, two_d, _, _ = VARIANTS[name]
    d = make_input(name)
    err = None
    for dt in (d["calculation"]["time_step"], 0.02):  # near-triple flash fall-back
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d))
            if two_d:
                hd.wall2d_snap_times = list(SNAPS[case])
            hd.run(disable_pbar=True); err = None; break
        except Exception as e:  # noqa: BLE001
            err = repr(e)
    if err:
        return name, err
    out = {k: np.asarray(getattr(hd, k), dtype=float) for k in res.KEEP if hasattr(hd, k)}
    out["dt"] = np.array(dt)
    if two_d:
        W = hd._wall2d
        S = sorted(hd.wall2d_snapshots, key=lambda s: s["t"])
        out.update(snap_t=np.array([s["t"] for s in S]), z_in=W.shell_inner_z, z_out=W.shell_outer_z,
                   T_in=np.array([W.shell_inner_T(s["T"]) for s in S]),
                   T_out=np.array([s["T"][W.shell_outer_n] for s in S]))
    np.savez_compressed(os.path.join(CACHE, name + ".npz"), **out)
    return name, None


def snapshot_rms(name, d):
    import plot_wall2d_profiles as pw
    case, two_d, _, _ = VARIANTS[name]
    meas = pw.measured_wall(case, SNAPS[case])
    lvl = res.condensate_level(d)
    out = []
    for k, t in enumerate(SNAPS[case]):
        if two_d:
            Ti = np.interp(HEIGHTS, d["z_in"], d["T_in"][k]) - 273.15
            To = np.interp(HEIGHTS, d["z_out"], d["T_out"][k]) - 273.15
        else:  # condensate-contact node below the modelled level, gas-contact node above it
            i = int(np.argmin(np.abs(d["time_array"] - t)))
            Ti = To = np.where(HEIGHTS > lvl[i], d["T_vessel"][i], d["T_vessel_wetted"][i]) - 273.15
        e = np.concatenate([Ti - meas["inner"][k], To - meas["outer"][k]])
        out.append(float(np.sqrt(np.mean(e ** 2))))
    return out


def main():
    os.makedirs(CACHE, exist_ok=True)
    todo = [n for n in VARIANTS if not os.path.exists(os.path.join(CACHE, n + ".npz"))]
    if todo:
        with ProcessPoolExecutor(max_workers=len(todo)) as ex:
            for f in as_completed([ex.submit(run, n) for n in todo]):
                n, err = f.result()
                print(f"  run {n}: {'ok' if err is None else 'FAILED ' + err}", flush=True)
    rows = {}
    for n, (case, two_d, _, lab) in VARIANTS.items():
        d = dict(np.load(os.path.join(CACHE, n + ".npz")))
        res.CASES[n] = (None, "sintef", "gas", n)
        r = res.compute(n, d, res.measured(case, d))
        rows[n] = {"case": case, "label": lab, "snap_rms": snapshot_rms(n, d), "Twc_rmse": float(r["Twc_rmse"]),
                   "Twg_rmse": float(r["Twg_rmse"]), "Tgas_rmse": float(r["Tgas_rmse"]),
                   "dryice_model": float(r["dryice_model"]), "m_end_meas": float(r["m_end_meas"]),
                   "plateau_model": float(r["t_tpend_model"] - r["t_tp_model"]),
                   "plateau_meas": float(r["t_tpend_meas"] - r["t_tp_meas"]),
                   "Twc_min_model": float(r["Twc_min_model"]), "Twc_min_meas": float(r["Twc_min_meas"])}
    json.dump(rows, open(os.path.join(res.OUT, "wall_contact.json"), "w"), indent=1)
    f = res.f
    sh = lambda s: r"\shortstack{" + s + "}"  # noqa: E731  (stacked column header)
    L = [r"\begin{tabular}{lcccccccc}", r"\toprule",
         r"Wall; wall--dry-ice contact & \multicolumn{3}{c}{Profile RMS (K)} & " + sh(r"Cond.\ wall\\RMS (K)")
         + " & " + sh(r"$\Delta T_{w,\min}^{w}$\\(K)") + " & " + sh(r"Vapour\\RMS (K)") + " & "
         + sh(r"Plateau\\(s)") + " & " + sh(r"Dry ice\\(kg)") + r" \\", r"\midrule"]
    for c in ("Exp72", "Exp71"):
        L.append(rf"\multicolumn{{9}}{{l}}{{\emph{{{c}}}}} \\")
        for n, r in rows.items():
            if r["case"] == c:
                s = r["snap_rms"]
                L.append(f"{r['label']} & {f(s[0], 1)} & {f(s[1], 1)} & {f(s[2], 1)} & "
                         f"{f(r['Twc_rmse'], 1)} & {f(r['Twc_min_model'] - r['Twc_min_meas'], 1)} & "
                         f"{f(r['Tgas_rmse'], 1)} & {f(r['plateau_model'], 0)} & {f(r['dryice_model'], 1)} \\\\")
        m = rows[c + "_L20"]
        L.append(f"measured & & & & & & & {f(m['plateau_meas'], 0)} & {f(m['m_end_meas'], 1)} \\\\")
        if c == "Exp72":
            L.append(r"\midrule")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_wall_contact.tex"), "w").write("\n".join(L) + "\n")
    for n, r in rows.items():
        print(n, [round(x, 1) for x in r["snap_rms"]], round(r["Twc_rmse"], 1), round(r["dryice_model"], 2),
              round(r["plateau_model"], 1), "/", round(r["plateau_meas"], 1))


if __name__ == "__main__":
    main()
