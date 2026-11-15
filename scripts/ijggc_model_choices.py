"""IJGGC revision: sensitivity of the vapour-space releases to the model choices, each changed alone
from the paper configuration:

  * zone energy balances without the boundary work between the zones (calculation.zone_boundary_work
    = false), and the energy treatment of the submitted version: (h+u)/2 transferred with the
    evaporated and condensed mass and no boundary work;
  * CARDICE wall: the 54 mm mean shell instead of the 72.7 mm wall of the documented vessel mass;
  * wall--dry-ice contact of the lumped wall in the descent: the Rohsenow boiling coefficient of the
    plateau (release.solid_descent_contact = boiling) instead of the 20 W/m2K sublimation film;
  * vapour--condensate coefficient above the triple point: two-sided natural convection
    (calculation.h_gas_liquid = calc_two_sided) instead of 0.

Output: paper/revision/metrics/model_choices.json and table_model_choices.tex. Runs are cached in
validation/ijggc/runs/choices/ (git-ignored); the paper runs are read from validation/ijggc/runs/.
Run from the repo root with CoolProp 8.0.0, after ijggc_results.py.
"""
import copy
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
sys.path.insert(0, os.path.join(REPO, "src"))
import ijggc_results as res  # noqa: E402

CACHE = os.path.join(res.CACHE, "choices")
TESTS = ("T5", "T7", "T9", "Exp71", "Exp72", "Exp75")
VARIANTS = {  # name: (label, overrides as (section, key, value))
    "nowork": ("no boundary work", [("calculation", "zone_boundary_work", False)]),
    "submitted": ("$(h+u)/2$, no boundary work", [("calculation", "flow_work_fraction", 0.5),
                                                   ("calculation", "zone_boundary_work", False)]),
    "wall54": ("54\\,mm wall", [("vessel", "thickness", 0.054)]),
    "boiling": ("boiling contact in the descent", [("release", "solid_descent_contact", "boiling")]),
    "hglcorr": ("$h_{gl}$ two-sided above $P_\\text{tp}$", [("calculation", "h_gas_liquid", "calc_two_sided")]),
}


def applies(case, var):
    return not (var == "wall54" and not case.startswith("T"))


def run(job):
    case, var = job
    import CoolProp  # noqa: F401  (load CoolProp before pandas/pyarrow)
    from hyddown.hdclass import HydDown
    d = yaml.safe_load(open(res.CASES[case][0]))
    for sec, key, val in VARIANTS[var][1]:
        d[sec][key] = val
    err = None
    for dt in [d["calculation"]["time_step"]] + ([0.02] if case.startswith("Exp") else []):
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.run(disable_pbar=True); err = None; break
        except Exception as e:  # noqa: BLE001
            err = repr(e)
    if err:
        return case, var, err
    out = {k: np.asarray(getattr(hd, k), dtype=float) for k in res.KEEP if hasattr(hd, k)}
    out["dt"] = np.array(dt)
    np.savez_compressed(os.path.join(CACHE, f"{case}_{var}.npz"), **out)
    return case, var, None


def metrics(case, d):
    r = res.compute(case, d, res.measured(case, d))
    pc = lambda a, b: 100.0 * (a / b - 1.0)  # noqa: E731
    return dict(t_tp_pct=pc(r["t_tp_model"], r["t_tp_meas"]),
                plateau_pct=pc(r["t_tpend_model"] - r["t_tp_model"], r["t_tpend_meas"] - r["t_tp_meas"]),
                P_rmse=r["P_rmse"], Tgas_rmse=r["Tgas_rmse"], Twg_rmse=r["Twg_rmse"], Twc_rmse=r["Twc_rmse"],
                m_end_model=r["m_end_model"], m_end_meas=r["m_end_meas"],
                dTwc_min=r["Twc_min_model"] - r["Twc_min_meas"])


def main():
    os.makedirs(CACHE, exist_ok=True)
    jobs = [(c, v) for c in TESTS for v in VARIANTS
            if applies(c, v) and not os.path.exists(os.path.join(CACHE, f"{c}_{v}.npz"))]
    if jobs:
        with ProcessPoolExecutor(max_workers=min(len(jobs), 12)) as ex:
            for c, v, err in ex.map(run, jobs):
                print("run", c, v, err or "ok", flush=True)
    rows = {}
    for c in TESTS:
        rows[c] = {"paper": metrics(c, dict(np.load(os.path.join(res.CACHE, c + ".npz"))))}
        for v in VARIANTS:
            if applies(c, v):
                rows[c][v] = metrics(c, dict(np.load(os.path.join(CACHE, f"{c}_{v}.npz"))))
    json.dump(rows, open(os.path.join(res.OUT, "model_choices.json"), "w"), indent=1)
    f = res.f
    L = [r"\begin{tabular}{llcccccccc}", r"\toprule",
         r"Test & Variant & $t_\text{tp}$ (\%) & Plateau (\%) & $P$ (bar) & $T_g$ (K) & $T_w$ (K) & $T_w^w$ (K) & "
         r"$M(t)$ (kg) & $\Delta T_{w,\min}^{w}$ (K) \\", r"\midrule"]
    for c in TESTS:
        lab = f"CARDICE {c[1:]}" if c.startswith("T") else c
        for v, o in rows[c].items():
            name = "paper" if v == "paper" else VARIANTS[v][0]
            L.append(f"{lab} & {name} & {f(o['t_tp_pct'], 1)} & {f(o['plateau_pct'], 1)} & {f(o['P_rmse'], 2)} & "
                     f"{f(o['Tgas_rmse'], 1)} & {f(o['Twg_rmse'], 1)} & {f(o['Twc_rmse'], 1)} & "
                     f"{f(o['m_end_model'], 1 if c.startswith('Exp') else 0)} & {f(o['dTwc_min'], 1)} \\\\")
            lab = ""
        m = rows[c]["paper"]["m_end_meas"]
        L.append(f" & measured & & & & & & & {f(m, 1 if c.startswith('Exp') else 0)} & \\\\")
        if c != TESTS[-1]:
            L.append(r"\midrule")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(res.OUT, "table_model_choices.tex"), "w").write("\n".join(L) + "\n")
    for c, v in rows.items():
        print(c, {k: round(o["m_end_model"], 1) for k, o in v.items()})


if __name__ == "__main__":
    main()
