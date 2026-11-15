"""IJGGC revision: the nucleate-boiling correlation of the condensate-contact wall. The paper uses Rohsenow
above the triple point and on the plateau; this script reruns all fifteen tests and the two 2-D wall cases
with the reduced-pressure correlation of Cooper throughout (heat_transfer.boiling = cooper,
release.solid_h_inner = cooper), the correlation of the SINTEF/NTNU model, and compares the metrics.

Output: paper/revision/metrics/boiling.json. Runs are cached in validation/ijggc/runs/boiling/
(git-ignored); the paper runs are read from validation/ijggc/runs/.
Run from the repo root with CoolProp 8.0.0, after ijggc_results.py.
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

CACHE = os.path.join(res.CACHE, "boiling")
OVERRIDES = [("heat_transfer", "boiling", "cooper"), ("release", "solid_h_inner", "cooper")]
KEYS = ("t_tp_pct", "plateau_pct", "t_drain_pct", "P_rmse", "M_rmse", "Tgas_rmse", "Tcond_rmse", "Twg_rmse",
        "Twc_rmse", "dTwc_min", "m_end_model")


def run(case):
    import CoolProp  # noqa: F401  (load CoolProp before pandas/pyarrow)
    from hyddown.hdclass import HydDown
    d = yaml.safe_load(open(res.CASES[case][0]))
    for sec, key, val in OVERRIDES:
        d[sec][key] = val
    dts = [d["calculation"]["time_step"]]
    if res.CASES[case][1] == "sintef" and dts[0] > 0.02:
        dts.append(0.02)
    err = None
    for dt in dts:
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.run(disable_pbar=True); err = None; break
        except Exception as e:  # noqa: BLE001
            err = repr(e)
    if err:
        return case, err
    out = {k: np.asarray(getattr(hd, k), dtype=float) for k in res.KEEP if hasattr(hd, k)}
    out["dt"] = np.array(dt)
    np.savez_compressed(os.path.join(CACHE, f"{case}_cooper.npz"), **out)
    return case, None


def metrics(case, path):
    d = dict(np.load(path))
    r = res.compute(case, d, res.measured(case, d))
    pc = lambda a, b: 100.0 * (a / b - 1.0)  # noqa: E731
    o = dict(P_rmse=r["P_rmse"], M_rmse=r["M_rmse"], Tgas_rmse=r["Tgas_rmse"], Tcond_rmse=r["Tcond_rmse"],
             Twg_rmse=r["Twg_rmse"], Twc_rmse=r["Twc_rmse"], dTwc_min=r["Twc_min_model"] - r["Twc_min_meas"],
             m_end_model=r["m_end_model"])
    if r["release"] == "liquid":
        o["t_drain_pct"] = pc(r["t_drain_model"], r["t_drain_meas"])
    else:
        o["t_tp_pct"] = pc(r["t_tp_model"], r["t_tp_meas"])
        o["plateau_pct"] = pc(r["t_tpend_model"] - r["t_tp_model"], r["t_tpend_meas"] - r["t_tp_meas"])
    return o


def main():
    os.makedirs(CACHE, exist_ok=True)
    todo = [c for c in res.CASES if not os.path.exists(os.path.join(CACHE, f"{c}_cooper.npz"))]
    if todo:
        with ProcessPoolExecutor(max_workers=min(len(todo), 17)) as ex:
            for fut in as_completed([ex.submit(run, c) for c in todo]):
                c, err = fut.result()
                print("run", c, err or "ok", flush=True)
    rows = {c: {"paper": metrics(c, os.path.join(res.CACHE, c + ".npz")),
                "cooper": metrics(c, os.path.join(CACHE, f"{c}_cooper.npz"))} for c in res.CASES}
    # largest change (Cooper - paper) of each metric over the tests
    largest = {}
    for k in KEYS:
        dv = [(rows[c]["cooper"][k] - rows[c]["paper"][k], c) for c in rows
              if k in rows[c]["paper"] and np.isfinite(rows[c]["paper"][k]) and np.isfinite(rows[c]["cooper"][k])]
        if dv:
            largest[k] = max(dv, key=lambda x: abs(x[0]))
    json.dump({"tests": rows, "largest_change": largest}, open(os.path.join(res.OUT, "boiling.json"), "w"),
              indent=1)
    for k, (v, c) in largest.items():
        print(f"{k:12s} {v:+7.2f}  ({c})")


if __name__ == "__main__":
    main()
