"""IJGGC revision (2-D wall, Supporting Information Section S1): checks of the two-dimensional wall.

  * Exp72 with ends as thin as the shell (the steel mass of the lumped wall) and without flange and
    lid: is the longer plateau of the 2-D wall caused by the extra steel or by the resolution?
  * Exp72 with the cell size halved in both directions, and with the time step halved;
  * the heat the wall gives up during the plateau and the liquid at its onset (lumped vs 2-D);
  * Exp53: condensate RMS during the drain and after it (lumped, 2-D, and the 2-D variant that does
    not conserve energy), and the dry-ice heel left after the drain.

Output: paper/revision/metrics/wall2d_checks.json. Runs are cached in validation/ijggc/runs/wall2d_checks/
(git-ignored); the paper runs and the energy-variant run are read from validation/ijggc/runs/.
Run from the repo root with CoolProp 8.0.0:  python scripts/ijggc_wall2d_checks.py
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

CACHE = os.path.join(res.CACHE, "wall2d_checks")
BASE = os.path.join(res.SUPP, "sintef", "Exp72_2dwall.yml")
FINE = dict(dr_wall=0.002, dr_bulk=0.009, dz_wall=0.005, dz_bulk=0.014)  # half the default cell sizes
VARIANTS = {
    "thin_ends": dict(vessel=dict(bottom_thickness=0.0254, flange_thickness=0.0, lid_thickness=0.0254,
                                  lid_diameter=0.273 + 2 * 0.0254)),
    "no_lid_flange": dict(vessel=dict(flange_thickness=0.0, lid_thickness=0.0254, lid_diameter=0.273 + 2 * 0.0254)),
    "grid_fine": dict(grid=FINE),
    "dt_0.05": dict(dt=0.05),
}


def run(name):
    import CoolProp  # noqa: F401  (load CoolProp before pandas/pyarrow)
    import hyddown.wall2d as w2
    from hyddown.hdclass import HydDown
    ov = VARIANTS[name]
    if "grid" in ov:
        base_cls = w2.WallConduction2D

        class Fine(base_cls):
            def __init__(self, geom, rho, cp, T0, k_func=w2.k_ss316, **kw):
                kw.update(ov["grid"])
                super().__init__(geom, rho, cp, T0, k_func=k_func, **kw)
        w2.WallConduction2D = Fine
    d = yaml.safe_load(open(BASE))
    d["vessel"].update(ov.get("vessel", {}))
    err = None
    for dt in ([ov["dt"]] if "dt" in ov else [d["calculation"]["time_step"], 0.02]):
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.run(disable_pbar=True); err = None; break
        except Exception as e:  # noqa: BLE001
            err = repr(e)
    if err:
        return name, {"error": err}
    out = {k: np.asarray(getattr(hd, k), dtype=float) for k in res.KEEP if hasattr(hd, k)}
    out["dt"] = np.array(dt)
    np.savez_compressed(os.path.join(CACHE, name + ".npz"), **out)
    return name, {"steel_kg": float(hd.vessel_density * hd._wall2d.vol_u.sum()), "cells": int(hd._wall2d.nunk)}


def exp72_metrics(label, d):
    res.CASES[label] = (None, "sintef", "gas", label)
    r = res.compute(label, d, res.measured("Exp72", d))
    t = d["time_array"]
    i0, i1 = np.searchsorted(t, r["t_tp_model"]), np.searchsorted(t, r["t_tpend_model"])
    return dict(plateau_s=r["t_tpend_model"] - r["t_tp_model"], dryice_kg=r["dryice_model"],
                Tcond_rmse=r["Tcond_rmse"], Tgas_rmse=r["Tgas_rmse"], Twc_rmse=r["Twc_rmse"], Twg_rmse=r["Twg_rmse"],
                Twc_min_C=r["Twc_min_model"], wall_heat_plateau_MJ=float((d["E_wall"][i0] - d["E_wall"][i1]) / 1e6),
                liquid_at_plateau_kg=float(d["m_liquid"][i0]))


def exp53_condensate(label, d):
    """Condensate RMS during the drain (to 33 s) and after it, and the solid left by the heel."""
    case = "Exp53_2d" if "2d" in label else "Exp53"
    m = res.measured(case, d); t = d["time_array"]
    (_, _, _, fl, _, _), _ = res.references(case, d, m, t)
    cond = (d["m_liquid"] + d["m_solid"]) > 0.05          # threshold of the paper's comparison
    err = np.where(cond & (t >= 5.0), d["T_liquid"] - 273.15, np.nan) - fl
    drain = t <= 33.0
    rms = lambda x: float(np.sqrt(np.nanmean(x ** 2))) if np.any(np.isfinite(x)) else float("nan")  # noqa: E731
    return dict(Tcond_rmse_all=rms(err), Tcond_rmse_drain=rms(err[drain]), Tcond_rmse_after=rms(err[~drain]),
                samples_after=int(np.sum(np.isfinite(err[~drain]))), condensate_until_s=float(t[cond][-1]),
                solid_at_60s_kg=float(np.interp(60.0, t, d["m_solid"])))


def main():
    os.makedirs(CACHE, exist_ok=True)
    info = {}
    todo = [n for n in VARIANTS if not os.path.exists(os.path.join(CACHE, n + ".npz"))]
    if todo:
        with ProcessPoolExecutor(max_workers=len(todo)) as ex:
            for name, inf in ex.map(run, todo):
                info[name] = inf
                print("run", name, inf, flush=True)
    load = lambda p: dict(np.load(p))  # noqa: E731
    exp72 = {"lumped": exp72_metrics("Exp72", load(os.path.join(res.CACHE, "Exp72.npz"))),
             "2d": exp72_metrics("Exp72_2d", load(os.path.join(res.CACHE, "Exp72_2d.npz")))}
    for n in VARIANTS:  # labels end in "_2d" so that compute() samples the 2-D wall at the thermocouples
        exp72["2d_" + n] = exp72_metrics("Exp72_" + n.replace(".", "") + "_2d", load(os.path.join(CACHE, n + ".npz")))
    exp53 = {"lumped": exp53_condensate("lumped", load(os.path.join(res.CACHE, "Exp53.npz"))),
             "2d": exp53_condensate("2d", load(os.path.join(res.CACHE, "Exp53_2d.npz"))),
             "2d_variant": exp53_condensate("2d_variant",
                                            load(os.path.join(res.CACHE, "energy_options", "Exp53_2d__ice.npz")))}
    for k, v in exp72.items():
        print(f"Exp72 {k:18s} " + " ".join(f"{a}={b:.2f}" for a, b in v.items()))
    for k, v in exp53.items():
        print(f"Exp53 {k:18s} " + " ".join(f"{a}={b:.3g}" for a, b in v.items()))
    json.dump({"runs": info, "exp72": exp72, "exp53": exp53},
              open(os.path.join(res.OUT, "wall2d_checks.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
