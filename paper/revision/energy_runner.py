"""Batch runner for the IJGGC revision: run the 15 paper cases (optionally with input
overrides), save the key time series to <out>/<tag>/<case>.npz and print a summary.

Usage:
  python energy_runner.py --tag baseline [--cases T5,T7,Exp72] [--set release.foo=1 ...]
                          [--workers 15]
"""
import argparse, json, os, sys, time, copy
import numpy as np
import yaml
from concurrent.futures import ProcessPoolExecutor, as_completed

REPO = r"C:\Users\AndersAndreasen\Documents\GitHub\HydDown"
HERE = os.path.dirname(os.path.abspath(__file__))
CASES = {f"T{n}": os.path.join(REPO, "validation", "reconciled", f"CARDICE_test{n}.yml")
         for n in range(5, 11)}
CASES.update({e: os.path.join(REPO, "paper", "supplementary", "sintef", f"{e}.yml")
              for e in ("Exp71", "Exp72", "Exp75", "Exp52", "Exp53", "Exp56", "Exp57", "Exp45", "Exp46")})
CASES["Exp72_2d"] = os.path.join(REPO, "paper", "supplementary", "sintef", "Exp72_2dwall.yml")
CASES["Exp53_2d"] = os.path.join(REPO, "paper", "supplementary", "sintef", "Exp53_2dwall.yml")

KEEP = ["time_array", "P", "T_gas", "T_liquid", "T_fluid", "T_vessel", "T_vessel_wetted",
        "m_gas", "m_liquid", "m_solid", "mass_fluid", "mass_rate", "liquid_level",
        "x_solid_atm", "T_cyl_in_dry", "T_cyl_in_wet",
        "E_fluid", "E_wall", "H_out_cum", "Q_ext_cum", "E_leak_cum"]


def _set(d, dotted, val):
    keys = dotted.split(".")
    for k in keys[:-1]:
        d = d.setdefault(k, {})
    d[keys[-1]] = val


def run_one(case, overrides, outdir):
    sys.path.insert(0, os.environ.get("HYDDOWN_SRC", os.path.join(REPO, "src")))
    import hyddown
    from hyddown.hdclass import HydDown
    d = yaml.safe_load(open(CASES[case]))
    for k, v in overrides.items():
        _set(d, k, v)
    t0 = time.time()
    dts = [d["calculation"]["time_step"]]
    if case.startswith("Exp") and dts[0] > 0.02:
        dts.append(0.02)          # same fallback as the paper harness
    err = None
    for dt in dts:
        d["calculation"]["time_step"] = dt
        try:
            hd = HydDown(copy.deepcopy(d)); hd.run(disable_pbar=True); err = None; break
        except Exception as e:  # noqa: BLE001
            err = repr(e)
    if err:
        return case, {"error": err}
    out = {}
    for k in KEEP:
        if hasattr(hd, k):
            try:
                out[k] = np.asarray(getattr(hd, k), dtype=float)
            except Exception:
                pass
    np.savez_compressed(os.path.join(outdir, case + ".npz"), **out)
    ms = out["m_solid"]
    summ = {"dt": dt, "wall_s": round(time.time() - t0, 1),
            "m0": float(out["mass_fluid"][0]), "m_end": float(out["mass_fluid"][-1]),
            "dryice_end": float(ms[-1]), "dryice_peak": float(ms.max()),
            "Tgas_min_C": float(np.nanmin(out["T_gas"]) - 273.15),
            "Twet_min_C": float(np.nanmin(out["T_vessel_wetted"]) - 273.15),
            "Twall_min_C": float(np.nanmin(out["T_vessel"]) - 273.15),
            "t_end_h": float(out["time_array"][-1] / 3600), "src": hyddown.__file__}
    if "E_leak_cum" in out:
        summ["E_leak_MJ"] = float(out["E_leak_cum"][-1] / 1e6)
    return case, summ


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", required=True)
    ap.add_argument("--cases", default=",".join(c for c in CASES if not c.endswith("_2d")))
    ap.add_argument("--set", nargs="*", default=[])
    ap.add_argument("--workers", type=int, default=15)
    a = ap.parse_args()
    overrides = {}
    for s in a.set:
        k, v = s.split("=", 1)
        overrides[k] = yaml.safe_load(v)
    outdir = os.path.join(HERE, "runs", a.tag); os.makedirs(outdir, exist_ok=True)
    cases = a.cases.split(",")
    res = {}
    with ProcessPoolExecutor(max_workers=min(a.workers, len(cases))) as ex:
        futs = [ex.submit(run_one, c, overrides, outdir) for c in cases]
        for f in as_completed(futs):
            c, s = f.result(); res[c] = s
            print(c, json.dumps(s), flush=True)
    json.dump({"overrides": overrides, "results": res},
              open(os.path.join(outdir, "summary.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
