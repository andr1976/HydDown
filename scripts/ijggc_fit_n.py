"""IJGGC revision (WP2, R2.2/R4.4/R5.5): fit the liquid non-equilibrium factor N of the CARDICE
liquid-space releases with the full model.

ijggc_parameters.py gives a first estimate of N by inverting the blended discharge flux at the
initial pressure. This script refines it with the complete transient model, including the linear
fade of N towards the triple point: for each test, N is adjusted (secant iteration) until the
modelled drain rate matches the measured one, both evaluated with the same recipe, the median of
rolling 61 s inventory slopes from 2 min after the onset of the discharge (2 kg drop) until 40 %
of the inventory has left. The documented orifice and C_d,liq = 0.62 are used.

Output: paper/revision/metrics/n_fit.json (read by ijggc_sensitivity.py). The fitted values are
the liquid_nonequilibrium entries of paper/supplementary/cardice/CARDICE_test{6,8,10}.yml.

Run from the repo root with CoolProp 8.0.0:  python scripts/ijggc_fit_n.py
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
import ijggc_parameters as par  # noqa: E402
import ijggc_results as res  # noqa: E402

TESTS = ("T6", "T8", "T10")
RTOL = 0.002  # relative tolerance on the drain rate


def model_rate(case, N, end_time):
    import CoolProp  # noqa: F401  (load CoolProp before pandas/pyarrow)
    from hyddown.hdclass import HydDown
    d = yaml.safe_load(open(res.CASES[case][0]))
    d["release"]["liquid_nonequilibrium"] = float(N)
    d["calculation"]["end_time"] = float(end_time)
    hd = HydDown(copy.deepcopy(d)); hd.run(disable_pbar=True)
    t, m = np.asarray(hd.time_array), np.asarray(hd.mass_fluid)
    t0 = res.onset_2kg(t, m)
    below = np.where(m < 0.6 * m[0])[0]
    if len(below) == 0:
        return None
    return par._slope_rate(t, m, np.arange(t0 + 120.0, t[below[0]], 20.0))


def fit(case, target):
    d = yaml.safe_load(open(res.CASES[case][0]))
    N0 = float(d["release"]["liquid_nonequilibrium"])
    # stop the run well after 40 % of the inventory has left (from the measured rate)
    end = min(float(d["calculation"]["end_time"]), 1.6 * 0.4 * target["m0"] / target["m_dot"] + 600.0)
    hist = []
    x = [N0, min(N0 * 1.15 + 0.005, 1.0)]
    y = [model_rate(case, xi, end) - target["m_dot"] for xi in x]
    hist += list(zip(x, y))
    for _ in range(10):
        if abs(y[-1]) <= RTOL * target["m_dot"]:
            break
        xn = x[-1] - y[-1] * (x[-1] - x[-2]) / (y[-1] - y[-2])
        xn = float(np.clip(xn, 0.0, 1.0))
        x.append(xn); y.append(model_rate(case, xn, end) - target["m_dot"]); hist.append((xn, y[-1]))
    return case, {"N": x[-1], "m_dot_meas": target["m_dot"], "m_dot_model": y[-1] + target["m_dot"],
                  "N_initial_state_estimate": target["N_est"], "iterations": hist}


def main():
    cal = par.calibration()["liquid"]
    targets = {}
    for c in TESTS:
        tP, P, tM, M = par._raw(c)
        t0 = res.onset_2kg(tM, M)
        m0 = float(np.nanmedian(M[tM < t0][-60:]))
        d_mm = cal[c]["d_used_mm"]
        targets[c] = {"m_dot": cal[c]["m_dot"], "m0": m0, "N_est": cal[c][f"N_at_{d_mm:g}mm"]}
    with ProcessPoolExecutor(max_workers=len(TESTS)) as ex:
        out = dict(f.result() for f in [ex.submit(fit, c, targets[c]) for c in TESTS])
    json.dump(out, open(os.path.join(res.OUT, "n_fit.json"), "w"), indent=1)
    for c, r in out.items():
        print(f"{c}: N = {r['N']:.4f} (initial-state estimate {r['N_initial_state_estimate']:.4f}), "
              f"drain rate model {r['m_dot_model']:.4f} / measured {r['m_dot_meas']:.4f} kg/s")


if __name__ == "__main__":
    main()
