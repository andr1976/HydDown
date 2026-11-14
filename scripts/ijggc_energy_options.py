"""Energy-conservation options of the wall model for the IJGGC revision (Reviewer 2, comment 1).

Compares, for the fifteen paper cases and the three 2-D wall cases, the default
(conserve_wall_energy: true, which closes the energy ledger) with the variant that does not
("ice"): with the lumped two-node wall the wall mass that changes node then adopts the temperature
of the receiving node; with the two-dimensional wall the fluid zones receive a separately evaluated
flux and the heat that the wall gives the dry-ice bed is not passed to the solid.

Writes paper/revision/metrics/table_energy_residual.tex (Supporting Information) and
energy_options.json. Runs are cached in validation/ijggc/runs/energy_options (git-ignored); the
default runs are those of ijggc_results.py.

Usage:  python scripts/ijggc_energy_options.py [--rerun]
"""
import argparse
import json
import os
import sys

import numpy as np
import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(REPO, "validation", "ijggc", "runs", "energy_options")
DEFAULT_CACHE = os.path.join(REPO, "validation", "ijggc", "runs")
os.environ["IJGGC_CACHE"] = BASE
sys.path.insert(0, os.path.join(REPO, "scripts"))
import ijggc_results as res  # noqa: E402

OUT = os.path.join(REPO, "paper", "revision", "metrics")
INP = os.path.join(BASE, "inputs")
SUP = os.path.join(REPO, "paper", "supplementary", "sintef")
LUMPED = [c for c in res.CASES if not c.endswith("_2d")]
SRC = {c: res.CASES[c][0] for c in res.CASES}
# Exp71 with the 2-D wall (geometry of Exp53_2dwall.yml) is not a paper case: both variants here
SRC["Exp71_2d"] = (os.path.join(SUP, "Exp71.yml"), os.path.join(SUP, "Exp53_2dwall.yml"))
res.CASES["Exp71_2d"] = (None, "sintef", "gas", "Exp71 (2-D wall)")
WALL2D = ["Exp72_2d", "Exp53_2d", "Exp71_2d"]
KEYS = ["energy_residual_pct", "energy_residual_MJ", "P_rmse", "M_rmse", "Tgas_rmse", "Tcond_rmse",
        "Twg_rmse", "Twc_rmse", "dryice_model"]


def variant_name(case, opt):
    return f"{case}__{opt}"


def make_input(case, opt):
    src = SRC[case]
    if isinstance(src, tuple):
        d = yaml.safe_load(open(src[0]))
        d["vessel"].update(yaml.safe_load(open(src[1]))["vessel"])
    else:
        d = yaml.safe_load(open(src))
    d["calculation"]["conserve_wall_energy"] = True if opt == "true" else "ice"
    return d, os.path.join(INP, variant_name(case, opt) + ".yml")


# register the variants so that res.run_one (also in worker processes) finds their inputs
for c in LUMPED + WALL2D:
    for opt in ("ice", "true"):
        res.CASES[variant_name(c, opt)] = (os.path.join(INP, variant_name(c, opt) + ".yml"),) + res.CASES[c][1:]


def metrics(case, f_):
    d = dict(np.load(f_))
    r = res.compute(case, d, res.measured(case, d))
    E = d["E_fluid"] + d["E_wall"]
    ok = np.isfinite(E) & np.isfinite(d["H_out_cum"]) & np.isfinite(d["Q_ext_cum"])
    i = np.where(ok)[0][-1]
    r["energy_residual_MJ"] = float((E[i] - E[0] + d["H_out_cum"][i] - d["Q_ext_cum"][i]) / 1e6)
    return r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rerun", action="store_true")
    a = ap.parse_args()
    os.makedirs(INP, exist_ok=True)
    todo = [(c, "ice") for c in LUMPED + WALL2D] + [("Exp71_2d", "true")]
    for c, opt in todo:
        d, p = make_input(c, opt)
        yaml.safe_dump(d, open(p, "w"))
    res.run_all([variant_name(c, o) for c, o in todo], rerun=a.rerun)

    rows = {}
    for c in LUMPED + WALL2D:
        base = (os.path.join(DEFAULT_CACHE, c + ".npz") if c != "Exp71_2d"
                else os.path.join(BASE, variant_name(c, "true") + ".npz"))
        r0 = metrics(c, base)
        r1 = metrics(c, os.path.join(BASE, variant_name(c, "ice") + ".npz"))
        rows[c] = {"default": {k: r0[k] for k in KEYS}, "ice": {k: r1[k] for k in KEYS}}
        print(f"{c:9s} default dE {r0['energy_residual_pct']:5.2f} % | ice dE {r1['energy_residual_pct']:6.2f} % "
              f"({r1['energy_residual_MJ']:6.2f} MJ) | closure effect: dTg {r0['Tgas_rmse'] - r1['Tgas_rmse']:+5.2f} "
              f"dTw {r0['Twg_rmse'] - r1['Twg_rmse']:+5.2f} dTl {r0['Tcond_rmse'] - r1['Tcond_rmse']:+5.2f} K "
              f"dP {r0['P_rmse'] - r1['P_rmse']:+5.2f} bar dM {r0['M_rmse'] - r1['M_rmse']:+5.2f} kg "
              f"DI {r1['dryice_model']:.2f} -> {r0['dryice_model']:.2f}", flush=True)
    json.dump(rows, open(os.path.join(OUT, "energy_options.json"), "w"), indent=1)
    write_table(rows)


def num(x, n):
    s = f"{x:.{n}f}"
    if s.lstrip("-").strip("0.") == "":
        s = s.lstrip("-")
    return f"${s}$" if s.startswith("-") else s


def sgn(x, n):
    s = f"{x:+.{n}f}"
    if s[1:].strip("0.") == "":
        return f"{0:.{n}f}"
    return f"${s}$"


def write_table(rows):
    lab = {c: (c.replace("T", "CARDICE ") if c.startswith("T") else c) for c in LUMPED}
    lab.update({"Exp72_2d": "Exp72, 2-D wall", "Exp53_2d": "Exp53, 2-D wall", "Exp71_2d": "Exp71, 2-D wall"})
    L = [r"\begin{tabular}{lccccccc}", r"\toprule",
         r" & Default & \multicolumn{2}{c}{Without closure} & \multicolumn{4}{c}{Effect of the closure} \\",
         r"\cmidrule(lr){2-2}\cmidrule(lr){3-4}\cmidrule(lr){5-8}",
         r"Test & $\Delta E$ (\%) & $\Delta E$ (\%) & $\Delta E$ (MJ) & $T_g$ (K) & $T_w$ (K) & $T_{l/s}$ (K)"
         r" & Dry ice (\%) \\", r"\midrule"]
    for c in LUMPED + WALL2D:
        if c == "Exp72_2d":
            L.append(r"\midrule")
        r0, r1 = rows[c]["default"], rows[c]["ice"]
        di = (100 * (r0["dryice_model"] / r1["dryice_model"] - 1) if r1["dryice_model"] > 0.5 else None)
        L.append(f"{lab[c]} & {num(r0['energy_residual_pct'], 2)} & {num(r1['energy_residual_pct'], 2)} & "
                 f"{num(r1['energy_residual_MJ'], 2)} & {sgn(r0['Tgas_rmse'] - r1['Tgas_rmse'], 1)} & "
                 f"{sgn(r0['Twg_rmse'] - r1['Twg_rmse'], 1)} & {sgn(r0['Tcond_rmse'] - r1['Tcond_rmse'], 1)} & "
                 f"{sgn(di, 1) if di is not None else '--'} \\\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(os.path.join(OUT, "table_energy_residual.tex"), "w").write("\n".join(L) + "\n")
    print("wrote", os.path.join(OUT, "table_energy_residual.tex"))


if __name__ == "__main__":
    main()
