"""Side-by-side comparison of the wall energy options, for eyeballing: the default, full
energy closure (conserve_wall_energy: true), against the variant without it ("ice"), against the measured data, for the fifteen paper tests
and the three 2-D wall cases.

One landscape page per test: 4 rows (pressure, inventory, fluid T, inside-wall T) x 2 columns
(options), y shared per row; a summary table in front. Alignment and RMS deviations are those of the
paper (ijggc_results.measured / compute), so the numbers match Table 9 and SI Table S10.

Runs: validation/ijggc/runs/<case>.npz (default, closure) and validation/ijggc/runs/energy_options/
<case>__ice.npz (without closure), both written by ijggc_results.py and ijggc_energy_options.py.

Usage:  python scripts/plot_energy_options.py [out.pdf]
"""
import os
import sys
import warnings

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402

warnings.filterwarnings("ignore")
REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "scripts"))
import ijggc_results as res  # noqa: E402

RUNS = os.path.join(REPO, "validation", "ijggc", "runs")
OPT = os.path.join(RUNS, "energy_options")
OUT = os.path.join(REPO, "paper", "revision", "energy_options_comparison.pdf")
res.CASES.setdefault("Exp71_2d", (None, "sintef", "gas", "Exp71 (2-D wall)"))
ORDER = ["T5", "T6", "T7", "T8", "T9", "T10", "Exp71", "Exp72", "Exp75", "Exp52", "Exp53", "Exp56",
         "Exp57", "Exp45", "Exp46", "Exp71_2d", "Exp72_2d", "Exp53_2d"]
OPTIONS = [("true", "Default: full energy closure (true)"),
           ("ice", "Without closure (ice)")]
CARD = {"T5": (5, "gas", 20, -20, 3), "T6": (6, "liquid", 20, -20, 3), "T7": (7, "gas", 15, -29, 4),
        "T8": (8, "liquid", 15, -29, 5), "T9": (9, "gas", 10, -40, 4), "T10": (10, "liquid", 10, -40, 4)}
SINT = {"Exp71": (122.6, 8.0, False), "Exp72": (119.0, 6.5, False), "Exp75": (119.0, 4.5, False),
        "Exp52": (119.9, 8.0, True), "Exp53": (119.5, 8.0, True), "Exp56": (119.1, 6.5, True),
        "Exp57": (116.8, 6.5, True), "Exp45": (119.9, 4.5, True), "Exp46": (116.7, 4.5, True)}
XMAX_H = {"T8": 1.5}

# validated categorical slots (dataviz reference palette) + neutral inks
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID, MEAS = "#0b0b0b", "#52514e", "#e4e3df", "#8a8986"
plt.rcParams.update({
    "font.size": 7.5, "axes.titlesize": 8.5, "axes.labelsize": 7.5, "legend.fontsize": 6.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.edgecolor": INK2, "axes.linewidth": 0.6,
    "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK, "axes.titlecolor": INK,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "lines.linewidth": 1.2,
    "figure.facecolor": "white", "axes.facecolor": "#fcfcfb",
})


def run_file(case, opt):
    if opt == "ice":
        return os.path.join(OPT, f"{case}__ice.npz")
    if case == "Exp71_2d":
        return os.path.join(OPT, "Exp71_2d__true.npz")
    return os.path.join(RUNS, case + ".npz")


def view(case, d):
    """Model series as plotted (masks as in the paper figures and metrics)."""
    camp = res.CASES[case][1]
    alive = d["mass_fluid"] > 0.02
    cond = (d["m_liquid"] + d["m_solid"]) > (0.1 if camp == "cardice" else 0.05)
    two_d = case.endswith("_2d") and "T_cyl_in_dry" in d and np.any(np.isfinite(d["T_cyl_in_dry"]))
    Tgw = d["T_cyl_in_dry"] if two_d else d["T_vessel"]
    Tww = d["T_cyl_in_wet"] if two_d else d["T_vessel_wetted"]
    return dict(t=d["time_array"], P=d["P"] / 1e5, M=d["mass_fluid"], DI=d["m_solid"],
                Tg=np.where(alive, d["T_gas"] - 273.15, np.nan),
                Tl=np.where(alive & cond, d["T_liquid"] - 273.15, np.nan),
                Tgw=Tgw - 273.15, Tww=np.where(cond, Tww - 273.15, np.nan))


def bands(m):
    """Measured fluid and inside-wall sensors split into upper / lower groups."""
    if m["camp"] == "cardice":
        return (m["F"][m["F_up"]], m["F"][m["F_lo"]], m["W"][m["W_up"]], m["W"][m["W_lo"]],
                ("upper 3 fluid TCs", "lower 3 fluid TCs", "upper 3 inside-wall TCs", "lower 4 inside-wall TCs"))
    F, W = np.atleast_2d(m["F"]), np.atleast_2d(m["W"])   # heights 0.95 (index 0) ... 0.05 m
    return (F[0:3], F[3:6], W[0:3], W[3:6],
            ("fluid TCs 0.95-0.59 m", "fluid TCs 0.41-0.05 m", "inside wall 0.95-0.59 m",
             "inside wall 0.41-0.05 m"))


def title_of(case):
    if case in CARD:
        n, kind, P0, T0, d = CARD[case]
        rel = "vapour-space release" if kind == "gas" else "liquid-space release"
        return f"CARDICE test {n}: {rel}, {P0} bar, {T0} C, {d} mm orifice  |  lumped two-node wall"
    P0, noz, riser = SINT[case.replace("_2d", "")]
    rel = "riser (liquid-space release)" if riser else "no riser (vapour-space release)"
    wall = "2-D conjugate wall" if case.endswith("_2d") else "lumped two-node wall"
    return f"ECCSEL/SINTEF {case.replace('_2d', '')}: {rel}, {P0} bar, {noz} mm nozzle  |  {wall}"


def fmt(x, u):
    return "n/a" if x is None or not np.isfinite(x) else (f"{x:.2f} {u}" if abs(x) < 10 else f"{x:.1f} {u}")


def note(ax, text):
    ax.text(0.985, 0.97, text, transform=ax.transAxes, ha="right", va="top", fontsize=6.2, color=INK2,
            bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GRID, lw=0.5, alpha=0.9))


def band(ax, t, arr, color, label):
    arr = np.atleast_2d(arr)
    ax.fill_between(t, np.nanmin(arr, 0), np.nanmax(arr, 0), color=color, alpha=0.18, lw=0,
                    label=label, rasterized=True)


def page(pdf, case, cols):
    hours = res.CASES[case][1] == "cardice"
    sc = 3600.0 if hours else 1.0
    fig = plt.figure(figsize=(11.69, 8.27))
    gs = fig.add_gridspec(4, 3, width_ratios=[1, 1, 0.42])
    axes = np.empty((4, 2), dtype=object)
    for r in range(4):
        for c in range(2):
            axes[r, c] = fig.add_subplot(gs[r, c], sharex=axes[0, 0] if (r or c) else None,
                                         sharey=axes[r, 0] if c else None)
            if c:
                axes[r, c].tick_params(labelleft=False)
            if r < 3:
                axes[r, c].tick_params(labelbottom=False)
    fig.suptitle(title_of(case), fontsize=10, color=INK, x=0.01, ha="left", y=0.995)
    xmax = XMAX_H[case] * 3600.0 if case in XMAX_H else max(c["v"]["t"][-1] for c in cols if c)
    for c, ((opt, label), col) in enumerate(zip(OPTIONS, cols)):
        ax = axes[:, c]
        if col is None:
            ax[0].set_title(f"{label}\n(run missing)", loc="left"); continue
        v, m, k = col["v"], col["m"], col["k"]
        Fu, Fl, Wu, Wl, labs = bands(m)
        meas_end = f"{k['m_end_meas']:.1f}" if np.isfinite(k["m_end_meas"]) else "n/a"
        ax[0].set_title(f"{label}\ndry ice {k['dryice_model']:.2f} kg, inventory at end {k['m_end_model']:.1f} kg "
                        f"(meas. {meas_end} kg)\nenergy residual {k['energy_residual_pct']:.2f} %",
                        loc="left", fontsize=8)
        t = v["t"] / sc
        a = ax[0]
        a.plot(m["tP"] / sc, m["P"], color=MEAS, lw=1.6, label="measured", rasterized=True)
        a.plot(t, v["P"], color=INK, lw=1.0, ls="--", label="model")
        note(a, f"RMS {fmt(k['P_rmse'], 'bar')}")
        a = ax[1]
        a.plot(m["tM"] / sc, m["M"], color=MEAS, lw=1.6, label="measured", rasterized=True)
        a.plot(t, v["M"], color=INK, lw=1.0, ls="--", label="model total")
        a.plot(t, v["DI"], color=AQUA, lw=1.4, ls=":", label="model dry ice")
        note(a, f"RMS {fmt(k['M_rmse'], 'kg')}")
        a = ax[2]
        band(a, m["tF"] / sc, Fu, ORANGE, "meas. " + labs[0])
        band(a, m["tF"] / sc, Fl, BLUE, "meas. " + labs[1])
        a.plot(t, v["Tg"], color=ORANGE, lw=1.3, label="model vapour")
        a.plot(t, v["Tl"], color=BLUE, lw=1.3, label="model condensate")
        note(a, f"RMS vapour {fmt(k['Tgas_rmse'], 'K')}  |  cond. {fmt(k['Tcond_rmse'], 'K')}")
        a = ax[3]
        band(a, m["tW"] / sc, Wu, ORANGE, "meas. " + labs[2])
        band(a, m["tW"] / sc, Wl, BLUE, "meas. " + labs[3])
        a.plot(t, v["Tgw"], color=ORANGE, lw=1.3, label="model gas-contact wall")
        a.plot(t, v["Tww"], color=BLUE, lw=1.3, label="model condensate-contact wall")
        note(a, f"RMS gas wall {fmt(k['Twg_rmse'], 'K')}  |  cond. wall {fmt(k['Twc_rmse'], 'K')}")
        a.set_xlabel("Time [h]" if hours else "Time [s]")
    for a in axes.flat:
        a.set_xlim(0, xmax / sc)
    for r, lab in enumerate(("Pressure [bar]", "CO$_2$ inventory [kg]", "Fluid temperature [C]",
                             "Inside-wall temperature [C]")):
        axes[r, 0].set_ylabel(lab)
        h, hl = axes[r, 0].get_legend_handles_labels()
        lax = fig.add_subplot(gs[r, 2]); lax.axis("off")
        lax.legend(h, hl, loc="center left", frameon=False, fontsize=6.6, handlelength=2.4)
    fig.text(0.01, 0.005, "Alignment and RMS as in the paper (Table 9): each zone against the median of its "
             "reference thermocouples; the bands show the upper and lower sensor groups. Condensate-contact "
             "wall shown while condensate is present.", fontsize=6, color=INK2)
    fig.tight_layout(rect=(0, 0.015, 1, 0.975))
    pdf.savefig(fig, dpi=200)
    plt.close(fig)


def summary(pdf, allk):
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(0.03, 0.955, "Wall energy options: default (full energy closure) against the variant without closure (ice)",
             fontsize=13, color=INK, weight="bold")
    fig.text(0.03, 0.925,
             "Lumped two-node wall: the closure lets the wall mass that changes node carry its energy. 2-D wall: "
             "the closure passes to the fluid exactly the heat the wall gives up, including that given to the "
             "dry-ice bed.\nRMS deviations as in the paper (lower is better); dry ice and inventory at the end of "
             "the compared record; energy residual relative to the throughput.", fontsize=8, color=INK2,
             va="top")
    keys = [("energy_residual_pct", "residual [%]", 2), ("dryice_model", "dry ice [kg]", 2),
            ("P_rmse", "P [bar]", 2), ("M_rmse", "M [kg]", 1), ("Tgas_rmse", "vapour [K]", 1),
            ("Tcond_rmse", "cond. [K]", 1), ("Twg_rmse", "gas wall [K]", 1), ("Twc_rmse", "cond. wall [K]", 1)]
    rows = []
    for case in ORDER:
        r = [case.replace("T", "CARDICE ", 1) if case.startswith("T") else case.replace("_2d", " (2-D)")]
        for kk, _, n in keys:
            for opt, _ in OPTIONS:
                k = allk.get((case, opt))
                x = np.nan if k is None else k[kk]
                r.append("-" if not np.isfinite(x) else f"{x:.{n}f}")
        rows.append(r)
    cols = ["Test"] + [f"{lab}\n{o}" for _, lab, _ in keys for o, _ in OPTIONS]
    ax = fig.add_axes([0.02, 0.03, 0.96, 0.85]); ax.axis("off")
    tb = ax.table(cellText=rows, colLabels=cols, loc="upper center", cellLoc="center")
    tb.auto_set_font_size(False); tb.set_fontsize(6.8); tb.scale(1, 1.45)
    for (rr, cc), cell in tb.get_celld().items():
        cell.set_edgecolor(GRID)
        if rr == 0:
            cell.set_text_props(weight="bold", color=INK); cell.set_facecolor("#f1f0ec"); cell.set_height(0.06)
        elif cc > 0 and ((cc - 1) // 2) % 2 == 0:
            cell.set_facecolor("#f7f7f5")
    pdf.savefig(fig)
    plt.close(fig)


def main(out=OUT):
    allk, pages = {}, []
    for case in ORDER:
        cols = []
        for opt, _ in OPTIONS:
            f_ = run_file(case, opt)
            if not os.path.exists(f_):
                cols.append(None); continue
            d = dict(np.load(f_))
            m = res.measured(case, d)
            k = res.compute(case, d, m)
            allk[(case, opt)] = k
            cols.append(dict(v=view(case, d), m=m, k=k))
        pages.append((case, cols))
        print("computed", case, flush=True)
    with PdfPages(out) as pdf:
        summary(pdf, allk)
        for case, cols in pages:
            page(pdf, case, cols)
    print("wrote", out)


if __name__ == "__main__":
    main(*sys.argv[1:2])
