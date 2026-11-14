"""Side-by-side comparison document: published (default) vs conserve_wall_energy "ice" vs
"true", against the measured data, for all 15 tests + the two 2-D wall variants.

One landscape page per test: 4 rows (pressure, inventory, fluid T, inside-wall T) x 3 columns
(modes), y shared per row. Measured temperatures as min-max bands over the upper and lower
thermocouples. RMS deviation from the measurement in each panel. Summary tables up front.

python make_comparison_pdf.py <out.pdf>
"""
import os, sys, zipfile, warnings
import numpy as np
import yaml
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = r"C:\Users\AndersAndreasen\Documents\GitHub\HydDown"
sys.path.insert(0, os.path.join(REPO, "scripts"))
import validate_cardice_reconciled as vcr  # noqa: E402
import validate_munkejord as vm            # noqa: E402

MODES = [("full_default", "Published (default)"),
         ("full_ice3", "ice: wall heat to dry ice"),
         ("full_true3", "true: ice + wall-node mixing")]
# palette (validated: dataviz reference slots 1-3) + neutral inks
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"
INK, INK2, GRID, MEAS = "#0b0b0b", "#52514e", "#e4e3df", "#8a8986"

CARD = {"T5": (5, "gas", 20, -20, 3), "T6": (6, "liquid", 20, -20, 3),
        "T7": (7, "gas", 15, -29, 4), "T8": (8, "liquid", 15, -29, 5),
        "T9": (9, "gas", 10, -40, 4), "T10": (10, "liquid", 10, -40, 4)}
SINT = {n: (P0, T0, noz, riser) for (n, P0, T0, noz, riser) in vm.TESTS}
ORDER = ["T5", "T6", "T7", "T8", "T9", "T10", "Exp71", "Exp72", "Exp75", "Exp52", "Exp53",
         "Exp56", "Exp57", "Exp45", "Exp46", "Exp72_2d", "Exp53_2d"]
MEAS_DI = {"T5": 217, "T7": 298, "T9": 412, "Exp71": 8.4, "Exp72": 11.4, "Exp75": 8.2,
           "Exp72_2d": 11.4}
XMAX_H = {"T8": 1.5}

plt.rcParams.update({
    "font.size": 7.5, "axes.titlesize": 8.5, "axes.labelsize": 7.5, "legend.fontsize": 6.5,
    "xtick.labelsize": 6.5, "ytick.labelsize": 6.5, "axes.edgecolor": INK2,
    "axes.linewidth": 0.6, "xtick.color": INK2, "ytick.color": INK2, "axes.labelcolor": INK,
    "axes.titlecolor": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "lines.linewidth": 1.2, "figure.facecolor": "white", "axes.facecolor": "#fcfcfb",
})


def rms(x):
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    return float(np.sqrt(np.mean(x ** 2))) if len(x) else np.nan


def load_run(tag, case):
    f = os.path.join(HERE, "runs", tag, case + ".npz")
    return dict(np.load(f)) if os.path.exists(f) else None


# ------------------------------------------------------------------ measured data
def measured(case, d_ref):
    """Measured series on their own time base, shifted to the model clock (seconds)."""
    if case in CARD:
        n, kind = CARD[case][:2]; pfx = vcr.TESTMAP[n]
        P = vcr.rd(pfx, "pressures"); M = vcr.rd(pfx, "mass-flowrate")
        IT = vcr.rd(pfx, "internal-temperatures"); WT = vcr.rd(pfx, "inside-wall-temperatures")
        okp = np.isfinite(P.iloc[:, 0].values) & np.isfinite(P.iloc[:, 1].values)
        tP, ps = vcr.merge_across_gaps(P.iloc[:, 0].values[okp], P.iloc[:, 1].values[okp])
        tM, mm = vcr.merge_across_gaps(M.iloc[:, 0].values, M.iloc[:, 1].values)
        tIT, Tc = vcr.merge_across_gaps(IT.iloc[:, 0].values, IT.iloc[:, 1:7].values.T, destep=True)
        tWT, Wc = vcr.merge_across_gaps(WT.iloc[:, 0].values, WT.iloc[:, 1:8].values.T, destep=True)
        tm = d_ref["time_array"]; Pm = d_ref["P"] / 1e5; Mm = d_ref["mass_fluid"]
        # the paper's alignment, computed once from the published run and used for all modes
        if kind == "gas":
            p0 = np.nanmax(ps[:120]); Pref = p0 - max(1.0, 0.15 * (p0 - 1.0))
            cross = lambda tt, pp: tt[np.where(pp < Pref)[0][0]] if np.any(pp < Pref) else tt[-1]
            sh = cross(tP, ps) - cross(tm, Pm)
        else:
            def onset(tt, yy):
                y0 = np.nanmax(yy[:120]); thr = max(3.0, 0.005 * y0)
                idx = np.where(yy < y0 - thr)[0]; return tt[idx[0]] if len(idx) else tt[0]
            sh = onset(tM, mm) - onset(tm, Mm)
        return dict(tP=tP - sh, P=ps, tM=tM - sh, M=mm,
                    tF=tIT - sh, F_up=Tc[3:6], F_lo=Tc[0:3],
                    tW=tWT - sh, W_up=Wc[4:7], W_lo=Wc[0:4],
                    labels=("upper 3 TCs (vapour)", "lower 3 TCs (liquid/solid)",
                            "upper 3 inside-wall TCs", "lower 4 inside-wall TCs"))
    name = case.replace("_2d", "")
    ET = float(d_ref["time_array"][-1])
    z = zipfile.ZipFile(os.path.join(REPO, "background", "19589510.zip"))
    g, Pavg, W, fluid, iwall = vm.measured(z, name, ET)
    # heights: index 0 = 0.95 m (top) ... 5 = 0.05 m (bottom)
    return dict(tP=g, P=Pavg, tM=g, M=W, tF=g, F_up=fluid[0:3], F_lo=fluid[3:6],
                tW=g, W_up=iwall[0:3], W_lo=iwall[3:6],
                labels=("TCs at 0.95/0.77/0.59 m", "TCs at 0.41/0.23/0.05 m",
                        "inside wall 0.95/0.77/0.59 m", "inside wall 0.41/0.23/0.05 m"))


# ------------------------------------------------------------------ model views
def model_view(case, d):
    t = d["time_array"]
    alive = d["mass_fluid"] > 0.02
    cond = (d["m_liquid"] + d["m_solid"]) > (0.1 if case in CARD else 0.05)
    two_d = case.endswith("_2d") and "T_cyl_in_dry" in d and np.any(np.isfinite(d["T_cyl_in_dry"]))
    Tgw = d["T_cyl_in_dry"] if two_d else d["T_vessel"]
    Tww = d["T_cyl_in_wet"] if two_d else d["T_vessel_wetted"]
    L = d.get("E_leak_cum"); res = np.nan
    if L is not None and np.any(np.isfinite(L)):
        j = np.where(np.isfinite(L))[0][-1]
        res = 100 * L[j] / max(abs(d["H_out_cum"][j]) + abs(d["Q_ext_cum"][j]), 1.0)
    return dict(t=t, P=d["P"] / 1e5, M=d["mass_fluid"], DI=d["m_solid"],
                Tg=np.where(alive, d["T_gas"] - 273.15, np.nan),
                Tl=np.where(alive & cond, d["T_liquid"] - 273.15, np.nan),
                Tgw=Tgw - 273.15, Tww=np.where(cond, Tww - 273.15, np.nan),
                Tww_all=Tww - 273.15, res=res, two_d=two_d)


def metrics(m, v):
    on = lambda tt, yy: np.interp(v["t"], tt, yy, left=np.nan, right=np.nan)
    return dict(P=rms(v["P"] - on(m["tP"], m["P"])), M=rms(v["M"] - on(m["tM"], m["M"])),
                Tg=rms(v["Tg"] - on(m["tF"], np.nanmedian(m["F_up"], 0))),
                Tl=rms(v["Tl"] - on(m["tF"], np.nanmedian(m["F_lo"], 0))),
                Tgw=rms(v["Tgw"] - on(m["tW"], np.nanmedian(m["W_up"], 0))),
                Tww=rms(v["Tww"] - on(m["tW"], np.nanmedian(m["W_lo"], 0))))


def title_of(case):
    if case in CARD:
        n, kind, P0, T0, d = CARD[case]
        rel = "vapour-space (gas) release" if kind == "gas" else "liquid-space release"
        return f"CARDICE test {n}: {rel}, {P0} bar, {T0} C, {d} mm orifice  |  lumped two-node wall"
    P0, T0, noz, riser = SINT[case.replace("_2d", "")]
    rel = "riser (liquid draw)" if riser else "no riser (gas draw)"
    wall = "2-D conjugate wall" if case.endswith("_2d") else "lumped two-node wall"
    return f"ECCSEL/SINTEF {case.replace('_2d', '')}: {rel}, {P0} bar, {T0} C, {noz} mm nozzle  |  {wall}"


def band(ax, t, arr, color, label):
    lo, hi = np.nanmin(arr, 0), np.nanmax(arr, 0)
    ax.fill_between(t, lo, hi, color=color, alpha=0.18, lw=0, label=label, rasterized=True)


def note(ax, text):
    ax.text(0.985, 0.97, text, transform=ax.transAxes, ha="right", va="top", fontsize=6.2,
            color=INK2, bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=GRID, lw=0.5, alpha=0.9))


def fmt(x, u):
    return "n/a" if not np.isfinite(x) else f"{x:.2f} {u}" if x < 10 else f"{x:.1f} {u}"


def page(pdf, case, runs, m, summ):
    hours = case in CARD
    sc = 3600.0 if hours else 1.0
    fig = plt.figure(figsize=(11.69, 8.27))
    gs = fig.add_gridspec(4, 4, width_ratios=[1, 1, 1, 0.42])
    axes = np.empty((4, 3), dtype=object)
    for r in range(4):
        for c in range(3):
            axes[r, c] = fig.add_subplot(gs[r, c], sharex=axes[0, 0] if (r or c) else None,
                                         sharey=axes[r, 0] if c else None)
            if c:
                axes[r, c].tick_params(labelleft=False)
            if r < 3:
                axes[r, c].tick_params(labelbottom=False)
    fig.suptitle(title_of(case), fontsize=10, color=INK, x=0.01, ha="left", y=0.995)
    xmax = XMAX_H.get(case, max(r["t"][-1] for r in runs if r) / 3600.0) * 3600.0 if hours else \
        max(r["t"][-1] for r in runs if r)
    for c, ((tag, label), v) in enumerate(zip(MODES, runs)):
        col = axes[:, c]
        if v is None:
            col[0].set_title(f"{label}\n(run missing)"); continue
        k = metrics(m, v); summ[(case, tag)] = (k, v)
        di = f"dry ice {v['DI'][-1]:.1f} kg" + (f" (meas. {MEAS_DI[case]})" if case in MEAS_DI else "")
        res = "energy residual n/a" if not np.isfinite(v["res"]) else f"energy residual {v['res']:.2f} %"
        col[0].set_title(f"{label}\n{di}\n{res}", loc="left", fontsize=8)
        t = v["t"] / sc
        # pressure
        a = col[0]
        a.plot(m["tP"] / sc, m["P"], color=MEAS, lw=1.6, label="measured", rasterized=True)
        a.plot(t, v["P"], color=INK, lw=1.0, ls="--", label="model")
        note(a, f"RMS {fmt(k['P'], 'bar')}")
        # inventory
        a = col[1]
        a.plot(m["tM"] / sc, m["M"], color=MEAS, lw=1.6, label="measured", rasterized=True)
        a.plot(t, v["M"], color=INK, lw=1.0, ls="--", label="model total")
        a.plot(t, v["DI"], color=AQUA, lw=1.4, ls=":", label="model dry ice")
        note(a, f"RMS {fmt(k['M'], 'kg')}")
        # fluid temperature
        a = col[2]
        band(a, m["tF"] / sc, m["F_up"], ORANGE, "meas. " + m["labels"][0])
        band(a, m["tF"] / sc, m["F_lo"], BLUE, "meas. " + m["labels"][1])
        a.plot(t, v["Tg"], color=ORANGE, lw=1.3, label="model gas zone")
        a.plot(t, v["Tl"], color=BLUE, lw=1.3, label="model liquid/solid zone")
        note(a, f"RMS gas {fmt(k['Tg'], 'K')}  |  cond. {fmt(k['Tl'], 'K')}")
        # inside wall
        a = col[3]
        band(a, m["tW"] / sc, m["W_up"], ORANGE, "meas. " + m["labels"][2])
        band(a, m["tW"] / sc, m["W_lo"], BLUE, "meas. " + m["labels"][3])
        a.plot(t, v["Tgw"], color=ORANGE, lw=1.3, label="model gas-contact wall")
        a.plot(t, v["Tww_all"], color=BLUE, lw=0.6, ls=":", alpha=0.7)
        a.plot(t, v["Tww"], color=BLUE, lw=1.3, label="model condensate-contact wall")
        note(a, f"RMS gas wall {fmt(k['Tgw'], 'K')}  |  cond. wall {fmt(k['Tww'], 'K')}")
        a.set_xlabel("Time [h]" if hours else "Time [s]")
    for a in axes.flat:
        a.set_xlim(0, xmax / sc)
    axes[0, 0].set_ylabel("Pressure [bar]")
    axes[1, 0].set_ylabel("CO$_2$ inventory [kg]")
    axes[2, 0].set_ylabel("Fluid temperature [C]")
    axes[3, 0].set_ylabel("Inside-wall temperature [C]")
    for r in range(4):
        h, lab = axes[r, 0].get_legend_handles_labels()
        lax = fig.add_subplot(gs[r, 3]); lax.axis("off")
        lax.legend(h, lab, loc="center left", frameon=False, fontsize=6.6, handlelength=2.4)
    fig.text(0.01, 0.005, "Condensate-contact wall drawn solid while condensate is present in the "
             "model, dotted after. Measured traces aligned to the published run (paper convention); "
             "RMS against the median of each measured band.", fontsize=6, color=INK2)
    fig.tight_layout(rect=(0, 0.015, 1, 0.975))
    pdf.savefig(fig, dpi=200); plt.close(fig)


def summary_pages(pdf, summ):
    tags = [t for t, _ in MODES]
    short = {"full_default": "default", "full_ice3": "ice", "full_true3": "true"}
    # page 1: description + dry ice / residual table
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(0.04, 0.95, "Energy-conservation fix: side-by-side comparison against the measurements",
             fontsize=13, color=INK, weight="bold")
    txt = (
        "Modes (calculation.conserve_wall_energy):\n"
        "  default  published model. The condensate-contact (dry-ice) wall is held on T_sub(P) in the descent and its heat is\n"
        "           discarded; explicit descent; wall mass moving between the two lumped nodes adopts the receiving node's temperature.\n"
        "  ice      wall heat (and its ambient gain) sublimes dry ice; descent implicit in pressure with the local latent heat and the\n"
        "           tabulated solid enthalpy; energy-consistent triple-point handoff and plateau-to-descent transition.\n"
        "  true     ice + the moving wall mass carries its temperature (mass-weighted node mixing) + conservative 2-D wall coupling.\n\n"
        "Energy residual = (change in fluid + wall energy + enthalpy discharged - heat from surroundings) / energy throughput,\n"
        "from the new energy ledger. Measured bands: CARDICE as in the paper; SINTEF split into upper and lower three heights\n"
        "(the paper uses one band over all six). RMS deviations against the band medians, over the overlapping time span.\n"
        "Exp72 measured dry ice 11.4 kg includes an apparent ~2 kg weight offset (about 9.4 kg corrected).")
    fig.text(0.04, 0.89, txt, fontsize=8, color=INK2, va="top", family="monospace")
    rows = []
    for case in ORDER:
        r = [case, str(MEAS_DI.get(case, "0" if case not in ("Exp53_2d",) else "0"))]
        for t in tags:
            kv = summ.get((case, t))
            r.append("-" if kv is None else f"{kv[1]['DI'][-1]:.1f}")
        for t in tags:
            kv = summ.get((case, t))
            r.append("-" if kv is None or not np.isfinite(kv[1]['res']) else f"{kv[1]['res']:.2f}")
        rows.append(r)
    ax = fig.add_axes([0.04, 0.03, 0.92, 0.55]); ax.axis("off")
    cols = ["Test", "Dry ice\nmeas. [kg]"] + [f"Dry ice\n{short[t]} [kg]" for t in tags] + \
           [f"Energy residual\n{short[t]} [%]" for t in tags]
    tb = ax.table(cellText=rows, colLabels=cols, loc="upper center", cellLoc="center")
    tb.auto_set_font_size(False); tb.set_fontsize(7.5); tb.scale(1, 1.25)
    for (rr, cc), cell in tb.get_celld().items():
        cell.set_edgecolor(GRID)
        if rr == 0:
            cell.set_text_props(weight="bold", color=INK); cell.set_facecolor("#f1f0ec")
            cell.set_height(cell.get_height() * 1.8)
    pdf.savefig(fig); plt.close(fig)
    # page 2: RMS table
    fig = plt.figure(figsize=(11.69, 8.27))
    fig.text(0.04, 0.95, "RMS deviation from the measurements, per test and mode", fontsize=13,
             color=INK, weight="bold")
    fig.text(0.04, 0.905, "P [bar], inventory M [kg], gas zone vs upper fluid band, condensate zone vs lower fluid band,\n"
             "gas-contact wall vs upper inside-wall band, condensate-contact wall vs lower inside-wall band [K]. "
             "Lower is better.", fontsize=8, color=INK2)
    keys = [("P", "P"), ("M", "M"), ("Tg", "gas"), ("Tl", "cond."), ("Tgw", "gas wall"), ("Tww", "cond. wall")]
    rows = []
    for case in ORDER:
        r = [case]
        for kk, _ in keys:
            for t in tags:
                kv = summ.get((case, t))
                x = np.nan if kv is None else kv[0][kk]
                r.append("-" if not np.isfinite(x) else f"{x:.2f}")
        rows.append(r)
    cols = ["Test"] + [f"{lab}\n{short[t]}" for _, lab in keys for t in tags]
    ax = fig.add_axes([0.02, 0.03, 0.96, 0.85]); ax.axis("off")
    tb = ax.table(cellText=rows, colLabels=cols, loc="upper center", cellLoc="center")
    tb.auto_set_font_size(False); tb.set_fontsize(6.8); tb.scale(1, 1.55)
    for (rr, cc), cell in tb.get_celld().items():
        cell.set_edgecolor(GRID)
        if rr == 0:
            cell.set_text_props(weight="bold", color=INK); cell.set_facecolor("#f1f0ec"); cell.set_height(0.06)
        elif cc > 0:
            grp = (cc - 1) // 3
            if grp % 2 == 0:
                cell.set_facecolor("#f7f7f5")
    pdf.savefig(fig); plt.close(fig)


def main(out):
    import fitz
    summ = {}
    # the per-test pages fill the summary, so build them first and put the summary in front
    tmp_pages, tmp_summ = out + ".pages.pdf", out + ".summary.pdf"
    with PdfPages(tmp_pages) as pdf:
        for case in ORDER:
            runs = []
            for tag, _ in MODES:
                d = load_run(tag, case)
                runs.append(model_view(case, d) if d is not None else None)
            m = measured(case, load_run("full_default", case))
            page(pdf, case, runs, m, summ)
            print("page", case, flush=True)
    with PdfPages(tmp_summ) as pdf:
        summary_pages(pdf, summ)
    merged = fitz.open()
    for f in (tmp_summ, tmp_pages):
        with fitz.open(f) as src:
            merged.insert_pdf(src)
    merged.save(out)
    merged.close()
    os.remove(tmp_pages); os.remove(tmp_summ)
    print("wrote", out)


if __name__ == "__main__":
    main(sys.argv[1])
