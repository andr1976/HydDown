# Supplementary material

Input files and the two-dimensional wall-conduction solver that reproduce the
results in the manuscript. They run with HydDown (development branch
`co2-release-hem`): <https://github.com/andr1976/HydDown>.

## Contents

```
cardice/    CARDICE (Ineris 2 m3 sphere) input files, tests 5-10
sintef/     ECCSEL/SINTEF dense-phase input files (9 tests) + three 2-D-wall variants
wall2d.py   Standalone 2-D axisymmetric conjugate wall-conduction solver
```

All input files use the two-zone non-equilibrium (partial-phase-equilibrium)
description with the solid-CO2 (dry-ice) extension. The vapour-contact wall uses
the Churchill--Chu correlation and the wetted wall the Rohsenow boiling correlation
(or liquid free convection if larger), above the triple point and on the plateau.

### CARDICE (`cardice/`)

Ineris 2 m3 sphere, low- and medium-pressure blowdown.

| File | Phase |
|------|-------|
| `CARDICE_test5.yml`  | gas |
| `CARDICE_test6.yml`  | liquid |
| `CARDICE_test7.yml`  | gas |
| `CARDICE_test8.yml`  | liquid |
| `CARDICE_test9.yml`  | gas |
| `CARDICE_test10.yml` | liquid |

### ECCSEL/SINTEF (`sintef/`)

Vertical 273 mm ID / 1 m cylinder, dense-phase (~120 bar) blowdown. A gas release
is a vapour-space release without riser, a liquid release a liquid-space release
through the riser.

| File | P0 (bar) | T0 (C) | Nozzle (mm) | Release |
|------|----------|--------|-------------|---------|
| `Exp71.yml` | 122.6 | 25.2 | 8.0 | gas |
| `Exp72.yml` | 119.0 | 24.9 | 6.5 | gas |
| `Exp75.yml` | 119.0 | 25.0 | 4.5 | gas |
| `Exp52.yml` | 119.9 | 15.4 | 8.0 | liquid |
| `Exp53.yml` | 119.5 | 24.4 | 8.0 | liquid |
| `Exp56.yml` | 119.1 | 15.2 | 6.5 | liquid |
| `Exp57.yml` | 116.8 | 24.5 | 6.5 | liquid |
| `Exp45.yml` | 119.9 | 14.5 | 4.5 | liquid |
| `Exp46.yml` | 116.7 | 24.4 | 4.5 | liquid |

`Exp53_2dwall.yml`, `Exp71_2dwall.yml` and `Exp72_2dwall.yml` repeat those three
tests with the two-dimensional conjugate wall enabled (`vessel.wall_model: 2d`, with
the bottom plate, flange and lid dimensions), reproducing the wall-temperature
comparison in Section 5.2 of the paper and Section S1.2 of the Supporting
Information. Every other sub-model is unchanged, so each pair isolates the effect
of the wall representation.

## Running

Install HydDown (branch `co2-release-hem`) and run any file from the repository root:

```
python scripts/hyddown_main.py paper/supplementary/sintef/Exp72.yml
```

Each file runs at the time step it specifies, except `Exp53_2dwall.yml`: at 0.1 s a
flash step near the triple point fails, and the paper result is the run at 0.02 s
(set `calculation.time_step: 0.02`). The scripts below make this fall-back
automatically.

All files set `calculation.conserve_wall_energy: true` (also the HydDown default): below
the triple point the heat released by the wall in contact with the dry ice sublimes dry
ice, and the sublimation descent is integrated energy-consistently. Every run reports
an energy ledger (`E_fluid`, `E_wall`, `H_out_cum`, `Q_ext_cum`, `E_leak_cum`).

## Reproducing the results of the paper

The tables and figures of the paper and its Supporting Information are written by the
scripts in `scripts/` of the repository, run from the repository root with
`PYTHONPATH=src`.

**Environment.** Python 3.11 with CoolProp 8.0.0, numpy 1.26.0, scipy 1.15.0, pandas
2.2.3, fluids 1.1.0, ht 1.0.7, matplotlib 3.8.0, PyYAML 6.0.2, Cerberus 1.3.7 and
python-calamine 0.8.2 (reads the measured data). The figure scripts also need
SciencePlots 2.1.1 and a LaTeX installation.

**Measured data.** The two open datasets are not part of the repository:

- ECCSEL/SINTEF (Hoydalsvik et al., 2026), Zenodo, doi:10.5281/zenodo.19589510. Save
  the complete record, as downloaded, as `background/19589510.zip` (the Excel files are
  read from inside the archive).
- CARDICE (Zenodo, doi:10.5281/zenodo.17257910). Copy the 1 Hz Excel files of tests 5
  to 10 (folders `cardice-05` to `cardice-10`; files `E05-...` to `E10-...`, test 6 as
  `E6-...`) into `validation/reconciled/_data/`.

The curves of the SINTEF/NTNU model used in the comparison of Section 4.3 were
extracted from the figures of Hoydalsvik et al. (2026) and are included as
`validation/ijggc/sintef_fig6_curves.json` and `sintef_appendix_curves.json`.

**Order.** Model runs are cached in `validation/ijggc/runs/`, so each script reruns
only what is missing; outputs go to `paper/revision/metrics/` and `paper/figures/`.

1. `ijggc_thermo_check.py` (checks of the properties below the triple point, and the
   comparison of the downstream solid fraction with dry-ice snow yields in Section S7 of
   the Supporting Information; also needs SciencePlots and LaTeX) and `ijggc_fit_n.py` (the fit of N; the fitted values, rounded, are already in the input
   files).
2. `ijggc_results.py`: runs every input file and writes the metrics and result tables.
3. `ijggc_parameters.py`, `ijggc_compare.py`, `ijggc_energy_options.py`,
   `ijggc_sensitivity.py`, `ijggc_limitations.py`, `ijggc_wall_contact.py`,
   `ijggc_wall2d_checks.py`, `ijggc_model_choices.py` and `ijggc_boiling.py`.
4. Figures: `plot_cardice_scienceplots.py`, `plot_munkejord_scienceplots.py`,
   `plot_phase_diagrams.py`, `plot_wall2d_profiles.py`, `plot_wall2d_field.py`,
   `plot_wall2d_sensors.py`, `plot_wall2d_geometry.py`, `plot_wp4_fig6.py`,
   `plot_energy_options.py` and `plot_graphical_abstract.py`.

The solid-CO2 table (`src/hyddown/co2_solid.py`) was generated once with
`gen_co2_solid.py`, which needs thermopack; it is not needed to run the model.

## `wall2d.py`

The standalone 2-D axisymmetric conjugate wall-conduction solver used by the
`wall_model: 2d` option (masked structured finite-volume r-z grid, adiabatic
outer surface, Robin inner condition split at the moving liquid/condensate level:
pool boiling below, free convection above). The model and its relation to the
ECCSEL/SINTEF reference model are described in Section S1.2 of the Supporting Information. In
HydDown it lives at `src/hyddown/wall2d.py`; the copy here is for reference.
