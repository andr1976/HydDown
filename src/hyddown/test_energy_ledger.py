"""Energy ledger and the energy-consistent wall option (calculation.conserve_wall_energy).

Uses the CARDICE test 7 vapour-space release (15 bar, 2 m3 sphere), which runs the NEM above
the triple point, the triple-point plateau and the sublimation descent. Runs without thermopack.
"""
import copy

import numpy as np
import pytest

from hyddown import HydDown

CARDICE_T7 = {
    "vessel": {"length": 0.0, "diameter": 1.58, "thickness": 0.072, "heat_capacity": 450,
               "density": 7800.0, "orientation": "horizontal", "liquid_level": 0.6115,
               "type": "Hemispherical"},
    "initial": {"temperature": 244.15, "pressure": 1485000, "fluid": "CO2",
                "gas_temperature": 249.11},
    # (h+u)/2, no boundary work between the zones and the relaxation limited to 50x the wall-heat
    # rate: the zone treatment of the submitted version, which the regression values below refer to
    "calculation": {"type": "energybalance", "time_step": 20, "end_time": 30000,
                    "non_equilibrium": True, "h_gas_liquid": "calc_two_sided",
                    "flow_work_fraction": 0.5, "zone_boundary_work": False, "relaxation_heat_cap": 50},
    "valve": {"flow": "discharge", "type": "none", "back_pressure": 101325.0},
    "release": {"type": "gas", "diameter": 0.004, "discharge_coef": 0.84,
                "back_pressure": 101325.0, "atm_pressure": 101325.0, "eos": "CoolProp",
                "solid_in_vessel": True, "solid_h_inner": "cooper", "solid_h_gas_wall": "churchill",
                "solid_h_gas_liquid": 0.0, "solid_h_gas_solid": 3.0, "solid_descent_contact": "boiling"},
    "heat_transfer": {"type": "specified_h", "temp_ambient": 283.15, "h_outer": 0.4,
                      "h_inner": "churchill"},
}


def _run(conserve=None):
    d = copy.deepcopy(CARDICE_T7)
    if conserve is not None:
        d["calculation"]["conserve_wall_energy"] = conserve
    hd = HydDown(d)
    hd.run(disable_pbar=True)
    return hd


def _relative_residual(hd):
    last = np.where(np.isfinite(hd.E_leak_cum))[0][-1]
    throughput = abs(hd.H_out_cum[last]) + abs(hd.Q_ext_cum[last])
    return hd.E_leak_cum[last] / throughput


@pytest.fixture(scope="module")
def submitted_run():
    return _run(False)


@pytest.fixture(scope="module")
def default_run():
    return _run()  # full energy closure (true)


@pytest.fixture(scope="module")
def ice_run():
    return _run("ice")


def test_submitted_path_reproduced(submitted_run):
    # conserve_wall_energy: false reproduces the IJGGC submission (CARDICE test 7 retained dry ice)
    assert submitted_run.m_solid[-1] == pytest.approx(301.5, abs=0.5)


def test_default_is_full_closure(default_run, ice_run):
    assert default_run.cwe_ice and default_run.cwe_mix and default_run.cwe_2d
    assert ice_run.cwe_ice and not ice_run.cwe_mix
    assert ice_run.m_solid[-1] == pytest.approx(311.1, abs=0.5)
    # the dry-ice-contact wall ends on the 1 atm frost point
    assert default_run.T_vessel_wetted[-1] == pytest.approx(194.7, abs=1.0)


def test_ledger_recorded(default_run):
    assert np.isfinite(default_run.E_fluid[0]) and np.isfinite(default_run.E_wall[0])
    assert np.all(np.isfinite(default_run.E_leak_cum[1:]))
    assert default_run.H_out_cum[-1] > 0.0


def test_energy_residuals(submitted_run, ice_run, default_run):
    # submitted: wall heat discarded in the descent + explicit descent over-shoot + node re-split;
    # "ice": only the two-node wall re-split remains; default (true): closed
    assert abs(_relative_residual(submitted_run)) > 0.06
    assert abs(_relative_residual(ice_run)) < 0.05
    assert abs(_relative_residual(default_run)) < 0.002


def test_zone_boundary_work_conserves_energy():
    # enthalpy transfer with the boundary work between the zones (the code defaults): the work
    # terms cancel in the sum, so the energy balance closes as tightly as without them
    d = copy.deepcopy(CARDICE_T7)
    for k in ("flow_work_fraction", "zone_boundary_work", "relaxation_heat_cap"):
        d["calculation"].pop(k)
    hd = HydDown(d)
    hd.run(disable_pbar=True)
    assert hd.zone_boundary_work and hd.flow_work_fraction == 1.0 and not hd.relaxation_heat_cap
    assert abs(_relative_residual(hd)) < 0.002


def test_wall_mixing_leaves_fluid_unchanged(ice_run, default_run):
    # closing the wall re-split moves wall temperatures but not the dry ice or the pressure
    assert default_run.m_solid[-1] == pytest.approx(ice_run.m_solid[-1], rel=0.005)
    assert np.max(np.abs(default_run.P - ice_run.P)) / 1e5 < 0.6
