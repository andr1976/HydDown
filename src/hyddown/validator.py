# HydDown hydrogen/other gas depressurisation
# Copyright (c) 2021-2025 Anders Andreasen
# Published under an MIT license

"""
Input validation for HydDown YAML configuration files.

This module uses the Cerberus validation library to enforce schema-based validation
of user-provided input dictionaries parsed from YAML files. It ensures that all
required parameters are present, values are of correct types, and fall within
acceptable ranges before calculations begin.

The validation is hierarchical and mode-dependent:
- Mandatory ruleset: vessel geometry, initial conditions, calculation setup
- Heat transfer validation: depends on calculation type (energybalance, etc.)
- Valve validation: depends on valve type (orifice, control valve, relief valve)

Validation errors are reported with descriptive messages to help users correct
their input files. The module prevents invalid calculations that would lead to
runtime errors or physically meaningless results.

Main functions:
- validation(): Top-level validation function called by HydDown class
- validate_mandatory_ruleset(): Validates core required parameters
- heat_transfer_validation(): Validates heat transfer settings
- valve_validation(): Validates valve parameters based on valve type
"""

from cerberus import Validator
from cerberus.errors import ValidationError


def validate_mandatory_ruleset(input):
    """
    Validate input

    Parameters
    ----------
    input : dict
        Structure holding input

    Return
    ----------
    retval : bool
        True for success, False for failure
    """
    schema_general = {
        "initial": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "temperature": {"required": True, "type": "number"},
                "pressure": {"required": True, "type": "number"},
                "fluid": {"required": True, "type": "string"},
                # Optional: superheated initial gas-zone temperature for the
                # non-equilibrium two-phase start (a warmer, less dense gas).
                "gas_temperature": {"required": False, "type": "number"},
                # Optional: uniform initial wall temperature. If omitted, the wall starts
                # at initial.temperature, except that with a superheated gas zone the
                # gas-contact wall starts at gas_temperature and the wetted wall at the
                # liquid temperature.
                "wall_temperature": {"required": False, "type": "number"},
            },
        },
        "calculation": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": [
                        "energybalance",
                        "isenthalpic",
                        "isentropic",
                        "isothermal",
                        "specified_U",
                    ],
                },
                "time_step": {"required": True, "type": "number", "min": 0.000001},
                "end_time": {"required": True, "type": "number", "min": 0},
                "non_equilibrium": {"required": False, "type": "boolean"},
                "h_gas_liquid": {
                    "required": False,
                    "anyof": [
                        {"type": "number", "min": 0},
                        {"type": "string", "allowed": ["calc", "calc_two_sided"]}
                    ]
                },
                # NEM phase-transfer energy: the evaporating/condensing mass carries u + f*(h - u);
                # 1 = enthalpy (default), 0.5 = (h+u)/2, 0 = internal energy.
                "flow_work_fraction": {"required": False, "type": "number", "min": 0, "max": 1},
                # NEM boundary work between the zones, -P dV_i (default true).
                "zone_boundary_work": {"required": False, "type": "boolean"},
                # NEM relaxation limited to cap x the wall-heat rate (default none; 50 earlier).
                "relaxation_heat_cap": {"required": False, "type": "number", "min": 0, "nullable": True},
                # Energy-consistent wall/solid bookkeeping. true (default) = both of the following,
                # plus exact 2-D wall-fluid coupling; "ice" = route the condensate-contact wall heat
                # into sublimation with an energy-exact descent; "mixing" = wall mass moving between
                # the gas-contact and condensate-contact nodes carries its energy; false = the
                # behaviour of the IJGGC submission.
                "conserve_wall_energy": {
                    "required": False,
                    "anyof": [
                        {"type": "boolean"},
                        {"type": "string", "allowed": ["ice", "mixing"]},
                    ],
                },
            },
        },
        "vessel": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "length": {"required": True, "type": "number"},
                "diameter": {"required": True, "type": "number"},
                "thickness": {"required": False, "type": "number", "min": 0.0},
                "heat_capacity": {"required": False, "type": "number", "min": 1},
                "thermal_conductivity": {
                    "required": False,
                    "type": "number",
                    "min": 0.0001,
                },
                "thermal_conductivity_biot": {
                    "required": False,
                    "type": "number",
                    "min": 0.0001,
                },
                "density": {"required": False, "type": "number", "min": 1},
                "liner_thickness": {"required": False, "type": "number", "min": 0.0},
                "liner_heat_capacity": {"required": False, "type": "number", "min": 1},
                "liner_thermal_conductivity": {
                    "required": False,
                    "type": "number",
                    "min": 0.0001,
                },
                "liner_density": {"required": False, "type": "number", "min": 1},
                "orientation": {
                    "required": False,
                    "type": "string",
                    "allowed": ["vertical", "horizontal"],
                },
                "type": {
                    "required": False,
                    "type": "string",
                    "allowed": {"Flat-end", "ASME F&D", "DIN", "Hemispherical"},
                },
                "liquid_level": {
                    "required": False,
                    "type": "number",
                    "min": 0,
                },
                "wall_model": {"required": False, "type": "string", "allowed": ["2d"]},
                "bottom_thickness": {"required": False, "type": "number", "min": 0.0},
                "flange_thickness": {"required": False, "type": "number", "min": 0.0},
                "lid_thickness": {"required": False, "type": "number", "min": 0.0},
                "lid_diameter": {"required": False, "type": "number", "min": 0.0},
                "sensor_depth": {"required": False, "type": "number", "min": 0.0},
            },
        },
        "rupture": {
            "required": False,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "material": {
                    "required": True,
                    "type": "string",
                    "allowed": ["CS_235LT", "CS_360LT", "P460/630", "SA455", "SS316", "Duplex", "6Mo"],
                },
                "fire": {"required": False, "type": "string", "allowed": ["api_jet", "api_pool", "scandpower_pool", "scandpower_jet", "api_pool_peak", "api_jet_peak_large", "api_jet_peak_small", "scandpower_pool_peak", "scandpower_jet_peak_small", "scandpower_jet_peak_large"]},
                "k_s": {"required": False, "type": "float", "allowed": [0.85, 1.0]},
            },
        },
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": [
                        "orifice",
                        "psv",
                        "controlvalve",
                        "mdot",
                        "relief",
                        "hem_release",
                        "none",
                    ],
                },
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge", "filling"],
                },
                "diameter": {"type": "number", "min": 0},
                "discharge_coef": {"type": "number", "min": 0},
                "set_pressure": {"type": "number", "min": 0},
                "end_pressure": {"type": "number", "min": 0},
                "blowdown": {"type": "number", "min": 0, "max": 1},
                "back_pressure": {"type": "number", "min": 0},
                "Cv": {"type": "number", "min": 0},
                "mdot": {"type": ["number", "list"]},
                "time": {"type": "list"},
                "time_constant": {"type": "number", "min": 0},
                "characteristic": {
                    "type": "string",
                    "allowed": ["linear", "eq", "fast"],
                },
            },
        },
        "heat_transfer": {
            "required": False,
            "type": "dict",
            "allow_unknown": False,
            "allowed": [
                "Q_fix",
                "U_fix",
                "h_inner",
                "h_outer",
                "temp_ambient",
                "type",
                "fire",
                "s-b",
                "D_throat",
                "q_outer",
                "scaling",
                "boiling",
            ],
            "schema": {
                "type": {
                    "type": "string",
                    "allowed": ["specified_Q", "specified_h", "specified_U", "s-b", "specified_q"],
                },
                "boiling": {"required": False, "type": "string", "allowed": ["rohsenow", "cooper"]},
                "Q_fix": {"required": False, "type": "number"},
                "U_fix": {"required": False, "type": "number", "min": 0},
                "temp_ambient": {"required": False, "type": "number", "min": 0},
                "h_outer": {"required": False, "type": "number", "min": 0},
                "h_inner": {"required": False, "type": ["number", "string"]},
                "fire": {
                    "required": False,
                    "type": "string",
                    "allowed": [
                        "api_pool",
                        "api_pool_peak",
                        "api_jet",
                        "scandpower_pool",
                        "scandpower_jet",
                    ],
                },
                "D_throat": {"required": False, "type": "number", "min": 0},
                "q_outer": {
                    "required": False,
                    "anyof": [
                        {"type": "number"},
                        {"type": "dict"},
                    ],
                },
                "scaling": {
                    "required": False,
                    "type": "number",
                    "min": 0.0,
                    "max": 1.0,
                },
            },
        },
        "validation": {
            "required": False,
            "type": "dict",
            "allow_unknown": False,
            "allowed": ["pressure", "temperature"],
            "schema": {
                "pressure": {
                    "type": "dict",
                    "required": False,
                    "contains": ["time", "pres"],
                    "schema": {
                        "pres": {
                            "required": False,
                            "type": "list",
                            "schema": {"type": "number"},
                        },
                        "time": {
                            "required": False,
                            "type": "list",
                            "schema": {"type": "number"},
                        },
                    },
                },
                "temperature": {
                    "type": "dict",
                    "required": False,
                    "allowed": [
                        "wall_high",
                        "wall_low",
                        "wall_mean",
                        "wall_inner",
                        "wall_outer",
                        "gas_high",
                        "gas_low",
                        "gas_mean",
                    ],
                    "schema": {
                        "gas_high": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                        "gas_low": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                        "gas_mean": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                        "wall_high": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                        "wall_mean": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                        "wall_low": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                        "wall_inner": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                        "wall_outer": {
                            "required": False,
                            "type": "dict",
                            "contains": ["time", "temp"],
                            "schema": {
                                "temp": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                                "time": {
                                    "required": False,
                                    "type": "list",
                                    "schema": {"type": "number"},
                                },
                            },
                        },
                    },
                },
            },
        },
    }

    # A top-level "release" block is validated separately (release_validation); the
    # standard schemas do not know about it, so ignore it here.
    if "release" in input:
        input = {k: val for k, val in input.items() if k != "release"}

    v = Validator(schema_general)
    retval = v.validate(input)
    if v.errors:
        print(v.errors)

    return retval


def heat_transfer_validation(input):
    """
    Validate input['heat_transfer'] deeper than cerberus

    Parameters
    ----------
    input : dict
        Structure holding input


    Return
    ----------
        : bool
        True for success, False for failure
    """
    retval = True

    # Ignore a top-level "release" block (validated separately in release_validation).
    if "release" in input:
        input = {k: val for k, val in input.items() if k != "release"}

    if input["calculation"]["type"] == "energybalance":
        if input["heat_transfer"]["type"] == "specified_h":
            schema_heattransfer = {
                "initial": {"required": True},
                "calculation": {"required": True},
                "validation": {"required": False},
                "rupture": {"required": False},
                "valve": {"required": True},
                "vessel": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "schema": {
                        "length": {"required": True, "type": "number"},
                        "diameter": {"required": True, "type": "number"},
                        "thickness": {"required": True, "type": "number", "min": 0.0},
                        "heat_capacity": {"required": True, "type": "number", "min": 1},
                        "thermal_conductivity": {
                            "required": False,
                            "type": "number",
                            "min": 0.0001,
                        },
                        "thermal_conductivity_biot": {
                            "required": False,
                            "type": "number",
                            "min": 0.0001,
                        },
                        "density": {"required": True, "type": "number", "min": 1},
                        "liner_thickness": {
                            "required": False,
                            "type": "number",
                            "min": 0.0,
                        },
                        "liner_heat_capacity": {
                            "required": False,
                            "type": "number",
                            "min": 1,
                        },
                        "liner_thermal_conductivity": {
                            "required": False,
                            "type": "number",
                            "min": 0.0001,
                        },
                        "liner_density": {
                            "required": False,
                            "type": "number",
                            "min": 1,
                        },
                        "orientation": {
                            "required": True,
                            "type": "string",
                            "allowed": ["vertical", "horizontal"],
                        },
                        "type": {
                            "required": False,
                            "type": "string",
                            "allowed": ["Flat-end", "DIN", "ASME F&D", "Hemispherical"],
                        },
                        "liquid_level": {
                            "required": False,
                            "type": "number",
                            "min": 0,
                        },
                        "wall_model": {
                            "required": False,
                            "type": "string",
                            "allowed": ["2d"],
                        },
                        "bottom_thickness": {"required": False, "type": "number", "min": 0.0},
                        "flange_thickness": {"required": False, "type": "number", "min": 0.0},
                        "lid_thickness": {"required": False, "type": "number", "min": 0.0},
                        "lid_diameter": {"required": False, "type": "number", "min": 0.0},
                        "sensor_depth": {"required": False, "type": "number", "min": 0.0},
                    },
                },
                "heat_transfer": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "allowed": [
                        "h_inner",
                        "h_outer",
                        "temp_ambient",
                        "type",
                        "D_throat",
                        "boiling",
                    ],
                    "schema": {
                        "type": {"type": "string", "allowed": ["specified_h"]},
                        "temp_ambient": {"required": True, "type": "number", "min": 0},
                        "h_outer": {"required": True, "type": "number", "min": 0},
                        "h_inner": {"required": True, "type": ["number", "string"]},
                        "D_throat": {"required": False, "type": "number", "min": 0},
                        "boiling": {"required": False, "type": "string", "allowed": ["rohsenow", "cooper"]},
                    },
                },
            }

        elif input["heat_transfer"]["type"] == "specified_Q":
            schema_heattransfer = {
                "initial": {"required": True},
                "calculation": {"required": True},
                "validation": {"required": False},
                "rupture": {"required": False},
                "valve": {"required": True},
                "vessel": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "schema": {
                        "length": {"required": True, "type": "number"},
                        "diameter": {"required": True, "type": "number"},
                        "thickness": {"required": False, "type": "number", "min": 0.0},
                        "heat_capacity": {
                            "required": False,
                            "type": "number",
                            "min": 1,
                        },
                        "density": {"required": False, "type": "number", "min": 1},
                        "orientation": {
                            "required": False,
                            "type": "string",
                            "allowed": ["vertical", "horizontal"],
                        },
                        "type": {
                            "required": False,
                            "type": "string",
                            "allowed": ["Flat-end", "DIN", "ASME F&D", "Hemispherical"],
                        },
                        "liquid_level": {
                            "required": False,
                            "type": "number",
                            "min": 0,
                        },
                    },
                },
                "heat_transfer": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "allowed": ["Q_fix", "type"],
                    "schema": {
                        "type": {"type": "string", "allowed": ["specified_Q"]},
                        "Q_fix": {"required": False, "type": "number"},
                    },
                },
            }

        elif input["heat_transfer"]["type"] == "specified_U":
            schema_heattransfer = {
                "initial": {"required": True},
                "calculation": {"required": True},
                "validation": {"required": False},
                "valve": {"required": True},
                "rupture": {"required": False},
                "vessel": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "schema": {
                        "length": {"required": True, "type": "number"},
                        "diameter": {"required": True, "type": "number"},
                        "thickness": {"required": False, "type": "number", "min": 0.0},
                        "heat_capacity": {
                            "required": False,
                            "type": "number",
                            "min": 1,
                        },
                        "density": {"required": False, "type": "number", "min": 1},
                        "orientation": {
                            "required": False,
                            "type": "string",
                            "allowed": ["vertical", "horizontal"],
                        },
                        "type": {
                            "required": False,
                            "type": "string",
                            "allowed": ["Flat-end", "DIN", "ASME F&D", "Hemispherical"],
                        },
                        "liquid_level": {
                            "required": False,
                            "type": "number",
                            "min": 0,
                        },
                    },
                },
                "heat_transfer": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "allowed": ["U_fix", "type", "temp_ambient"],
                    "schema": {
                        "type": {"type": "string", "allowed": ["specified_U"]},
                        "U_fix": {"required": False, "type": "number", "min": 0.0},
                        "temp_ambient": {"required": True, "type": "number", "min": 0},
                    },
                },
            }

        elif input["heat_transfer"]["type"] == "s-b":
            schema_heattransfer = {
                "initial": {"required": True},
                "calculation": {"required": True},
                "validation": {"required": False},
                "valve": {"required": True},
                "rupture": {"required": False},
                "vessel": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "schema": {
                        "length": {"required": True, "type": "number"},
                        "diameter": {"required": True, "type": "number"},
                        "thickness": {"required": True, "type": "number", "min": 0.0},
                        "heat_capacity": {"required": True, "type": "number", "min": 1},
                        "thermal_conductivity": {
                            "required": False,
                            "type": "number",
                            "min": 0.0001,
                        },
                        "thermal_conductivity_biot": {
                            "required": False,
                            "type": "number",
                            "min": 0.0001,
                        },
                        "density": {"required": True, "type": "number", "min": 1},
                        "liner_thickness": {
                            "required": False,
                            "type": "number",
                            "min": 0.0,
                        },
                        "liner_heat_capacity": {
                            "required": False,
                            "type": "number",
                            "min": 1,
                        },
                        "liner_thermal_conductivity": {
                            "required": False,
                            "type": "number",
                            "min": 0.0001,
                        },
                        "liner_density": {
                            "required": False,
                            "type": "number",
                            "min": 1,
                        },
                        "orientation": {
                            "required": True,
                            "type": "string",
                            "allowed": ["vertical", "horizontal"],
                        },
                        "type": {
                            "required": False,
                            "type": "string",
                            "allowed": ["Flat-end", "DIN", "ASME F&D", "Hemispherical"],
                        },
                        "liquid_level": {
                            "required": False,
                            "type": "number",
                            "min": 0,
                        },
                    },
                },
                "heat_transfer": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "allowed": ["fire", "type", "scaling"],
                    "schema": {
                        "type": {
                            "required": True,
                            "type": "string",
                            "allowed": ["s-b"],
                        },
                        "fire": {
                            "required": True,
                            "type": "string",
                            "allowed": [
                                "api_pool",
                                "api_pool_peak",
                                "api_jet",
                                "scandpower_pool",
                                "scandpower_jet",
                            ],
                        },
                        "scaling": {
                            "required": False,
                            "type": "number",
                            "min": 0.0,
                            "max": 1.0,
                        },
                    },
                },
            }

        elif input["heat_transfer"]["type"] == "specified_q":
            schema_heattransfer = {
                "initial": {"required": True},
                "calculation": {"required": True},
                "validation": {"required": False},
                "valve": {"required": True},
                "rupture": {"required": False},
                "vessel": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "schema": {
                        "length": {"required": True, "type": "number"},
                        "diameter": {"required": True, "type": "number"},
                        "thickness": {"required": True, "type": "number", "min": 0.0},
                        "heat_capacity": {"required": True, "type": "number", "min": 1},
                        "density": {"required": True, "type": "number", "min": 1},
                        "orientation": {
                            "required": True,
                            "type": "string",
                            "allowed": ["vertical", "horizontal"],
                        },
                        "type": {
                            "required": False,
                            "type": "string",
                            "allowed": ["Flat-end", "DIN", "ASME F&D", "Hemispherical"],
                        },
                        "liquid_level": {
                            "required": False,
                            "type": "number",
                            "min": 0,
                        },
                    },
                },
                "heat_transfer": {
                    "required": True,
                    "type": "dict",
                    "allow_unknown": False,
                    "allowed": ["type", "q_outer", "h_inner"],
                    "schema": {
                        "type": {"type": "string", "allowed": ["specified_q"]},
                        "q_outer": {
                            "required": True,
                            "anyof": [
                                {"type": "number"},
                                {
                                    "type": "dict",
                                    "schema": {
                                        "time": {"required": True, "type": "list"},
                                        "heat_flux": {"required": True, "type": "list"},
                                    },
                                },
                            ],
                        },
                        "h_inner": {"required": False, "type": ["number", "string"]},
                    },
                },
            }
        v = Validator(schema_heattransfer)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)

    return retval


def valve_validation(input):
    """
    Validate input['valve'] deeper than cerberus

    Parameters
    ----------
    input : dict
        Structure holding input


    Return
    ----------
        : bool
        True for success, False for failure
    """
    # Ignore a top-level "release" block (validated separately in release_validation).
    if "release" in input:
        input = {k: val for k, val in input.items() if k != "release"}

    schema_relief = {
        "initial": {"required": True},
        "calculation": {"required": True},
        "validation": {"required": False},
        "vessel": {"required": True},
        "rupture": {"required": False},
        "heat_transfer": {"required": True},
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": [
                        "orifice",
                        "psv",
                        "controlvalve",
                        "mdot",
                        "relief",
                        "hem_release",
                    ],
                },
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge", "filling"],
                },
                "diameter": {"required": False, "type": "number", "min": 0},
                "discharge_coef": {"required": False, "type": "number", "min": 0},
                "set_pressure": {"required": True, "type": "number", "min": 0},
                "end_pressure": {"type": "number", "min": 0},
                "blowdown": {"required": False, "type": "number", "min": 0, "max": 1},
                "back_pressure": {"required": True, "type": "number", "min": 0},
                "Cv": {"type": "number", "min": 0},
                "mdot": {"type": ["number", "list"]},
                "time": {"type": "list"},
            },
        },
    }

    schema_psv = {
        "initial": {"required": True},
        "calculation": {"required": True},
        "validation": {"required": False},
        "vessel": {"required": True},
        "rupture": {"required": False},
        "heat_transfer": {"required": False},
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": ["orifice", "psv", "controlvalve", "mdot"],
                },
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge", "filling"],
                },
                "diameter": {"required": True, "type": "number", "min": 0},
                "discharge_coef": {"required": True, "type": "number", "min": 0},
                "set_pressure": {"required": True, "type": "number", "min": 0},
                "end_pressure": {"type": "number", "min": 0},
                "blowdown": {"required": True, "type": "number", "min": 0, "max": 1},
                "back_pressure": {"required": True, "type": "number", "min": 0},
                "Cv": {"type": "number", "min": 0},
                "mdot": {"type": ["number", "list"]},
                "time": {"type": "list"},
            },
        },
    }

    schema_orifice = {
        "initial": {"required": True},
        "calculation": {"required": True},
        "validation": {"required": False},
        "vessel": {"required": True},
        "rupture": {"required": False},
        "heat_transfer": {"required": False},
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": ["orifice", "psv", "controlvalve", "mdot"],
                },
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge", "filling"],
                },
                "diameter": {"required": True, "type": "number", "min": 0},
                "discharge_coef": {"required": True, "type": "number", "min": 0},
                "set_pressure": {"type": "number", "min": 0},
                "end_pressure": {"type": "number", "min": 0},
                "blowdown": {"type": "number", "min": 0, "max": 1},
                "back_pressure": {"required": True, "type": "number", "min": 0},
                "Cv": {"type": "number", "min": 0},
                "mdot": {"type": ["number", "list"]},
                "time": {"type": "list"},
            },
        },
    }

    schema_hem_release = {
        "initial": {"required": True},
        "calculation": {"required": True},
        "validation": {"required": False},
        "vessel": {"required": True},
        "rupture": {"required": False},
        "heat_transfer": {"required": False},
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": ["hem_release"],
                },
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge"],
                },
                "diameter": {"required": True, "type": "number", "min": 0},
                "discharge_coef": {"required": True, "type": "number", "min": 0},
                "end_pressure": {"type": "number", "min": 0},
                "back_pressure": {"required": True, "type": "number", "min": 0},
                "Cv": {"type": "number", "min": 0},
            },
        },
    }
    schema_control_valve = {
        "initial": {"required": True},
        "rupture": {"required": False},
        "calculation": {"required": True},
        "validation": {"required": False},
        "vessel": {"required": True},
        "heat_transfer": {"required": False},
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": ["orifice", "psv", "controlvalve", "mdot"],
                },
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge", "filling"],
                },
                "back_pressure": {"required": True, "type": "number", "min": 0},
                "Cv": {"required": True, "type": "number", "min": 0},
                "time_constant": {"type": "number", "min": 0},
                "characteristic": {
                    "type": "string",
                    "allowed": ["linear", "eq", "fast"],
                },
            },
        },
    }

    schema_mdot = {
        "initial": {"required": True},
        "calculation": {"required": True},
        "validation": {"required": False},
        "vessel": {"required": True},
        "rupture": {"required": False},
        "heat_transfer": {"required": False},
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {
                    "required": True,
                    "type": "string",
                    "allowed": ["orifice", "psv", "controlvalve", "mdot"],
                },
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge", "filling"],
                },
                "mdot": {"required": True, "type": ["number", "list"]},
                "time": {"type": ["number", "list"]},
                "back_pressure": {"required": True, "type": "number", "min": 0},
		"end_pressure": {"required": False, "type": "number", "min": 0},
            },
        },
    }

    # "none": no throttling device on the vessel - the outflow is driven entirely by a
    # top-level ``release`` block (see release_validation). Only type/flow are needed.
    schema_none = {
        "initial": {"required": True},
        "calculation": {"required": True},
        "validation": {"required": False},
        "vessel": {"required": True},
        "rupture": {"required": False},
        "heat_transfer": {"required": False},
        "valve": {
            "required": True,
            "type": "dict",
            "allow_unknown": False,
            "schema": {
                "type": {"required": True, "type": "string", "allowed": ["none"]},
                "flow": {
                    "required": True,
                    "type": "string",
                    "allowed": ["discharge", "filling"],
                },
                "back_pressure": {"required": False, "type": "number", "min": 0},
                "end_pressure": {"required": False, "type": "number", "min": 0},
            },
        },
    }

    retval = True
    if input["valve"]["type"] == "relief":
        v = Validator(schema_relief)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)

    if input["valve"]["type"] == "psv":
        v = Validator(schema_psv)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)
    elif input["valve"]["type"] == "orifice":
        v = Validator(schema_orifice)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)
    elif input["valve"]["type"] == "hem_release":
        v = Validator(schema_hem_release)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)
    elif input["valve"]["type"] == "controlvalve":
        v = Validator(schema_control_valve)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)
    elif input["valve"]["type"] == "mdot":
        v = Validator(schema_mdot)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)
    elif input["valve"]["type"] == "none":
        v = Validator(schema_none)
        retval = v.validate(input)
        if v.errors:
            print(v.errors)

    return retval


def release_validation(input):
    """
    Validate a top-level ``release`` block (thermopack CO2 HEM release + dry ice).

    The release scenario is tailored for pure CO2 and reuses the non-equilibrium (NEM)
    two-phase model, so it enforces a set of cross-field constraints in addition to the
    ``release`` sub-schema.

    Parameters
    ----------
    input : dict
        Structure holding input

    Return
    ----------
        : bool
        True for success, False for failure
    """
    schema_release = {
        "type": {"required": True, "type": "string", "allowed": ["liquid", "gas", "mix"]},
        "diameter": {"required": True, "type": "number", "min": 0},
        "discharge_coef": {"required": True, "type": "number", "min": 0},
        # Optional separate Cd for a gas discharge (gas release or the gas tail of a
        # liquid release); defaults to discharge_coef when omitted.
        "discharge_coef_gas": {"required": False, "type": "number", "min": 0},
        "discharge_location": {"required": False, "type": "number", "min": 0},
        "static_head": {"required": False, "type": "boolean"},
        # Stagnation of a vapour discharge above the triple point: the vapour zone's own state
        # ("zone", default) or saturated vapour at the vessel pressure ("saturated").
        "vapour_stagnation": {"required": False, "type": "string", "allowed": ["zone", "saturated"]},
        "back_pressure": {"required": False, "type": "number", "min": 0},
        "atm_pressure": {"required": False, "type": "number", "min": 0},
        "eos": {"required": False, "type": "string", "allowed": ["CoolProp", "tcPR"]},
        "solid_in_vessel": {"required": False, "type": "boolean"},
        "solid_h_inner": {"required": False, "type": ["number", "string"]},
        "solid_h_gas_wall": {
            "required": False,
            "anyof": [
                {"type": "number", "min": 0},
                {"type": "string", "allowed": ["calc", "churchill"]},
            ],
        },
        "solid_h_gas_liquid": {"required": False, "type": "number", "min": 0},
        "solid_h_gas_solid": {"required": False, "type": "number", "min": 0},
        "solid_h_wall_solid": {"required": False, "type": "number", "min": 0},
        "solid_descent_contact": {"required": False, "type": "string", "allowed": ["boiling", "film"]},
        "liquid_dryout_height": {"required": False, "type": "number", "min": 0},
        "solid_gas_wall_frac": {"required": False, "type": "number", "min": 0, "max": 1},
        # Non-equilibrium factor for a liquid discharge (0 = HEM, 1 = frozen all-liquid).
        "liquid_nonequilibrium": {"required": False, "type": "number", "min": 0, "max": 1},
        # Fade the non-equilibrium factor linearly with (P - P_triple) as the vessel blows down.
        "liquid_ne_pressure_scaled": {"required": False, "type": "boolean"},
    }
    v = Validator(schema_release)
    retval = v.validate(input["release"])
    if v.errors:
        print({"release": v.errors})

    # Cross-field constraints (tailored for CO2, two-phase NEM energy balance)
    if input["initial"].get("fluid") != "CO2":
        print("release: only fluid 'CO2' is currently supported")
        retval = False
    calc = input.get("calculation", {})
    if not calc.get("non_equilibrium", False):
        print("release: requires calculation.non_equilibrium = true")
        retval = False
    if calc.get("type") != "energybalance":
        print("release: requires calculation.type = 'energybalance'")
        retval = False
    # vessel.liquid_level is required for a two-phase start; it may be omitted for a single
    # dense-phase start (the model discharges the dense phase until it flashes into two-phase).
    return retval


def validation(input):
    """
    Aggregate validation using cerberus

    Parameters
    ----------
    input : dict
        Structure holding input


    Return
    ----------
        : bool
        True for success, False for failure
    """
    # A top-level ``release`` block is validated separately; the standard validators
    # ignore it internally, so it is safe to pass the full input to them.
    if "release" in input and not release_validation(input):
        return False

    return (
        validate_mandatory_ruleset(input)
        and valve_validation(input)
        and heat_transfer_validation(input)
    )
