# HydDown hydrogen/other gas depressurisation
# Copyright (c) 2021-2025 Anders Andreasen
# Published under an MIT license

"""
thermopack-based CO2 release model (HEM discharge rate + dry-ice atmospheric state).

Why this module exists
-----------------------
When liquefied/pressurised CO2 is released and expands towards atmospheric pressure it
crosses the **triple point** (P_triple = 5.18 bar, T_triple = -56.6 degC). Below the triple
point liquid CO2 cannot exist and the stream is a mixture of **vapour + solid CO2
(dry ice / "snow")** on the sublimation line (frost point ~ -79 degC / 194.14 K).

CoolProp - the main HydDown backend - cannot evaluate CO2 below the triple point, so it can
neither integrate the HEM isentrope through a sub-triple-point throat nor compute the
atmospheric end state. This module uses **thermopack (tcPR + solid CO2 EoS)** instead, whose
solid-aware ``two_phase_psflash`` returns vapour+solid states (phase index 7, solid fraction
in the ``betaL`` slot). All thermodynamics stay inside thermopack, so there is a single
consistent reference basis - no CoolProp/thermopack basis bridge (see DRY_ICE_HANDOVER.md
sec. 5.1/5.2 for the +415.8 kJ/mol offset trap this avoids).

Scope: tailored for **pure CO2**. Two release cases (DRY_ICE_HANDOVER.md sec. 2):
  * hole in the liquid space  -> saturated-liquid stagnation
  * hole in the vapour space  -> saturated-vapour stagnation

The class is deliberately self-contained: HydDown constructs it once and calls it per
timestep with the current tank pressure; no thermopack import leaks into the HydDown class.

Public API (:class:`CO2ReleaseModel`)
    stagnation(P, phase)            -> (h0[J/kg], s0[J/mol/K], rho0[kg/m3], T0[K])
    hem_rate(P0, phase, Cd, area)   -> dict with mdot, throat diagnostics, stagnation state
    atm_split(h0_mass)              -> {T, vapour_frac, solid_frac} isenthalpic flash to 1 atm
    atm_split_isentropic(s0_molar)  -> {T, vapour_frac, solid_frac} isentropic (blast bound)
    release_state(P0, phase, Cd, area) -> (rate_dict, atm_dict)  convenience wrapper
"""

import math

import numpy as np
from scipy import optimize

# thermopack is imported lazily inside CO2ReleaseModel.__init__ so this module (and the
# CoolProp-only subclass in co2_release_cp.py) can be imported without a thermopack install.


# --- CO2 constants -----------------------------------------------------------------
M_CO2 = 0.0440095          # kg/mol (molar mass of CO2)
P_TRIPLE = 5.18e5          # Pa    (CO2 triple-point pressure)
T_TRIPLE = 216.592         # K     (CO2 triple-point temperature)
P_CRIT = 7.3773e6          # Pa    (CO2 critical pressure)
P_ATM_DEFAULT = 101325.0   # Pa

# thermopack two_phase_psflash phase index for a vapour + solid equilibrium.
# In that regime the solid mole fraction is returned in the ``betaL`` slot
# (DRY_ICE_HANDOVER.md sec. 5.4).
PHASE_VAP_SOLID = 7


def _scal(x):
    """Coerce a thermopack return (scalar, 1-tuple or length-1 array) to a float."""
    try:
        return float(x[0])
    except (TypeError, IndexError, KeyError):
        return float(x)


class CO2ReleaseModel:
    """Homogeneous-equilibrium CO2 release rate and dry-ice atmospheric end state.

    Parameters
    ----------
    back_pressure : float
        Downstream/back pressure the HEM throat expands against [Pa]. For an
        atmospheric release this equals ``atm_pressure``.
    atm_pressure : float
        Pressure at which the atmospheric (dry-ice) state is evaluated [Pa].
    eos : str
        Equation of state. Only ``"tcPR"`` is supported (translated-consistent
        Peng-Robinson) because the solid CO2 model is calibrated against it.
    """

    def __init__(self, back_pressure=P_ATM_DEFAULT, atm_pressure=P_ATM_DEFAULT, eos="tcPR",
                 liquid_nonequilibrium=0.0, liquid_ne_pressure_scaled=False,
                 liquid_ne_pref=None):
        if str(eos).lower().replace("-", "") != "tcpr":
            raise ValueError(
                f"Unsupported eos '{eos}'. Only 'tcPR' is supported for CO2 dry-ice modelling."
            )
        from thermopack.tcPR import tcPR  # lazy import (see module header)
        self.eos = tcPR("CO2")
        self.eos.init_solid("CO2")
        self.z = np.array([1.0])
        self.LIQ = self.eos.LIQPH
        self.VAP = self.eos.VAPPH
        self.M = self.eos.compmoleweight(1) / 1000.0  # g/mol -> kg/mol
        self.p_back = back_pressure
        self.p_atm = atm_pressure
        # Non-equilibrium factor N in [0,1] for a LIQUID discharge (delayed / metastable
        # flashing through a short orifice). N=0 -> equilibrium HEM; N=1 -> frozen all-liquid
        # (metastable Bernoulli) flux. The liquid flux is blended as
        #   G = sqrt((1-N)*G_HEM**2 + N*G_frozen**2).
        # A saturated liquid through a SHORT sharp orifice has no time to flash and discharges
        # well above equilibrium HEM (toward the frozen liquid); N captures how far. Gas
        # discharge is unaffected (single phase, nothing to flash).
        self.liquid_nonequilibrium = float(liquid_nonequilibrium)
        # Optional pressure scaling of the non-equilibrium factor: the metastable boost is a
        # saturated low-pressure effect that fades toward equilibrium HEM as the vessel
        # depressurises toward the triple point (CARDICE/Ineris: N ~ 0.013*(P0-Ptr[bar])).
        # When enabled, the user's N is scaled by clip((P - Ptr)/(P_ref - Ptr), 0, 1), so N =
        # N_user at the reference (initial) pressure P_ref and -> 0 at the triple point.
        self.liquid_ne_pressure_scaled = bool(liquid_ne_pressure_scaled)
        self.liquid_ne_pref = liquid_ne_pref
        self.P_TRIPLE = P_TRIPLE  # convenience: the (literature) validity-floor constant
        self._init_atm_endpoints()
        self._init_triple_point()
        self._init_gas_table()

    # ------------------------------------------------------------------ setup
    def _init_gas_table(self):
        """Precompute superheated-gas properties at the triple-point pressure.

        The two-zone below-triple model steps the gas zone many times with a per-step
        root-find; doing that with live thermopack flashes is far too slow. At the
        triple-point pressure (the plateau) the gas properties depend only on T, so a 1-D
        table (T -> u, rho, h, and the HEM mass flux G) is built once and interpolated.
        """
        T = np.linspace(self.T_TRIPLE_EOS - 0.2, 345.0, 180)
        u = np.empty_like(T)
        rho = np.empty_like(T)
        h = np.empty_like(T)
        G = np.empty_like(T)
        P = self.P_TRIPLE_EOS
        for i, Ti in enumerate(T):
            v = _scal(self.eos.specific_volume(Ti, P, self.z, self.VAP)) / self.M
            hi = _scal(self.eos.enthalpy(Ti, P, self.z, self.VAP)) / self.M
            u[i] = hi - P * v
            rho[i] = 1.0 / v
            h[i] = hi
            G[i] = self.gas_leak_rate(Ti, P, 1.0, 1.0)["mdot"]  # Cd*area = 1 -> flux
        self._gt_T, self._gt_u, self._gt_rho, self._gt_h, self._gt_G = T, u, rho, h, G

        # --- 2-D table over (T, P) for the descent (P floats below the triple point) ---
        # Only the cheap state properties are tabulated (one flash each); the descent leak
        # rate is computed live per step (far fewer steps than tabulating G everywhere).
        Pgrid = np.linspace(self.p_back * 0.85, self.P_TRIPLE_EOS * 1.001, 55)
        Tgrid = np.linspace(self.T_TRIPLE_EOS - 30.0, 345.0, 70)
        RHO = np.empty((Tgrid.size, Pgrid.size))
        U2 = np.empty_like(RHO)
        H2 = np.empty_like(RHO)
        for a, Ti in enumerate(Tgrid):
            for b, Pi in enumerate(Pgrid):
                v = _scal(self.eos.specific_volume(Ti, Pi, self.z, self.VAP)) / self.M
                hi = _scal(self.eos.enthalpy(Ti, Pi, self.z, self.VAP)) / self.M
                RHO[a, b] = 1.0 / v
                U2[a, b] = hi - Pi * v
                H2[a, b] = hi
        self._g2_T, self._g2_P, self._g2_rho, self._g2_u, self._g2_h = (
            Tgrid, Pgrid, RHO, U2, H2)
        # sublimation line vs pressure: T_sub(P), and saturated-vapour h,u there
        self._sl_P = np.linspace(self.p_back * 0.9, self.P_TRIPLE_EOS * 0.999, 50)
        self._sl_T = np.array([
            optimize.brentq(lambda T: self._sublimation_pressure(T) - Pi, 180.0,
                            self.T_TRIPLE_EOS - 1e-4)
            for Pi in self._sl_P])
        self._sl_us = np.array([
            (_scal(self.eos.solid_enthalpy(Ti, Pi, self.z)) / self.M) - Pi *
            (_scal(self.eos.solid_volume(Ti, Pi, self.z)) / self.M)
            for Ti, Pi in zip(self._sl_T, self._sl_P)])

    def _gas_P_from_rho_T(self, rho, T):
        """Gas pressure from density and temperature (invert the 2-D rho table at T)."""
        a = int(np.clip(np.searchsorted(self._g2_T, T) - 1, 0, self._g2_T.size - 2))
        wa = (self._g2_T[a + 1] - T) / (self._g2_T[a + 1] - self._g2_T[a])
        rho_row = wa * self._g2_rho[a] + (1 - wa) * self._g2_rho[a + 1]  # rho vs P at this T
        # rho decreases with P? no - rho increases with P; invert monotonic
        order = np.argsort(rho_row)
        return float(np.interp(rho, rho_row[order], self._g2_P[order]))

    def _gas2d(self, arr, T, P):
        """Bilinear interpolation of a 2-D gas array at (T, P)."""
        a = int(np.clip(np.searchsorted(self._g2_T, T) - 1, 0, self._g2_T.size - 2))
        b = int(np.clip(np.searchsorted(self._g2_P, P) - 1, 0, self._g2_P.size - 2))
        wa = (self._g2_T[a + 1] - T) / (self._g2_T[a + 1] - self._g2_T[a])
        wb = (self._g2_P[b + 1] - P) / (self._g2_P[b + 1] - self._g2_P[b])
        return float(
            wa * wb * arr[a, b] + wa * (1 - wb) * arr[a, b + 1]
            + (1 - wa) * wb * arr[a + 1, b] + (1 - wa) * (1 - wb) * arr[a + 1, b + 1])

    def _T_sub_of_P(self, P):
        return float(np.interp(P, self._sl_P, self._sl_T))

    def _gas_T_from_u_P(self, u, P):
        """Gas temperature from internal energy at pressure P (invert u(.,P) column)."""
        b = int(np.clip(np.searchsorted(self._g2_P, P) - 1, 0, self._g2_P.size - 2))
        wb = (self._g2_P[b + 1] - P) / (self._g2_P[b + 1] - self._g2_P[b])
        u_col = wb * self._g2_u[:, b] + (1 - wb) * self._g2_u[:, b + 1]  # u vs T at this P
        return float(np.interp(u, u_col, self._g2_T))

    def two_zone_descent_step(self, m_g, U_g, m_solid, P_prev, Q_wg, UA_gs, dt, Cd, area, V,
                              C_wall=0.0, T_wall_prev=None, Q_wall_ext=0.0, exact=False,
                              dE_solid=0.0, UA_wall=None):
        """One timestep of the two-zone sublimation descent (liquid exhausted).

        A warm gas zone leaks and depressurises; the solid rides the sublimation line,
        subliming (a) to cool itself as the pressure falls and (b) from the gas->solid
        interphase heat ``UA_gs*(T_g - T_s)``. That interphase term both cools the gas and
        sublimes extra dry ice - the single lever that trades gas superheat against
        retained solid. With ``UA_gs = 0`` the solid is adiabatic and mostly retained.

        Energy-consistent option (``exact=True``): the latent heat is the local
        h_vap(T_s, P) - h_s(T_s) and the bed self-cooling uses the tabulated solid enthalpy
        instead of the triple-point constants, without clipping: if T_sub(P) rises over a step
        the bed warms by vapour deposition rather than for free. A condensate-contact wall of
        heat capacity ``C_wall`` [J/K], at ``T_wall_prev`` and receiving ``Q_wall_ext`` [W] from
        outside, exchanges with the bed it is buried against through the conductance ``UA_wall``
        [W/K] (implicit in the wall temperature; ``None`` holds it on the sublimation line): the
        heat it releases (or takes up) sublimes (or deposits) dry ice. When the bed is exhausted,
        the part it could not absorb stays in the wall (returned as ``T_wall_new``).
        ``dE_solid`` [J] is a one-off solid energy offset relative to the sublimation-line
        state (carried over from the plateau), released through the same lever.

        The bed (and bed-coupled wall) heat capacity ties the sublimation to the pressure, a
        stiff feedback that an explicit update over-shoots at large steps; the energy-consistent
        step is therefore implicit in the end-of-step pressure (a bracketed 1-D root).
        """
        if exact:
            return self._descent_step_implicit(m_g, U_g, m_solid, P_prev, Q_wg, UA_gs, dt, Cd,
                                               area, V, C_wall, T_wall_prev, Q_wall_ext, dE_solid,
                                               UA_wall)
        V_g = V - m_solid * self.v_s
        rho_g = m_g / V_g
        T_g = self._gas_T_from_u_P(U_g / m_g, P_prev)
        P = min(max(self._gas_P_from_rho_T(rho_g, T_g), self.p_back * 0.9), self.P_TRIPLE_EOS)
        T_s = self._T_sub_of_P(P)
        T_s_prev = self._T_sub_of_P(P_prev)
        # gas -> solid interphase heat (cools the gas, sublimes solid)
        Q_gs = max(UA_gs * (T_g - T_s), 0.0)
        h_vap_sub = self._gas2d(self._g2_h, T_s, P)  # vapour enthalpy leaving the solid
        selfcool = getattr(self, "solid_selfcool_frac", 1.0)
        # dm_cool = whole-bed self-cooling along the sublimation line. In reality only the exposed
        # bed SURFACE follows T_sub(P) quickly; the insulated bulk lags, so scaling by an effective
        # self-cool fraction (solid_selfcool_frac, default 1.0 = whole bed) is a crude bed-thermal-
        # resistance knob for experiments.
        dm_cool = selfcool * m_solid * self.cp_solid * max(T_s_prev - T_s, 0.0) / self.L_sub
        dm_int = Q_gs * dt / self.L_sub
        dm_sub = min(dm_cool + dm_int, m_solid)
        Q_gs_used = Q_gs
        T_wall_new = T_wall_prev
        mdot = self.gas_leak_rate(T_g, P, Cd, area)["mdot"]  # live (few descent steps)
        h_g = self._gas2d(self._g2_h, T_g, P)
        m_g = m_g - mdot * dt + dm_sub
        U_g = U_g + dt * (Q_wg - Q_gs_used) - mdot * dt * h_g + dm_sub * h_vap_sub
        m_solid = m_solid - dm_sub
        return {"m_g": max(m_g, 1e-9), "U_g": U_g, "m_solid": max(m_solid, 0.0),
                "T_g": T_g, "T_s": T_s, "P": P, "mdot": mdot, "h_out": h_g,
                "T_wall_new": T_wall_new}

    def _descent_step_implicit(self, m_g, U_g, m_solid, P_prev, Q_wg, UA_gs, dt, Cd, area, V,
                               C_wall, T_wall_prev, Q_wall_ext, dE_solid, UA_wall=None):
        """Energy-consistent descent step, implicit in the end-of-step pressure P.

        For a trial P the bed sits at T_s = T_sub(P); the sublimed (or, if negative, deposited)
        mass releases exactly the bed internal-energy change between T_sub(P_prev) and T_s, the heat the
        wall gives the bed (backward Euler in the wall temperature, so the share phi =
        UA dt / (C + UA dt) of the wall's excess over T_s and of its ambient gain), the gas->bed
        heat and the carried offset ``dE_solid``. The gas
        zone gains that mass with the vapour enthalpy at the bed, less the boundary work of
        expanding into the volume it vacates, loses the leak (explicit, from
        the start-of-step gas state) and receives the wall heat; P is the root of
        P_gas(m_g', U_g', V_g') - P. The residual falls monotonically with P.
        """
        selfcool = getattr(self, "solid_selfcool_frac", 1.0)
        T_g0 = self._gas_T_from_u_P(U_g / m_g, P_prev)
        mdot = self.gas_leak_rate(T_g0, P_prev, Cd, area)["mdot"]
        h_g = self._gas2d(self._g2_h, T_g0, P_prev)  # leak enthalpy (start-of-step state)
        Q_gs = max(UA_gs * (T_g0 - self._T_sub_of_P(P_prev)), 0.0)
        u_s_prev = self._u_sub_vap_of_P(P_prev)
        coupled = C_wall > 0.0 and T_wall_prev is not None and m_solid > 0.0
        phi = 1.0 if UA_wall is None else UA_wall * dt / (C_wall + UA_wall * dt) if coupled else 0.0

        def state(P):
            T_s = self._T_sub_of_P(P)
            h_s = self._h_solid_of_P(P)
            h_v = self._gas2d(self._g2_h, T_s, P)
            L = h_v - h_s
            # the bed is incompressible (constant v_s): its sensible heat is the change of its
            # internal energy, not of its enthalpy, which would add the work term m_s v_s dP
            dm_c = (selfcool * m_solid * (u_s_prev - (h_s - P * self.v_s)) + dE_solid) / L
            dm_i = Q_gs * dt / L
            E_wall = phi * (C_wall * (T_wall_prev - T_s) + Q_wall_ext * dt) if coupled else 0.0
            dm_w = E_wall / L
            # the bed cannot sublime more than it holds: the wall keeps the excess first,
            # then the gas keeps its unused interphase heat
            excess = dm_c + dm_i + dm_w - m_solid
            if excess > 0.0:
                cut = min(excess, max(dm_w, 0.0)); dm_w -= cut; excess -= cut
                cut = min(excess, dm_i); dm_i -= cut; excess -= cut
                dm_c -= excess
            dm = dm_c + dm_i + dm_w
            mg2 = m_g - mdot * dt + dm
            # the sublimed vapour enters with its enthalpy and expands into the volume the solid
            # vacates (boundary work P v_s dm), so that U_g + m_s u_s is conserved
            Ug2 = U_g + dt * Q_wg - dm_i * L - mdot * dt * h_g + dm * (h_v - P * self.v_s)
            Vg2 = V - (m_solid - dm) * self.v_s
            if mg2 <= 0.0:
                # trial P so high that deposition would take all the gas: the gas pressure is ~0
                return {"res": -P}
            T_g2 = self._gas_T_from_u_P(Ug2 / mg2, P)
            P_gas = self._gas_P_from_rho_T(mg2 / Vg2, T_g2)
            return {"res": P_gas - P, "m_g": mg2, "U_g": Ug2, "dm": dm, "T_g": T_g2, "T_s": T_s,
                    "E_wall": E_wall, "dm_w": dm_w, "L": L}

        P_lo, P_hi = self.p_back * 0.9, self.P_TRIPLE_EOS
        # bracket locally around the previous pressure first (the step changes P by a few %),
        # widening to the full sub-triple range only if needed
        a, b = max(P_lo, 0.8 * P_prev), min(P_hi, 1.02 * P_prev)
        ra, rb = state(a)["res"], state(b)["res"]
        if ra * rb > 0.0:
            a, b = P_lo, P_hi
            ra, rb = state(a)["res"], state(b)["res"]
        if ra * rb > 0.0:
            # no sign change (pinned at a bound, e.g. the back pressure): take the nearer bound
            P = a if abs(ra) < abs(rb) else b
        else:
            P = optimize.brentq(lambda p: state(p)["res"], a, b, xtol=1.0, rtol=1e-10)
        s = state(P)
        if "m_g" not in s:  # degenerate bound: fall back to the previous pressure
            P = P_prev
            s = state(P)
        if coupled:
            # the wall keeps its ambient gain minus what it actually passed to the bed
            T_wall_new = T_wall_prev + (Q_wall_ext * dt - s["dm_w"] * s["L"]) / C_wall
        elif C_wall > 0.0 and T_wall_prev is not None:
            T_wall_new = T_wall_prev + Q_wall_ext * dt / C_wall
        else:
            T_wall_new = T_wall_prev
        return {"m_g": max(s["m_g"], 1e-9), "U_g": s["U_g"], "m_solid": max(m_solid - s["dm"], 0.0),
                "T_g": s["T_g"], "T_s": s["T_s"], "P": P, "mdot": mdot, "h_out": h_g,
                "T_wall_new": T_wall_new}

    def _u_sub_vap_of_P(self, P):
        return float(np.interp(P, self._sl_P, self._sl_us))

    def _h_solid_of_P(self, P):
        """Solid specific enthalpy on the sublimation line at pressure P [J/kg]."""
        return self._u_sub_vap_of_P(P) + P * self.v_s

    def sublimation_latent_heat(self, P):
        """Local latent heat of sublimation h_vap(T_sub, P) - h_s(T_sub) [J/kg]."""
        return self._gas2d(self._g2_h, self._T_sub_of_P(P), P) - self._h_solid_of_P(P)

    # -- gas-table interpolants (triple-point pressure) --
    def gas_T_from_u(self, u):
        return float(np.interp(u, self._gt_u, self._gt_T))

    def gas_u_at(self, T):
        return float(np.interp(T, self._gt_T, self._gt_u))

    def gas_rho_at(self, T):
        return float(np.interp(T, self._gt_T, self._gt_rho))

    def gas_h_at(self, T):
        return float(np.interp(T, self._gt_T, self._gt_h))

    def gas_G_at(self, T):
        return float(np.interp(T, self._gt_T, self._gt_G))

    # ------------------------------------------------------------------ setup (cont.)
    def _init_atm_endpoints(self):
        """Pre-compute the (time-invariant) 1-atm endpoint constants.

        The frost point and the pure-phase gas/solid enthalpies at the atmospheric
        frost point depend only on the back pressure, so they are computed once and
        reused by the isenthalpic lever at every timestep (DRY_ICE_HANDOVER.md sec. 4).
        The frost point is obtained directly from a psflash whose entropy brackets the
        gas/solid values - this lands on the gas<->solid Gibbs-equality frost point
        (194.14 K), consistent with the lever it feeds (sec. 5.3).
        """
        s_gas = _scal(self.eos.entropy(195.0, self.p_atm, self.z, self.VAP))
        s_sol = _scal(self.eos.solid_entropy(195.0, self.p_atm, self.z))
        fr = self.eos.two_phase_psflash(self.p_atm, self.z, 0.5 * (s_gas + s_sol))
        self.T_frost = fr.T
        self.h_gas_atm = _scal(self.eos.enthalpy(self.T_frost, self.p_atm, self.z, self.VAP)) / self.M
        self.h_solid_atm = _scal(self.eos.solid_enthalpy(self.T_frost, self.p_atm, self.z)) / self.M

    # ------------------------------------------------------------- stagnation
    def stagnation(self, P, phase):
        """Saturated stagnation state feeding the hole at tank pressure ``P``.

        Parameters
        ----------
        P : float
            Tank (stagnation) pressure [Pa]. Must be below the CO2 critical pressure
            (the vessel is two-phase, so this always holds within scope).
        phase : str
            ``"liquid"`` -> saturated liquid (hole in the liquid space);
            anything else -> saturated vapour (hole in the vapour space).

        Returns
        -------
        h0 : float
            Mass-specific stagnation enthalpy [J/kg].
        s0 : float
            **Molar** stagnation entropy [J/mol/K] (the unit thermopack's flashes expect).
        rho0 : float
            Stagnation density [kg/m3].
        T0 : float
            Saturation temperature at ``P`` [K].
        """
        if P >= P_CRIT:
            raise ValueError(
                f"Stagnation pressure {P/1e5:.2f} bar >= CO2 critical pressure "
                f"{P_CRIT/1e5:.2f} bar - saturated stagnation is undefined."
            )
        Tsat = _scal(self.eos.bubble_temperature(P, self.z))
        ph = self.LIQ if phase == "liquid" else self.VAP
        h0 = _scal(self.eos.enthalpy(Tsat, P, self.z, ph)) / self.M
        s0 = _scal(self.eos.entropy(Tsat, P, self.z, ph))  # molar - fed straight to psflash
        v0 = _scal(self.eos.specific_volume(Tsat, P, self.z, ph))
        return h0, s0, self.M / v0, Tsat

    # ------------------------------------------------ isentrope mixture props
    def _iso_props(self, P, s0_molar):
        """Mass enthalpy, density, T and solid fraction on the isentrope at pressure ``P``.

        Uses the solid-aware psflash so that below the triple point the throat state is
        a vapour + dry-ice mixture and its density/enthalpy carry the solid fraction
        (the "dry-ice lever at the throat").
        """
        fr = self.eos.two_phase_psflash(P, self.z, s0_molar)
        T, bv, bl = fr.T, fr.betaV, fr.betaL
        if fr.phase == PHASE_VAP_SOLID:
            # vapour + solid: ``bl`` is the solid mole fraction
            hv = _scal(self.eos.enthalpy(T, P, self.z, self.VAP))
            vv = _scal(self.eos.specific_volume(T, P, self.z, self.VAP))
            hs = _scal(self.eos.solid_enthalpy(T, P, self.z))
            vs = _scal(self.eos.solid_volume(T, P, self.z))
            h = bv * hv + bl * hs
            v = bv * vv + bl * vs
            solid = bl
        elif 0.0 < bv < 1.0:
            # vapour + liquid (above the triple point)
            hv = _scal(self.eos.enthalpy(T, P, self.z, self.VAP))
            vv = _scal(self.eos.specific_volume(T, P, self.z, self.VAP))
            hl = _scal(self.eos.enthalpy(T, P, self.z, self.LIQ))
            vl = _scal(self.eos.specific_volume(T, P, self.z, self.LIQ))
            h = bv * hv + bl * hl
            v = bv * vv + bl * vl
            solid = 0.0
        else:
            # single phase
            ph = self.VAP if bv >= 0.5 else self.LIQ
            h = _scal(self.eos.enthalpy(T, P, self.z, ph))
            v = _scal(self.eos.specific_volume(T, P, self.z, ph))
            solid = 0.0
        return h / self.M, self.M / v, T, solid

    # --------------------------------------------------------------- HEM rate
    def hem_rate(self, P0, phase, Cd, area):
        """Homogeneous-equilibrium mass flow through the hole.

        Integrates the isentrope from the stagnation state down to the choked throat,
        maximising the mass flux ``G = rho * sqrt(2 * (h0 - h))``. The maximiser is the
        choked throat; if the flux keeps rising to the back pressure the flow is
        unchoked and the throat sits at ``back_pressure``.

        Parameters
        ----------
        P0 : float
            Stagnation/tank pressure [Pa].
        phase : str
            ``"liquid"`` or ``"gas"`` (see :meth:`stagnation`).
        Cd : float
            Discharge coefficient [-].
        area : float
            Hole area [m2].

        Returns
        -------
        dict
            ``mdot`` [kg/s], ``G`` [kg/m2/s], ``P_throat`` [Pa], ``T_throat`` [K],
            ``solid_frac_throat`` [-], ``choked`` [bool] and the stagnation state
            (``h0`` [J/kg], ``s0`` [J/mol/K], ``rho0`` [kg/m3], ``T0`` [K]).
        """
        h0, s0, rho0, T0 = self.stagnation(P0, phase)
        r = self.hem_rate_from_stagnation(h0, s0, rho0, T0, P0, Cd, area)
        if phase == "liquid" and self.liquid_nonequilibrium > 0.0 and r["mdot"] > 0.0:
            # Non-equilibrium (delayed-flashing) boost: blend the equilibrium HEM flux with
            # the frozen all-liquid Bernoulli flux G_frozen = sqrt(2*rho_l*(P0 - p_back)),
            # the metastable limit where the liquid never flashes. rho0 is the saturated
            # liquid density at P0.
            N = self.liquid_nonequilibrium
            if self.liquid_ne_pressure_scaled and self.liquid_ne_pref:
                # fade the boost linearly with (P - P_triple) so it -> 0 near the triple point
                scale = (P0 - self.P_TRIPLE) / (self.liquid_ne_pref - self.P_TRIPLE)
                N = N * min(max(scale, 0.0), 1.0)
            G_frozen = math.sqrt(2.0 * rho0 * max(P0 - self.p_back, 0.0))
            G_ne = math.sqrt((1.0 - N) * r["G"] ** 2 + N * G_frozen ** 2)
            r["G_HEM"] = r["G"]
            r["G_frozen"] = G_frozen
            r["G"] = G_ne
            r["mdot"] = Cd * area * G_ne
            if r.get("rho_throat", 0.0) > 0.0:
                r["v_throat"] = G_ne / r["rho_throat"]   # keep v = G/rho consistent with the NE flux
        return r

    def hem_rate_from_stagnation(self, h0, s0, rho0, T0, P0, Cd, area):
        """HEM mass flow from an explicit stagnation state (see :meth:`hem_rate`).

        Used when the stagnation is not a simple saturated liquid/vapour at ``P0`` -
        e.g. a vapour leak on the sublimation line below the triple point, where
        ``bubble_temperature`` is undefined. ``h0`` [J/kg], ``s0`` [J/mol/K],
        ``rho0`` [kg/m3], ``T0`` [K], ``P0`` [Pa] describe the upstream state.
        """
        stag = {"h0": h0, "s0": s0, "rho0": rho0, "T0": T0}
        if P0 <= self.p_back:
            return {"mdot": 0.0, "G": 0.0, "P_throat": P0, "T_throat": T0,
                    "rho_throat": rho0, "v_throat": 0.0,
                    "solid_frac_throat": 0.0, "choked": False, **stag}

        def neg_flux(P):
            hk, rho, _T, _solid = self._iso_props(P, s0)
            dh = h0 - hk
            return -rho * math.sqrt(2.0 * dh) if dh > 0.0 else 0.0

        # The flux curve G(P) can carry TWO local maxima across the triple-point kink:
        # one on the vapour+liquid branch (throat above 5.18 bar) and one on the
        # vapour+solid branch (throat below it). A bare bounded search can lock onto the
        # wrong one, so first locate the global maximum on a coarse grid, then refine
        # locally. The back-pressure boundary is included (unchoked case).
        lo, hi = self.p_back, P0
        n = 40
        p_grid = [lo + (hi - lo) * k / n for k in range(n + 1)]
        g_grid = [-neg_flux(P) for P in p_grid]
        kbest = max(range(len(p_grid)), key=lambda k: g_grid[k])
        Pth, Gmax = p_grid[kbest], g_grid[kbest]

        a = p_grid[max(kbest - 1, 0)]
        b = p_grid[min(kbest + 1, n)]
        if b > a:
            res = optimize.minimize_scalar(
                neg_flux, bounds=(a, b), method="bounded",
                options={"xatol": max((b - a) * 1e-3, 1.0)},
            )
            if -neg_flux(res.x) >= Gmax:
                Pth, Gmax = res.x, -neg_flux(res.x)
        Pth = float(Pth)
        choked = bool(Pth > lo * 1.001)

        _hk, _rho, Tth, solid = self._iso_props(Pth, s0)
        v_throat = Gmax / _rho if _rho > 0 else 0.0   # G = rho * v at the choke plane
        return {"mdot": Cd * area * Gmax, "G": Gmax, "P_throat": Pth, "T_throat": Tth,
                "rho_throat": _rho, "v_throat": v_throat,
                "solid_frac_throat": solid, "choked": choked, **stag}

    # ------------------------------------------------------- atmospheric state
    def atm_split(self, h0_mass):
        """Isenthalpic flash of the stagnation enthalpy to atmospheric pressure.

        The atmospheric state conserves the stagnation enthalpy ``h0`` (a free jet doing
        no external work). thermopack's ``two_phase_phflash`` is *not* solid-aware, so
        the vapour/solid split is computed by an explicit lever against the pre-computed
        1-atm endpoint enthalpies (DRY_ICE_HANDOVER.md sec. 2/5.4):

            beta_gas   = (h0 - h_solid) / (h_gas - h_solid)
            solid_frac = 1 - clip(beta_gas, 0, 1)

        For a pure component the mass and mole fractions coincide.

        Parameters
        ----------
        h0_mass : float
            Mass-specific stagnation enthalpy [J/kg].

        Returns
        -------
        dict
            ``T`` [K] (frost point when solid forms, else the superheated temperature),
            ``vapour_frac`` [-] and ``solid_frac`` [-] (mass fractions).
        """
        beta_gas = (h0_mass - self.h_solid_atm) / (self.h_gas_atm - self.h_solid_atm)
        if beta_gas >= 1.0:
            # Superheated: no dry ice - a plain (solid-free) phflash gives the temperature.
            fr = self.eos.two_phase_phflash(self.p_atm, self.z, h0_mass * self.M)
            return {"T": fr.T, "vapour_frac": 1.0, "solid_frac": 0.0}
        beta_gas = max(beta_gas, 0.0)
        return {"T": self.T_frost, "vapour_frac": beta_gas, "solid_frac": 1.0 - beta_gas}

    def atm_split_isentropic(self, s0_molar):
        """Isentropic flash to atmospheric pressure (available-work / blast-energy bound).

        Uses the solid-aware psflash directly (it *is* solid-aware for entropy), so the
        vapour/solid split comes straight from the flash result.
        """
        fr = self.eos.two_phase_psflash(self.p_atm, self.z, s0_molar)
        if fr.phase == PHASE_VAP_SOLID:
            return {"T": fr.T, "vapour_frac": fr.betaV, "solid_frac": fr.betaL}
        return {"T": fr.T, "vapour_frac": 1.0, "solid_frac": 0.0}

    # ------------------------------------------------------------- convenience
    def release_state(self, P0, phase, Cd, area):
        """Return both the HEM rate dict and the (isenthalpic) atmospheric split."""
        rate = self.hem_rate(P0, phase, Cd, area)
        atm = self.atm_split(rate["h0"])
        return rate, atm

    def gas_leak_rate(self, T, P, Cd, area):
        """HEM rate for a vapour leak from an explicit vessel state (T, P).

        Used in the solid-in-vessel regime (below the triple point), where the leaking
        gas sits on the sublimation line and ``stagnation()`` (which needs a bubble
        point) does not apply. Returns the usual hem_rate dict.
        """
        h0 = _scal(self.eos.enthalpy(T, P, self.z, self.VAP)) / self.M
        s0 = _scal(self.eos.entropy(T, P, self.z, self.VAP))  # molar
        v0 = _scal(self.eos.specific_volume(T, P, self.z, self.VAP))
        return self.hem_rate_from_stagnation(h0, s0, self.M / v0, T, P, Cd, area)

    def dense_leak_rate(self, T, P, Cd, area, phase="liquid"):
        """HEM rate for a single-phase (subcooled/dense) discharge at the actual vessel
        state (T, P) - not a saturated bubble/dew point. Feeds the outlet while the vessel is
        single-phase (before it flashes); the draw is phase-agnostic. Bypasses stagnation()'s
        P >= P_crit guard. ``phase`` selects the thermopack phase root (liquid/gas)."""
        ph = self.LIQ if phase == "liquid" else self.VAP
        h0 = _scal(self.eos.enthalpy(T, P, self.z, ph)) / self.M
        s0 = _scal(self.eos.entropy(T, P, self.z, ph))  # molar
        v0 = _scal(self.eos.specific_volume(T, P, self.z, ph))
        return self.hem_rate_from_stagnation(h0, s0, self.M / v0, T, P, Cd, area)

    # =====================================================================
    # Solid-in-vessel regime (below the triple point) - opt-in fallback
    # =====================================================================
    # Once the tank itself reaches the triple point, Gibbs' phase rule pins the
    # state: with three phases (solid+liquid+gas) the invariant point fixes T and
    # P, and the leak/heat only shift the phase amounts (regime B); with two
    # phases (solid+gas) the state rides the sublimation line (regime C). Both are
    # solved from the mass / volume / internal-energy balances against the
    # pure-phase properties - no flash iteration through the degenerate triple
    # point. All properties are in thermopack's own basis (no CoolProp mixing).

    def _g_fluid(self, T, P, ph):
        """Mass-specific Gibbs energy of a fluid phase [J/kg]."""
        h = _scal(self.eos.enthalpy(T, P, self.z, ph)) / self.M
        s = _scal(self.eos.entropy(T, P, self.z, ph)) / self.M
        return h - T * s

    def _g_solid(self, T, P):
        """Mass-specific Gibbs energy of solid CO2 [J/kg]."""
        h = _scal(self.eos.solid_enthalpy(T, P, self.z)) / self.M
        s = _scal(self.eos.solid_entropy(T, P, self.z)) / self.M
        return h - T * s

    def _init_triple_point(self):
        """Locate the tcPR self-consistent triple point and the three pure-phase
        (v, u, h) vertices used by the invariant lever.

        The triple point is where g_solid = g_liquid along the fluid saturation
        line (on which g_liquid = g_vapour already, for a pure component).
        """
        def gap(T):
            P = _scal(self.eos.bubble_pressure(T, self.z))
            return self._g_solid(T, P) - self._g_fluid(T, P, self.LIQ)

        self.T_TRIPLE_EOS = optimize.brentq(gap, 208.0, 220.0)
        self.P_TRIPLE_EOS = _scal(self.eos.bubble_pressure(self.T_TRIPLE_EOS, self.z))
        T, P = self.T_TRIPLE_EOS, self.P_TRIPLE_EOS
        # pure-phase mass-specific volume, enthalpy, internal energy at the triple point
        self.v_s = _scal(self.eos.solid_volume(T, P, self.z)) / self.M
        self.h_s = _scal(self.eos.solid_enthalpy(T, P, self.z)) / self.M
        self.v_l = _scal(self.eos.specific_volume(T, P, self.z, self.LIQ)) / self.M
        self.h_l = _scal(self.eos.enthalpy(T, P, self.z, self.LIQ)) / self.M
        self.v_g = _scal(self.eos.specific_volume(T, P, self.z, self.VAP)) / self.M
        self.h_g = _scal(self.eos.enthalpy(T, P, self.z, self.VAP)) / self.M
        self.u_s = self.h_s - P * self.v_s
        self.u_l = self.h_l - P * self.v_l
        self.u_g = self.h_g - P * self.v_g
        # Sublimation latent heat and solid heat capacity (for the two-zone descent)
        self.L_sub = self.h_g - self.h_s
        h1 = _scal(self.eos.solid_enthalpy(T - 10.0, P, self.z)) / self.M
        self.cp_solid = (self.h_s - h1) / 10.0
        # Coldest physical vessel state on the sublimation line: the leak stops once the
        # vessel reaches the back pressure, so it cannot cool below the sublimation
        # temperature at p_back.
        self.T_subl_floor = optimize.brentq(
            lambda T: self._sublimation_pressure(T) - self.p_back,
            185.0, self.T_TRIPLE_EOS - 1e-4,
        )

    def triple_point_U(self, m_liquid, m_gas, m_solid=0.0):
        """Total internal energy [J] in thermopack basis for a phase split *at the
        triple point*. Used to re-base the vessel energy at the CoolProp->thermopack
        hand-off (masses are basis-independent; energy is not)."""
        return m_solid * self.u_s + m_liquid * self.u_l + m_gas * self.u_g

    def triple_LG_from_MV(self, M, V):
        """Liquid+vapour split at the triple point consistent with total mass ``M`` [kg]
        and vessel volume ``V`` [m3] (no solid yet). Returns (m_l, m_g, U).

        This is the physically-consistent way to place the vessel *on* the triple point at
        the CoolProp->thermopack hand-off (and to clamp back to it if it warms up): the
        volume constraint fixes the liquid/vapour split, and the internal energy follows.
        """
        m_g = (V - M * self.v_l) / (self.v_g - self.v_l)
        m_g = min(max(m_g, 0.0), M)
        m_l = M - m_g
        return m_l, m_g, m_l * self.u_l + m_g * self.u_g

    def triple_lever(self, M, U, V):
        """Invariant three-phase lever at the triple point (regime B).

        Solves the linear system (volume / internal-energy / mass) for the three
        phase masses at fixed T, P:

            [v_s v_l v_g] [m_s]   [V]
            [u_s u_l u_g] [m_l] = [U]
            [ 1   1   1 ] [m_g]   [M]

        Returns m_s, m_l, m_g [kg] (may be negative if the state is outside the
        three-phase triangle), plus the invariant T, P.
        """
        A = np.array([[self.v_s, self.v_l, self.v_g],
                      [self.u_s, self.u_l, self.u_g],
                      [1.0, 1.0, 1.0]])
        m = np.linalg.solve(A, np.array([V, U, M]))
        return {"m_s": m[0], "m_l": m[1], "m_g": m[2],
                "T": self.T_TRIPLE_EOS, "P": self.P_TRIPLE_EOS}

    def _sublimation_pressure(self, T):
        """Solid+gas equilibrium (sublimation) pressure at temperature T [Pa]."""
        return optimize.brentq(
            lambda P: self._g_fluid(T, P, self.VAP) - self._g_solid(T, P),
            1.0, self.P_TRIPLE_EOS * 1.0001,
        )

    def _sublimation_props(self, T):
        """(P, v_g, u_g, v_s, u_s) on the sublimation line at temperature T (mass basis)."""
        P = self._sublimation_pressure(T)
        vg = _scal(self.eos.specific_volume(T, P, self.z, self.VAP)) / self.M
        hg = _scal(self.eos.enthalpy(T, P, self.z, self.VAP)) / self.M
        vs = _scal(self.eos.solid_volume(T, P, self.z)) / self.M
        hs = _scal(self.eos.solid_enthalpy(T, P, self.z)) / self.M
        return P, vg, hg - P * vg, vs, hs - P * vs

    def sublimation_state(self, M, U, V, T_floor=None):
        """Solid+gas state on the sublimation line below the triple point (regime C).

        With liquid gone the system has one degree of freedom, so T (hence P and the
        pure-phase properties) is found by matching the internal energy; the solid/gas
        split follows from the mass and volume balances. T is clamped to the physical
        window [sublimation temperature at p_back, triple point].
        """
        lo = T_floor if T_floor is not None else self.T_subl_floor
        hi = self.T_TRIPLE_EOS - 1e-4

        def split(T):
            P, vg, ug, vs, us = self._sublimation_props(T)
            m_g = (V - M * vs) / (vg - vs)
            m_s = M - m_g
            return m_s, m_g, us, ug, P

        def energy_residual(T):
            m_s, m_g, us, ug, _P = split(T)
            return m_s * us + m_g * ug - U

        f_lo, f_hi = energy_residual(lo), energy_residual(hi)
        if f_lo * f_hi > 0:
            # U outside the bracketable window: clamp to the nearer physical bound
            T = lo if abs(f_lo) < abs(f_hi) else hi
        else:
            T = optimize.brentq(energy_residual, lo, hi)
        m_s, m_g, _us, _ug, P = split(T)
        return {"m_s": m_s, "m_g": m_g, "m_l": 0.0, "T": T, "P": P}

    def vessel_state_below_triple(self, M, U, V, tol=1e-9):
        """Dispatch a below-/at-triple-point vessel state (M [kg], U [J], V [m3]).

        Returns a dict with ``regime`` in {"above", "triple", "sublimation"} and the
        phase masses (m_s, m_l, m_g), temperature and pressure. ``"above"`` signals the
        state has warmed back onto the liquid+vapour saturation line above the triple
        point (hand control back to the CoolProp model).
        """
        tl = self.triple_lever(M, U, V)
        if tl["m_s"] < -tol:
            # warmer than the triple point: liquid+vapour above it
            return {"regime": "above", **tl}
        if tl["m_l"] < -tol:
            # colder than the triple point, liquid exhausted: solid+gas
            st = self.sublimation_state(M, U, V)
            st["regime"] = "sublimation"
            return st
        # genuine three-phase point (clamp tiny negatives from round-off)
        tl["m_s"] = max(tl["m_s"], 0.0)
        tl["m_l"] = max(tl["m_l"], 0.0)
        tl["regime"] = "triple"
        return tl

    # ------------------------------------------------ two-zone plateau (below triple)
    def two_zone_plateau_step(self, m_g, U_g, M_ls, U_ls, Q_wg, Q_gl, dt, Cd, area, V, Q_wl=0.0):
        """One timestep of the two-zone triple-point plateau.

        A warm (superheated) gas zone and an adiabatic liquid/solid zone, coupled so the
        gas exactly fills ``V - V_ls`` at the triple-point pressure. ``Q_wg`` is the wall
        heat into the gas [W] and ``Q_gl`` the (usually small) gas->liquid/solid interphase
        heat [W]; both are supplied by the caller so no wall model lives here.

        ``Q_wl`` [W] is the wall->boiling-liquid heat (Cooper/Rohsenow) while liquid is present:
        it enters the liquid/solid zone directly (it comes from the WALL, so - unlike ``Q_gl`` -
        it is NOT drawn out of the gas). It reduces the freezing of the liquid.

        Boundary work: the pressure is fixed at the triple point, so each zone's energy
        balance including -P dV_i is an enthalpy balance, dH_i = dt*(heat) + h*dm. The
        liquid/solid split follows from the condensate enthalpy (lever on h_l, h_s) and the
        boil-off ``mvap`` from the volume constraint; ``mvap`` may be negative (vapour
        condensing onto the condensate), as at the hand-off from slightly above the triple
        point.

        Keeping the *gas* interphase heat ``Q_gl`` out of the liquid/solid zone is what lets
        the liquid freeze rather than the warm gas melting it back - the physical lever the
        CARDICE data shows (35 C gas superheat over a triple-point-pinned liquid/solid).

        Returns the updated (m_g, U_g, M_ls, U_ls) plus the resolved m_l, m_s, T_g [K],
        mdot [kg/s] and the vaporisation rate.
        """
        area_eff = area
        # liquid/solid split (mass + energy at the triple point)
        m_s = min(max((M_ls * self.u_l - U_ls) / (self.u_l - self.u_s), 0.0), M_ls)
        m_l = M_ls - m_s
        # gas temperature from its own energy, then leak from the warm gas state
        T_g = self.gas_T_from_u(U_g / m_g)
        mdot = Cd * area_eff * self.gas_G_at(T_g)
        h_leave = self.gas_h_at(T_g)

        P = self.P_TRIPLE_EOS
        work = getattr(self, "zone_boundary_work", True)
        h_l, h_s = self.u_l + P * self.v_l, self.u_s + P * self.v_s
        V_ls = m_l * self.v_l + m_s * self.v_s
        if work:
            H_g, H_ls = U_g + P * (V - V_ls), U_ls + P * V_ls   # zone enthalpies at P_tp
        else:
            H_g, H_ls = U_g, U_ls                                  # earlier form, no -P dV

        def advance(mvap):
            mg2 = m_g - mdot * dt + mvap * dt
            Hg2 = H_g + dt * (Q_wg - Q_gl - mdot * h_leave + mvap * self.h_g)
            Mls2 = M_ls - mvap * dt
            Hls2 = H_ls - dt * mvap * self.h_g + dt * (Q_gl + Q_wl)
            if work:
                ms2 = min(max((Mls2 * h_l - Hls2) / (h_l - h_s), 0.0), Mls2)
                Vls2 = (Mls2 - ms2) * self.v_l + ms2 * self.v_s
                return mg2, Hg2 - P * (V - Vls2), Mls2, Hls2 - P * Vls2, V - Vls2
            ms2 = min(max((Mls2 * self.u_l - Hls2) / (self.u_l - self.u_s), 0.0), Mls2)
            Vls2 = (Mls2 - ms2) * self.v_l + ms2 * self.v_s
            return mg2, Hg2, Mls2, Hls2, V - Vls2

        def resid(mvap):
            mg2, Ug2, _M, _U, Vg2 = advance(mvap)
            if mg2 <= 0.0:
                return 1e12
            return mg2 - self.gas_rho_at(self.gas_T_from_u(Ug2 / mg2)) * Vg2

        # boil-off bracket: from condensing half the vapour in one step to six times the leak,
        # but never more than the condensate present
        lo, hi = -0.5 * m_g / dt, min(mdot * 6.0 + 1e-4, max(M_ls, 0.0) / dt)
        if resid(lo) * resid(hi) < 0:
            mvap = optimize.brentq(resid, lo, hi)
        else:
            mvap = min(mdot, hi)
            self.plateau_bracket_fallbacks = getattr(self, "plateau_bracket_fallbacks", 0) + 1
        m_g, U_g, M_ls, U_ls, _Vg = advance(mvap)
        return {"m_g": m_g, "U_g": U_g, "M_ls": M_ls, "U_ls": U_ls,
                "m_l": m_l, "m_s": m_s, "T_g": T_g, "mdot": mdot, "mvap": mvap,
                "P": self.P_TRIPLE_EOS}


# --------------------------------------------------------------------------- self-test
if __name__ == "__main__":
    # Reproduce the DRY_ICE_HANDOVER.md table (live-tcPR column) as a sanity check.
    model = CO2ReleaseModel()
    print(f"M = {model.M:.5f} kg/mol   frost point = {model.T_frost:.3f} K")
    print(f"{'release':>22} | {'P0[bar]':>8} | {'isenth':>7} | {'isentr':>7}")
    for label, TC, ph in (
        ("sat-liquid +17C", 17.0, "liquid"),
        ("sat-liquid -30C", -30.0, "liquid"),
        ("sat-vapour +17C", 17.0, "gas"),
        ("sat-vapour -30C", -30.0, "gas"),
    ):
        T = 273.15 + TC
        P0 = _scal(model.eos.bubble_pressure(T, model.z))
        h0, s0, _rho0, _T0 = model.stagnation(P0, ph)
        se = model.atm_split(h0)["solid_frac"]
        ss = model.atm_split_isentropic(s0)["solid_frac"]
        print(f"{label:>22} | {P0/1e5:8.2f} | {se:7.3f} | {ss:7.3f}")

    rate, atm = model.release_state(P0=53.39e5, phase="liquid", Cd=0.62, area=math.pi * 0.05 ** 2 / 4)
    print(f"\nHEM sat-liquid +17C, 50 mm hole: mdot = {rate['mdot']:.2f} kg/s, "
          f"throat {rate['P_throat']/1e5:.2f} bar / {rate['T_throat']:.1f} K, "
          f"solid_frac_throat = {rate['solid_frac_throat']:.3f}, choked = {rate['choked']}")
    print(f"atmospheric: T = {atm['T']:.1f} K, vapour = {atm['vapour_frac']:.3f}, "
          f"dry ice = {atm['solid_frac']:.3f}")
