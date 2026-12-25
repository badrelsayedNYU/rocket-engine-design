"""Gas-generator cycle: pump power, turbine flow and the engine-level Isp.

A small fuel-rich gas generator (GG) burns propellant tapped from the pump
outlets, drives one turbine on a shaft with both pumps, and its exhaust is
dumped through its own small nozzle. The main chamber is unchanged; the engine
burns the extra GG flow at low Isp, so engine Isp is below chamber Isp.

Steady power balance only: no start transient, no line dynamics, no cavitation
check. Pumps are incompressible (optimistic for liquid hydrogen). The GG gas
comes from CEA equilibrium, which is known to be unreliable for very fuel-rich
hydrocarbons (real generators soot and react incompletely), so GG temperature
and O/F for LOX/RP-1 and LOX/CH4 are estimates. Efficiencies, turbine inlet
temperature and pressure ratio are labelled assumptions (constants.py).
References: Sutton & Biblarz Ch. 10; Huzel & Huang Ch. 6.
"""
from dataclasses import dataclass
from math import isfinite, pi, sqrt
import warnings

from scipy.optimize import brentq

from .constants import (COOLANT_INLET_T_K, COOLPROP_FLUID, EXHAUST_DUCT_MACH, G0_M_S2,
                        GG_EXHAUST_AREA_RATIO, GG_OF_BOUNDS, LINE_LOSS_FRACTION, LOX_INLET_T_K,
                        PUMP_EFFICIENCY, PUMP_HEAD_COEFFICIENT, PUMP_INLET_PRESSURE_PA,
                        R_U_J_KMOL_K, RP1_DENSITY_KG_M3, SHAFT_SPEED_RPM, TURBINE_EFFICIENCY,
                        TURBINE_INLET_T_K, TURBINE_PRESSURE_RATIO)
from .hardware import _props
from .nozzle import thrust_coefficient
from .thermo import chamber_props, ideal_c_star


@dataclass(frozen=True)
class CycleInputs:
    """Gas-generator cycle choices, SI; all defaults are assumptions."""
    pump_inlet_p_Pa: float = PUMP_INLET_PRESSURE_PA
    pump_efficiency: float = PUMP_EFFICIENCY
    turbine_efficiency: float = TURBINE_EFFICIENCY
    turbine_inlet_T_K: float = TURBINE_INLET_T_K
    turbine_pressure_ratio: float = TURBINE_PRESSURE_RATIO
    line_loss_fraction: float = LINE_LOSS_FRACTION
    shaft_speed_rpm: float = SHAFT_SPEED_RPM
    head_coefficient: float = PUMP_HEAD_COEFFICIENT
    exhaust_area_ratio: float = GG_EXHAUST_AREA_RATIO


@dataclass(frozen=True)
class Pump:
    """One pump on the common shaft, SI."""
    fluid: str
    mdot_kg_s: float
    density_kg_m3: float
    p_in_Pa: float
    p_out_Pa: float
    power_W: float
    tip_speed_m_s: float
    impeller_d_m: float


@dataclass(frozen=True)
class GasGeneratorCycle:
    """Balanced cycle and engine-level performance, SI."""
    inputs: CycleInputs
    ox_pump: Pump
    fuel_pump: Pump
    gg_OF: float
    gg_p_Pa: float
    gg_mdot_kg_s: float
    gg_M_kg_kmol: float
    gg_gamma: float
    turbine_specific_work_J_kg: float
    turbine_power_W: float
    turbine_exit_T_K: float
    turbine_exit_p_Pa: float
    exhaust_duct_d_m: float
    exhaust_Isp_vac_s: float
    exhaust_Isp_amb_s: float
    chamber_Isp_vac_s: float
    chamber_Isp_amb_s: float
    engine_Isp_vac_s: float
    engine_Isp_amb_s: float
    engine_thrust_vac_N: float
    engine_thrust_amb_N: float
    engine_mdot_kg_s: float

    @property
    def gg_flow_fraction(self):
        """GG flow as a fraction of all propellant leaving the tanks."""
        return self.gg_mdot_kg_s / self.engine_mdot_kg_s


def pump_power(mdot_kg_s, dp_Pa, density_kg_m3, efficiency):
    """P = ṁ·Δp/(ρ·η): shaft power of a pump on an incompressible liquid."""
    return mdot_kg_s * dp_Pa / (density_kg_m3 * efficiency)


def turbine_specific_work(T_in_K, pressure_ratio, gamma, M_kg_kmol, efficiency):
    """w = η·c_p·T_in·(1 - PR^(-(γ-1)/γ)), c_p = γ/(γ-1)·R_u/M.

    Perfect gas with constant properties expanding from T_in over the
    total-to-static pressure ratio PR = p_in/p_out > 1.
    """
    cp = gamma / (gamma - 1) * R_U_J_KMOL_K / M_kg_kmol
    return efficiency * cp * T_in_K * (1 - pressure_ratio ** (-(gamma - 1) / gamma))


def _gg_gas(propellants, p_Pa, of):
    """Frozen chamber state of the fuel-rich gas. The small area ratio only keeps
    CEA's unused expansion away from condensing exhaust; the chamber state does
    not depend on it."""
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return chamber_props(propellants, p_Pa, of, 2.0, frozen=True)


def gg_mixture_ratio(propellants, p_Pa, T_target_K):
    """Fuel-rich O/F at which CEA's flame temperature equals T_target_K.

    Root of T_c(O/F) - T_target on the fuel-rich range in constants.py, where
    temperature rises with O/F. Raises if the target is outside that range.
    """
    low, high = GG_OF_BOUNDS[propellants]

    def miss(of):
        return _gg_gas(propellants, p_Pa, of).T_c_K - T_target_K

    try:
        outside = miss(low) > 0 or miss(high) < 0
    except RuntimeError as exc:
        raise ValueError(f"CEA did not converge for the {propellants} gas generator at "
                         f"{p_Pa/1e6:g} MPa: {exc}") from exc
    if outside:
        raise ValueError(f"Turbine inlet temperature {T_target_K:g} K is outside the gas "
                         f"generator's range for {propellants} (O/F {low:g}–{high:g})")
    return float(brentq(miss, low, high, xtol=1e-5))


def _pump(fluid, mdot, rho, p_in, p_out, inp):
    """Tip speed from the head coefficient, u = sqrt(Δp/(ρ·ψ)); D = 2u/ω."""
    tip = sqrt((p_out - p_in) / (rho * inp.head_coefficient))
    return Pump(fluid, mdot, rho, p_in, p_out,
                pump_power(mdot, p_out - p_in, rho, inp.pump_efficiency), tip,
                2 * tip / (inp.shaft_speed_rpm * 2 * pi / 60))


def size_cycle(design, hardware, inputs=None):
    """Balance a gas-generator cycle around a sized engine; return GasGeneratorCycle.

    Pump outlets: fuel at the coolant inlet pressure, oxygen at the injector
    manifold pressure, each plus line_loss_fraction·p_c. The GG runs at p_c
    with O/F from gg_mixture_ratio. Its flow ṁ_gg follows from
        ṁ_gg·w_turbine = P_ox + P_fuel,
    where both pumps also pump the GG's own share, which makes the balance
    linear in ṁ_gg. The turbine exhaust expands through a nozzle of the given
    area ratio as a perfect gas. Engine Isp = total thrust / (g0·total flow).
    """
    inp = CycleInputs() if inputs is None else inputs
    for name, value in vars(inp).items():
        if isinstance(value, bool) or not isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")
    if not (inp.pump_efficiency <= 1 and inp.turbine_efficiency <= 1):
        raise ValueError("Efficiencies must not exceed 1")
    if inp.turbine_pressure_ratio <= 1 or inp.exhaust_area_ratio <= 1:
        raise ValueError("Turbine pressure ratio and exhaust area ratio must exceed 1")
    req, g = design.requirements, design.geometry
    p_c, loss = req.p_c_Pa, inp.line_loss_fraction * req.p_c_Pa
    p_ox, p_fuel = hardware.injector.manifold_p_Pa + loss, hardware.wall.coolant_p_Pa + loss
    if inp.pump_inlet_p_Pa >= min(p_ox, p_fuel):
        raise ValueError("Pump inlet pressure must be below the pump outlet pressures")
    rho_ox = _props("D", "Oxygen", T=LOX_INLET_T_K, P=inp.pump_inlet_p_Pa)
    fuel = COOLPROP_FLUID.get(req.propellants)
    rho_fuel = (RP1_DENSITY_KG_M3 if fuel is None else
                _props("D", fuel, T=COOLANT_INLET_T_K[req.propellants], P=inp.pump_inlet_p_Pa))

    of = gg_mixture_ratio(req.propellants, p_c, inp.turbine_inlet_T_K)
    gas = _gg_gas(req.propellants, p_c, of)
    work = turbine_specific_work(inp.turbine_inlet_T_K, inp.turbine_pressure_ratio, gas.gamma,
                                 gas.M_kg_kmol, inp.turbine_efficiency)
    # Pump work per kg of each liquid, and per kg of GG mixture.
    e_ox = (p_ox - inp.pump_inlet_p_Pa) / (rho_ox * inp.pump_efficiency)
    e_fuel = (p_fuel - inp.pump_inlet_p_Pa) / (rho_fuel * inp.pump_efficiency)
    e_gg = (of * e_ox + e_fuel) / (1 + of)
    if work <= e_gg:
        raise ValueError("The turbine cannot even pump the gas generator's own propellant; "
                         "raise the turbine inlet temperature, pressure ratio or efficiency")
    mdot_gg = (g.mdot_ox_kg_s * e_ox + g.mdot_fuel_kg_s * e_fuel) / (work - e_gg)
    ox_pump = _pump("oxygen", g.mdot_ox_kg_s + mdot_gg * of / (1 + of), rho_ox,
                    inp.pump_inlet_p_Pa, p_ox, inp)
    fuel_pump = _pump("fuel", g.mdot_fuel_kg_s + mdot_gg / (1 + of), rho_fuel,
                      inp.pump_inlet_p_Pa, p_fuel, inp)

    cp = gas.gamma / (gas.gamma - 1) * R_U_J_KMOL_K / gas.M_kg_kmol
    T_exit, p_exit = inp.turbine_inlet_T_K - work / cp, p_c / inp.turbine_pressure_ratio
    c_star = ideal_c_star(T_exit, gas.M_kg_kmol, gas.gamma)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")   # a separated dump nozzle is still reported
        cf_vac = thrust_coefficient(gas.gamma, inp.exhaust_area_ratio, p_exit, 0.0)
        cf_amb = max(0.0, thrust_coefficient(gas.gamma, inp.exhaust_area_ratio, p_exit, req.p_amb_Pa))
    # Duct: continuity at the turbine exit state and a chosen Mach number.
    rho_exit = p_exit * gas.M_kg_kmol / (R_U_J_KMOL_K * T_exit)
    sound = sqrt(gas.gamma * R_U_J_KMOL_K / gas.M_kg_kmol * T_exit)
    duct = sqrt(4 * mdot_gg / (pi * rho_exit * EXHAUST_DUCT_MACH * sound))
    total = g.mdot_kg_s + mdot_gg
    thrust_vac = design.thrust_vac_N + mdot_gg * c_star * cf_vac
    thrust_amb = design.thrust_amb_N + mdot_gg * c_star * cf_amb
    return GasGeneratorCycle(
        inp, ox_pump, fuel_pump, of, p_c, mdot_gg, gas.M_kg_kmol, gas.gamma, work, mdot_gg * work,
        T_exit, p_exit, duct, c_star * cf_vac / G0_M_S2, c_star * cf_amb / G0_M_S2,
        design.delivered.Isp_vac_s, design.delivered.Isp_amb_s,
        thrust_vac / (G0_M_S2 * total), thrust_amb / (G0_M_S2 * total), thrust_vac, thrust_amb, total)
