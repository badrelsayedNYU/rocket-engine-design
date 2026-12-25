"""Gas-generator cycle: power balance, turbine work and engine-level Isp."""
from math import pi, sqrt

import pytest

from engine_design.constants import G0_M_S2, R_U_J_KMOL_K
from engine_design.cycle import (CycleInputs, gg_mixture_ratio, pump_power, size_cycle,
                                 turbine_specific_work)


def test_pump_and_turbine_hand_values():
    # 10 kg/s of 1000 kg/m3 liquid raised 10 MPa at 50 % efficiency: 200 kW.
    assert pump_power(10.0, 10e6, 1000.0, 0.5) == pytest.approx(200e3)
    # gamma 1.4, M 28.97 (air-like): cp = 3.5*R; PR = 2^3.5 gives T_out/T_in = 1/2 ideal.
    cp = 3.5 * R_U_J_KMOL_K / 28.97
    assert turbine_specific_work(1000.0, 2 ** 3.5, 1.4, 28.97, 1.0) == pytest.approx(cp * 500.0)
    assert turbine_specific_work(1000.0, 2 ** 3.5, 1.4, 28.97, 0.6) == pytest.approx(0.6 * cp * 500.0)
    assert turbine_specific_work(1000.0, 1.0, 1.4, 28.97, 1.0) == pytest.approx(0.0, abs=1e-9)


@pytest.fixture(scope="module")
def balanced():
    pytest.importorskip("rocketcea")
    from engine_design import EngineRequirements, design_engine
    from engine_design.hardware import size_hardware
    design = design_engine(EngineRequirements(propellants="LOX/CH4", thrust_N=100e3, p_c_Pa=10e6))
    hw = size_hardware(design)
    return design, hw, size_cycle(design, hw)


@pytest.mark.cea
def test_gg_mixture_ratio_hits_the_target(balanced):
    from engine_design.thermo import chamber_props
    _, _, cycle = balanced
    gas = chamber_props("LOX/CH4", 10e6, cycle.gg_OF, 2.0, frozen=True)
    assert gas.T_c_K == pytest.approx(1000.0, abs=0.5)
    assert 0.25 < cycle.gg_OF < 1.0   # fuel-rich; stoichiometric is 4
    with pytest.raises(ValueError, match="outside"):
        gg_mixture_ratio("LOX/CH4", 10e6, 600.0)


@pytest.mark.cea
def test_power_balance_and_flows(balanced):
    design, hw, c = balanced
    g, of = design.geometry, c.gg_OF
    # Turbine power equals the two pump powers.
    assert c.turbine_power_W == pytest.approx(c.ox_pump.power_W + c.fuel_pump.power_W, rel=1e-9)
    assert c.turbine_power_W == pytest.approx(c.gg_mdot_kg_s * c.turbine_specific_work_J_kg)
    # Each pump carries the chamber flow plus its share of the gas generator flow.
    assert c.ox_pump.mdot_kg_s == pytest.approx(g.mdot_ox_kg_s + c.gg_mdot_kg_s * of / (1 + of))
    assert c.fuel_pump.mdot_kg_s == pytest.approx(g.mdot_fuel_kg_s + c.gg_mdot_kg_s / (1 + of))
    assert c.engine_mdot_kg_s == pytest.approx(c.ox_pump.mdot_kg_s + c.fuel_pump.mdot_kg_s)
    # Outlet pressures: manifold or coolant inlet pressure plus 5 % of p_c line loss.
    assert c.ox_pump.p_out_Pa == pytest.approx(hw.injector.manifold_p_Pa + 0.5e6)
    assert c.fuel_pump.p_out_Pa == pytest.approx(hw.wall.coolant_p_Pa + 0.5e6)
    for p in (c.ox_pump, c.fuel_pump):
        assert p.power_W == pytest.approx(pump_power(p.mdot_kg_s, p.p_out_Pa - p.p_in_Pa,
                                                     p.density_kg_m3, 0.65))
        # Head coefficient 0.5 and 30,000 rpm: dp = psi*rho*u^2, D = 2u/omega.
        assert 0.5 * p.density_kg_m3 * p.tip_speed_m_s ** 2 == pytest.approx(p.p_out_Pa - p.p_in_Pa)
        assert p.impeller_d_m == pytest.approx(2 * p.tip_speed_m_s / (30000 * 2 * pi / 60))
    assert 0.01 < c.gg_flow_fraction < 0.06   # a few percent, as for gas-generator engines


@pytest.mark.cea
def test_engine_isp_is_the_flow_weighted_mix(balanced):
    design, _, c = balanced
    g = design.geometry
    mixed = ((g.mdot_kg_s * c.chamber_Isp_vac_s + c.gg_mdot_kg_s * c.exhaust_Isp_vac_s)
             / (g.mdot_kg_s + c.gg_mdot_kg_s))
    assert c.engine_Isp_vac_s == pytest.approx(mixed, rel=1e-9)
    assert c.exhaust_Isp_vac_s < c.engine_Isp_vac_s < c.chamber_Isp_vac_s
    assert c.engine_thrust_vac_N == pytest.approx(c.engine_Isp_vac_s * G0_M_S2 * c.engine_mdot_kg_s)
    assert c.engine_thrust_vac_N > design.thrust_vac_N and c.engine_Isp_amb_s < c.engine_Isp_vac_s
    # Turbine exit state: energy balance and the pressure ratio.
    cp = c.gg_gamma / (c.gg_gamma - 1) * R_U_J_KMOL_K / c.gg_M_kg_kmol
    assert 1000.0 - c.turbine_exit_T_K == pytest.approx(c.turbine_specific_work_J_kg / cp)
    assert c.turbine_exit_p_Pa == pytest.approx(10e6 / 20)
    # Duct: continuity at Mach 0.3.
    rho = c.turbine_exit_p_Pa * c.gg_M_kg_kmol / (R_U_J_KMOL_K * c.turbine_exit_T_K)
    a = sqrt(c.gg_gamma * R_U_J_KMOL_K / c.gg_M_kg_kmol * c.turbine_exit_T_K)
    assert rho * 0.3 * a * pi * c.exhaust_duct_d_m ** 2 / 4 == pytest.approx(c.gg_mdot_kg_s)


@pytest.mark.cea
def test_cycle_trends_and_input_checks(balanced):
    design, hw, base = balanced
    better = size_cycle(design, hw, CycleInputs(turbine_efficiency=0.8))
    assert better.gg_mdot_kg_s < base.gg_mdot_kg_s and better.engine_Isp_vac_s > base.engine_Isp_vac_s
    # A perfect, loss-free cycle still costs Isp, but less.
    assert size_cycle(design, hw, CycleInputs(pump_efficiency=1.0, turbine_efficiency=1.0)
                      ).engine_Isp_vac_s < base.chamber_Isp_vac_s
    with pytest.raises(ValueError, match="positive"):
        size_cycle(design, hw, CycleInputs(pump_efficiency=0.0))
    with pytest.raises(ValueError, match="exceed 1"):
        size_cycle(design, hw, CycleInputs(turbine_pressure_ratio=1.0))
    with pytest.raises(ValueError, match="Pump inlet pressure"):
        size_cycle(design, hw, CycleInputs(pump_inlet_p_Pa=20e6))
    with pytest.raises(ValueError, match="cannot even pump"):
        size_cycle(design, hw, CycleInputs(turbine_efficiency=0.001))


@pytest.mark.cea
@pytest.mark.parametrize("propellants", ["LOX/LH2", "LOX/RP-1"])
def test_cycle_balances_for_the_other_propellants(propellants):
    pytest.importorskip("rocketcea")
    from engine_design import EngineRequirements, design_engine
    from engine_design.hardware import size_hardware
    design = design_engine(EngineRequirements(propellants=propellants, thrust_N=100e3))
    c = size_cycle(design, size_hardware(design))
    assert c.turbine_power_W == pytest.approx(c.ox_pump.power_W + c.fuel_pump.power_W, rel=1e-9)
    assert c.engine_Isp_vac_s < c.chamber_Isp_vac_s
