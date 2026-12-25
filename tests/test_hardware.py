"""Hardware build: wall, channels, jacket, injector, feed and the 3D scene."""
import json
from math import pi, sqrt
import re

import numpy as np
import pytest

from engine_design.constants import (COOLANT_INLET_T_K, JACKET_YIELD_PA, LOX_INLET_T_K,
                                     RP1_DENSITY_KG_M3)
from engine_design.hardware import (HardwareInputs, hoop_thickness, hot_wall_thickness,
                                    liner_yield_Pa, orifice_area, pipe_diameter, ring_layout,
                                    size_hardware)


def test_hot_wall_is_a_built_in_beam():
    # 1 mm span, 8 MPa across it, 100 MPa allowable: t = 1e-3*sqrt(8/200) = 0.2 mm.
    t = float(hot_wall_thickness(1e-3, 8e6, 100e6))
    assert t == pytest.approx(0.2e-3, rel=1e-12)
    # Rebuild the stress from beam theory: M = p*w^2/12 per unit length, Z = t^2/6.
    assert (8e6 * 1e-3 ** 2 / 12) / (t ** 2 / 6) == pytest.approx(100e6, rel=1e-12)
    # Gas pressure above coolant pressure needs no wall for this load case.
    assert float(hot_wall_thickness(1e-3, -1e6, 100e6)) == 0.0


def test_hoop_orifice_and_pipe_hand_values():
    # 15 MPa in a 100 mm radius shell at 500 MPa: t = 3 mm.
    assert float(hoop_thickness(15e6, 0.1, 500e6)) == pytest.approx(3e-3)
    # 2 kg/s of 1000 kg/m3 liquid, Cd 0.8, 2 MPa: A = 2/(0.8*sqrt(4e9)).
    area = orifice_area(2.0, 0.8, 1000.0, 2e6)
    assert area == pytest.approx(2 / (0.8 * sqrt(4e9)), rel=1e-12)
    # Continuity: 10 kg/s at 1000 kg/m3 and 10 m/s needs 1e-3 m2.
    assert pi * pipe_diameter(10.0, 1000.0, 10.0) ** 2 / 4 == pytest.approx(1e-3, rel=1e-12)
    with pytest.raises(ValueError):
        orifice_area(1.0, 0.7, 1000.0, 0.0)


def test_liner_yield_is_never_extrapolated():
    assert liner_yield_Pa(293.15) == pytest.approx(226e6)
    assert liner_yield_Pa(811.15) == pytest.approx(108e6)
    assert liner_yield_Pa((293.15 + 811.15) / 2) == pytest.approx(167e6)
    for T in (250.0, 900.0):
        with pytest.raises(ValueError, match="allowable"):
            liner_yield_Pa(T)


@pytest.mark.parametrize("n", [1, 2, 7, 60, 159, 400])
def test_ring_layout_count_and_radius(n):
    points = np.array(ring_layout(n, 0.08))
    assert len(points) == n
    assert np.hypot(points[:, 0], points[:, 1]).max() == pytest.approx(0.08)
    assert len({(round(y, 9), round(z, 9)) for y, z in points}) == n


def test_lox_inlet_temperature_matches_the_cea_card():
    pytest.importorskip("rocketcea")
    from rocketcea.cea_obj import oxCards
    assert float(re.search(r"t\(k\)=([\d.]+)", " ".join(oxCards["LOX"])).group(1)) == LOX_INLET_T_K


@pytest.fixture(scope="module")
def built():
    pytest.importorskip("rocketcea")
    from engine_design import EngineRequirements, design_engine
    design = design_engine(EngineRequirements(propellants="LOX/CH4", thrust_N=100e3, p_c_Pa=10e6))
    return design, size_hardware(design)


@pytest.mark.cea
def test_wall_stack_is_consistent(built):
    design, hw = built
    w, inp, t = hw.wall, hw.inputs, hw.wall.throat_index
    # Channels and lands fill the circumference at the channel floor, everywhere.
    assert np.allclose(w.n_channels * (w.channel_width_m + w.land_width_m), 2 * pi * w.r_channel_m)
    # The throat sets the count: its pitch is the chosen one, within one channel.
    pitch = inp.throat_channel_width_m + inp.throat_land_width_m
    assert pitch <= w.channel_width_m[t] + w.land_width_m[t] < pitch * (1 + 1 / w.n_channels)
    # Hot wall: the minimum gauge or the bending formula, whichever is thicker.
    bending = hot_wall_thickness(w.channel_width_m, w.coolant_p_Pa - w.p_gas_Pa, w.liner_allowable_Pa)
    assert np.allclose(w.hot_wall_m, np.maximum(inp.min_hot_wall_m, bending))
    assert w.liner_allowable_Pa == pytest.approx(liner_yield_Pa(800.0) / 1.5)
    # Wider channels at the exit need a thicker wall than the throat.
    assert w.hot_wall_m[-1] > w.hot_wall_m[t] == inp.min_hot_wall_m
    # Jacket: hoop stress at coolant pressure on its own inner radius.
    hoop = w.coolant_p_Pa * w.r_jacket_m / (JACKET_YIELD_PA / 1.5)
    assert np.allclose(w.jacket_m, np.maximum(inp.min_jacket_m, hoop))
    # Gas pressure falls from about p_c at the injector to the exit pressure.
    assert w.p_gas_Pa[0] == pytest.approx(10e6, rel=0.03) and w.p_gas_Pa[-1] < 0.05 * 10e6
    # 1D conduction: dT = q*t/k, largest near the throat.
    assert np.allclose(w.wall_dT_K, design.cooling.profile.q_W_m2 * w.hot_wall_m / 312.5)
    assert abs(w.x_m[int(np.argmax(w.wall_dT_K))]) < 0.02


@pytest.mark.cea
def test_injector_and_feed_conserve_mass(built):
    design, hw = built
    g, inj, feed = design.geometry, hw.injector, hw.feed
    assert inj.dp_Pa == pytest.approx(2e6) and inj.manifold_p_Pa == pytest.approx(12e6)
    a_ox = inj.n_elements * pi * inj.lox_orifice_d_m ** 2 / 4
    a_fuel = inj.n_elements * pi * (inj.fuel_annulus_od_m ** 2 - inj.fuel_annulus_id_m ** 2) / 4
    for mdot, rho, area, v in ((g.mdot_ox_kg_s, inj.lox_density_kg_m3, a_ox, inj.lox_velocity_m_s),
                               (g.mdot_fuel_kg_s, inj.fuel_density_kg_m3, a_fuel, inj.fuel_velocity_m_s)):
        assert rho * v * area == pytest.approx(mdot, rel=1e-9)
        assert v == pytest.approx(0.7 * sqrt(2 * inj.dp_Pa / rho), rel=1e-9)
    # Orifices are no larger than the requested diameter, and all elements fit.
    assert inj.lox_orifice_d_m <= hw.inputs.lox_orifice_diameter_m
    assert len(inj.element_yz_m) == inj.n_elements and not hw.notes
    # The fuel reaches the injector warmer than it entered the jacket, below the cap.
    assert COOLANT_INLET_T_K["LOX/CH4"] < inj.fuel_T_K < design.cooling.coolant.T_out_K
    for d, mdot, rho in ((feed.lox_inlet_d_m, g.mdot_ox_kg_s, inj.lox_density_kg_m3),
                         (feed.fuel_inlet_d_m, g.mdot_fuel_kg_s, feed.fuel_inlet_density_kg_m3)):
        assert rho * 10.0 * pi * d ** 2 / 4 == pytest.approx(mdot, rel=1e-9)
    assert feed.fuel_manifold_tube_d_m == pytest.approx(feed.fuel_inlet_d_m / sqrt(2))


@pytest.mark.cea
def test_fuel_state_matches_the_energy_balance(built):
    from CoolProp.CoolProp import PropsSI
    design, hw = built
    inj, p = hw.injector, hw.injector.manifold_p_Pa
    rise = (PropsSI("H", "T", inj.fuel_T_K, "P", p, "Methane")
            - PropsSI("H", "T", COOLANT_INLET_T_K["LOX/CH4"], "P", p, "Methane"))
    assert rise * design.geometry.mdot_fuel_kg_s == pytest.approx(design.cooling.heat_load_W, rel=1e-6)


@pytest.mark.cea
def test_hardware_input_checks_and_notes(built):
    design, _ = built
    with pytest.raises(ValueError, match="Coolant inlet pressure"):
        size_hardware(design, HardwareInputs(coolant_pressure_ratio=1.15))
    with pytest.raises(ValueError, match="positive"):
        size_hardware(design, HardwareInputs(safety_factor=0.0))
    narrow = size_hardware(design, HardwareInputs(throat_channel_width_m=0.3e-3))
    assert any("0.51 mm" in note for note in narrow.notes)
    crowded = size_hardware(design, HardwareInputs(lox_post_wall_m=3e-3))
    assert any("do not fit" in note for note in crowded.notes)
    # A supplied allowable replaces the tabulated yield and scales the wall as 1/sqrt.
    strong = size_hardware(design, HardwareInputs(liner_allowable_Pa=4 * 73e6, min_hot_wall_m=1e-5))
    weak = size_hardware(design, HardwareInputs(liner_allowable_Pa=73e6, min_hot_wall_m=1e-5))
    assert weak.wall.hot_wall_m[-1] / strong.wall.hot_wall_m[-1] == pytest.approx(2.0, rel=0.01)


@pytest.mark.cea
def test_rp1_and_hot_wall_cases():
    pytest.importorskip("rocketcea")
    from engine_design import EngineRequirements, design_engine
    rp1 = design_engine(EngineRequirements(propellants="LOX/RP-1", thrust_N=100e3))
    inj = size_hardware(rp1).injector
    assert inj.fuel_density_kg_m3 == RP1_DENSITY_KG_M3 and inj.fuel_T_K is None
    hot = design_engine(EngineRequirements(propellants="LOX/CH4", thrust_N=100e3,
                                           wall_temperature_K=1000.0))
    with pytest.raises(ValueError, match="allowable"):
        size_hardware(hot)
    assert size_hardware(hot, HardwareInputs(liner_allowable_Pa=50e6)).wall.liner_allowable_Pa == 50e6


@pytest.mark.cea
def test_scene_and_page(built):
    from engine_design.viewer import ILLUSTRATIVE, SIZED, scene_spec, viewer_html
    design, hw = built
    spec = scene_spec(design, hw)
    json.dumps(spec, allow_nan=False)   # finite and serialisable
    parts = {p["id"]: p for p in spec["parts"]}
    assert len(parts) == len(spec["parts"]) == 11
    assert {p["kind"] for p in parts.values()} == {SIZED, ILLUSTRATIVE}
    # Illustrative parts carry no numbers; sized parts always do.
    assert all(bool(p["dims"]) == (p["kind"] == SIZED) for p in parts.values())
    # The drawn liner is the sized one: gas-side radius at the throat and exit.
    profile = np.array(parts["liner"]["meshes"][0]["profile"])
    assert profile[:, 1].min() == pytest.approx(design.geometry.D_t_m / 2)
    assert profile[:, 0].max() == pytest.approx(design.geometry.L_nozzle_m)
    assert parts["liner"]["meshes"][1]["n"] == hw.wall.n_channels
    assert len(parts["face_plate"]["meshes"][1]["points"]) == hw.injector.n_elements
    page = viewer_html(spec)
    assert page.count("<script>") == 3 and "/*__" not in page
    assert "THREE.WebGLRenderer" in page and '"id": "liner"' in page
    assert "http://" not in page.split("<script>")[3]   # the viewer loads nothing from the network
    # With a cycle, the turbopump parts are added and are not cut open.
    from engine_design.cycle import size_cycle
    full = scene_spec(design, hw, size_cycle(design, hw))["parts"]
    added = [p for p in full if p["id"] not in parts]
    assert [p["id"] for p in added] == ["ox_pump", "turbine", "fuel_pump", "gas_generator", "gg_feed",
                                        "exhaust_duct", "lox_line", "fuel_line"]
    assert len(full) == len({p["id"] for p in full}) == 19
    assert all(p["cut"] is False and bool(p["dims"]) == (p["kind"] == SIZED) for p in added)
