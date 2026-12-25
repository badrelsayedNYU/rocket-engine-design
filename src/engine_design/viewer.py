"""3D engine view: turn a sized engine into parts and an interactive page.

scene_spec() lays the hardware.py sizes out as parts made of simple shapes
(surfaces of revolution, tubes, plates), in engine coordinates: x along the
axis with the throat at 0 and the exit positive, y and z across it, metres.
viewer_html() wraps that description in a self-contained HTML page drawn with
three.js (vendored in static/, MIT licence). No physics lives here or in the
page. Parts marked "illustrative" are drawn for context and are not sized by
the model; the proportions used for them are plain drawing choices.
"""
import json
from math import cos, pi, sin
from pathlib import Path

import numpy as np

_STATIC = Path(__file__).parent / "static"
SIZED, ILLUSTRATIVE = "sized", "illustrative"
_COPPER, _STEEL, _DARK_STEEL, _PLATE, _SAND = "#b87333", "#9aa3ad", "#6f7b88", "#c5cad1", "#d8cfbd"


def _mm(value_m, digits=1):
    return f"{value_m * 1e3:.{digits}f} mm"


def _part(pid, name, kind, about, dims, meshes, explode, color, **extra):
    return dict(id=pid, name=name, kind=kind, about=about, dims=[list(d) for d in dims],
                meshes=meshes, explode=list(explode), color=color, **extra)


def _lathe(x, r_in, r_out, phi0=0.0, phi=2 * pi):
    """Closed wall section between two radii, swept about the axis."""
    profile = [[float(a), float(b)] for a, b in zip(x, r_in)]
    profile += [[float(a), float(b)] for a, b in zip(x[::-1], r_out[::-1])]
    return dict(type="lathe", profile=profile, phi0=phi0, phi=phi)


def _cyl(a, b, r):
    return dict(type="cyl", a=[float(v) for v in a], b=[float(v) for v in b], r=float(r))


def _valve(pipe_end, direction, pipe_r):
    """Valve body on the end of a pipe plus an actuator stub (illustrative)."""
    end, d = np.asarray(pipe_end, dtype=float), np.asarray(direction, dtype=float)
    mid = end + d * pipe_r * 1.6
    return [_cyl(end, end + d * pipe_r * 3.2, pipe_r * 1.7),
            _cyl(mid, mid + np.array([-pipe_r * 3.4, 0.0, 0.0]), pipe_r * 0.9)]


def _turbopump_parts(cycle, wall, x_top, d_c, d_e, length, x_exit):
    """Turbopump, gas generator and exhaust duct beside the chamber.

    Impeller diameters and the duct bore are sized (cycle.py). Casing
    proportions, the turbine wheel size and the gas generator shape are drawn.
    """
    ox, fuel = cycle.ox_pump, cycle.fuel_pump
    r_ox, r_fuel = 0.62 * ox.impeller_d_m, 0.62 * fuel.impeller_d_m
    d_turb = (ox.impeller_d_m + fuel.impeller_d_m) / 2
    r_turb = 0.6 * d_turb
    h_ox, h_turb, h_fuel = 0.45 * ox.impeller_d_m, 0.3 * d_turb, 0.45 * fuel.impeller_d_m
    gap = 0.12 * d_turb
    x1 = x_top + h_ox                                             # oxygen pump: x_top..x1
    x2, x3 = x1 + gap, x1 + gap + h_turb                          # turbine
    x4, x5 = x3 + gap, x3 + gap + h_fuel                          # fuel pump
    # Shaft line: clear of the widest part of the engine it sits beside.
    beside = wall.r_outer_m[wall.x_m <= x5]
    y = float(beside.max()) + 0.1 * d_c + max(r_ox, r_fuel, r_turb)
    x_mid, duct_r = (x2 + x3) / 2, cycle.exhaust_duct_d_m / 2
    out = (0, 0.7 * d_e, 0)

    def pump(pid, name, liquid, p, xa, xb, radius, inlet_to, shift):
        return _part(
            pid, name, SIZED,
            f"Raises the {liquid} from tank pressure to engine pressure. The impeller diameter "
            "follows from the pressure rise and the chosen shaft speed, as a single stage; the "
            "casing is drawn, not sized.",
            [("Flow", f"{p.mdot_kg_s:.2f} kg/s"),
             ("Pressure in / out", f"{p.p_in_Pa/1e6:.2f} / {p.p_out_Pa/1e6:.1f} MPa"),
             ("Shaft power", f"{p.power_W/1e3:.0f} kW"),
             ("Impeller diameter", _mm(p.impeller_d_m)),
             ("Impeller tip speed", f"{p.tip_speed_m_s:.0f} m/s"),
             ("Shaft speed", f"{cycle.inputs.shaft_speed_rpm:.0f} rpm"),
             ("Liquid density", f"{p.density_kg_m3:.0f} kg/m³")],
            [_cyl([xa, y, 0], [xb, y, 0], radius),
             _cyl([xa if inlet_to < xa else xb, y, 0], [inlet_to, y, 0], 0.3 * p.impeller_d_m)],
            (shift * length, 0.7 * d_e, 0), _DARK_STEEL, cut=False)

    z_run = -(max(r_ox, r_fuel, r_turb) + 2.5 * duct_r)
    return [
        pump("ox_pump", "Oxygen pump", "liquid oxygen", ox, x_top, x1, r_ox, x_top - 0.5 * h_ox, -0.25),
        _part("turbine", "Turbine and shaft", SIZED,
              "Hot gas from the gas generator spins this wheel, which drives both pumps on one "
              "shaft. Power and flow come from the cycle balance; the wheel size is drawn, not sized.",
              [("Power", f"{cycle.turbine_power_W/1e3:.0f} kW"),
               ("Gas flow", f"{cycle.gg_mdot_kg_s:.2f} kg/s"),
               ("Gas temperature in / out", f"{cycle.inputs.turbine_inlet_T_K:.0f} / {cycle.turbine_exit_T_K:.0f} K"),
               ("Pressure in / out", f"{cycle.gg_p_Pa/1e6:.1f} / {cycle.turbine_exit_p_Pa/1e6:.2f} MPa"),
               ("Efficiency used", f"{cycle.inputs.turbine_efficiency:g}")],
              [_cyl([x2, y, 0], [x3, y, 0], r_turb),
               _cyl([x_top + 0.02 * h_ox, y, 0], [x5 - 0.02 * h_fuel, y, 0], 0.08 * d_turb)],
              out, _STEEL, cut=False),
        pump("fuel_pump", "Fuel pump", "fuel", fuel, x4, x5, r_fuel, x5 + 0.5 * h_fuel, 0.25),
        _part("gas_generator", "Gas generator", SIZED,
              "A small fuel-rich burner that makes the gas for the turbine. Its flow, mixture ratio "
              "and temperature come from the cycle balance; its shape is drawn, not sized.",
              [("Flow", f"{cycle.gg_mdot_kg_s:.2f} kg/s"),
               ("Share of all propellant", f"{100*cycle.gg_flow_fraction:.1f} %"),
               ("Mixture ratio O/F", f"{cycle.gg_OF:.2f}"),
               ("Gas temperature", f"{cycle.inputs.turbine_inlet_T_K:.0f} K"),
               ("Pressure", f"{cycle.gg_p_Pa/1e6:.1f} MPa")],
              [_cyl([x_mid, y + 0.9 * r_turb, 0], [x_mid, y + r_turb + 5 * duct_r, 0], 1.1 * duct_r),
               dict(type="sphere", c=[x_mid, y + r_turb + 5 * duct_r, 0.0], r=1.1 * duct_r)],
              (0, 1.15 * d_e, 0), _COPPER, cut=False),
        _part("exhaust_duct", "Turbine exhaust duct", SIZED,
              "Carries the used turbine gas down to its own small nozzle beside the main one. "
              "The bore is sized for the chosen duct Mach number.",
              [("Bore", _mm(cycle.exhaust_duct_d_m)),
               ("Gas flow", f"{cycle.gg_mdot_kg_s:.2f} kg/s"),
               ("Gas temperature", f"{cycle.turbine_exit_T_K:.0f} K"),
               ("Thrust it adds in vacuum", f"{cycle.gg_mdot_kg_s*cycle.exhaust_Isp_vac_s*9.80665/1e3:.2f} kN")],
              [_cyl([x_mid, y, -0.9 * r_turb], [x_mid, y, z_run], duct_r),
               dict(type="sphere", c=[x_mid, y, z_run], r=duct_r),
               _cyl([x_mid, y, z_run], [x_exit, y, z_run], duct_r)],
              (0.05 * length, 0.7 * d_e, -0.5 * d_e), _DARK_STEEL, cut=False),
    ]


def scene_spec(design, hardware, cycle=None):
    """Return the JSON-ready description of every part, its sizes and its place.

    With a GasGeneratorCycle, the turbopump, gas generator and exhaust duct
    are added beside the chamber.
    """
    g, wall, inj, feed = design.geometry, hardware.wall, hardware.injector, hardware.feed
    req, cool = design.requirements, design.cooling
    n, t = len(wall.x_m), wall.throat_index
    keep = np.unique(np.r_[0:n:4, t, n - 1])
    x, r_gas, r_ch, r_jk, r_out = (a[keep] for a in (wall.x_m, wall.r_gas_m, wall.r_channel_m,
                                                    wall.r_jacket_m, wall.r_outer_m))
    length, d_c, d_e = float(x[-1] - x[0]), g.D_c_m, g.D_e_m
    x0, r_head = float(x[0]), float(r_out[0])
    stations = dict(x=x.tolist(), hot_wall=wall.hot_wall_m[keep].tolist(),
                    channel_width=wall.channel_width_m[keep].tolist(),
                    land=wall.land_width_m[keep].tolist(), jacket=wall.jacket_m[keep].tolist(),
                    q=cool.profile.q_W_m2[keep].tolist(), dT=wall.wall_dT_K[keep].tolist(),
                    channel_height=wall.channel_height_m)
    ends = (0, t, n - 1)
    hot = " / ".join(f"{wall.hot_wall_m[i] * 1e3:.2f}" for i in ends) + " mm"
    jacket = " / ".join(f"{wall.jacket_m[i] * 1e3:.2f}" for i in ends) + " mm"
    width = " / ".join(f"{wall.channel_width_m[i] * 1e3:.2f}" for i in ends) + " mm"
    parts = []

    parts.append(_part(
        "liner", "Liner with cooling channels", SIZED,
        "The inner copper-alloy wall that contains the hot gas. Fuel flows through the channels "
        "milled into its outside before it is injected. Click anywhere on it for the wall at that point.",
        [("Material", "GRCop-84 copper alloy"),
         ("Chamber / throat / exit diameter", f"{g.D_c_m*1e3:.1f} / {g.D_t_m*1e3:.1f} / {g.D_e_m*1e3:.1f} mm"),
         ("Length, injector face to exit", _mm(length)),
         ("Hot wall at chamber / throat / exit", hot),
         ("Cooling channels", f"{wall.n_channels}"),
         ("Channel width at chamber / throat / exit", width),
         ("Channel height", _mm(wall.channel_height_m, 2)),
         ("Coolant pressure", f"{wall.coolant_p_Pa/1e6:.1f} MPa"),
         ("Largest temperature drop through the hot wall", f"{wall.wall_dT_K.max():.0f} K"),
         ("Coolant speed at the throat (inlet density)", f"{wall.coolant_velocity_throat_m_s:.0f} m/s"),
         ("Allowable stress used", f"{wall.liner_allowable_Pa/1e6:.0f} MPa")],
        [_lathe(x, r_gas, r_ch),
         dict(type="ribs", n=wall.n_channels,
              stations=[[float(a), float(b), float(c), float(d) / 2] for a, b, c, d in
                        zip(x, r_ch, r_jk, wall.land_width_m[keep])])],
        (0, 0, 0), _COPPER, stations=True))

    for pid, label, phi0, sign in (("jacket_a", "Jacket, half A", -pi / 2, 1),
                                   ("jacket_b", "Jacket, half B", pi / 2, -1)):
        parts.append(_part(
            pid, label, SIZED,
            "The outer shell that closes the cooling channels and carries the coolant pressure. "
            "Drawn as two halves so it can come off the liner.",
            [("Material", "Inconel 718"),
             ("Thickness at chamber / throat / exit", jacket),
             ("Outer diameter at chamber / exit", f"{2*r_out[0]*1e3:.1f} / {2*r_out[-1]*1e3:.1f} mm"),
             ("Coolant pressure", f"{wall.coolant_p_Pa/1e6:.1f} MPa"),
             ("Allowable stress used", f"{wall.jacket_allowable_Pa/1e6:.0f} MPa")],
            [_lathe(x, r_jk, r_out, phi0, pi)], (0, 0, sign * 0.6 * d_e), _STEEL, stations=True))

    tube_r = feed.fuel_manifold_tube_d_m / 2
    x_man = float(x[-1]) - 1.2 * feed.fuel_manifold_tube_d_m
    ring_r = float(np.interp(x_man, wall.x_m, wall.r_outer_m)) + tube_r
    stub_end = [x_man, -(ring_r + tube_r + 0.35 * d_c), 0.0]
    parts.append(_part(
        "fuel_manifold", "Fuel inlet manifold", SIZED,
        "A ring at the nozzle exit that spreads the incoming fuel into the cooling channels. "
        "The fuel then flows up the wall to the injector.",
        [("Ring tube inner diameter", _mm(feed.fuel_manifold_tube_d_m)),
         ("Inlet line inner diameter", _mm(feed.fuel_inlet_d_m)),
         ("Fuel flow", f"{g.mdot_fuel_kg_s:.2f} kg/s"),
         ("Fuel density at inlet", f"{feed.fuel_inlet_density_kg_m3:.0f} kg/m³"),
         ("Feed velocity used", f"{hardware.inputs.feed_velocity_m_s:g} m/s")],
        [dict(type="torus", x=x_man, R=ring_r, r=tube_r),
         _cyl([x_man, -ring_r, 0.0], stub_end, feed.fuel_inlet_d_m / 2)],
        (0.2 * length, 0, 0), _DARK_STEEL))
    parts.append(_part(
        "fuel_valve", "Main fuel valve", ILLUSTRATIVE,
        "Shown for context on the fuel inlet line.", [],
        _valve(stub_end, (0, -1, 0), feed.fuel_inlet_d_m / 2),
        (0.2 * length, -0.3 * d_e, 0), _SAND))

    # Injector stack above the face. Plate thicknesses and cavity height are
    # drawing proportions; the element count and diameters are sized.
    t_face, cavity = max(4e-3, 0.05 * d_c), 0.18 * d_c
    t_plate = 0.7 * t_face
    x_cav, x_plate = x0 - t_face, x0 - t_face - cavity
    x_dome = x_plate - t_plate
    points = [[float(y), float(z)] for y, z in inj.element_yz_m]
    parts.append(_part(
        "face_plate", "Injector face plate", SIZED,
        "The plate facing the flame. Each element is a liquid-oxygen hole inside a ring-shaped fuel "
        "gap. The element count and diameters are sized; the plate thickness is not.",
        [("Elements", f"{inj.n_elements}"),
         ("Oxygen hole diameter", _mm(inj.lox_orifice_d_m, 2)),
         ("Fuel gap inner / outer diameter", f"{inj.fuel_annulus_id_m*1e3:.2f} / {inj.fuel_annulus_od_m*1e3:.2f} mm"),
         ("Pressure drop across the injector", f"{inj.dp_Pa/1e6:.2f} MPa"),
         ("Oxygen / fuel injection speed", f"{inj.lox_velocity_m_s:.0f} / {inj.fuel_velocity_m_s:.0f} m/s"),
         ("Fuel state at the injector", (f"{inj.fuel_T_K:.0f} K, " if inj.fuel_T_K else "")
          + f"{inj.fuel_density_kg_m3:.0f} kg/m³"),
         ("Closest element spacing", _mm(inj.min_spacing_m))],
        [_cyl([x_cav, 0, 0], [x0, 0, 0], r_head),
         dict(type="rings", points=points, x=x0, r_in=inj.fuel_annulus_id_m / 2,
              r_out=inj.fuel_annulus_od_m / 2),
         dict(type="rings", points=points, x=x0, r_in=0.0, r_out=inj.lox_orifice_d_m / 2)],
        (-0.15 * length, 0, 0), _PLATE))
    ring_wall = max(2e-3, float(wall.jacket_m[0]))
    parts.append(_part(
        "injector_body", "Injector body and oxygen posts", SIZED,
        "Fuel from the cooling channels collects in this cavity and leaves around the posts. "
        "Liquid oxygen runs down the inside of each post. The post count and bore are sized; "
        "the cavity height and plate thickness are not.",
        [("Oxygen posts", f"{inj.n_elements}"),
         ("Post bore / outer diameter", f"{inj.lox_orifice_d_m*1e3:.2f} / {inj.fuel_annulus_id_m*1e3:.2f} mm"),
         ("Manifold pressure", f"{inj.manifold_p_Pa/1e6:.1f} MPa")],
        [_lathe(np.array([x_plate, x_cav]), np.full(2, r_head - ring_wall), np.full(2, r_head)),
         _cyl([x_dome, 0, 0], [x_plate, 0, 0], r_head),
         dict(type="tubes", points=points, x0=x_plate, x1=x0, r=inj.fuel_annulus_id_m / 2)],
        (-0.32 * length, 0, 0), _STEEL))

    rise = 0.55 * r_head
    theta = np.linspace(0, pi / 2, 24)
    dome_x = x_dome - rise * np.sin(theta)
    lox_r = feed.lox_inlet_d_m / 2
    x_in = x_dome - 0.5 * rise
    lox_end = [x_in, -(r_head + 0.45 * d_c), 0.0]
    parts.append(_part(
        "lox_dome", "Oxygen dome and inlet", SIZED,
        "The cap that feeds liquid oxygen to the posts. The wall thickness and the inlet line "
        "diameter are sized; the dome shape is not.",
        [("Material", "Inconel 718"),
         ("Wall thickness", _mm(feed.dome_wall_m, 2)),
         ("Inlet line inner diameter", _mm(feed.lox_inlet_d_m)),
         ("Oxygen flow", f"{g.mdot_ox_kg_s:.2f} kg/s"),
         ("Oxygen density", f"{inj.lox_density_kg_m3:.0f} kg/m³")],
        [_lathe(dome_x, np.maximum((r_head - feed.dome_wall_m) * np.cos(theta), 1e-5),
                np.maximum(r_head * np.cos(theta), 2e-5)),
         _cyl([x_in, -0.7 * r_head, 0.0], lox_end, lox_r)],
        (-0.5 * length, 0, 0), _DARK_STEEL))
    parts.append(_part(
        "lox_valve", "Main oxygen valve", ILLUSTRATIVE,
        "Shown for context on the oxygen inlet line.", [],
        _valve(lox_end, (0, -1, 0), lox_r), (-0.5 * length, -0.3 * d_e, 0), _SAND))
    x_ign = x0 + 0.12 * g.L_cylinder_m
    parts.append(_part(
        "igniter", "Igniter", ILLUSTRATIVE,
        "Shown for context near the injector. Ignition is not modelled.", [],
        [_cyl([x_ign, 0, -0.9 * r_head], [x_ign, 0, -(r_head + 0.22 * d_c)], 0.04 * d_c)],
        (0, 0, -0.95 * d_e), _SAND))
    x_top = x_dome - rise
    parts.append(_part(
        "gimbal", "Gimbal mount", ILLUSTRATIVE,
        "Shown for context: the pivot that carries the thrust into the vehicle and lets the "
        "engine steer. Loads on it are not modelled.", [],
        [_cyl([x_top + 0.1 * rise, 0, 0], [x_top - 0.2 * d_c, 0, 0], 0.13 * d_c),
         dict(type="sphere", c=[x_top - 0.24 * d_c, 0.0, 0.0], r=0.1 * d_c)],
        (-0.68 * length, 0, 0), _SAND))

    if cycle is not None:
        parts += _turbopump_parts(cycle, wall, x_dome, d_c, d_e, length, float(x[-1]))

    title = (f"{req.propellants}, {design.thrust_vac_N/1e3:.0f} kN vacuum thrust, "
             f"{req.p_c_Pa/1e6:g} MPa chamber pressure")
    return dict(title=title, parts=parts, stations=stations, notes=list(hardware.notes),
                size=max(length, d_e))


def viewer_html(spec):
    """Return one self-contained HTML page showing the scene (no network needed)."""
    page = (_STATIC / "viewer.html").read_text(encoding="utf-8")
    three = (_STATIC / "three.min.js").read_text(encoding="utf-8")
    # "</" must not appear inside a script element.
    data = json.dumps(spec, allow_nan=False).replace("</", "<\\/")
    return page.replace("/*__THREE__*/", three, 1).replace("/*__SCENE__*/null", data, 1)
