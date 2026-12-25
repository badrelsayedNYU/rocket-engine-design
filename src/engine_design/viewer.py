"""3D engine view: turn a sized engine into parts and an interactive page.

scene_spec() lays the hardware.py and cycle.py sizes out as parts made of
simple shapes (surfaces of revolution, tubes, plates, bolt circles), in engine
coordinates: x along the axis with the throat at 0 and the exit positive, y
and z across it, metres. viewer_html() wraps that description in a
self-contained HTML page drawn with three.js (vendored in static/, MIT
licence). No physics lives here or in the page.

What is sized and what is drawn: every number in a part's "dims" comes from
the model. Casing shapes, flanges, bolts, pipe routes and plate thicknesses are
drawing proportions chosen here. Parts marked "illustrative" (white in the
page) carry no model numbers at all.
"""
import json
from math import pi
from pathlib import Path

import numpy as np

_STATIC = Path(__file__).parent / "static"
SIZED, ILLUSTRATIVE = "sized", "illustrative"
# Neutral metals only; illustrative parts are white.
_LINER, _JACKET, _DARK, _PLATE, _BODY = "#c9ced5", "#5f6975", "#3d4650", "#aeb6bf", "#7b8692"
_PUMP, _PIPE, _WHITE = "#6c7783", "#98a2ad", "#eef0f2"
# Across-axis directions (y, z): feed side, and the side the exhaust duct leaves on.
_FEED, _SIDE = np.array([0.8, -0.6]), np.array([0.6, 0.8])


def _mm(value_m, digits=1):
    return f"{value_m * 1e3:.{digits}f} mm"


def _part(pid, name, kind, about, dims, meshes, explode, color, **extra):
    return dict(id=pid, name=name, kind=kind, about=about, dims=[list(d) for d in dims],
                meshes=meshes, explode=[float(v) for v in explode], color=color, **extra)


def _at(x, across, distance=1.0):
    """Point at axial station x and a distance along an across-axis direction."""
    return [float(x), float(across[0] * distance), float(across[1] * distance)]


def _dir(across):
    return [0.0, float(across[0]), float(across[1])]


def _lathe(x, r_in, r_out, phi0=0.0, phi=2 * pi):
    """Closed wall section between two radii, swept about the engine axis."""
    profile = [[float(a), float(b)] for a, b in zip(x, r_in)]
    profile += [[float(a), float(b)] for a, b in zip(x[::-1], r_out[::-1])]
    return dict(type="lathe", profile=profile, phi0=phi0, phi=phi)


def _revolve(origin, direction, profile, **extra):
    """Solid of revolution about any axis; profile is (distance along axis, radius)."""
    return dict(type="revolve", o=[float(v) for v in origin], d=[float(v) for v in direction],
                profile=[[float(s), float(r)] for s, r in profile], **extra)


def _cyl(a, b, r, **extra):
    return dict(type="cyl", a=[float(v) for v in a], b=[float(v) for v in b], r=float(r), **extra)


def _flange(origin, direction, pipe_r, **extra):
    """Bolted flange on a pipe end: a disc and a bolt circle (drawn, not sized)."""
    o, d = np.asarray(origin, dtype=float), np.asarray(direction, dtype=float)
    R, t = 1.75 * pipe_r, 0.35 * pipe_r
    return [_cyl(o, o + d * t, R, **extra),
            dict(type="bolts", o=(o + d * t).tolist(), d=d.tolist(), R=1.4 * pipe_r, n=8,
                 r=0.11 * pipe_r, h=0.18 * pipe_r)]


def _route(points, bend):
    """Polyline with rounded corners, as a dense list of points for a pipe."""
    p = [np.asarray(q, dtype=float) for q in points]
    out = [p[0]]
    for a, corner, b in zip(p, p[1:], p[2:]):
        d1, d2 = corner - a, b - corner
        trim = min(bend, 0.45 * np.linalg.norm(d1), 0.45 * np.linalg.norm(d2))
        start, end = corner - d1 / np.linalg.norm(d1) * trim, corner + d2 / np.linalg.norm(d2) * trim
        for t in np.linspace(0, 1, 9):
            out.append((1 - t) ** 2 * start + 2 * t * (1 - t) * corner + t ** 2 * end)
    out.append(p[-1])
    return [q.tolist() for q in out]


def _pipe(points, r, bend=None, **extra):
    return dict(type="pipe", points=_route(points, 2.5 * r if bend is None else bend), r=float(r), **extra)


def _valve(centre, along, stem, pipe_r):
    """Valve drawn on a line: flanged body and an actuator on a stem."""
    c, a, s = (np.asarray(v, dtype=float) for v in (centre, along, stem))
    r, half = pipe_r, 2.6 * pipe_r
    body = [(0, 0), (0, 1.75 * r), (0.35 * r, 1.75 * r), (0.35 * r, 1.15 * r), (1.3 * r, 1.15 * r),
            (1.7 * r, 1.9 * r), (3.5 * r, 1.9 * r), (3.9 * r, 1.15 * r), (4.85 * r, 1.15 * r),
            (4.85 * r, 1.75 * r), (5.2 * r, 1.75 * r), (5.2 * r, 0)]
    top = c + s * 1.8 * r
    return [_revolve(c - a * half, a, body),
            _revolve(top, s, [(0, 0), (0, 0.7 * r), (1.2 * r, 0.7 * r), (1.2 * r, 1.5 * r),
                              (4.0 * r, 1.5 * r), (4.3 * r, 1.2 * r), (4.3 * r, 0)])]


def _pump_meshes(inlet, direction, d_imp):
    """Centrifugal pump: flanged axial inlet, housing, volute ring, back cover."""
    D = d_imp
    housing = [(0, 0), (0, 0.44 * D), (0.05 * D, 0.44 * D), (0.05 * D, 0.30 * D), (0.26 * D, 0.30 * D),
               (0.40 * D, 0.50 * D), (0.44 * D, 0.54 * D), (0.62 * D, 0.54 * D), (0.64 * D, 0.40 * D),
               (0.70 * D, 0.40 * D), (0.70 * D, 0)]
    o, d = np.asarray(inlet, dtype=float), np.asarray(direction, dtype=float)
    return [_revolve(o, d, housing),
            dict(type="torus", o=(o + d * 0.53 * D).tolist(), d=d.tolist(), R=0.56 * D, r=0.13 * D, color=_DARK),
            dict(type="bolts", o=o.tolist(), d=(-d).tolist(), R=0.37 * D, n=10, r=0.022 * D, h=0.03 * D)]


def _turbopump_parts(cycle, wall, feed, v_feed, x_lox, lox_stub_r, x_man, man_stub_r, d_c, d_e, length, x_exit):
    """Turbopump, gas generator, feed lines, valves and exhaust duct beside the chamber.

    Impeller diameters, line bores and the duct bore are sized (cycle.py,
    hardware.py). Casing proportions, the turbine housing, the gas generator
    shape and every pipe route are drawn.
    """
    ox, fuel = cycle.ox_pump, cycle.fuel_pump
    D_ox, D_f = ox.impeller_d_m, fuel.impeller_d_m
    d_turb = (D_ox + D_f) / 2
    r_turb, h_turb, neck = 0.58 * d_turb, 0.42 * d_turb, 0.14 * d_turb
    lox_r, fuel_r, duct_r = feed.lox_inlet_d_m / 2, feed.fuel_inlet_d_m / 2, cycle.exhaust_duct_d_m / 2
    casing = max(0.69 * D_ox, 0.69 * D_f, r_turb)
    # Stack along the shaft: oxygen pump (inlet up), turbine, fuel pump (inlet down).
    x_top = x_lox - 0.53 * D_ox                       # oxygen volute level with the dome inlet
    x1 = x_top + 0.70 * D_ox
    x2, x3 = x1 + neck, x1 + neck + h_turb
    x_bottom = x3 + neck + 0.70 * D_f
    x_fuel_volute, x_mid = x_bottom - 0.53 * D_f, (x2 + x3) / 2
    # Shaft line: clear of the engine beside it, with room for the valves and lines.
    beside = float(wall.r_outer_m[wall.x_m <= x_bottom].max())
    rho = max(beside + 0.15 * d_c, man_stub_r + 3 * fuel_r, lox_stub_r + 7 * lox_r) + casing
    shaft = lambda x: _at(x, _FEED, rho)                                        # noqa: E731
    f, s, down, up = _dir(_FEED), _dir(_SIDE), [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]
    out = np.array([0.0, *(_FEED * 0.9 * d_e)])

    def pump(pid, name, liquid, p, inlet_x, direction, shift):
        return _part(
            pid, name, SIZED,
            f"Raises the {liquid} from tank pressure to engine pressure. The impeller diameter "
            "follows from the pressure rise and the chosen shaft speed, as a single stage. "
            "The casing shape is drawn, not sized.",
            [("Flow", f"{p.mdot_kg_s:.2f} kg/s"),
             ("Pressure in / out", f"{p.p_in_Pa/1e6:.2f} / {p.p_out_Pa/1e6:.1f} MPa"),
             ("Shaft power", f"{p.power_W/1e3:.0f} kW"),
             ("Impeller diameter", _mm(p.impeller_d_m)),
             ("Impeller tip speed", f"{p.tip_speed_m_s:.0f} m/s"),
             ("Shaft speed", f"{cycle.inputs.shaft_speed_rpm:.0f} rpm"),
             ("Liquid density", f"{p.density_kg_m3:.0f} kg/m³")],
            _pump_meshes(shaft(inlet_x), direction, p.impeller_d_m),
            out + np.array([shift * length, 0, 0]), _PUMP, cut=False)

    t = h_turb
    turbine = [(0, 0), (0, 0.24 * d_turb), (neck, 0.24 * d_turb), (neck, 0.50 * d_turb),
               (neck + 0.08 * t, r_turb), (neck + 0.92 * t, r_turb), (neck + t, 0.50 * d_turb),
               (neck + t, 0.24 * d_turb), (2 * neck + t, 0.24 * d_turb), (2 * neck + t, 0)]
    # Gas generator: on the turbine's outer side, pointing away from the engine.
    g_r, g0 = 1.25 * duct_r, rho + r_turb * 0.9
    gg = [(0, 0), (0, 0.8 * duct_r), (1.2 * duct_r, 0.8 * duct_r), (2.2 * duct_r, g_r),
          (5.6 * duct_r, g_r), (5.6 * duct_r, 1.45 * g_r), (6.0 * duct_r, 1.45 * g_r),
          (6.0 * duct_r, 1.1 * g_r), (6.5 * duct_r, 0.9 * g_r), (6.9 * duct_r, 0.45 * g_r), (6.9 * duct_r, 0)]
    g_head = g0 + 6.9 * duct_r
    thin = 0.22 * duct_r
    # Exhaust: out of the turbine sideways, down past the fuel pump to the exit plane.
    e0 = np.array(shaft(x_mid)) + np.array(s) * 0.85 * r_turb
    e1 = np.array(shaft(x_mid)) + np.array(s) * (casing + 2.2 * duct_r)
    e2 = e1 + np.array([x_exit - 6 * duct_r - x_mid, 0, 0])
    nozzle = [(0, 0), (0, 1.25 * duct_r), (0.6 * duct_r, 1.25 * duct_r), (1.6 * duct_r, 0.85 * duct_r),
              (6 * duct_r, 1.7 * duct_r), (6 * duct_r, 1.55 * duct_r), (1.7 * duct_r, 0.7 * duct_r), (0.6 * duct_r, 0)]
    # Feed lines: oxygen straight across to the dome, fuel in and down to the manifold.
    lox_a, lox_b = _at(x_lox, _FEED, rho - 0.62 * D_ox), _at(x_lox, _FEED, lox_stub_r)
    lox_valve = _at(x_lox, _FEED, (rho - 0.62 * D_ox + lox_stub_r) / 2)
    fuel_pts = [_at(x_fuel_volute, _FEED, rho - 0.62 * D_f), _at(x_fuel_volute, _FEED, man_stub_r),
                _at(x_man, _FEED, man_stub_r)]
    x_valve = (x_fuel_volute + x_man) / 2

    return [
        pump("ox_pump", "Oxygen pump", "liquid oxygen", ox, x_top, down, -0.2),
        _part("turbine", "Turbine", SIZED,
              "Hot gas from the gas generator spins this wheel, which drives both pumps on one "
              "shaft. Power and flow come from the cycle balance; the housing is drawn, not sized.",
              [("Power", f"{cycle.turbine_power_W/1e3:.0f} kW"),
               ("Gas flow", f"{cycle.gg_mdot_kg_s:.2f} kg/s"),
               ("Gas temperature in / out", f"{cycle.inputs.turbine_inlet_T_K:.0f} / {cycle.turbine_exit_T_K:.0f} K"),
               ("Pressure in / out", f"{cycle.gg_p_Pa/1e6:.1f} / {cycle.turbine_exit_p_Pa/1e6:.2f} MPa"),
               ("Efficiency used", f"{cycle.inputs.turbine_efficiency:g}")],
              [_revolve(shaft(x1), down, turbine),
               dict(type="torus", o=shaft(x2 + 0.3 * t), d=down, R=r_turb, r=0.11 * d_turb, color=_DARK),
               dict(type="bolts", o=shaft(x2), d=up, R=0.5 * d_turb, n=12, r=0.02 * d_turb, h=0.03 * d_turb)],
              out, _BODY, cut=False),
        pump("fuel_pump", "Fuel pump", "fuel", fuel, x_bottom, up, 0.2),
        _part("gas_generator", "Gas generator", SIZED,
              "A small fuel-rich burner that makes the gas for the turbine. Its flow, mixture ratio "
              "and temperature come from the cycle balance; its shape is drawn, not sized.",
              [("Flow", f"{cycle.gg_mdot_kg_s:.2f} kg/s"),
               ("Share of all propellant", f"{100*cycle.gg_flow_fraction:.1f} %"),
               ("Mixture ratio O/F", f"{cycle.gg_OF:.2f}"),
               ("Gas temperature", f"{cycle.inputs.turbine_inlet_T_K:.0f} K"),
               ("Pressure", f"{cycle.gg_p_Pa/1e6:.1f} MPa")],
              [_revolve(_at(x_mid, _FEED, g0), f, gg),
               dict(type="bolts", o=_at(x_mid, _FEED, g0 + 6.0 * duct_r), d=f, R=1.28 * g_r, n=10,
                    r=0.07 * g_r, h=0.12 * g_r)],
              np.array([0.0, *(_FEED * 1.5 * d_e)]), _DARK, cut=False),
        _part("gg_feed", "Gas generator feed lines", ILLUSTRATIVE,
              "Shown for context: the small lines that tap propellant from each pump outlet for "
              "the gas generator.", [],
              [_pipe([_at(x, _FEED, rho + 0.6 * D), _at(x, _FEED, g_head + 2.5 * duct_r),
                      _at(x_mid + k * 0.5 * g_r, _FEED, g_head + 2.5 * duct_r),
                      _at(x_mid + k * 0.5 * g_r, _FEED, g_head - 0.2 * duct_r)], thin, bend=5 * thin)
               for x, D, k in ((x_lox, D_ox, -1), (x_fuel_volute, D_f, 1))],
              np.array([0.0, *(_FEED * 1.25 * d_e)]), _WHITE, cut=False),
        _part("exhaust_duct", "Turbine exhaust duct", SIZED,
              "Carries the used turbine gas down to its own small nozzle beside the main one. "
              "The bore is sized for the chosen duct Mach number; the route and nozzle shape are drawn.",
              [("Bore", _mm(cycle.exhaust_duct_d_m)),
               ("Gas flow", f"{cycle.gg_mdot_kg_s:.2f} kg/s"),
               ("Gas temperature", f"{cycle.turbine_exit_T_K:.0f} K"),
               ("Thrust it adds in vacuum", f"{cycle.gg_mdot_kg_s*cycle.exhaust_Isp_vac_s*9.80665/1e3:.2f} kN")],
              [_pipe([e0, e1, e2], duct_r), _revolve(e2, down, nozzle)],
              out + np.array([0.05 * length, *(_SIDE * 0.5 * d_e)]), _PIPE, cut=False),
        _part("lox_line", "Oxygen feed line", SIZED,
              "Carries liquid oxygen from the pump to the dome. The bore is sized for the feed "
              "velocity; the route is drawn.",
              [("Bore", _mm(feed.lox_inlet_d_m)), ("Feed velocity used", f"{v_feed:g} m/s")],
              [_pipe([lox_a, lox_b], lox_r)],
              np.array([-0.5 * length, *(_FEED * 0.55 * d_e)]), _PIPE, cut=False),
        _part("lox_valve", "Main oxygen valve", ILLUSTRATIVE,
              "Shown for context on the oxygen feed line.", [],
              _valve(lox_valve, f, up, lox_r),
              np.array([-0.66 * length, *(_FEED * 0.55 * d_e)]), _WHITE, cut=False),
        _part("fuel_line", "Fuel feed line", SIZED,
              "Carries fuel from the pump down to the inlet manifold at the nozzle exit. The bore "
              "is sized for the feed velocity; the route is drawn.",
              [("Bore", _mm(feed.fuel_inlet_d_m)), ("Feed velocity used", f"{v_feed:g} m/s")],
              [_pipe(fuel_pts, fuel_r)],
              np.array([0.12 * length, *(_FEED * 0.45 * d_e)]), _PIPE, cut=False),
        _part("fuel_valve", "Main fuel valve", ILLUSTRATIVE,
              "Shown for context on the fuel feed line.", [],
              _valve(_at(x_valve, _FEED, man_stub_r), down, [-v for v in s], fuel_r),
              np.array([0.12 * length, *(_FEED * 0.7 * d_e)]), _WHITE, cut=False),
    ]


def scene_spec(design, hardware, cycle=None):
    """Return the JSON-ready description of every part, its sizes and its place.

    With a GasGeneratorCycle, the turbopump, gas generator, feed lines and
    exhaust duct are added beside the chamber.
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
    f, up = _dir(_FEED), [-1.0, 0.0, 0.0]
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
        (0, 0, 0), _LINER, stations=True))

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
            [_lathe(x, r_jk, r_out, phi0, pi)], (0, 0, sign * 0.6 * d_e), _JACKET, stations=True))

    tube_r, fuel_r = feed.fuel_manifold_tube_d_m / 2, feed.fuel_inlet_d_m / 2
    x_man = float(x[-1]) - 1.2 * feed.fuel_manifold_tube_d_m
    ring_r = float(np.interp(x_man, wall.x_m, wall.r_outer_m)) + tube_r
    man_stub_r = ring_r + tube_r + 0.3 * d_c
    parts.append(_part(
        "fuel_manifold", "Fuel inlet manifold", SIZED,
        "A ring at the nozzle exit that spreads the incoming fuel into the cooling channels. "
        "The fuel then flows up the wall to the injector.",
        [("Ring tube inner diameter", _mm(feed.fuel_manifold_tube_d_m)),
         ("Inlet line inner diameter", _mm(feed.fuel_inlet_d_m)),
         ("Fuel flow", f"{g.mdot_fuel_kg_s:.2f} kg/s"),
         ("Fuel density at inlet", f"{feed.fuel_inlet_density_kg_m3:.0f} kg/m³"),
         ("Feed velocity used", f"{hardware.inputs.feed_velocity_m_s:g} m/s")],
        [dict(type="torus", o=[x_man, 0.0, 0.0], d=[1.0, 0.0, 0.0], R=ring_r, r=tube_r),
         _cyl(_at(x_man, _FEED, ring_r), _at(x_man, _FEED, man_stub_r), fuel_r),
         *_flange(_at(x_man, _FEED, man_stub_r), [-v for v in f], fuel_r)],
        (0.2 * length, 0, 0), _DARK))

    # Injector stack above the face. Plate thicknesses, cavity height, flanges
    # and bolts are drawing proportions; the element count and diameters are sized.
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
        (-0.32 * length, 0, 0), _BODY))

    rise = 0.55 * r_head
    theta = np.linspace(0, pi / 2, 24)
    lip, lip_t = 0.07 * d_c, 0.035 * d_c                 # bolted flange at the dome's base
    dome_x = np.r_[x_dome, x_dome - lip_t, x_dome - lip_t - rise * np.sin(theta)]
    dome_out = np.r_[r_head + lip, r_head + lip, np.maximum(r_head * np.cos(theta), 2e-5)]
    dome_in = np.r_[r_head - feed.dome_wall_m, r_head - feed.dome_wall_m,
                    np.maximum((r_head - feed.dome_wall_m) * np.cos(theta), 1e-5)]
    lox_r = feed.lox_inlet_d_m / 2
    x_in = x_dome - lip_t - 0.5 * rise
    lox_stub_r = r_head + 0.25 * d_c
    parts.append(_part(
        "lox_dome", "Oxygen dome and inlet", SIZED,
        "The cap that feeds liquid oxygen to the posts. The wall thickness and the inlet line "
        "diameter are sized; the dome shape, flange and bolts are not.",
        [("Material", "Inconel 718"),
         ("Wall thickness", _mm(feed.dome_wall_m, 2)),
         ("Inlet line inner diameter", _mm(feed.lox_inlet_d_m)),
         ("Oxygen flow", f"{g.mdot_ox_kg_s:.2f} kg/s"),
         ("Oxygen density", f"{inj.lox_density_kg_m3:.0f} kg/m³")],
        [_lathe(dome_x, dome_in, dome_out),
         dict(type="bolts", o=[x_dome - lip_t, 0.0, 0.0], d=up, R=r_head + 0.5 * lip, n=24,
              r=0.012 * d_c, h=0.02 * d_c),
         _cyl(_at(x_in, _FEED, 0.75 * r_head), _at(x_in, _FEED, lox_stub_r), lox_r),
         *_flange(_at(x_in, _FEED, lox_stub_r), [-v for v in f], lox_r)],
        (-0.5 * length, 0, 0), _DARK))

    x_ign = x0 + 0.12 * g.L_cylinder_m
    b = 0.035 * d_c
    parts.append(_part(
        "igniter", "Igniter", ILLUSTRATIVE,
        "Shown for context near the injector. Ignition is not modelled.", [],
        [_revolve([x_ign, 0, -0.95 * r_head], [0, 0, -1],
                  [(0, 0), (0, 1.6 * b), (0.8 * b, 1.6 * b), (0.8 * b, b), (3.5 * b, b), (3.5 * b, 1.4 * b),
                   (5.0 * b, 1.4 * b), (5.0 * b, 0.6 * b), (7.5 * b, 0.6 * b), (7.5 * b, 0)])],
        (0, 0, -0.95 * d_e), _WHITE))
    x_top = x_dome - lip_t - rise
    k = 0.1 * d_c
    parts.append(_part(
        "gimbal", "Gimbal mount", ILLUSTRATIVE,
        "Shown for context: the pivot that carries the thrust into the vehicle and lets the "
        "engine steer. Loads on it are not modelled.", [],
        [_revolve([x_top + 0.12 * rise, 0, 0], up,
                  [(0, 0), (0, 2.0 * k), (0.5 * k, 2.0 * k), (0.8 * k, 1.1 * k), (1.8 * k, 0.9 * k),
                   (2.2 * k, 1.25 * k), (2.9 * k, 1.35 * k), (3.5 * k, 1.1 * k), (3.5 * k, 2.2 * k),
                   (4.0 * k, 2.2 * k), (4.0 * k, 0)]),
         dict(type="bolts", o=[x_top + 0.12 * rise - 4.0 * k, 0.0, 0.0], d=up, R=1.75 * k, n=8,
              r=0.13 * k, h=0.15 * k)],
        (-0.68 * length, 0, 0), _WHITE))

    if cycle is not None:
        parts += _turbopump_parts(cycle, wall, feed, hardware.inputs.feed_velocity_m_s, x_in, lox_stub_r, x_man, man_stub_r,
                                  d_c, d_e, length, float(x[-1]))
    else:   # no turbopump: show the main valves on the inlet stubs
        for pid, name, xv, rv, pr, shift in (("fuel_valve", "Main fuel valve", x_man, man_stub_r, fuel_r, 0.2),
                                             ("lox_valve", "Main oxygen valve", x_in, lox_stub_r, lox_r, -0.5)):
            parts.append(_part(pid, name, ILLUSTRATIVE, "Shown for context on the inlet line.", [],
                               _valve(_at(xv, _FEED, rv + 2.6 * pr), f, up, pr),
                               np.array([shift * length, *(_FEED * 0.35 * d_e)]), _WHITE, cut=False))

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
