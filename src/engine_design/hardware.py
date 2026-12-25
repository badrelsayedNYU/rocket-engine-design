"""Hardware build: wall, cooling channels, jacket, injector and feed sizes.

First-order sizing on top of a finished EngineDesign, so the engine can be
drawn as parts. Each formula is a closed-form strength, continuity or
conduction relation, stated in its docstring. This is NOT a cooling solver:
the gas-side wall temperature stays the assumed uniform value from cooling.py,
coolant pressure is uniform, and thermal stress, fatigue and buckling are not
checked. Material data and fabrication limits are cited in constants.py; every
other default there is a labelled assumption.
"""
from dataclasses import dataclass
from math import ceil, cos, floor, isfinite, pi, sin, sqrt

import numpy as np

from .constants import (CHANNEL_MAX_ASPECT_RATIO, CHANNEL_MAX_HEIGHT_M, CHANNEL_MIN_WIDTH_M,
                        COOLANT_INLET_T_K, COOLANT_PRESSURE_RATIO, COOLPROP_FLUID,
                        ELEMENT_SPACING_RATIO, FEED_VELOCITY_M_S, HARDWARE_SAFETY_FACTOR,
                        INJECTOR_DP_FRACTION, JACKET_YIELD_PA, LAND_MIN_WIDTH_M,
                        LINER_CONDUCTIVITY_W_M_K, LINER_YIELD_POINTS_K_PA, LOX_INLET_T_K,
                        LOX_ORIFICE_DIAMETER_M, LOX_POST_WALL_M, MIN_HOT_WALL_M, MIN_JACKET_M,
                        ORIFICE_DISCHARGE_COEFFICIENT, RP1_DENSITY_KG_M3,
                        THROAT_CHANNEL_ASPECT_RATIO, THROAT_CHANNEL_WIDTH_M, THROAT_LAND_WIDTH_M)
from .nozzle import pressure_ratio


@dataclass(frozen=True)
class HardwareInputs:
    """Hardware choices, SI. Defaults and their status are in constants.py.

    liner_allowable_Pa overrides the GRCop-84 yield/safety-factor allowable and
    is required when the wall temperature is outside the tabulated yield range.
    coolant_pressure_ratio is coolant inlet pressure / p_c; it must exceed
    1 + injector_dp_fraction so the fuel can still reach the chamber.
    """
    safety_factor: float = HARDWARE_SAFETY_FACTOR
    liner_conductivity_W_m_K: float = LINER_CONDUCTIVITY_W_M_K
    liner_allowable_Pa: float | None = None
    min_hot_wall_m: float = MIN_HOT_WALL_M
    min_jacket_m: float = MIN_JACKET_M
    throat_channel_width_m: float = THROAT_CHANNEL_WIDTH_M
    throat_land_width_m: float = THROAT_LAND_WIDTH_M
    throat_channel_aspect_ratio: float = THROAT_CHANNEL_ASPECT_RATIO
    coolant_pressure_ratio: float = COOLANT_PRESSURE_RATIO
    injector_dp_fraction: float = INJECTOR_DP_FRACTION
    discharge_coefficient: float = ORIFICE_DISCHARGE_COEFFICIENT
    lox_orifice_diameter_m: float = LOX_ORIFICE_DIAMETER_M
    lox_post_wall_m: float = LOX_POST_WALL_M
    feed_velocity_m_s: float = FEED_VELOCITY_M_S


@dataclass(frozen=True)
class WallStack:
    """Wall build-up at every contour sample (same x as the geometry), SI.

    Radially outward: hot wall, then channels separated by lands, then jacket.
    """
    x_m: np.ndarray
    r_gas_m: np.ndarray
    hot_wall_m: np.ndarray
    channel_width_m: np.ndarray
    land_width_m: np.ndarray
    channel_height_m: float
    jacket_m: np.ndarray
    p_gas_Pa: np.ndarray
    wall_dT_K: np.ndarray
    n_channels: int
    coolant_p_Pa: float
    liner_allowable_Pa: float
    jacket_allowable_Pa: float
    coolant_velocity_throat_m_s: float

    @property
    def r_channel_m(self):
        """Radius of the channel floor (outside of the hot wall)."""
        return self.r_gas_m + self.hot_wall_m

    @property
    def r_jacket_m(self):
        """Inner radius of the jacket (top of the channels)."""
        return self.r_channel_m + self.channel_height_m

    @property
    def r_outer_m(self):
        return self.r_jacket_m + self.jacket_m

    @property
    def throat_index(self):
        return int(np.argmin(self.r_gas_m))


@dataclass(frozen=True)
class Injector:
    """Coaxial elements: a LOX orifice inside a fuel annulus, SI."""
    dp_Pa: float
    manifold_p_Pa: float
    n_elements: int
    lox_orifice_d_m: float
    fuel_annulus_id_m: float
    fuel_annulus_od_m: float
    lox_velocity_m_s: float
    fuel_velocity_m_s: float
    lox_density_kg_m3: float
    fuel_density_kg_m3: float
    fuel_T_K: float | None
    fuel_note: str
    element_yz_m: tuple
    min_spacing_m: float


@dataclass(frozen=True)
class Feed:
    """Inlet lines and manifolds sized by continuity at the feed velocity, SI."""
    lox_inlet_d_m: float
    fuel_inlet_d_m: float
    fuel_manifold_tube_d_m: float
    fuel_inlet_density_kg_m3: float
    dome_wall_m: float


@dataclass(frozen=True)
class EngineHardware:
    inputs: HardwareInputs
    wall: WallStack
    injector: Injector
    feed: Feed
    notes: tuple


def _positive(**values):
    for name, value in values.items():
        if isinstance(value, bool) or not isfinite(value) or value <= 0:
            raise ValueError(f"{name} must be finite and positive")


def liner_yield_Pa(T_K):
    """GRCop-84 0.2 % yield by linear interpolation of the two tabulated points.

    Raises outside 293.15–811.15 K: the source gives no data there, so supply
    liner_allowable_Pa instead (constants.py, LINER_YIELD_POINTS_K_PA).
    """
    (t0, s0), (t1, s1) = LINER_YIELD_POINTS_K_PA
    if not t0 <= T_K <= t1:
        raise ValueError(f"No GRCop-84 yield data at {T_K:g} K (tabulated {t0:g}–{t1:g} K); "
                         "supply the liner allowable stress")
    return s0 + (s1 - s0) * (T_K - t0) / (t1 - t0)


def hot_wall_thickness(width_m, dp_Pa, allowable_Pa):
    """t = w·sqrt(Δp/(2·σ)): hot wall spanning one channel under pressure.

    The wall strip over a channel is a beam built in at both lands with a
    uniform load Δp. Its largest bending moment is Δp·w²/12 per unit length,
    at the lands, and the section modulus is t²/6, so σ = Δp·w²/(2·t²).
    Pressure only; thermal stress is not included.
    """
    return np.asarray(width_m, dtype=float) * np.sqrt(np.maximum(dp_Pa, 0.0) / (2 * allowable_Pa))


def hoop_thickness(p_Pa, r_m, allowable_Pa):
    """t = p·r/σ: thin cylindrical shell under internal pressure (hoop stress)."""
    return p_Pa * np.asarray(r_m, dtype=float) / allowable_Pa


def orifice_area(mdot_kg_s, discharge_coefficient, density_kg_m3, dp_Pa):
    """A = ṁ/(C_d·sqrt(2·ρ·Δp)): incompressible orifice flow (Bernoulli)."""
    _positive(mdot_kg_s=mdot_kg_s, discharge_coefficient=discharge_coefficient,
              density_kg_m3=density_kg_m3, dp_Pa=dp_Pa)
    return mdot_kg_s / (discharge_coefficient * sqrt(2 * density_kg_m3 * dp_Pa))


def pipe_diameter(mdot_kg_s, density_kg_m3, velocity_m_s):
    """d = sqrt(4·ṁ/(π·ρ·v)): continuity in a round pipe."""
    _positive(mdot_kg_s=mdot_kg_s, density_kg_m3=density_kg_m3, velocity_m_s=velocity_m_s)
    return sqrt(4 * mdot_kg_s / (pi * density_kg_m3 * velocity_m_s))


def ring_layout(n, radius_m):
    """Place n elements on concentric rings inside radius_m; return ((y, z), ...).

    Rings are equally spaced and each holds a share of the elements
    proportional to its circumference, so spacing is roughly uniform. The
    centre is left free for the igniter.
    """
    if isinstance(n, bool) or not isinstance(n, int) or n < 1:
        raise ValueError("n must be a positive integer")
    _positive(radius_m=radius_m)
    rings = max(1, round((sqrt(1 + 4 * n / pi) - 1) / 2))
    while rings > 1 and n < rings * (rings + 1) // 2:
        rings -= 1
    total = rings * (rings + 1) // 2
    counts = [max(1, floor(n * k / total)) for k in range(1, rings + 1)]
    counts[-1] += n - sum(counts)
    points = []
    for k, count in enumerate(counts, start=1):
        radius = radius_m * k / rings
        offset = pi / count if k % 2 else 0.0
        points += [(radius * cos(offset + 2 * pi * i / count), radius * sin(offset + 2 * pi * i / count))
                   for i in range(count)]
    return tuple(points)


def _min_spacing(points):
    p = np.asarray(points, dtype=float)
    if len(p) < 2:
        return float("inf")
    d = np.hypot(p[:, None, 0] - p[None, :, 0], p[:, None, 1] - p[None, :, 1])
    d[np.diag_indices_from(d)] = np.inf
    return float(d.min())


def _props(output, fluid, **state):
    try:
        from CoolProp.CoolProp import PropsSI
    except ImportError as exc:
        raise ImportError("Install CoolProp for fluid properties: pip install -e .") from exc
    (k1, v1), (k2, v2) = state.items()
    return float(PropsSI(output, k1, v1, k2, v2, fluid))


def _fuel_inlet_density(propellants, p_Pa):
    if propellants in COOLPROP_FLUID:
        return _props("D", COOLPROP_FLUID[propellants], T=COOLANT_INLET_T_K[propellants], P=p_Pa)
    return RP1_DENSITY_KG_M3


def _fuel_at_injector(design, p_Pa):
    """Return (density, temperature or None, note) of the fuel leaving the jacket.

    Energy balance: h_out = h_in + Q/ṁ_fuel with the whole Bartz wall heat load
    Q taken up by the fuel. If that exceeds the outlet cap used by cooling.py,
    the capped state is used and the note says so. RP-1 has no property model
    here, so it stays at its inlet density.
    """
    propellants = design.requirements.propellants
    if propellants not in COOLPROP_FLUID:
        return RP1_DENSITY_KG_M3, None, "RP-1 at inlet density (jacket heating neglected)"
    fluid = COOLPROP_FLUID[propellants]
    h_in = _props("H", fluid, T=COOLANT_INLET_T_K[propellants], P=p_Pa)
    h_out = h_in + design.cooling.heat_load_W / design.geometry.mdot_fuel_kg_s
    cap = design.cooling.coolant.T_out_K
    if h_out > _props("H", fluid, T=cap, P=p_Pa):
        T, note = cap, (f"heat load exceeds the fuel's capacity; outlet held at the "
                        f"{design.cooling.coolant.T_out_basis} cap")
    else:
        T, note = _props("T", fluid, H=h_out, P=p_Pa), "jacket outlet from the wall heat load"
    return _props("D", fluid, T=T, P=p_Pa), T, note


def _wall_stack(design, inp, notes):
    g, req, profile = design.geometry, design.requirements, design.cooling.profile
    x, r = g.x_m, g.r_m
    p_cool = inp.coolant_pressure_ratio * req.p_c_Pa
    liner_allow = (inp.liner_allowable_Pa if inp.liner_allowable_Pa is not None
                   else liner_yield_Pa(profile.T_w_K) / inp.safety_factor)
    jacket_allow = JACKET_YIELD_PA / inp.safety_factor
    # Local static gas pressure from the heat-flux profile's Mach number, with
    # the equilibrium chamber gamma (the profile itself used the frozen value).
    p_gas = req.p_c_Pa * np.array([pressure_ratio(m, design.chamber.gamma) for m in profile.mach])
    throat = int(np.argmin(r))
    pitch_t = inp.throat_channel_width_m + inp.throat_land_width_m
    land_share = inp.throat_land_width_m / pitch_t
    t_throat = max(inp.min_hot_wall_m, float(hot_wall_thickness(
        inp.throat_channel_width_m, p_cool - p_gas[throat], liner_allow)))
    n = floor(2 * pi * (r[throat] + t_throat) / pitch_t)
    if n < 3:
        raise ValueError("Throat too small for the chosen channel and land width")
    # Constant channel count and land share: channels widen with radius. The
    # hot wall sets the channel floor radius, so iterate the pair to a fixed point.
    wall = np.full_like(r, inp.min_hot_wall_m)
    for _ in range(20):
        width = 2 * pi * (r + wall) / n * (1 - land_share)
        new = np.maximum(inp.min_hot_wall_m, hot_wall_thickness(width, p_cool - p_gas, liner_allow))
        if np.max(np.abs(new - wall)) < 1e-9:
            wall = new
            break
        wall = new
    pitch = 2 * pi * (r + wall) / n
    width, land = pitch * (1 - land_share), pitch * land_share
    height = inp.throat_channel_aspect_ratio * width[throat]
    jacket = np.maximum(inp.min_jacket_m, hoop_thickness(p_cool, r + wall + height, jacket_allow))
    dT = profile.q_W_m2 * wall / inp.liner_conductivity_W_m_K
    velocity = g.mdot_fuel_kg_s / (_fuel_inlet_density(req.propellants, p_cool)
                                   * n * width[throat] * height)
    if width[throat] < CHANNEL_MIN_WIDTH_M or land[throat] < LAND_MIN_WIDTH_M:
        notes.append("Throat channel or land is narrower than the 0.51 mm milling limit (NASA TM-107473).")
    if height > CHANNEL_MAX_HEIGHT_M or inp.throat_channel_aspect_ratio > CHANNEL_MAX_ASPECT_RATIO:
        notes.append("Channel height or aspect ratio is beyond the NASA TM-107473 milling limits "
                     "(5.1 mm, aspect ratio 8).")
    coolant_T = COOLANT_INLET_T_K[req.propellants]
    if np.any(profile.T_w_K - dT <= coolant_T):
        notes.append("The temperature drop through the hot wall is larger than the assumed wall "
                     "temperature allows: this wall cannot carry the Bartz heat flux at that temperature.")
    for a in (wall, width, land, jacket, p_gas, dT):
        a.flags.writeable = False
    return WallStack(x, r, wall, width, land, float(height), jacket, p_gas, dT, int(n), p_cool,
                     liner_allow, jacket_allow, float(velocity))


def _injector(design, inp, notes):
    g, req = design.geometry, design.requirements
    dp = inp.injector_dp_fraction * req.p_c_Pa
    p_man = req.p_c_Pa + dp
    rho_ox = _props("D", "Oxygen", T=LOX_INLET_T_K, P=p_man)
    rho_f, T_f, fuel_note = _fuel_at_injector(design, p_man)
    a_ox = orifice_area(g.mdot_ox_kg_s, inp.discharge_coefficient, rho_ox, dp)
    a_f = orifice_area(g.mdot_fuel_kg_s, inp.discharge_coefficient, rho_f, dp)
    n = max(1, ceil(a_ox / (pi * inp.lox_orifice_diameter_m ** 2 / 4)))
    d_ox = sqrt(4 * a_ox / (pi * n))
    d_in = d_ox + 2 * inp.lox_post_wall_m
    d_out = sqrt(d_in ** 2 + 4 * a_f / (pi * n))
    points = ring_layout(n, g.D_c_m / 2 - 1.5 * d_out)
    spacing = min(_min_spacing(points), 2 * min(np.hypot(*np.asarray(points).T)))
    if spacing < ELEMENT_SPACING_RATIO * d_out:
        notes.append(f"The {n} injector elements do not fit on the face with "
                     f"{ELEMENT_SPACING_RATIO:g} diameters between them; use a larger LOX orifice.")
    if T_f is not None and "exceeds" in fuel_note:
        notes.append("Injector fuel state: " + fuel_note + ".")
    return Injector(dp, p_man, n, d_ox, d_in, d_out, g.mdot_ox_kg_s / (rho_ox * a_ox),
                    g.mdot_fuel_kg_s / (rho_f * a_f), rho_ox, rho_f, T_f, fuel_note, points, spacing)


def _feed(design, inp, wall, injector):
    g, req = design.geometry, design.requirements
    rho_f = _fuel_inlet_density(req.propellants, wall.coolant_p_Pa)
    # LOX dome: thin hemisphere, t = p·r/(2·σ), at the injector manifold pressure.
    dome = max(inp.min_jacket_m, injector.manifold_p_Pa * g.D_c_m / 2 / (2 * wall.jacket_allowable_Pa))
    return Feed(pipe_diameter(g.mdot_ox_kg_s, injector.lox_density_kg_m3, inp.feed_velocity_m_s),
                pipe_diameter(g.mdot_fuel_kg_s, rho_f, inp.feed_velocity_m_s),
                # The ring manifold splits the fuel two ways round the nozzle.
                pipe_diameter(g.mdot_fuel_kg_s / 2, rho_f, inp.feed_velocity_m_s), rho_f, dome)


def size_hardware(design, inputs=None):
    """Size the hardware around an EngineDesign; return EngineHardware.

    Wall: N channels fixed by the throat (channel + land width), constant land
    share elsewhere, constant channel height. Hot wall = max(minimum gauge,
    hot_wall_thickness) with Δp = coolant pressure - local gas pressure.
    Jacket = max(minimum gauge, hoop_thickness) at coolant pressure. Wall
    temperature drop = q·t/k with the Bartz heat flux. Injector: orifice_area
    for each propellant at Δp = fraction·p_c, split over coaxial elements.
    Feed: pipe_diameter at the feed velocity. Problems that do not stop the
    sizing are returned in notes.
    """
    inp = HardwareInputs() if inputs is None else inputs
    _positive(**{k: v for k, v in vars(inp).items() if v is not None})
    if inp.coolant_pressure_ratio <= 1 + inp.injector_dp_fraction:
        raise ValueError("Coolant inlet pressure must exceed chamber pressure plus the injector drop")
    notes = []
    wall = _wall_stack(design, inp, notes)
    injector = _injector(design, inp, notes)
    return EngineHardware(inp, wall, injector, _feed(design, inp, wall, injector), tuple(notes))
