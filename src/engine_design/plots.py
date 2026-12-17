"""Plots of computed properties; physics remains in thermo.py.

Figures follow the house style (house_style.py: AIAA-based, Okabe-Ito colours); the caller
applies it once with house_style.use("web").
"""


def _fs(width, height):
    from . import house_style
    return house_style.fs(width, height)


def plot_OF_sweeps(sweeps, p_c_Pa):
    """Return a Matplotlib figure with four chamber-property panels."""
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 2, figsize=_fs(11, 8), layout="constrained")
    fields = [("T_c_K", "Chamber temperature [K]"),
              ("M_kg_kmol", "Molecular weight [kg/kmol]"),
              ("gamma", "CEA equilibrium isentropic exponent [–]"),
              ("c_star_m_s", "Characteristic velocity c* [m/s]")]
    for ax, (field, label) in zip(axes.flat, fields):
        for name, sweep in sweeps.items():
            ax.plot(sweep.OF, getattr(sweep, field), label=name, linewidth=2)
        ax.set(xlabel="Oxidizer/fuel mass ratio [–]", ylabel=label)
        ax.grid(alpha=0.25)
    axes[0, 0].legend(frameon=False)
    fig.suptitle(f"Equilibrium combustion at {p_c_Pa / 1e6:g} MPa\n"
                 "RocketCEA · default liquid reactant cards · ideal chamber", fontsize="large")
    return fig


def plot_nozzle_performance(gamma, c_star_m_s, p_c_Pa, fixed_eps):
    """Return CF-vs-area and Isp-vs-altitude plots of the Stage 2 model.

    Fixed user-supplied perfect-gas properties; no chemistry or loss fitting.
    Dashed orange segments identify the Summerfield-flagged extrapolation.
    Physics and assumptions are documented in nozzle.py and atmosphere.py.
    """
    import warnings
    import numpy as np
    import matplotlib.pyplot as plt
    from .constants import STANDARD_ATMOSPHERE_PA, SEPARATION_PRESSURE_RATIO
    from .nozzle import (NozzleWarning, mach_from_area_ratio, pressure_ratio,
                         thrust_coefficient, optimal_eps, isp)
    from .atmosphere import ambient_pressure

    ratios = np.geomspace(1, 100, 300)
    heights = np.linspace(0, 50000, 301)
    pressures = np.array([ambient_pressure(h) for h in heights])
    exit_pressures = np.array([p_c_Pa * pressure_ratio(mach_from_area_ratio(e, gamma), gamma)
                              for e in ratios])
    fixed_pe = p_c_Pa * pressure_ratio(mach_from_area_ratio(fixed_eps, gamma), gamma)
    area_flag = exit_pressures < SEPARATION_PRESSURE_RATIO * STANDARD_ATMOSPHERE_PA
    height_flag = fixed_pe < SEPARATION_PRESSURE_RATIO * pressures
    # The flagged segments are explicitly displayed; avoid hundreds of warnings.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", NozzleWarning)
        cf_vac = [thrust_coefficient(gamma, e, p_c_Pa, 0) for e in ratios]
        cf_sl = np.array([thrust_coefficient(gamma, e, p_c_Pa, STANDARD_ATMOSPHERE_PA)
                          for e in ratios])
        isp_alt = np.array([isp(c_star_m_s, thrust_coefficient(gamma, fixed_eps, p_c_Pa, p))
                            for p in pressures])
        vacuum_isp = isp(c_star_m_s, thrust_coefficient(gamma, fixed_eps, p_c_Pa, 0))
        matched = optimal_eps(gamma, p_c_Pa, STANDARD_ATMOSPHERE_PA)
        matched_cf = thrust_coefficient(gamma, matched, p_c_Pa, STANDARD_ATMOSPHERE_PA)

    fig, axes = plt.subplots(1, 2, figsize=_fs(13, 5.5), layout="constrained")
    ax = axes[0]
    ax.plot(ratios, cf_vac, color="#332288", label="Vacuum")
    ax.plot(ratios, np.where(area_flag, np.nan, cf_sl), color="#44AA99", label="Sea level")
    ax.plot(ratios, np.where(area_flag, cf_sl, np.nan), color="#44AA99", linestyle="--",
            label="Likely separation: extrapolation")
    ax.scatter([matched], [matched_cf], color="black", s=28, zorder=3)
    ax.annotate(f"Matched expansion\nε = {matched:.2f}", (matched, matched_cf),
                xytext=(-20, -70), textcoords="offset points", fontsize="small", ha="right",
                arrowprops={"arrowstyle": "->", "color": "0.4"})
    ax.set(xscale="log", xlabel="Exit/throat area ratio ε [–]",
           ylabel="Thrust coefficient CF [–]", title="Area ratio and ambient pressure")
    ax.legend(fontsize="small", loc="lower left", frameon=False)
    ax = axes[1]
    ax.plot(heights / 1000, np.where(height_flag, np.nan, isp_alt), color="#332288",
            label="Attached-flow model")
    ax.plot(heights / 1000, np.where(height_flag, isp_alt, np.nan), color="#44AA99", linestyle="--",
            label="Likely separation: extrapolation")
    ax.axhline(vacuum_isp, color="0.4", linestyle=":", label=f"Vacuum limit: {vacuum_isp:.1f} s")
    ax.set(xlabel="Geopotential height [km]", ylabel="Ideal specific impulse [s]",
           title=f"Fixed nozzle ε = {fixed_eps:g} · U.S. Standard Atmosphere")
    ax.legend(fontsize="small", loc="lower right", frameon=False)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.suptitle(f"Isentropic nozzle · γ = {gamma:g} · pc = {p_c_Pa/1e6:g} MPa · c* = {c_star_m_s:g} m/s\n"
                 "Constant properties; no losses or separated-flow correction", fontsize="large")
    return fig


def plot_contour(design, ax=None):
    """Return a to-scale wall contour with key dimensions annotated.

    Mirrors the inner gas-side wall about the axis, marks segment joints,
    and overlays the 15° reference cone used to define bell length.
    Geometry only; computed in sizing.py.
    """
    import numpy as np
    import matplotlib.pyplot as plt
    from math import radians, tan
    from .constants import REFERENCE_CONE_ANGLE_DEG

    g, mm = design.geometry, 1e3
    if ax is None:
        fig, ax = plt.subplots(figsize=_fs(12, 5.5), layout="constrained")
    else:
        fig = ax.figure
    colors = ["#332288", "#88CCEE", "#AA4499", "#44AA99", "#999933", "#882255"]
    for segment, color in zip(g.segments, colors):
        for sign in (1, -1):
            ax.plot(segment.x_m * mm, sign * segment.r_m * mm, color=color, linewidth=2,
                    label=segment.name if sign == 1 else None)
    joints = [s.x_m[0] for s in g.segments[1:]]
    ax.scatter(np.array(joints) * mm,
               np.interp(joints, g.x_m, g.r_m) * mm, color="black", s=12, zorder=3)
    rt, re, rc = g.D_t_m / 2, g.D_e_m / 2, g.D_c_m / 2
    cone_x = np.array([0, g.L_cone_m])
    cone_r = rt + cone_x * tan(radians(REFERENCE_CONE_ANGLE_DEG))
    ax.plot(cone_x * mm, cone_r * mm, color="0.6", linestyle=":",
            label=f"{REFERENCE_CONE_ANGLE_DEG:g}° reference cone")
    ax.axhline(0, color="0.5", linewidth=0.8, linestyle="-.")

    def vertical(x, r, text):
        ax.annotate("", (x * mm, -r * mm), (x * mm, r * mm),
                    arrowprops={"arrowstyle": "<->", "color": "0.25"})
        ax.text(x * mm, 0, f" {text}", va="center", ha="left", fontsize="small",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 1})

    def horizontal(x0, x1, y, text):
        ax.annotate("", (x0 * mm, y * mm), (x1 * mm, y * mm),
                    arrowprops={"arrowstyle": "<->", "color": "0.25"})
        ax.text((x0 + x1) / 2 * mm, y * mm, text, va="bottom", ha="center", fontsize="small")

    x_start = g.x_m[0]
    vertical(x_start + 0.25 * g.L_cylinder_m, rc, f"Dc = {g.D_c_m*mm:.1f} mm")
    vertical(0, rt, f"Dt = {g.D_t_m*mm:.1f} mm")
    vertical(g.L_nozzle_m, re, f"De = {g.D_e_m*mm:.1f} mm")
    low = -(max(re, rc) * 1.18)
    horizontal(x_start, 0, low, f"Chamber to throat {g.L_chamber_m*mm:.1f} mm")
    horizontal(0, g.L_nozzle_m, low, f"Bell {g.L_nozzle_m*mm:.1f} mm")
    ax.set_aspect("equal")
    ax.set(xlabel="Axial position from throat [mm]", ylabel="Radius [mm]",
           ylim=(low * mm * 1.12, max(re, rc) * mm * 1.45))
    ax.grid(alpha=0.25)
    ax.legend(fontsize="small", loc="upper left", frameon=False, ncol=2)
    r = design.requirements
    ax.set_title(f"{r.propellants} · {r.thrust_N/1e3:g} kN {r.thrust_condition} · "
                 f"pc = {r.p_c_Pa/1e6:g} MPa · O/F = {design.OF:.3f} · ε = {design.eps:.2f}\n"
                 f"L* = {g.L_star_m:.3f} m · {g.L_nozzle_m/g.L_cone_m:.0%} Rao parabolic bell "
                 f"(θn = {g.theta_n_deg:.1f}°, θe = {g.theta_e_deg:.1f}°) · inner wall, to scale",
                 fontsize="large")
    return fig


def plot_heat_flux(design):
    """Return Bartz q(x) overlaid on the wall contour, with Mach and sigma.

    Top: gas-side heat flux (left axis) over the to-scale wall radius (right
    axis), peak marked. Bottom: local Mach and the Bartz sigma correction,
    which show why the peak sits slightly upstream of the throat. Physics is
    in cooling.py; Bartz typically overpredicts the throat peak.
    """
    import matplotlib.pyplot as plt

    p, c, mm = design.cooling.profile, design.cooling, 1e3
    fig, (ax, ax_m) = plt.subplots(2, 1, figsize=_fs(12, 7.5), sharex=True, layout="constrained",
                                   height_ratios=(2.2, 1))
    wall = ax.twinx()
    wall.grid(False)
    ax.tick_params(right=False)
    wall.fill_between(p.x_m * mm, p.r_m * mm, color="0.88", zorder=0)
    wall.plot(p.x_m * mm, p.r_m * mm, color="0.55", linewidth=1)
    wall.set(ylabel="Wall radius [mm]", ylim=(0, p.r_m.max() * mm * 1.6))
    ax.set_zorder(wall.get_zorder() + 1)
    ax.patch.set_visible(False)
    ax.plot(p.x_m * mm, p.q_W_m2 / 1e6, color="#44AA99", linewidth=2, label="q = h_g (T_aw − T_w)")
    ax.scatter([p.x_peak_m * mm], [p.peak_q_W_m2 / 1e6], color="black", zorder=3,
               label=f"Peak {p.peak_q_W_m2/1e6:.1f} MW/m² at x = {p.x_peak_m*mm:+.1f} mm")
    ax.axvline(0, color="0.4", linewidth=0.8, linestyle="--")
    ax.set(ylabel="Gas-side heat flux [MW/m²]", ylim=(0, p.peak_q_W_m2 / 1e6 * 1.25))
    text = [f"T_w = {p.T_w_K:.0f} K (assumed)", f"Heat load Q = {c.heat_load_W/1e6:.2f} MW"]
    if c.coolant is not None:
        text += [f"{c.coolant.coolant} capacity = {c.coolant.capacity_W/1e6:.2f} MW "
                 f"(outlet {c.coolant.T_out_K:.0f} K)", f"Capacity / load = {c.capacity_ratio:.2f}"]
    else:
        text.append("Coolant capacity: not available")
    ax.text(0.99, 0.97, "\n".join(text), transform=ax.transAxes, ha="right", va="top", fontsize="small",
            bbox={"facecolor": "white", "edgecolor": "0.7", "alpha": 0.9})
    ax.legend(fontsize="small", frameon=False, loc="upper left")
    ax_m.plot(p.x_m * mm, p.mach, color="#332288", label="Mach (1D, constant γ)")
    ax_m.plot(p.x_m * mm, p.sigma, color="#882255", label="Bartz σ")
    ax_m.axvline(0, color="0.4", linewidth=0.8, linestyle="--")
    ax_m.set(xlabel="Axial position from throat [mm]", ylabel="Mach, σ")
    ax_m.legend(fontsize="small", frameon=False, loc="upper left")
    for a in (ax, ax_m):
        a.grid(alpha=0.25)
    r = design.requirements
    fig.suptitle(f"Stage 5 Bartz heat flux · {r.propellants} · pc = {r.p_c_Pa/1e6:g} MPa · "
                 f"O/F = {design.OF:.3f} · frozen chamber properties\n"
                 "Bartz typically overpredicts throat heat flux; capacity ratio is an upper bound",
                 fontsize="large")
    return fig


def plot_validation(predictions, target_percent):
    """Return predicted-vs-published vacuum Isp with the frozen–shifting band.

    Left: parity plot; each engine's vertical bar spans ideal frozen to
    ideal shifting, the dot is the delivered prediction. Right: percent error
    of frozen, shifting and delivered against each engine's target band.
    Illustrative engines (no target) are hatched and their O/F band is drawn
    as a range. Computation is in validation/run_validation.py.
    """
    import numpy as np
    import matplotlib.pyplot as plt

    fig, (ax, ax_e) = plt.subplots(1, 2, figsize=_fs(13, 5.8), layout="constrained",
                                   width_ratios=(1.1, 1))
    colors = ["#332288", "#AA4499", "#44AA99"]
    published = [p.engine.isp_vac_s for p in predictions]
    low, high = min(published) - 25, max(published) + 30
    ax.plot([low, high], [low, high], color="0.5", linestyle="--", linewidth=1, label="Predicted = published")
    for p, color in zip(predictions, colors):
        x = p.engine.isp_vac_s
        ax.vlines(x, p.isp_range("frozen")[0], p.isp_range("shifting")[1], color=color,
                  linewidth=8, alpha=0.35)
        d_lo, d_hi = p.isp_range("delivered")
        name = p.engine.name + (" (illustrative)" if p.engine.illustrative else "")
        value = f"{d_lo:.1f}" if d_lo == d_hi else f"{d_lo:.1f}–{d_hi:.1f}"
        ax.errorbar([x], [(d_lo + d_hi) / 2], yerr=[[(d_hi - d_lo) / 2]], fmt="o", color=color,
                    capsize=4, zorder=3, markersize=6, label=f"{name}: delivered {value} s")
        if p.engine.illustrative:  # low-Isp engine: room only below the predicted = published line
            ax.annotate(name, (x, (d_lo + d_hi) / 2), xytext=(10, -12),
                        textcoords="offset points", fontsize="small", ha="left", va="top")
        else:
            ax.annotate(name, (x, p.isp_range("shifting")[1]), xytext=(-8, 0),
                        textcoords="offset points", fontsize="small", ha="right", va="center")
    ax.set(xlim=(low, high), ylim=(low, high), xlabel="Published vacuum Isp [s]",
           ylabel="Predicted vacuum Isp [s]",
           title="Bars: ideal frozen → ideal shifting\ndots: delivered (λ, η_c*, η_CF)")
    ax.set_aspect("equal")
    ax.legend(fontsize="small", frameon=False, loc="upper left")

    xs = np.arange(len(predictions))
    labelled = False
    for i, p in enumerate(predictions):
        if p.engine.name in target_percent:
            band = target_percent[p.engine.name]
            ax_e.fill_between([i - 0.4, i + 0.4], -band, band, color="#882255", alpha=0.15,
                              label=None if labelled else "Target band (spec)")
            labelled = True
    for offset, key, label, color in ((-0.22, "frozen", "Ideal frozen", "#A6CEE3"),
                                      (0.0, "shifting", "Ideal shifting", "#332288"),
                                      (0.22, "delivered", "Delivered", "#999933")):
        for i, p in enumerate(predictions):
            lo, hi = (p.error_percent(v, p.engine.isp_vac_s) for v in p.isp_range(key))
            mid = (lo + hi) / 2
            ax_e.bar(i + offset, mid, width=0.2, color=color, label=label if i == 0 else None,
                     hatch="//" if p.engine.illustrative else None, edgecolor="white", linewidth=0)
            if hi > lo:
                ax_e.errorbar(i + offset, mid, yerr=(hi - lo) / 2, color="0.2", capsize=3, linewidth=1)
            if key == "delivered":
                text = f"{mid:+.2f}%" if hi == lo else f"{lo:+.1f} to\n{hi:+.1f}%"
                top = hi if mid >= 0 else lo
                ax_e.text(i + offset, top + (0.25 if mid >= 0 else -0.25), text, ha="center",
                          va="bottom" if mid >= 0 else "top", fontsize="small")
    ax_e.axhline(0, color="0.3", linewidth=0.8)
    ax_e.set_xticks(xs, [f"{p.engine.name}\n{p.engine.cycle}"
                         + ("\nillustrative, not pass/fail" if p.engine.illustrative else "")
                         for p in predictions], fontsize="small")
    ax_e.set(ylabel="Error vs published vacuum Isp [%]", title="Error by model")
    ax_e.legend(fontsize="small", frameon=False, loc="upper left")
    for a in (ax, ax_e):
        a.grid(alpha=0.25)
    fig.suptitle("Stage 6 validation · CEA at published p_c, O/F, ε · η_c* = η_CF = 0.98 assumed\n"
                 "Merlin 1D is illustrative: secondary data, O/F unsourced, shown over O/F 2.3–2.4",
                 fontsize="large")
    return fig


def plot_losses(design):
    """Return divergence-chart and vacuum-Isp loss-breakdown plots.

    Left: digitized SP-125 Fig.4-12 bell lambda and the conical relation
    lambda=(1+cos a)/2 at equal length, Lf=tan15°/tan a. Right: ideal
    shifting vacuum Isp reduced by lambda, eta_CF and eta_c* in turn, with
    ideal frozen Isp for comparison. Physics is in losses.py.
    """
    import numpy as np
    import matplotlib.pyplot as plt
    from math import atan, degrees, radians, tan
    from .constants import (BELL_DIVERGENCE_AREA_RATIOS, BELL_DIVERGENCE_FRACTIONS,
                            BELL_DIVERGENCE_PERCENT, G0_M_S2, REFERENCE_CONE_ANGLE_DEG)
    from .losses import conical_divergence_factor

    fig, axes = plt.subplots(1, 2, figsize=_fs(13, 5.5), layout="constrained")
    ax = axes[0]
    styles = [("#88CCEE", "o"), ("#44AA99", "s"), ("#332288", "^"), ("#AA4499", "D")]
    for eps, row, (color, marker) in zip(BELL_DIVERGENCE_AREA_RATIOS, BELL_DIVERGENCE_PERCENT, styles):
        ax.plot(np.array(BELL_DIVERGENCE_FRACTIONS) * 100, row, "-", marker=marker, color=color,
                markersize=4, label=f"Bell, ε = {eps:g} (digitized)")
    fractions = np.linspace(0.55, 1.0, 100)
    cone = [100 * conical_divergence_factor(degrees(atan(tan(radians(REFERENCE_CONE_ANGLE_DEG)) / f)))
            for f in fractions]
    ax.plot(fractions * 100, cone, color="#882255", label="Cone, (1+cos α)/2 at equal length")
    r = design.requirements
    ax.scatter([r.bell_fraction * 100], [design.divergence_factor * 100], color="black",
               zorder=3, label=f"This design: λ = {design.divergence_factor:.4f}")
    ax.set(xlabel="Length relative to 15° cone [%]", ylabel="Thrust efficiency λ [% of ideal CF]",
           title="Divergence loss · NASA SP-125 Fig. 4-12")
    ax.legend(fontsize="small", frameon=False, loc="lower right")

    ax = axes[1]
    ideal, delivered = design.ideal, design.delivered
    eps, pc = design.eps, r.p_c_Pa
    pressure = eps * ideal.p_e_Pa / pc
    momentum = ideal.CF_vac - pressure
    after_lambda = ideal.c_star_m_s * (design.divergence_factor * momentum + pressure) / G0_M_S2
    steps = [("Ideal\nshifting", ideal.Isp_vac_s),
             (f"× λ\n{design.divergence_factor:.4f}", after_lambda),
             (f"× η_CF\n{r.eta_CF:.3f}", after_lambda * r.eta_CF),
             (f"× η_c*\n{r.eta_c_star:.3f}", delivered.Isp_vac_s)]
    values = [v for _, v in steps]
    ax.bar(range(4), values, color=["#332288", "#88CCEE", "#88CCEE", "#882255"], width=0.6)
    for i, v in enumerate(values):
        ax.text(i, v + 0.4, f"{v:.1f} s", ha="center", fontsize="small", zorder=4,
                bbox={"facecolor": "white", "edgecolor": "none", "pad": 1})
    ax.axhline(design.ideal_frozen.Isp_vac_s, color="#44AA99", linestyle="--",
               label=f"Ideal frozen: {design.ideal_frozen.Isp_vac_s:.1f} s")
    ax.set_xticks(range(4), [k for k, _ in steps])
    low = min(values + [design.ideal_frozen.Isp_vac_s])
    ax.set(ylim=(low - 12, max(values) + 4), ylabel="Vacuum specific impulse [s]",
           title=f"{r.propellants} · ε = {eps:.2f} · O/F = {design.OF:.3f}")
    ax.legend(fontsize="small", frameon=False, loc="upper right")
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.suptitle("Stage 4 losses: delivered = η_c* · η_CF · (λ applied to momentum CF)\n"
                 "Efficiencies are documented assumptions, not measured values", fontsize="large")
    return fig
