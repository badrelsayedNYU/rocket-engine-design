"""SI constants and explicitly unimplemented empirical inputs."""

# Conventional standard gravity, not local gravitational acceleration.
# NIST: https://physics.nist.gov/cgi-bin/cuu/Value?gn
G0_M_S2 = 9.80665

# Molar gas constant, rounded as specified in docs/spec/02_STAGES.md.
# NIST: https://physics.nist.gov/cgi-bin/cuu/Value?r
# Use molecular weight in kg/kmol with this value, not kg/mol.
R_U_J_KMOL_K = 8314.462618

# Empirical values remain unset until their stage and source are verified.
# Summerfield screening default; theory section 2. NASA TM-77396, eq. (7).
# https://ntrs.nasa.gov/api/citations/19840011402/downloads/19840011402.pdf
# The original 0.4 guideline is limited; this is not a precise separation model.
SEPARATION_PRESSURE_RATIO = 0.4
# NASA SP-125, 2nd ed., Table 4-1, printed p.87 (PDF p.96):
# LOX/LH2 with LIQUID injection 30–40 in; LOX/RP-1 40–50 in.
# Defaults are the interval midpoints, not measured optimum values.
# https://ntrs.nasa.gov/api/citations/19710019929/downloads/19710019929.pdf
CHARACTERISTIC_LENGTH_M = {"LOX/LH2": 35 * 0.0254,
                           "LOX/RP-1": 45 * 0.0254,
                           "LOX/CH4": 1.1}
# Methane 1.1 m is the midpoint of the SPEC ASSUMPTION 0.9–1.3 m;
# it is not a verified literature recommendation or stability guarantee.
CHARACTERISTIC_LENGTH_SOURCE = {
    "LOX/LH2": "NASA SP-125 Table 4-1, liquid hydrogen injection; midpoint",
    "LOX/RP-1": "NASA SP-125 Table 4-1; midpoint",
    "LOX/CH4": "Assumption: spec range 0.9–1.3 m; midpoint (not validated)",
}

# Original manual digitization for this project from NASA SP-125 Fig.4-14,
# printed p.91 (PDF p.100). Source image is retained under docs/references/.
# Read to nearest 0.5 degree, estimated reading uncertainty +/-0.5 degree;
# this is NOT an uncertainty bound on the underlying design approximation.
# Rows are (theta_n degrees, theta_e degrees) at RAO_AREA_RATIOS.
# Interpolate linearly in area ratio and bell fraction; do not extrapolate.
RAO_AREA_RATIOS = (5., 10., 15., 20., 30., 40., 50.)
RAO_ANGLE_TABLE = {
    0.6: ((28.5,32.,34.,35.5,37.5,38.5,39.), (20.,17.,15.5,14.5,13.5,13.,13.)),
    0.7: ((25.5,28.5,30.5,31.5,33.,34.,35.), (16.5,13.5,12.,11.5,10.5,10.,10.)),
    0.8: ((23.5,26.,28.,29.,30.5,31.5,32.5), (13.5,11.,9.5,9.,8.5,8.,8.)),
    0.9: ((21.5,24.,26.,27.,28.5,30.,31.), (10.5,8.5,7.5,7.,6.5,6.5,6.5)),
    1.0: ((20.5,22.5,24.5,26.,27.5,29.,29.5), (8.5,7.,5.5,5.,5.,5.,5.)),
}
# NASA SP-125 Fig.4-13: upstream and downstream throat curvature radii / Rt.
UPSTREAM_THROAT_RADIUS_RATIO = 1.5
DOWNSTREAM_THROAT_RADIUS_RATIO = 0.382
# Analyst-selected chamber fillet, contraction and convergence angle.
# Fillet closes the cylinder-to-cone joint with continuous slope.
CHAMBER_FILLET_RADIUS_RATIO = 0.5
DEFAULT_CONTRACTION_RATIO = 4.0
DEFAULT_CONVERGENCE_ANGLE_DEG = 30.0
DEFAULT_BELL_FRACTION = 0.8
REFERENCE_CONE_ANGLE_DEG = 15.0
# Stage 4 efficiencies: ASSUMPTIONS, not measured values; override per design.
# eta_c* = c*_actual/c*_ideal. Spec default 0.98 (theory section 4, typical
# 0.96–0.99); NASA SP-125 sample calc. 4-1 (PDF p.94) uses 0.975 for LOX/RP-1.
COMBUSTION_EFFICIENCY = 0.98
# eta_CF beyond divergence (boundary layer, kinetics). Midpoint of the
# spec's 0.97–0.99. Divergence is applied separately through lambda.
NOZZLE_EFFICIENCY = 0.98
# Original digitization for this project of NASA SP-125 Fig.4-12, printed
# p.91 (PDF p.100): bell-nozzle thrust efficiency lambda, percent of ideal CF.
# Curve centres located from pixels of a 600-dpi render, calibrated to the
# printed gridlines; reading uncertainty about +/-0.05 percentage points.
# Calibration check: the chart's 15° conical point reads 98.28 %, versus
# (1+cos 15°)/2 = 98.30 % (SP-125 eq. 4-8). Source image retained in
# docs/references/sp125_figure4-12.png. Curves merge above ~85% length.
# Interpolate linearly; do not extrapolate outside 10<=eps<=40, 0.6<=Lf<=1.
BELL_DIVERGENCE_AREA_RATIOS = (10., 20., 30., 40.)
BELL_DIVERGENCE_FRACTIONS = (0.6, 0.7, 0.8, 0.9, 1.0)
BELL_DIVERGENCE_PERCENT = (  # rows: area ratio; columns: bell fraction
    (96.26, 97.58, 98.55, 99.05, 99.16),
    (96.73, 98.00, 98.71, 99.05, 99.16),
    (97.17, 98.18, 98.81, 99.05, 99.16),
    (97.27, 98.24, 98.81, 99.05, 99.16),
)
# Stage 5: Bartz, D. R., "A Simple Equation for Rapid Estimation of Rocket
# Nozzle Convective Heat Transfer Coefficients," Jet Propulsion 27(1), 1957.
# Unit check: with p_c/c* = throat mass flux G, Bartz's group equals
# (k/D_t)·0.026·Re^0.8·Pr^0.4, so 0.026 is dimensionless in consistent SI
# (the original's g term is 1). tests/test_cooling.py verifies this identity.
BARTZ_COEFFICIENT = 0.026
# ASSUMPTION, not a measured value: gas-side wall temperature for a
# copper-alloy liner, theory section 5 default (~800 K). Override per design.
WALL_TEMPERATURE_K = 800.0
# Heuristic peak-heat-flux warning band from theory section 6 ("tens of MW/m²,
# up to roughly 100+ for RS-25-class"); this project's reading, not a limit.
HEAT_FLUX_SANITY_W_M2 = (1e7, 2e8)
# Coolant inlet temperatures equal the RocketCEA reactant cards used by
# thermo.py (H2(L) t(k)=20.27, CH4(L) t(k)=111.66, RP-1 t(k)=298.15), so the
# coolant and the combustion energy balance start from the same state.
# tests/test_cooling.py checks them against the installed cards.
COOLANT_INLET_T_K = {"LOX/LH2": 20.27, "LOX/CH4": 111.66, "LOX/RP-1": 298.15}
# CoolProp fluids. Stored LH2 near 20 K is essentially parahydrogen; CoolProp
# "Hydrogen" is normal (75 % ortho) and gives a 4.5 % smaller 20->800 K
# enthalpy rise. ParaHydrogen 20->800 K at 10 MPa matches the NIST WebBook
# (Leachman et al. 2009 EOS) to 0.01 kJ/kg. Methane: Setzmann & Wagner (1991)
# EOS, also NIST's. https://webbook.nist.gov/chemistry/fluid/
COOLPROP_FLUID = {"LOX/LH2": "ParaHydrogen", "LOX/CH4": "Methane"}
# Setzmann & Wagner, J. Phys. Chem. Ref. Data 20(6), 1991: methane EOS valid
# to 625 K. Coolant states above this are extrapolation and are not used.
METHANE_EOS_T_MAX_K = 625.0
# RP-1 thermal decomposition: substantial deposits at wall temperatures of
# 600–800 K, peak near 700 K (Roback, Szetela & Spadaccini, NASA CR-165405,
# 1981, abstract; https://ntrs.nasa.gov/citations/19810021741). NIST
# NISTIR 6646 (2007), p.69: "a decomposition limit (near 600 K)". These are
# WALL temperatures; capping the bulk outlet here is an upper bound.
RP1_DECOMPOSITION_LIMIT_K = 600.0
# RP-1 is not in CoolProp. Primary c_p data: Abdulagatov & Azizov, Fuel 90
# (2011) 563, 293–671 K to 60 MPa, +/-2 % below 573 K (also cited by
# NISTIR 6646 §5). Their tabulated values could not be accessed for this
# project, so no constant is set: supply coolant_cp_J_kg_K per design.
RP1_CP_J_KG_K: float | None = None

# Standard atmosphere by definition (NIST SP 811, Appendix B.8).
# https://www.nist.gov/pml/special-publication-811/nist-guide-si-appendix-b-conversion-factors/nist-guide-si-appendix-b8
STANDARD_ATMOSPHERE_PA = 101325.0

# Exact conversions for published engine data (NIST SP 811 Appendix B.8):
# 1 lbf = 4.4482216152605 N (exact); 1 psi = 6894.757293168 Pa (from exact lbf, in).
LBF_TO_N = 4.4482216152605
PSI_TO_PA = 6894.757293168
# Stage 6 divergence ASSUMPTION for nozzles outside SP-125 Fig.4-12 (RS-25,
# RL10B-2) where no lambda is published: midpoint of the 0.985–0.995 sweep.
VALIDATION_DIVERGENCE_ASSUMED = 0.99
VALIDATION_DIVERGENCE_SWEEP = (0.985, 0.99, 0.995)

# Exact dimensional conversions at the RocketCEA boundary:
# 1 P = 0.1 Pa s; 1 millipoise = 1e-4 Pa s.
# 1 thermochemical cal = 4.184 J; 1 mcal/(cm s K) = 0.4184 W/(m K).
# Reference: NIST SP 811 Appendix B.8 (poise, calorie).
MILLIPOISE_TO_PA_S = 1e-4
MCAL_CM_S_K_TO_W_M_K = 0.4184

# Nominal equilibrium sanity bands from docs/spec/01_THEORY.md section 6.
# These are heuristic warning bands, not universal physical bounds.
C_STAR_SANITY_M_S = {
    "LOX/LH2": (2300.0, 2400.0),
    "LOX/RP-1": (1750.0, 1850.0),
    "LOX/CH4": (1800.0, 1900.0),
}
GAMMA_SANITY = (1.13, 1.25)

# Analyst-selected numerical search domains, not measured engine values.
# Override with optimal_OF(..., OF_bounds=(low, high)) when needed.
DEFAULT_OF_BOUNDS = {"LOX/LH2": (2.0, 8.0), "LOX/RP-1": (1.5, 3.5),
                     "LOX/CH4": (2.0, 4.5)}
# Computational exit station; chamber/throat properties are independent of it.
CEA_DEFAULT_EPS = 40.0

# CEA transport Cp uses thermochemical cal/(g K), not IT Btu/(lbm R).
# RocketCEA std_examples.html, Transport Properties; NIST SP 811.
CAL_G_K_TO_J_KG_K = 4184.0

# U.S. Standard Atmosphere 1976, NASA/TM-2005-213659 Appendix A, Table A1.
# https://ntrs.nasa.gov/api/citations/20050207438/downloads/20050207438.pdf
# Retain the atmosphere model's historical gas constant for reproducibility.
ATMOSPHERE_R_J_KG_K = 8314.32 / 28.9644
ATMOSPHERE_T0_K = 288.15
# (upper geopotential height [m], temperature lapse rate [K/m]); 0–51 km.
ATMOSPHERE_LAYERS = ((11000.0, -0.0065), (20000.0, 0.0),
                     (32000.0, 0.001), (47000.0, 0.0028), (51000.0, 0.0))

# ---- Hardware build (hardware.py): wall, channels, jacket, injector, feed ----
# Liner: GRCop-84 (Cu-8Cr-4Nb). Ellis, NASA/TM-2005-213566, p.9: thermal
# conductivity "between 305 and 320 W/m·K ... over the operating temperature
# range of an MCC liner"; the midpoint is used.
# https://ntrs.nasa.gov/api/citations/20050123582/downloads/20050123582.pdf
LINER_CONDUCTIVITY_W_M_K = 312.5
# Same report, Table II: 0.2 % yield of as-rolled GRCop-84 plate, 226 MPa at
# room temperature (taken as 293.15 K) and 108 MPa at 538 °C. Only these two
# points are tabulated; interpolate linearly between them, never beyond.
LINER_YIELD_POINTS_K_PA = ((293.15, 226e6), (811.15, 108e6))
# Jacket and LOX dome: INCONEL alloy 718, annealed and aged. Special Metals
# technical bulletin (AMS 5596 minimum): 0.2 % yield 150 ksi at room
# temperature. The jacket runs at coolant temperature, so no derating is applied.
# https://www.specialmetals.com/documents/technical-bulletins/inconel/inconel-alloy-718.pdf
JACKET_YIELD_PA = 150e3 * PSI_TO_PA
# Milled-channel fabrication criteria, Wadel, NASA TM-107473 (AIAA-97-2913),
# p.4: channel width and land width > 0.051 cm, channel height < 0.51 cm,
# aspect ratio < 8. https://ntrs.nasa.gov/api/citations/19970024873/downloads/19970024873.pdf
CHANNEL_MIN_WIDTH_M = 0.51e-3
LAND_MIN_WIDTH_M = 0.51e-3
CHANNEL_MAX_HEIGHT_M = 5.1e-3
CHANNEL_MAX_ASPECT_RATIO = 8.0
# RP-1 liquid density: NISTIR 6646 Table 8, 799.0 kg/m³ at 23.3 °C and 83 kPa
# (±0.10 %). Used as incompressible; heating in the jacket is neglected.
RP1_DENSITY_KG_M3 = 799.0
# RocketCEA LOX reactant card: O2(L) t(k)=90.18 (checked in tests/test_hardware.py).
LOX_INLET_T_K = 90.18
# ASSUMPTIONS (no verified source; user inputs with these defaults):
# safety factor on yield; minimum gauges; throat channel and land width
# (twice the Wadel minimum); throat channel aspect ratio; coolant inlet
# pressure and injector pressure drop as fractions of p_c (a 15–20 % injector
# drop is a common rule of thumb); orifice discharge coefficient; feed-line
# velocity; LOX post wall.
HARDWARE_SAFETY_FACTOR = 1.5
MIN_HOT_WALL_M = 0.7e-3
MIN_JACKET_M = 1.0e-3
THROAT_CHANNEL_WIDTH_M = 1.0e-3
THROAT_LAND_WIDTH_M = 1.0e-3
THROAT_CHANNEL_ASPECT_RATIO = 3.0
COOLANT_PRESSURE_RATIO = 1.5
INJECTOR_DP_FRACTION = 0.20
ORIFICE_DISCHARGE_COEFFICIENT = 0.7
LOX_ORIFICE_DIAMETER_M = 2.0e-3
LOX_POST_WALL_M = 0.5e-3
FEED_VELOCITY_M_S = 10.0
# Injector elements must sit at least this many outer diameters apart.
ELEMENT_SPACING_RATIO = 1.25

# ---- Gas-generator cycle (cycle.py) ----
# ASSUMPTIONS (no verified source; user inputs with these defaults): pump inlet
# (tank) pressure, pump and turbine efficiencies, turbine inlet temperature and
# pressure ratio, feed-line loss as a fraction of p_c, shaft speed, pump head
# coefficient psi = g·H/u_tip², exhaust nozzle area ratio and duct Mach number.
PUMP_INLET_PRESSURE_PA = 0.3e6
PUMP_EFFICIENCY = 0.65
TURBINE_EFFICIENCY = 0.60
TURBINE_INLET_T_K = 1000.0
TURBINE_PRESSURE_RATIO = 20.0
LINE_LOSS_FRACTION = 0.05
SHAFT_SPEED_RPM = 30000.0
PUMP_HEAD_COEFFICIENT = 0.5
GG_EXHAUST_AREA_RATIO = 4.0
EXHAUST_DUCT_MACH = 0.3
# Fuel-rich O/F search range for the gas generator; numerical bounds inside
# which RocketCEA converges for each pair, not engine data.
GG_OF_BOUNDS = {"LOX/LH2": (0.5, 2.0), "LOX/RP-1": (0.1, 1.0), "LOX/CH4": (0.25, 1.0)}
