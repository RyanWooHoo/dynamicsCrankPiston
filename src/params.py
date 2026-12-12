"""System parameters for a single cylinder of a 3.0 L V10 race engine (88 x 49 mm).

All SI units.  Values marked [given] come from the designer's CAD / measurements;
values marked [CAD] are computed from the STEP files by mass_properties.py;
values marked [assumed] are engineering assumptions documented in the README.
"""
import json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_mp_file = os.path.join(HERE, "..", "results", "mass_properties.json")

# ---------------------------------------------------------------- geometry [given]
BORE = 0.088
STROKE = 0.049
R = STROKE / 2            # crank radius r
L = 0.120                 # con-rod centre-to-centre length l
LAM = R / L               # lambda = r/l
A_PISTON = np.pi * BORE**2 / 4
V_DISP = A_PISTON * STROKE

# ---------------------------------------------------------------- masses [given]
M_PISTON = 0.35778        # piston + pin (+ rings/clips as modelled)
M_ROD = 0.325842          # rod + cap + big-end shells + bolts
L_G = 0.037256            # rod COM distance from big-end centre
M_CRANK = 0.435922        # representative crank section, no counterweight
E_CRANK = 0.00942         # crank COM offset from main axis, toward crank-pin

# ---------------------------------------------------------------- inertias [CAD]
def _cad_value(key, default):
    try:
        with open(_mp_file) as f:
            return json.load(f)["derived"][key]
    except (FileNotFoundError, KeyError):
        return default

I_ROD_G = _cad_value("rod_Izz_about_com_kgm2", 8.394e-4)       # rod about its COM, z-axis
I_CRANK_O = _cad_value("crank_Izz_about_main_kgm2", 2.544e-4)  # crank section about main axis

# ---------------------------------------------------------------- operating point
RPM = 14000.0
OMEGA = RPM * 2 * np.pi / 60
G = 9.81                  # gravity acts along -y (engine upright)

# ---------------------------------------------------------------- gas model [assumed]
CR = 13.5                 # geometric compression ratio
P_INTAKE = 1.05e5         # mean intake-stroke pressure (mild ram effect)
P_EXHAUST = 1.15e5        # mean exhaust-stroke back pressure
P_CRANKCASE = 1.0e5       # pressure under the piston
VOL_EFF = 1.10            # trapped-charge volumetric efficiency at 14 000 rpm
AFR = 12.8                # rich, power mixture
LHV = 44.0e6              # J/kg gasoline
ETA_HEAT = 0.64           # fraction of fuel energy released into the gas (comb. eff x (1-wall loss))
SOC_DEG = -22.0           # start of combustion, deg ATDC
BURN_DEG = 52.0           # 0-100 % burn duration
WIEBE_A, WIEBE_M = 5.0, 2.0
EVO_DEG = 125.0           # exhaust valve opening (blowdown starts), deg ATDC
BLOWDOWN_END_DEG = 215.0

# ---------------------------------------------------------------- counterweight hardware [assumed]
CW_DENSITY = 17500.0      # tungsten heavy alloy (W-Ni-Fe, ~92.5 % W)
CW_R_IN = 0.033           # sector inner radius = end of the web tail (web reaches 32 mm past main axis)
CW_R_OUT = 0.062          # sector outer radius (>=15 mm clear of piston skirt at BDC)
CW_HALF_ANGLE = np.deg2rad(70.0)
CW_MAX_THICK = 0.015      # axial space available = web band z = 10..25 mm in CAD (keeps CW out of the rod plane)
CW_Z_CENTRE = 0.0175      # CAD z of the web mid-plane


def two_mass_split():
    """Classic equivalent two-mass split of the con-rod (static equivalence only)."""
    m_rot = M_ROD * (L - L_G) / L
    m_rec = M_ROD * L_G / L
    return m_rot, m_rec


def summary():
    m_rot, m_rec = two_mass_split()
    return {
        "bore_mm": BORE * 1e3, "stroke_mm": STROKE * 1e3, "rod_mm": L * 1e3,
        "lambda": LAM, "displacement_cc": V_DISP * 1e6,
        "omega_rad_s": OMEGA, "mean_piston_speed_m_s": 2 * STROKE * RPM / 60,
        "rod_rotating_mass_kg": m_rot, "rod_reciprocating_mass_kg": m_rec,
        "I_rod_G": I_ROD_G, "I_rod_two_mass": M_ROD * L_G * (L - L_G),
        "I_crank_O": I_CRANK_O,
    }


if __name__ == "__main__":
    for k, v in summary().items():
        print(f"{k:28s} {v:.6g}")
