"""Sample in-cylinder pressure for a 4-stroke race engine at 14 000 rpm.

Single-zone first-law model over the closed part of the cycle with a Wiebe burn:
    dp/dθ = -γ p/V dV/dθ + (γ-1)/V dQ/dθ ,     x_b(θ) = 1 - exp[-a((θ-θ0)/Δθ)^(m+1)]
Open part: blowdown blend after EVO, constant exhaust back-pressure, constant intake pressure.
Cycle angle 0 deg = firing TDC, period 720 deg.
"""
import numpy as np
import params as P


def volume(theta):
    """Cylinder volume (m^3) at crank angle theta (rad, 0 = TDC)."""
    Vc = P.V_DISP / (P.CR - 1)
    s = np.sin(theta)
    x = P.R * (1 - np.cos(theta)) + P.L * (1 - np.sqrt(1 - (P.LAM * s) ** 2))
    return Vc + P.A_PISTON * x


def wiebe(theta_deg):
    u = np.clip((theta_deg - P.SOC_DEG) / P.BURN_DEG, 0, None)
    return 1 - np.exp(-P.WIEBE_A * u ** (P.WIEBE_M + 1))


def heat_input():
    rho_air = P.P_INTAKE / (287.0 * 320.0)          # intake air at ~320 K
    m_air = rho_air * P.V_DISP * P.VOL_EFF
    return P.ETA_HEAT * m_air / P.AFR * P.LHV


def build_cycle(dth_deg=0.1):
    th = np.arange(-180.0, 540.0, dth_deg)          # BDC (start compression) ... BDC (end intake)
    p = np.empty_like(th)
    Q = heat_input()
    p[0] = P.P_INTAKE
    closed = th <= 180.0
    idx = np.where(closed)[0]
    for i in idx[1:]:
        t0, t1 = np.deg2rad(th[i - 1]), np.deg2rad(th[i])
        V0, V1 = volume(t0), volume(t1)
        xb0, xb1 = wiebe(th[i - 1]), wiebe(th[i])
        gam = 1.37 - 0.09 * xb0
        Vm = 0.5 * (V0 + V1)
        # semi-implicit step of the first-law ODE
        p[i] = (p[i - 1] * (1 - 0.5 * gam * (V1 - V0) / Vm) + (gam - 1) / Vm * Q * (xb1 - xb0)) \
               / (1 + 0.5 * gam * (V1 - V0) / Vm)
    # open cycle
    p_closed_ext = p.copy()
    # extend closed-cycle expansion past BDC with the same polytrope for the blowdown blend
    i180 = idx[-1]
    for i in range(i180 + 1, len(th)):
        p_closed_ext[i] = p[i180] * (volume(np.deg2rad(180.0)) / volume(np.deg2rad(th[i]))) ** 1.28
    w = np.clip((th - P.EVO_DEG) / (P.BLOWDOWN_END_DEG - P.EVO_DEG), 0, 1)
    w = w * w * (3 - 2 * w)                          # smoothstep
    p_open = np.where(th < 360.0, P.P_EXHAUST, P.P_INTAKE)
    # smooth exhaust->intake transition through valve overlap (340..380 deg)
    wo = np.clip((th - 340.0) / 40.0, 0, 1); wo = wo * wo * (3 - 2 * wo)
    p_open = (1 - wo) * P.P_EXHAUST + wo * P.P_INTAKE
    p_full = np.where(th < P.EVO_DEG, p_closed_ext, (1 - w) * p_closed_ext + w * p_open)
    # wrap to 0..720 with 0 = firing TDC
    th_w = np.mod(th, 720.0)
    order = np.argsort(th_w)
    return th_w[order], p_full[order]


_TH, _P = build_cycle()


def pressure(theta_cycle):
    """Absolute cylinder pressure (Pa) at cycle angle (rad, 0 = firing TDC, period 4π)."""
    d = np.mod(np.rad2deg(theta_cycle), 720.0)
    return np.interp(d, _TH, _P, period=720.0)


def gas_force(theta_cycle):
    """Net gas force on the piston crown (N), positive = pushing piston toward the crank."""
    return (pressure(theta_cycle) - P.P_CRANKCASE) * P.A_PISTON


def cycle_metrics():
    th = np.deg2rad(_TH); p = _P
    V = volume(th)
    W = np.trapezoid(p, V) if hasattr(np, "trapezoid") else np.trapz(p, V)
    # integrate in angle order -> closed loop integral
    i = np.argmax(p)
    return dict(p_max_bar=p.max() / 1e5, theta_pmax_deg=_TH[i], imep_bar=W / P.V_DISP / 1e5,
                work_J=W, Q_released_J=heat_input(),
                eta_indicated_fuel=W / (heat_input() / P.ETA_HEAT),
                indicated_power_per_cyl_kW=W * P.RPM / 120 / 1e3)


if __name__ == "__main__":
    print(cycle_metrics())
