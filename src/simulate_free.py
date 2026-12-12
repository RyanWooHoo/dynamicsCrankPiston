"""Free (non-prescribed) crank motion: one-DOF equation of motion from Lagrange's equations.

    J(θ) θ̈ + ½ J'(θ) θ̇² = Q_gas(θ) + Q_grav(θ) − T_load
    Q_gas = −F_g(θ) · dy_P/dθ   (generalised force of gas on the piston)

J(θ) is the configuration-dependent inertia of crank + rod + piston (dynamics.equivalent_inertia)
plus J_ext, a lumped inertia representing this cylinder's share of the clutch/driveline.
T_load is set to the cycle-mean indicated torque so the engine holds ~14 000 rpm.
"""
import numpy as np
from scipy.integrate import solve_ivp
import params as P
from kinematics import points
from pressure import gas_force
from dynamics import equivalent_inertia

J_EXT = 5.0e-4   # kg m^2  [assumed] per-cylinder share of clutch + gear train


def mean_gas_torque():
    th = np.linspace(0, 4 * np.pi, 7201)
    k = points(th, 1.0)
    Q = -gas_force(th) * k["vP"][..., 1]
    return np.trapezoid(Q, th) / (4 * np.pi)


def rhs_factory(cw=None, gas=True, T_load=None, J_ext=J_EXT, gravity=True, n_tab=28801):
    """Pre-tabulate J, J', Q_gas, Q_grav over one 720° cycle (exact expressions, 0.025° grid)
    and interpolate periodically -> fast, smooth right-hand side."""
    if T_load is None:
        T_load = mean_gas_torque() if gas else 0.0
    g = P.G if gravity else 0.0
    U = 0.0 if cw is None else cw["unbalance"]
    e_mc = P.M_CRANK * P.E_CRANK - U       # crank m*e (signed toward pin)
    tab = np.linspace(0, 4 * np.pi, n_tab)
    J, dJ = equivalent_inertia(tab, cw)
    k = points(tab, 1.0)
    Qg = -gas_force(tab) * k["vP"][..., 1] if gas else np.zeros_like(tab)
    Qgr = -g * (P.M_PISTON * k["vP"][..., 1] + P.M_ROD * k["vG"][..., 1] - e_mc * np.sin(tab))
    Jt = J + J_ext
    per = 4 * np.pi

    def rhs(t, y):
        th, w = y
        tm = th % per
        Ji = np.interp(tm, tab, Jt); dJi = np.interp(tm, tab, dJ)
        Q = np.interp(tm, tab, Qg) + np.interp(tm, tab, Qgr)
        return [w, (Q - T_load - 0.5 * dJi * w * w) / Ji]
    return rhs, T_load


def run(cw=None, cycles=6, gas=True, J_ext=J_EXT, w0=P.OMEGA, gravity=True):
    rhs, T_load = rhs_factory(cw, gas, J_ext=J_ext, gravity=gravity)
    T_end = cycles * 4 * np.pi / w0
    sol = solve_ivp(rhs, (0, T_end), [0.0, w0], method="DOP853", rtol=1e-10, atol=1e-10,
                    max_step=T_end / (cycles * 1440), dense_output=True)
    return sol, T_load


def energy(sol, cw=None, J_ext=J_EXT):
    th, w = sol.y
    J, _ = equivalent_inertia(th, cw)
    return 0.5 * (J + J_ext) * w**2


if __name__ == "__main__":
    sol, Tl = run()
    w = sol.y[1]; n = w * 60 / (2 * np.pi)
    last = sol.t > sol.t[-1] * (5 / 6)
    print(f"T_load = {Tl:.2f} N m;  last cycle rpm: min {n[last].min():.0f}  max {n[last].max():.0f}")


def run_at_mean(cw=None, target_rpm=P.RPM, cycles=5, J_ext=J_EXT, iters=6):
    """Adjust the TDC start speed (secant) so the steady cycle-mean speed equals target_rpm."""
    tgt = target_rpm * 2 * np.pi / 60

    def mean_w(w0):
        sol, Tl = run(cw, cycles=cycles, J_ext=J_ext, w0=w0)
        th, w = sol.y; t = sol.t
        nc = np.floor(th[-1] / (4 * np.pi))
        ta = np.interp((nc - 1) * 4 * np.pi, th, t); tb = np.interp(nc * 4 * np.pi, th, t)
        return 4 * np.pi / (tb - ta), sol, Tl

    w_a, w_b = tgt, 0.95 * tgt
    m_a = mean_w(w_a)[0]; m_b = mean_w(w_b)[0]
    for _ in range(iters):
        w_c = w_b + (tgt - m_b) * (w_b - w_a) / (m_b - m_a)
        w_a, m_a = w_b, m_b
        w_b = w_c; m_b, sol, Tl = mean_w(w_b)
        if abs(m_b - tgt) < 1e-3:
            break
    return sol, Tl
