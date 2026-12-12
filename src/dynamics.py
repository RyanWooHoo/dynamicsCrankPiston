"""Newton-Euler inverse dynamics of the slider-crank (crank speed prescribed).

Free-body diagrams (all vectors in inertial frame {O}):
  Piston  (m_p, translates along y):  m_p a_P = -F_P + N x̂ - F_g ŷ - m_p g ŷ
  Con-rod (m_r, I_G):                 m_r a_G =  F_A + F_P - m_r g ŷ
                                      I_G α_r = (r_A - r_G) x F_A + (r_P - r_G) x F_P
  Crank   (m_c, I_O, COM at r_C):     m_c a_C =  F_O - F_A - m_c g ŷ
                                      I_O α   =  T_in + r_A x (-F_A) + r_C x (-m_c g ŷ)
where F_A = force of crank-pin on rod, F_P = force of gudgeon pin on rod, N = side-thrust
of the cylinder wall on the piston, F_O = main-bearing force on the crank, and T_in is the
torque the rest of the crankshaft applies to this throw.  The engine's output torque is
T_out = -T_in.

Unknowns per crank angle: Px, Ax, Ay (rod), N, F_O(2), T_in -> solved in closed form below.
"""
import numpy as np
import params as P
from kinematics import points
from pressure import gas_force


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def crank_com(theta, cw_unbalance=0.0):
    """Net crank COM offset (m) with an opposite-side counterweight of unbalance U = m_cw r_cw."""
    return (P.M_CRANK * P.E_CRANK - cw_unbalance)


def solve(theta, omega=P.OMEGA, alpha=0.0, cw=None, gas=True, gravity=True,
          theta_cycle=None, m_p=P.M_PISTON, m_r=P.M_ROD, I_G=P.I_ROD_G):
    """Joint reactions and torque.

    theta       crank angle (rad, 0 = TDC); theta_cycle (0..4π) selects the 4-stroke gas force
    cw          dict from counterweight.design() or None (no counterweight)
    """
    theta = np.asarray(theta, float)
    if theta_cycle is None:
        theta_cycle = theta
    g = P.G if gravity else 0.0
    k = points(theta, omega, alpha)
    Fg = gas_force(theta_cycle) if gas else np.zeros_like(theta)

    # ---- crank (with optional counterweight) mass properties
    m_cw = 0.0 if cw is None else cw["mass"]
    U_cw = 0.0 if cw is None else cw["unbalance"]
    I_cw = 0.0 if cw is None else cw["I_O"]
    m_c = P.M_CRANK + m_cw
    e_c = (P.M_CRANK * P.E_CRANK - U_cw) / m_c            # signed, + toward crank-pin
    I_O = P.I_CRANK_O + I_cw
    s, c = np.sin(theta), np.cos(theta)
    rC = np.stack([-e_c * s, e_c * c], -1)
    aC = np.stack([e_c * s * omega**2 - e_c * c * alpha, -e_c * c * omega**2 - e_c * s * alpha], -1)

    # ---- piston: y-equation gives Py directly
    Py = -Fg - m_p * g - m_p * k["aP"][..., 1]

    # ---- rod: three equations for Px, Ax, Ay
    dA = k["A"] - k["G"]; dP = k["P"] - k["G"]
    aG = k["aG"]
    Ay = m_r * aG[..., 1] + m_r * g - Py
    Px = (I_G * k["a_rod"] - dA[..., 0] * Ay + dA[..., 1] * m_r * aG[..., 0] - dP[..., 0] * Py) \
         / (dA[..., 1] - dP[..., 1])
    Ax = m_r * aG[..., 0] - Px
    F_A = np.stack([Ax, Ay], -1)
    F_P = np.stack([Px, Py], -1)
    N = Px                                              # wall side-thrust on piston (+x)

    # ---- crank
    F_O = m_c * aC + F_A + np.stack([np.zeros_like(theta), m_c * g * np.ones_like(theta)], -1)
    T_in = I_O * alpha + cross(k["A"], F_A) + m_c * g * rC[..., 0]
    T_out = -T_in

    # ---- shaking force & moment transmitted to the engine block (inertial forces only)
    shake = -(m_p * k["aP"] + m_r * aG + m_c * aC)

    return dict(theta=theta, kin=k, Fg=Fg, F_A=F_A, F_P=F_P, N=N, F_O=F_O,
                T_out=T_out, shake=shake, m_c=m_c, e_c=e_c, I_O=I_O)


def equivalent_inertia(theta, cw=None, m_p=P.M_PISTON, m_r=P.M_ROD, I_G=P.I_ROD_G):
    """Generalised inertia J(θ) and dJ/dθ of the one-DOF mechanism (Lagrange / Eksergian)."""
    k = points(theta, 1.0, 0.0)                         # velocities with ω = 1  ->  d()/dθ
    I_O = P.I_CRANK_O + (0.0 if cw is None else cw["I_O"])
    m_cw = 0.0 if cw is None else cw["mass"]
    U_cw = 0.0 if cw is None else cw["unbalance"]
    m_c = P.M_CRANK + m_cw
    # I_O already about the main axis -> crank contributes I_O only (pure rotation)
    J = I_O + m_p * k["vP"][..., 1] ** 2 + m_r * (k["vG"] ** 2).sum(-1) + I_G * k["w_rod"] ** 2
    # dJ/dθ = 2 Σ m v·a  (with ω=1, α=0, a = d²r/dθ²)
    dJ = 2 * (m_p * k["vP"][..., 1] * k["aP"][..., 1] + m_r * (k["vG"] * k["aG"]).sum(-1)
              + I_G * k["w_rod"] * k["a_rod"])
    return J, dJ
