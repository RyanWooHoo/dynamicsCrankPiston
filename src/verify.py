"""Independent checks of the kinematics, dynamics, and CAD consistency.
Run:  python src/verify.py      (prints a PASS/FAIL table, writes results/verification.json)
"""
import json, os
import numpy as np
import params as P
from kinematics import points, piston_series
from dynamics import solve, equivalent_inertia
from pressure import volume, pressure, cycle_metrics
import counterweight as CWm
import simulate_free as SF

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "results")
results = []


def check(name, value, tol, detail=""):
    ok = bool(abs(value) <= tol)
    results.append(dict(check=name, value=float(value), tol=float(tol), passed=ok, detail=detail))
    print(f"[{'PASS' if ok else 'FAIL'}] {name:62s} {value: .3e}  (tol {tol:.0e}) {detail}")


def rel(a, b):
    return np.max(np.abs(a - b)) / np.max(np.abs(b))


w = P.OMEGA
th = np.linspace(0, 2 * np.pi, 20001)
dt = (th[1] - th[0]) / w
k = points(th, w)

# 1. closed-form derivatives vs central finite differences in time
for pt in ["A", "P", "G"]:
    v_num = np.gradient(k[pt], dt, axis=0)
    a_num = np.gradient(k["v" + pt], dt, axis=0)
    check(f"v_{pt} closed-form vs finite difference (rel)", rel(v_num[2:-2], k['v' + pt][2:-2]), 1e-5)
    check(f"a_{pt} closed-form vs finite difference (rel)", rel(a_num[2:-2], k['a' + pt][2:-2]), 1e-5)
phi_num = np.gradient(-k["phi"], dt)
check("rod ω closed-form vs finite difference (rel)", rel(phi_num[2:-2], k["w_rod"][2:-2]), 1e-5)
check("rod α closed-form vs finite difference (rel)",
      rel(np.gradient(k["w_rod"], dt)[2:-2], k["a_rod"][2:-2]), 1e-5)

# 2. rigid-body constraint: |P-A| = l, |G-A| = l_g at every angle
check("rod length constraint |P-A| - l (m)", np.max(np.abs(np.linalg.norm(k['P'] - k['A'], axis=-1) - P.L)), 1e-12)
# rigid-body velocity relation v_P = v_A + ω_rod × (P-A)
d = k["P"] - k["A"]; wr = k["w_rod"][:, None]
vrel = np.stack([-k["w_rod"] * d[:, 1], k["w_rod"] * d[:, 0]], -1)
check("v_P = v_A + ω_rod × r_AP (rel)", rel(k["vA"] + vrel, k["vP"]), 1e-12)

# 3. series approximation: truncation error is O(λ³) -> halving λ should cut it ~8x
def series_err(l):
    lam = P.R / l
    kk = points(th, w, l=l)
    c = np.cos(th)
    a2 = P.R * w**2 * (c + lam * np.cos(2 * th))
    return np.max(np.abs(-kk["aP"][:, 1] - a2)) / (P.R * w**2)
e1, e2 = series_err(P.L), series_err(2 * P.L)
check("series accel error (λ) / λ³  − 1/2  (expected leading coeff)", e1 / P.LAM**3 - 0.5, 0.1,
      f"err={e1:.5f}")
check("series error convergence ratio e(λ)/e(λ/2) − 8", e1 / e2 - 8, 0.5, f"ratio={e1/e2:.2f}")

# 4. energy method: Newton-Euler torque (no gas, no gravity) = -½ J'(θ) ω²
ne = solve(th, w, gas=False, gravity=False)
J, dJ = equivalent_inertia(th)
check("Newton-Euler inertia torque vs Lagrange ½J'ω² (rel)", rel(ne["T_out"], -0.5 * dJ * w**2), 1e-10)
check("inertia torque cycle mean (N m) = 0", np.mean(ne["T_out"][:-1]), 1e-8)

# 5. block force balance: -F_O - N x̂ + F_g ŷ (on block) = -Σ m a  (gravity off)
th4 = np.linspace(0, 4 * np.pi, 14401)
for name, cw in [("no CW", None), ("rot+50% CW", CWm.options()["rot + 50% recip"])]:
    s = solve(th4, w, cw=cw, gravity=False)
    blk = -s["F_O"] + np.stack([-s["N"], s["Fg"]], -1)
    check(f"block force = shaking force, {name} (rel)", rel(blk, s["shake"]), 1e-10)

# 6. work-energy: ∮ T_out dθ = ∮ p dV (indicated work), constant speed
s = solve(th4, w)
W_shaft = np.trapezoid(s["T_out"], th4)
W_pv = cycle_metrics()["work_J"]
check("∮T dθ vs ∮p dV (rel)", (W_shaft - W_pv) / W_pv, 2e-3, f"{W_shaft:.2f} J vs {W_pv:.2f} J")

# 7. counterweight: rot+100% recip -> primary shaking force along y cancelled, appears along x
s0 = solve(th, w, cw=CWm.options()["100% rotating"], gas=False, gravity=False)
m_rot, m_rec = P.two_mass_split()
# with full rotating balance, residual is reciprocating only: F_x ≈ 0 except rod-inertia correction
check("100% rotating CW: lateral (x) shaking force / recip primary", np.max(np.abs(s0["shake"][:, 0])) /
      ((P.M_PISTON + m_rec) * P.R * w**2), 1e-10, "(G_x is exactly harmonic -> x cancels exactly)")
s1 = solve(th, w, cw=CWm.options()["rot + 100% recip"], gas=False, gravity=False)
check("rot+100% recip CW: peak |F_x| / recip primary − 1 (force moves to x)",
      np.max(np.abs(s1["shake"][:, 0])) / ((P.M_PISTON + m_rec) * P.R * w**2) - 1, 1e-10)

# 8. free dynamics: no gas, no load, no gravity -> kinetic energy conserved
sol, _ = SF.run(cycles=2, gas=False, gravity=False)
E = SF.energy(sol)
check("free ODE energy drift (rel), gas off", (E.max() - E.min()) / E.mean(), 1e-7)

# 9. CAD consistency: features found in the meshes sit where the equations say they are
try:
    from mass_properties import load_bodies
    pin = dict(load_bodies("piston"))["piston top_1"]
    shells = dict(load_bodies("conrod"))["COMPOUND_1"]
    crank = load_bodies("hollow-crankshaft-single-piston")[0][1]
    v = crank.vertices; jr = v[v[:, 2] > 0.026]                 # main-journal stub
    main_y = 0.5 * (jr[:, 1].max() + jr[:, 1].min())
    check("CAD: gudgeon-pin centre − big-end centre − l (m)", pin.center_mass[1] - shells.center_mass[1] - P.L, 5e-5)
    check("CAD: crank-pin to main-journal offset − r (m)", (shells.center_mass[1] - main_y) - P.R, 5e-5)
except Exception as e:  # meshes optional
    print("CAD checks skipped:", e)

json.dump(results, open(os.path.join(OUT, "verification.json"), "w"), indent=2)
print(f"\n{sum(r['passed'] for r in results)}/{len(results)} checks passed")
