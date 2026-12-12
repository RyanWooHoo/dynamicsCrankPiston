"""Run the full analysis at 14 000 rpm and write every figure + results/summary.json."""
import json, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import params as P
from kinematics import points, piston_series, to_frame
from dynamics import solve, equivalent_inertia
from pressure import pressure, volume, cycle_metrics, gas_force
import counterweight as CWm
import simulate_free as SF

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "results", "figures")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"figure.dpi": 130, "font.size": 9.5, "axes.grid": True, "grid.alpha": 0.3,
                     "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False})
CW_COL = {"none": "#444444", "crank only": "#9467bd", "100% rotating": "#1f77b4",
          "rot + 50% recip": "#2ca02c", "rot + 100% recip": "#d62728"}
w = P.OMEGA
th = np.linspace(0, 4 * np.pi, 2881)     # 720° at 0.25°
deg = np.rad2deg(th)
summary = {"params": P.summary(), "gas_cycle": cycle_metrics()}


def save(fig, name):
    fig.tight_layout(); fig.savefig(os.path.join(FIG, name), bbox_inches="tight"); plt.close(fig)


# ------------------------------------------------------------ 1. piston kinematics
k = points(th[:1441], w); d1 = deg[:1441]
x_ex = (P.R + P.L) - k["P"][:, 1]
xs, vs, as_ = piston_series(th[:1441], w)
fig, ax = plt.subplots(3, 1, figsize=(7, 7.2), sharex=True)
ax[0].plot(d1, x_ex * 1e3, lw=2, label="exact"); ax[0].plot(d1, xs * 1e3, "--", label="2-term series")
ax[0].set_ylabel("piston drop from TDC [mm]")
ax[1].plot(d1, -k["vP"][:, 1], lw=2); ax[1].plot(d1, vs, "--"); ax[1].set_ylabel("piston speed [m/s]")
ax[2].plot(d1, -k["aP"][:, 1] / 1e3, lw=2, label="exact")
ax[2].plot(d1, as_ / 1e3, "--", label="2-term series")
ax[2].plot(d1, P.R * w**2 * np.cos(th[:1441]) / 1e3, ":", c="gray", label="primary only")
ax[2].set_ylabel("piston accel [km/s²]"); ax[2].set_xlabel("crank angle θ [deg ATDC]")
ax[2].legend(ncol=3); ax[0].legend()
ax[0].set_title(f"Piston kinematics at {P.RPM:.0f} rpm  (λ = r/l = {P.LAM:.3f})")
for a in ax: a.set_xticks(range(0, 361, 45))
save(fig, "01_piston_kinematics.png")
iv = np.argmax(-k["vP"][:, 1])
summary["kinematics"] = dict(
    a_TDC_m_s2=float(-k["aP"][0, 1]), a_TDC_g=float(-k["aP"][0, 1] / 9.81),
    a_BDC_m_s2=float(-k["aP"][720, 1]), v_max_m_s=float(-k["vP"][iv, 1]), theta_vmax_deg=float(d1[iv]),
    rod_w_max=float(np.max(np.abs(k["w_rod"]))), rod_a_max=float(np.max(np.abs(k["a_rod"]))),
    phi_max_deg=float(np.rad2deg(np.max(k["phi"]))))

# ------------------------------------------------------------ 2. rod angular motion + point speeds
fig, ax = plt.subplots(2, 2, figsize=(10, 6.4)); ax = ax.ravel()
ax[0].plot(d1, np.rad2deg(k["phi"]), c="C0"); ax[0].set_ylabel("φ [deg]"); ax[0].set_title("Rod obliquity φ")
ax[1].plot(d1, k["w_rod"], c="C1"); ax[1].set_ylabel("ω_rod [rad/s]"); ax[1].set_title("Rod angular velocity (about +z)")
ax[2].plot(d1, k["a_rod"] / 1e3, c="C2"); ax[2].set_ylabel("α_rod [krad/s²]"); ax[2].set_title("Rod angular acceleration")
for a in ax[:3]: a.set_xlabel("θ [deg]")
ax = ax[2:]
for nm, c in [("A", "C3"), ("G", "C4"), ("P", "C0")]:
    ax[1].plot(d1, np.linalg.norm(k["v" + nm], axis=1), c=c, label=f"|v_{nm}|")
    ax[1].plot(d1, np.linalg.norm(k["a" + nm], axis=1) / 2000, "--", c=c, label=f"|a_{nm}| / 2000")
ax[1].set_xlabel("θ [deg]"); ax[1].set_ylabel("m/s   (accel: m/s² ÷ 2000)"); ax[1].legend(ncol=3, fontsize=7, loc="lower center", bbox_to_anchor=(0.5, -0.02))
ax[1].set_title("Speed / accel of A, G, P")
for a in fig.axes: a.set_xticks(range(0, 361, 90))
save(fig, "02_rod_and_points.png")

# ------------------------------------------------------------ 3. trajectories
kk = points(np.linspace(0, 2 * np.pi, 361), w)
fig, ax = plt.subplots(figsize=(5.2, 7.2))
ax.plot(*(kk["A"] * 1e3).T, c="C3", label="A  crank-pin (circle)")
ax.plot(*(kk["G"] * 1e3).T, c="C4", label="G  rod COM (oval)")
ax.plot(*(kk["P"] * 1e3).T, c="C0", lw=3, label="P  gudgeon pin (line)")
sc_ = 2.5e-4   # mm of arrow per m/s²
for i in range(0, 360, 30):
    for nm, c in [("A", "C3"), ("G", "C4"), ("P", "C0")]:
        ax.quiver(*(kk[nm][i] * 1e3), *(kk["a" + nm][i] * sc_), color=c, angles="xy",
                  scale_units="xy", scale=1, width=0.006, alpha=0.75)
ax.plot(0, 0, "k+", ms=12); ax.text(2, -6, "O")
ax.set_aspect("equal"); ax.set_xlim(-45, 45); ax.set_xlabel("x₀ [mm]"); ax.set_ylabel("y₀ [mm]")
ax.set_title("Paths of the points of interest\n(arrows: acceleration every 30°, 1 mm = 4 km/s²)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), fontsize=8)
save(fig, "03_trajectories.png")

# ------------------------------------------------------------ 4. pressure
pc = pressure(th); V = volume(th)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
ax[0].plot(deg - 360, np.roll(pc, 1440) / 1e5); ax[0].set_xlim(-360, 360)
ax[0].set_xlabel("crank angle [deg, 0 = firing TDC]"); ax[0].set_ylabel("cylinder pressure [bar]")
cm = summary["gas_cycle"]
ax[0].set_title(f"Sample pressure: p_max {cm['p_max_bar']:.0f} bar @ {cm['theta_pmax_deg']:.0f}° ATDC, "
                f"IMEP {cm['imep_bar']:.1f} bar", fontsize=9)
ax[1].loglog(V * 1e6, pc / 1e5); ax[1].set_xlabel("V [cm³]"); ax[1].set_ylabel("p [bar]")
ax[1].set_title("log p – log V (indicator diagram)")
save(fig, "04_pressure.png")

# ------------------------------------------------------------ 5. forces and torque (no CW)
s = solve(th, w, theta_cycle=th)
sI = solve(th, w, gas=False)
F_inert_p = -P.M_PISTON * s["kin"]["aP"][:, 1]
fig, ax = plt.subplots(3, 1, figsize=(8, 8), sharex=True)
ax[0].plot(deg, -s["Fg"] / 1e3, label="gas force on piston")
ax[0].plot(deg, F_inert_p / 1e3, label="piston inertia force −m_p a_P")
ax[0].plot(deg, s["F_P"][:, 1] / 1e3, "k", lw=1.6, label="pin force on rod, F_P,y")
ax[0].set_ylabel("kN  (+ = toward head)"); ax[0].legend(fontsize=8, ncol=3)
ax[0].set_title(f"Forces at {P.RPM:.0f} rpm (gas + inertia)")
Frod_axial = np.einsum("ij,ij->i", s["F_A"], (s["kin"]["P"] - s["kin"]["A"]) / P.L)
Fsmall_axial = -np.einsum("ij,ij->i", s["F_P"], (s["kin"]["P"] - s["kin"]["A"]) / P.L)
ax[1].plot(deg, Fsmall_axial / 1e3, label="rod axial load at small end (+ = compression)")
ax[1].plot(deg, Frod_axial / 1e3, label="rod axial load at big end (+ = compression)")
ax[1].plot(deg, s["N"] / 1e3, label="piston side thrust N (+x)")
ax[1].set_ylabel("kN"); ax[1].legend(fontsize=8)
ax[2].plot(deg, s["T_out"], "k", lw=1.6, label="total")
ax[2].plot(deg, sI["T_out"], label="inertia only")
ax[2].plot(deg, s["T_out"] - sI["T_out"], label="gas only")
Tm = np.trapezoid(s["T_out"], th) / (4 * np.pi)
ax[2].axhline(Tm, ls="--", c="gray", label=f"mean {Tm:.1f} N·m")
ax[2].set_ylabel("crank torque [N·m]"); ax[2].set_xlabel("θ [deg, 0 = firing TDC]"); ax[2].legend(fontsize=8, ncol=4)
for a in ax: a.set_xticks(range(0, 721, 90))
save(fig, "05_forces_torque.png")
summary["dynamics"] = dict(
    T_mean=float(Tm), T_max=float(s["T_out"].max()), T_min=float(s["T_out"].min()),
    F_gas_max_kN=float(s["Fg"].max() / 1e3), F_inertia_piston_TDC_kN_toward_head=float(F_inert_p[0] / 1e3),
    rod_big_end_compression_max_kN=float(Frod_axial.max() / 1e3), rod_big_end_tension_max_kN=float(-Frod_axial.min() / 1e3),
    rod_small_end_compression_max_kN=float(Fsmall_axial.max() / 1e3), rod_small_end_tension_max_kN=float(-Fsmall_axial.min() / 1e3),
    side_thrust_max_kN=float(np.max(np.abs(s["N"])) / 1e3),
    big_end_load_max_kN=float(np.max(np.linalg.norm(s["F_A"], axis=1)) / 1e3),
    power_kW_per_cyl=float(Tm * w / 1e3), power_V10_hp=float(10 * Tm * w / 745.7))

# V10 torque superposition: 10 cylinders, even 72° firing interval
T_cyl = s["T_out"][:-1]; n = len(T_cyl); step = int(round(72 / 0.25))
T_v10 = sum(np.roll(T_cyl, i * step) for i in range(10))
fig, ax = plt.subplots(figsize=(8, 3))
ax.plot(deg[:-1], T_cyl, lw=1, label="one cylinder")
ax.plot(deg[:-1], T_v10, "k", lw=1.8, label="V10, 72° firing interval (sum)")
ax.axhline(10 * Tm, ls="--", c="gray"); ax.set_xticks(range(0, 721, 72))
ax.set_xlabel("θ [deg]"); ax.set_ylabel("N·m"); ax.legend(fontsize=8)
ax.set_title("Why ten cylinders: single-cylinder vs. summed V10 crank torque (same 14 000 rpm)")
save(fig, "06_v10_torque.png")
summary["dynamics"]["V10_torque_ripple_pct"] = float((T_v10.max() - T_v10.min()) / T_v10.mean() * 100)
summary["dynamics"]["single_cyl_torque_ripple_pct"] = float((T_cyl.max() - T_cyl.min()) / T_cyl.mean() * 100)

# ------------------------------------------------------------ 7. counterweight study
opts = CWm.options()
cw_table = {}
fig, axs = plt.subplots(2, 3, figsize=(11, 7.4), subplot_kw=dict(aspect="equal"))
lim = 65
for ax, (nm, cw) in zip(axs.flat, opts.items()):
    sc = solve(th, w, cw=cw); si = solve(th, w, cw=cw, gas=False)
    Fm = sc["F_O"] / 1e3; mag = np.linalg.norm(sc["F_O"], axis=1)
    ax.plot(Fm[:, 0], Fm[:, 1], c=CW_COL[nm], lw=1.4)
    ax.plot(si["F_O"][:, 0] / 1e3, si["F_O"][:, 1] / 1e3, c=CW_COL[nm], lw=0.8, ls=":", alpha=0.8)
    ax.plot(0, 0, "k+"); ax.set_xlim(-45, 45); ax.set_ylim(-60, 60)
    ax.set_title(f"{nm}\npeak {mag.max()/1e3:.1f} kN, mean {mag.mean()/1e3:.1f} kN", fontsize=9)
    ax.set_xlabel("F_O,x [kN]"); ax.set_ylabel("F_O,y [kN]")
    shake = np.linalg.norm(si["shake"], axis=1)
    cw_table[nm] = dict(
        cw_mass_g=0 if cw is None else cw["mass"] * 1e3,
        cw_thickness_mm=0 if cw is None else cw["thickness"] * 1e3,
        cw_I_kgmm2=0 if cw is None else cw["I_O"] * 1e6,
        main_peak_kN=float(mag.max() / 1e3), main_mean_kN=float(mag.mean() / 1e3),
        main_rms_kN=float(np.sqrt(np.mean(mag**2)) / 1e3),
        main_peak_inertia_only_kN=float(np.linalg.norm(si["F_O"], axis=1).max() / 1e3),
        shake_peak_kN=float(shake.max() / 1e3),
        shake_x_peak_kN=float(np.abs(si["shake"][:, 0]).max() / 1e3),
        shake_y_peak_kN=float(np.abs(si["shake"][:, 1]).max() / 1e3))
ax = axs.flat[-1]; ax.axis("off")
ax.text(0, 0.5, "Main-bearing load polar diagrams\n(force of the block on the crank,\n"
        "inertial frame, 720° cycle)\n\nsolid: gas + inertia\ndotted: inertia only (motoring)",
        transform=ax.transAxes, fontsize=10, va="center")
save(fig, "07_main_bearing_polars.png")

# shaking force polars (inertia only)
fig, ax = plt.subplots(figsize=(5.2, 5.2))
for nm, cw in opts.items():
    si = solve(th[:1441], w, cw=cw, gas=False)
    ax.plot(si["shake"][:, 0] / 1e3, si["shake"][:, 1] / 1e3, c=CW_COL[nm], label=nm)
ax.set_aspect("equal"); ax.set_xlabel("shaking force x [kN]"); ax.set_ylabel("shaking force y [kN]")
ax.set_title("Shaking force on the block, one cylinder (inertia only)"); ax.legend(fontsize=8, loc="lower left")
save(fig, "08_shaking_force_polars.png")

# big-end bearing load in crank-fixed frame (unaffected by CW)
FA_c = -to_frame(s["F_A"], th)    # force of rod ON crank-pin, crank frame
fig, ax = plt.subplots(figsize=(4.8, 4.8))
ax.plot(FA_c[:, 0] / 1e3, FA_c[:, 1] / 1e3, "k"); ax.plot(0, 0, "r+")
ax.set_aspect("equal"); ax.set_xlabel("x_C [kN]"); ax.set_ylabel("y_C [kN]  (+ = radially outward)")
ax.set_title("Crank-pin load polar, crank-fixed frame {C}\n(independent of counterweight)")
save(fig, "09_crankpin_polar.png")

# sweep over reciprocating fraction
fr = np.linspace(-0.25, 1.5, 36)
pk, mn, rms, pk_i, shk, Iadd = [], [], [], [], [], []
U_crank, U_rod, U_rec = CWm.unbalances()
for f in fr:
    U = U_crank + U_rod + f * U_rec
    cw = CWm.design(U)
    sc = solve(th, w, cw=cw); si = solve(th, w, cw=cw, gas=False)
    mag = np.linalg.norm(sc["F_O"], axis=1)
    pk.append(mag.max()); mn.append(mag.mean()); rms.append(np.sqrt(np.mean(mag**2)))
    pk_i.append(np.linalg.norm(si["F_O"], axis=1).max()); shk.append(np.linalg.norm(si["shake"], axis=1).max())
    Iadd.append(cw["I_O"])
pk, mn, rms, pk_i, shk = map(lambda a: np.array(a) / 1e3, (pk, mn, rms, pk_i, shk))
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.8))
ax[0].plot(fr * 100, pk, label="peak, fired"); ax[0].plot(fr * 100, rms, label="RMS, fired")
ax[0].plot(fr * 100, mn, label="mean, fired"); ax[0].plot(fr * 100, pk_i, "--", label="peak, inertia only")
ax[0].set_xlabel("reciprocating mass balanced [%]  (on top of 100 % rotating)")
ax[0].set_ylabel("main-bearing load [kN]"); ax[0].legend(fontsize=8)
ax[0].set_title("Main-bearing load vs counterweight")
ax[1].plot(fr * 100, shk, c="k", label="peak shaking force")
ax1b = ax[1].twinx(); ax1b.plot(fr * 100, np.array(Iadd) * 1e6, c="C3", label="added inertia"); ax1b.grid(False)
ax1b.set_ylabel("counterweight inertia [kg·mm²]", color="C3")
ax[1].set_xlabel("reciprocating mass balanced [%]"); ax[1].set_ylabel("kN")
ax[1].set_title("Single-cylinder shaking force & inertia penalty")
save(fig, "10_counterweight_sweep.png")
i_rms = int(np.argmin(rms)); i_pk = int(np.argmin(pk))
summary["counterweight"] = dict(options=cw_table,
    sweep_min_rms_fraction=float(fr[i_rms]), sweep_min_rms_kN=float(rms[i_rms]),
    sweep_min_peak_fraction=float(fr[i_pk]), sweep_min_peak_kN=float(pk[i_pk]),
    sweep_min_shake_fraction=float(fr[int(np.argmin(shk))]))

# ------------------------------------------------------------ 11. free dynamics, speed fluctuation
fig, ax = plt.subplots(figsize=(8, 3.4))
free = {}
for nm, cw in opts.items():
    sol, Tl = SF.run_at_mean(cw=cw)
    t = sol.t; thf, wf = sol.y
    last = thf >= (np.floor(thf[-1] / (4 * np.pi)) - 1) * 4 * np.pi
    last &= thf < np.floor(thf[-1] / (4 * np.pi)) * 4 * np.pi
    rpm = wf[last] * 60 / (2 * np.pi)
    free[nm] = dict(rpm_min=float(rpm.min()), rpm_max=float(rpm.max()),
                    Cs=float((rpm.max() - rpm.min()) / rpm.mean()))
    ax.plot(np.rad2deg(np.mod(thf[last], 4 * np.pi)), rpm, c=CW_COL[nm], label=f"{nm}  (C_s={free[nm]['Cs']:.2f})")
ax.set_xlabel("crank angle in last full cycle [deg, 0 = firing TDC]"); ax.set_ylabel("crank speed [rpm]")
ax.set_xticks(range(0, 721, 90)); ax.legend(fontsize=8, ncol=2)
ax.set_title(f"Free motion of one cylinder, J_ext = {SF.J_EXT*1e6:.0f} kg·mm², load = mean torque {Tl:.1f} N·m")
save(fig, "11_speed_fluctuation.png")
summary["free_dynamics"] = free

json.dump(summary, open(os.path.join(HERE, "..", "results", "summary.json"), "w"), indent=2, default=float)
print(json.dumps(summary, indent=1, default=float))
