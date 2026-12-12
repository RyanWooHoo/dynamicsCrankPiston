"""2-D animated schematic with body-fixed frames, point traces, and live dynamics plots.

    python src/animate2d.py ["rot + 50% recip"] [frames]
Writes results/animations/mechanism_dynamics.gif (+ .mp4 if ffmpeg is available).
One full 4-stroke cycle (720 deg) at 14 000 rpm; all quantities from the exact solution.
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation, PillowWriter, FFMpegWriter
from matplotlib.patches import Circle, Rectangle, Polygon, Wedge
import params as P
from dynamics import solve
import counterweight as CWm

HERE = os.path.dirname(os.path.abspath(__file__))
ANI = os.path.join(HERE, "..", "results", "animations")
os.makedirs(ANI, exist_ok=True)


def main(cw_name="rot + 50% recip", n=144):
    cw = CWm.options()[cw_name]
    th_all = np.linspace(0, 4 * np.pi, 2881)
    S = solve(th_all, cw=cw)
    th_f = np.linspace(0, 4 * np.pi, n, endpoint=False)
    idx = np.searchsorted(th_all, th_f)
    deg = np.rad2deg(th_all)
    k = S["kin"]
    mm = 1e3

    fig = plt.figure(figsize=(12.5, 7.2))
    fig.subplots_adjust(left=0.02, right=0.98, top=0.94, bottom=0.08)
    gs = fig.add_gridspec(4, 2, width_ratios=[1.0, 1.35], hspace=0.55, wspace=0.18)
    ax = fig.add_subplot(gs[:, 0])
    axs = [fig.add_subplot(gs[i, 1]) for i in range(4)]
    ax.set_aspect("equal"); ax.set_xlim(-80, 80); ax.set_ylim(-150, 185); ax.axis("off")
    ax.set_title(f"Slider-crank at {P.RPM:.0f} rpm, counterweight: {cw_name}", fontsize=10)

    # static: cylinder walls, main bearing
    b = P.BORE * mm / 2
    ax.plot([-b, -b], [70, 175], c="0.4", lw=2); ax.plot([b, b], [70, 175], c="0.4", lw=2)
    ax.add_patch(Rectangle((-b - 6, 175), 2 * b + 12, 6, color="0.5"))
    ax.add_patch(Circle((0, 0), 20.5, fc="none", ec="0.3", lw=1.5, ls="--"))

    # moving artists
    cw_patch = Wedge((0, 0), P.CW_R_OUT * mm, 0, 1, width=(P.CW_R_OUT - P.CW_R_IN) * mm, fc="0.35", alpha=0.6)
    ax.add_patch(cw_patch)
    web, = ax.plot([], [], c="#c98a3a", lw=10, solid_capstyle="round")
    rod, = ax.plot([], [], c="#7d63b5", lw=7, solid_capstyle="round")
    piston = Rectangle((-b + 1, 0), 2 * b - 2, 44, fc="#c7ced4", ec="0.3")
    ax.add_patch(piston)
    trA, = ax.plot([], [], c="C3", lw=1); trG, = ax.plot([], [], c="C4", lw=1)
    pts = {n_: ax.plot([], [], "o", c=c, ms=6, zorder=6)[0] for n_, c in [("A", "C3"), ("G", "C4"), ("P", "C0")]}
    labels = {n_: ax.text(0, 0, n_, fontsize=10, weight="bold", zorder=7) for n_ in ["A", "G", "P"]}
    ax.text(-14, -12, "O", fontsize=10, weight="bold")
    L = 16
    tri = {n_: (ax.annotate("", (0, 0), (0, 0), arrowprops=dict(arrowstyle="->", color="#e41a1c", lw=1.6)),
                ax.annotate("", (0, 0), (0, 0), arrowprops=dict(arrowstyle="->", color="#4daf4a", lw=1.6)))
           for n_ in ["O", "C", "R", "P"]}
    fO = ax.annotate("", (0, 0), (0, 0), arrowprops=dict(arrowstyle="-|>", color="k", lw=2))
    fO_t = ax.text(20, -82, "", fontsize=8.5, family="monospace")
    info = ax.text(-78, -76, "", fontsize=8.5, va="top", family="monospace")
    ax.plot([], [], c="#e41a1c", label="x-axis of frame"); ax.plot([], [], c="#4daf4a", label="y-axis of frame")
    ax.plot([], [], c="k", lw=2, label="main-bearing force F_O (1 mm = 1 kN)")
    ax.legend(loc="lower center", fontsize=7.5, ncol=2, bbox_to_anchor=(0.5, 0.0))

    # right panels
    series = [
        ((P.R + P.L) * mm - k["P"][:, 1] * mm, "piston drop x [mm]"),
        (-k["vP"][:, 1], "piston speed [m/s]"),
        (-k["aP"][:, 1] / 1e3, "piston accel [km/s²]"),
        (S["T_out"], "crank torque [N·m]"),
    ]
    cur = []
    for a, (y, lab) in zip(axs, series):
        a.plot(deg, y, lw=1.4); a.set_ylabel(lab, fontsize=8.5); a.set_xlim(0, 720)
        a.set_xticks(range(0, 721, 90)); a.grid(alpha=0.3); a.tick_params(labelsize=8)
        cur.append((a.axvline(0, c="r", lw=1), a.plot([], [], "ro", ms=4)[0], y))
    axs[-1].set_xlabel("crank angle [deg, 0 = firing TDC]", fontsize=8.5)
    for a, t in zip(axs, ["intake", "compression", "power", "exhaust"]):
        pass
    for x0, t in [(0, "power"), (180, "exhaust"), (360, "intake"), (540, "compression")]:
        axs[0].text(x0 + 90, 1.0, t, transform=axs[0].get_xaxis_transform(), ha="center", va="bottom", fontsize=8)

    def set_triad(name, o, ang):
        ex = np.array([np.cos(ang), np.sin(ang)]) * L; ey = np.array([-np.sin(ang), np.cos(ang)]) * L
        tri[name][0].set_position(o); tri[name][0].xy = o + ex
        tri[name][1].set_position(o); tri[name][1].xy = o + ey

    def frame(i):
        j = idx[i]; th = th_all[j]
        A = k["A"][j] * mm; G = k["G"][j] * mm; Pp = k["P"][j] * mm
        Wd = -A * (P.CW_R_IN / P.R)  # web tail direction
        web.set_data([A[0], 0, Wd[0] * 0.75], [A[1], 0, Wd[1] * 0.75])
        cdeg = np.rad2deg(th) + 270
        cw_patch.set_theta1(cdeg - np.rad2deg(P.CW_HALF_ANGLE)); cw_patch.set_theta2(cdeg + np.rad2deg(P.CW_HALF_ANGLE))
        rod.set_data([A[0], Pp[0]], [A[1], Pp[1]])
        piston.set_y(Pp[1] - 17)
        jj = idx[: i + 1]
        trA.set_data(k["A"][:j + 1, 0] * mm, k["A"][:j + 1, 1] * mm)
        trG.set_data(k["G"][:j + 1, 0] * mm, k["G"][:j + 1, 1] * mm)
        for n_, p_ in [("A", A), ("G", G), ("P", Pp)]:
            pts[n_].set_data([p_[0]], [p_[1]]); labels[n_].set_position(p_ + [5, 3])
        set_triad("O", np.array([0.0, 0.0]), 0.0)
        set_triad("C", A, th)                     # crank-fixed orientation, drawn at A
        set_triad("R", G, -k["phi"][j])           # rod-fixed orientation, at G
        set_triad("P", Pp, 0.0)                   # piston frame (translation only)
        F = S["F_O"][j] / 1e3
        fO.set_position((0, 0)); fO.xy = (F[0], F[1])
        fO_t.set_text(f"|F_O| = {np.hypot(*F):5.1f} kN")
        info.set_text(f"θ = {np.rad2deg(th):5.1f}°   φ = {np.rad2deg(k['phi'][j]):5.1f}°\n"
                      f"ω_rod = {k['w_rod'][j]:6.1f} rad/s\n"
                      f"p_cyl = {(S['Fg'][j] / P.A_PISTON + P.P_CRANKCASE) / 1e5:5.1f} bar")
        for vl, dot, y in cur:
            vl.set_xdata([deg[j], deg[j]]); dot.set_data([deg[j]], [y[j]])
        return []

    anim = FuncAnimation(fig, frame, frames=n, blit=False)
    anim.save(os.path.join(ANI, "mechanism_dynamics.gif"), writer=PillowWriter(fps=18), dpi=80)
    try:
        anim.save(os.path.join(ANI, "mechanism_dynamics.mp4"), writer=FFMpegWriter(fps=24, bitrate=2400), dpi=110)
    except Exception as e:
        print("mp4 skipped:", e)
    frame(n // 16); fig.savefig(os.path.join(HERE, "..", "results", "figures", "mechanism_frame.png"), dpi=120, bbox_inches="tight")


if __name__ == "__main__":
    cw = sys.argv[1] if len(sys.argv) > 1 else "rot + 50% recip"
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 144
    main(cw, n)
