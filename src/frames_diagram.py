"""Static, labelled frame-assignment diagram -> docs/frames.png"""
import os, numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Arc
import params as P
from kinematics import points

HERE = os.path.dirname(os.path.abspath(__file__))
th = np.deg2rad(40); k = points(np.array([th]), P.OMEGA); mm = 1e3
A = k["A"][0] * mm; G = k["G"][0] * mm; Pp = k["P"][0] * mm; phi = k["phi"][0]
C = np.array([-np.sin(th), np.cos(th)]) * P.E_CRANK * mm
fig, axes = plt.subplots(1, 2, figsize=(11, 7.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
b = P.BORE * mm / 2


def draw(ax, L, zoom):
    ax.set_aspect("equal"); ax.axis("off")
    ax.plot([-b, -b], [80, 180], c="0.6"); ax.plot([b, b], [80, 180], c="0.6")
    ax.plot([0, 0], [-35, 180], c="0.75", ls="-.", lw=0.8)
    ax.plot([0, A[0]], [0, A[1]], c="#c98a3a", lw=14 if zoom else 9, solid_capstyle="round", alpha=0.6)
    ax.plot([A[0], Pp[0]], [A[1], Pp[1]], c="#7d63b5", lw=10 if zoom else 7, solid_capstyle="round", alpha=0.6)
    ax.add_patch(plt.Rectangle((-b + 1, Pp[1] - 17), 2 * b - 2, 44, fc="#c7ced4", ec="0.4", alpha=0.7))

    def tri(o, ang, name):
        ex = np.array([np.cos(ang), np.sin(ang)]); ey = np.array([-np.sin(ang), np.cos(ang)])
        for e, cc, lab in [(ex, "#e41a1c", "x"), (ey, "#4daf4a", "y")]:
            ax.annotate("", o + L * e, o, arrowprops=dict(arrowstyle="-|>", color=cc, lw=1.8))
            ax.text(*(o + (L * 1.3) * e), f"${lab}_{{{name}}}$", color=cc, fontsize=11, ha="center", va="center")
        ax.plot(*o, "ko", ms=5, zorder=5)
    tri(np.zeros(2), 0, "O"); tri(A, th, "C"); tri(G, -phi, "R")
    if not zoom:
        tri(Pp, 0, "P")
        for n, p_, d in [("O", np.zeros(2), (-16, -10)), ("A", A, (-16, -4)), ("G", G, (-16, -2)), ("P", Pp, (-16, 4))]:
            ax.text(*(p_ + d), n, fontsize=14, weight="bold")
        ax.text((A[0] + Pp[0]) / 2 + 6, (A[1] + Pp[1]) / 2 + 20, "l = 120", fontsize=11, style="italic")
        ax.add_patch(plt.Rectangle((-42, -32), 84, 104, fill=False, ls="--", ec="0.5"))
        ax.text(-41, 74, "zoom →", fontsize=9, color="0.4")
        ax.set_xlim(-60, 60); ax.set_ylim(-45, 185)
        ax.set_title("Frame assignment at θ = 40° (to scale, mm)", fontsize=11)
    else:
        ax.plot(*C, "s", c="#8c510a", ms=8, zorder=6); ax.text(C[0] - 20, C[1] - 6, "C  crank COM", fontsize=9)
        for n, p_, d in [("O", np.zeros(2), (3, -6)), ("A", A, (-9, -3)), ("G", G, (-9, 0))]:
            ax.text(*(p_ + d), n, fontsize=14, weight="bold")
        ax.add_patch(Arc((0, 0), 26, 26, theta1=90, theta2=90 + np.rad2deg(th), color="k", lw=1.4))
        ax.text(-6.5, 15.5, "θ", fontsize=14)
        ax.plot([A[0], A[0]], [A[1], A[1] + 40], c="k", ls=":", lw=1)
        ax.add_patch(Arc(tuple(A), 64, 64, theta1=90 - np.rad2deg(phi), theta2=90, color="k", lw=1.4))
        ax.text(A[0] + 2, A[1] + 34, "φ", fontsize=14)
        ax.text(A[0] / 2 - 21, A[1] / 2 - 1, "r = 24.5", fontsize=10, style="italic")
        ax.text((A[0] + G[0]) / 2 + 3, (A[1] + G[1]) / 2 - 3, "$l_G$ = 37.26", fontsize=10)
        ax.set_xlim(-42, 42); ax.set_ylim(-32, 72)
        ax.set_title("Crank region (zoomed)", fontsize=11)


draw(axes[0], 16, False); draw(axes[1], 9, True)
fig.text(0.05, 0.02, "{O} inertial, origin on main-bearing axis; z_O out of page = crank axis, y_O along bore.   "
         "{C} crank-fixed, rotates with θ (drawn at A).\n{R} rod-fixed, origin at rod COM G, rotated by −φ.   "
         "{P} piston frame at gudgeon pin P, translates along y_O.   θ positive CCW about +z_O.", fontsize=9)
fig.savefig(os.path.join(HERE, "..", "docs", "frames.png"), dpi=150, bbox_inches="tight")
