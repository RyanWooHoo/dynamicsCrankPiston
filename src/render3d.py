"""Animate the actual CAD geometry (STEP -> mesh) driven by the analytical kinematics.

Usage (headless Linux needs a virtual display):
    xvfb-run -a python src/render3d.py [counterweight option] [n_frames]
Writes results/animations/cad_motion.gif + .mp4 and results/figures/cad_*.png
"""
import os, sys
import numpy as np
import pyvista as pv
import imageio.v2 as imageio
import params as P
from kinematics import points
from mass_properties import load_bodies
import counterweight as CWm

HERE = os.path.dirname(os.path.abspath(__file__))
ANI = os.path.join(HERE, "..", "results", "animations"); FIG = os.path.join(HERE, "..", "results", "figures")
os.makedirs(ANI, exist_ok=True)
MM = 1000.0
COL = {"piston": "#c7ced4", "conrod": "#7d63b5", "hollow-crankshaft-single-piston": "#c98a3a", "cw": "#5a5f66"}


def T_rot_about(theta, cx, cy):
    c, s = np.cos(theta), np.sin(theta)
    T = np.eye(4); T[:2, :2] = [[c, -s], [s, c]]
    T[:2, 3] = [cx - c * cx + s * cy, cy - s * cx - c * cy]
    return T


def transforms(theta):
    """4x4 transforms (CAD frame, mm) for crank, rod, piston at crank angle theta."""
    k = points(np.array([theta]), P.OMEGA)
    r = P.R * MM
    A = k["A"][0] * MM + [0, -r]; yP = k["P"][0, 1] * MM
    Tc = T_rot_about(theta, 0.0, -r)
    Tr = T_rot_about(-k["phi"][0], 0, 0); Tr[:2, 3] += A
    Tp = np.eye(4); Tp[1, 3] = yP - (P.R + P.L) * MM
    G = k["G"][0] * MM + [0, -r]
    return dict(crank=Tc, rod=Tr, piston=Tp, A=A, G=G, P=np.array([0, yP - r]), k=k)


def triad(pl, scale=14, lw=5, labels=None):
    acts = []
    for i, c in enumerate(["#e41a1c", "#4daf4a", "#377eb8"]):
        d = np.zeros(3); d[i] = 1
        a = pl.add_mesh(pv.Arrow(start=(0, 0, 0), direction=d, scale=scale, tip_length=0.3, shaft_radius=0.04, tip_radius=0.1),
                        color=c, lighting=False)
        acts.append(a)
    return acts


def set_T(acts, T):
    for a in acts:
        a.user_matrix = T


def build(pl, cw, opacity=1.0, frames=True, bore=True):
    parts = {}
    for name in ["hollow-crankshaft-single-piston", "conrod", "piston"]:
        parts[name] = []
        for g, m in load_bodies(name):
            pm = pv.wrap(m).scale(MM)
            parts[name].append(pl.add_mesh(pm, color=COL[name], smooth_shading=True, specular=0.5,
                                           specular_power=20, opacity=opacity))
    if cw is not None:
        parts["hollow-crankshaft-single-piston"].append(
            pl.add_mesh(pv.wrap(CWm.sector_mesh(cw)).scale(MM), color=COL["cw"], smooth_shading=True,
                        specular=0.6, opacity=opacity))
    if bore:
        cyl = pv.Cylinder(center=(0, 100, 0), direction=(0, 1, 0), radius=P.BORE * MM / 2 + 1,
                          height=100, resolution=80, capping=False)
        pl.add_mesh(cyl, color="#99aabb", opacity=0.12)
    tri = {}
    if frames:
        tri = {n: triad(pl) for n in ["O", "C", "R", "P"]}
    return parts, tri


def update(parts, tri, theta):
    T = transforms(theta)
    set_T(parts["hollow-crankshaft-single-piston"], T["crank"])
    set_T(parts["conrod"], T["rod"]); set_T(parts["piston"], T["piston"])
    if tri:
        To = np.eye(4); To[1, 3] = -P.R * MM; To[2, 3] = 0
        set_T(tri["O"], To)
        Tc = T["crank"].copy(); Tc[:3, 3] = [*T["A"], 0]; set_T(tri["C"], Tc)         # crank-fixed axes at A
        Tg = T["rod"].copy(); Tg[:3, 3] = [*T["G"], 0]; set_T(tri["R"], Tg)          # rod-fixed axes at G
        Tp = np.eye(4); Tp[:3, 3] = [*T["P"], 0]; set_T(tri["P"], Tp)                # piston axes at P
    return T


def main(cw_name="rot + 50% recip", n=72):
    cw = CWm.options()[cw_name]
    pl = pv.Plotter(off_screen=True, shape=(1, 2), window_size=(1400, 760), border=False)
    pl.set_background("white")
    pl.subplot(0, 0)
    pA, tA = build(pl, cw, opacity=1.0, frames=False)
    pl.camera_position = [(260, 170, 300), (0, 40, 10), (0, 1, 0)]
    pl.add_text("CAD geometry, iso view", font_size=11, color="black")
    pl.subplot(0, 1)
    pB, tB = build(pl, cw, opacity=0.28, frames=True, bore=False)
    pl.camera_position = [(0, 45, 520), (0, 45, 0), (0, 1, 0)]; pl.enable_parallel_projection()
    pl.camera.parallel_scale = 115
    pl.add_text("front view (x-y), frames {O} {C}@A {R}@G {P}@P", font_size=11, color="black")
    txt = pl.add_text("", position="lower_left", font_size=11, color="black")
    frames = []
    for i, th in enumerate(np.linspace(0, 2 * np.pi, n, endpoint=False)):
        update(pA, tA, th); T = update(pB, tB, th); k = T["k"]
        txt.SetText(0, f"theta = {np.rad2deg(th):5.1f} deg   y_P = {k['P'][0,1]*1e3:6.2f} mm   "
                       f"v_P = {k['vP'][0,1]:6.2f} m/s   a_P = {k['aP'][0,1]/1e3:6.1f} km/s^2\n"
                       f"{P.RPM:.0f} rpm: 1 rev = {60/P.RPM*1e3:.2f} ms (shown ~{0.06*n/(60/P.RPM):.0f}x slow-motion)"
                       f"   counterweight: {cw_name}")
        pl.render()
        frames.append(pl.screenshot(return_img=True))
        if i == n // 8:
            imageio.imwrite(os.path.join(FIG, "cad_assembly_45deg.png"), frames[-1])
    pl.close()
    from PIL import Image
    small = [np.asarray(Image.fromarray(f).resize((1050, 570), Image.LANCZOS)) for f in frames]
    imageio.mimsave(os.path.join(ANI, "cad_motion.gif"), small, duration=60, loop=0)
    imageio.mimsave(os.path.join(ANI, "cad_motion.mp4"), frames * 3, fps=20, quality=8, macro_block_size=8)


def static_renders():
    # exploded-ish hero of the analysed assembly at TDC, and the full V10 crank for reference
    pl = pv.Plotter(off_screen=True, window_size=(1100, 900)); pl.set_background("white")
    parts, _ = build(pl, CWm.options()["rot + 50% recip"], frames=False, bore=False)
    update(parts, {}, 0.0)
    pl.camera_position = [(330, 230, 380), (0, 45, 10), (0, 1, 0)]
    pl.add_text("Analysed assembly at TDC (piston+pin, con-rod, crank section, W-alloy counterweight)",
                font_size=10, color="black")
    pl.screenshot(os.path.join(FIG, "cad_assembly_tdc.png")); pl.close()
    pl = pv.Plotter(off_screen=True, window_size=(1400, 600)); pl.set_background("white")
    for g, m in load_bodies("hollow-crankshaft-full"):
        pl.add_mesh(pv.wrap(m).scale(MM), color=COL["hollow-crankshaft-single-piston"], smooth_shading=True,
                    specular=0.5)
    pl.view_vector((0.35, 0.55, 1.0), viewup=(0, 1, 0)); pl.reset_camera(); pl.camera.zoom(1.9)
    pl.add_text("Reference: full 5-throw hollow V10 crankshaft (bolt-on counterweights removed)", font_size=10,
                color="black")
    pl.screenshot(os.path.join(FIG, "cad_full_crankshaft.png")); pl.close()


if __name__ == "__main__":
    cw = sys.argv[1] if len(sys.argv) > 1 else "rot + 50% recip"
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 72
    static_renders()
    main(cw, n)
