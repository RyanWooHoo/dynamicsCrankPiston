"""Extract mass properties of the crank-train parts directly from the CAD (STEP) files.

STEP -> GLB tessellation is done with `cascadio` (OpenCASCADE), then `trimesh` integrates
volume, centre of mass and inertia tensor of each solid body.  Each body is given a
material density, and the part total is then scaled so the mass matches the
measured/CAD mass supplied by the designer.  The rod's inertia is the critical output
(it is not given anywhere else).

CAD coordinate convention (as exported, all parts share one origin at TDC):
    origin  = crank-pin centre (rod big-end centre) at TDC
    +y      = cylinder axis, pointing toward the cylinder head
    +z      = crankshaft axis
    main-bearing axis is at y = -r = -24.5 mm
"""
import json, os
import numpy as np
import trimesh, cascadio

HERE = os.path.dirname(os.path.abspath(__file__))
CAD = os.path.join(HERE, "..", "cad")

# density in kg/m^3 per body name inside each STEP file
DENSITY = {
    "piston top": 2760.0,     # forged 2618-T61 aluminium piston
    "piston top_1": 7850.0,   # steel gudgeon pin
    "COMPOUND": 4430.0,       # Ti-6Al-4V con-rod (+cap)
    "COMPOUND_1": 7850.0,     # steel-backed big-end shells
    "rod bolt": 7850.0, "rod bolt_1": 7850.0,
    "hollow crankshaft": 7850.0,
}
TARGET_MASS = {  # kg, supplied by the designer
    "piston": 0.35778,
    "conrod": 0.325842,
    "hollow-crankshaft-single-piston": 0.435922,
}


def step_to_glb(name, tol=0.05):
    glb = os.path.join(CAD, "mesh", f"{name}.glb")
    if not os.path.exists(glb):
        os.makedirs(os.path.dirname(glb), exist_ok=True)
        cascadio.step_to_glb(os.path.join(CAD, "step", f"{name}.step"), glb,
                             tol_linear=tol, tol_angular=0.3)
    return glb


def load_bodies(name):
    """Return list of (body_name, trimesh) in metres, in the shared assembly frame."""
    scene = trimesh.load(step_to_glb(name))
    out = []
    for node in scene.graph.nodes_geometry:
        T, g = scene.graph[node]
        m = scene.geometry[g].copy()
        m.apply_transform(T)
        out.append((g, m))
    return out


def part_properties(name):
    bodies = load_bodies(name)
    M = 0.0; S = np.zeros(3); I_O = np.zeros((3, 3)); vol = 0.0
    for g, m in bodies:
        rho = DENSITY[g]
        m.density = rho
        mass = m.mass
        com = m.center_mass
        # inertia about the body COM, then parallel-axis to the common origin
        Ic = m.moment_inertia
        d = com
        I_O += Ic + mass * (np.dot(d, d) * np.eye(3) - np.outer(d, d))
        M += mass; S += mass * com; vol += m.volume
    com = S / M
    scale = TARGET_MASS[name] / M
    M_s = M * scale; I_O *= scale
    I_G = I_O - M_s * (np.dot(com, com) * np.eye(3) - np.outer(com, com))
    return dict(name=name, volume_mm3=vol * 1e9, mass_from_density_g=M * 1e3,
                mass_target_g=M_s * 1e3, density_scale=scale,
                com_mm=(com * 1e3).tolist(),
                I_com_kgm2=I_G.tolist(), I_origin_kgm2=I_O.tolist())


def main():
    res = {n: part_properties(n) for n in TARGET_MASS}
    # derived quantities in the analysis frames
    r = 0.0245
    rod = res["conrod"]; cr = res["hollow-crankshaft-single-piston"]
    res["derived"] = {
        "rod_com_from_big_end_mm": rod["com_mm"][1],
        "rod_Izz_about_com_kgm2": rod["I_com_kgm2"][2][2],
        "crank_com_from_main_axis_mm": cr["com_mm"][1] + r * 1e3,
        # crank inertia about the MAIN axis (z through (0,-r))
        "crank_Izz_about_main_kgm2": cr["I_com_kgm2"][2][2]
            + cr["mass_target_g"] * 1e-3 * ((cr["com_mm"][1] * 1e-3 + r) ** 2 + (cr["com_mm"][0] * 1e-3) ** 2),
    }
    os.makedirs(os.path.join(HERE, "..", "results"), exist_ok=True)
    with open(os.path.join(HERE, "..", "results", "mass_properties.json"), "w") as f:
        json.dump(res, f, indent=2)
    for n in TARGET_MASS:
        p = res[n]
        print(f"{n:35s} m(rho)={p['mass_from_density_g']:8.2f} g  target={p['mass_target_g']:8.2f} g  "
              f"scale={p['density_scale']:.4f}  COM(mm)={np.round(p['com_mm'],2)}")
    print(json.dumps(res["derived"], indent=2))


if __name__ == "__main__":
    main()
