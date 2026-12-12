"""Bolt-on counterweight options for the representative crank section.

The counterweight is modelled as a tungsten-alloy annular sector centred opposite the
crank-pin (R_in, R_out, half-angle β, axial thickness t).  For a required unbalance U the
mass is m = U / r̄ with the sector centroid
        r̄ = (2/3) (R_out³ - R_in³)/(R_out² - R_in²) · sin β / β
and the inertia about the main axis is I = ½ ρ t (2β) (R_out⁴ - R_in⁴).
"""
import numpy as np
import params as P


def sector_props(R_in=P.CW_R_IN, R_out=P.CW_R_OUT, beta=P.CW_HALF_ANGLE):
    rbar = (2 / 3) * (R_out**3 - R_in**3) / (R_out**2 - R_in**2) * np.sin(beta) / beta
    area = beta * (R_out**2 - R_in**2)
    return rbar, area


def design(U, rho=P.CW_DENSITY, label=""):
    rbar, area = sector_props()
    m = U / rbar if U > 0 else 0.0
    t = m / (rho * area)
    I = 0.5 * rho * t * 2 * P.CW_HALF_ANGLE * (P.CW_R_OUT**4 - P.CW_R_IN**4)
    return dict(label=label, unbalance=U, mass=m, rbar=rbar, thickness=t, I_O=I, rho=rho,
                fits=t <= P.CW_MAX_THICK)


def unbalances():
    m_rot, m_rec = P.two_mass_split()
    U_crank = P.M_CRANK * P.E_CRANK
    U_rod = m_rot * P.R
    U_rec = (P.M_PISTON + m_rec) * P.R
    return U_crank, U_rod, U_rec


def options():
    """The counterweight cases studied (fraction of reciprocating mass balanced)."""
    U_crank, U_rod, U_rec = unbalances()
    U_rot = U_crank + U_rod
    return {
        "none": None,
        "crank only": design(U_crank, label="crank only"),
        "100% rotating": design(U_rot, label="100% rotating"),
        "rot + 50% recip": design(U_rot + 0.5 * U_rec, label="rot + 50% recip"),
        "rot + 100% recip": design(U_rot + 1.0 * U_rec, label="rot + 100% recip"),
    }


def by_fraction(f_recip):
    U_crank, U_rod, U_rec = unbalances()
    return design(U_crank + U_rod + f_recip * U_rec, label=f"rot + {f_recip:.0%} recip")


if __name__ == "__main__":
    U_crank, U_rod, U_rec = unbalances()
    print(f"U_crank={U_crank*1e3:.3f}  U_rod_rot={U_rod*1e3:.3f}  U_recip={U_rec*1e3:.3f}  (kg·mm/1000 = kg·m·1e-3)")
    for k, d in options().items():
        if d is None:
            print(f"{k:18s} -"); continue
        print(f"{k:18s} m={d['mass']*1e3:7.1f} g  t={d['thickness']*1e3:5.2f} mm  I={d['I_O']*1e6:7.1f} kg·mm²  fits={d['fits']}"
              f"  (steel t={d['thickness']*P.CW_DENSITY/7850*1e3:5.1f} mm)")


def sector_mesh(cw, n=60):
    """Closed triangle mesh (trimesh) of the counterweight in CAD coordinates (metres).
    Centred opposite the crank-pin, i.e. pointing -y from the main axis at (0, -r)."""
    import trimesh
    t = cw["thickness"]; z0, z1 = P.CW_Z_CENTRE - t / 2, P.CW_Z_CENTRE + t / 2
    ang = -np.pi / 2 + np.linspace(-P.CW_HALF_ANGLE, P.CW_HALF_ANGLE, n)
    outer = np.c_[P.CW_R_OUT * np.cos(ang), P.CW_R_OUT * np.sin(ang) - P.R]
    inner = np.c_[P.CW_R_IN * np.cos(ang[::-1]), P.CW_R_IN * np.sin(ang[::-1]) - P.R]
    ring = np.vstack([outer, inner])                    # 2n polygon vertices (CCW)
    m = len(ring)
    V = np.vstack([np.c_[ring, np.full(m, z0)], np.c_[ring, np.full(m, z1)]])
    F = []
    for i in range(n - 1):                              # caps: quads between outer i and inner
        o0, o1 = i, i + 1
        i0, i1 = 2 * n - 1 - i, 2 * n - 2 - i
        F += [[o0, i0, o1], [o1, i0, i1]]
        F += [[o0 + m, o1 + m, i0 + m], [o1 + m, i1 + m, i0 + m]]
    for i in range(m):                                  # side walls
        j = (i + 1) % m
        F += [[i, j, i + m], [j, j + m, i + m]]
    mesh = trimesh.Trimesh(V, np.array(F), process=True)
    mesh.fix_normals()
    return mesh


def export_meshes(outdir):
    import os
    os.makedirs(outdir, exist_ok=True)
    for k, cw in options().items():
        if cw is None:
            continue
        m = sector_mesh(cw)
        fn = os.path.join(outdir, f"counterweight_{k.replace(' ', '_').replace('%', 'pct').replace('+', 'plus')}.stl")
        m.export(fn)
        # sanity: mesh volume x density reproduces design mass
        print(f"{k:18s} t={cw['thickness']*1e3:5.2f} mm  mesh mass={m.volume*cw['rho']*1e3:7.1f} g "
              f"(design {cw['mass']*1e3:7.1f} g)  mesh r̄={-(m.center_mass[1]+P.R)*1e3:5.2f} mm "
              f"(design {cw['rbar']*1e3:5.2f})")
