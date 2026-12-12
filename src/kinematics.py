"""Exact planar kinematics of the slider-crank (in-line, zero pin offset).

Frames
------
{O}  inertial, origin on the main-bearing axis.  y_O along the cylinder axis toward the
     head, z_O along the crank axis, x_O = y_O x z_O.  Same orientation as the CAD.
{C}  crank-fixed, origin O, rotated by theta about z_O.  y_C points at the crank-pin.
{R}  rod-fixed, origin at big-end A, y_R along A->P.  Rotated by -phi relative to {O}.
{P}  piston-fixed, origin at gudgeon-pin P; pure translation along y_O.

theta : crank angle from TDC, positive counter-clockwise about +z_O.
phi   : rod obliquity, angle between the rod and the cylinder axis, l sin(phi) = r sin(theta).

Points of interest
------------------
O  main-bearing centre (fixed)            A  crank-pin / big-end centre (circular path)
G  con-rod centre of mass (elliptical-ish path)
P  gudgeon-pin centre (straight line)     C  crank-section COM (incl. counterweight)
"""
import numpy as np
from params import R, L, LAM, L_G


def crank_angles(theta, omega, alpha=0.0, lam=LAM):
    theta = np.asarray(theta, float)
    s, c = np.sin(theta), np.cos(theta)
    sphi = lam * s
    cphi = np.sqrt(1 - sphi**2)
    phi = np.arcsin(sphi)
    phid = lam * c * omega / cphi
    phidd = (lam * (c * alpha - s * omega**2) + sphi * phid**2) / cphi
    return phi, phid, phidd


def points(theta, omega, alpha=0.0, r=R, l=L, lg=L_G):
    """Return dict of position / velocity / acceleration (each shape (...,2)) for A, P, G
    plus rod angle, angular velocity, angular acceleration (about +z)."""
    theta = np.asarray(theta, float)
    s, c = np.sin(theta), np.cos(theta)
    phi, phid, phidd = crank_angles(theta, omega, alpha, lam=r / l)
    sp, cp = np.sin(phi), np.cos(phi)
    z = np.zeros_like(theta)

    # crank-pin A : r(-sin, cos)
    A = np.stack([-r * s, r * c], -1)
    vA = np.stack([-r * c * omega, -r * s * omega], -1)
    aA = np.stack([r * s * omega**2 - r * c * alpha, -r * c * omega**2 - r * s * alpha], -1)

    # gudgeon pin P : (0, r cos th + l cos phi)
    yP = r * c + l * cp
    vP = -r * s * omega - l * sp * phid
    aP = -r * (c * omega**2 + s * alpha) - l * (cp * phid**2 + sp * phidd)
    P = np.stack([z, yP], -1); VP = np.stack([z, vP], -1); AP = np.stack([z, aP], -1)

    # rod COM G = A + (lg/l)(P - A)
    k = lg / l
    Gp = A + k * (P - A); vG = vA + k * (VP - vA); aG = aA + k * (AP - aA)

    # rod angular kinematics about +z (rod rotates by -phi)
    return dict(A=A, vA=vA, aA=aA, P=P, vP=VP, aP=AP, G=Gp, vG=vG, aG=aG,
                phi=phi, w_rod=-phid, a_rod=-phidd)


def piston_series(theta, omega):
    """Classic two-term (Fourier) approximation, accurate to O(lambda^3)."""
    x = R * (1 - np.cos(theta)) + (R * LAM / 4) * (1 - np.cos(2 * theta))  # displacement from TDC
    v = R * omega * (np.sin(theta) + LAM / 2 * np.sin(2 * theta))          # downward speed
    a = R * omega**2 * (np.cos(theta) + LAM * np.cos(2 * theta))           # downward accel
    return x, v, a


def to_frame(vec, angle):
    """Express inertial-frame vectors in a frame rotated by `angle` about +z."""
    c, s = np.cos(angle), np.sin(angle)
    x, y = vec[..., 0], vec[..., 1]
    return np.stack([c * x + s * y, -s * x + c * y], -1)
