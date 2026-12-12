# Derivation: kinematics and dynamics of the slider-crank

This is the full derivation behind `src/kinematics.py`, `src/dynamics.py` and `src/simulate_free.py`.
Notation follows `docs/frames.png`.

| Symbol | Meaning | Value |
|---|---|---|
| $r$ | crank radius = stroke/2 | 24.5 mm |
| $l$ | con-rod centre distance | 120 mm |
| $\lambda = r/l$ | crank-rod ratio | 0.2042 |
| $l_G$ | big-end centre → rod COM | 37.256 mm |
| $m_p$ | piston + pin | 0.35778 kg |
| $m_r$, $I_G$ | rod assembly mass, inertia about COM (z) | 0.325842 kg, 8.394×10⁻⁴ kg·m² (from CAD) |
| $m_c$, $e_c$, $I_O$ | crank section mass, COM offset, inertia about main axis | 0.435922 kg, 9.42 mm, 2.544×10⁻⁴ kg·m² (from CAD) |
| $\theta,\ \omega=\dot\theta,\ \alpha=\ddot\theta$ | crank angle from TDC (CCW about $+z_O$) | ω = 1466.1 rad/s at 14 000 rpm |
| $\phi$ | rod obliquity (angle between rod and bore axis) | |

## 1. Position (loop closure)

Vector loop $\vec r_{OA} + \vec r_{AP} = \vec r_{OP}$ with $P$ constrained to the bore axis ($x=0$):

$$
\vec r_A = r\begin{bmatrix}-\sin\theta\\ \cos\theta\end{bmatrix},\qquad
\vec r_P = \begin{bmatrix}0\\ y_P\end{bmatrix},\qquad
\vec r_{AP} = l\begin{bmatrix}\sin\phi\\ \cos\phi\end{bmatrix}
$$

The $x$-component gives the obliquity constraint, and the $y$-component gives the piston position:

$$
l\sin\phi = r\sin\theta \;\Rightarrow\; \sin\phi=\lambda\sin\theta,\qquad
y_P = r\cos\theta + l\cos\phi = r\cos\theta + \sqrt{l^2 - r^2\sin^2\theta}
$$

The rod COM sits on the line $AP$: $\ \vec r_G = \vec r_A + \tfrac{l_G}{l}(\vec r_P-\vec r_A)$.

Expressed in the rod frame $\{R\}$, the rod is rotated by $-\phi$ about $z$: ${}^O\!R_R = R_z(-\phi)$. The crank frame is ${}^O\!R_C=R_z(\theta)$.

## 2. Velocity

Differentiate $\sin\phi=\lambda\sin\theta$:

$$
\dot\phi = \frac{\lambda\cos\theta}{\cos\phi}\,\omega ,\qquad \omega_{rod} = -\dot\phi\ \ (\text{about } +z)
$$

$$
\vec v_A = r\omega\begin{bmatrix}-\cos\theta\\ -\sin\theta\end{bmatrix},\qquad
\dot y_P = -r\omega\sin\theta - l\dot\phi\sin\phi ,\qquad
\vec v_G = \vec v_A + \tfrac{l_G}{l}(\vec v_P-\vec v_A)
$$

Rigid-body check: $\vec v_P = \vec v_A + \vec\omega_{rod}\times\vec r_{AP}$. This is verified numerically to about 10⁻¹⁶ in `verify.py`.

## 3. Acceleration

$$
\ddot\phi = \frac{\lambda(\alpha\cos\theta-\omega^2\sin\theta) + \dot\phi^2\sin\phi}{\cos\phi},\qquad \alpha_{rod}=-\ddot\phi
$$

$$
\vec a_A = r\begin{bmatrix}\omega^2\sin\theta-\alpha\cos\theta\\ -\omega^2\cos\theta-\alpha\sin\theta\end{bmatrix},\qquad
\ddot y_P = -r(\omega^2\cos\theta+\alpha\sin\theta) - l(\dot\phi^2\cos\phi+\ddot\phi\sin\phi)
$$

$\vec a_G$ follows from the same linear interpolation. Equivalently, $\vec a_G=\vec a_A+\vec\alpha_{rod}\times\vec r_{AG}-\omega_{rod}^2\vec r_{AG}$.

**Series form.** Expand $\sqrt{1-\lambda^2\sin^2\theta}$ binomially. With $x$ measured down from TDC, this gives the classic primary and secondary harmonics:

$$
\ddot x \approx r\omega^2\left(\cos\theta + \lambda\cos2\theta\right) + \mathcal O(\lambda^3)
$$

The first neglected terms are $\tfrac{\lambda^3}{4}(\cos2\theta-\cos4\theta)$, so the error is about $\lambda^3/2 = 0.43\%$ of $r\omega^2$. `verify.py` confirms this, and also confirms the error falls 8× when λ is halved.

## 4. Newton–Euler (prescribed crank speed)

The free-body diagrams use these forces. $\vec F_A$ is the force of the crank-pin on the rod and $\vec F_P$ is the force of the gudgeon pin on the rod. $N\hat x$ is the cylinder wall on the piston. $F_g=(p-p_{cc})A_p$ is the gas force, and $\vec F_O$ is the main bearing on the crank. $T_{in}$ is the torque the rest of the crankshaft applies to this throw.

Piston (translation only):
$$ m_p\ddot y_P = -F_{P,y} - F_g - m_pg ,\qquad 0 = -F_{P,x}+N $$

Rod:
$$ m_r\vec a_G = \vec F_A+\vec F_P - m_r g\hat y ,\qquad I_G\,\alpha_{rod} = \vec r_{GA}\times\vec F_A + \vec r_{GP}\times\vec F_P $$

Crank (COM at $\vec r_C$, including any counterweight):
$$ m_c\vec a_C = \vec F_O-\vec F_A-m_cg\hat y ,\qquad I_O\alpha = T_{in} - \vec r_A\times\vec F_A - \vec r_C\times m_cg\hat y $$

The piston $y$-equation gives $F_{P,y}$ directly. The three rod equations are then linear in $(F_{P,x},F_{A,x},F_{A,y})$. Eliminating $F_{A,x}=m_ra_{G,x}-F_{P,x}$ from the moment equation gives

$$
F_{P,x} = \frac{I_G\alpha_{rod} - r_{GA,x}F_{A,y} + r_{GA,y}\,m_ra_{G,x} - r_{GP,x}F_{P,y}}{r_{GA,y}-r_{GP,y}},
\qquad r_{GA,y}-r_{GP,y} = -l\cos\phi \neq 0
$$

Then $N=F_{P,x}$, $\vec F_O = m_c\vec a_C+\vec F_A+m_cg\hat y$, and the engine output torque is $T_{out}=-T_{in}$.

**Shaking force** on the block is $\vec F_{sh} = -\left(m_p\vec a_P + m_r\vec a_G + m_c\vec a_C\right)$. Gas force cancels between the head and the piston. `verify.py` checks that $-\vec F_O - N\hat x + F_g\hat y = \vec F_{sh}$.

## 5. Lagrange / Eksergian equation (free crank speed)

The mechanism has one DOF, $\theta$. Kinetic energy is $T=\tfrac12 J(\theta)\dot\theta^2$ with

$$
J(\theta) = I_O + m_p\left(\frac{dy_P}{d\theta}\right)^2 + m_r\left|\frac{d\vec r_G}{d\theta}\right|^2 + I_G\left(\frac{d\phi}{d\theta}\right)^2 + J_{ext}
$$

Lagrange's equation gives the Eksergian equation of motion:

$$
J(\theta)\ddot\theta + \tfrac12 J'(\theta)\dot\theta^2 = Q_{gas}(\theta)+Q_{grav}(\theta)-T_{load},\qquad Q_{gas}=-F_g\frac{dy_P}{d\theta}
$$

At constant speed, the inertia torque reduces to $T_{out}^{inertia} = -\tfrac12 J'(\theta)\,\omega^2$. This is an independent check on the Newton–Euler solution, and the two agree to 8×10⁻¹⁶.

## 6. Counterweight

The counterweight is an annular sector of tungsten alloy opposite the pin, with $R_{in}=33$ mm, $R_{out}=62$ mm and half-angle $\beta=70°$. Its centroid radius and inertia are

$$
\bar r = \frac23\frac{R_{out}^3-R_{in}^3}{R_{out}^2-R_{in}^2}\frac{\sin\beta}{\beta}=37.7\text{ mm},\qquad
I_{cw}=\tfrac12\rho t(2\beta)(R_{out}^4-R_{in}^4)
$$

The required unbalance for each option is

$$
U = \underbrace{m_ce_c}_{\text{crank}} + \underbrace{m_r\frac{l-l_G}{l}r}_{\text{rod rotating part}} + f\underbrace{\left(m_p + m_r\frac{l_G}{l}\right)r}_{\text{reciprocating}}
$$

with $m=U/\bar r$ and $t=m/(\rho\beta(R_{out}^2-R_{in}^2))$.

The two-mass rod split is used only to size the counterweight. All force results use the exact rod inertia $I_G$, which differs from the two-mass value $m_r l_G(l-l_G)$ by −16%.
