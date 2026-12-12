# AI usage log

The assignment encourages AI tools, but requires that the system choice and high-level decisions come from the student. This file records what was used, how it was prompted, and what was checked or corrected.

## Tools

| Tool | Used for |
|---|---|
| **Perplexity Computer** (agent mode; orchestrator model Claude) | Project planning, the Python analysis code, STEP mass-property extraction, figures, animations, README and derivation drafts |
| CAD software ✏️ (confirm: STEP header says Autodesk Translation Framework, i.e. Fusion 360) | All CAD: piston, con-rod, crankshaft section, full V10 crank, STEP export positioned at TDC. **Done by me, no AI.** |

## Decisions made by me (not the AI)

- System choice: a piston and crankshaft from a **3.0 L V10 race engine**, analysed as a single cylinder.
- All CAD geometry, materials, and measured masses and COM locations.
- Operating point: **14 000 rpm**.
- Scope: a single piston and pin, the con-rod, and a representative crank section. The full crank is reference only.
- The design question: **exploring bolt-on counterweight options**.
- That a gas-pressure curve should be included.

## Choices the AI made that I reviewed

| AI choice | Why it is reasonable / what I checked |
|---|---|
| Material densities (2618 Al, Ti-6Al-4V, steel) for the CAD inertia | The CAD volumes reproduce my measured masses within 0.13%, and the COMs within 0.03 mm |
| Pressure model inputs: CR 13.5, Wiebe −22°/52°, VE 1.1, AFR 12.8 | Gives 104 bar peak at 11° ATDC, IMEP 16.3 bar and about 760 hp for the V10 at 14 000 rpm, which is plausible for the era |
| Counterweight as a tungsten sector, $R_{in}$ 33 mm, $R_{out}$ 62 mm, ±70°, inside the web band | Measured from the crank STEP: the web spans z = 10–25 mm and its tail ends 32 mm from the main axis. The 62 mm envelope leaves about 16 mm to the piston skirt at BDC |
| $J_{ext}$ = 500 kg·mm² for the free-motion run | An assumption. It only affects §8, and it is stated in the README |

## Errors caught and corrected during development

These were found by the validation script or by inspecting plots, and fixed before the results were finalized:

1. **Counterweight placement.** The first sizing put the counterweight's inner radius at 22 mm, implicitly in the rod plane. That would hit the rod shank near BDC. It was moved into the crank-web axial band, from z = 10 to 25 mm, and resized.
2. **Series-error test.** The first check assumed the 2-term series error was λ³/4. The validation failed, and the correct leading error is ≈ λ³/2, from the cos 2θ and cos 4θ terms together. The test was replaced with a convergence-ratio test, which shows an ≈ 8× error drop when λ is halved.
3. **Hidden global in kinematics.** `crank_angles()` used the global λ even when a different rod length was passed. The convergence test exposed this, and it was fixed by passing λ explicitly.
4. **Free-motion plot window.** The "last cycle" was cut at an arbitrary angle rather than at a firing-TDC boundary, and the mean speed drifted above 14 000 rpm. It was fixed by windowing on whole 720° cycles and tuning the start speed with a secant iteration so the mean is exactly 14 000 rpm.
5. **Figure fixes.** Overlapping axes, clipped polar plots, invisible acceleration arrows, and an ambiguous sign label on the rod axial force. The rod force is now plotted at both ends with "+ = compression".

## How I verified the AI output

- `src/verify.py`: 22 independent checks, all passing (see README §9). Key checks include Newton–Euler vs. Lagrange torque, ∮T dθ = ∮p dV, finite-difference derivatives, and the CAD feature positions.
- Hand checks: $a_{TDC}=r\omega^2(1+\lambda)$ = 63.4 km/s², and the mean torque matches IMEP·V_d/4π = 38.6 N·m.
