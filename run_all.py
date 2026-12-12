"""Reproduce every number, figure and animation in the README.

    python run_all.py            # everything (3-D render needs a display; on headless Linux use xvfb-run)
    python run_all.py --no-3d    # skip the pyvista CAD animation
"""
import subprocess, sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
steps = [["src/mass_properties.py"], ["src/verify.py"], ["src/analysis.py"], ["src/frames_diagram.py"],
         ["src/animate2d.py"]]
if "--no-3d" not in sys.argv:
    steps.append(["src/render3d.py"])
for s in steps:
    print(f"\n=== {' '.join(s)} ===", flush=True)
    subprocess.run([sys.executable, *s], cwd=HERE, check=True)
