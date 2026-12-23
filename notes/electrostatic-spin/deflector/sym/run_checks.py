"""Run every analytical check of the deflector note."""
import runpy
from pathlib import Path

here = Path(__file__).resolve().parent
for name in (
    "step01_orbit.py",
    "step02_spin.py",
    "step03_vertical.py",
    "step04_relative.py",
    "step05_helix.py",
):
    print(f"===== {name}")
    runpy.run_path(str(here / name), run_name="__main__")
print("all deflector checks passed")
