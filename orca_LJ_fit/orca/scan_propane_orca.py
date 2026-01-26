#!/usr/bin/env python3
import os
import shutil
import subprocess
import numpy as np
from pathlib import Path

# -----------------------
# User settings
# -----------------------
ORCA_EXE = "orca"          # or full path, e.g. /opt/orca/orca
NPROCS = 8                 # adjust
DISTANCES_A = [3.5, 3.8, 4.1, 4.4, 4.7, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0]  # Å
METHOD_LINE = "! wB97X-D4 def2-TZVP def2/J RIJCOSX TightSCF"
DO_COUNTERPOISE = False     # BSSE correction recommended
MONOMER_XYZ = "propane.xyz"

# "Head-to-head" definition:
# - We place monomer A as-is (centered)
# - We rotate monomer B by 180° about y-axis (flip along x/z) to face A
# - Then translate B along +x by R
# If your monomer orientation isn't "headed", you can modify the rotation.
ROTATE_B_180_Y = True

# add an environment variable when launching ORCA
def run_cmd(cmd, cwd):
    env = os.environ.copy()
    env["OMP_NUM_THREADS"] = str(NPROCS)
    p = subprocess.run(cmd, cwd=cwd, env=env,
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout

# -----------------------
# Helpers
# -----------------------
def read_xyz(path):
    lines = Path(path).read_text().strip().splitlines()
    n = int(lines[0])
    atoms = []
    coords = []
    for line in lines[2:2+n]:
        parts = line.split()
        atoms.append(parts[0])
        coords.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return atoms, np.array(coords, dtype=float)

def write_orca_input(path, atomsA, coordsA, atomsB, coordsB,
                     ghostA=False, ghostB=False,
                     charge=0, mult=1):

    coord_lines = []

    # Monomer A
    for el, (x, y, z) in zip(atomsA, coordsA):
        sym = f"{el}:" if ghostA else el
        coord_lines.append(f"  {sym}  {x: .8f}  {y: .8f}  {z: .8f}")

    # Monomer B
    for el, (x, y, z) in zip(atomsB, coordsB):
        sym = f"{el}:" if ghostB else el
        coord_lines.append(f"  {sym}  {x: .8f}  {y: .8f}  {z: .8f}")

    blocks = []
    blocks.append(METHOD_LINE)
   # blocks.append(f"%pal nprocs {NPROCS} end")
    blocks.append("")
    blocks.append(f"* xyz {charge} {mult}")
    blocks.extend(coord_lines)
    blocks.append("*")

    Path(path).write_text("\n".join(blocks) + "\n")


def center_coords(coords):
    return coords - coords.mean(axis=0)

def rotate_y_180(coords):
    # rotation matrix for 180 degrees about y: (x,z) -> (-x,-z)
    R = np.array([[-1.0, 0.0,  0.0],
                  [ 0.0, 1.0,  0.0],
                  [ 0.0, 0.0, -1.0]])
    return coords @ R.T

def run_cmd(cmd, cwd):
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return p.returncode, p.stdout

def extract_energy(out_text):
    # ORCA prints: "FINAL SINGLE POINT ENERGY     -XXX.XXXXXXXX"
    for line in out_text.splitlines():
        if "FINAL SINGLE POINT ENERGY" in line:
            return float(line.split()[-1])
    return None

def extract_cp_summary(out_text):
    # Counterpoise output formatting can vary by ORCA version.
    # We'll return lines that contain "BSSE" or "counterpoise" as a hint.
    hits = []
    for line in out_text.splitlines():
        low = line.lower()
        if "bsse" in low or "counterpoise" in low:
            hits.append(line)
    return hits

# -----------------------
# Main
# -----------------------
def main():
    atoms, coords = read_xyz(MONOMER_XYZ)
    coordsA = center_coords(coords)

    coordsB = center_coords(coords.copy())
    if ROTATE_B_180_Y:
        coordsB = rotate_y_180(coordsB)

    results = []
    base = Path("orca_scan")
    base.mkdir(exist_ok=True)

    for R in DISTANCES_A:
        workdir = base / f"R_{R:.2f}A"
        workdir.mkdir(exist_ok=True)

        # translate monomer B along +x by R
        coordsB_R = coordsB.copy()
        coordsB_R[:, 0] += R

        inp = workdir / "dimer.inp"
        write_orca_input(inp, atoms, coordsA, atoms, coordsB_R)

        # Run ORCA
        rc, out = run_cmd([ORCA_EXE, "dimer.inp"], cwd=str(workdir))
        (workdir / "dimer.out").write_text(out)

        E = extract_energy(out)
        cp_lines = extract_cp_summary(out)

        results.append((R, E, rc, cp_lines[:5]))

        print(f"R={R:5.2f} Å  E={E}  rc={rc}")
        if DO_COUNTERPOISE and cp_lines:
            print("  CP hints:", " | ".join(cp_lines[:2]))

    # Save summary
    with (base / "results.csv").open("w") as f:
        f.write("R_A,Final_Eh,returncode\n")
        for R, E, rc, _ in results:
            f.write(f"{R:.4f},{'' if E is None else E:.12f},{rc}\n")

    print("\nDone. Results in orca_scan/results.csv")
    print("Tip: convert Eh to kJ/mol with 1 Eh = 2625.49962 kJ/mol.")

if __name__ == "__main__":
    main()

