EH_TO_KJ_MOL = 2625.49962

# >>> PUT YOUR MONOMER ENERGY HERE (Hartree) <<<
E_mono =  -118.837410220974   # <-- REPLACE with monomer FINAL SINGLE POINT ENERGY

# Read results.csv
rows = []
with open("orca_scan/results.csv", "r") as f:
    header = f.readline()
    for line in f:
        if not line.strip():
            continue
        R, E, rc = line.strip().split(",")
        if E == "":
            continue
        rows.append((float(R), float(E)))

# Compute interaction energies
interaction = []
for R, E_dimer in rows:
    Eint_Eh = E_dimer - 2.0 * E_mono
    Eint_kJ = Eint_Eh * EH_TO_KJ_MOL
    interaction.append((R, Eint_kJ))

# Shift so the largest R is ~0
shift = interaction[-1][1]
interaction_shifted = [(R, E - shift) for R, E in interaction]

# Write output
with open("orca_scan/interaction_curve.csv", "w") as f:
    f.write("R_A,Eint_kJmol_shifted\n")
    for R, E in interaction_shifted:
        f.write(f"{R:.4f},{E:.8f}\n")

# Print to screen
print("R (Å)    E_int (kJ/mol, shifted)")
for R, E in interaction_shifted:
    print(f"{R:6.2f}   {E:10.4f}")

print("\nWrote orca_scan/interaction_curve.csv")

