import pandas as pd

EH_TO_KJ_MOL = 2625.49962

# Put your monomer energy here (Hartree):
E_mono = -118.837410220974  # <-- replace with your monomer FINAL SINGLE POINT ENERGY

df = pd.read_csv("orca_scan/results.csv")
df["Eint_Eh"] = df["Final_Eh"] - 2.0 * E_mono
df["Eint_kJmol"] = df["Eint_Eh"] * EH_TO_KJ_MOL

# Shift so farthest distance ~0 (optional but helpful)
df["Eint_kJmol_shift"] = df["Eint_kJmol"] - df["Eint_kJmol"].iloc[-1]

print(df[["R_A", "Eint_kJmol_shift"]])
df.to_csv("orca_scan/interaction_curve.csv", index=False)
print("\nWrote orca_scan/interaction_curve.csv")

