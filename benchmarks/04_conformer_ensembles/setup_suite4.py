#!/usr/bin/env python3
"""Regenerate the Suite 4a input structures (already shipped in 4a_ensemble_nmr_cdcl3/molecules).
RDKit ETKDG, 50 conformers, seed 42, MMFF94s; the lowest-energy one is written with explicit H.
The atom order of these SDFs defines heavy_atoms_0based in reference_nmr_1h_TEMPLATE.csv - do not
regenerate them after filling in the reference file unless you re-check the mapping."""
from pathlib import Path
from rdkit import Chem
from rdkit.Chem import AllChem
MOLS = {"Ibuprofen": "CC(C)Cc1ccc(cc1)C(C)C(=O)O",
        "Lidocaine": "CCN(CC)CC(=O)Nc1c(C)cccc1C",
        "Propranolol": "CC(C)NC[C@@H](O)COc1cccc2ccccc12",   # (S)-propranolol, free base
        "Caffeine": "Cn1cnc2c1c(=O)n(C)c(=O)n2C"}             # rigid control
out = Path(__file__).parent / "4a_ensemble_nmr_cdcl3" / "molecules"; out.mkdir(parents=True, exist_ok=True)
for name, smi in MOLS.items():
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    cids = AllChem.EmbedMultipleConfs(m, 50, randomSeed=42)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000, mmffVariant="MMFF94s")
    best = min(range(len(res)), key=lambda i: res[i][1])
    m.SetProp("_Name", name)
    Chem.MolToMolFile(m, str(out / f"{name}.sdf"), confId=cids[best])
    print(name, "->", out / f"{name}.sdf")
