"""Heavy-atom graph: the metabolism maps pair one value per non-hydrogen atom.

PubChem's 3D record of metformin carries an E double bond on C=N whose stereochemistry
is defined by the imine hydrogen. ``Chem.RemoveHs`` with default parameters keeps that
hydrogen, so the "heavy-atom" graph has one atom more than there are heavy atoms and the
similarity-map call fails with a size mismatch (seen on a real run, RDKit 2025.03.3).
"""
from __future__ import annotations

import numpy as np
from rdkit import Chem

from dftfig import molecules as M
from dftfig.figures import mpo_metabolism

METFORMIN_E = "[H]/N=C(/N=C(N([H])[H])N([H])[H])N(C([H])([H])[H])C([H])([H])[H]"


def _mol(smiles: str) -> Chem.Mol:
    params = Chem.SmilesParserParams()
    params.removeHs = False
    return Chem.MolFromSmiles(smiles, params)


def _n_heavy(mol: Chem.Mol) -> int:
    return sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() > 1)


def test_default_removehs_keeps_the_stereo_defining_hydrogen():
    # Guards the premise: if RDKit stops doing this, the helper is simply redundant.
    kept = Chem.RemoveHs(_mol(METFORMIN_E))
    assert kept.GetNumAtoms() == _n_heavy(kept) + 1


def test_heavy_atom_mol_has_exactly_the_non_hydrogen_atoms():
    mol = _mol(METFORMIN_E)
    heavy = M.heavy_atom_mol(mol)
    assert heavy.GetNumAtoms() == _n_heavy(mol) == 9
    assert all(a.GetAtomicNum() > 1 for a in heavy.GetAtoms())


def test_heavy_atom_order_is_unchanged():
    mol = _mol(METFORMIN_E)
    expected = [a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    assert [a.GetSymbol() for a in M.heavy_atom_mol(mol).GetAtoms()] == expected


def test_plain_molecule_is_unaffected():
    mol = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1O"))
    assert M.heavy_atom_mol(mol).GetNumAtoms() == 7


def test_metabolism_map_draws_for_the_stereo_hydrogen_case():
    mol = _mol(METFORMIN_E)
    weights = np.linspace(0.0, 0.1, _n_heavy(mol))
    image = mpo_metabolism._som_image(mol, weights)
    assert image.ndim == 3 and image.shape[0] > 50
