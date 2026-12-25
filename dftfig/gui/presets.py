"""Curated medicinal-chemistry workflow presets and config-diff helpers.

Pure Python (zero PySide6 imports) so presets and active-diff logic are testable
in headless CLI environments as well as inside the PySide6 Desktop Studio.
"""
from __future__ import annotations

import copy
from dataclasses import dataclass

from .. import config as C
from .. import params as P

#: User project & machine keys ALWAYS preserved when applying any workflow preset.
PRESERVED_KEYS: tuple[str, ...] = (
    "molecules.structure_source",
    "molecules.sdf_dir",
    "molecules.sdf_pattern",
    "molecules.xyz_dir",
    "molecules.name_from",
    "molecules.definitions",
    "molecules.only",
    "molecules.limit",
    "molecules.charge_mode",
    "molecules.charge",
    "molecules.charges",
    "molecules.multiplicity_mode",
    "molecules.multiplicity",
    "molecules.multiplicities",
    "molecules.protonation_ph",
    "execution.orca_path",
    "execution.work_dir",
    "execution.scratch_dir",
    "execution.nprocs",
    "execution.maxcore_mb",
    "execution.max_parallel_jobs",
    "execution.timeout_min",
    "execution.resume",
    "render.pymol_path",
)


@dataclass(frozen=True)
class WorkflowPreset:
    id: str
    title: str
    subtitle: str
    badges: tuple[str, ...]
    overrides: dict[str, object]
    signature: dict[str, object]
    tone: str = "accent"


WORKFLOW_PRESETS: tuple[WorkflowPreset, ...] = (
    WorkflowPreset(
        id="drug_series",
        title="Drug Series (Standard)",
        subtitle="Publication-grade optimization, triple-zeta properties, frontier orbitals, MEP, speciation, MLP and CNS MPO.",
        badges=("r2SCAN-3c // ωB97X-D4/def2-TZVP", "SMD water", "4 figures"),
        overrides={
            "molecules.protonation_ph": None,
            "theory.functional": "r2SCAN-3c",
            "theory.dispersion": "none",
            "theory.run_freq": True,
            "theory.stability_check": False,
            "solvation.model": "SMD",
            "solvation.solvents": ["water"],
            "property.enabled": True,
            "property.functional_sp": "wB97X-D4",
            "property.basis_sp": "def2-TZVP",
            "property.population": "Hirshfeld",
            "property.koopmans_mode": "both",
            "fukui.enabled": True,
            "nmr.enabled": False,
            "uvvis.enabled": False,
            "ensemble.enabled": False,
            "strain.enabled": False,
            "export.charges": False,
            "cubes.enabled": True,
            "cubes.esp": True,
            "figures.reference_solvent": "water",
            "figures.which": ["frontier_orbitals", "speciation", "lipophilicity", "mpo_metabolism"],
        },
        signature={
            "theory.functional": "r2SCAN-3c",
            "property.functional_sp": "wB97X-D4",
            "molecules.protonation_ph": None,
            "strain.enabled": False,
            "export.charges": False,
            "nmr.enabled": False,
            "theory.stability_check": False,
            "figures.which": ["frontier_orbitals", "speciation", "lipophilicity", "mpo_metabolism"],
        },
        tone="accent",
    ),
    WorkflowPreset(
        id="physiological_ph",
        title="Physiological pH 7.4 Series",
        subtitle="Automatically generates dominant protonation microspecies at pH 7.4 before DFT while evaluating logP/MPO on neutral parents.",
        badges=("protonation_ph = 7.4", "SMD water", "Auto ion states"),
        overrides={
            "molecules.protonation_ph": 7.4,
            "theory.functional": "r2SCAN-3c",
            "theory.dispersion": "none",
            "theory.run_freq": True,
            "solvation.model": "SMD",
            "solvation.solvents": ["water"],
            "property.enabled": True,
            "property.functional_sp": "wB97X-D4",
            "property.basis_sp": "def2-TZVP",
            "property.population": "Hirshfeld",
            "fukui.enabled": True,
            "strain.enabled": False,
            "export.charges": False,
            "nmr.enabled": False,
            "cubes.enabled": True,
            "cubes.esp": True,
            "figures.reference_solvent": "water",
            "figures.which": ["frontier_orbitals", "speciation", "lipophilicity", "mpo_metabolism"],
        },
        signature={
            "molecules.protonation_ph": 7.4,
            "strain.enabled": False,
            "export.charges": False,
            "nmr.enabled": False,
        },
        tone="violet",
    ),
    WorkflowPreset(
        id="pose_strain",
        title="Docked Pose Strain Check",
        subtitle="Evaluates H-relaxed conformational strain (ΔE_strain) and symmetry-corrected heavy-atom RMSD for 3D docked or crystal poses.",
        badges=("strain.enabled", "OptimizeHydrogens", "Perola triage"),
        overrides={
            "molecules.use_sdf_geometry": True,
            "theory.functional": "r2SCAN-3c",
            "theory.dispersion": "none",
            "theory.run_freq": True,
            "solvation.model": "SMD",
            "solvation.solvents": ["water"],
            "property.enabled": True,
            "property.functional_sp": "wB97X-D4",
            "property.basis_sp": "def2-TZVP",
            "property.population": "Hirshfeld",
            "fukui.enabled": False,
            "strain.enabled": True,
            "strain.relax_hydrogens": True,
            "export.charges": False,
            "nmr.enabled": False,
            "cubes.enabled": True,
            "cubes.esp": True,
            "figures.reference_solvent": "water",
            "figures.which": ["frontier_orbitals"],
        },
        signature={
            "strain.enabled": True,
            "strain.relax_hydrogens": True,
        },
        tone="warn",
    ),
    WorkflowPreset(
        id="charge_prep",
        title="MD & Docking Charge Prep",
        subtitle="Computes ORCA RESP charges on optimized geometries and exports exact integer-conserved .mol2, .pqr and .sdf files.",
        badges=("RESP charges", ".mol2 / .pqr / .sdf", "Symmetry-avg"),
        overrides={
            "theory.functional": "r2SCAN-3c",
            "theory.dispersion": "none",
            "theory.run_freq": True,
            "solvation.model": "SMD",
            "solvation.solvents": ["water"],
            "property.enabled": True,
            "property.functional_sp": "wB97X-D4",
            "property.basis_sp": "def2-TZVP",
            "property.population": "RESP",
            "fukui.enabled": False,
            "cubes.enabled": False,
            "cubes.esp": False,
            "strain.enabled": False,
            "nmr.enabled": False,
            "export.charges": True,
            "export.charge_scheme": "RESP",
            "export.symmetry_average": True,
            "export.formats": ["mol2", "pqr", "sdf"],
            "figures.reference_solvent": "water",
            "figures.which": ["speciation"],
        },
        signature={
            "property.population": "RESP",
            "export.charges": True,
            "export.charge_scheme": "RESP",
        },
        tone="ok",
    ),
    WorkflowPreset(
        id="nmr_microsolv",
        title="1H + 13C NMR & Microsolvation",
        subtitle="GIAO 1H and 13C chemical shifts against TMS with 4 explicit DMSO solvent molecules and self-healing cluster restarts.",
        badges=("1H + 13C GIAO", "PBE0/pcSseg-2", "4 explicit DMSO"),
        overrides={
            "theory.functional": "r2SCAN-3c",
            "theory.dispersion": "none",
            "theory.run_freq": True,
            "solvation.model": "SMD",
            "solvation.solvents": ["dmso"],
            "property.enabled": True,
            "property.functional_sp": "wB97X-D4",
            "property.basis_sp": "def2-TZVP",
            "property.population": "Hirshfeld",
            "fukui.enabled": False,
            "strain.enabled": False,
            "export.charges": False,
            "nmr.enabled": True,
            "nmr.nuclei": "H,C",
            "nmr.functional": "PBE0",
            "nmr.basis": "pcSseg-2",
            "nmr.explicit_solvent": 4,
            "nmr.cluster_xtb_preopt": True,
            "nmr.cluster_max_restarts": 2,
            "cubes.enabled": True,
            "cubes.esp": True,
            "figures.reference_solvent": "dmso",
            "figures.which": ["nmr_spectrum", "frontier_orbitals"],
        },
        signature={
            "nmr.enabled": True,
            "nmr.nuclei": "H,C",
        },
        tone="accent",
    ),
    WorkflowPreset(
        id="covalent_warhead",
        title="Covalent Warhead Reactivity",
        subtitle="Maps local electrophilicity (ω_k+) and dual descriptor (Δf_k) for Michael acceptors, nitriles and covalent inhibitors.",
        badges=("ω_k+ & Δf_k figure", "Delta-SCF + Fukui", "ESP σ-holes"),
        overrides={
            "theory.functional": "r2SCAN-3c",
            "theory.dispersion": "none",
            "theory.run_freq": True,
            "solvation.model": "SMD",
            "solvation.solvents": ["water"],
            "property.enabled": True,
            "property.functional_sp": "wB97X-D4",
            "property.basis_sp": "def2-TZVP",
            "property.population": "Hirshfeld",
            "property.koopmans_mode": "both",
            "fukui.enabled": True,
            "strain.enabled": False,
            "export.charges": False,
            "nmr.enabled": False,
            "cubes.enabled": True,
            "cubes.esp": True,
            "figures.reference_solvent": "water",
            "figures.which": ["covalent_reactivity", "frontier_orbitals", "mpo_metabolism"],
        },
        signature={
            "fukui.enabled": True,
            "figures.which": ["covalent_reactivity", "frontier_orbitals", "mpo_metabolism"],
        },
        tone="bad",
    ),
    WorkflowPreset(
        id="open_shell_tm",
        title="Radicals & Heavy / Metal Complexes",
        subtitle="Unrestricted DFT with SCF stability checks, GFN2-xTB pre-optimization, def2-ECP handling and spin-density maps.",
        badges=("UKS + StabPerform", "xTB pre-opt", "spin_density"),
        overrides={
            "conformers.xtb_preopt": True,
            "theory.functional": "wB97X-D4",
            "theory.dispersion": "none",
            "theory.basis_opt": "def2-SVP",
            "theory.run_freq": True,
            "theory.stability_check": True,
            "solvation.model": "SMD",
            "solvation.solvents": ["water"],
            "property.enabled": True,
            "property.functional_sp": "",
            "property.basis_sp": "def2-TZVP",
            "property.population": "Hirshfeld",
            "fukui.enabled": True,
            "strain.enabled": False,
            "export.charges": False,
            "nmr.enabled": False,
            "cubes.enabled": True,
            "cubes.esp": True,
            "figures.reference_solvent": "water",
            "figures.which": ["spin_density", "frontier_orbitals"],
        },
        signature={
            "theory.stability_check": True,
            "conformers.xtb_preopt": True,
        },
        tone="violet",
    ),
)

PRESET_BY_ID: dict[str, WorkflowPreset] = {p.id: p for p in WORKFLOW_PRESETS}


def apply_workflow_preset(cfg: dict, preset_id: str) -> dict:
    """Return a repaired copy of ``cfg`` configured for ``preset_id``.

    User project paths, molecule definitions/selections, charge/spin overrides,
    and machine resource settings in ``PRESERVED_KEYS`` are strictly preserved.
    """
    preset = PRESET_BY_ID[preset_id]
    out = P.defaults()
    for key in PRESERVED_KEYS:
        sec, name = key.split(".", 1)
        if sec in cfg and name in cfg[sec]:
            out[sec][name] = copy.deepcopy(cfg[sec][name])
    for key, val in preset.overrides.items():
        sec, name = key.split(".", 1)
        out.setdefault(sec, {})[name] = copy.deepcopy(val)
    C.repair(out)
    return out


def active_preset_id(cfg: dict) -> str | None:
    """Return the matching preset ID if ``cfg`` matches a preset's signature, else None."""
    for preset in WORKFLOW_PRESETS:
        matched = True
        for key, expected in preset.signature.items():
            actual = C.get(cfg, key)
            if isinstance(expected, list):
                if not (isinstance(actual, list) and set(expected) == set(actual)):
                    matched = False
                    break
            elif actual != expected:
                matched = False
                break
        if matched:
            return preset.id
    return None


def diff_from_defaults(cfg: dict) -> dict[str, tuple[object, object]]:
    """Map ``param.key -> (current_value, default_value)`` for every non-default parameter."""
    diffs: dict[str, tuple[object, object]] = {}
    for key, p in P.ALL_PARAMS.items():
        cur = C.get(cfg, key)
        if cur != p.default:
            diffs[key] = (cur, p.default)
    return diffs
