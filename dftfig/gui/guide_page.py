"""Researcher Guide & DFT Method Primer page for the dftfig desktop GUI.

Provides pure-Python HTML builders (dark & light theme aware via ``themes.get_palette``)
and the ``GuidePage`` QWidget so medicinal and pharmaceutical chemists can understand
why dftfig was built, how to run it step-by-step, and how to choose DFT functionals,
dispersion corrections, and basis sets with confidence.
"""
from __future__ import annotations

from PySide6 import QtCore, QtGui, QtWidgets

from .themes import get_palette

GUIDE_TABS: list[tuple[str, str]] = [
    ("mission", "1. Why dftfig && Drug Discovery"),
    ("workflow", "2. How to Use (Workflow)"),
    ("functional", "3. Functionals (theory.functional)"),
    ("dispersion", "4. Dispersion (theory.dispersion)"),
    ("basis", "5. Basis Sets (basis_opt && basis_sp)"),
]


def _base_css(p: dict[str, str]) -> str:
    return f"""
<style>
  body {{
    font-family: "Inter", "Segoe UI", "DejaVu Sans", sans-serif;
    font-size: 13px;
    line-height: 1.55;
    color: {p['text']};
    background-color: {p['card']};
  }}
  h1 {{
    font-size: 19px;
    font-weight: 700;
    color: {p['text']};
    margin-top: 2px;
    margin-bottom: 6px;
  }}
  h2 {{
    font-size: 15px;
    font-weight: 700;
    color: {p['accent']};
    margin-top: 16px;
    margin-bottom: 6px;
  }}
  h3 {{
    font-size: 13.5px;
    font-weight: 700;
    color: {p['text']};
    margin-top: 12px;
    margin-bottom: 4px;
  }}
  p {{
    margin-top: 4px;
    margin-bottom: 8px;
  }}
  ul, ol {{
    margin-top: 4px;
    margin-bottom: 8px;
    margin-left: 18px;
  }}
  li {{
    margin-bottom: 4px;
  }}
  code {{
    font-family: "JetBrains Mono", "Fira Code", "DejaVu Sans Mono", monospace;
    font-size: 12px;
    background-color: {p['subcard']};
    color: {p['accent']};
    padding: 1px 4px;
  }}
  table {{
    border-collapse: collapse;
    margin-top: 6px;
    margin-bottom: 10px;
  }}
  th {{
    background-color: {p['subcard']};
    color: {p['accent']};
    font-weight: 700;
    text-align: left;
    border: 1px solid {p['border']};
    padding: 7px 9px;
  }}
  td {{
    border: 1px solid {p['border']};
    padding: 7px 9px;
    vertical-align: top;
    color: {p['text']};
  }}
  .muted {{
    color: {p['text_muted']};
  }}
  .tag-rec {{
    background-color: {p['ok_soft']};
    color: {p['ok']};
    font-weight: 700;
    padding: 1px 6px;
    font-size: 11px;
  }}
  .tag-warn {{
    background-color: {p['warn_soft']};
    color: {p['warn']};
    font-weight: 700;
    padding: 1px 6px;
    font-size: 11px;
  }}
  .tag-fast {{
    background-color: {p['accent_soft']};
    color: {p['accent']};
    font-weight: 700;
    padding: 1px 6px;
    font-size: 11px;
  }}
</style>
"""


def _callout(p: dict[str, str], title: str, body_html: str, tone: str = "accent") -> str:
    colors = {
        "accent": (p["accent_soft"], p["accent"]),
        "ok": (p["ok_soft"], p["ok"]),
        "warn": (p["warn_soft"], p["warn"]),
        "bad": (p["bad_soft"], p["bad"]),
    }
    bg, border = colors.get(tone, (p["subcard"], p["accent"]))
    return (
        f'<table width="100%" cellspacing="0" cellpadding="10" '
        f'style="margin-top:8px; margin-bottom:10px; background-color:{bg}; '
        f'border-left:4px solid {border}; border-top:1px solid {p["border"]}; '
        f'border-right:1px solid {p["border"]}; border-bottom:1px solid {p["border"]};">'
        f'<tr><td>'
        f'<div style="font-weight:700; color:{border}; margin-bottom:4px;">{title}</div>'
        f'<div style="color:{p["text"]};">{body_html}</div>'
        f'</td></tr></table>'
    )


def _mission_html(p: dict[str, str]) -> str:
    return f"""
<h1>Why We Built dftfig — Making DFT Accessible in Drug Discovery</h1>
<p class="muted">
  Quantum chemistry (Density Functional Theory, DFT) reveals the electronic structure, reactivity hot spots,
  3D shape, and spectroscopy that rule a drug candidate's binding, permeability, metabolism, and stability.
  Yet in practice, going from an SDF or SMILES file to trustworthy, publication-grade figures usually demands weeks of
  hand-editing ORCA input files, babysitting failed frequency jobs, normalizing cube grids in PyMOL, and stitching plots manually.
</p>

{_callout(
    p,
    "Our Core Goal for Pharmaceutical & Medicinal Chemistry Researchers",
    "We created <b>dftfig</b> so a medicinal chemist or pharmaceutical scientist can start with nothing more than "
    "ligand structures (SDF, MOL2, SMILES, CSV) and receive audited, reproducible quantum-chemical descriptors and "
    "manuscript-ready figures — with every DFT parameter explained in plain English, sensible defaults pre-selected, "
    "and full traceability back to the ORCA log files.",
    tone="accent",
)}

<h2>How dftfig Helps at Each Stage of Drug Discovery</h2>
<table width="100%" cellspacing="0" cellpadding="8">
  <tr>
    <th width="24%">Drug Discovery Question</th>
    <th width="36%">What dftfig Computes Automatically</th>
    <th width="40%">Practical Value for Your Lead Series</th>
  </tr>
  <tr>
    <td><b>1. Electronic Profile &amp; Lead Optimization</b></td>
    <td>Optimized 3D geometries, HOMO/LUMO orbitals, HOMO-LUMO gap, dipole moment, ionization energy (IE), electron affinity (EA), chemical hardness (&eta;), electrophilicity (&omega;), and 3D Molecular Electrostatic Potential (MEP) surfaces.</td>
    <td>Compare substituent electronic effects across an SAR series on a <b>single shared MEP colour scale</b>; correlate dipole &amp; orbital gaps with target affinity, halogen/hydrogen bonding, and photostability.</td>
  </tr>
  <tr>
    <td><b>2. Metabolic Soft Spots &amp; Covalent / CYP Reactivity</b></td>
    <td><i>N</i> &plusmn; 1 radical/ionic single points producing condensed Hirshfeld or MBIS Fukui indices (<code>f<sup>0</sup></code> radical, <code>f<sup>+</sup></code> nucleophilic, <code>f<sup>-</sup></code> electrophilic), local electrophilicity (<code>&omega;<sub>k</sub><sup>+</sup></code>), and dual descriptor (&Delta;<i>f</i><sub>k</sub>), plus the dedicated <code>covalent_reactivity</code> figure.</td>
    <td>Highlight atoms most vulnerable to cytochrome P450 oxidative metabolism (<code>f<sup>0</sup></code>) or covalent warhead attack (<code>&omega;<sub>k</sub><sup>+</sup></code>, &Delta;<i>f</i><sub>k</sub>) for Michael acceptors, nitriles, and acrylamides.</td>
  </tr>
  <tr>
    <td><b>3. Physiological Speciation, Docking Strain &amp; MD Prep</b></td>
    <td>Optional pH-aware protonation (<code>molecules.protonation_ph</code>), H-relaxed docked pose conformational strain (&Delta;<i>E</i><sub>strain</sub> &amp; heavy-atom RMSD via <code>strain.enabled</code>), integer-conserved RESP/CHELPG/MBIS partial-charge export (<code>.mol2</code>/<code>.pqr</code>/<code>.sdf</code>), plus p<i>K</i><sub>a</sub>, log<i>D</i><sub>7.4</sub>, CNS MPO, and MORFEUS sterics.</td>
    <td>Bridge quantum chemistry directly into molecular docking, MD force-field parameterization, and ADME triage without hand-editing scripts or breaking net-charge conservation.</td>
  </tr>
  <tr>
    <td><b>4. Quantitative ESP Surfaces &amp; True Minimum Verification</b></td>
    <td>Analytic Hessian frequency verification with automatic saddle-point recovery (<code>theory.saddle_max_attempts</code>) plus Politzer&ndash;Murray quantitative ESP surface descriptors (<i>V</i><sub>s,max</sub>, <i>V</i><sub>s,min</sub>, &Pi;, &nu;, and halogen/chalcogen &sigma;-holes).</td>
    <td>Guarantees genuine equilibrium structures and converts qualitative MEP maps into quantitative QSAR/ML and halogen-bonding descriptors at zero extra ORCA cost.</td>
  </tr>
  <tr>
    <td><b>5. Spectroscopy &amp; Explicit-Solvent NMR</b></td>
    <td>Boltzmann-averaged GIAO <sup>1</sup>H and <sup>13</sup>C NMR shifts vs. computed TMS (with optional cluster-continuum microsolvation &amp; self-healing restarts), TD-DFT UV-Vis spectra, harmonic IR spectra, and open-shell spin-density maps.</td>
    <td>Verify synthetic regioisomers, metabolites, OH/NH hydrogen-bond shifts, or open-shell/metal spin localization within the same reproducible workflow.</td>
  </tr>
  <tr>
    <td><b>6. QSAR / ML Readiness &amp; Auditability</b></td>
    <td><code>descriptors.csv</code> (per molecule &times; solvent), <code>atom_descriptors.csv</code> (per-atom feature matrix), Word/Markdown reports, <code>.qvf</code> 3D archives, and SHA-256 <code>manifest.json</code>.</td>
    <td>Feed clean electronic + 3D steric atom features straight into QSAR/ML models and defend every figure in peer review with cryptographic provenance.</td>
  </tr>
</table>

<h2>Why It Feels Easier Than Raw ORCA / Command-Line DFT</h2>
<ul>
  <li><b>Zero manual input writing:</b> ORCA keyword lines, auxiliary bases, implicit solvent blocks (SMD/CPCM), multiplicity/charge perception, and N&plusmn;1 jobs are generated and cross-checked for you.</li>
  <li><b>Scientifically vetted guardrails:</b> Built-in validation warns you immediately about common pitfalls — such as double-counting dispersion or using overly diffuse basis sets that break neutral LUMO plots.</li>
  <li><b>Visual first, HPC ready:</b> Explore everything interactively in this desktop studio, or export the exact <code>config.yaml</code> to run overnight batches on a university Linux cluster.</li>
</ul>
"""


def _workflow_html(p: dict[str, str]) -> str:
    return f"""
<h1>How to Use dftfig — Step-by-Step Workflow</h1>
<p class="muted">
  Whether you are validating a single candidate or profiling a congeneric medicinal-chemistry series in water and DMSO,
  follow these six workspace steps from left to right.
</p>

<table width="100%" cellspacing="0" cellpadding="8">
  <tr>
    <th width="18%">Workspace Page</th>
    <th width="42%">What You Do</th>
    <th width="40%">What dftfig Does for You</th>
  </tr>
  <tr>
    <td><b>Step 1: Project &amp; Molecules</b><br><span class="tag-fast">Start Here</span></td>
    <td>Open/initialize a project, drag &amp; drop <code>.sdf</code>, <code>.mol</code>, <code>.mol2</code>, <code>.pdb</code>, <code>.xyz</code>, <code>.smi</code>, or <code>.csv</code> files, paste SMILES, or preview live physiological <b>Protonation at pH</b>.</td>
    <td>Generates live 2D structures, detects net charge and spin multiplicity automatically per compound, preserves 3D docked/crystal poses, and previews pH charge shifts before running ORCA.</td>
  </tr>
  <tr>
    <td><b>Step 2: Workflow &amp; Presets (Dashboard)</b></td>
    <td>Pick one of the seven curated medicinal-chemistry workflows (Drug Series, pH 7.4, Docked Pose Strain, MD Charge Prep, <sup>1</sup>H+<sup>13</sup>C NMR, Covalent Warhead, Radicals/Metals) or click <b>Try Demo (No ORCA)</b>.</td>
    <td>Configures coherent method recipes while preserving your molecules and paths, and displays real-time job counts, cube disk usage, peak RAM, and <b>Scientific Advisories</b>.</td>
  </tr>
  <tr>
    <td><b>Step 3: Parameters (Settings)</b></td>
    <td>Stay in <b>Basic</b> mode for everyday knobs, toggle <b>All</b> to expose advanced controls, or search across all parameters. Check the <b>Modified</b> pill to review overrides and click <b>Save Config</b>.</td>
    <td>Explains all parameters with help, guidance, and runtime cost notes. Automatically grays out inactive knobs (live gating) and provides <b>Auto-Repair</b> and per-parameter <b>Reset</b>.</td>
  </tr>
  <tr>
    <td><b>Step 4: Run Pipeline</b></td>
    <td>Review the pre-flight cost summary and active safeguards, toggle <b>Resume</b> or individual stages, and click <b>Run Selected Stages</b>.</td>
    <td>Runs conformer search, ORCA optimization + frequencies, saddle-point recovery, pose strain, property SP, Fukui, NMR, cubes, descriptors, and PyMOL + Matplotlib figures with searchable live logs.</td>
  </tr>
  <tr>
    <td><b>Step 5: Results Workspace</b></td>
    <td>Browse &amp; zoom all 9 figure types, inspect sortable Descriptors / Pose Strain / Atom / NMR tables, explore the <b>3D QVF Viewer</b>, export <code>.mol2</code>/<code>.pqr</code>/<code>.sdf</code> charges, and generate reports.</td>
    <td>Keeps every plot, table, exported charge file, and report linked to SHA-256 <code>manifest.json</code> so collaborators and reviewers can audit reproducibility.</td>
  </tr>
  <tr>
    <td><b>Step 6: Diagnostics &amp; Guide</b></td>
    <td>Confirm that <b>ORCA</b>, <b>PyMOL</b>, <b>MORFEUS</b>, <b>pKasso</b>, and Python libraries show green OK status, install missing optional packages, and verify active-project manifests.</td>
    <td>Verifies real ORCA (ignoring Linux's <code>/usr/bin/orca</code> screen reader) alongside <code>orca_plot</code> and <code>orca_vpot</code>, and saves machine paths cleanly.</td>
  </tr>
</table>

<h3>Beyond closed-shell organics (Settings, with advanced settings shown)</h3>
<ul>
  <li><b>OH and NH shifts:</b> set <code>nmr.explicit_solvent</code> (3&ndash;8) to add a cluster-continuum NMR calculation. It does not help every proton, so compare both tables with experiment. Turn on <code>nmr.solvator_random</code> to sample another solvent shell in a separate project folder.</li>
  <li><b>Radicals, triplets and metals:</b> set <code>molecules.multiplicities</code> or <code>molecules.charges</code> per molecule, and consider <code>theory.stability_check</code>.</li>
  <li><b>Structures the force fields handle poorly:</b> turn on <code>conformers.xtb_preopt</code>. Transition-metal support is experimental.</li>
</ul>

{_callout(
    p,
    "Three Practical Habits for Medicinal Chemistry Projects",
    "<ol>"
    "<li><b>Test one lead first:</b> Set <code>molecules.limit: 1</code> (or run the <b>Fast Test Preset</b> with "
    "<code>r2SCAN-3c</code>) to verify structures and timing before launching 20+ analogues.</li>"
    "<li><b>Iterate on figures for free:</b> Want to change colourmaps, DPI, or labels after ORCA finishes? "
    "Edit parameters in <b>Settings</b>, save, and click <b>Rebuild Figures Only</b> on the Run page — it takes seconds without re-running ORCA.</li>"
    "<li><b>Keep one solvent aligned:</b> Put your primary assay medium (often <code>water</code>) first and set "
    "<code>figures.reference_solvent</code> to match so comparative panels stay consistent across a series.</li>"
    "</ol>",
    tone="ok",
)}
"""


def _functional_html(p: dict[str, str]) -> str:
    return f"""
<h1>Density Functionals in Detail (<code>theory.functional</code> &amp; <code>property.functional_sp</code>)</h1>
<p>
  The exchange-correlation functional is the mathematical engine of DFT: it determines how accurately electron exchange
  and correlation are modeled, directly governing <b>3D bond lengths, torsional barriers, HOMO-LUMO gaps, redox/Fukui indices,
  reaction energies, and UV-Vis excitations</b>.
</p>

{_callout(
    p,
    "Dual-Level Strategy in dftfig: Geometry vs. Property Functional",
    "<b>1. Geometry &amp; Frequencies (<code>theory.functional</code>):</b> Runs the expensive optimization and Hessian step. "
    "Default: <code>wB97X-D4</code> (or use <code>r2SCAN-3c</code> for 5-10&times; faster screening geometries).<br>"
    "<b>2. Electronic Properties (<code>property.functional_sp</code>):</b> By default empty (reuses <code>theory.functional</code>), "
    "or set independently to promote a fast geometry (e.g., <code>r2SCAN-3c</code>) to a range-separated hybrid (<code>wB97X-D4</code>) "
    "or benchmark double hybrid (<code>revDSD-PBEP86-D4/2021</code>) at only ~10-15% extra runtime.",
    tone="accent",
)}

<h2>Complete Functional Guide Across dftfig's 5 Families</h2>
<table width="100%" cellspacing="0" cellpadding="8">
  <tr>
    <th width="20%">Family</th>
    <th width="24%">Choices in dftfig</th>
    <th width="16%">Relative Speed</th>
    <th width="40%">When to Use &amp; Scientific Notes</th>
  </tr>
  <tr>
    <td><b>Range-Separated Hybrids (RSH)</b><br><span class="tag-rec">Best General Choice</span></td>
    <td>
      <code>wB97X-D4</code> <span class="tag-rec">Default</span><br>
      <code>wB97M-D4</code>, <code>wB97M-V</code><br>
      <code>wB97X-D3</code>, <code>wB97X-V</code><br>
      <code>CAM-B3LYP D3BJ</code><br>
      <code>LC-BLYP</code>
    </td>
    <td>Moderate<br>(~1.3&times; global hybrid)</td>
    <td>Vary exact Hartree-Fock exchange with inter-electronic distance, curing the self-interaction and charge-transfer errors of older functionals. <b><code>wB97X-D4</code></b> is the recommended modern default for drug-like geometries, orbital gaps, and non-covalent interactions. <b><code>wB97M-D4</code> / <code>wB97M-V</code></b> offer top-tier conformational energetics; <b><code>CAM-B3LYP D3BJ</code></b> excels for TD-DFT UV-Vis charge-transfer states. Note: <code>LC-BLYP</code> is bare (pair with D3BJ/D4).</td>
  </tr>
  <tr>
    <td><b>Fast &ldquo;3c&rdquo; Composites</b><br><span class="tag-fast">Fast Preset</span></td>
    <td>
      <code>r2SCAN-3c</code> <span class="tag-fast">Screening</span><br>
      <code>PBEh-3c</code><br>
      <code>B97-3c</code><br>
      <code>HF-3c</code>
    </td>
    <td>Fast to Very Fast<br>(3-15&times; faster than hybrid/TZVP)</td>
    <td>Grimme composite methods bundle a specifically tuned functional, built-in dispersion, geometrical counterpoise (gCP), and an integrated basis set. <b>Important:</b> any <code>-3c</code> method ignores <code>theory.basis_opt</code> / <code>property.basis_sp</code> and already includes dispersion (keep <code>theory.dispersion: none</code>). <b><code>r2SCAN-3c</code></b> is outstanding for rapid drug geometry optimization before a single point with <code>wB97X-D4/def2-TZVP</code>.</td>
  </tr>
  <tr>
    <td><b>Global Hybrids &amp; Meta-Hybrids</b></td>
    <td>
      <code>B3LYP D3BJ</code>, <code>B3LYP</code><br>
      <code>PBE0 D3BJ</code><br>
      <code>M062X</code><br>
      <code>TPSSh D3BJ</code>
    </td>
    <td>Moderate</td>
    <td>Widely used workhorses (20-54% exact exchange). <b><code>B3LYP D3BJ</code></b> and <b><code>PBE0 D3BJ</code></b> are reliable organic standards (prefer <code>PBE0 D3BJ</code> for cleaner orbital gaps, or add D3BJ/D4 if choosing bare <code>B3LYP</code>). <b><code>M062X</code></b> is strong for main-group barriers and non-covalent complexes — always pair it with <code>theory.grid: DefGrid3</code>. <b><code>TPSSh D3BJ</code></b> (10% exchange) is tailored for metalloenzymes and bioinorganic complexes.</td>
  </tr>
  <tr>
    <td><b>Pure Meta-GGAs &amp; GGAs</b></td>
    <td>
      <code>r2SCAN D4</code><br>
      <code>TPSS D3BJ</code><br>
      <code>BP86 D3BJ</code><br>
      <code>PBE D3BJ</code>
    </td>
    <td>Fast<br>(No exact exchange)</td>
    <td>Contain 0% exact exchange, making SCF much cheaper for very large ligands, macrocycles, or initial structural relaxation. <b><code>r2SCAN D4</code></b> is the best general pure functional; <b><code>TPSS D3BJ</code></b> and <b><code>BP86 D3BJ</code></b> are classic organometallic/coordination choices. Tends to underestimate HOMO-LUMO gaps, so promote to a hybrid in <code>property.functional_sp</code> when gaps matter.</td>
  </tr>
  <tr>
    <td><b>Double Hybrids</b><br><span class="tag-warn">SP Benchmark Only</span></td>
    <td>
      <code>revDSD-PBEP86-D4/2021</code><br>
      <code>B2PLYP D3BJ</code><br>
      <code>wB97X-2</code>
    </td>
    <td>Expensive<br>(Includes MP2 correlation)</td>
    <td>Combine hybrid DFT with perturbative MP2-like virtual orbital correlation for near-coupled-cluster accuracy on relative energies, IE/EA, and gaps. Recommended <b>only</b> for <code>property.functional_sp</code> (with quadruple-zeta or triple-zeta basis) on already-optimized structures; <code>dftfig</code> supplies ORCA's <code>AutoAux</code> <code>/C</code> correlation fitting basis automatically.</td>
  </tr>
</table>

<h3>Quick Decision Guide</h3>
<ul>
  <li><b>Everyday medicinal chemistry publication:</b> <code>theory.functional = wB97X-D4</code> (<code>property.functional_sp</code> empty = reuses <code>wB97X-D4</code>).</li>
  <li><b>Large compound batch (&gt;10 ligands or &gt;45 heavy atoms):</b> <code>theory.functional = r2SCAN-3c</code> + <code>property.functional_sp = wB97X-D4</code>.</li>
  <li><b>Matching legacy B3LYP/PBE0 literature:</b> Use <code>B3LYP D3BJ</code> or <code>PBE0 D3BJ</code> (far more physically sound than dispersion-free bare B3LYP).</li>
</ul>
"""


def _dispersion_html(p: dict[str, str]) -> str:
    return f"""
<h1>London Dispersion Corrections (<code>theory.dispersion</code>)</h1>
<p>
  Dispersion (van der Waals attraction between fluctuating electron clouds) is weak per atom pair, yet in a flexible
  drug molecule with 25-60 heavy atoms it adds up to <b>5-20 kcal/mol</b>. Standard DFT functionals miss long-range
  <i>R</i><sup>-6</sup> dispersion completely: without an explicit dispersion term, folded drug conformers falsely
  spring open, &pi;-&pi; stacked heterocycles repel, and intramolecular CH&middot;&middot;&middot;&pi; / halogen contacts disappear.
</p>

{_callout(
    p,
    "CRITICAL RULE: Never Double-Count Dispersion",
    "Leave <code>theory.dispersion</code> set to <b><code>none</code></b> whenever your chosen functional already carries "
    "dispersion in its name (<code>wB97X-D4</code>, <code>wB97M-D4</code>, <code>wB97M-V</code>, <code>B3LYP D3BJ</code>, "
    "<code>PBE0 D3BJ</code>, <code>r2SCAN-3c</code>, <code>revDSD-PBEP86-D4/2021</code>, etc.). Only choose "
    "<code>D3BJ</code> or <code>D4</code> when using a <b>bare functional</b> such as <code>B3LYP</code> or <code>LC-BLYP</code>. "
    "Both dftfig's Dashboard validation and <b>Auto-Repair</b> check this for you automatically.",
    tone="warn",
)}

<h2>Comparing the Choices in <code>theory.dispersion</code></h2>
<table width="100%" cellspacing="0" cellpadding="8">
  <tr>
    <th width="18%">Option</th>
    <th width="26%">Physical Model</th>
    <th width="18%">Cost</th>
    <th width="38%">When to Select</th>
  </tr>
  <tr>
    <td><code>none</code><br><span class="tag-fast">Default</span></td>
    <td>Adds no extra keyword on top of <code>theory.functional</code> (relies on dispersion already built into modern functionals, or runs pure bare DFT).</td>
    <td>Zero</td>
    <td><b>Always use <code>none</code></b> with pre-paired dispersion functionals (<code>wB97X-D4</code>, <code>wB97M-V</code>, <code>B3LYP D3BJ</code>, <code>r2SCAN-3c</code>, etc.) so dispersion is never added twice. Also use with <code>M062X</code> unless testing custom pairings, since Minnesota functionals parameterize medium-range correlation internally.</td>
  </tr>
  <tr>
    <td><code>D3BJ</code><br><span class="tag-rec">Standard Add-On</span></td>
    <td>Grimme's atom-pairwise D3 dispersion with Becke-Johnson rational damping (avoids unphysical short-range repulsion/zeroing).</td>
    <td>Negligible<br>(microseconds)</td>
    <td>Best choice when selecting bare <code>B3LYP</code> or <code>LC-BLYP</code>. D3(BJ) reliably recovers &pi;-&pi; stacking, aliphatic packing, and folded bioactive conformations across organic molecules.</td>
  </tr>
  <tr>
    <td><code>D4</code><br><span class="tag-rec">Charge-Aware</span></td>
    <td>Next-generation Grimme D4 model whose dispersion coefficients scale dynamically with partial atomic charges and coordination numbers.</td>
    <td>Negligible<br>(&lt;0.1 s)</td>
    <td>Superior to D3(BJ) for <b>charged species, protonated amines, carboxylates, zwitterions, and coordination complexes</b>, because electron-rich anions and electron-poor cations have distinctly different atomic polarizabilities.</td>
  </tr>
</table>

<h2>Summary Pairing Matrix</h2>
<table width="100%" cellspacing="0" cellpadding="8">
  <tr>
    <th width="38%">Selected Functional</th>
    <th width="22%">Dispersion Already Included?</th>
    <th width="40%">Recommended <code>theory.dispersion</code> Setting</th>
  </tr>
  <tr>
    <td><code>wB97X-D4</code>, <code>wB97M-D4</code>, <code>r2SCAN D4</code>, <code>revDSD-PBEP86-D4/2021</code></td>
    <td>Yes (D4 built in)</td>
    <td><code>none</code> (do not stack another D3/D4 keyword)</td>
  </tr>
  <tr>
    <td><code>B3LYP D3BJ</code>, <code>PBE0 D3BJ</code>, <code>CAM-B3LYP D3BJ</code>, <code>r2SCAN-3c</code>, <code>wB97M-V</code></td>
    <td>Yes (D3/3c/VV10 built in)</td>
    <td><code>none</code></td>
  </tr>
  <tr>
    <td>Bare <code>B3LYP</code> or <code>LC-BLYP</code></td>
    <td>No</td>
    <td><code>D3BJ</code> or <code>D4</code> (strongly recommended over un-corrected B3LYP)</td>
  </tr>
  <tr>
    <td><code>M062X</code></td>
    <td>Short/medium-range parameterized</td>
    <td><code>none</code> (plus set <code>theory.grid: DefGrid3</code>)</td>
  </tr>
</table>
"""


def _basis_html(p: dict[str, str]) -> str:
    return f"""
<h1>Basis Sets in Detail (<code>theory.basis_opt</code>, <code>property.basis_sp</code>, <code>nmr.basis</code> &amp; <code>aux_basis</code>)</h1>
<p>
  A basis set is the library of mathematical atomic-orbital functions used to construct molecular orbitals.
  Every basis set balances three ingredients:
</p>
<ul>
  <li><b>Zeta level (DZ / TZ / QZ):</b> Double-zeta (<code>SVP</code>, <code>6-31G*</code>, <code>cc-pVDZ</code>) gives 2 radial sizes per valence orbital — good for bond lengths and frequencies. Triple-zeta (<code>TZVP</code>, <code>6-311G*</code>, <code>cc-pVTZ</code>) gives 3 sizes — essential for reliable energies, charges, cubes, and NMR shifts. Quadruple-zeta (<code>QZVP</code>) approaches the basis-set limit for benchmarks.</li>
  <li><b>Polarization functions (<code>P</code>, <code>(d,p)</code>):</b> Higher angular-momentum shells (<i>d</i> on C/N/O/S/halogens, <i>p</i> on H) that let electron density shift into chemical bonds, rings, and lone pairs.</li>
  <li><b>Diffuse functions (<code>ma-</code>, <code>aug-</code>, <code>+</code>, <code>++</code>):</b> Very spatially extended functions describing weakly bound tails far from nuclei — important for anions, hydrogen-bond acceptors, excited states, and distant MEP contours.</li>
</ul>

{_callout(
    p,
    "Why dftfig Separates Optimization Basis (def2-SVP) and Property Basis (def2-TZVP)",
    "Geometry optimization and Hessian frequencies need dozens of energy/gradient evaluations, where triple-zeta is "
    "<b>6-10&times; slower</b> than double-zeta. By default, <code>dftfig</code> optimizes geometries and proves real minima at "
    "<b><code>theory.basis_opt = def2-SVP</code></b>, then promotes the finished structure to a single point at "
    "<b><code>property.basis_sp = def2-TZVP</code></b> (~10-15% extra runtime) so orbital energies, Fukui charges, cubes, and MEP "
    "all carry triple-zeta quality — documented transparently on every figure as <code>opt // property</code>.",
    tone="ok",
)}

<h2>Basis Set Families Available in dftfig</h2>
<table width="100%" cellspacing="0" cellpadding="8">
  <tr>
    <th width="20%">Family</th>
    <th width="28%">Choices in dftfig</th>
    <th width="52%">Characteristics &amp; Drug-Discovery Guidance</th>
  </tr>
  <tr>
    <td><b>Karlsruhe (<code>def2-</code> / <code>ma-def2-</code>)</b><br><span class="tag-rec">Recommended Standard</span></td>
    <td>
      <code>def2-SVP</code> <span class="tag-rec">Opt Default</span>, <code>def2-mSVP</code>, <code>ma-def2-SVP</code><br>
      <code>def2-TZVP</code> <span class="tag-rec">Prop Default</span>, <code>ma-def2-TZVP</code>, <code>def2-TZVPD</code><br>
      <code>def2-QZVP</code>, <code>def2-QZVPP</code>
    </td>
    <td>Modern, consistently parameterized across the periodic table (H-Rn, including Br, I, and metals via ECPs). Pairs natively with <code>def2/J</code>. <b><code>def2-SVP</code></b> (opt) &rarr; <b><code>def2-TZVP</code></b> (property) is the recommended default; use <b><code>ma-def2-TZVP</code></b> (minimally augmented) when studying anions or needing crisp outer MEP tails.</td>
  </tr>
  <tr>
    <td><b>Jensen (<code>pcseg-</code> / <code>pcSseg-</code>)</b><br><span class="tag-fast">DFT / NMR Tuned</span></td>
    <td>
      <code>pcseg-1</code>, <code>pcseg-2</code>, <code>aug-pcseg-2</code><br>
      <code>pcSseg-1</code>, <code>pcSseg-2</code>, <code>pcSseg-3</code> (in <code>nmr.basis</code>)
    </td>
    <td>Segmented polarization-consistent bases designed specifically for DFT (rather than correlated wavefunction methods). <b><code>pcseg-2</code></b> rivals <code>def2-TZVP</code>; <b><code>pcSseg-2</code></b> is purpose-built for high-accuracy GIAO <sup>1</sup>H/<sup>13</sup>C NMR shieldings. Pair Jensen sets with <code>theory.aux_basis: AutoAux</code>.</td>
  </tr>
  <tr>
    <td><b>Dunning (<code>cc-pVXZ</code>)</b></td>
    <td>
      <code>cc-pVDZ</code>, <code>cc-pVTZ</code><br>
      <code>aug-cc-pVDZ</code>, <code>aug-cc-pVTZ</code>
    </td>
    <td>Correlation-consistent bases standard in wavefunction benchmarks (MP2/CCSD(T)) and double-hybrid property checks. More expensive than Karlsruhe for equivalent DFT accuracy; pair with <code>AutoAux</code> when using RIJCOSX.</td>
  </tr>
  <tr>
    <td><b>Pople (<code>6-31G*</code> / <code>6-311G*</code>)</b><br><span class="tag-warn">Legacy Compatibility</span></td>
    <td>
      <code>6-31G(d)</code>, <code>6-31G(d,p)</code>, <code>6-31+G(d,p)</code><br>
      <code>6-311G(d,p)</code>, <code>6-311+G(d,p)</code>, <code>6-311++G(d,p)</code>
    </td>
    <td>Classic Gaussian-literature sets useful when reproducing older medicinal-chemistry papers. Note: Pople bases can suffer basis-set superposition/incompleteness quirks and do not cover heavier elements cleanly; prefer <code>def2-</code> for new studies.</td>
  </tr>
</table>

{_callout(
    p,
    "WARNING — Diffuse Basis Sets and the Unbound-LUMO Artifact on Neutral Drugs",
    "Neutral organic molecules typically have a <i>negative</i> gas-phase electron affinity, meaning the true LUMO is not a bound orbital. "
    "When you add heavy diffuse shells (such as <b><code>6-311++G(d,p)</code></b>, <b><code>def2-TZVPD</code></b>, or <b><code>aug-cc-pVTZ</code></b>) "
    "on a neutral compound, the LUMO collapses into a discretized continuum cloud floating <i>outside</i> the molecule instead of the physical "
    "&pi;* orbital, inflating the reported HOMO-LUMO gap from ~5.5-6.7 eV to an artificial ~9-11 eV.<br>"
    "&bull; Use <b><code>def2-TZVP</code></b> for bound &pi;* HOMO/LUMO orbitals and reliable gaps.<br>"
    "&bull; Use <b><code>ma-def2-TZVP</code></b> when one run must cover both orbitals and anions / outer MEP tails.<br>"
    "&bull; Reserve <b><code>def2-TZVPD</code> / <code>aug-cc-pVTZ</code> / <code>6-311++G(d,p)</code></b> specifically for genuine anions or electron-affinity studies.",
    tone="bad",
)}

<h2>Auxiliary Fitting Bases (<code>theory.ri_approx</code> &amp; <code>theory.aux_basis</code>)</h2>
<ul>
  <li><b><code>theory.ri_approx = RIJCOSX</code> (Recommended Default):</b> Approximates Coulomb integrals (J) via Resolution of the Identity and exchange (K) numerically via Chain-of-Spheres, speeding hybrid DFT up by <b>5-20&times;</b> with negligible energy error (&lt;0.1 kcal/mol).</li>
  <li><b><code>theory.aux_basis</code> choices:</b>
    <ul>
      <li><code>def2/J</code> <i>(Default)</i> — Coulomb fitting basis matching every Karlsruhe (<code>def2-</code>) and Pople main-group basis.</li>
      <li><code>def2/JK</code> — Required only if switching <code>theory.ri_approx</code> to <code>RIJK</code>.</li>
      <li><code>AutoAux</code> — ORCA automatically generates a fitting basis on the fly; ideal if you select Jensen (<code>pcseg-</code>), Dunning (<code>cc-pV</code>), or heavy/unusual elements (also added automatically as <code>/C</code> for double hybrids).</li>
      <li><code>SARC/J</code> — Relativistic Coulomb fitting basis for 5d transition metals, lanthanides, and actinides.</li>
    </ul>
  </li>
</ul>

<h2>Medicinal Chemistry Basis Cheat-Sheet</h2>
<table width="100%" cellspacing="0" cellpadding="8">
  <tr>
    <th width="34%">Scenario</th>
    <th width="22%"><code>basis_opt</code></th>
    <th width="22%"><code>basis_sp</code></th>
    <th width="22%"><code>aux_basis</code></th>
  </tr>
  <tr>
    <td><b>Neutral / cationic drug leads (publication standard)</b></td>
    <td><code>def2-SVP</code></td>
    <td><code>def2-TZVP</code></td>
    <td><code>def2/J</code></td>
  </tr>
  <tr>
    <td><b>Mixed neutrals + carboxylates / anions + fine MEP</b></td>
    <td><code>ma-def2-SVP</code></td>
    <td><code>ma-def2-TZVP</code></td>
    <td><code>def2/J</code></td>
  </tr>
  <tr>
    <td><b>Pure anions / electron affinities</b></td>
    <td><code>ma-def2-SVP</code></td>
    <td><code>def2-TZVPD</code></td>
    <td><code>def2/J</code></td>
  </tr>
  <tr>
    <td><b>High-accuracy <sup>1</sup>H / <sup>13</sup>C GIAO NMR</b></td>
    <td><code>def2-SVP</code></td>
    <td><code>nmr.basis: pcSseg-2</code></td>
    <td><code>AutoAux</code> (when needed)</td>
  </tr>
  <tr>
    <td><b>Fast screening (with <code>r2SCAN-3c</code>)</b></td>
    <td><i>(built into 3c)</i></td>
    <td><code>def2-TZVP</code> (if promoting)</td>
    <td><code>def2/J</code></td>
  </tr>
</table>
"""


_SECTION_BUILDERS = {
    "mission": _mission_html,
    "workflow": _workflow_html,
    "functional": _functional_html,
    "dispersion": _dispersion_html,
    "basis": _basis_html,
}


def build_guide_html(section_id: str, theme_name: str = "dark") -> str:
    """Render styled HTML for one Guide & DFT Primer section using the active theme palette."""
    p = get_palette(theme_name)
    builder = _SECTION_BUILDERS.get(section_id, _mission_html)
    body = builder(p)
    return f"<!DOCTYPE html><html><head><meta charset='utf-8'>{_base_css(p)}</head><body>{body}</body></html>"


class GuidePage(QtWidgets.QWidget):
    """Researcher mission, step-by-step workflow, and DFT functional/dispersion/basis primer."""

    navigateRequested = QtCore.Signal(int)
    openSettingsGroupRequested = QtCore.Signal(str)
    demoRequested = QtCore.Signal()

    def __init__(self, theme_name: str = "dark", parent=None) -> None:
        super().__init__(parent)
        self._theme = "light" if theme_name == "light" else "dark"
        self._browsers: dict[str, QtWidgets.QTextBrowser] = {}

        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(6, 4, 12, 12)
        lay.setSpacing(10)

        # Header + inline search bar
        top = QtWidgets.QHBoxLayout()
        tc = QtWidgets.QVBoxLayout()
        title = QtWidgets.QLabel("Researcher Guide & DFT Method Primer")
        title.setProperty("role", "page-title")
        sub = QtWidgets.QLabel(
            "Why dftfig exists for pharmaceutical drug discovery, how to run it step by step, "
            "and how to choose functionals, dispersion, and basis sets."
        )
        sub.setProperty("role", "muted")
        sub.setWordWrap(True)
        tc.addWidget(title)
        tc.addWidget(sub)
        top.addLayout(tc, 1)

        self._find_edit = QtWidgets.QLineEdit()
        self._find_edit.setPlaceholderText("Find in current guide tab (e.g. wB97X-D4, D3BJ, def2-TZVP)...")
        self._find_edit.setMinimumWidth(280)
        self._find_edit.returnPressed.connect(self._on_find_clicked)
        top.addWidget(self._find_edit)

        self._find_btn = QtWidgets.QPushButton("Find Next")
        self._find_btn.clicked.connect(self._on_find_clicked)
        top.addWidget(self._find_btn)
        lay.addLayout(top)

        # Quick-action strip linking directly into Settings groups & workflow pages
        act_card = QtWidgets.QFrame()
        act_card.setProperty("card", True)
        al = QtWidgets.QHBoxLayout(act_card)
        al.setContentsMargins(14, 10, 14, 10)
        al.setSpacing(8)
        al.addWidget(QtWidgets.QLabel("Jump straight to:"))

        btn_mol = QtWidgets.QPushButton("1. Load Molecules")
        btn_mol.clicked.connect(lambda: self.navigateRequested.emit(0))

        btn_theory = QtWidgets.QPushButton("2. Edit Functional / Dispersion / Opt Basis (theory.*)")
        btn_theory.setProperty("kind", "primary")
        btn_theory.clicked.connect(lambda: self.openSettingsGroupRequested.emit("theory"))

        btn_prop = QtWidgets.QPushButton("3. Edit Property SP Basis (property.*)")
        btn_prop.clicked.connect(lambda: self.openSettingsGroupRequested.emit("property"))

        btn_demo = QtWidgets.QPushButton("4. Try Demo (No ORCA)")
        btn_demo.clicked.connect(self.demoRequested.emit)

        for b in (btn_mol, btn_theory, btn_prop, btn_demo):
            al.addWidget(b)
        al.addStretch(1)
        lay.addWidget(act_card)

        # Tabbed rich-text handbook
        self._tabs = QtWidgets.QTabWidget()
        for sec_id, label in GUIDE_TABS:
            browser = QtWidgets.QTextBrowser()
            browser.setOpenExternalLinks(True)
            browser.document().setDocumentMargin(16)
            self._browsers[sec_id] = browser
            self._tabs.addTab(browser, label)
        lay.addWidget(self._tabs, 1)

        self.set_theme(self._theme)

    def set_theme(self, theme_name: str) -> None:
        self._theme = "light" if theme_name == "light" else "dark"
        for sec_id, browser in self._browsers.items():
            sb = browser.verticalScrollBar()
            pos = sb.value() if sb is not None else 0
            browser.setHtml(build_guide_html(sec_id, self._theme))
            if sb is not None:
                sb.setValue(pos)

    def select_tab(self, section_id: str) -> bool:
        for idx, (sec_id, _lbl) in enumerate(GUIDE_TABS):
            if sec_id == section_id:
                self._tabs.setCurrentIndex(idx)
                return True
        return False

    def find_in_current(self, query: str) -> bool:
        q = query.strip()
        if not q:
            return False
        widget = self._tabs.currentWidget()
        if not isinstance(widget, QtWidgets.QTextBrowser):
            return False
        if widget.find(q):
            return True
        cursor = widget.textCursor()
        cursor.movePosition(QtGui.QTextCursor.MoveOperation.Start)
        widget.setTextCursor(cursor)
        return widget.find(q)

    def _on_find_clicked(self) -> None:
        self.find_in_current(self._find_edit.text())


__all__ = ["GUIDE_TABS", "GuidePage", "build_guide_html"]
