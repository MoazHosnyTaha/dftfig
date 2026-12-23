# dftfig — complete parameter reference
Generated from the registry in `dftfig/params.py` by `tools/gen_param_docs.py`. `dft params` shows exactly this information, one parameter at a time, in colour.
`recommended` = recommended default for general work · `fast` = quick screening / plumbing test

---

## Molecules  (`molecules`)
*What to calculate. One SDF per compound is the normal route; SMILES also works.*

### `molecules.structure_source`
**Where structures come from** · type `choice` · default `auto`

The input format for your compounds.

**How to choose.** 'auto' is the normal route: drop your ligand files into one folder, in any mix of formats (SDF, MOL, MOL2, PDB, XYZ, a .smi list or a CSV of names and SMILES), and the pipeline reads them all. Charge comes from the formal charges, and 3D coordinates are used when the file has them; a SMILES gets a conformer search. A PDB needs a SMILES template under molecules.definitions because it carries no bond orders. 'sdf' reads only *.sdf and keeps the old file-pattern behaviour. 'smiles' is for a handful of compounds typed into the config. 'xyz' is for geometries you already trust and do not want a conformer search to disturb.

| value | name | what it means | preset |
|---|---|---|---|
| `auto` | Any ligand file in a folder | Reads .sdf, .sd, .mol, .mol2, .pdb, .xyz, .smi, .smiles and .csv from molecules.sdf_dir. Charge is taken from the formal charges. | `recommended` `fast` |
| `sdf` | SDF files only | Reads every file matching molecules.sdf_pattern in molecules.sdf_dir. Charge is taken from the formal charges in the file, and 3D coordinates are used directly when present. |  |
| `smiles` | SMILES typed in the config | Name-to-SMILES entries under molecules.definitions. A conformer is generated for each. |  |
| `xyz` | Existing .xyz geometries | Reads <name>.xyz from molecules.xyz_dir and skips the conformer search. Still requires molecules.definitions for the chemistry perception. |  |

### `molecules.sdf_dir`
**Folder of structure files** · type `path` · default `molecules`

Directory searched for compound files when structure_source is 'auto' or 'sdf'. Relative paths are resolved from the folder you run `dft` in.

**How to choose.** One .sdf per compound is cleanest - the file name becomes the molecule name, which becomes the output directory and the figure panel label. A multi-record SDF also works: each record becomes its own molecule. Export from Avogadro, ChemDraw, MOE or RDKit; keep 3D coordinates if you have them and the pipeline will start the optimization from them.

### `molecules.sdf_pattern`
**File pattern** · type `str` · default `*.sdf`

Glob matched inside sdf_dir.

**How to choose.** Widen to '*.sd*' to pick up .sd and .sdf together, or narrow to a prefix like 'series1_*.sdf' to run one subset without moving files around.

### `molecules.name_from`
**Molecule naming** · type `choice` · default `filename`

Where each molecule's name comes from.

**How to choose.** The name becomes a directory name, a filename prefix and a figure panel label, so short and filesystem-safe is best. 'filename' is predictable; 'sdf_title' uses the title line inside the file, which is handy when the files came from a database export with meaningless names. Characters that are awkward in paths are replaced with underscores either way.

| value | name | what it means | preset |
|---|---|---|---|
| `filename` | The .sdf file name | compound_17.sdf -> compound_17. | `recommended` `fast` |
| `sdf_title` | The title line inside the file | The first line of the SDF record, when it is not empty. |  |

### `molecules.only`
**Run only these compounds** · type `str` · default ``

Comma-separated compound names. Empty means every structure found.

**How to choose.** Names are the SDF file names without the extension - the same names that appear in runs/molecules.csv and on the figure panels. Use this to re-run one compound that failed without touching the rest, or to produce a figure from a subset of a large batch. `dft run` sets it for you when you deselect compounds in the list it shows.

### `molecules.limit`
**How many compounds to run** — compounds · type `int` · default `0` · range `0–`

Run only the first N compounds found. 0 means all of them.

**How to choose.** Set this before a long campaign so you know exactly what is queued: with 40 SDF files in a folder, limit = 3 runs three of them and tells you which. Use it to time one compound before committing to the batch - `dft validate` reports the resulting job count. Files are taken in sorted order, so the selection is reproducible.

### `molecules.charge_mode`
**Charge handling** · type `choice` · default `auto`

How each compound's net charge is decided.

**How to choose.** 'auto' reads the formal charges in the structure, per compound. This is what you want whenever a set is not uniformly neutral - a quaternary ammonium in the same batch as a neutral nucleoside has a different electron count, and running it at charge 0 computes a different species entirely (wrong electron count, wrong SCF, meaningless orbitals). 'fixed' forces one charge on every compound and is only correct for a uniform set. The detected charge of every molecule is printed before any job starts and written to molecules.csv, so an unexpected value is visible immediately.

| value | name | what it means | preset |
|---|---|---|---|
| `auto` | Detect per compound | Sum of formal charges in the SMILES or SDF. Different compounds in one run may carry different charges. | `recommended` `fast` |
| `fixed` | Force molecules.charge on all of them | Every compound runs at the same charge. Correct only for a uniform set. |  |

### `molecules.charge`
**Fixed charge** · type `int` · default `0`

The charge applied to every compound when charge_mode = 'fixed'. Ignored in 'auto' mode.

**How to choose.** Use this to force a charge state the structure does not encode - for example to study the anion of a neutral acid without editing the input file. Remember it then applies to the whole set.

### `molecules.protonation_ph`
**Target pH for protonation** · type `float` · default `None` · range `0.0–14.0`

Optional pH (0-14, e.g. 7.4) at which to generate the dominant protonation microspecies before DFT optimization. Leave empty/off to compute structures as supplied.

**How to choose.** Leave off (default) when your inputs are already in the charge state you want to calculate. Set to 7.4 to compute physiological microspecies (e.g. carboxylate anions and protonated amines) automatically before geometry optimization. Uses pKasso when installed (unless figures.pka_source is 'builtin') and falls back to built-in SMARTS rules otherwise. Explicit charge overrides (molecules.charges / charge_mode = 'fixed') and species outside the organic drug domain (transition metals, open-shell radicals) are never modified; RDKit clogP, logD(7.4) and CNS MPO remain computed from the neutral parent structure so ionization is never double-counted.

### `molecules.multiplicity_mode`
**Spin multiplicity handling** · type `choice` · default `auto`

How each compound's spin multiplicity is decided.

**How to choose.** 'auto' picks the lowest spin state consistent with the electron count: a singlet for an even number of electrons, a doublet for an odd number. That is right for closed-shell organics and for radical ions. Use 'fixed' only when you specifically want a higher spin state, such as a triplet; the pipeline rejects a multiplicity that is impossible for the electron count rather than letting ORCA fail halfway through.

| value | name | what it means | preset |
|---|---|---|---|
| `auto` | Lowest spin state for the electron count | Singlet if even, doublet if odd. | `recommended` `fast` |
| `fixed` | Force molecules.multiplicity | For triplets and other deliberately high-spin states. |  |

### `molecules.multiplicity`
**Fixed multiplicity** · type `int` · default `1` · range `1–`

2S+1 applied to every compound when multiplicity_mode = 'fixed'. 1 = closed-shell singlet, 2 = doublet, 3 = triplet.

**How to choose.** Anything other than 1 switches ORCA to unrestricted DFT (UKS), which doubles the orbital and population output and makes the frontier-orbital panels ambiguous (alpha and beta sets differ).

### `molecules.definitions`
**Molecule definitions (SMILES)** · type `kvlist` · default `{}`

Name-to-SMILES map, used when structure_source is 'smiles' or 'xyz'. Ignored for 'sdf'.

**How to choose.** Empty by default - this pipeline has no built-in compounds. Add your own as NAME: SMILES, or switch to SDF/auto folder input. Panel order in every figure follows the order given here. Keep names short: they become directory names and figure labels (or run `dft demo` to preview figures without ORCA).

### `molecules.charges`
**Per-molecule charge overrides** · type `kvlist` · default `{}`

NAME: charge. Overrides the charge detected from formal charges for the named molecules only.

**How to choose.** Leave empty for organic molecules drawn with their formal charges. Use it for metal complexes and other structures whose formal charges RDKit cannot express (dative bonds, delocalized ions).

### `molecules.multiplicities`
**Per-molecule spin multiplicity** · type `kvlist` · default `{}`

NAME: 2S+1. Overrides the spin state for the named molecules only (1 singlet, 2 doublet, 3 triplet, ...).

**How to choose.** Needed for open-shell transition-metal complexes and for any molecule whose ground state is not the lowest spin state (triplet carbenes and nitrenes, O2 written without radical electrons). Radicals drawn with explicit unpaired electrons ([O][O], nitroxides) are detected without it. Anything other than 1 switches ORCA to unrestricted DFT (UKS).

### `molecules.use_sdf_geometry`
**Use 3D coordinates from the file** · type `bool` · default `True`

When an SDF record already contains a 3D conformer, start the DFT optimization from it instead of generating a new one.

**How to choose.** Keep this on when your SDFs came from a docking pose, a crystal structure or a careful manual build - those geometries encode information a conformer generator cannot recover. Turn it off to force a fresh conformer search for every compound, which is the right choice if the SDFs were produced from 2D depictions or you do not trust their provenance. Records with no 3D coordinates always get a generated conformer regardless.

### `molecules.xyz_dir`  *(advanced)*
**Directory of .xyz files** · type `path` · default `input_xyz`

Only read when structure_source = 'xyz'. Expects one <molecule-name>.xyz per entry in molecules.definitions.

**How to choose.** Plain XYZ format (atom count, comment line, then element plus Cartesian coordinates in Angstrom). Avogadro and GaussView both export this.

## Conformer search  (`conformers`)
*Finding a sensible starting structure before DFT.*

### `conformers.n_confs`
**Conformers to generate** — structures · type `int` · default `50` · range `1–`

How many trial 3D structures RDKit embeds before force-field ranking. The lowest-energy survivor is what DFT then optimizes.

**How to choose.** For rigid fused-ring systems only a few substituent torsions matter, so 20-50 conformers is plenty. Push to 300+ for flexible molecules with more than about 5 rotatable bonds, otherwise you risk starting DFT from a local minimum - a far more expensive mistake than the conformer search itself.

**Cost.** Seconds. Never the bottleneck.

### `conformers.forcefield`
**Force field for pre-optimization** · type `choice` · default `MMFF94s`

The classical force field used to relax and rank the embedded conformers.

**How to choose.** MMFF94s is the right default for drug-like organics. Switch to UFF only if MMFF refuses to parameterize your molecule (unusual elements, exotic valences) - UFF geometries are noticeably worse but DFT will fix them.

| value | name | what it means | preset |
|---|---|---|---|
| `MMFF94s` | MMFF94s | Static variant of MMFF94 with planarized sp2 nitrogens. Best general choice for aromatic heterocycles. | `recommended` `fast` |
| `MMFF94` | MMFF94 | Original Merck force field. Slightly different nitrogen out-of-plane treatment. |  |
| `UFF` | UFF | Universal Force Field. Covers the whole periodic table but with poor accuracy for organics. Fallback only. |  |

### `conformers.prune_rms`
**Duplicate pruning RMSD** — A · type `float` · default `0.5` · range `0.0–`

Conformers closer than this heavy-atom RMSD are treated as the same structure and collapsed to one.

**How to choose.** 0.5 A removes trivial duplicates without discarding genuinely different rotamers. Lower it toward 0.1 if you want to inspect fine differences; raise it to 1.0 to keep only clearly distinct conformers.

### `conformers.random_seed`
**Random seed** · type `int` · default `42`

Seed for the ETKDG embedding. Fixing it makes the whole pipeline bit-reproducible.

**How to choose.** Keep it fixed for anything you intend to publish, so a reviewer rerunning the pipeline gets your exact geometries. Change it only to test that your result is not an artefact of one particular embedding.

### `conformers.ff_max_iters`  *(advanced)*
**Force-field iterations** · type `int` · default `2000`

Maximum optimization steps per conformer at the force-field level.

**How to choose.** 2000 converges essentially any drug-like molecule. Raise only if the log reports unconverged conformers.

### `conformers.xtb_preopt`  *(advanced)*
**GFN2-xTB pre-optimization** · type `bool` · default `False`

Optimizes the starting geometry with GFN2-xTB (ORCA's otool_xtb) before the DFT optimization. Always used for structures the force fields cannot type.

**How to choose.** Off for organic molecules: MMFF94s is fast and good for them. Molecules with metals or other elements MMFF and UFF do not parameterize get the xTB step automatically, because an untyped force field leaves the embedded geometry unoptimized. Turn on to use xTB for every molecule.

**Cost.** seconds to a minute per molecule

## Level of theory (geometry optimization)  (`theory`)
*The functional, basis set and convergence settings for the OPT+FREQ step.*

### `theory.functional`
**Exchange-correlation functional** · type `choice` · default `wB97X-D4`

The DFT approximation. Controls accuracy of geometries, orbital energies and every descriptor derived from them.

**How to choose.** wB97X-D4 is the recommended all-around choice for organic geometries, gaps, and non-covalent contacts. r2SCAN-3c is a fast composite option for larger sets, and PBE0-D3BJ or B3LYP-D3BJ are strong classical hybrids (pair bare B3LYP with D3BJ/D4 since it lacks dispersion of its own).

**Cost.** Hybrids (B3LYP, PBE0, M06-2X) need exact exchange and are ~3-5x a pure GGA. Range-separated hybrids (wB97X) add another ~30%.

| value | name | what it means | preset |
|---|---|---|---|
| `wB97X-D4` | wB97X-D4 | Range-separated hybrid with D4 dispersion. Recommended general-purpose choice today for geometries, gaps, and non-covalent interaction energies. | `recommended` |
| `wB97M-D4` | wB97M-D4 | Range-separated meta-GGA hybrid with D4 dispersion. Top-tier accuracy for conformers, thermochemistry, and reaction energetics. |  |
| `wB97M-V` | wB97M-V | Range-separated meta-GGA hybrid with VV10 non-local correlation dispersion. |  |
| `wB97X-D3` | wB97X-D3 | Range-separated hybrid with D3 dispersion. Classic alternative to wB97X-D4. |  |
| `wB97X-V` | wB97X-V | Range-separated hybrid with VV10 non-local dispersion. |  |
| `CAM-B3LYP D3BJ` | CAM-B3LYP-D3BJ | Coulomb-attenuated hybrid with D3(BJ). Strong for charge-transfer excitations and UV-Vis. |  |
| `LC-BLYP` | LC-BLYP | Long-range corrected BLYP (pair with D3BJ/D4 for non-covalent interactions). |  |
| `B3LYP D3BJ` | B3LYP-D3BJ | B3LYP plus Grimme's D3 dispersion with Becke-Johnson damping. Strictly better than bare B3LYP for conformational energetics and intramolecular contacts. |  |
| `B3LYP` | B3LYP | Classic hybrid functional. Reliable ground-state geometries for organics; has no dispersion of its own (pair with D3BJ or D4). |  |
| `PBE0 D3BJ` | PBE0-D3BJ | Parameter-free hybrid (25% exact exchange) with D3(BJ) dispersion. Often gives cleaner orbital energies and gaps than B3LYP. |  |
| `M062X` | M06-2X | Meta-hybrid, strong for main-group thermochemistry and non-covalent complexes. Pair with a dense integration grid (DefGrid3). |  |
| `TPSSh D3BJ` | TPSSh-D3BJ | 10%-exchange meta-hybrid with D3(BJ); widely used for transition-metal and bioinorganic complexes. |  |
| `r2SCAN-3c` | r2SCAN-3c | Composite method: meta-GGA with its own fitted triple-zeta basis and D4 dispersion baked in. Fast and accurate for geometries - ignores the basis_opt setting. | `fast` |
| `B97-3c` | B97-3c | Very fast GGA composite with its own basis and D3 dispersion. Great for rapid geometry screening. |  |
| `PBEh-3c` | PBEh-3c | Fast hybrid composite (42% exact exchange) with built-in basis and D3 dispersion. |  |
| `HF-3c` | HF-3c | Ultrafast minimal-basis Hartree-Fock + 3c corrections for rough pre-screening only. |  |
| `r2SCAN D4` | r2SCAN-D4 | Modern regularized meta-GGA with D4 dispersion. Fast without exact-exchange cost. |  |
| `TPSS D3BJ` | TPSS-D3BJ | Non-empirical meta-GGA with D3(BJ); well-behaved for metal-ligand geometries. |  |
| `BP86 D3BJ` | BP86-D3BJ | Classic GGA functional with D3(BJ) dispersion; fast pre-optimization method. |  |
| `PBE D3BJ` | PBE-D3BJ | Parameter-free GGA with D3(BJ) dispersion. |  |
| `B2PLYP D3BJ` | B2PLYP-D3BJ | Double hybrid (DFT + perturbative MP2 correlation) with D3(BJ). Benchmark single points only. |  |
| `revDSD-PBEP86-D4/2021` | revDSD-PBEP86-D4/2021 | Spin-component-scaled double hybrid with D4; among the highest-accuracy single-point methods. |  |
| `wB97X-2` | wB97X-2 | Range-separated double hybrid for high-accuracy thermochemistry single points. |  |

### `theory.basis_opt`
**Basis set (optimization)** · type `choice` · default `def2-SVP`

The atomic-orbital basis used for the geometry optimization and frequencies.

**How to choose.** def2-SVP is fast, balanced, and pairs cleanly with def2/J for geometries and frequencies (with electronic properties promoted to triple-zeta in property.basis_sp). Choose ma-def2-SVP or 6-31+G(d,p) when diffuse functions are needed during optimization (e.g. anionic or very polar systems), or def2-TZVP for high accuracy.

**Cost.** Scales steeply: def2-SVP ~ 1x, 6-31+G(d,p) ~ 2-3x, def2-TZVP ~ 6-10x for the same molecule.

| value | name | what it means | preset |
|---|---|---|---|
| `def2-SVP` | def2-SVP | Karlsruhe double-zeta. Modern, well-balanced, pairs cleanly with def2/J for RIJCOSX optimizations before a triple-zeta property step. | `recommended` `fast` |
| `def2-mSVP` | def2-mSVP | Modified Karlsruhe double-zeta (slightly faster, intermediate between SVP and TZVP). |  |
| `ma-def2-SVP` | ma-def2-SVP | Minimally augmented def2-SVP: adds diffuse functions cleanly at lower cost than full aug- sets. |  |
| `def2-TZVP` | def2-TZVP | Karlsruhe triple-zeta. Use when full optimization and thermochemistry require triple-zeta accuracy directly. |  |
| `ma-def2-TZVP` | ma-def2-TZVP | Minimally augmented triple-zeta for anions or polar non-covalent optimizations. |  |
| `def2-QZVP` | def2-QZVP | Karlsruhe quadruple-zeta; benchmark reference only (very expensive). |  |
| `def2-QZVPP` | def2-QZVPP | Karlsruhe quadruple-zeta with double polarization; near basis-set limit. |  |
| `pcseg-1` | pcseg-1 | Jensen segmented polarization-consistent double-zeta for DFT. |  |
| `pcseg-2` | pcseg-2 | Jensen segmented polarization-consistent triple-zeta for DFT. |  |
| `aug-pcseg-2` | aug-pcseg-2 | Diffuse Jensen triple-zeta basis for DFT. |  |
| `cc-pVDZ` | cc-pVDZ | Dunning correlation-consistent double-zeta basis. |  |
| `cc-pVTZ` | cc-pVTZ | Dunning correlation-consistent triple-zeta basis. |  |
| `aug-cc-pVDZ` | aug-cc-pVDZ | Diffuse Dunning double-zeta basis. |  |
| `6-31+G(d,p)` | 6-31+G(d,p) | Classic Pople split-valence double-zeta with diffuse (+) on heavy atoms and polarization (d,p) on all atoms. |  |
| `6-31G(d,p)` | 6-31G(d,p) | Pople double-zeta with polarization on heavy atoms and hydrogens, without diffuse shells. |  |
| `6-31G(d)` | 6-31G(d) | Legacy Pople basis without diffuse functions or hydrogen polarization. |  |
| `6-311G(d,p)` | 6-311G(d,p) | Pople triple-zeta with (d,p) polarization. |  |
| `6-311+G(d,p)` | 6-311+G(d,p) | Pople triple-zeta with diffuse functions on heavy atoms. |  |

### `theory.dispersion`
**Dispersion correction** · type `choice` · default `none`

An additive London-dispersion term. Density functionals without it systematically miss attraction between non-bonded fragments.

**How to choose.** Keep at 'none' when your functional already includes dispersion by construction (wB97X-D4, B3LYP D3BJ, PBE0 D3BJ, r2SCAN-3c) - adding it twice is an error. Use D3BJ (recommended) or D4 when selecting a bare functional such as B3LYP.

**Cost.** Negligible - a pairwise atom-atom sum, microseconds.

| value | name | what it means | preset |
|---|---|---|---|
| `none` | None (or built into functional) | Use when the chosen functional already carries dispersion (-D4, -D3BJ, -3c), or for bare functionals without dispersion. |  |
| `D3BJ` | D3(BJ) | Grimme's D3 with Becke-Johnson damping. The standard pairing for bare B3LYP or PBE0. | `recommended` `fast` |
| `D4` | D4 | Newer, charge-dependent dispersion. Slightly more accurate and slightly slower. |  |

### `theory.ri_approx`
**Integral approximation** · type `choice` · default `RIJCOSX`

How the Coulomb (J) and exchange (K) integrals are evaluated. RI = resolution of the identity, an auxiliary-basis expansion; COSX = chain-of-spheres numerical exchange.

**How to choose.** RIJCOSX makes hybrid DFT 5-20x faster with errors of ~0.1 kcal/mol on relative energies and under 0.001 eV on orbital energies - negligible at publication precision. Set to 'none' only for exact conventional four-index integrals.

**Cost.** RIJCOSX typically cuts hybrid-DFT SCF time by 5-20x. 'none' is the slow, exact path.

| value | name | what it means | preset |
|---|---|---|---|
| `RIJCOSX` | RIJCOSX | RI for Coulomb, chain-of-spheres for exchange. The standard production setting for hybrid DFT in ORCA. Requires an auxiliary basis (see theory.aux_basis). | `recommended` `fast` |
| `none` | None (exact, conventional) | Four-index integrals computed without density fitting. Very slow. |  |
| `RIJK` | RIJK | RI for both J and K. More accurate than COSX for exchange but needs a /JK auxiliary basis and more memory. |  |

### `theory.aux_basis`  *(advanced)*
**Auxiliary basis** · type `str` · default `def2/J`

The fitting basis used by RIJCOSX/RIJK. Ignored when ri_approx = none.

**How to choose.** def2/J works with every Karlsruhe and Pople basis for main-group elements and is the right answer in almost all cases. Use def2/JK if you selected RIJK.

| value | name | what it means | preset |
|---|---|---|---|
| `def2/J` | def2/J | Standard Coulomb fitting basis for RIJCOSX; works with Karlsruhe and Pople bases. | `recommended` `fast` |
| `def2/JK` | def2/JK | Coulomb + exchange fitting basis; required when theory.ri_approx = 'RIJK'. |  |
| `AutoAux` | AutoAux | ORCA automatic auxiliary basis generator — fallback for heavy elements or exotic basis sets. |  |
| `SARC/J` | SARC/J | Relativistic Coulomb fitting basis for heavy elements (lanthanides, actinides, 5d metals). |  |

### `theory.scf_conv`
**SCF convergence** · type `choice` · default `TightSCF`

How tightly the self-consistent field is converged at each geometry step.

**How to choose.** TightSCF is the sane default and is required for reliable frequencies. NormalSCF can leave enough noise in the gradient to stall a geometry optimization. VeryTightSCF only for numerical frequencies or very flat potential surfaces.

**Cost.** Each tier is roughly 10-25% more SCF iterations than the one below.

| value | name | what it means | preset |
|---|---|---|---|
| `TightSCF` | TightSCF | Energy change < 1e-8 Eh. Required for clean analytic frequencies. | `recommended` |
| `NormalSCF` | NormalSCF | Energy change < 1e-6 Eh. Fine for a quick geometry. | `fast` |
| `VeryTightSCF` | VeryTightSCF | Energy change < 1e-9 Eh. For numerical gradients/Hessians and flat surfaces. |  |

### `theory.grid`
**DFT integration grid** · type `choice` · default `DefGrid2`

The numerical grid on which the exchange-correlation functional is integrated.

**How to choose.** DefGrid2 is ORCA 6's default and is adequate for B3LYP. Move to DefGrid3 for Minnesota functionals (M06-2X and relatives), which are notoriously grid-sensitive, or if frequencies come out with small spurious imaginary modes.

**Cost.** DefGrid3 is roughly 2-3x DefGrid2 in the XC build step.

| value | name | what it means | preset |
|---|---|---|---|
| `DefGrid2` | DefGrid2 | ORCA 6 default. Fine for B3LYP, PBE0, wB97X. | `recommended` `fast` |
| `DefGrid1` | DefGrid1 | Coarse. Pre-screening only - do not report frequencies from it. |  |
| `DefGrid3` | DefGrid3 | Dense. Required for M06-2X; cures spurious tiny imaginary modes. |  |

### `theory.opt_level`
**Geometry convergence** · type `choice` · default `Opt`

The thresholds on energy change, gradient and displacement that end the optimization.

**How to choose.** 'Opt' matches Gaussian's default and is right for almost everything. TightOpt is worth it when you are about to compute frequencies on a very flat system and want to avoid residual imaginary modes.

| value | name | what it means | preset |
|---|---|---|---|
| `Opt` | Opt (normal) | Gradient < 3e-4 Eh/bohr. Standard. | `recommended` |
| `LooseOpt` | LooseOpt | Quick and dirty; do not follow with a frequency job. | `fast` |
| `TightOpt` | TightOpt | Gradient < 1e-4 Eh/bohr. Flat surfaces and pre-frequency polish. |  |

### `theory.run_freq`
**Run frequency calculation** · type `bool` · default `True`

Computes the Hessian after optimization. This is the ONLY way to prove your structure is a genuine minimum rather than a saddle point.

**How to choose.** Keep this on. The pipeline parses the frequencies and flags or fixes any structure with imaginary modes instead of silently carrying a saddle point forward into orbital and reactivity figures. Turn off only for a fast plumbing test.

**Cost.** Analytic Hessian for a hybrid functional roughly doubles to triples the total job time.

### `theory.imaginary_cutoff`  *(advanced)*
**Imaginary-mode tolerance** — cm^-1 · type `float` · default `-10.0`

Modes more negative than this are reported as genuine imaginary frequencies; small negative values above it are treated as grid noise.

**How to choose.** -10 cm^-1 is the usual convention. A mode at -5 cm^-1 is almost always numerical noise in a floppy methoxy rotation; a mode at -150 cm^-1 means you are on a saddle point and must re-optimize along that mode.

### `theory.saddle_max_attempts`
**Automatic restarts off a saddle point** — restarts · type `int` · default `2` · range `0–5`

How many times to re-optimize a structure that came back with imaginary frequencies.

**How to choose.** A frequency job reporting an imaginary mode has found a saddle point, not a minimum - the gap, thermochemistry, Fukui indices and MEP all then describe a structure that does not exist as a stable species. With this above 0 the pipeline fixes it instead of just reporting it: it reads the imaginary normal mode, pushes the geometry along it and optimizes again, trying the opposite direction if the first falls back into the same saddle. 2 clears most cases - an amino group that needs to pyramidalise, a methyl stuck eclipsed, a ring at its flat inversion point. Set 0 to get the old behaviour of a loud warning and nothing else. Each restart is a full OPT+FREQ, so budget for it.

**Cost.** One extra OPT+FREQ per restart, for affected molecules only.

### `theory.saddle_step_angstrom`  *(advanced)*
**Restart displacement** — A · type `float` · default `0.3` · range `0.05–1.0`

How far the atom that moves most is pushed along the imaginary mode before re-optimizing.

**How to choose.** 0.3 A is enough to leave the saddle without landing somewhere unrelated. Too small and the optimizer walks straight back; too large and you can cross into a different conformer, which is a different molecule for every purpose except the formula. Raise it only if a restart keeps returning the same imaginary mode.

### `theory.saddle_small_mode_cm`  *(advanced)*
**Small-mode threshold** — cm^-1 · type `float` · default `50.0` · range `0.0–300.0`

Below this magnitude an imaginary mode is treated as a numerical artifact first and a real saddle second.

**How to choose.** An imaginary frequency of a few tens of wavenumbers is usually a methyl or hydroxyl rotation sitting in integration-grid noise, and the first thing to try is a finer grid with a tighter optimization rather than a displacement along a nearly flat coordinate. Above the threshold the saddle is taken as real and the geometry is displaced straight away.

### `theory.temperature`  *(advanced)*
**Thermochemistry temperature** — K · type `float` · default `298.15`

Temperature for the ideal-gas/rigid-rotor/harmonic-oscillator free-energy corrections.

**How to choose.** 298.15 K for standard-state thermochemistry reporting; set 310.15 K for physiological temperature comparisons.

### `theory.quasi_rrho`  *(advanced)*
**Quasi-RRHO entropy correction** · type `bool` · default `True`

Uses Grimme's quasi-RRHO damping on low-frequency vibrations in ORCA thermochemistry (ORCA 6 default).

**How to choose.** Keep ON (ORCA 6 default) for flexible organic molecules: pure harmonic RRHO diverges for very small frequencies (<100 cm^-1). Turn OFF only when matching legacy pure-RRHO numbers.

### `theory.stability_check`  *(advanced)*
**SCF stability analysis** · type `bool` · default `False`

Asks ORCA to test the property single point for a lower-energy SCF solution (%scf StabPerform) and to re-converge to it if one exists.

**How to choose.** Leave off for closed-shell organics. Turn on for radicals, diradicals, triplets and open-shell metal complexes, where the first SCF solution is often not the lowest one (broken symmetry, wrong orbital occupation).

**Cost.** adds one response calculation to each property single point

## Implicit solvation  (`solvation`)
*The continuum-solvent treatment, applied to every stage.*

### `solvation.model`
**Solvation model** · type `choice` · default `SMD`

The implicit-solvent model. The solute sits in a cavity inside a polarizable continuum with the dielectric constant of the chosen solvent.

**How to choose.** SMD adds empirical cavitation/dispersion/repulsion terms on top of CPCM electrostatics and is recommended for solution thermochemistry, pKa/solvation reasoning, and drug-like molecules. CPCM is pure electrostatics and slightly faster for quick tests.

| value | name | what it means | preset |
|---|---|---|---|
| `SMD` | SMD | Truhlar's solvation model: CPCM electrostatics plus an empirical non-electrostatic term. Best choice for solution-phase energies and drug-like compounds. | `recommended` |
| `CPCM` | CPCM | Conductor-like PCM (electrostatics only). Fast continuum electrostatics model. | `fast` |
| `none` | Gas phase only | No continuum. Use when you want bare vertical ionization energies and electron affinities, which is the only context where Koopmans-type descriptors are physically interpretable. |  |

### `solvation.solvents`
**Solvent list** · type `multichoice` · default `['water']`

One full set of calculations is run per entry. 'gas' adds a vacuum reference.

**How to choose.** Start with water alone to keep runtime practical, then add organic or aprotic media (DMSO, methanol, chloroform, acetonitrile) if solvent-dependence panels are needed. Figures are built from the solvent named in figures.reference_solvent.

**Cost.** Linear: 4 solvents = 4x the DFT wall time.

| value | name | what it means | preset |
|---|---|---|---|
| `water` | Water (eps 78.4) | Aqueous medium (recommended default for medicinal chemistry). | `recommended` `fast` |
| `dmso` | DMSO (eps 46.7) | Polar aprotic standard NMR / bioassay cosolvent. |  |
| `methanol` | Methanol (eps 32.6) | Polar protic. |  |
| `ethanol` | Ethanol (eps 24.9) | Polar protic. |  |
| `octanol` | 1-Octanol (eps 9.9) | Standard lipophilic membrane/partitioning reference. |  |
| `chloroform` | Chloroform (eps 4.7) | Low dielectric apolar solvent. |  |
| `dcm` | Dichloromethane (eps 8.9) | Moderate-low dielectric chlorinated solvent. |  |
| `acetonitrile` | Acetonitrile (eps 36.6) | Polar aprotic. |  |
| `acetone` | Acetone (eps 20.5) | Polar aprotic. |  |
| `thf` | THF (eps 7.4) | Ethereal solvent. |  |
| `diethyl_ether` | Diethyl ether (eps 4.2) | Low-dielectric ether. |  |
| `pyridine` | Pyridine (eps 13.0) | Basic aromatic solvent. |  |
| `dioxane` | 1,4-Dioxane (eps 2.2) | Non-polar cyclic ether. |  |
| `toluene` | Toluene (eps 2.4) | Apolar aromatic. |  |
| `benzene` | Benzene (eps 2.3) | Apolar aromatic. |  |
| `cyclohexane` | Cyclohexane (eps 2.0) | Non-polar alkane. |  |
| `hexane` | n-Hexane (eps 1.9) | Non-polar alkane. |  |
| `gas` | Gas phase | No continuum. Useful vacuum reference for vertical ionization energies. |  |

## Property single point  (`property`)
*A second, larger-basis calculation on the optimized geometry - the source of all descriptors.*

### `property.enabled`
**Run property single point** · type `bool` · default `True`

Performs a single-point calculation at a larger basis on the optimized geometry, and takes the orbital energies, populations and cubes from it.

**How to choose.** Keep on. Separating geometry optimization (double-zeta) from the property single point (triple-zeta) gives accurate orbitals, populations, and cubes at low cost, and documents the exact opt // property level of theory on every figure.

**Cost.** One SCF, no gradient - typically 5-15% of the optimization cost.

### `property.functional_sp`
**Functional (property step)** · type `choice` · default ``

The functional for the property single point, independent of the one used for the geometry optimization.

**How to choose.** Empty means reuse the optimization functional, which is the usual choice. Set it when you want a cheap functional to find the geometry and a better one to report orbital energies from - r2SCAN-3c to optimize and wB97X-D4 for the single point is a common pairing. A composite (anything '-3c') carries its own basis and dispersion, so property.basis_sp is ignored for it.

**Cost.** A single point is far cheaper than an optimization, so a more expensive functional here costs little.

| value | name | what it means | preset |
|---|---|---|---|
| `` | Same as the optimization | Reuse theory.functional for the property step. | `recommended` |
| `wB97X-D4` | wB97X-D4 | Range-separated hybrid with D4 dispersion. Recommended general-purpose choice today for geometries, gaps, and non-covalent interaction energies. | `recommended` |
| `wB97M-D4` | wB97M-D4 | Range-separated meta-GGA hybrid with D4 dispersion. Top-tier accuracy for conformers, thermochemistry, and reaction energetics. |  |
| `wB97M-V` | wB97M-V | Range-separated meta-GGA hybrid with VV10 non-local correlation dispersion. |  |
| `wB97X-D3` | wB97X-D3 | Range-separated hybrid with D3 dispersion. Classic alternative to wB97X-D4. |  |
| `wB97X-V` | wB97X-V | Range-separated hybrid with VV10 non-local dispersion. |  |
| `CAM-B3LYP D3BJ` | CAM-B3LYP-D3BJ | Coulomb-attenuated hybrid with D3(BJ). Strong for charge-transfer excitations and UV-Vis. |  |
| `LC-BLYP` | LC-BLYP | Long-range corrected BLYP (pair with D3BJ/D4 for non-covalent interactions). |  |
| `B3LYP D3BJ` | B3LYP-D3BJ | B3LYP plus Grimme's D3 dispersion with Becke-Johnson damping. Strictly better than bare B3LYP for conformational energetics and intramolecular contacts. |  |
| `B3LYP` | B3LYP | Classic hybrid functional. Reliable ground-state geometries for organics; has no dispersion of its own (pair with D3BJ or D4). |  |
| `PBE0 D3BJ` | PBE0-D3BJ | Parameter-free hybrid (25% exact exchange) with D3(BJ) dispersion. Often gives cleaner orbital energies and gaps than B3LYP. |  |
| `M062X` | M06-2X | Meta-hybrid, strong for main-group thermochemistry and non-covalent complexes. Pair with a dense integration grid (DefGrid3). |  |
| `TPSSh D3BJ` | TPSSh-D3BJ | 10%-exchange meta-hybrid with D3(BJ); widely used for transition-metal and bioinorganic complexes. |  |
| `r2SCAN-3c` | r2SCAN-3c | Composite method: meta-GGA with its own fitted triple-zeta basis and D4 dispersion baked in. Fast and accurate for geometries - ignores the basis_opt setting. | `fast` |
| `B97-3c` | B97-3c | Very fast GGA composite with its own basis and D3 dispersion. Great for rapid geometry screening. |  |
| `PBEh-3c` | PBEh-3c | Fast hybrid composite (42% exact exchange) with built-in basis and D3 dispersion. |  |
| `HF-3c` | HF-3c | Ultrafast minimal-basis Hartree-Fock + 3c corrections for rough pre-screening only. |  |
| `r2SCAN D4` | r2SCAN-D4 | Modern regularized meta-GGA with D4 dispersion. Fast without exact-exchange cost. |  |
| `TPSS D3BJ` | TPSS-D3BJ | Non-empirical meta-GGA with D3(BJ); well-behaved for metal-ligand geometries. |  |
| `BP86 D3BJ` | BP86-D3BJ | Classic GGA functional with D3(BJ) dispersion; fast pre-optimization method. |  |
| `PBE D3BJ` | PBE-D3BJ | Parameter-free GGA with D3(BJ) dispersion. |  |
| `B2PLYP D3BJ` | B2PLYP-D3BJ | Double hybrid (DFT + perturbative MP2 correlation) with D3(BJ). Benchmark single points only. |  |
| `revDSD-PBEP86-D4/2021` | revDSD-PBEP86-D4/2021 | Spin-component-scaled double hybrid with D4; among the highest-accuracy single-point methods. |  |
| `wB97X-2` | wB97X-2 | Range-separated double hybrid for high-accuracy thermochemistry single points. |  |

### `property.basis_sp`
**Basis set (property step)** · type `choice` · default `def2-TZVP`

Basis for the single point that generates orbital energies, populations, cubes and MEP.

**How to choose.** This choice is a trade-off between two things you want from the same calculation, and the right answer depends on which one the figure is for. Fully diffuse sets (the '++' in 6-311++G(d,p), the 'aug-' in aug-cc-pVTZ) describe density far from the nuclei, which is where the MEP tail and any genuine anion live. But a neutral organic molecule has a NEGATIVE electron affinity: its LUMO is not a bound state at all, and a diffuse set describes that unbound state as a discretised piece of the continuum. The plotted 'LUMO' then comes out as a vague cloud sitting off the molecule instead of the pi* orbital, and the HOMO-LUMO gap it reports is an artifact of the basis rather than a property of the compound - benzene, phenol, aniline and toluene all gave positive LUMO energies and 9-11 eV gaps at 6-311++G(d,p), against bound pi* LUMOs and 5.5-6.7 eV at def2-TZVP. So: def2-TZVP for an orbital figure, ma-def2-TZVP if you also want a well-converged MEP, and a fully diffuse set only when you are deliberately studying an anion.

**Cost.** Triple-zeta single point on an optimized geometry: minutes for a drug-sized molecule. The diffuse sets are roughly 1.5-2x the cost of def2-TZVP and make the SCF harder to converge.

| value | name | what it means | preset |
|---|---|---|---|
| `def2-TZVP` | def2-TZVP | Karlsruhe triple-zeta, no diffuse functions. Bound pi* LUMO with the right nodal pattern, stable orbital energies, well-behaved populations. The right default for an orbital or gap figure. | `recommended` |
| `ma-def2-TZVP` | ma-def2-TZVP | Minimally augmented: one diffuse shell per atom. Recovers the MEP tail and anion energetics without the continuum-LUMO problem. The compromise choice when one single point has to serve both the MEP and the orbitals. |  |
| `def2-TZVPD` | def2-TZVPD | Fully diffuse Karlsruhe set. For anions and electron affinities, where the extra diffuse functions describe a state that really is bound. |  |
| `def2-QZVP` | def2-QZVP | Karlsruhe quadruple-zeta; near basis-set limit for benchmark single points. |  |
| `def2-QZVPP` | def2-QZVPP | Karlsruhe quadruple-zeta with double polarization; benchmark single points. |  |
| `def2-mSVP` | def2-mSVP | Modified Karlsruhe double-zeta. |  |
| `def2-SVP` | def2-SVP | Double-zeta. Too small for published orbital energies; useful for checking that the pipeline runs. | `fast` |
| `pcseg-1` | pcseg-1 | Jensen polarization-consistent double-zeta for DFT. |  |
| `pcseg-2` | pcseg-2 | Jensen polarization-consistent triple-zeta for DFT. |  |
| `aug-pcseg-2` | aug-pcseg-2 | Diffuse Jensen triple-zeta basis for DFT. |  |
| `cc-pVDZ` | cc-pVDZ | Dunning correlation-consistent double-zeta. |  |
| `cc-pVTZ` | cc-pVTZ | Dunning correlation-consistent triple-zeta. |  |
| `aug-cc-pVDZ` | aug-cc-pVDZ | Diffuse Dunning double-zeta. |  |
| `aug-cc-pVTZ` | aug-cc-pVTZ | Diffuse Dunning triple-zeta (expect continuum LUMOs on neutrals). |  |
| `6-311++G(d,p)` | 6-311++G(d,p) | Pople triple-zeta, diffuse on heavy atoms and hydrogens. Common in the literature. Expect an unbound LUMO for neutral molecules. |  |
| `6-311+G(d,p)` | 6-311+G(d,p) | Pople triple-zeta, diffuse on heavy atoms. |  |
| `6-311G(d,p)` | 6-311G(d,p) | Pople triple-zeta without diffuse functions. |  |

### `property.population`
**Population analysis** · type `choice` · default `Hirshfeld`

The scheme that partitions the total electron density into per-atom charges. These charges are what the condensed Fukui functions are built from.

**How to choose.** Hirshfeld or MBIS are recommended: both are basis-set stable, physically well-defined, and ideal for condensed Fukui reactivity indices. CHELPG and RESP fit electrostatic potentials (useful for force fields), while Mulliken can misbehave with diffuse bases.

| value | name | what it means | preset |
|---|---|---|---|
| `Hirshfeld` | Hirshfeld | Stockholder partitioning against promolecular atomic densities. Basis-set robust; the standard for condensed Fukui functions. | `recommended` |
| `MBIS` | MBIS | Minimal Basis Iterative Stockholder partitioning. Native in ORCA 6; sharper multipoles and basis-set stable charges. |  |
| `CHELPG` | CHELPG | Charges derived by fitting the molecular electrostatic potential on a grid. |  |
| `RESP` | RESP | Restrained electrostatic potential charges (standard for Amber/GAFF force fields). |  |
| `Loewdin` | Loewdin | Symmetrically orthogonalized Mulliken. More stable than Mulliken, still basis-dependent. |  |
| `Mulliken` | Mulliken | The classic. Badly behaved with diffuse functions - can give negative populations. Avoid with any '+' or 'aug-' basis. | `fast` |
| `Mayer` | Mayer | Gives bond orders and valences in addition to charges. |  |

### `property.koopmans_mode`
**Descriptor derivation** · type `choice` · default `both`

How ionization energy and electron affinity are obtained for the global reactivity descriptors.

**How to choose.** 'koopmans' takes IE = -e(HOMO) and EA = -e(LUMO). Be aware this is a Hartree-Fock theorem: in Kohn-Sham DFT, HOMO/LUMO eigenvalues typically deviate from vertical ionization energies and electron affinities by 1-3 eV depending on the functional and solvation. 'delta_scf' computes real energy differences from the N+1 and N-1 calculations (already computed when fukui.enabled is true). 'both' reports both side by side for transparency.

**Cost.** delta_scf needs two extra single points per molecule - already paid for if fukui.enabled.

| value | name | what it means | preset |
|---|---|---|---|
| `both` | Both (recommended) | Report Koopmans and delta-SCF values together so the approximation is visible. | `recommended` |
| `koopmans` | Koopmans only | IE = -e(HOMO), EA = -e(LUMO). | `fast` |
| `delta_scf` | Delta-SCF only | IE = E(cation) - E(neutral), EA = E(neutral) - E(anion), all at the neutral geometry. Vertical, and physically defensible. |  |

### `property.sterics`
**Steric and shape descriptors** · type `bool` · default `True`

Adds a steric descriptor block computed from the optimized geometry: solvent-accessible surface, dispersion (P_int), buried volume per atom, pyramidalization, and the inertial shape indices.

**How to choose.** These come out of MORFEUS and RDKit from the structure the single point already ran on, so they cost no quantum chemistry and no extra program. Molecular terms are appended to descriptors.csv; atom-centred terms are written to atom_descriptors.csv beside the Fukui functions, which is the table to use as a feature matrix for a QSAR or machine-learning model. Note the descriptors describe the single optimized conformer, not a Boltzmann-weighted ensemble.

**Cost.** A couple of seconds per molecule. No ORCA time.

## Fukui functions  (`fukui`)
*Local reactivity: which atoms are electrophilic or nucleophilic.*

### `fukui.enabled`
**Compute condensed Fukui functions** · type `bool` · default `True`

Runs the N+1 and N-1 single points needed for f+, f-, f0, the dual descriptor and the multiphilic descriptor.

**How to choose.** Required for the Fukui panels and the supplementary tables. Also supplies the delta-SCF ionization energies and electron affinities at no extra cost.

**Cost.** Two additional single points per molecule per solvent - roughly 2x the property step.

### `fukui.geometry`
**Geometry for the ion calculations** · type `choice` · default `frozen`

Whether the cation and anion are computed at the neutral geometry or re-optimized.

**How to choose.** 'frozen' gives VERTICAL quantities, which is what Fukui functions are defined from and what you want for reactivity indices. 'relaxed' gives adiabatic values, which are the right thing for redox potentials but NOT for Fukui analysis. Keep frozen unless you specifically want adiabatic ionization energies.

| value | name | what it means | preset |
|---|---|---|---|
| `frozen` | Frozen (vertical) | Single points at the optimized neutral geometry. Correct for Fukui functions and vertical IE/EA. | `recommended` `fast` |
| `relaxed` | Relaxed (adiabatic) | Re-optimize each ion. Gives adiabatic IE/EA; much more expensive and not what Fukui indices are defined from. |  |

### `fukui.smear_scheme`  *(advanced)*
**Degenerate-orbital handling** · type `choice` · default `none`

Whether to average Fukui indices over near-degenerate frontier orbitals.

**How to choose.** Leave at 'none' for closed-shell organics. Symmetric molecules with degenerate frontier orbitals can give misleading single-orbital pictures; in that case the finite-difference route used here is already the robust answer.

| value | name | what it means | preset |
|---|---|---|---|
| `none` | None | Straight finite differences of the atomic populations. | `recommended` |

## UV-Vis spectra (TDDFT)  (`uvvis`)
*Vertical excitation energies and oscillator strengths.*

### `uvvis.enabled`
**Run a TDDFT calculation for UV-Vis** · type `bool` · default `False`

One extra single point per molecule and solvent at the optimized geometry, at the property-step functional and basis set, writing the vertical excitations.

**How to choose.** Adds uvvis_transitions.csv and, with figures.which including uv_spectrum, the spectrum. Use a functional suited to excitations: range-separated hybrids such as wB97X-D4 are the usual choice for drug-sized organic molecules, and a plain B3LYP underestimates charge-transfer excitations. With the CPCM model ORCA applies its linear-response (non-equilibrium) treatment; for SMD the solvent enters through the ground-state reaction field only.

**Cost.** Roughly 2-5 times a property single point at 20 roots.

### `uvvis.nroots`
**Excited states to compute** · type `int` · default `20` · range `1–200`

Number of singlet excited states.

**How to choose.** 20 reaches about 200 nm for most drug-like molecules with one or two aromatic rings; increase it for larger chromophores or when the last computed state is still below the wavelength you care about (the figure warns when it is).

### `uvvis.tda`  *(advanced)*
**Tamm-Dancoff approximation** · type `bool` · default `True`

Solves the CIS-like TDA equations instead of full linear-response TDDFT.

**How to choose.** ORCA's default. TDA is cheaper and more robust near triplet instabilities; the excitation energies differ from full TDDFT by a few hundredths of an eV for typical singlet excitations.

### `uvvis.triplets`  *(advanced)*
**Include triplet states** · type `bool` · default `False`

Also solves for triplet excited states alongside singlets in TDDFT (doubles spin manifolds).

**How to choose.** Keep OFF for routine UV-Vis absorption spectra (singlet transitions dominate). Turn ON for photosensitizers, phosphorescence, or singlet-triplet gap analysis.

### `uvvis.solvent_eq`  *(advanced)*
**TDDFT solvent equilibration** · type `choice` · default `noneq`

Whether solvated TDDFT uses fast non-equilibrium linear response or full equilibrium solvation.

**How to choose.** 'noneq' (non-equilibrium) matches vertical Frank-Condon UV-Vis absorption where solvent nuclei cannot reorient during electronic excitation. Use 'eq' for relaxed emission / state-specific equilibrium studies.

| value | name | what it means | preset |
|---|---|---|---|
| `noneq` | Non-equilibrium (linear response) | Physical choice for vertical absorption spectra. | `recommended` `fast` |
| `eq` | Equilibrium (cpcmeq true) | Full solvent relaxation for adiabatic/emission excited-state studies. |  |

## NMR chemical shifts (GIAO)  (`nmr`)
*Isotropic shieldings and shifts relative to a computed reference.*

### `nmr.enabled`
**Compute NMR chemical shifts** · type `bool` · default `False`

GIAO shieldings at the optimized geometry of every molecule, plus the same calculation on tetramethylsilane (TMS) at the same level to turn shieldings into shifts: delta = sigma(TMS) - sigma.

**How to choose.** Adds nmr_shieldings.csv, nmr_environments.csv and, with figures.which including nmr_spectrum, a 1H spectrum. Shifts are as good as the functional, the basis set and the conformers behind them: a flexible molecule needs the conformer ensemble (ensemble.enabled; nmr.use_ensemble averages over it), and an implicit solvent cannot describe hydrogen bonding, so OH and NH shifts are flagged as unreliable. There is no spin-spin coupling: every environment is a single line.

**Cost.** One single point per molecule (and per conformer with the ensemble), plus TMS once.

### `nmr.nuclei`
**Nuclei** · type `choice` · default `H`

Which elements get GIAO chemical shieldings.

**How to choose.** 1H and 13C are computed in the same ORCA GIAO single point against the same TMS reference, so adding 13C adds almost no overhead beyond the NMR job. When 13C is enabled, a separate proton-decoupled 13C spectrum figure (nmr_13c_spectrum) and 13C shift table are produced alongside 1H.

| value | name | what it means | preset |
|---|---|---|---|
| `H` | 1H only | Proton chemical shifts. | `recommended` |
| `C` | 13C only | Proton-decoupled carbon-13 chemical shifts. |  |
| `H,C` | 1H and 13C | Both proton and carbon-13 chemical shifts. |  |

### `nmr.functional`  *(advanced)*
**Functional for the shieldings** · type `str` · default ``

Empty reuses the property-step functional.

**How to choose.** Shieldings are sensitive to the functional and to the basis set; the usual choices are hybrids such as PBE0 or B3LYP with a triple-zeta basis, and basis sets designed for shieldings (pcSseg-2) do better than a general def2-TZVP. Check a benchmark for your class of molecules.

| value | name | what it means | preset |
|---|---|---|---|
| `` | Same as property step | Reuse property.functional_sp (or theory.functional). | `recommended` |
| `PBE0` | PBE0 | Standard hybrid for 1H/13C GIAO chemical shifts with low MAE on organic drugs. |  |
| `PBE0 D3BJ` | PBE0-D3(BJ) | PBE0 with D3(BJ) dispersion; matches PBE0-D3BJ optimization/property pipelines. |  |
| `B3LYP` | B3LYP | Classic hybrid functional widely benchmarked for organic GIAO NMR shifts. |  |
| `B3LYP D3BJ` | B3LYP-D3(BJ) | B3LYP with D3(BJ) dispersion. |  |
| `wB97X-D4` | wB97X-D4 | Range-separated hybrid with D4 dispersion. |  |
| `revTPSS` | revTPSS | Meta-GGA; fast and accurate for 1H/13C shielding with pcSseg-2. |  |
| `M062X` | M06-2X | Meta-hybrid functional (pair with DefGrid3). |  |
| `r2SCAN-3c` | r2SCAN-3c | Fast composite method (carries its own basis; ignores nmr.basis). | `fast` |

### `nmr.basis`  *(advanced)*
**Basis set for the shieldings** · type `str` · default ``

Empty reuses property.basis_sp.

**How to choose.** See nmr.functional.

| value | name | what it means | preset |
|---|---|---|---|
| `` | Same as property step | Reuse property.basis_sp. | `recommended` |
| `pcSseg-2` | pcSseg-2 (NMR triple-zeta) | Jensen's polarization-consistent basis designed specifically for NMR shieldings; gold standard for organic 1H/13C. |  |
| `pcSseg-1` | pcSseg-1 (NMR double-zeta) | Fast Jensen NMR shielding basis for screening. | `fast` |
| `pcSseg-3` | pcSseg-3 (NMR quadruple-zeta) | Benchmark-grade NMR shielding basis; high cost. |  |
| `def2-TZVP` | def2-TZVP | General triple-zeta Karlsruhe basis. |  |
| `def2-TZVPP` | def2-TZVPP | Triple-zeta with extra polarization on hydrogens — helpful for 1H chemical shifts. |  |
| `def2-SVP` | def2-SVP | Double-zeta Karlsruhe basis (fast). |  |
| `6-311+G(2d,p)` | 6-311+G(2d,p) | Classic Pople triple-zeta NMR basis (standard in DP4/DP4+ benchmarks). |  |

### `nmr.reference_smiles`  *(advanced)*
**Reference compound** · type `str` · default `C[Si](C)(C)C`

The compound whose shielding defines 0 ppm; its geometry is optimized with the main settings and its shielding computed with the shielding settings.

**How to choose.** TMS for 1H and 13C. Change it only to refer to another standard, and then read the shifts as relative to that compound.

### `nmr.explicit_solvent`  *(advanced)*
**Explicit solvent molecules (cluster-continuum)** · type `int` · default `0` · range `0–30`

Number of explicit solvent molecules ORCA's SOLVATOR places around each solute before a second, cluster-continuum NMR calculation. 0 = implicit solvent only.

**How to choose.** 0 for CH protons, which the continuum describes well. 3-8 when OH, NH or COOH shifts matter: those protons are set by the hydrogen bond they donate, which only explicit solvent provides. Results go to separate *_microsolv.csv tables next to the implicit-only ones. Needs xTB (ships with ORCA 6) and a non-gas solvent; one cluster is one sample of the solvent shell (see nmr.solvator_random for more).

**Cost.** one xTB placement, one cluster optimization and one larger GIAO job per molecule

### `nmr.solvator_random`  *(advanced)*
**New solvent shell (random seed)** · type `bool` · default `False`

Runs SOLVATOR with RANDOMSOLV TRUE. By default ORCA uses a fixed seed, so the same solute always gets the same cluster; with this on, each new project (or work directory) gets a different one.

**How to choose.** Turn on to sample several solvent shells: run the same compounds in separate project folders and average the shifts. A rerun in one folder keeps its cluster. A random cluster cannot be rebuilt from the input, so archive the *_solvator.solvator.xyz files with the results.

### `nmr.cluster_xtb_preopt`  *(advanced)*
**Pre-relax clusters with GFN2-xTB** · type `bool` · default `True`

Optimizes each SOLVATOR cluster with GFN2-xTB (ALPB continuum) and computes its xTB Hessian before the DFT cluster optimization, which then starts from the relaxed cluster and reads that Hessian.

**How to choose.** Keep on. A freshly placed cluster has many soft hydrogen-bond modes; without a pre-relaxed start and a real Hessian the DFT optimization can wander until it reaches ORCA's step limit without converging.

**Cost.** one xTB optimization and numerical xTB Hessian per cluster (seconds to minutes)

### `nmr.cluster_opt_maxiter`  *(advanced)*
**Step limit for the DFT cluster optimization** · type `int` · default `0` · range `0–1000`

Maximum geometry steps for each DFT cluster optimization attempt. 0 keeps ORCA's default (3 x number of atoms).

**How to choose.** Lower it to bound the run time per attempt. A cluster that still does not converge after nmr.cluster_max_restarts continuations is reported and left out of the cluster NMR rather than used as if it were a minimum.

### `nmr.cluster_max_restarts`  *(advanced)*
**Automatic cluster continuation restarts** · type `int` · default `2` · range `0–5`

Maximum automatic continuation attempts inside `dft run` when a microsolvation cluster optimization hits the step limit without converging. 0 disables automatic restarts.

**How to choose.** Floppy explicit-solvent clusters (e.g. 4 DMSO around a small solute) can hit the initial BFGS step limit before converging. With 2 (recommended), dftfig automatically archives the unconverged attempt and continues from the last geometry at the exact same DFT level using RAM-safe %geom escalations (damped trust radius on restart 1; Cartesian L-BFGS on restart 2). Raising to 3+ enables an exact DFT Hessian refresh on later restarts (expensive on large clusters). Any cluster still unconverged after the budget remains excluded from NMR tables.

### `nmr.use_ensemble`  *(advanced)*
**Average over the conformer ensemble** · type `bool` · default `True`

When the ensemble stage has run, shieldings are computed for every weighted conformer and Boltzmann-averaged atom by atom.

**How to choose.** Without the ensemble the shifts describe the single optimized structure.

## Conformer ensemble  (`ensemble`)
*Boltzmann-weighted descriptors over several DFT conformers.*

### `ensemble.enabled`
**Run the conformer-ensemble stage** · type `bool` · default `False`

Searches conformers with ORCA's GOAT at the GFN2-xTB level, re-optimizes the lowest ones with DFT, ranks them by free energy and Boltzmann-weights the descriptors.

**How to choose.** The single optimized structure that the rest of the pipeline describes is one conformer. For a flexible molecule (several rotatable bonds) its descriptors can differ from the ensemble average; this stage measures by how much. Rigid molecules come out with one conformer and cost almost nothing extra.

**Cost.** About ensemble.max_dft times the optimization and property steps for each molecule, plus the GOAT search (minutes to hours for a flexible drug).

### `ensemble.max_dft`
**Conformers re-optimized with DFT** · type `int` · default `5` · range `1–50`

At most this many of the lowest GOAT conformers are taken on to DFT.

**How to choose.** 5 covers the conformers that carry weight for most drug-sized molecules. The run reports how much Boltzmann weight the DFT set holds, so you can see whether it was enough.

### `ensemble.window_kcal`
**GOAT energy window** — kcal/mol · type `float` · default `3.0` · range `0.1–20.0`

Only conformers within this xTB energy of the lowest one are considered.

**How to choose.** 3 kcal/mol keeps what matters at body temperature (a conformer 3 kcal/mol up has about 1% of the weight of the lowest) while GFN2-xTB ranking errors of that order are tolerated by the DFT step that re-ranks them.

### `ensemble.xtb_implicit_solvent`  *(advanced)*
**Use ALPB solvent in the xTB search** · type `bool` · default `True`

Adds the ALPB implicit solvent (the first solvation.solvents entry) to the GOAT search, so the conformers are ranked in the medium the DFT step uses.

**How to choose.** Switch off to search in the gas phase, which favours intramolecular hydrogen bonds more strongly than water does.

### `ensemble.goat_nprocs`  *(advanced)*
**Cores for the GOAT search** · type `int` · default `0` · range `0–`

0 uses execution.nprocs.

**How to choose.** GOAT parallelizes over conformers, so more cores shorten the search almost linearly.

### `ensemble.duplicate_rmsd`  *(advanced)*
**Duplicate threshold (RMSD)** — A · type `float` · default `0.15` · range `0.0–`

Two DFT conformers closer than this heavy-atom RMSD and within ensemble.duplicate_dg of each other in free energy are the same minimum.

**How to choose.** DFT re-optimization can pull two xTB conformers into one minimum; counting it twice would double its Boltzmann weight.

### `ensemble.duplicate_dg`  *(advanced)*
**Duplicate threshold (free energy)** — kcal/mol · type `float` · default `0.1` · range `0.0–`

See ensemble.duplicate_rmsd.

**How to choose.** Both thresholds must be met for two structures to be merged.

### `ensemble.energy_unit`  *(advanced)*
**Unit of the GOAT ensemble energies** · type `choice` · default `auto`

How the energies on the comment lines of the GOAT ensemble file are read.

**How to choose.** 'auto' decides from the numbers; set it explicitly if the log says it guessed wrong.

| value | name | what it means | preset |
|---|---|---|---|
| `auto` | Detect | Absolute energies in Eh are recognized by their size. |  |
| `Eh` | Hartree | The comment lines hold absolute energies in Eh. |  |
| `kcal/mol` | kcal/mol | The comment lines hold energies relative to the lowest conformer in kcal/mol. |  |

## Bioactive pose strain  (`strain`)
*Conformational strain penalty of a supplied 3D docked/crystal pose relative to the solution DFT minimum.*

### `strain.enabled`
**Compute docked pose conformational strain** · type `bool` · default `False`

Evaluates the electronic conformational strain energy (delta-E_strain in kcal/mol) and symmetry-corrected heavy-atom RMSD of each supplied 3D pose relative to the unconstrained solution DFT minimum (and lowest GOAT conformer when ensemble runs).

**How to choose.** Turn on when your 3D SDF/MOL/PDB/XYZ inputs are docked poses or crystal ligands and you want to triage high-strain poses (> 5 kcal/mol) against the unconstrained solution minimum (Perola & Charifson 2004). Molecules supplied only as SMILES (no 3D pose) are skipped cleanly with a note.

**Cost.** Up to 2 extra ORCA jobs per 3D molecule per solvent (H-only relaxation + property SP).

### `strain.relax_hydrogens`
**Relax hydrogens on the docked pose** · type `bool` · default `True`

Optimizes only hydrogen positions (%geom OptimizeHydrogens true) while keeping all heavy atoms frozen in the supplied docked pose before evaluating the single-point energy.

**How to choose.** Keep on (recommended). Docking programs and X-ray structures often place hydrogens at force-field or idealized bond lengths that add several kcal/mol of artificial strain; H-only DFT relaxation removes that artifact while preserving the exact heavy-atom binding conformation.

## Volumetric data (cube files)  (`cubes`)
*The 3D grids behind the orbital and MEP panels of the frontier_orbitals figure.*

### `cubes.enabled`
**Generate cube files** · type `bool` · default `True`

Writes Gaussian-format .cube files for the frontier orbitals, the electron density and the electrostatic potential.

**How to choose.** Needed for the frontier_orbitals panels B and C and for the lipophilicity figure. The cubes are also directly loadable in Avogadro and GaussView if you want to look around interactively.

**Cost.** Cube generation is cheap; the MEP evaluation is the slow part (see cubes.esp).

### `cubes.grid_points`
**Grid points per axis** — points · type `int` · default `80` · range `20–200`

Resolution of the volumetric grid. The cube contains this value cubed points in total.

**How to choose.** 80 gives smooth publication-quality isosurfaces for a 30-atom molecule. 40 is visibly faceted and should only be used for testing. Going past 120 produces files of hundreds of MB for no visible gain. Remember the cost is cubic: 80 -> 512,000 points, 120 -> 1,728,000.

**Cost.** Cubic in this number. Dominates MEP evaluation time and disk usage.

### `cubes.orbitals`
**Which orbitals to plot** · type `choice` · default `homo_lumo`

Selects the molecular orbitals written as cubes.

**How to choose.** homo_lumo covers frontier_orbitals panel B. Extend to homo_lumo_pm1 when a frontier orbital is nearly degenerate with the one below/above it and a single-orbital picture would mislead - check the orbital energies in descriptors.csv first.

| value | name | what it means | preset |
|---|---|---|---|
| `homo_lumo` | HOMO and LUMO | The two frontier orbitals. What frontier_orbitals panel B shows. | `recommended` `fast` |
| `homo_lumo_pm1` | HOMO-1 ... LUMO+1 | Four orbitals - use when frontier orbitals are near-degenerate. |  |
| `homo_lumo_pm2` | HOMO-2 ... LUMO+2 | Six orbitals. Rarely needed for a figure. |  |

### `cubes.esp`
**Compute electrostatic potential** · type `bool` · default `True`

Evaluates V(r) at every grid point with orca_vpot and writes a matching ESP cube, which is then painted onto the density isosurface to make the MEP map.

**How to choose.** Required for frontier_orbitals panel C. Note this is a genuine quantum-mechanical MEP from the SCF density, not a point-charge approximation.

**Cost.** Scales as (basis functions)^2 x (grid points). Roughly 5-10 min for a 30-atom molecule on an 80^3 grid at triple-zeta; use cubes.esp_nprocs to parallelize.

### `cubes.esp_nprocs`  *(advanced)*
**Parallel processes for MEP** — processes · type `int` · default `1` · range `1–64`

Number of MPI processes for orca_vpot. 1 runs the serial binary, which is the only form that works reliably after a completed job.

**How to choose.** Leave this at 1. The parallel build of orca_vpot re-reads the SHARK basis scratch file <job>.SHARKINP.tmp, and ORCA deletes that file whenever a calculation terminates normally - so the parallel path fails for exactly the jobs you want a MEP from, with a 'Failed to read NAtoms, NBasis, NShells' error. The serial binary rebuilds everything from the .gbw and is fast enough: 512,000 grid points on a 12-atom molecule takes about 37 s. If you do raise it, a failure falls back to serial automatically.

### `cubes.esp_analysis_isovalue`  *(advanced)*
**Density isovalue for ESP surface descriptors** — a.u. · type `float` · default `0.001` · range `0.0001–0.05`

Electron-density isosurface (a.u.) used to extract quantitative Politzer-Murray surface ESP descriptors (Vs,max, Vs,min, Pi, nu, areas, and halogen/chalcogen sigma-holes).

**How to choose.** 0.001 a.u. is the standard Bader/Politzer-Murray molecular surface (~van der Waals envelope) used across QSAR and halogen-bonding benchmarks. Computed directly from eldens.cube and esp.cube at zero extra ORCA cost.

### `cubes.keep_cubes`  *(advanced)*
**Keep cube files after rendering** · type `bool` · default `True`

Whether to retain the .cube files once the figures have been produced.

**How to choose.** Keep them if you want to re-render with different isovalues or inspect the orbitals in Avogadro later - regenerating means rerunning the SCF. Set to false only if disk space is tight: an 80^3 cube is about 14 MB and you get four or more per molecule per solvent.

## MD & docking charge export  (`export`)
*Export exact, integer-conserved DFT partial charges into Tripos .mol2, .pqr and .sdf files.*

### `export.charges`
**Export partial-charge files after DFT** · type `bool` · default `False`

Automatically writes optimized 3D structures carrying integer-conserved DFT partial charges (.mol2, .pqr, .sdf) into runs/charges/ for MD parameterization and docking.

**How to choose.** Zero extra ORCA cost — reuses atomic populations already computed during the property single point. You can also run `dft export-charges` retroactively on any finished run directory without enabling this flag.

### `export.charge_scheme`
**Charge scheme to export** · type `choice` · default `auto`

Which DFT atomic population scheme to write into the exported charge files.

**How to choose.** 'auto' reuses property.population from the run. RESP and CHELPG are standard for AMBER/GAFF/OpenMM MD parameterization; MBIS and Hirshfeld are also supported.

| value | name | what it means | preset |
|---|---|---|---|
| `auto` | Match property.population | Reuse whichever population scheme the property single point computed. | `recommended` `fast` |
| `RESP` | RESP | Restrained electrostatic potential charges (AMBER/GAFF standard). |  |
| `CHELPG` | CHELPG | Grid-fitted electrostatic potential charges. |  |
| `MBIS` | MBIS | Minimal Basis Iterative Stockholder charges. |  |
| `Hirshfeld` | Hirshfeld | Hirshfeld stockholder charges. |  |
| `Loewdin` | Löwdin | Löwdin orthogonalized population charges. |  |
| `Mulliken` | Mulliken | Mulliken population charges. |  |

### `export.symmetry_average`
**Symmetry-average equivalent atoms** · type `bool` · default `True`

Average partial charges across topologically equivalent atoms (e.g. methyl hydrogens, phenyl ortho/meta pairs, carboxylate oxygens) before enforcing exact integer net charge.

**How to choose.** Keep on for MD force fields (AMBER/GROMACS/OpenMM), where chemically equivalent atoms in rotating groups must share identical charges.

### `export.formats`
**Exported charge file formats** · type `multichoice` · default `['mol2', 'pqr', 'sdf']`

File formats written by charge export.

**How to choose.** mol2 (Tripos SYBYL atom/bond types) feeds acpype, antechamber and docking rescorers; pqr carries Bondi/Cordero VdW radii for APBS/electrostatics; sdf stores atom.dprop.PartialCharge with full provenance tags.

| value | name | what it means | preset |
|---|---|---|---|
| `mol2` | Tripos .mol2 | SYBYL atom/bond types + conserved DFT charges. | `recommended` `fast` |
| `pqr` | PQR (.pqr) | Coordinates + conserved charges + Bondi/Cordero VdW radii. | `recommended` |
| `sdf` | Charge-tagged .sdf | 3D SDF with atom.dprop.PartialCharge and provenance tags. | `recommended` |

## 3D rendering  (`render`)
*How the orbital, MEP and lipophilicity surfaces are drawn.*

### `render.engine`
**Rendering engine** · type `choice` · default `pymol`

The program that turns cube files into images.

**How to choose.** PyMOL is scripted headlessly, needs no clicking, and produces consistent camera angles across panels - which is what makes a multi-molecule figure readable. 'none' skips rendering and leaves you the cubes to open in Avogadro or GaussView yourself.

| value | name | what it means | preset |
|---|---|---|---|
| `pymol` | PyMOL | Scripted via generated .pml files and ray-traced offscreen. Best control over colour ramps and camera. | `recommended` `fast` |
| `none` | None - cubes only | Stop after cube generation. Open the .cube files in Avogadro or GaussView and render by hand. |  |

### `render.width`
**Image width** — px · type `int` · default `1600` · range `200–`

Pixel width of each rendered 3D panel before assembly into the figure.

**How to choose.** 1600 px per panel gives a 4-panel row at roughly 300 dpi across a journal page. Raise to 2400 for a full-page figure; ray-trace time scales with the pixel count.

### `render.height`
**Image height** — px · type `int` · default `1200` · range `200–`

Pixel height of each rendered 3D panel.

**How to choose.** Keep the aspect ratio close to the shape of your molecules (4:3 works well for most planar and elongated organic molecules).

### `render.ray_trace`
**Ray-trace images** · type `bool` · default `True`

Use PyMOL's ray tracer rather than the OpenGL preview for the final image.

**How to choose.** On for publication figures - it gives proper shadows, smooth surfaces and anti-aliased edges. Off while testing camera angles or layouts.

**Cost.** Seconds to a minute per panel depending on pixel count and surface complexity.

### `render.orbital_isovalue`
**Orbital isosurface value** — e^(1/2) bohr^(-3/2) · type `float` · default `0.02` · range `0.001–`

The contour level at which molecular-orbital lobes are drawn. Both +value and -value surfaces are rendered, in two different colours.

**How to choose.** 0.02 is the near-universal convention in the literature and what most published HOMO/LUMO figures use; 0.05 gives tighter, smaller lobes and 0.01 gives diffuse, sprawling ones that can obscure the molecular skeleton. Always use the SAME value for every molecule in a comparison and report it in the figure caption.

### `render.density_isovalue`
**Density isosurface value** — e/bohr^3 · type `float` · default `0.0004` · range `1e-05–`

The electron-density contour that defines the molecular surface onto which the electrostatic potential is painted for the MEP map.

**How to choose.** 0.0004 a.u. is Bader's definition of the molecular surface and encloses roughly 99% of the electron density - the standard choice for MEP maps and the one that corresponds to the van der Waals surface. 0.002 a.u. gives a tighter surface closer to the nuclei, with systematically larger |V| values. Must be identical across panels, and must be stated in the caption.

### `render.esp_range`
**MEP colour-scale limits** — a.u. · type `float` · default `0.05` · range `0.001–`

The electrostatic potential is coloured from -value (red, electron-rich) to +value (blue, electron-poor). 0.05 a.u. is about 31 kcal/mol.

**How to choose.** This is the single most abused setting in published MEP figures. If each panel is auto-scaled to its own min/max - which is what most GUIs do by default - then panels CANNOT be compared, because the same colour means a different potential in each one. Fixing one range across all molecules is what makes frontier_orbitals panel C a real comparison. 0.05 a.u. suits neutral organics with hydroxyl and methoxy groups; widen it if your series includes charged species.

### `render.esp_scale`
**MEP scaling mode** · type `choice` · default `auto_shared`

How the electrostatic-potential colour range is chosen across the panels.

**How to choose.** A fixed range is right for a set of neutral molecules and is what makes panels comparable. It breaks for ions: the potential around a +1 cation is positive essentially everywhere and far outside +-0.05 a.u., so the panel saturates into a featureless blue blob and all the chemical detail is lost. 'auto_shared' measures the potential on each molecular surface and picks ONE range that covers them all - still a fair comparison, and it prints the range on the colour bar. 'per_panel' scales each molecule separately: use it only to show one molecule's own detail, never to compare, and the figure then labels each panel with its own range. 'fixed' uses render.esp_range exactly.

| value | name | what it means | preset |
|---|---|---|---|
| `auto_shared` | One range covering every panel, measured from the data | Comparable across panels and safe for mixed charges. | `recommended` `fast` |
| `fixed` | Exactly render.esp_range | Reproducible and comparable, but saturates for charged species. |  |
| `per_panel` | Each molecule scaled to its own range | Maximum detail per molecule; panels are NOT comparable. |  |

### `render.esp_autoscale`
**Auto-scale MEP per molecule (legacy)** · type `bool` · default `False`

If true, each MEP panel is scaled to its own potential range instead of the fixed esp_range.

**How to choose.** Leave this OFF for any comparative figure. It exists only because reviewers sometimes ask to see a single molecule's full dynamic range. If you turn it on, the pipeline writes the per-panel range into the figure so the reader is not misled.

### `render.esp_palette`
**MEP colour palette** · type `choice` · default `rwb`

The colour ramp used for the electrostatic potential surface.

**How to choose.** 'rwb' (red-white-blue) is the recommended diverging scientific palette because white marks zero potential unambiguously and remains readable in greyscale. 'spectral' gives a classic blue-green-yellow-orange-red map. Rainbow ramps are not perceptually uniform and can exaggerate mid-range gradients.

| value | name | what it means | preset |
|---|---|---|---|
| `rwb` | Red-white-blue | Diverging, perceptually balanced, zero is unmistakable. Recommended default. | `recommended` |
| `spectral` | Blue-green-yellow-orange-red | Five-stop spectral ramp: red = negative potential (electron-rich), blue = positive. |  |
| `rainbow` | Rainbow (PyMOL default) | Legacy rainbow ramp. Generally not recommended for quantitative figures. |  |

### `render.orbital_colors`
**Orbital lobe colours** · type `str` · default `firebrick,skyblue`

Two comma-separated colour names for the positive and negative phase of each orbital.

**How to choose.** Any PyMOL colour name works. Keep the two phases strongly contrasting; avoid red/green for colour-blind readers. The classic choices are red/blue or orange/cyan.

### `render.background`
**Background** · type `choice` · default `white`

Background of the rendered panels.

**How to choose.** 'transparent' is the most flexible for figure assembly - it composites onto any page colour. 'white' is safest if the journal flattens alpha channels.

| value | name | what it means | preset |
|---|---|---|---|
| `white` | White | Opaque white. Safe everywhere. | `fast` |
| `transparent` | Transparent | Alpha channel preserved; best for assembly. | `recommended` |
| `black` | Black | For slides and posters. |  |

### `render.orientation`
**Molecular orientation** · type `choice` · default `principal_plane`

How each molecule is rotated before rendering.

**How to choose.** 'principal_plane' puts the molecular plane in the screen plane using the inertia tensor, which is what you want for flat fused-ring systems - every panel ends up oriented the same way, so the reader compares chemistry rather than viewpoint. 'first_molecule' aligns everything onto the first molecule's frame, which is better for a congeneric series that shares a scaffold: the maximum common substructure is found across the whole set, the first molecule's copy of it defines the frame, and every other molecule is least-squares fitted onto that. If the set shares nothing large enough to orient by, dftfig says so and each panel falls back to its own principal axes. 'none' keeps the ORCA orientation, which is essentially arbitrary.

| value | name | what it means | preset |
|---|---|---|---|
| `principal_plane` | Principal plane (inertia tensor) | Molecular plane parallel to the screen. Best for planar aromatics. | `recommended` `fast` |
| `first_molecule` | Align to first molecule | Least-squares fit of every molecule onto the first by maximum common substructure. Best for a congeneric series. |  |
| `none` | As calculated | Whatever orientation ORCA left. Not recommended for figures. |  |

### `render.stick_radius`  *(advanced)*
**Stick radius** — A · type `float` · default `0.12`

Bond cylinder radius in the ball-and-stick representation.

**How to choose.** 0.12-0.15 A reads well at figure scale. Thinner sticks disappear when the figure is reduced to a single column.

### `render.sphere_scale`  *(advanced)*
**Atom sphere scale** · type `float` · default `0.22`

Atomic sphere radius as a fraction of the van der Waals radius.

**How to choose.** 0.22 gives the conventional ball-and-stick look. 1.0 would give a space-filling model, which hides the orbital lobes.

### `render.surface_quality`
**Surface mesh quality** · type `int` · default `2` · range `0–4`

Tessellation density of the molecular and isodensity surfaces. Higher values subdivide the mesh further, so curved regions read as smooth rather than faceted.

**How to choose.** 2 is the right setting for a figure; 0-1 leave visible facets on small molecules, which is what makes a surface look blocky. 3 and above rarely changes anything you can see and makes ray tracing noticeably slower. If a surface still looks angular at 2, the problem is usually colour banding rather than geometry - raise render.surface_color_smoothing instead.

**Cost.** Each step roughly doubles the vertex count and the ray-trace time for that surface.

### `render.surface_color_smoothing`
**Surface colour smoothing** · type `float` · default `0.8` · range `0.0–1.0`

How far per-atom colours are blended across the molecular surface (PyMOL's surface_color_smoothing_threshold).

**How to choose.** This controls colour banding, not geometry. Each surface vertex takes its colour from the nearest atom, so with little smoothing you get hard-edged patches wherever two atoms of different value meet - the blocky look on a lipophilicity map. 0.30 blends them into a continuous gradient, which is the honest rendering of a fragment-based potential anyway, since the underlying quantity is a distance-weighted sum rather than a per-atom step function. Compared side by side on a carbazole: PyMOL's default of 0.05 and a value of 0.30 both leave visible angular wedges; 0.80 gives a continuous gradient while each feature is still clearly attributable to its atom; 1.00 begins to wash out small localized features. Lower it toward 0.05 if you want to see exactly which atom owns which patch. Affects only per-atom colouring (the lipophilicity figure), not the ramp-coloured MEP surface, which is already continuous.

### `render.surface_transparency`
**Surface transparency** · type `float` · default `0.25` · range `0.0–1.0`

Transparency of the MEP and lipophilicity surfaces, 0 = opaque, 1 = invisible.

**How to choose.** 0.2-0.3 lets the molecular skeleton show through the surface, which is what makes a MEP map interpretable - otherwise the reader cannot tell which atom a red patch belongs to. Set to 0 if you want the classic opaque surface.

### `render.show_hydrogens`
**Show hydrogens** · type `bool` · default `True`

Whether hydrogen atoms appear in the 3D panels.

**How to choose.** Keep hydrogens visible when hydrogen-bond donors or positive MEP patches over NH/OH groups matter for the interpretation.

### `render.pymol_path`  *(advanced)*
**PyMOL executable** · type `path` · default ``

Full path to the PyMOL binary. Empty means search PATH, then the directory of the Python interpreter running the pipeline.

**How to choose.** Only set this if you have several PyMOL installations and need a specific one - for example a licensed Incentive PyMOL rather than the open-source build.

### `render.label_atoms`
**Atom-number labels** · type `str` · default ``

Comma-separated 1-based atom indices to label in the geometry panel, e.g. '3,4,9'.

**How to choose.** Highlight the exact RDKit/ORCA atom indices discussed in your text so geometries, Fukui indices, and figures share one unambiguous numbering scheme. Leave empty for no labels.

## Figure assembly  (`figures`)
*Which figures to build and how they are typeset.*

### `figures.which`
**Figures to produce** · type `multichoice` · default `['frontier_orbitals', 'speciation', 'lipophilicity', 'mpo_metabolism']`

Selects which figures are assembled. The four below are built in; any plugin discovered in figures.plugin_dir or registered by an installed package can be named here too.

**How to choose.** frontier_orbitals needs the full DFT chain: cubes and 3D rendering. The other three need only the optimized geometries plus the derived properties, so they are quick to iterate on once the DFT has run once. The older names fig2 / fig12 / fig13 / fig14 still work and are migrated automatically.

| value | name | what it means | preset |
|---|---|---|---|
| `frontier_orbitals` | Geometry, frontier orbitals and MEP | Three rows: optimized structures with the minimum check, HOMO and LUMO with the gap, and the electrostatic potential mapped on the electron density. Requires DFT, cubes and rendering. | `recommended` `fast` |
| `speciation` | Acid-base speciation vs pH | Annotated 2D structures showing every ionizable centre, plus net molecular charge across pH 0-14. pKa is predicted from structure unless you supply measured values. | `recommended` |
| `lipophilicity` | Lipophilicity surfaces | Per-atom Crippen lipophilicity painted on the molecular surface, with TPSA and clogP. Requires optimized geometries and rendering. | `recommended` |
| `mpo_metabolism` | CNS MPO space and metabolism maps | logD against TPSA with the CNS MPO score, plus site-of-metabolism maps weighted by the radical Fukui index. | `recommended` |
| `ir_spectrum` | Infrared spectra | Harmonic IR spectrum of every molecule, broadened with Lorentzians, read from the frequency job the optimization already ran. Also writes ir_peaks.csv. Not drawn unless you select it. |  |
| `uv_spectrum` | UV-Vis spectra | Spectrum from the TDDFT excitations (needs uvvis.enabled), Gaussian-broadened, with the oscillator strengths as sticks. Also writes uv_spectra.csv. Not drawn unless you select it. |  |
| `spin_density` | Spin density of open-shell molecules | Loewdin spin populations (alpha minus beta) of radicals, triplets and other open-shell molecules on the 2D structure, with <S^2>. Closed-shell molecules are left out. Not drawn unless you select it. |  |
| `nmr_spectrum` | 1H NMR spectra | Stick-and-line spectrum of the computed proton environments (needs nmr.enabled): one line per environment, area proportional to the proton count, no coupling. Also writes nmr_spectra.csv. Not drawn unless you select it. |  |
| `covalent_reactivity` | Covalent reactivity (omega+, dual descriptor) | Two-row 2D heavy-atom maps of local electrophilicity omega+ = omega * f+ (candidate covalent warhead sites) and dual descriptor delta_f = f+ - f- (electrophilic vs nucleophilic regions) on shared colour scales. Not drawn unless you select it. |  |

### `figures.plugin_dir`  *(advanced)*
**Where your own figures live** · type `path` · default `dft_figures`

Directory scanned for plain .py figure modules, relative to the project directory. Anything found there appears in figures.which alongside the built-ins.

**How to choose.** This is the no-packaging route: drop a file defining NAME, REQUIRES and build(ctx) into ./dft_figures and it is discovered on the next run. A figure you want to share instead goes in a pip-installable package that registers the 'dftfig.figures' entry-point group - both routes land in the same registry. See docs/writing-a-figure.md.

### `figures.labels`
**Display names for the figures** · type `kvlist` · default `{}`

Map a molecule name to the label the figures should show.

**How to choose.** Molecule names come from the SDF file names and become directory names, so they are often long and machine-generated - a PubChem conformer download gives you Conformer3D_COMPOUND_CID_176870. Set Conformer3D_COMPOUND_CID_176870: Erlotinib here and the figures say Erlotinib while the run directories and ORCA files keep their original names, so nothing is recomputed. Leave a molecule out and its own name is used.

### `figures.reference_solvent`
**Solvent shown in the figures** · type `choice` · default `water`

Which solvent's results are used for the figure panels when several were calculated.

**How to choose.** Reference solvent shown in the multi-panel figures (additional solvents are still computed and recorded in descriptors.csv). Must be included in solvation.solvents.

| value | name | what it means | preset |
|---|---|---|---|
| `water` | Water | Default aqueous medium for multi-panel figures. | `recommended` `fast` |
| `gas` | Gas phase | The only medium in which Koopmans descriptors are physically interpretable. |  |
| `methanol` | Methanol |  |  |
| `ethanol` | Ethanol |  |  |
| `octanol` | 1-Octanol |  |  |
| `chloroform` | Chloroform |  |  |
| `dcm` | Dichloromethane |  |  |
| `dmso` | DMSO |  |  |
| `acetonitrile` | Acetonitrile |  |  |
| `acetone` | Acetone |  |  |
| `thf` | THF |  |  |
| `diethyl_ether` | Diethyl ether |  |  |
| `pyridine` | Pyridine |  |  |
| `dioxane` | 1,4-Dioxane |  |  |
| `toluene` | Toluene |  |  |
| `benzene` | Benzene |  |  |
| `cyclohexane` | Cyclohexane |  |  |
| `hexane` | n-Hexane |  |  |

### `figures.dpi`
**Output resolution** — dpi · type `int` · default `300` · range `72–`

Raster resolution of the assembled figures.

**How to choose.** 300 dpi is the floor for most journals; 600 for line art if the publisher asks. Vector formats ignore this for the plot elements but still use it for the embedded 3D renders.

### `figures.formats`
**Output formats** · type `multichoice` · default `['png', 'pdf']`

File formats written for each figure.

**How to choose.** PNG for looking at and for submission systems that demand raster; PDF for vector text and lines that stay sharp at any zoom. TIFF only if a journal insists.

| value | name | what it means | preset |
|---|---|---|---|
| `png` | PNG | Raster, universally accepted. | `recommended` `fast` |
| `pdf` | PDF | Vector plot elements, embedded raster renders. | `recommended` |
| `svg` | SVG | Editable vector - open in Inkscape to tweak labels by hand. |  |
| `tiff` | TIFF | Large files; some journals require it. |  |

### `figures.panel_label_style`
**Panel letter style** · type `choice` · default `upper`

How panel letters are drawn in the assembled figures.

**How to choose.** Match your target journal's house style (e.g., A B C or (A) (B) (C)).

| value | name | what it means | preset |
|---|---|---|---|
| `upper` | A B C | Bare capitals. | `recommended` `fast` |
| `lower` | a b c | Lower case. |  |
| `paren_upper` | (A) (B) (C) | Parenthesized capitals. |  |
| `none` | No letters | For a single-panel figure. |  |

### `figures.ph_range`
**pH range for the speciation curve** · type `str` · default `0,14`

Minimum and maximum pH of the speciation curve, comma separated.

**How to choose.** 0-14 shows the full picture. Narrow to 4,10 if you only care about the physiologically relevant window and want the transitions to fill the axes.

### `figures.physiological_ph`
**Physiological pH marker** · type `float` · default `7.4`

The pH at which the predominant species is annotated in the speciation figureB.

**How to choose.** 7.4 is blood plasma. Use 6.5 for the small-intestine lumen or 1.5 for gastric fluid if you are arguing about oral absorption.

### `figures.mlp_palette`
**Lipophilicity palette** · type `choice` · default `conventional`

Colour ramp for the molecular lipophilicity potential surface in the lipophilicity figure.

**How to choose.** 'conventional' uses blue = polar/hydrophilic to orange = lipophilic, matching medicinal chemistry conventions. 'rwb' reverses polarity to red = polar and blue = lipophilic.

| value | name | what it means | preset |
|---|---|---|---|
| `conventional` | Blue (polar) to orange (lipophilic) | Standard convention in medicinal chemistry (recommended). | `recommended` |
| `rwb` | Red (polar) to blue (lipophilic) | Alternative diverging ramp (red = polar, blue = lipophilic). |  |

### `figures.ir_fwhm`
**IR line width (cm-1)** · type `float` · default `20.0` · range `1.0–200.0`

Full width at half maximum of the Lorentzian drawn for each IR band.

**How to choose.** Only the drawing depends on this; the bands and intensities in ir_peaks.csv do not. 15-30 cm-1 resembles a solution spectrum.

### `figures.ir_scale`
**IR wavenumber scale factor** · type `float` · default `1.0` · range `0.5–1.5`

Multiplies every harmonic wavenumber before drawing and in ir_peaks.csv.

**How to choose.** 1.0 means unscaled. Harmonic wavenumbers overestimate observed fundamentals and the factor depends on the functional and basis set, so take it from a published table for your level of theory and cite it.

### `figures.ir_range`
**IR wavenumber range (cm-1)** · type `str` · default `400,4000`

Lower and upper limit of the plotted IR range, comma separated.

**How to choose.** Bands below 400 cm-1 are soft modes that the harmonic model and the implicit solvent describe poorly.

### `figures.uv_fwhm_ev`
**UV-Vis band width (eV)** · type `float` · default `0.35` · range `0.02–2.0`

Full width at half maximum of the Gaussian drawn for each excitation.

**How to choose.** Only the drawing depends on it. 0.3-0.4 eV resembles a solution spectrum of a rigid chromophore; the stick heights (oscillator strengths) do not change.

### `figures.uv_range_nm`
**UV-Vis wavelength range (nm)** · type `str` · default `190,450`

Lower and upper wavelength of the plotted spectrum, comma separated.

**How to choose.** Below about 190 nm water absorbs and TDDFT with a finite number of roots is incomplete anyway.

### `figures.nmr_fwhm_ppm`
**NMR line width (ppm)** · type `float` · default `0.02` · range `0.002–0.5`

Full width at half maximum of the Lorentzian drawn for each proton environment.

**How to choose.** Only the drawing depends on it. The line area is proportional to the number of protons in the environment.

### `figures.nmr_range_ppm`
**NMR range (ppm)** · type `str` · default `-0.5,10`

Lower and upper limit of the plotted 1H axis, comma separated.

**How to choose.** Plotted with the larger value on the left, as NMR spectra are.

### `figures.nmr_13c_fwhm_ppm`
**13C NMR line width (ppm)** · type `float` · default `0.5` · range `0.05–5.0`

Full width at half maximum of the Lorentzian drawn for each carbon-13 environment.

**How to choose.** Only the drawing depends on it. Carbon shifts span ~220 ppm, so a 0.3-0.8 ppm line width keeps proton-decoupled singlets cleanly visible at publication DPI.

### `figures.nmr_13c_range_ppm`
**13C NMR range (ppm)** · type `str` · default `-5,220`

Lower and upper limit of the plotted 13C axis, comma separated.

**How to choose.** Plotted with the larger value on the left (220 to -5 ppm covers aliphatic through aldehyde/ketone carbonyl carbons).

### `figures.mlp_transparency`
**Lipophilicity surface transparency** · type `float` · default `0.35` · range `0.0–1.0`

Transparency of the lipophilicity figure surfaces: 0 = opaque, 1 = invisible.

**How to choose.** A fully opaque surface hides the molecule, so the reader cannot tell which atom a coloured patch belongs to - the same objection that applies to an unlabelled MEP map. 0.3-0.4 lets the skeleton read through while keeping the colours saturated. Push past 0.5 and the colour washes out; set 0 only if you specifically want the classic solid surface.

### `figures.mlp_show_structure`
**Show the molecule inside the surface** · type `bool` · default `True`

Draws the optimized geometry as thin sticks underneath the translucent lipophilicity surface.

**How to choose.** Keep this on. It is what makes the panel interpretable: a blue patch means nothing until you can see it sits over the chlorine rather than the methoxy. Turn it off only for a purely qualitative shape comparison.

### `figures.mpo_variant`
**CNS MPO implementation** · type `choice` · default `wager2010`

Which published set of desirability functions is used to score CNS drug-likeness.

**How to choose.** wager2010 is the standard six-parameter CNS MPO (clogP, clogD, MW, TPSA, HBD, most-basic pKa; Wager et al., ACS Chem. Neurosci. 2010), each mapped to a 0-1 desirability and summed to a 0-6 score (HBD threshold centered at <= 0.5 per Wager 2010).

| value | name | what it means | preset |
|---|---|---|---|
| `wager2010` | Wager et al. 2010 (6 parameters) | The original and still standard CNS MPO. | `recommended` `fast` |

### `figures.mpo_binary_verdict`
**Show accept/reject verdict** · type `bool` · default `False`

Whether to print a pass/fail label alongside the CNS MPO score.

**How to choose.** Leave OFF. CNS MPO is a continuous desirability score where >= 4.0 serves as an enrichment guideline rather than a rigid binary filter.

### `figures.properties_csv`
**Physicochemical properties file** · type `path` · default `data/properties.csv`

Optional CSV of measured or externally predicted values. Anything in it overrides what the pipeline works out for itself.

**How to choose.** You do not need this file. Give the pipeline SDF structures and it computes MW, TPSA, HBD and Crippen logP from the connection table, predicts pKa from the SMARTS ionization model, and derives logD at pH 7.4 from the two. Supply the CSV when you have measured pKa or logD, or when you want permeability, clearance, plasma protein binding or P-gp on the figures - those need a trained ADMET model (ADMETlab 3.0, Deep-PK, your own) and the pipeline will not invent them. Columns are matched by name; blanks are filled, not overwritten.

### `figures.pka_source`
**Where pKa comes from** · type `choice` · default `predict`

How the acidic and basic pKa values behind the speciation figure and logD are obtained.

**How to choose.** 'predict' needs nothing from you: a curated SMARTS table assigns a class average pKa to every ionizable group it recognises - carboxylic acid, phenol, aliphatic amine, pyridine, imidazole, tetrazole and about thirty more - and reports the groups it found alongside the number. Expect +-1 to 1.5 log units, which settles whether a compound is charged at pH 7.4 but is not a value to quote in a paper. 'csv' uses only what you supply and leaves the rest blank. 'none' switches ionization off entirely, which draws every compound at the formal charge of the structure you gave.

| value | name | what it means | preset |
|---|---|---|---|
| `predict` | Predict from structure | SMARTS class averages; fills any pKa the CSV does not give. | `recommended` `fast` |
| `builtin` | Built-in SMARTS only (never invoke pKasso) | Same SMARTS class averages as 'predict', and keeps molecules.protonation_ph strictly on built-in SMARTS without invoking pKasso/Uni-pKa. |  |
| `pkasso` | Predict with pKasso (Uni-pKa / MolGpKa) | Microstate-based macroscopic pKa from a trained model; optional install. |  |
| `csv` | Only what the properties CSV gives | Nothing is inferred. Panels without a value say so. |  |
| `none` | No ionization model | Every compound is drawn at its formal charge. |  |

### `figures.pka_model`
**pKasso model** · type `choice` · default `unipka`

Which model pKasso uses when figures.pka_source is 'pkasso'.

**How to choose.** 'unipka' scores protonation microstates with Uni-pKa and gave the best agreement with measured pKa on the 12-drug case study. 'molgpka' uses the graph-network MolGpKa weights that ship inside pKasso; it needs no download but was weaker there, and badly off for metformin. 'mixed' combines the two. The Uni-pKa checkpoint pKasso distributes was trained on CC BY-NC 4.0 data, so 'unipka' and 'mixed' are for non-commercial use, and the first call downloads about 570 MB. Well-known drugs are very likely in the training data, so agreement with their measured pKa is a consistency check, not an independent validation. Ignored unless pka_source is 'pkasso'.

| value | name | what it means | preset |
|---|---|---|---|
| `unipka` | Uni-pKa | Microstate free energies from Uni-pKa. | `recommended` |
| `molgpka` | MolGpKa | Weights ship with pKasso; no download. | `fast` |
| `mixed` | MolGpKa + Uni-pKa | Both models combined. |  |

### `figures.pka_max_transitions`
**Ionizations shown per direction** · type `int` · default `0` · range `0–10`

Limit the speciation figure to the first N acidic and the first N basic ionizations; 0 shows all.

**How to choose.** A model that returns sequential macroscopic pKa values gives a second deprotonation or protonation for many compounds, and those later values are the least reliable and usually have no measurement behind them. 1 keeps the ionization nearest the neutral species in each direction - the lowest acidic and the highest basic value - which is the one that decides charge near pH 7. Only the speciation figure changes: properties_resolved.csv, logD and the CNS MPO score still use every value, and the figure says how many were left out.

### `figures.pka_model_dir`  *(advanced)*
**pKasso checkpoint folder** · type `path` · default ``

Where pKasso keeps the Uni-pKa checkpoint; empty uses pKasso's own per-user folder.

**How to choose.** Only used when pka_source is 'pkasso' and the model is 'unipka' or 'mixed'. The checkpoint is about 570 MB and is downloaded from Hugging Face the first time it is needed. Point this at a shared or pre-populated folder (containing fold_1/checkpoint_best.pt) on a machine without internet access, or to keep the file out of your home directory.

### `figures.logd_source`
**Where logD(7.4) comes from** · type `choice` · default `derive`

How the buffer lipophilicity on the mpo_metabolism figure is obtained.

**How to choose.** 'derive' computes logD from Crippen logP and the ionization model: only the neutral microspecies is taken to partition, which is the standard approximation. It is a lower bound for strong bases, where ion pairing adds roughly one unit, and it is a floor rather than a prediction for a permanently charged compound, which has no neutral form at all. 'csv' uses only supplied values. 'none' leaves the axis empty unless the CSV fills it.

| value | name | what it means | preset |
|---|---|---|---|
| `derive` | Derive from clogP and the predicted pKa | Self-contained; labelled on the figure as derived. | `recommended` `fast` |
| `csv` | Only what the properties CSV gives | For measured logD or an external ADMET prediction. |  |
| `none` | No logD | the mpo_metabolism figure panel A falls back to clogP. |  |

### `figures.som_source`
**Site-of-metabolism source** · type `choice` · default `fukui_radical`

Where the per-atom metabolic-lability weights for the mpo_metabolism figure B-E come from.

**How to choose.** 'fukui_radical' uses the condensed radical Fukui index f0 that this pipeline already computes - susceptibility to radical attack is a recognized quantum-chemical proxy for the hydrogen abstraction and aromatic oxidation steps that CYP450 performs, so the panel is fully reproducible from your own DFT with no external service. It is a reactivity proxy, NOT a trained site-of-metabolism model: it knows nothing about how the substrate binds in the enzyme active site, which is often what decides the real site. 'csv' reads measured or predicted probabilities you export from XenoSite or ADMETlab; use that when you have them and say in the caption which source you used. 'both' prefers the CSV and silently falls back to Fukui where a file is missing.

| value | name | what it means | preset |
|---|---|---|---|
| `fukui_radical` | Radical Fukui index f0 (from this pipeline's DFT) | Self-contained and reproducible; a reactivity proxy, blind to binding mode. | `recommended` `fast` |
| `csv` | CSV export from XenoSite / ADMETlab | External trained site-of-metabolism probabilities. |  |
| `both` | CSV where available, Fukui otherwise | Prefer the trained model, fall back to the DFT proxy. |  |

### `figures.som_dir`
**Site-of-metabolism directory** · type `path` · default `data/som`

Directory holding <molecule>.csv files mapping atom index to metabolism probability, used for the mpo_metabolism figure panels B-E.

**How to choose.** Export these from XenoSite or ADMETlab's SOM module. Format: two columns, atom_index (1-based, matching the SMILES atom order) and probability (0-1). If a file is missing, that panel is drawn greyed out with a note rather than silently omitted.

## Execution  (`execution`)
*Where ORCA lives, how much hardware to use, and restart behaviour.*

### `execution.orca_path`
**ORCA executable** · type `path` · default ``

Full path to the ORCA binary. Leave empty to search this machine automatically. The helper tools orca_plot and orca_vpot are located next to it.

**How to choose.** Empty means auto-discovery, which is almost always what you want: dftfig checks $ORCA_PATH, then your PATH, then the usual install locations (~/orca*, /opt/orca*, /usr/local/orca*, /share/apps/orca*), and remembers what it finds in ~/.config/dftfig/paths.yaml so it only has to look once. A candidate is accepted only if orca_plot and orca_vpot sit beside it - on most Linux desktops /usr/bin/orca is the GNOME Orca SCREEN READER, and running that instead produces a failure that makes no sense. Set this explicitly if you have several ORCA versions and want a particular one. It must be the absolute path, never bare 'orca': ORCA needs it for its own parallel startup. Run `dft doctor` to see what was found.

### `execution.nprocs`
**Parallel processes** — cores · type `int` · default `4` · range `1–`

Number of MPI processes ORCA uses per job (the %pal block).

**How to choose.** Leave 2-4 cores free for the operating system and for the figure rendering that runs alongside. Hybrid DFT with RIJCOSX scales reasonably to about 8-16 cores for a 30-atom molecule; beyond that the communication overhead eats the gain. Running two molecules on 6 cores each usually beats one molecule on 12.

### `execution.maxcore_mb`
**Memory per process** — MB · type `int` · default `900` · range `200–`

The %maxcore value - memory ORCA may use PER MPI PROCESS, not in total.

**How to choose.** This is the single most common cause of ORCA crashes, because it is memory PER MPI PROCESS, not per job. Real usage is maxcore_mb x nprocs x max_parallel_jobs - so 3000 MB on 8 cores with 2 concurrent jobs asks for 48 GB, not 3 GB. Set it to roughly 75% of (usable RAM / (nprocs x max_parallel_jobs)); ORCA treats the value as a target rather than a hard cap and will overshoot. `dft validate` checks the product against the RAM this machine actually has and warns if it does not fit.

### `execution.scratch_dir`
**Scratch directory** · type `path` · default `scratch`

Working directory for ORCA's large temporary integral files.

**How to choose.** Put it on the fastest local disk you have, ideally an SSD, and never on a network mount - ORCA's integral files are written and reread constantly and NFS will dominate your runtime. Needs several GB free per concurrent job.

### `execution.resume`
**Skip completed jobs** · type `bool` · default `True`

If a job's output already exists and terminated normally, reuse it instead of recalculating.

**How to choose.** Keep on. It makes the pipeline restartable after an interruption and lets you iterate on the figures without repeating hours of DFT. The check is for ORCA's own 'TERMINATED NORMALLY' marker, so a crashed or truncated job is correctly rerun.

### `execution.max_parallel_jobs`
**Concurrent ORCA jobs** — jobs · type `int` · default `2` · range `1–`

How many ORCA calculations run at the same time, each using nprocs cores.

**How to choose.** Total core usage is max_parallel_jobs x nprocs, which must not exceed your core count. For a set of small molecules, 3 jobs x 4 cores finishes sooner than 1 job x 12 cores because ORCA's parallel efficiency falls off. Watch memory: each job separately claims maxcore_mb x nprocs.

### `execution.timeout_min`  *(advanced)*
**Per-job timeout** — minutes · type `int` · default `480`

Wall-clock limit after which a single ORCA job is killed and marked failed.

**How to choose.** A generous ceiling that catches genuinely stuck jobs - an optimization oscillating between two geometries will otherwise run forever. 480 min is ample for a 30-atom molecule; raise it for anything over 60 atoms.

### `execution.work_dir`
**Output directory** · type `path` · default `runs`

Root directory for all generated inputs, outputs, cubes, figures and logs.

**How to choose.** One subdirectory per molecule per solvent is created underneath. Keep separate work directories for separate projects so the resume logic cannot reuse the wrong output.

### `execution.dry_run`
**Dry run** · type `bool` · default `False`

Generate every input file and script but do not launch ORCA.

**How to choose.** The fastest way to check your settings before committing hours of compute: inspect the generated .inp files, confirm the keyword line is what you intended, then rerun with this off. Highly recommended before any long campaign.
