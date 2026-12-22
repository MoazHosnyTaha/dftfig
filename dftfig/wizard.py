"""Interactive, colour-coded parameter wizard.

Renders the registry in `params.py`: for every parameter it shows what the parameter does,
how to decide, what it costs, and - for categorical parameters - a table of every allowed
value with its own explanation and preset markers.
"""
from __future__ import annotations

import re
from pathlib import Path

from rich import box
from rich.align import Align
from rich.markup import escape
from rich.panel import Panel
from rich.prompt import FloatPrompt, IntPrompt, Prompt
from rich.rule import Rule
from rich.table import Table
from rich.text import Text

from . import config as C
from . import menu as M
from . import params as P
from .theme import PALETTE, console

TAG_MARK = {
    P.TAG_RECOMMENDED: ("suggested", "ok"),
    P.TAG_FAST: ("cheap", "warn"),
}

_KV_SPEC: dict[str, dict] = {
    "molecules.definitions": {
        "noun": "molecule set",
        "plural": False,
        "format": "NAME=SMILES",
        "short_format": "NAME=SMILES",
        "int_value": False,
        "min_int": None,
    },
    "molecules.charges": {
        "noun": "charge overrides",
        "plural": True,
        "format": "NAME=CHARGE (integer, e.g. Acetate=-1)",
        "short_format": "NAME=CHARGE",
        "int_value": True,
        "min_int": None,
    },
    "molecules.multiplicities": {
        "noun": "multiplicity overrides",
        "plural": True,
        "format": "NAME=MULTIPLICITY (integer >= 1, e.g. O2=3)",
        "short_format": "NAME=MULTIPLICITY",
        "int_value": True,
        "min_int": 1,
    },
    "figures.labels": {
        "noun": "display labels",
        "plural": True,
        "format": "NAME=LABEL",
        "short_format": "NAME=LABEL",
        "int_value": False,
        "min_int": None,
    },
}


def _marks(tags) -> tuple:
    """Markers shown beside choices (`suggested`, `cheap`)."""
    return tuple(TAG_MARK[t][0] for t in tags if t in TAG_MARK)


def _tagstr(tags) -> Text:
    t = Text()
    for tag in tags:
        if tag in TAG_MARK:
            label, style = TAG_MARK[tag]
            if len(t):
                t.append(" ")
            t.append(label, style=style)
    return t


def _header() -> None:
    console.print()
    console.print(Panel(
        Align.center(Text.from_markup(
            "[brand]dftfig[/brand]  [muted]|[/muted]  automated DFT + figure pipeline for ORCA\n"
            "[muted]geometries -> frontier orbitals -> MEP -> spectra -> lipophilicity -> MPO[/muted]"
        )),
        box=box.ROUNDED, border_style=PALETTE["border"], padding=(1, 4),
    ))


# --------------------------------------------------------------------------- the steps
# The interview walks the pipeline in the order it actually executes, so the questions
# arrive in the order the calculation will use the answers.
STEP_PURPOSE = {
    "Molecules":
        "Reads your structure files (SDF, MOL, MOL2, PDB, XYZ, SMILES, CSV) and decides "
        "what each compound IS: its name, charge, spin state, and whether 3D coordinates "
        "from the file should be used as the starting geometry.",
    "Conformer search":
        "Only used when a structure has no usable 3D coordinates. RDKit generates "
        "candidate conformers, force-field minimizes them, and the lowest one is handed "
        "to ORCA as the starting point. It does not decide the final geometry - DFT does.",
    "Level of theory (geometry optimization)":
        "The slowest step and the one every later number inherits. ORCA relaxes each "
        "structure to a stationary point and then runs frequencies to prove it is a "
        "minimum. The functional and basis chosen here set the geometry, the "
        "thermochemistry, and the starting point for everything downstream.",
    "Implicit solvation":
        "The continuum model wrapped around the molecule. It shifts geometries slightly "
        "and energies a lot, and it is the single thing reviewers most often find "
        "mis-named in a methods section.",
    "Property single point":
        "A second, larger-basis calculation on the geometry that was just optimized. "
        "Orbital energies, the population analysis, steric descriptors and the "
        "ionization/electron-affinity numbers come from here, not from the optimization.",
    "Fukui functions":
        "Two extra single points, at charge +1 and -1, on the same geometry. The "
        "difference in atomic populations gives the condensed Fukui indices - where the "
        "molecule is attacked by an electrophile, a nucleophile or a radical.",
    "UV-Vis spectra (TDDFT)":
        "Optional TDDFT vertical excited-state single point at the optimized geometry. "
        "Computes singlet excitation wavelengths and oscillator strengths for UV-Vis "
        "spectra and uvvis_summary.csv.",
    "NMR chemical shifts (GIAO)":
        "Optional GIAO nuclear magnetic shielding calculation referenced against a "
        "computed standard (TMS by default). Supports Boltzmann averaging across the "
        "conformer ensemble when enabled.",
    "Conformer ensemble":
        "Optional GOAT (GFN2-xTB) conformer search followed by DFT re-optimization, "
        "post-DFT duplicate merging, and Boltzmann weighting at theory.temperature.",
    "Bioactive pose strain":
        "Optional conformational strain evaluation (Delta E_strain and heavy-atom RMSD) "
        "for user-supplied 3D docked or crystal poses against the unconstrained solution minimum.",
    "Volumetric data (cube files)":
        "The grids the 3D pictures and quantitative ESP surface descriptors are computed from: "
        "HOMO and LUMO, the total density, and the electrostatic potential mapped onto it.",
    "MD & docking charge export":
        "Zero-cost export of exact, integer-conserved DFT partial charges from completed property "
        "single points into Tripos .mol2, .pqr, and charge-tagged .sdf files for MD and docking.",
    "3D rendering":
        "How those grids are turned into images - isovalues, colours, transparency, "
        "camera orientation, and PyMOL backend options.",
    "Figure assembly":
        "Which figures are built, DPI and formats, pKa/logD/SoM sources, and spectral "
        "and panel layout settings.",
    "Execution":
        "Cores, memory, scratch and output directories, timeouts, dry-run mode, and "
        "whether a part-finished batch resumes or restarts.",
}


def _nmr_nuclei(raw) -> list[str]:
    from . import nmr
    return nmr.parse_nuclei(raw)


# A parameter that cannot take effect given the other answers is not asked about.
def _relevant(key: str, cfg: dict) -> bool:
    def g(k):
        return C.get(cfg, k)
    which = set(g("figures.which") or [])
    rules = {
        "molecules.charge":            lambda: g("molecules.charge_mode") != "auto",
        "molecules.multiplicity":      lambda: g("molecules.multiplicity_mode") != "auto",
        "molecules.xyz_dir":           lambda: g("molecules.structure_source") == "xyz",
        "molecules.sdf_dir":           lambda: g("molecules.structure_source") in ("sdf", "auto"),
        "molecules.sdf_pattern":       lambda: g("molecules.structure_source") == "sdf",
        "molecules.use_sdf_geometry":  lambda: g("molecules.structure_source") in ("sdf", "auto"),
        "theory.imaginary_cutoff":     lambda: bool(g("theory.run_freq")),
        "theory.saddle_max_attempts":  lambda: bool(g("theory.run_freq")),
        "theory.saddle_step_angstrom": lambda: bool(g("theory.run_freq"))
                                               and g("theory.saddle_max_attempts") > 0,
        "theory.saddle_small_mode_cm": lambda: bool(g("theory.run_freq"))
                                               and g("theory.saddle_max_attempts") > 0,
        "theory.aux_basis":            lambda: g("theory.ri_approx") != "none",
        "theory.quasi_rrho":           lambda: bool(g("theory.run_freq")),
        "uvvis.triplets":              lambda: bool(g("uvvis.enabled")),
        "uvvis.solvent_eq":            lambda: bool(g("uvvis.enabled"))
                                               and g("solvation.model") != "none",
        "solvation.solvents":          lambda: g("solvation.model") != "none",
        "property.functional_sp":      lambda: bool(g("property.enabled")),
        "property.basis_sp":           lambda: bool(g("property.enabled")),
        "property.population":         lambda: bool(g("property.enabled")),
        "property.koopmans_mode":      lambda: bool(g("property.enabled")),
        "property.sterics":            lambda: bool(g("property.enabled")),
        "fukui.geometry":              lambda: bool(g("fukui.enabled")),
        "fukui.smear_scheme":          lambda: bool(g("fukui.enabled")),
        "uvvis.nroots":                lambda: bool(g("uvvis.enabled")),
        "uvvis.tda":                   lambda: bool(g("uvvis.enabled")),
        "nmr.nuclei":                  lambda: bool(g("nmr.enabled")),
        "nmr.functional":              lambda: bool(g("nmr.enabled")),
        "nmr.basis":                   lambda: bool(g("nmr.enabled")),
        "nmr.reference_smiles":        lambda: bool(g("nmr.enabled")),
        "nmr.use_ensemble":            lambda: bool(g("nmr.enabled")),
        "nmr.explicit_solvent":        lambda: bool(g("nmr.enabled")),
        "nmr.solvator_random":         lambda: bool(g("nmr.enabled"))
                                               and g("nmr.explicit_solvent") > 0,
        "nmr.cluster_xtb_preopt":      lambda: bool(g("nmr.enabled"))
                                               and g("nmr.explicit_solvent") > 0,
        "nmr.cluster_opt_maxiter":     lambda: bool(g("nmr.enabled"))
                                               and g("nmr.explicit_solvent") > 0,
        "nmr.cluster_max_restarts":    lambda: bool(g("nmr.enabled"))
                                               and g("nmr.explicit_solvent") > 0,
        "ensemble.max_dft":            lambda: bool(g("ensemble.enabled")),
        "ensemble.window_kcal":        lambda: bool(g("ensemble.enabled")),
        "ensemble.xtb_implicit_solvent": lambda: bool(g("ensemble.enabled")),
        "ensemble.goat_nprocs":        lambda: bool(g("ensemble.enabled")),
        "ensemble.duplicate_rmsd":     lambda: bool(g("ensemble.enabled")),
        "ensemble.duplicate_dg":       lambda: bool(g("ensemble.enabled")),
        "ensemble.energy_unit":        lambda: bool(g("ensemble.enabled")),
        "strain.relax_hydrogens":      lambda: bool(g("strain.enabled")),
        "cubes.grid_points":           lambda: bool(g("cubes.enabled")),
        "cubes.orbitals":              lambda: bool(g("cubes.enabled")),
        "cubes.esp":                   lambda: bool(g("cubes.enabled")),
        "cubes.esp_nprocs":            lambda: bool(g("cubes.enabled")) and bool(g("cubes.esp")),
        "cubes.esp_analysis_isovalue": lambda: bool(g("cubes.enabled")) and bool(g("cubes.esp")),
        "cubes.keep_cubes":            lambda: bool(g("cubes.enabled")),
        "export.charge_scheme":        lambda: bool(g("export.charges")),
        "export.symmetry_average":     lambda: bool(g("export.charges")),
        "export.formats":              lambda: bool(g("export.charges")),
        "render.pymol_path":           lambda: g("render.engine") == "pymol",
        "render.esp_range":            lambda: g("render.engine") != "none"
                                               and g("render.esp_scale") == "fixed",
        "figures.pka_model":           lambda: g("figures.pka_source") == "pkasso",
        "figures.pka_model_dir":       lambda: g("figures.pka_source") == "pkasso"
                                               and g("figures.pka_model") in ("unipka", "mixed"),
        "figures.som_dir":             lambda: g("figures.som_source") in ("csv", "both"),
        "figures.ir_fwhm":             lambda: "ir_spectrum" in which,
        "figures.ir_scale":            lambda: "ir_spectrum" in which,
        "figures.ir_range":            lambda: "ir_spectrum" in which,
        "figures.uv_fwhm_ev":          lambda: "uv_spectrum" in which,
        "figures.uv_range_nm":         lambda: "uv_spectrum" in which,
        "figures.nmr_fwhm_ppm":        lambda: "nmr_spectrum" in which,
        "figures.nmr_range_ppm":       lambda: "nmr_spectrum" in which,
        "figures.nmr_13c_fwhm_ppm":    lambda: "nmr_spectrum" in which
                                               and "C" in _nmr_nuclei(g("nmr.nuclei")),
        "figures.nmr_13c_range_ppm":   lambda: "nmr_spectrum" in which
                                               and "C" in _nmr_nuclei(g("nmr.nuclei")),
        "figures.mlp_palette":         lambda: "lipophilicity" in which,
        "figures.mlp_transparency":    lambda: "lipophilicity" in which,
        "figures.mlp_show_structure":  lambda: "lipophilicity" in which,
        "figures.ph_range":            lambda: "speciation" in which,
        "figures.physiological_ph":    lambda: "speciation" in which,
        "figures.pka_max_transitions": lambda: "speciation" in which,
        "figures.mpo_variant":         lambda: "mpo_metabolism" in which,
        "figures.mpo_binary_verdict":  lambda: "mpo_metabolism" in which,
        "figures.logd_source":         lambda: "mpo_metabolism" in which,
        "figures.som_source":          lambda: "mpo_metabolism" in which,
    }
    if key.startswith("render.") and key != "render.engine" and g("render.engine") == "none":
        return False
    try:
        return rules.get(key, lambda: True)()
    except Exception:                               # noqa: BLE001 - never block a question
        return True


def _step_map(titles: list[str], here: int) -> None:
    """Where this step sits in the pipeline, so the walk never feels open-ended."""
    t = Text()
    for i, name in enumerate(titles):
        if i == here:
            mark, style = "▸ ", PALETTE["stage"]
        elif i < here:
            mark, style = "✓ ", PALETTE["ok"]
        else:
            mark, style = "· ", PALETTE["muted"]
        t.append(f"  {mark}{i + 1:>2}. {name}\n", style=style)
    console.print(Panel(t, title="[brand]the run, step by step[/brand]",
                        box=box.ROUNDED, border_style=PALETTE["border"], expand=False))


def _choices(p: P.Param) -> list:
    """The choices to display for one parameter, including anything discovered.

    The registry entry for `figures.which` is static, but the figure set is not: a plugin
    dropped in ./dft_figures or installed from a package has to appear here, or a user has
    no way to learn its name except by reading their own source.
    """
    if p.key != "figures.which":
        return p.choices
    try:
        from . import figureapi
        found = figureapi.available()
    except Exception:
        return p.choices
    known = {c.value for c in p.choices}
    extra = [P.Choice(name, spec.title,
                      f"plugin, from {spec.origin}"
                      + (f"; needs {', '.join(spec.requires)}" if spec.requires else ""))
             for name, spec in sorted(found.items()) if name not in known]
    return list(p.choices) + extra


def _recommendation(p: P.Param) -> str:
    """Short, clear recommendation string for every parameter kind."""
    if p.choices:
        rec = [
            (c.label if str(c.value) == "" else str(c.value))
            for c in _choices(p) if P.TAG_RECOMMENDED in c.tags
        ]
        if rec:
            return ", ".join(rec)
    val = p.default
    if val is None:
        base = "(off / disabled)"
    elif isinstance(val, bool):
        base = "true (on)" if val else "false (off)"
    elif isinstance(val, list):
        base = ", ".join(str(x) for x in val) if val else "(none)"
    elif isinstance(val, dict):
        base = "(per-molecule)" if not val else str(val)
    elif val == "":
        base = "(auto / empty)"
    else:
        base = f"{val} {p.unit}".strip() if p.unit else str(val)
    bounds = []
    if p.minimum is not None:
        bounds.append(f"min {p.minimum}")
    if p.maximum is not None:
        bounds.append(f"max {p.maximum}")
    return f"{base} ({', '.join(bounds)})" if bounds else base


def _format_val(val) -> str:
    if val is None:
        return "(off / disabled)"
    if isinstance(val, bool):
        return "on" if val else "off"
    if isinstance(val, list):
        return ", ".join(str(x) for x in val) if val else "(none)"
    if isinstance(val, dict):
        return f"{len(val)} entries" if val else "(empty)"
    if val == "":
        return "(auto / empty)"
    return str(val)


def _param_panel(p: P.Param, current) -> None:
    body = Text()
    body.append(p.help.strip() + "\n", style="default")
    body.append("\n")
    body.append("Recommended: ", style=PALETTE["suggested"])
    body.append(_recommendation(p) + "\n", style=PALETTE["suggested"])
    if p.guidance:
        body.append("How to choose: ", style="bold")
        body.append(p.guidance.strip() + "\n", style="default")
    if p.cost:
        body.append("Cost: ", style=PALETTE["warn"])
        body.append(p.cost.strip() + "\n", style=PALETTE["muted"])
    body.append("Current: ", style=PALETTE["muted"])
    body.append(_format_val(current) + "\n", style=PALETTE["value"])

    title = f"[value]{escape(p.label)}[/value] [muted]({escape(p.key)}"
    title += f", {escape(p.unit)}" if p.unit else ""
    if p.advanced:
        title += ", advanced"
    title += ")[/muted]"
    console.print(Panel(body, title=title, title_align="left",
                        box=box.ROUNDED, border_style=PALETTE["border"], padding=(0, 2)))

    choices = _choices(p)
    if choices:
        t = Table(show_header=True, header_style=PALETTE["brand"], box=None, padding=(0, 2))
        t.add_column("value", style=PALETTE["value"], no_wrap=True)
        t.add_column("name")
        t.add_column("what it means")
        t.add_column("note")
        for c in choices:
            marker = "*" if (c.value == current or
                             (isinstance(current, list) and c.value in current)) else " "
            t.add_row(f"{marker} {escape(str(c.value))}", escape(c.label),
                      escape(c.detail or ""), _tagstr(c.tags))
        console.print(t)
        console.print("  [muted]* = current value[/muted]")


def _ask(p: P.Param, current):
    _param_panel(p, current)
    if p.kind == "bool":
        return M.confirm(p.label, default=bool(current))
    if p.kind == "choice":
        opts = [M.Option(c.value, f"{c.value}   -   {c.label}", c.detail, _marks(c.tags))
                for c in _choices(p)]
        default = next((i for i, c in enumerate(_choices(p)) if c.value == current), 0)
        picked = M.select(p.label, opts, default=default, allow_quit=False)
        return current if picked is None else picked
    if p.kind == "multichoice":
        opts = [M.Option(c.value, f"{c.value}   -   {c.label}", c.detail, _marks(c.tags))
                for c in _choices(p)]
        while True:
            picked = M.select_many(p.label, opts, subtitle="space toggles, enter accepts",
                                   preselected=list(current))
            if picked:
                return picked
            console.print("  [bad]pick at least one[/bad]")
    if p.kind == "int":
        while True:
            v = IntPrompt.ask(f"  [brand]{p.label}[/brand]", default=int(current), console=console)
            if p.minimum is not None and v < p.minimum:
                console.print(f"  [bad]minimum is {p.minimum}[/bad]"); continue
            if p.maximum is not None and v > p.maximum:
                console.print(f"  [bad]maximum is {p.maximum}[/bad]"); continue
            return v
    if p.kind == "float":
        if p.nullable:
            default_txt = "" if current is None else str(current)
            while True:
                raw = Prompt.ask(
                    f"  [brand]{p.label}[/brand] [muted](number, or 'off' to disable)[/muted]",
                    default=default_txt, console=console,
                ).strip()
                if raw == "" or raw.lower() in ("off", "none", "null"):
                    return None
                try:
                    v = float(raw)
                except ValueError:
                    console.print(f"  [bad]expected a number or 'off', got {raw!r}[/bad]")
                    continue
                if p.minimum is not None and v < p.minimum:
                    console.print(f"  [bad]minimum is {p.minimum}[/bad]"); continue
                if p.maximum is not None and v > p.maximum:
                    console.print(f"  [bad]maximum is {p.maximum}[/bad]"); continue
                return v
        while True:
            v = FloatPrompt.ask(f"  [brand]{p.label}[/brand]", default=float(current), console=console)
            if p.minimum is not None and v < p.minimum:
                console.print(f"  [bad]minimum is {p.minimum}[/bad]"); continue
            if p.maximum is not None and v > p.maximum:
                console.print(f"  [bad]maximum is {p.maximum}[/bad]"); continue
            return v
    if p.kind == "kvlist":
        spec = _KV_SPEC.get(p.key, {
            "noun": "entries", "plural": True, "format": "KEY=VALUE",
            "short_format": "KEY=VALUE", "int_value": False, "min_int": None,
        })
        console.print("  [muted]current entries:[/muted]")
        if current:
            for k, v in current.items():
                # escape(): a SMILES like [nH] or [NH+] is valid rich markup and would
                # otherwise be silently swallowed from the display.
                console.print(f"    [value]{escape(str(k))}[/value] = {escape(str(v))}")
        else:
            console.print("    [muted](empty)[/muted]")
        det = "these" if spec["plural"] else "this"
        if not M.confirm(f"replace {det} {spec['noun']}?", default=False):
            return current
        out = {}
        console.print(f"  [muted]enter {spec['format']} one per line; blank line to finish[/muted]")
        while True:
            raw = Prompt.ask("    entry", default="", console=console)
            if not raw.strip():
                break
            if "=" not in raw:
                console.print(f"    [bad]expected {spec['short_format']}[/bad]"); continue
            name, val_s = raw.split("=", 1)
            name, val_s = name.strip(), val_s.strip()
            if not name:
                console.print("    [bad]name before '=' cannot be empty[/bad]"); continue
            if spec["int_value"]:
                try:
                    val = int(val_s)
                except ValueError:
                    console.print(f"    [bad]expected an integer after '=', got {escape(val_s)}[/bad]")
                    continue
                if spec["min_int"] is not None and val < spec["min_int"]:
                    console.print(f"    [bad]minimum value is {spec['min_int']}[/bad]")
                    continue
                out[name] = val
            else:
                out[name] = val_s
        return out or current
    # str / path
    if p.kind == "str" and _choices(p):
        opts = [
            M.Option(c.value, f"{'(auto)' if c.value == '' else c.value}   -   {c.label}",
                     c.detail, _marks(c.tags))
            for c in _choices(p)
        ]
        opts.append(M.Option("__custom__", "Custom value...",
                             "Enter any ORCA keyword manually."))
        default = next((i for i, c in enumerate(_choices(p)) if c.value == current), 0)
        picked = M.select(p.label, opts, default=default, allow_quit=False)
        if picked is None:
            return str(current)
        if picked == "__custom__":
            return Prompt.ask(f"  [brand]{p.label}[/brand]", default=str(current), console=console)
        return picked
    return Prompt.ask(f"  [brand]{p.label}[/brand]", default=str(current), console=console)


def _summary(cfg: dict) -> None:
    est = C.estimate(cfg)
    t = Table(show_header=False, box=None, padding=(0, 2))
    t.add_column(style=PALETTE["muted"]); t.add_column(style=PALETTE["value"])
    t.add_row("molecules", str(est["molecules"]))
    t.add_row("media", str(est["solvents"]))
    if est.get("xtb_preopt_jobs"):
        t.add_row("xTB pre-opt jobs", str(est["xtb_preopt_jobs"]))
    t.add_row("OPT+FREQ jobs", str(est["opt_freq_jobs"]))
    t.add_row("property single points", str(est["property_jobs"]))
    fuk_lbl = "Fukui ion jobs" if cfg["fukui"].get("geometry") == "relaxed" else "Fukui single points"
    t.add_row(fuk_lbl, str(est["fukui_jobs"]))
    if est.get("uvvis_jobs"):
        t.add_row("UV-Vis TDDFT jobs", str(est["uvvis_jobs"]))
    if est.get("nmr_jobs"):
        t.add_row("GIAO NMR jobs (incl. ref)", str(est["nmr_jobs"]))
    if est.get("nmr_microsolv_jobs"):
        t.add_row("NMR microsolvation jobs", str(est["nmr_microsolv_jobs"]))
    if est.get("ensemble_jobs_max"):
        t.add_row("ensemble jobs (max)", str(est["ensemble_jobs_max"]))
    if est.get("strain_jobs"):
        t.add_row("pose strain jobs", str(est["strain_jobs"]))
    t.add_row("total ORCA jobs", f"[brand]{est['total_orca_jobs']}[/brand]")
    t.add_row("cube files", str(est["cube_files"]))
    t.add_row("cube disk", f"{est['cube_disk_mb']} MB")
    t.add_row("peak RAM request", f"{est['peak_ram_gb']} GB "
                                  f"({cfg['execution']['maxcore_mb']} MB x "
                                  f"{cfg['execution']['nprocs']} cores x "
                                  f"{cfg['execution']['max_parallel_jobs']} jobs)")
    console.print(Panel(t, title="[brand]what this will run[/brand]",
                        box=box.ROUNDED, border_style=PALETTE["border"], expand=False))

    kw = _keyword_preview(cfg)
    console.print(Panel(Text(kw, style=PALETTE["value"]),
                        title="[brand]ORCA keyword line (optimization step)[/brand]",
                        box=box.ROUNDED, border_style=PALETTE["border"], expand=False))

    mc = C.machine()
    console.print(f"  [muted]this machine:[/muted] [value]{mc['cores']} cores"
                  + (f", {mc['ram_gb']:.1f} GB RAM" if mc["ram_gb"] else "") + "[/value]")
    notes = C.advisories(cfg)
    for n in notes:
        console.print(f"  [warn]![/warn] {n}")
    if not notes:
        console.print("  [ok]these settings fit this machine[/ok]")


def _keyword_preview(cfg: dict) -> str:
    from .orca_io import keyword_line
    return keyword_line(cfg, stage="opt", solvent=cfg["figures"]["reference_solvent"])


def _sections_in(message: str) -> list[str]:
    """Which config sections an error message refers to, in order of appearance."""
    found: list[str] = []
    for m in re.finditer(r"\b([a-z_]+)\.([a-z_0-9]+)\b", message):
        key = f"{m.group(1)}.{m.group(2)}"
        if key in P.ALL_PARAMS and key not in found:
            found.append(key)
    return found


def _settle(cfg: dict) -> None:
    """Auto-repair what can be repaired, then re-ask only the parameters still at fault.

    The point is that nothing already answered is thrown away: a single bad combination
    should cost one prompt, not the whole wizard.
    """
    fixed = C.repair(cfg)
    if fixed:
        console.print(Panel("\n".join(fixed),
                            title="[ok]adjusted automatically[/ok]",
                            box=box.ROUNDED, border_style=PALETTE["ok"], expand=False))

    for _ in range(6):
        try:
            C.validate(cfg)
            console.print("  [ok]configuration is valid[/ok]")
            return
        except C.ConfigError as e:
            msg = str(e)
            console.print(Panel(msg, title="[bad]still needs a decision[/bad]",
                                box=box.ROUNDED, border_style=PALETTE["bad"], expand=False))

            # A missing folder the config itself names is worth offering to create.
            missing = re.search(r"(molecules\.sdf_dir|molecules\.xyz_dir) = (\S+) does not exist",
                                msg)
            if missing and M.confirm(f"create {missing.group(2)} now?", default=True):
                Path(missing.group(2)).expanduser().mkdir(parents=True, exist_ok=True)
                console.print(f"  [ok]created {missing.group(2)}[/ok] "
                              f"[muted]- put one .sdf per compound in it[/muted]")
                continue

            keys = _sections_in(msg)
            if not keys:
                break
            console.print(f"  [muted]re-asking only: {', '.join(keys)}[/muted]")
            for key in keys:
                p = P.ALL_PARAMS[key]
                section, name = key.split(".", 1)
                console.print()
                cfg[section][name] = _ask(p, cfg[section][name])
            C.repair(cfg)

    console.print("  [warn]saving anyway - run `dft validate` once you have fixed "
                  "the remaining items[/warn]")


def _group_overview(g: P.Group, cfg: dict, skip: tuple, include_advanced: bool = True) -> list[P.Param]:
    """Print a compact summary table of parameters in `g` with current & recommended values."""
    params = [p for p in g.params
              if p.key not in skip and (include_advanced or not p.advanced)]
    if not params:
        return []
    t = Table(show_header=True, header_style=PALETTE["brand"], box=None, padding=(0, 1))
    t.add_column("key", style=PALETTE["muted"], no_wrap=True)
    t.add_column("setting")
    t.add_column("current", style=PALETTE["value"], overflow="fold")
    t.add_column("recommended", style=PALETTE["suggested"], overflow="fold")
    t.add_column("level", style=PALETTE["muted"], no_wrap=True)
    for p in params:
        rel = _relevant(p.key, cfg)
        cur = _format_val(C.get(cfg, p.key)) if rel else "(inactive)"
        lvl = "adv" if p.advanced else "key"
        if not rel:
            lvl = f"{lvl} (off)"
        short_key = p.key.split(".", 1)[-1]
        t.add_row(escape(short_key), escape(p.label), escape(cur),
                  escape(_recommendation(p)), lvl)
    console.print(t)
    return params


def _walk_params(g: P.Group, gi: int, cfg: dict, skip: tuple, include_advanced: bool) -> None:
    """Prompt through every relevant parameter in `g`."""
    candidates = [p for p in g.params
                  if p.key not in skip and (include_advanced or not p.advanced)]
    if not candidates:
        return
    console.print(f"  [muted]Walking {g.title} settings. "
                  f"The value already in use is pre-selected - press Enter to keep it.[/muted]")
    total = len(candidates)
    for pi, p in enumerate(candidates):
        if not _relevant(p.key, cfg):
            continue
        console.print()
        console.print(f"  [stage]step {gi + 1}.{pi + 1}[/stage]  "
                      f"[muted]({pi + 1} of {total} in {g.title})[/muted]")
        section, name = p.key.split(".", 1)
        cfg[section][name] = _ask(p, cfg[section][name])


def _pick_and_edit_param(g: P.Group, cfg: dict, skip: tuple) -> None:
    """Let the user choose any individual parameter in `g` (standard or advanced) to edit."""
    while True:
        editable = [p for p in g.params if p.key not in skip and _relevant(p.key, cfg)]
        if not editable:
            return
        opts = [M.Option(p.key,
                         f"{p.label}  [cur: {_format_val(C.get(cfg, p.key))}]",
                         f"{p.key} | Recommended: {_recommendation(p)}"
                         + (" | advanced" if p.advanced else ""))
                for p in editable]
        opts.append(M.Option("__done__", "Done with this step",
                             f"finish {g.title} and move on", ("suggested",)))
        picked = M.select(f"{g.title}: pick any parameter to edit", opts,
                          default=len(opts) - 1, allow_quit=False)
        if not picked or picked == "__done__":
            return
        p = P.ALL_PARAMS[picked]
        section, name = p.key.split(".", 1)
        console.print()
        cfg[section][name] = _ask(p, cfg[section][name])


def _configure_group(g: P.Group, gi: int, total_steps: int, cfg: dict, skip: tuple) -> None:
    """Present one process step with overview, enable toggle (if optional), and full edit modes."""
    visible = [p for p in g.params if p.key not in skip]
    if not visible:
        return

    console.print()
    console.print(Rule(f"[brand]step {gi + 1} of {total_steps}  -  {g.title}[/brand]",
                       style=PALETTE["brand"]))
    purpose = STEP_PURPOSE.get(g.title, g.blurb)
    console.print(Panel(Text(purpose, style="default"),
                        box=box.ROUNDED, border_style=PALETTE["border"], padding=(0, 2)))
    _group_overview(g, cfg, skip, include_advanced=True)

    enable_key = f"{g.name}.enabled"
    has_enable = (enable_key in P.ALL_PARAMS and enable_key not in skip)
    if has_enable and not bool(C.get(cfg, enable_key)):
        en_p = P.ALL_PARAMS[enable_key]
        console.print(f"  [muted]Status:[/muted] [warn]disabled[/warn]  "
                      f"[muted](Recommended: {_recommendation(en_p)})[/muted]")
        choice = M.select(
            f"{g.title} is currently disabled",
            [M.Option("skip", "Keep disabled (skip this process)",
                      en_p.cost or "no extra calculations run", ("suggested",)),
             M.Option("key", "Enable and configure key settings",
                      "turns this process on and walks its main parameters"),
             M.Option("all", "Enable and configure ALL settings (including advanced)",
                      "turns this process on and walks every parameter including tolerances/paths")],
            default=0, allow_quit=False,
        )
        if choice == "skip":
            return
        cfg[g.name]["enabled"] = True
        sub_skip = skip + (enable_key,)
        _walk_params(g, gi, cfg, sub_skip, include_advanced=(choice == "all"))
        return

    rel_key = [p for p in visible if not p.advanced and _relevant(p.key, cfg)]
    rel_all = [p for p in visible if _relevant(p.key, cfg)]
    has_adv = len(rel_all) > len(rel_key)
    opts = [
        M.Option("keep", "Keep current settings",
                 "leave every parameter in this process as shown above", ("suggested",)),
        M.Option("key", f"Configure key settings ({len(rel_key)})",
                 "walk each main parameter with full explanation and recommendation"),
    ]
    if has_adv:
        opts.append(M.Option("all", f"Configure ALL settings including advanced ({len(rel_all)})",
                             "walk every parameter in this process, including advanced options"))
    opts.append(M.Option("pick", "Pick a specific parameter to edit",
                         "jump straight to any parameter (standard or advanced)"))

    choice = M.select(f"{g.title}", opts, default=0, allow_quit=False)
    if choice == "keep":
        return
    if choice == "key":
        _walk_params(g, gi, cfg, skip, include_advanced=False)
    elif choice == "all":
        _walk_params(g, gi, cfg, skip, include_advanced=True)
    elif choice == "pick":
        _pick_and_edit_param(g, cfg, skip)


def interview(cfg: dict, skip: tuple = ()) -> dict:
    """Walk every process step by step, giving control over every parameter (standard & advanced).

    Every group displays its purpose, current vs recommended values for every parameter,
    and lets the user keep defaults, configure key settings, configure ALL settings
    (including advanced), or jump directly to any single parameter. After the final step,
    the summary lets the user jump back to any process before finishing.
    """
    titles = [g.title for g in P.GROUPS]
    _step_map(titles, 0)

    for gi, g in enumerate(P.GROUPS):
        _configure_group(g, gi, len(titles), cfg, skip)

    # Review loop: show live job/cost/keyword summary and allow jumping back to any process.
    while True:
        console.print()
        _summary(cfg)
        nav = M.select(
            "Review configuration",
            [M.Option("done", "Done - continue with these settings",
                      "proceed with validation and saving", ("suggested",)),
             M.Option("jump", "Jump to a process to adjust settings",
                      "revisit any calculation, spectroscopy, rendering, or execution step")],
            default=0, allow_quit=False,
        )
        if nav != "jump":
            break
        proc_opts = [M.Option(str(i), f"{g.title}", g.blurb)
                     for i, g in enumerate(P.GROUPS)
                     if any(p.key not in skip for p in g.params)]
        proc_opts.append(M.Option("back", "Back to review", ""))
        pick = M.select("Which process would you like to configure?", proc_opts,
                        default=len(proc_opts) - 1, allow_quit=False)
        if pick and pick != "back":
            idx = int(pick)
            _configure_group(P.GROUPS[idx], idx, len(titles), cfg, skip)

    return cfg


def run_wizard(out_path: str = "config.yaml", start: str | None = None,
               base: dict | None = None) -> dict:
    """Walk the whole registry interactively and write a config file.

    `base` starts the walk from a config that is already in hand - `dft run` passes the
    one it has just assembled, so the review step edits that rather than resetting to a
    preset the user did not pick.
    """
    _header()
    if base is not None:
        cfg = base
    else:
        # Editing settings means editing the settings that are there, not resetting to
        # the registry defaults and making the user re-enter everything they chose.
        try:
            cfg = C.load(out_path)
            console.print(f"  [ok]editing:[/ok] [value]{Path(out_path).resolve()}[/value]")
        except Exception:                           # noqa: BLE001 - absent or unreadable
            cfg = P.defaults()
            console.print("  [muted]no usable config here - starting from the "
                          "defaults[/muted]")
    interview(cfg, skip=())
    console.print()
    _settle(cfg)

    _summary(cfg)
    C.save(cfg, out_path)
    console.print(f"\n  [ok]written:[/ok] [value]{Path(out_path).resolve()}[/value]")
    console.print("  [muted]run it with:[/muted] [value]python -m dftfig all -c "
                  f"{out_path}[/value]")
    console.print("  [muted]or one stage at a time:[/muted] "
                  "[value]build | opt | sp | fukui | uvvis | cubes | descriptors | ensemble | strain | nmr | figures[/value]\n")
    return cfg


def show_params(key: str | None = None, advanced: bool = True) -> None:
    """Print the parameter reference without prompting for anything."""
    _header()
    if key:
        p = P.ALL_PARAMS.get(key)
        if not p:
            console.print(f"  [bad]no such parameter:[/bad] {escape(key)}")
            matches = [k for k in P.ALL_PARAMS if key in k]
            if matches:
                console.print("  [muted]did you mean:[/muted] " + ", ".join(matches))
            return
        _param_panel(p, p.default)
        console.print(f"  [muted]default:[/muted] [value]{escape(_format_val(p.default))}[/value]")
        return
    for g in P.GROUPS:
        console.print()
        console.print(Rule(f"[brand]{g.title}[/brand]", style=PALETTE["brand"]))
        console.print(f"  [muted]{escape(g.blurb)}[/muted]\n")
        for p in g.params:
            if p.advanced and not advanced:
                continue
            _param_panel(p, p.default)
            console.print(f"  [muted]default:[/muted] [value]{escape(_format_val(p.default))}[/value]\n")
