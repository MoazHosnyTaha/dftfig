"""Command-line entry point.

    python -m dftfig wizard                 interactive configuration
    python -m dftfig params [--key K]       parameter reference
    python -m dftfig all -c config.yaml     run everything
    python -m dftfig <stage> -c config.yaml run one stage

    python -m dftfig verify -c config.yaml   re-check runs/manifest.json against disk

Stages, in order: build, opt, sp, fukui, uvvis, cubes, descriptors, ensemble, strain, nmr, figures.
(`uvvis`, `ensemble`, `strain` and `nmr` do nothing unless their `enabled` setting is true.)
"""
from __future__ import annotations

import argparse
import signal
import sys
import threading
import time
from pathlib import Path

from . import config as C
from . import cubes as cubemod
from . import descriptors as descmod
from . import geom, orca_io, properties, runner
from .theme import bad, banner, console, note, ok, step, warn

STAGES = ["build", "opt", "sp", "fukui", "uvvis", "cubes", "descriptors", "ensemble", "strain", "nmr", "figures"]


def _mols(cfg, announce: bool = True):
    """Resolve the molecule set, with each compound's own charge and multiplicity."""
    from . import molecules as M
    specs = M.load_molecules(cfg)
    if announce:
        M.report(specs)
        path = M.write_manifest(cfg, specs)
        console.print(f"  [muted]written:[/muted] [value]{path}[/value]")
    return specs


def stage_build(cfg, specs):
    banner("build", "input structures -> starting geometry")
    return geom.build_all(cfg, specs)


def stage_opt(cfg, specs):
    banner("opt", orca_io.stage_label("opt") + f"  [{_level(cfg, 'opt')}]")
    jobs = []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            inp = orca_io.write_input(cfg, spec, solvent, "opt")
            # Parentheses, not brackets: rich would parse "[q+1 m1]" as a markup tag
            # and silently delete it from the label.
            q = f"(q{spec.charge:+d} m{spec.multiplicity})"
            jobs.append((inp, f"{name} {q} / {solvent} / optimization"))
    res = runner.run_many(cfg, jobs)
    runner.write_manifest(cfg, res, "opt")
    _summarize(res, "optimization")

    outcomes = _escape_saddles(cfg, specs)
    if outcomes:
        _record_saddle_outcomes(cfg, outcomes)
    return res


def _escape_saddles(cfg, specs):
    """Re-optimize anything that came back a saddle point, until it is a minimum.

    A frequency job that reports an imaginary mode has found a structure that is not a
    stable species. Everything downstream - the gap, the thermochemistry, the Fukui
    indices, the MEP - would then describe a geometry that does not exist, so the fix
    belongs here rather than in a warning the reader has to act on.
    """
    from . import parsers, refine

    if not cfg["theory"].get("run_freq", True):
        return []
    max_attempts = int(cfg["theory"].get("saddle_max_attempts", 0) or 0)
    cutoff = float(cfg["theory"].get("imaginary_cutoff", -10.0))
    outcomes = []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            work = Path(cfg["execution"]["work_dir"]) / name / solvent
            out = work / f"{name}_{solvent}_opt.out"
            if not out.exists():
                continue
            imag = parsers.imaginary_modes(out, cutoff)
            outcome = refine.Outcome(name=name, solvent=solvent)
            outcome.attempts.append(refine.Attempt(
                0, "as optimized", len(imag),
                min(parsers.frequencies(out), default=None)))
            if not imag:
                outcome.resolved = True
                outcomes.append(outcome)
                continue
            if max_attempts <= 0:
                bad(f"{name}/{solvent}: {len(imag)} imaginary mode(s), lowest "
                    f"{imag[0]:.2f} cm-1 - NOT a minimum. Set theory.saddle_max_attempts "
                    f"above 0 to have the pipeline fix this automatically.")
                outcomes.append(outcome)
                continue
            outcomes.append(_retry_until_minimum(cfg, spec, solvent, outcome,
                                                max_attempts, cutoff))
    return outcomes


def _retry_until_minimum(cfg, spec, solvent, outcome, max_attempts, cutoff):
    from . import parsers, refine

    name = spec.name
    work = Path(cfg["execution"]["work_dir"]) / name / solvent
    canonical_out = work / f"{name}_{solvent}_opt.out"
    canonical_xyz = work / f"{name}_{solvent}_opt.xyz"
    step_a = float(cfg["theory"].get("saddle_step_angstrom", 0.30))
    small = float(cfg["theory"].get("saddle_small_mode_cm", 50.0))

    def _score(out_path):
        """Lower is better: fewer imaginary modes first, then a smaller |frequency|."""
        im = parsers.imaginary_modes(out_path, cutoff)
        return (len(im), abs(im[0]) if im else 0.0)

    source_out, source_xyz = canonical_out, canonical_xyz
    best = (_score(canonical_out), None)          # (score, tag) - None means the original
    for attempt in range(max_attempts):
        imag = parsers.imaginary_modes(source_out, cutoff)
        if not imag:
            break
        recipe = refine.plan(imag[0], attempt, small)
        if recipe is None:
            warn(f"{name}/{solvent}: no strategy left after {attempt} attempt(s)")
            break
        label, needs_disp, sign, extra = recipe

        if not source_xyz.exists():
            warn(f"{name}/{solvent}: {source_xyz.name} missing - cannot restart")
            break
        symbols, coords = refine.read_xyz(source_xyz)
        if needs_disp:
            vecs = refine.imaginary_mode_vectors(source_out, symbols, cutoff=cutoff)
            if not vecs:
                warn(f"{name}/{solvent}: the output has no NORMAL MODES block, so the "
                     f"imaginary mode cannot be followed - retrying with a finer grid "
                     f"instead")
                label, needs_disp, extra = ("finer grid, tighter optimization", False,
                                            ["DefGrid3", "TightOpt", "TightSCF"])
            else:
                coords = refine.displaced_geometry(symbols, coords, vecs[0][1],
                                                   step_a, sign)

        tag = f"r{attempt + 1}"
        start = work / f"{name}_{solvent}_opt_{tag}_start.xyz"
        refine.write_xyz(start, symbols, coords,
                         f"dftfig saddle-point restart {tag}: {label}")
        step(f"{name}/{solvent}: {len(imag)} imaginary mode(s), lowest {imag[0]:.2f} cm-1 "
             f"-> restart {attempt + 1}: {label}")

        inp = orca_io.write_input(cfg, spec, solvent, "opt",
                                  geom_xyz=start.name, extra_keywords=extra,
                                  basename=f"{name}_{solvent}_opt_{tag}")
        runner.run_many(cfg, [(inp, f"{name} / {solvent} / saddle restart {attempt + 1}")])

        new_out = work / f"{name}_{solvent}_opt_{tag}.out"
        new_xyz = work / f"{name}_{solvent}_opt_{tag}.xyz"
        if not new_out.exists() or not parsers.terminated_normally(new_out):
            warn(f"{name}/{solvent}: restart {attempt + 1} did not terminate normally - "
                 "not promoted")
            break
        new_freqs = parsers.frequencies(new_out)
        if not new_freqs:
            warn(f"{name}/{solvent}: restart {attempt + 1} produced no vibrational frequencies - "
                 "not promoted")
            break
        new_imag = parsers.imaginary_modes(new_out, cutoff)
        outcome.attempts.append(refine.Attempt(
            attempt + 1, label, len(new_imag),
            min(new_freqs, default=None)))

        # Keep the best structure seen, not the most recent one. A restart can land on a
        # worse stationary point than it started from - toluene's methyl rotor went
        # -31 -> -28 -> -53 cm-1 - and promoting the last attempt would ship that.
        if _score(new_out) < best[0]:
            best = (_score(new_out), tag)
        source_out, source_xyz = new_out, new_xyz
        if not new_imag:
            outcome.resolved = True
            _promote(work, name, solvent, tag)
            ok(f"{name}/{solvent}: {outcome.summary()}")
            return outcome

    # Nothing reached a clean minimum. Promote whichever attempt came closest, and be
    # specific about what is left.
    if best[1] is not None:
        _promote(work, name, solvent, best[1])
    resid = best[0][1]
    outcome.best_residual_cm = resid
    if resid and resid < small:
        outcome.flat_mode = True
        warn(f"{name}/{solvent}: a residual imaginary mode of -{resid:.1f} cm-1 survived "
             f"{len(outcome.attempts) - 1} restart(s). A mode this small is a nearly free "
             f"internal rotation - a methyl or hydroxyl turning - not a reaction saddle. "
             f"The geometry is a minimum for every practical purpose; the harmonic "
             f"frequencies are simply the wrong model for that one coordinate, and the "
             f"thermochemistry needs a hindered-rotor treatment rather than more "
             f"optimization.")
    else:
        bad(f"{name}/{solvent}: {outcome.summary()} - the reported numbers describe a "
            f"saddle point, not a stable species")
    return outcome


def _promote(work: Path, name: str, solvent: str, tag: str) -> None:
    """Make the successful restart the geometry every later stage reads.

    The original saddle-point files are kept under *_saddle.* so the history stays on
    disk and nothing is silently overwritten.
    """
    import shutil
    for ext in (".out", ".xyz", ".gbw", ".hess", ".inp"):
        canon = work / f"{name}_{solvent}_opt{ext}"
        new = work / f"{name}_{solvent}_opt_{tag}{ext}"
        if not new.exists():
            continue
        if canon.exists():
            keep = work / f"{name}_{solvent}_opt_saddle{ext}"
            if not keep.exists():
                shutil.copy2(canon, keep)
        shutil.copy2(new, canon)


def _record_saddle_outcomes(cfg, outcomes) -> None:
    """Write the restart history next to the other tables."""
    import csv
    work = Path(cfg["execution"]["work_dir"])
    work.mkdir(parents=True, exist_ok=True)
    path = work / "saddle_history.csv"
    with path.open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["molecule", "medium", "attempt", "strategy", "n_imaginary",
                    "lowest_freq_cm-1", "resolved", "flat_mode", "summary"])
        for o in outcomes:
            for a in o.attempts:
                w.writerow([o.name, o.solvent, a.index, a.strategy, a.n_imaginary,
                            "" if a.lowest_freq is None else f"{a.lowest_freq:.2f}",
                            o.resolved, o.flat_mode, o.summary()])
    fixed = [o for o in outcomes if o.resolved and o.n_restarts]
    if fixed:
        ok(f"saddle points escaped for {', '.join(o.name for o in fixed)} "
           f"-> {path.name}")


def stage_sp(cfg, specs):
    if not cfg["property"]["enabled"]:
        warn("property.enabled is false - skipping the property single point")
        return []
    banner("sp", orca_io.stage_label("sp") + f"  [{_level(cfg, 'sp')}]")
    jobs = []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            d = Path(cfg["execution"]["work_dir"]) / name / solvent
            optxyz = d / f"{name}_{solvent}_opt.xyz"
            if not optxyz.exists():
                warn(f"{name}/{solvent}: optimized geometry {optxyz.name} missing - "
                     "run the opt stage first")
                continue
            inp = orca_io.write_input(cfg, spec, solvent, "sp", geom_xyz=optxyz.name)
            jobs.append((inp, f"{name} / {solvent} / property single point"))
    res = runner.run_many(cfg, jobs)
    runner.write_manifest(cfg, res, "sp")
    _summarize(res, "property single point")
    return res


def stage_fukui(cfg, specs):
    if not cfg["fukui"]["enabled"]:
        warn("fukui.enabled is false - skipping the ion single points")
        return []
    banner("fukui", "N-1 and N+1 single points at the reference geometry")
    jobs = []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            d = Path(cfg["execution"]["work_dir"]) / name / solvent
            optxyz = d / f"{name}_{solvent}_opt.xyz"
            if not optxyz.exists():
                continue
            for stg, delta in (("cat", -1), ("ani", +1)):
                what = "cation (one electron removed)" if delta < 0 else "anion (one electron added)"
                # An open-shell neutral has two candidate ion spin states; run both, and
                # descriptors keeps the lower-energy one (see descriptors.ion_file).
                for alt in ((False, True) if spec.open_shell else (False,)):
                    q, mult = spec.ion(delta, alt=alt)
                    inp = orca_io.write_input(cfg, spec, solvent, stg, geom_xyz=optxyz.name,
                                              spin_alt=alt)
                    jobs.append((inp, f"{name} / {solvent} / {what}, q={q:+d} m={mult}"))
    res = runner.run_many(cfg, jobs)
    if cfg["fukui"].get("geometry") == "relaxed":
        res += _adiabatic_ions(cfg, specs)
    runner.write_manifest(cfg, res, "fukui")
    _summarize(res, "ion single points")
    return res


def _adiabatic_ions(cfg, specs):
    """fukui.geometry = relaxed: re-optimize each ion, then a property-level single point on it.

    The vertical ion single points above stay as they are (Fukui functions are defined at the
    neutral geometry); these jobs add *_cat_adiab / *_ani_adiab outputs from which
    descriptors.py reports adiabatic IE and EA beside the vertical ones.
    """
    import copy
    import dataclasses

    from . import parsers
    banner("fukui", "relaxed ions: optimization + single point for adiabatic IE/EA")
    c_opt = copy.deepcopy(cfg)
    c_opt["theory"]["run_freq"] = False
    opt_jobs, sp_todo = [], []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            d = Path(cfg["execution"]["work_dir"]) / name / solvent
            optxyz = d / f"{name}_{solvent}_opt.xyz"
            if not optxyz.exists():
                continue
            for stg, delta in (("cat", -1), ("ani", +1)):
                for alt in ((False, True) if spec.open_shell else (False,)):
                    q, mult = spec.ion(delta, alt=alt)
                    ion = dataclasses.replace(spec, charge=q, multiplicity=mult)
                    tag = "_alt" if alt else ""
                    base = f"{name}_{solvent}_{stg}_relax{tag}"
                    inp = orca_io.write_input(c_opt, ion, solvent, "opt", geom_xyz=optxyz.name,
                                              basename=base)
                    opt_jobs.append((inp, f"{name} / {solvent} / {stg} relaxation, q={q:+d} m={mult}"))
                    sp_todo.append((spec, solvent, stg, alt, d / f"{base}.xyz", d / f"{base}.out",
                                    f"{name}_{solvent}_{stg}_adiab{tag}"))
    res = runner.run_many(c_opt, opt_jobs)
    sp_jobs = []
    for spec, solvent, stg, alt, xyz, out, base in sp_todo:
        if not (xyz.exists() and out.exists() and parsers.terminated_normally(out)):
            warn(f"{spec.name}/{solvent}: {stg} relaxation failed - no adiabatic value")
            continue
        if parsers.convergence_failed(out):
            warn(f"{spec.name}/{solvent}: {stg} relaxation did not converge - no adiabatic value")
            continue
        inp = orca_io.write_input(cfg, spec, solvent, stg, geom_xyz=xyz.name, basename=base,
                                  spin_alt=alt)
        sp_jobs.append((inp, f"{spec.name} / {solvent} / relaxed {stg} single point"))
    return res + runner.run_many(cfg, sp_jobs)


def stage_uvvis(cfg, specs):
    if not cfg["uvvis"]["enabled"]:
        warn("uvvis.enabled is false - skipping the TDDFT excited-state calculation")
        return []
    from . import uvvis
    banner("uvvis", orca_io.stage_label("uv") + f"  [{_level(cfg, 'sp')}, {cfg['uvvis']['nroots']} roots]")
    jobs = []
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            d = Path(cfg["execution"]["work_dir"]) / name / solvent
            optxyz = d / f"{name}_{solvent}_opt.xyz"
            if not optxyz.exists():
                warn(f"{name}/{solvent}: optimized geometry {optxyz.name} missing - run the opt stage first")
                continue
            inp = orca_io.write_input(cfg, spec, solvent, "uv", geom_xyz=optxyz.name)
            jobs.append((inp, f"{name} / {solvent} / TDDFT excited states"))
    res = runner.run_many(cfg, jobs)
    runner.write_manifest(cfg, res, "uv")
    _summarize(res, "TDDFT excited states")
    df = uvvis.collect(cfg)
    if not df.empty:
        summ = uvvis.summary(df)
        summ.to_csv(Path(cfg["execution"]["work_dir"]) / "uvvis_summary.csv", index=False, float_format="%.4f")
        ok(f"{len(df)} excitations -> uvvis_transitions.csv, uvvis_summary.csv")
    return res


def stage_cubes(cfg):
    if not cfg["cubes"]["enabled"]:
        warn("cubes.enabled is false - skipping volumetric data")
        return {}
    banner("cubes", "electrostatic potential on the electron-density grid")
    return cubemod.generate_all(cfg)


def stage_descriptors(cfg, specs=None):
    banner("descriptors", "reactivity indices, Fukui functions, ESP surface and steric descriptors")
    df = descmod.collect(cfg)
    tables = descmod.fukui(cfg)
    descmod.atom_table(cfg, tables)
    # Reload descriptors.csv if fukui() added covalent summary columns.
    desc_path = Path(cfg["execution"]["work_dir"]) / "descriptors.csv"
    if desc_path.exists():
        import pandas as pd
        df = pd.read_csv(desc_path)
    if cfg.get("export", {}).get("charges"):
        from . import charge_export
        charge_export.export_run(cfg, specs)
    if not df.empty:
        _print_descriptor_table(cfg, df)
    return df


def stage_figures(cfg, specs, df):
    """Draw every figure named in figures.which, built-in or plugin.

    Nothing here knows what a figure is called or what it needs: the registry answers
    both. A figure whose requirements this run cannot meet is skipped with the reason,
    which is the difference between "PyMOL is not installed" and a traceback out of the
    renderer halfway through a six-hour run.
    """
    from . import figureapi
    from . import mlp as mlpmod

    which = cfg["figures"]["which"]
    banner("figures", ", ".join(which))
    registry = figureapi.available(cfg)

    parent_mols = {}
    for n, s in specs.items():
        if s.parent_mol is not None:
            parent_mols[n] = s.parent_mol
        elif not properties.outside_drug_domain(s.mol, multiplicity=s.multiplicity):
            from . import pka as _pka
            parent_mols[n] = _pka._neutral(s.mol)
        else:
            parent_mols[n] = s.mol
    rd = {n: mlpmod.rdkit_properties(m) for n, m in parent_mols.items()}
    prop_df = properties.load_properties(cfg, rd, mols=parent_mols, specs=specs)
    out = Path(cfg["execution"]["work_dir"]) / "figures"
    out.mkdir(parents=True, exist_ok=True)
    prop_df.to_csv(out / "properties_resolved.csv", index=False, float_format="%.4f")

    ctx = figureapi.build_context(cfg, specs, df, prop_df)
    made = []
    for name in which:
        spec = registry.get(name)
        if spec is None:
            bad(f"no figure named {name!r}. Available: "
                f"{', '.join(sorted(registry)) or '(none)'}. A plugin file goes in "
                f"{figureapi.plugin_dir(cfg)}/.")
            continue
        unmet = ctx.unmet(spec.requires)
        if unmet:
            warn(f"{name} ({spec.title}) skipped - {'; '.join(unmet)}")
            continue
        # Say which figure is being built BEFORE building it. A figure that needs 3D
        # panels can spend minutes inside PyMOL, and until this line existed the stage
        # printed nothing at all between the banner and the first finished figure.
        console.print(f"  [stage]->[/stage]  building [value]{name}[/value]"
                      f"   [muted]{spec.title}[/muted]")
        t0 = time.time()
        files = list(spec.build(ctx))
        made += files
        # The figure module prints its own "OK ... -> file.png"; only the elapsed time
        # is new information, and only when it was long enough to have been worrying.
        dt = time.time() - t0
        if files and dt >= 10.0:
            note(f"{name} took {dt:.0f} s")
    return made


def _level(cfg, stage):
    return orca_io.keyword_line(cfg, stage, cfg["figures"]["reference_solvent"])[2:]


def _summarize(res, what):
    if not res:
        return
    good = [r for r in res if r.get("ok")]
    failed = [r for r in res if not r.get("ok")]
    imag = [r for r in good if r.get("imaginary_modes")]
    total = sum(r.get("wall_s", 0) or 0 for r in res)
    console.print(f"  [muted]{what}: {len(good)}/{len(res)} succeeded, "
                  f"{total / 60:.1f} min total[/muted]")
    for r in failed:
        bad(f"{r.get('label')}: {r.get('error')}")
    for r in imag:
        bad(f"{r.get('label')}: NOT a minimum - imaginary modes at "
            f"{', '.join(f'{f:.1f}' for f in r['imaginary_modes'])} cm^-1")


def _print_descriptor_table(cfg, df):
    from rich.table import Table
    ref = cfg["figures"]["reference_solvent"]
    sub = df[df["medium"] == ref]
    if sub.empty:
        return
    suffix = "_koopmans" if "IE_eV_koopmans" in df.columns else "_deltascf"
    t = Table(title=f"global reactivity descriptors in {ref}  ({suffix[1:]})",
              header_style="brand", box=None, padding=(0, 2), title_style="brand")
    cols = ["molecule", "e_homo_eV", "e_lumo_eV", "gap_eV",
            f"IE_eV{suffix}", f"EA_eV{suffix}", f"chi_eV{suffix}",
            f"eta_eV{suffix}", f"omega_eV{suffix}"]
    heads = ["molecule", "E(HOMO)", "E(LUMO)", "gap", "IE", "EA", "chi", "eta", "omega"]
    for h in heads:
        t.add_column(h, justify="right" if h != "molecule" else "left")
    for _, r in sub.iterrows():
        cells = [str(r["molecule"])]
        for c in cols[1:]:
            v = r.get(c)
            cells.append("-" if v is None or (isinstance(v, float) and v != v) else f"{v:.3f}")
        t.add_row(*cells)
    console.print(t)
    console.print("  [muted]all values in eV; see descriptors.csv for the full table "
                  "including both IE/EA derivations[/muted]")


def stage_status(cfg, specs=None):
    from rich.table import Table
    from . import parsers
    if specs is None:
        specs = _mols(cfg, announce=False)
    work = Path(cfg["execution"]["work_dir"])
    t = Table(header_style="brand", box=None, padding=(0, 2))
    extra_stages = []
    if cfg.get("uvvis", {}).get("enabled"):
        extra_stages.append("uv")
    if cfg.get("nmr", {}).get("enabled"):
        extra_stages.append("nmr")
    for h in ["molecule", "medium", "opt", "freq", "sp", "cat", "ani", *extra_stages, "cubes", "esp"]:
        t.add_column(h)
    for name, spec in specs.items():
        for solvent in cfg["solvation"]["solvents"]:
            d = work / name / solvent
            cells = [f"{name} [muted]q{spec.charge:+d}[/muted]", solvent]
            for stg in ("opt", "sp", "cat", "ani", *extra_stages):
                f = d / f"{name}_{solvent}_{stg}.out"
                if stg == "opt":
                    if f.exists() and parsers.terminated_normally(f):
                        if parsers.convergence_failed(f):
                            cells += ["[bad]unconverged[/bad]", "[muted]-[/muted]"]
                        else:
                            cells.append("[ok]done[/ok]")
                            imag = parsers.imaginary_modes(
                                f, float(cfg["theory"]["imaginary_cutoff"]))
                            freqs = parsers.frequencies(f)
                            cells.append("[bad]imaginary[/bad]" if imag else
                                         ("[ok]minimum[/ok]" if freqs else "[muted]-[/muted]"))
                    else:
                        cells += ["[bad]no[/bad]", "[muted]-[/muted]"]
                else:
                    if f.exists() and parsers.terminated_normally(f):
                        cells.append("[bad]unconverged[/bad]" if parsers.convergence_failed(f)
                                     else "[ok]done[/ok]")
                    else:
                        cells.append("[bad]no[/bad]")
            cells.append("[ok]yes[/ok]" if (d / "eldens.cube").exists() else "[bad]no[/bad]")
            cells.append("[ok]yes[/ok]" if (d / "esp.cube").exists() else "[bad]no[/bad]")
            t.add_row(*cells)
    console.print(t)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="dftfig", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=STAGES + ["all", "wizard", "params", "status",
                                               "validate", "verify"])
    ap.add_argument("-c", "--config", default="config.yaml")
    ap.add_argument("--key", default=None, help="with 'params': show one parameter")
    ap.add_argument("--no-advanced", action="store_true",
                    help="with 'params': hide advanced parameters")
    args = ap.parse_args(argv)

    if args.stage == "wizard":
        from .wizard import run_wizard
        run_wizard(args.config)
        return 0
    if args.stage == "params":
        from .wizard import show_params
        show_params(args.key, advanced=not args.no_advanced)
        return 0

    if not Path(args.config).exists():
        bad(f"no config file at {args.config}. Create one with: python -m dftfig wizard")
        return 2
    try:
        cfg = C.load(args.config)
    except C.ConfigError as e:
        bad(str(e))
        return 2

    if args.stage == "validate":
        ok("configuration is valid")
        est = C.estimate(cfg)
        for k, v in est.items():
            console.print(f"  [muted]{k}:[/muted] [value]{v}[/value]")
        mc = C.machine()
        console.print(f"  [muted]this machine:[/muted] [value]{mc['cores']} cores"
                      + (f", {mc['ram_gb']:.1f} GB RAM" if mc["ram_gb"] else "") + "[/value]")
        for a in C.advisories(cfg):
            warn(a)
        return 0
    if args.stage == "verify":
        from . import provenance
        return provenance.verify_report(cfg)
    if args.stage == "status":
        try:
            stage_status(cfg)
        except (ValueError, FileNotFoundError) as e:
            bad(str(e))
            return 2
        return 0

    try:
        specs = _mols(cfg)
    except (ValueError, FileNotFoundError) as e:
        bad(str(e))
        return 2
    df = None
    failures: list[str] = []
    dry_run = bool(cfg.get("execution", {}).get("dry_run", False))
    todo = STAGES if args.stage == "all" else [args.stage]

    # B1: Handle SIGTERM cleanly (kill active ORCA process trees and exit 130).
    sigterm_hit = [False]
    prev_sigterm = None
    installed_sigterm = False
    if hasattr(signal, "SIGTERM") and threading.current_thread() is threading.main_thread():
        def _on_sigterm(_signum, _frame):
            sigterm_hit[0] = True
            runner.stop_all()
            raise KeyboardInterrupt("terminated by SIGTERM")
        prev_sigterm = signal.getsignal(signal.SIGTERM)
        signal.signal(signal.SIGTERM, _on_sigterm)
        installed_sigterm = True

    def _record_failures(stage_name: str, results: list | None) -> None:
        if dry_run or not results:
            return
        for r in results:
            if not r.get("ok"):
                lbl = r.get("label") or r.get("input") or stage_name
                failures.append(f"{lbl}: {r.get('error') or 'failed'}")

    try:
        for s in todo:
            if s == "build":
                stage_build(cfg, specs)
            elif s == "opt":
                res = stage_opt(cfg, specs)
                if not dry_run and res:
                    from . import parsers as _parsers
                    for r in res:
                        if r.get("ok"):
                            continue
                        # Guard 1: check final post-saddle-escape state before failing.
                        out_p = Path(r.get("output") or "")
                        if (out_p.is_file()
                                and _parsers.terminated_normally(out_p)
                                and not _parsers.convergence_failed(out_p)):
                            continue
                        lbl = r.get("label") or r.get("input") or "opt"
                        failures.append(f"{lbl}: {r.get('error') or 'failed'}")
            elif s == "sp":
                _record_failures("sp", stage_sp(cfg, specs))
            elif s == "fukui":
                _record_failures("fukui", stage_fukui(cfg, specs))
            elif s == "uvvis":
                _record_failures("uvvis", stage_uvvis(cfg, specs))
            elif s == "cubes":
                stage_cubes(cfg)
            elif s == "descriptors":
                df = stage_descriptors(cfg, specs)
            elif s == "nmr":
                from . import nmr
                nmr.stage(cfg, specs, failures=failures)
            elif s == "ensemble":
                from . import ensemble
                ensemble.stage(cfg, specs, failures=failures)
            elif s == "strain":
                from . import strain
                strain.stage(cfg, specs, failures=failures)
                df = None
            elif s == "figures":
                if df is None:
                    df = descmod.collect(cfg)
                made = stage_figures(cfg, specs, df)
                for p in made:
                    ok(str(p))
    except KeyboardInterrupt:
        runner.stop_all()
        if sigterm_hit[0]:
            return 130
        raise
    finally:
        if installed_sigterm:
            signal.signal(signal.SIGTERM, prev_sigterm)

    # The manifest is rewritten after whichever stages ran, not only after `all`.
    # Re-rendering a figure or re-running one single point changes what is on disk, and
    # a manifest still describing the previous state is worse than no manifest: it would
    # make `dft verify` certify files that are no longer the ones it hashed.
    from . import provenance
    try:
        provenance.write(cfg)
    except OSError as e:
        # A run whose numbers are already on disk must not be reported as failed because
        # the provenance record could not be written.
        warn(f"could not write the provenance manifest: {e}")
    if failures:
        bad(f"{len(failures)} calculation(s) failed or did not converge")
        return 1
    return 0


if __name__ == "__main__":
    def _top_sigterm(_signum, _frame):
        from . import runner as _r
        _r.stop_all()
        sys.exit(130)

    if hasattr(signal, "SIGTERM"):
        signal.signal(signal.SIGTERM, _top_sigterm)
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        from . import runner as _r
        _r.stop_all()
        sys.exit(130)
