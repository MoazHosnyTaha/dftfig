"""Tests for the eye-friendly terminal theme, menus, and full-control wizard."""
from __future__ import annotations

from dftfig import menu, params as P, theme, wizard


def test_theme_palettes_have_all_required_keys():
    required = {
        "brand", "ok", "warn", "bad", "info", "muted",
        "value", "stage", "suggested", "cheap", "border",
    }
    for name in ("calm", "high-contrast", "mono"):
        pal = theme.load_palette(name)
        assert required <= set(pal)
    assert theme.load_palette("nonexistent") == theme.load_palette("calm")
    assert set(theme.PALETTE) >= required


def test_every_group_has_purpose_and_every_param_has_help_guidance_and_recommendation():
    for g in P.GROUPS:
        assert g.title in wizard.STEP_PURPOSE and wizard.STEP_PURPOSE[g.title].strip()
    for p in P.ALL_PARAMS.values():
        assert p.help.strip()
        assert p.guidance.strip()
        assert wizard._recommendation(p).strip()


def test_relevant_gates_disabled_processes_and_exposes_when_enabled():
    cfg = P.defaults()
    # Optional stages start disabled -> sub-params inactive
    assert wizard._relevant("uvvis.nroots", cfg) is False
    assert wizard._relevant("uvvis.tda", cfg) is False
    assert wizard._relevant("uvvis.triplets", cfg) is False
    assert wizard._relevant("uvvis.solvent_eq", cfg) is False
    assert wizard._relevant("nmr.nuclei", cfg) is False
    assert wizard._relevant("ensemble.max_dft", cfg) is False
    assert wizard._relevant("property.sterics", cfg) is True  # property.enabled defaults True
    assert wizard._relevant("theory.quasi_rrho", cfg) is True

    cfg["uvvis"]["enabled"] = True
    cfg["nmr"]["enabled"] = True
    cfg["ensemble"]["enabled"] = True
    assert wizard._relevant("uvvis.nroots", cfg) is True
    assert wizard._relevant("uvvis.tda", cfg) is True
    assert wizard._relevant("uvvis.triplets", cfg) is True
    assert wizard._relevant("uvvis.solvent_eq", cfg) is True
    assert wizard._relevant("nmr.nuclei", cfg) is True
    assert wizard._relevant("ensemble.max_dft", cfg) is True

    # Solvation & render gating
    cfg["solvation"]["model"] = "none"
    assert wizard._relevant("solvation.solvents", cfg) is False
    assert wizard._relevant("uvvis.solvent_eq", cfg) is False
    cfg["theory"]["run_freq"] = False
    assert wizard._relevant("theory.quasi_rrho", cfg) is False
    cfg["render"]["engine"] = "none"
    assert wizard._relevant("render.width", cfg) is False
    assert wizard._relevant("render.pymol_path", cfg) is False
    cfg["render"]["engine"] = "pymol"
    assert wizard._relevant("render.pymol_path", cfg) is True


def test_interview_enable_all_and_pick_single_and_jump_review(monkeypatch, make_cfg):
    cfg = make_cfg()
    # 15 groups:
    # - Keep groups 0..5, then at group 6 (UV-Vis, disabled) pick "all" -> sets uvvis.enabled=True & walks nroots, tda
    # - At group 7 (NMR, disabled) skip
    # - At group 8 (Ensemble, disabled) skip
    # - At group 9 (Bioactive pose strain, disabled) skip
    # - At group 10 (Cubes) pick "pick", choose "cubes.keep_cubes" (advanced), then "__done__"
    # - At group 11 (MD & docking charge export) keep
    # - At groups 12..14 keep
    # - At review select "jump" -> jump to group 2 ("Level of theory") -> keep -> then "done"
    select_answers = iter([
        "keep", "keep", "keep", "keep", "keep", "keep",  # Molecules..Fukui
        "all",                                           # UV-Vis (enables & walks nroots, tda)
        "skip",                                          # NMR
        "skip",                                          # Ensemble
        "skip",                                          # Bioactive pose strain
        "pick", "cubes.keep_cubes", "__done__",          # Cubes: edit single advanced param
        "keep",                                          # MD & docking charge export
        "keep", "keep", "keep",                          # Render, Figures, Execution
        "jump", "2", "keep", "done",                     # Review jump & exit
    ])
    ask_calls = []

    monkeypatch.setattr(menu, "select", lambda *a, **k: next(select_answers))

    def fake_ask(p, cur):
        ask_calls.append(p.key)
        if p.key == "uvvis.nroots":
            return 25
        if p.key == "uvvis.tda":
            return False
        if p.key == "cubes.keep_cubes":
            return True
        return cur

    monkeypatch.setattr(wizard, "_ask", fake_ask)

    out = wizard.interview(cfg)
    assert out["uvvis"]["enabled"] is True
    assert out["uvvis"]["nroots"] == 25
    assert out["uvvis"]["tda"] is False
    assert out["cubes"]["keep_cubes"] is True
    assert ask_calls == [
        "uvvis.nroots", "uvvis.tda", "uvvis.triplets", "uvvis.solvent_eq", "cubes.keep_cubes",
    ]


def test_show_params_displays_recommendation_and_explanation(capsys):
    wizard.show_params("theory.functional")
    out = capsys.readouterr().out
    assert "Recommended:" in out
    assert "How to choose:" in out
    assert "Current:" in out
    assert "B3LYP" in out

    wizard.show_params("nmr.nuclei")
    out2 = capsys.readouterr().out
    assert "Recommended:" in out2
    assert "H,C" in out2


def test_cluster_settings_are_inactive_until_explicit_solvent_is_requested():
    cfg = P.defaults()
    cluster = ("nmr.solvator_random", "nmr.cluster_xtb_preopt", "nmr.cluster_opt_maxiter")
    assert wizard._relevant("nmr.explicit_solvent", cfg) is False      # NMR is off
    cfg["nmr"]["enabled"] = True
    assert wizard._relevant("nmr.explicit_solvent", cfg) is True
    assert not any(wizard._relevant(k, cfg) for k in cluster)
    cfg["nmr"]["explicit_solvent"] = 4
    assert all(wizard._relevant(k, cfg) for k in cluster)
    cfg["nmr"]["enabled"] = False
    assert not any(wizard._relevant(k, cfg) for k in cluster)


def test_wizard_kvlist_prompts_int_coercion_and_config_sha_parity(monkeypatch, capsys):
    from dftfig import provenance

    confirm_prompts: list[str] = []
    monkeypatch.setattr(menu, "confirm", lambda msg, default=False: confirm_prompts.append(msg) or True)

    def _run_ask(key, entries, current=None):
        it = iter(entries)
        monkeypatch.setattr(wizard.Prompt, "ask", lambda *a, **k: next(it))
        return wizard._ask(P.ALL_PARAMS[key], {} if current is None else current)

    # 1. molecules.charges: coerces negative/positive ints, rejects invalid & empty keys, no SMILES prompt.
    charges = _run_ask("molecules.charges", [
        "no_equals", "=1", "Bad=abc", "Bad2=1.5", "Acetate=-1", "Ammonium=+1", "",
    ])
    out_c = capsys.readouterr().out
    assert charges == {"Acetate": -1, "Ammonium": 1}
    assert all(isinstance(v, int) for v in charges.values())
    assert "NAME=CHARGE" in out_c and "NAME=SMILES" not in out_c
    assert "charge overrides" in confirm_prompts[-1]

    # 2. molecules.multiplicities: rejects <= 0 and non-int, coerces valid ints >= 1.
    mults = _run_ask("molecules.multiplicities", [
        "O2=0", "O2=-2", "O2=triplet", "O2=3", "",
    ])
    out_m = capsys.readouterr().out
    assert mults == {"O2": 3} and isinstance(mults["O2"], int)
    assert "NAME=MULTIPLICITY" in out_m and "NAME=SMILES" not in out_m
    assert "multiplicity overrides" in confirm_prompts[-1]

    # 3. figures.labels: keeps str values and uses display-label wording.
    labels = _run_ask("figures.labels", ["O2=Dioxygen", ""])
    out_l = capsys.readouterr().out
    assert labels == {"O2": "Dioxygen"}
    assert "NAME=LABEL" in out_l and "NAME=SMILES" not in out_l
    assert "display labels" in confirm_prompts[-1]

    # 4. molecules.definitions: keeps SMILES wording and str values.
    defs = _run_ask("molecules.definitions", ["ETOH=CCO", ""])
    out_d = capsys.readouterr().out
    assert defs == {"ETOH": "CCO"}
    assert "NAME=SMILES" in out_d and "molecule set" in confirm_prompts[-1]

    # 5. Config hash parity with hand-written YAML (int values, not strings).
    wiz_cfg = P.defaults()
    wiz_cfg["molecules"]["charges"] = charges
    wiz_cfg["molecules"]["multiplicities"] = mults
    yaml_cfg = P.defaults()
    yaml_cfg["molecules"]["charges"] = {"Acetate": -1, "Ammonium": 1}
    yaml_cfg["molecules"]["multiplicities"] = {"O2": 3}
    assert provenance.config_sha(wiz_cfg) == provenance.config_sha(yaml_cfg)


def test_wizard_nullable_float_prompt_and_week3_relevance(monkeypatch):
    # 1. Nullable float formatting and interactive prompt handling
    p_ph = P.ALL_PARAMS["molecules.protonation_ph"]
    assert wizard._format_val(None) == "(off / disabled)"
    assert "(off / disabled)" in wizard._recommendation(p_ph)

    def _ask_ph(answers, current=None):
        it = iter(answers)
        monkeypatch.setattr(wizard.Prompt, "ask", lambda *a, **k: next(it))
        return wizard._ask(p_ph, current)

    assert _ask_ph(["off"], current=7.4) is None
    assert _ask_ph([""], current=None) is None
    assert _ask_ph(["bad", "18", "7.4"], current=None) == 7.4

    # 2. Week 3 relevance gating for cluster_max_restarts and 13C figure controls
    cfg = P.defaults()
    assert not wizard._relevant("nmr.cluster_max_restarts", cfg)
    assert not wizard._relevant("figures.nmr_13c_fwhm_ppm", cfg)
    assert not wizard._relevant("figures.nmr_13c_range_ppm", cfg)

    cfg["nmr"]["enabled"] = True
    cfg["nmr"]["explicit_solvent"] = 4
    cfg["nmr"]["nuclei"] = "H,C"
    cfg["figures"]["which"] = ["nmr_spectrum"]
    assert wizard._relevant("nmr.cluster_max_restarts", cfg)
    assert wizard._relevant("figures.nmr_13c_fwhm_ppm", cfg)
    assert wizard._relevant("figures.nmr_13c_range_ppm", cfg)

    # 3. Medicinal-chemistry bridge relevance gating
    cfg2 = P.defaults()
    assert not wizard._relevant("strain.relax_hydrogens", cfg2)
    assert not wizard._relevant("export.charge_scheme", cfg2)
    assert not wizard._relevant("export.symmetry_average", cfg2)
    assert not wizard._relevant("export.formats", cfg2)
    assert wizard._relevant("cubes.esp_analysis_isovalue", cfg2)

    cfg2["strain"]["enabled"] = True
    cfg2["export"]["charges"] = True
    cfg2["cubes"]["esp"] = False
    assert wizard._relevant("strain.relax_hydrogens", cfg2)
    assert wizard._relevant("export.charge_scheme", cfg2)
    assert wizard._relevant("export.symmetry_average", cfg2)
    assert wizard._relevant("export.formats", cfg2)
    assert not wizard._relevant("cubes.esp_analysis_isovalue", cfg2)
