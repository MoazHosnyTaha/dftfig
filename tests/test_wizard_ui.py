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
    # 13 groups:
    # - Keep groups 0..5, then at group 6 (UV-Vis, disabled) pick "all" -> sets uvvis.enabled=True & walks nroots, tda
    # - At group 7 (NMR, disabled) skip
    # - At group 8 (Ensemble, disabled) skip
    # - At group 9 (Cubes) pick "pick", choose "cubes.keep_cubes" (advanced), then "__done__"
    # - At groups 10..12 keep
    # - At review select "jump" -> jump to group 2 ("Level of theory") -> keep -> then "done"
    select_answers = iter([
        "keep", "keep", "keep", "keep", "keep", "keep",  # Molecules..Fukui
        "all",                                           # UV-Vis (enables & walks nroots, tda)
        "skip",                                          # NMR
        "skip",                                          # Ensemble
        "pick", "cubes.keep_cubes", "__done__",          # Cubes: edit single advanced param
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
