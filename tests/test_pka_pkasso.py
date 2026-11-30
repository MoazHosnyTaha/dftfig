"""pKasso as a pKa source: parsing, charge classification, caching, failure modes.

The model itself is not run here (it is an optional, multi-hundred-MB install), except in
the last test, which is skipped when the ``pkasso`` command is absent and uses the
MolGpKa model, whose weights ship in the wheel.
"""
from __future__ import annotations

import sys

import pandas as pd
import pytest
from rdkit import Chem

from dftfig import config, properties
from dftfig import mlp as mlpmod
from dftfig import molecules as M
from dftfig import pka_pkasso as PK

METFORMIN_3D_STYLE = "[H]/N=C(/N=C(N([H])[H])N([H])[H])N(C([H])([H])[H])C([H])([H])[H]"


def _macro(*rows):
    return pd.DataFrame(rows, columns=["idx", "q0", "q1", "pka"])


def _mol_with_hs(smiles: str) -> Chem.Mol:
    return Chem.AddHs(Chem.MolFromSmiles(smiles))


# ------------------------------------------------------------------ classification
def test_neutral_molecule_acidic_are_anions_basic_are_cations():
    macro = _macro(("pKa1", -1, 0, 4.4), ("pKa2", 0, 1, 9.8), ("pKa3", 1, 2, 2.6))
    assert PK.classify(macro, charge=0) == ([4.4], [2.6, 9.8])


def test_cation_input_splits_at_its_own_charge():
    macro = _macro(("pKa1", -1, 0, 11.0), ("pKa2", 0, 1, 9.0), ("pKa3", 1, 2, 2.0))
    # A +1 species: deprotonating it (0 -> +1 pair) is acidic; protonating further is basic.
    assert PK.classify(macro, charge=1) == ([9.0, 11.0], [2.0])


def test_no_transitions_gives_empty_lists():
    assert PK.classify(_macro(), charge=0) == ([], [])


# ------------------------------------------------------------------------ input SMILES
def test_smiles_has_no_hydrogens_or_stereo_marks():
    params = Chem.SmilesParserParams()
    params.removeHs = False
    smiles = PK.smiles_for(Chem.MolFromSmiles(METFORMIN_3D_STYLE, params))
    assert "[H]" not in smiles and "/" not in smiles and "\\" not in smiles
    assert Chem.MolFromSmiles(smiles).GetNumAtoms() == 9


# ---------------------------------------------------------------------------- caching
def test_second_prediction_comes_from_the_cache(monkeypatch, tmp_path):
    calls = []

    def fake_scan(smiles, model, **kw):
        calls.append((smiles, model))
        return _macro(("pKa1", -1, 0, 4.7))

    monkeypatch.setattr(PK, "run_scan", fake_scan)
    cache = tmp_path / "cache.json"
    mol = _mol_with_hs("CC(=O)O")
    first = PK.predict(mol, model="molgpka", cache_path=cache)
    second = PK.predict(mol, model="molgpka", cache_path=cache)
    assert len(calls) == 1
    assert first["pKa_acidic"] == second["pKa_acidic"] == [4.7]
    assert first["pKa_basic"] == []
    assert first["source"] == "pkasso:molgpka"


def test_cache_is_keyed_by_model(monkeypatch, tmp_path):
    calls = []
    monkeypatch.setattr(PK, "run_scan",
                        lambda s, m, **kw: calls.append(m) or _macro(("pKa1", -1, 0, 4.7)))
    mol, cache = _mol_with_hs("CC(=O)O"), tmp_path / "c.json"
    PK.predict(mol, model="molgpka", cache_path=cache)
    PK.predict(mol, model="unipka", cache_path=cache)
    assert calls == ["molgpka", "unipka"]


def test_unknown_model_is_refused():
    with pytest.raises(PK.PkassoError, match="unknown pKasso model"):
        PK.predict(_mol_with_hs("CC(=O)O"), model="guess")


# ------------------------------------------------------------------------ failure modes
def test_status_explains_how_to_install_when_missing(monkeypatch):
    monkeypatch.setattr(PK, "executable", lambda: None)
    ok, why = PK.status("unipka")
    assert not ok and "dft install-pkasso" in why


def test_a_command_that_does_not_start_is_reported_not_trusted(monkeypatch, tmp_path):
    broken = tmp_path / "pkasso"
    broken.write_text("#!/nonexistent/python\n")
    broken.chmod(0o755)
    monkeypatch.setattr(PK, "executable", lambda: str(broken))
    monkeypatch.setattr(PK, "_STARTS", {})
    ok, why = PK.status("molgpka")
    assert not ok and "does not start" in why


def test_failed_scan_reports_the_last_lines_of_the_error(monkeypatch):
    monkeypatch.setattr(PK, "executable", lambda: "/bin/pkasso")
    monkeypatch.setattr(PK, "_run_streaming",
                        lambda cmd, cwd, show: (1, "line1\nline2\nCould not parse SMILES"))
    with pytest.raises(PK.PkassoError, match="Could not parse SMILES"):
        PK.run_scan("xx", "molgpka")


def test_streaming_returns_stderr_and_exit_code(tmp_path):
    code, err = PK._run_streaming(
        [sys.executable, "-c", "import sys; sys.stderr.write('boom\\n'); sys.exit(3)"],
        str(tmp_path), False)
    assert code == 3 and "boom" in err


def test_streaming_echoes_progress_live_when_asked(tmp_path, capfd):
    PK._run_streaming(
        [sys.executable, "-c", "import sys; sys.stderr.write('50%\\r100%\\n')"],
        str(tmp_path), True)
    assert "100%" in capfd.readouterr().err


def test_checkpoint_cached_looks_for_a_fold_file(tmp_path):
    assert PK.checkpoint_cached("molgpka", str(tmp_path))          # ships in the wheel
    assert not PK.checkpoint_cached("unipka", str(tmp_path))
    (tmp_path / "fold_1").mkdir()
    (tmp_path / "fold_1" / "checkpoint_best.pt").write_bytes(b"x")
    assert PK.checkpoint_cached("unipka", str(tmp_path))
    assert PK.checkpoint_cached("mixed", str(tmp_path))


def test_config_refuses_pkasso_source_when_not_installed(make_cfg, monkeypatch):
    monkeypatch.setattr(PK, "status", lambda model="unipka": (False, "pKasso is not installed"))
    cfg = make_cfg(**{"figures.pka_source": "pkasso"})
    with pytest.raises(config.ConfigError, match="pkasso"):
        config.validate(cfg)


def test_config_accepts_pkasso_source_when_installed(make_cfg, monkeypatch):
    monkeypatch.setattr(PK, "status", lambda model="unipka": (True, "pKasso 0 at /bin/pkasso"))
    config.validate(make_cfg(**{"figures.pka_source": "pkasso"}))


# --------------------------------------------------------------- the property table
def test_properties_record_source_lists_and_the_macro_table(make_cfg, monkeypatch, tmp_path):
    def fake_predict(mol, *, model, cache_path=None, **kw):
        return {"pKa_acidic": [10.0], "pKa_basic": [4.6, 12.0], "permanent_charge": 0,
                "macro": _macro(("pKa1", -1, 0, 10.0), ("pKa2", 0, 1, 4.6), ("pKa3", 0, 1, 12.0)),
                "smiles": "Nc1ccccc1", "source": f"pkasso:{model}",
                "versions": f"pKasso 9.9 ({model})"}

    monkeypatch.setattr(PK, "predict", fake_predict)
    cfg = make_cfg(**{"figures.pka_source": "pkasso", "figures.pka_model": "unipka"})
    specs = M.load_molecules(cfg)
    mols = {n: s.mol for n, s in specs.items()}
    rd = {n: mlpmod.rdkit_properties(m) for n, m in mols.items()}
    df = properties.load_properties(cfg, rd, mols=mols)
    row = df.iloc[0]
    assert row["pKa_source"] == "pkasso:unipka"
    assert properties.parse_pka_list(row["pKa_acidic"]) == [10.0]
    assert properties.parse_pka_list(row["pKa_basic"]) == [4.6, 12.0]
    table = pd.read_csv(tmp_path / "runs" / "pkasso_macro_pkas.csv")
    assert set(table["model"]) == {"unipka"} and len(table) == 3
    assert table["versions"].iloc[0] == "pKasso 9.9 (unipka)"


def test_a_failing_prediction_leaves_the_cell_blank_not_smarts(make_cfg, monkeypatch):
    def boom(mol, **kw):
        raise PK.PkassoError("no model")

    monkeypatch.setattr(PK, "predict", boom)
    cfg = make_cfg(**{"figures.pka_source": "pkasso"})
    specs = M.load_molecules(cfg)
    mols = {n: s.mol for n, s in specs.items()}
    rd = {n: mlpmod.rdkit_properties(m) for n, m in mols.items()}
    df = properties.load_properties(cfg, rd, mols=mols)
    assert df.iloc[0]["pKa_source"] == "none"
    assert properties.parse_pka_list(df.iloc[0]["pKa_basic"]) == []


def _three_molecule_cfg(make_cfg):
    cfg = make_cfg(**{"figures.pka_source": "pkasso",
                      "molecules.definitions": {"A": "Nc1ccccc1", "B": "Oc1ccccc1",
                                                "C": "OC(=O)c1ccccc1"}})
    specs = M.load_molecules(cfg)
    mols = {n: s.mol for n, s in specs.items()}
    rd = {n: mlpmod.rdkit_properties(m) for n, m in mols.items()}
    return cfg, mols, rd


def test_a_failed_download_is_not_retried_for_every_molecule(make_cfg, monkeypatch):
    calls = []

    def boom(mol, **kw):
        calls.append(1)
        raise PK.PkassoError("Connection broken")

    monkeypatch.setattr(PK, "predict", boom)
    monkeypatch.setattr(PK, "checkpoint_cached", lambda model, model_dir=None: False)
    cfg, mols, rd = _three_molecule_cfg(make_cfg)
    df = properties.load_properties(cfg, rd, mols=mols)
    assert len(calls) == 1                      # each retry would restart a 570 MB download
    assert set(df["pKa_source"]) == {"none"}


def test_other_failures_do_not_stop_the_remaining_molecules(make_cfg, monkeypatch):
    calls = []

    def boom(mol, **kw):
        calls.append(1)
        raise PK.PkassoError("could not parse")

    monkeypatch.setattr(PK, "predict", boom)
    monkeypatch.setattr(PK, "checkpoint_cached", lambda model, model_dir=None: True)
    cfg, mols, rd = _three_molecule_cfg(make_cfg)
    properties.load_properties(cfg, rd, mols=mols)
    assert len(calls) == 3


# -------------------------------------------------------------------- the real model
@pytest.mark.skipif(not PK.status("molgpka")[0], reason="pkasso is not installed or does not start")
def test_molgpka_gives_a_sensible_pka_for_acetic_acid():
    out = PK.predict(_mol_with_hs("CC(=O)O"), model="molgpka")
    assert len(out["pKa_acidic"]) == 1 and out["pKa_basic"] == []
    assert 3.5 < out["pKa_acidic"][0] < 5.5


# ---------------------------------------------------------------- dft install-pkasso
def test_the_install_plan_puts_cpu_pytorch_before_pkasso_on_linux(tmp_path):
    cmds = PK.install_commands(tmp_path / "env", platform="linux")
    flat = [" ".join(c) for c in cmds]
    torch_i = next(i for i, c in enumerate(flat) if " torch " in c + " ")
    pkasso_i = next(i for i, c in enumerate(flat) if "pkasso unipkainfer" in c)
    assert torch_i < pkasso_i and PK.TORCH_CPU_INDEX in flat[torch_i]
    assert flat[0].split()[1:3] == ["-m", "venv"]


def test_the_install_plan_skips_the_cpu_index_on_macos_and_with_cuda(tmp_path):
    for kwargs in ({"platform": "darwin"}, {"platform": "linux", "cuda": True}):
        flat = [" ".join(c) for c in PK.install_commands(tmp_path / "env", **kwargs)]
        assert not any(PK.TORCH_CPU_INDEX in c for c in flat)
        assert any("pkasso unipkainfer" in c for c in flat)


def test_the_windows_plan_uses_the_scripts_folder(tmp_path):
    cmds = PK.install_commands(tmp_path / "env", platform="win32")
    assert "Scripts" in cmds[1][0]


def test_executable_falls_back_to_the_remembered_then_the_managed_environment(
        monkeypatch, tmp_path):
    from dftfig import discover

    monkeypatch.setattr(PK.shutil, "which", lambda name: None)
    monkeypatch.setattr(PK.sys, "executable", str(tmp_path / "nowhere" / "python"))
    remembered = tmp_path / "remembered" / "pkasso"
    remembered.parent.mkdir()
    remembered.write_text("")
    monkeypatch.setattr(discover, "_remembered", lambda: {"pkasso_path": str(remembered)})
    assert PK.executable() == str(remembered)

    monkeypatch.setattr(discover, "_remembered", lambda: {})
    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "data"))
    monkeypatch.setattr(PK.sys, "platform", "linux")
    assert PK.executable() is None
    managed = PK._env_exe(PK.managed_env_dir())
    managed.parent.mkdir(parents=True)
    managed.write_text("")
    assert PK.executable() == str(managed)


def _fake_install(monkeypatch, tmp_path, fail_on=None):
    from dftfig import discover

    monkeypatch.setenv("XDG_DATA_HOME", str(tmp_path / "data"))
    monkeypatch.setattr(PK.sys, "platform", "linux")
    ran, remembered = [], {}

    def fake_run(cmd, *a, **k):
        ran.append(cmd)
        if fail_on and fail_on in " ".join(cmd):
            return type("R", (), {"returncode": 1})()
        if cmd[1:3] == ["-m", "venv"]:                       # the venv step creates the command
            exe = PK._env_exe(PK.managed_env_dir())
            exe.parent.mkdir(parents=True)
            exe.write_text("")
        return type("R", (), {"returncode": 0})()

    monkeypatch.setattr(PK.subprocess, "run", fake_run)
    monkeypatch.setattr(PK, "status", lambda model="unipka": (True, "pKasso ok"))
    monkeypatch.setattr(PK, "checkpoint_cached", lambda model, model_dir=None: True)
    monkeypatch.setattr(discover, "remember", lambda key, value: remembered.update({key: value}))
    return ran, remembered


def test_install_builds_the_environment_and_remembers_the_command(monkeypatch, tmp_path):
    ran, remembered = _fake_install(monkeypatch, tmp_path)
    assert PK.install() == 0
    assert [c[1:3] for c in ran][0] == ["-m", "venv"]
    assert remembered["pkasso_path"] == str(PK._env_exe(PK.managed_env_dir()))


def test_install_stops_and_says_so_when_a_step_fails(monkeypatch, tmp_path):
    ran, remembered = _fake_install(monkeypatch, tmp_path, fail_on="pkasso unipkainfer")
    assert PK.install() == 1
    assert "pkasso_path" not in remembered


def test_install_does_not_rebuild_an_existing_environment(monkeypatch, tmp_path):
    ran, _ = _fake_install(monkeypatch, tmp_path)
    PK.install()
    ran.clear()
    assert PK.install() == 0
    assert ran == []


def test_the_cli_routes_install_pkasso_with_its_flags(monkeypatch):
    from dftfig import cli

    seen = {}
    monkeypatch.setattr(PK, "install", lambda cuda=False, checkpoint=True:
                        seen.update(cuda=cuda, checkpoint=checkpoint) or 0)
    assert cli.main(["install-pkasso", "--cuda", "--no-checkpoint"]) == 0
    assert seen == {"cuda": True, "checkpoint": False}
