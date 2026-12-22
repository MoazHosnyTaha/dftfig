import pytest


def _write(tmp_path, kw_in, kw_out):
    inp = tmp_path / "j.inp"
    out = tmp_path / "j.out"
    inp.write_text(f"{kw_in}\n*xyz 0 1\nH 0 0 0\n*\n")
    out.write_text("INPUT FILE\n|  1> " + kw_out + "\n|  2> *xyz 0 1\n\n"
                   "****ORCA TERMINATED NORMALLY****\nTOTAL RUN TIME: 0 sec\n")
    return inp, out


def test_an_unchanged_keyword_line_still_resumes(tmp_path):
    from dftfig.runner import _keywords_changed
    inp, out = _write(tmp_path, "! B3LYP def2-SVP Opt", "! B3LYP def2-SVP Opt")
    assert _keywords_changed(inp, out) is None


def test_whitespace_alone_does_not_force_a_recompute(tmp_path):
    from dftfig.runner import _keywords_changed
    inp, out = _write(tmp_path, "!  B3LYP   def2-SVP  Opt", "! B3LYP def2-SVP Opt")
    assert _keywords_changed(inp, out) is None


def test_a_changed_functional_is_detected(tmp_path):
    """Changing property.functional_sp must recompute, not reuse the old numbers."""
    from dftfig.runner import _keywords_changed
    inp, out = _write(tmp_path, "! wB97X-D4 def2-TZVP SP", "! B3LYP def2-TZVP SP")
    changed = _keywords_changed(inp, out)
    assert changed is not None
    assert changed[0].startswith("! B3LYP") and changed[1].startswith("! wB97X-D4")


def test_an_output_with_no_echo_is_left_alone(tmp_path):
    """Never force a recompute on evidence we do not have."""
    from dftfig.runner import _keyword_line_of, _keywords_changed
    inp = tmp_path / "j.inp"
    inp.write_text("! B3LYP def2-SVP Opt\n*xyz 0 1\nH 0 0 0\n*\n")
    out = tmp_path / "j.out"
    out.write_text("****ORCA TERMINATED NORMALLY****\n")
    assert _keyword_line_of(out) is None
    assert _keywords_changed(inp, out) is None


@pytest.mark.parametrize("old, new", [
    (["NSOLV 3"], ["NSOLV 6"]),
    (["NSOLV 3"], ["NSOLV 3", "RANDOMSOLV TRUE"]),
], ids=["solvent_count", "randomized"])
def test_a_changed_solvator_block_is_detected(tmp_path, old, new):
    """A different number of solvent molecules must not reuse the old cluster."""
    from dftfig.runner import _keywords_changed

    def block(lines):
        return ["%SOLVATOR", *[f"  {x}" for x in lines], "END"]
    inp, out = tmp_path / "s.inp", tmp_path / "s.out"
    inp.write_text("\n".join(["! XTB ALPB(DMSO)", *block(new), "* xyzfile 0 1 a.xyz", ""]))
    echo = "".join(f"|{i:3d}> {line}\n" for i, line in
                   enumerate(["! XTB ALPB(DMSO)", *block(old), "* xyzfile 0 1 a.xyz"], 1))
    out.write_text("INPUT FILE\n" + echo + "  ****END OF INPUT****\n")
    assert _keywords_changed(inp, out) is not None
    inp.write_text("\n".join(["! XTB ALPB(DMSO)", *block(old), "* xyzfile 0 1 a.xyz", ""]))
    assert _keywords_changed(inp, out) is None


def _echo_out(lines):
    echo = "".join(f"|{i:3d}> {line}\n" for i, line in enumerate(lines, 1))
    return "INPUT FILE\n" + echo + "  ****END OF INPUT****\n****ORCA TERMINATED NORMALLY****\n"


def test_stability_check_toggle_invalidates_unchecked_output(tmp_path):
    from dftfig.runner import _keywords_changed

    inp, out = tmp_path / "m_sp.inp", tmp_path / "m_sp.out"
    out.write_text(_echo_out(["! wB97X-D4 def2-TZVP SP UKS", "* xyzfile 0 2 m.xyz"]))
    inp.write_text("! wB97X-D4 def2-TZVP SP UKS\n%scf\n  StabPerform true\nend\n* xyzfile 0 2 m.xyz\n")
    changed = _keywords_changed(inp, out)
    assert changed is not None and "%scf" in changed[1]


def test_dropped_stability_output_is_reused_without_looping(tmp_path):
    from dftfig import descriptors as D
    from dftfig.runner import STABILITY_MARK, _keywords_changed

    inp, out = tmp_path / "m_sp.inp", tmp_path / "m_sp.out"
    # Output produced after _drop_stability() stripped StabPerform and added STABILITY_MARK.
    out.write_text(_echo_out([
        f"{STABILITY_MARK} after: Stability equations did not converge",
        "! wB97X-D4 def2-TZVP SP UKS",
        "* xyzfile 0 2 m.xyz",
    ]))
    # Next run's stage_sp rewrites .inp with StabPerform true again.
    inp.write_text("! wB97X-D4 def2-TZVP SP UKS\n%scf\n  StabPerform true\nend\n* xyzfile 0 2 m.xyz\n")
    assert _keywords_changed(inp, out) is None

    # The stability-skipped warning in descriptors still fires from the echoed output even
    # though .inp was overwritten without STABILITY_MARK.
    notes = D._open_shell_and_ecp(out, {})
    assert any("stability analysis failed" in n for n in notes)

    # A different %scf option (not StabPerform) or a %basis change STILL invalidates.
    inp.write_text("! wB97X-D4 def2-TZVP SP UKS\n%scf\n  MaxIter 300\n  StabPerform true\nend\n* xyzfile 0 2 m.xyz\n")
    assert _keywords_changed(inp, out) is not None


def test_changed_multiline_basis_block_is_detected(tmp_path):
    from dftfig.runner import _keywords_changed

    old_lines = [
        "! PBE0 pcSseg-2 SP",
        "%basis",
        '  NewGTO Br "def2-TZVP" end',
        '  NewGTO I "def2-TZVP" end',
        '  NewECP I "def2-ECP" end',
        "end",
        "* xyzfile 0 1 a.xyz",
    ]
    new_lines = [
        "! PBE0 pcSseg-2 SP",
        "%basis",
        '  NewGTO Br "def2-TZVP" end',
        '  NewGTO I "def2-QZVP" end',
        '  NewECP I "def2-ECP" end',
        "end",
        "* xyzfile 0 1 a.xyz",
    ]
    inp, out = tmp_path / "b.inp", tmp_path / "b.out"
    out.write_text(_echo_out(old_lines))
    inp.write_text("\n".join(new_lines) + "\n")
    changed = _keywords_changed(inp, out)
    assert changed is not None and "def2-QZVP" in changed[1]
    inp.write_text("\n".join(old_lines) + "\n")
    assert _keywords_changed(inp, out) is None


def test_solute_sha256_mismatch_in_solvator_echo(tmp_path):
    from dftfig.runner import _keywords_changed

    inp, out = tmp_path / "s.inp", tmp_path / "s.out"
    base_old = ["! XTB ALPB(dmso)", "# dftfig: solute_sha256 aaaa1111bbbb2222",
                "%SOLVATOR", "  NSOLV 4", "END", "* xyzfile 0 1 a.xyz"]
    base_new = ["! XTB ALPB(dmso)", "# dftfig: solute_sha256 cccc3333dddd4444",
                "%SOLVATOR", "  NSOLV 4", "END", "* xyzfile 0 1 a.xyz"]
    out.write_text(_echo_out(base_old))
    inp.write_text("\n".join(base_new) + "\n")
    changed = _keywords_changed(inp, out)
    assert changed is not None and "solute_sha256" in changed[0]

    # Legacy v1.1.0 output with no solute_sha256 comment is not falsely invalidated by runner alone.
    legacy = ["! XTB ALPB(dmso)", "%SOLVATOR", "  NSOLV 4", "END", "* xyzfile 0 1 a.xyz"]
    out.write_text(_echo_out(legacy))
    assert _keywords_changed(inp, out) is None
