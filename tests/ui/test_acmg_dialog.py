"""The diagnostic dialog's five tiers and ACMG criteria checklist (#44)."""

from ui_helpers import capture_tables, login

from genetics_viz.components.diagnostic_loader import DIAGNOSTIC_HEADER


async def _open_shank3_dialog(user, monkeypatch, username):
    await login(user, username)
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001")
    await user.should_see("Wombat Configuration: default", retries=30)
    shank3 = next(r for r in tables[0]["rows"] if r["VEP_SYMBOL"] == "SHANK3")
    sent = {k: v for k, v in shank3.items() if not k.startswith("_")}
    with user.client:
        tables[0]["on_row_action"]({"action": "open_diagnostic", "row": sent})
    await user.should_see("Diagnostic Review", retries=30)


async def test_criteria_set_the_class_and_are_saved(user, monkeypatch, data_dir):
    await _open_shank3_dialog(user, monkeypatch, "curator")
    verdict = user.find(marker="diagnostic-verdict").elements.pop()
    assert verdict.value == "uncertain"
    assert list(verdict.options) == [
        "pathogenic", "likely pathogenic", "uncertain", "likely benign", "benign"
    ]  # fmt: skip
    # De novo (confirmed parentage) and absent from gnomAD (proposed at
    # Supporting): 4 + 1 = 5 points, uncertain.
    user.find(marker="acmg-PS2").click()
    user.find(marker="acmg-PM2").click()
    await user.should_see("5 points")
    assert verdict.value == "uncertain"
    # PP3 at Moderate: 7 points, likely pathogenic.
    user.find(marker="acmg-PP3").click()
    await user.should_see(marker="acmg-PP3-strength")
    user.find(marker="acmg-PP3-strength").click()
    user.find(marker="acmg-PP3-Moderate").click()
    await user.should_see("7 points")
    assert verdict.value == "likely pathogenic"
    await user.should_not_see(marker="acmg-override")
    # The curator records pathogenic: an override, said before the save.
    verdict.value = "pathogenic"
    await user.should_see(marker="acmg-override")
    user.find(marker="diagnostic-save").click()
    await user.should_see("Diagnostic saved: Pathogenic", retries=30)

    header, line = (data_dir / "diagnostics" / "snvs.tsv").read_text().splitlines()
    assert header.split("\t") == DIAGNOSTIC_HEADER
    saved = dict(zip(DIAGNOSTIC_HEADER, line.split("\t")))
    assert (saved["Diagnostic"], saved["Criteria"], saved["Points"]) == (
        "pathogenic",
        "PS2;PM2_Supporting;PP3_Moderate",
        "7",
    )
    assert saved["Ruleset"] == "richards2015+tavtigian2020"


async def test_saving_without_criteria_writes_none(user, monkeypatch, data_dir):
    await _open_shank3_dialog(user, monkeypatch, "curator")
    user.find(marker="diagnostic-verdict").elements.pop().value = "likely benign"
    user.find(marker="diagnostic-save").click()
    await user.should_see("Diagnostic saved: Likely benign", retries=30)
    _, line = (data_dir / "diagnostics" / "snvs.tsv").read_text().splitlines()
    saved = dict(zip(DIAGNOSTIC_HEADER, line.split("\t")))
    assert (saved["Diagnostic"], saved["Criteria"], saved["Points"]) == (
        "likely benign",
        "",
        "",
    )


async def test_readers_get_no_checklist(user, monkeypatch):
    await _open_shank3_dialog(user, monkeypatch, "reader")
    await user.should_see("Read-only access")
    await user.should_not_see(marker="acmg-criteria")


async def _open_acmg_dialog(user, monkeypatch, gene):
    """The dialog of a row of the ``with_acmg`` table, which has pywombat's evidence."""
    from ui_helpers import open_tab

    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001")
    await user.should_see("Wombat Configuration: default", retries=30)
    open_tab(user, "wombat-subtabs", "with_acmg")
    await user.should_see("Wombat Configuration: with_acmg", retries=30)
    table = next(t for t in tables if "ACMG" in t["columns"])
    row = next(r for r in table["rows"] if r["VEP_SYMBOL"] == gene)
    sent = {k: v for k, v in row.items() if not k.startswith("_")}
    with user.client:
        table["on_row_action"]({"action": "open_diagnostic", "row": sent})
    await user.should_see("Diagnostic Review", retries=30)
    return table, row


async def test_a_table_without_the_evidence_has_no_acmg_column(user, monkeypatch):
    await login(user, "curator")
    tables = capture_tables(monkeypatch)
    await user.open("/cohort/DEMO/family/1001")
    await user.should_see("Wombat Configuration: default", retries=30)
    assert "ACMG" not in tables[0]["columns"]


async def test_computed_criteria_come_ticked_and_are_saved(user, monkeypatch, data_dir):
    table, row = await _open_acmg_dialog(user, monkeypatch, "SHANK3")
    assert [b["label"] for b in row["AcmgBadges"]] == [
        "PM2_Supporting",
        "PP3_Moderate",
        "PS2?",
    ]
    # The pipeline's PP3 is ticked at its strength, and PM2 for a variant
    # absent from gnomAD; the de novo call, not validated, is pointed at:
    # 2 + 1 = 3 points, uncertain.
    await user.should_see(marker="acmg-computed")
    await user.should_see("3 points")
    await user.should_see(marker="acmg-PP3-strength")
    assert len(user.find(marker="acmg-hint").elements) == 1
    assert user.find(marker="diagnostic-verdict").elements.pop().value == "uncertain"
    # The curator applies the de novo criterion: 4 + 3 = 7, likely pathogenic
    user.find(marker="acmg-PS2").click()
    await user.should_see("7 points")
    user.find(marker="diagnostic-save").click()
    await user.should_see("Diagnostic saved: Likely pathogenic")
    lines = (data_dir / "diagnostics" / "snvs.tsv").read_text().splitlines()
    saved = dict(zip(DIAGNOSTIC_HEADER, lines[-1].split("\t")))
    assert saved["Diagnostic"] == "likely pathogenic"
    assert saved["Criteria"] == "PS2;PM2_Supporting:computed;PP3_Moderate:computed"
    assert saved["Points"] == "7"


async def test_a_strength_the_curator_changes_is_the_curators(
    user, monkeypatch, data_dir
):
    await _open_acmg_dialog(user, monkeypatch, "SHANK3")
    await user.should_see(marker="acmg-PP3-strength")
    user.find(marker="acmg-PP3-strength").click()
    user.find(marker="acmg-PP3-Supporting").click()
    await user.should_see("2 points")
    user.find(marker="diagnostic-save").click()
    await user.should_see("Diagnostic saved")
    lines = (data_dir / "diagnostics" / "snvs.tsv").read_text().splitlines()
    saved = dict(zip(DIAGNOSTIC_HEADER, lines[-1].split("\t")))
    assert saved["Criteria"] == "PM2_Supporting:computed;PP3"


async def test_a_candidate_is_pointed_at_not_applied(user, monkeypatch):
    table, row = await _open_acmg_dialog(user, monkeypatch, "KIAA1109")
    assert [b["label"] for b in row["AcmgBadges"]] == ["PVS1?", "PM3?"]
    await user.should_see(marker="acmg-computed")
    await user.should_see("No criterion applied")
    assert len(user.find(marker="acmg-hint").elements) == 2


def _validate_shank3_de_novo(data_dir):
    """A curator's validation of the SHANK3 call: present, de novo."""
    from genetics_viz.components.validation_loader import SNV_VALIDATION_HEADER

    path = data_dir / "validations" / "snvs.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    record = ["1001", "chr22:50674000:G:A", "S3", "curator", "de novo", "present",
              "", "0", "2026-12-09T10:00:00"]  # fmt: skip
    header = "" if path.exists() else "\t".join(SNV_VALIDATION_HEADER) + "\n"
    with open(path, "a") as f:
        f.write(header + "\t".join(record) + "\n")


async def test_a_validated_de_novo_call_comes_with_ps2_ticked(
    user, monkeypatch, data_dir
):
    _validate_shank3_de_novo(data_dir)
    table, row = await _open_acmg_dialog(user, monkeypatch, "SHANK3")
    assert [b["label"] for b in row["AcmgBadges"]] == [
        "PS2",
        "PM2_Supporting",
        "PP3_Moderate",
    ]
    # 4 + 1 + 2 = 7 points: likely pathogenic from the start, nothing hinted
    await user.should_see("7 points")
    await user.should_not_see(marker="acmg-hint")
    verdict = user.find(marker="diagnostic-verdict").elements.pop()
    assert verdict.value == "likely pathogenic"


async def test_a_validated_de_novo_call_ticks_ps2_without_pipeline_evidence(
    user, monkeypatch, data_dir
):
    _validate_shank3_de_novo(data_dir)
    await _open_shank3_dialog(user, monkeypatch, "curator")
    await user.should_see(marker="acmg-computed")
    await user.should_see("4 points")
