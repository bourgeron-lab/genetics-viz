"""Shared fixtures: synthetic data, an application config, and a clean global state.

Most of the app keeps module-level state (the loaded config, the data store
registry, file caches keyed on stat, the GeneTrek snapshot and gene scorers). Without the
autouse reset below, tests would pass or fail depending on their order.
"""

import hashlib
from pathlib import Path
from typing import Iterator

import pytest
import yaml

import datagen
from genetics_viz import config_model
from genetics_viz.utils import (
    cohort_svs,
    ancestry,
    change_monitor,
    cnv_coverage,
    cohort_state,
    data,
    denovo,
    family_status,
    freq,
    pedigree_consistency,
    gene_index,
    gene_scoring,
    genome_qc,
    genetrek,
    ghfc_ngs_docs,
    login_throttle,
    mei,
    mito,
    pipeline_params,
    report_summaries,
    roh,
    sample_counts,
    sample_qc,
    sample_qc_acks,
    search_rows,
    user_preferences,
    str_eh,
    sharding,
    upd_calls,
    vedette,
)

#: Test accounts: username -> (password, role). Test values only.
USERS = {
    "admin": ("admin-pw", "administrator"),
    "curator": ("curator-pw", "curator"),
    "reader": ("reader-pw", "reader"),
    "student": ("student-pw", "student"),
}


def _reset_globals() -> None:
    config_model._app_config = None
    data.init_all_data_stores([])
    ancestry.clear_reference_cache()
    roh.clear_reference_cache()
    str_eh.clear_eh_cache()
    cnv_coverage.clear_cnv_cache()
    sample_counts.clear_sample_count_cache()
    sample_qc.clear_qc_cache()
    genome_qc.clear_gqc_cache()
    sample_qc_acks.clear_ack_cache()
    report_summaries.clear_summary_cache()
    family_status.clear_status_cache()
    pedigree_consistency.clear_consistency_cache()
    cohort_state.clear_state_cache()
    cohort_state.clear_sha_cache()
    pipeline_params.clear_params_cache()
    ghfc_ngs_docs.clear_doc_cache()
    sharding.clear_sharding_cache()
    genetrek.clear_genetrek_cache()
    user_preferences.clear_preferences_cache()
    gene_scoring.clear_scorer_cache()
    gene_index.clear_gene_index()
    login_throttle.clear_login_throttle()
    vedette.clear_vedette_cache()
    cohort_svs.clear_cache()
    upd_calls.clear_upd_cache()
    denovo.clear_denovo_cache()
    freq.clear_freq_cache()
    mito.clear_mito_cache()
    mei.clear_mei_cache()
    search_rows.clear_source_cache()
    change_monitor._change_callbacks.clear()


@pytest.fixture(autouse=True)
def clean_globals() -> Iterator[None]:
    _reset_globals()
    yield
    _reset_globals()


@pytest.fixture(autouse=True)
def gene_index_in_process(monkeypatch: pytest.MonkeyPatch) -> None:
    """Build the gene index in the test process: a process per table costs seconds.

    ``test_gene_index`` covers the separate-process build on its own.
    """
    monkeypatch.setenv("GENETICS_VIZ_GENE_INDEX_IN_PROCESS", "1")


@pytest.fixture(autouse=True)
def no_network(monkeypatch: pytest.MonkeyPatch) -> None:
    """Fail loudly on any real network access (ghfc-ngs docs, GeneTrek).

    ``urllib.request`` is one shared module, so this patch covers every caller.
    """

    def refuse(*args, **kwargs):
        raise AssertionError("network access attempted in a test")

    monkeypatch.setattr(ghfc_ngs_docs.urllib.request, "urlopen", refuse)


@pytest.fixture
def data_dir(tmp_path: Path) -> Path:
    """A synthetic data directory (see datagen.py)."""
    return datagen.build_data_dir(tmp_path)


@pytest.fixture
def reference_root(tmp_path: Path) -> Path:
    """A synthetic reference bundle root holding ``v1.1.0/bundle``."""
    return datagen.build_reference(tmp_path / "references")


@pytest.fixture
def genetrek_cache(tmp_path: Path) -> Path:
    """A GeneTrek snapshot cache, as the app leaves it after a download."""
    return datagen.build_genetrek_cache(tmp_path / "genetrek-cache")


@pytest.fixture
def snapshot(genetrek_cache: Path) -> genetrek.GenetrekSnapshot:
    """The synthetic GeneTrek snapshot, installed as the app's current one."""
    import polars as pl

    snap = genetrek.build_snapshot(
        pl.read_parquet(genetrek_cache / f"{datagen.GENETREK_RELEASE}.parquet"),
        datagen.GENETREK_FIELDS,
        release=datagen.GENETREK_RELEASE,
    )
    genetrek.set_snapshot(snap)
    return snap


@pytest.fixture
def config_file(
    tmp_path: Path, data_dir: Path, reference_root: Path, genetrek_cache: Path
) -> Path:
    """An application YAML config over the synthetic data and reference."""
    path = tmp_path / "genetics_viz.yaml"
    path.write_text(
        yaml.safe_dump(
            {
                "data_directories": [
                    {"path": str(data_dir), "description": "synthetic", "default": True}
                ],
                "user_list": [
                    {
                        "username": name,
                        "password": hashlib.sha512(pw.encode()).hexdigest(),
                        "role": role,
                    }
                    for name, (pw, role) in USERS.items()
                ],
                "storage_secret": "test-storage-secret",
                "poll_interval": 3600,
                "ancestry_reference_dir": str(reference_root),
                "reference_fasta": str(datagen.cram_reference(data_dir.parent)),
                # Never reached: the network is refused in tests, so the app
                # runs on the cache, as it would offline.
                "genetrek_url": "http://genetrek.test/",
                "genetrek_cache_dir": str(genetrek_cache),
            }
        )
    )
    return path


@pytest.fixture
def app_config(config_file: Path) -> config_model.AppConfig:
    """Load the config into ``config_model``'s singleton, as the app does."""
    return config_model.load_config(config_file)


# ---------------------------------------------------------------------------
# Simulated browser (NiceGUI user simulation)
# ---------------------------------------------------------------------------

UI_MAIN = Path(__file__).parent / "ui" / "app_main.py"


@pytest.fixture
async def user(
    config_file: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, caplog
):
    """A simulated user on a freshly booted app over the synthetic data.

    Fails the test on any ERROR log: NiceGUI reports exceptions raised in event
    handlers and timers that way, so a lazy tab that crashes while loading
    fails here even though no exception reaches the test.
    """
    from nicegui.storage import Storage
    from nicegui.testing import user_simulation

    monkeypatch.setenv("GENETICS_VIZ_TEST_CONFIG", str(config_file))
    # NiceGUI's reset deletes Storage.path, which defaults to the real ./.nicegui.
    monkeypatch.setattr(Storage, "path", tmp_path / ".nicegui")
    async with user_simulation(main_file=UI_MAIN) as simulated:
        yield simulated
    errors = [r for r in caplog.get_records("call") if r.levelname == "ERROR"]
    assert not errors, "\n".join(r.getMessage() for r in errors)
