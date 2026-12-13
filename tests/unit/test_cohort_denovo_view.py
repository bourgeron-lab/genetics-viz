"""The cohort De novo QC tab's view: built from what the load computed once,
it is what a filter change used to recompute from the tables."""

from types import SimpleNamespace

import datagen

from genetics_viz.pages.cohort.components import cohort_denovo_tab as tab
from genetics_viz.utils import denovo


def test_the_view_is_what_a_filter_change_used_to_compute(data_dir):
    datagen.add_denovo_calls(data_dir)
    cohort = SimpleNamespace(name="DEMO", path=data_dir / "cohorts" / "DEMO")
    loaded = tab._load(cohort, data_dir, None)
    data = loaded["data"]
    every = {(c["FID"], c["child"]) for c in loaded["children"]}
    assert every and loaded["rows"]
    for keys in (every, set(), {("1001", "S3"), ("NONE", "X")}):
        view = tab._view(loaded, keys, show_curation=True)
        children = denovo.child_rows(data, keys)
        wanted = {(c["FID"], c["child"]) for c in children}
        candidates = [
            r
            for r in data.rows()
            if (str(r.get("family_id")), str(r.get("child"))) in wanted
        ]
        assert view["children"] == children
        assert view["candidates"] == candidates
        assert view["flags"] == denovo.flag_summary(candidates, loaded["curation"])
        issues, table = view["curation"]
        assert table == denovo.strict_vs_curation(candidates, loaded["curation"])
    # A reader gets no curation
    assert tab._view(loaded, every, show_curation=False)["curation"] is None
