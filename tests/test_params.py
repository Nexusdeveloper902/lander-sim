"""Every number in params.yaml carries value, unit, source and status."""
from sims.common.params import all_leaves

ALLOWED = {"confirmed", "estimate", "to-measure", "design-choice"}


def test_every_param_is_documented():
    leaves = list(all_leaves())
    assert len(leaves) > 50
    for path, entry in leaves:
        for key in ("value", "unit", "source", "status"):
            assert key in entry, f"{path} is missing '{key}'"
        assert entry["status"] in ALLOWED, f"{path} has status {entry['status']!r}"
        assert str(entry["source"]).strip(), f"{path} has an empty source"
        if "sweep" in entry:
            lo, hi = entry["sweep"]
            assert lo <= hi, f"{path} sweep is reversed"
