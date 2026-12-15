"""Load params.yaml and hand out values by dotted path.

    from sims.common.params import P, meta
    g = P("environment.gravity")          # -> 9.776
    meta("environment.gravity")["status"] # -> "confirmed"

Every physical number in the sims comes through P(); nothing is typed into the code.
"""
from functools import lru_cache
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
PARAMS_FILE = ROOT / "params.yaml"


@lru_cache(maxsize=1)
def _load():
    with open(PARAMS_FILE) as f:
        return yaml.safe_load(f)


def meta(path):
    """Return the whole entry {value, unit, source, status, ...} for a dotted path."""
    node = _load()
    for key in path.split("."):
        node = node[key]
    if not isinstance(node, dict) or "value" not in node:
        raise KeyError(f"{path} is not a parameter leaf")
    return node


def P(path):
    """Return just the value of a parameter."""
    return meta(path)["value"]


def sweep(path):
    """Return the [low, high] sweep range of a parameter (KeyError if it has none)."""
    return meta(path)["sweep"]


def gf_to_newton(gf):
    """Gram-force to newtons. 1 gf is defined with standard gravity, not local gravity."""
    return gf * 1e-3 * P("environment.standard_gravity")


def all_leaves():
    """Yield (dotted_path, entry) for every parameter, used by the params test."""
    def walk(node, prefix):
        if isinstance(node, dict) and "value" in node:
            yield prefix, node
        elif isinstance(node, dict):
            for k, v in node.items():
                yield from walk(v, f"{prefix}.{k}" if prefix else k)
    yield from walk(_load(), "")
