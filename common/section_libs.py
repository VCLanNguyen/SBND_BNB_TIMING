"""Imports across sections: another section's `lib/` on `sys.path`, imported flat as in that section's own notebooks.

Module names are unique over every `lib/`, `common/` and the repo root, so the order of the lib folders on `sys.path` does not matter; the lib is
put before site-packages so an installed package of the same name cannot shadow it.
"""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def _in_repo(p):
    a = Path(os.path.abspath(p or '.'))
    return a == ROOT or ROOT in a.parents


def add(section):
    """`<repo>/<section>/lib` on `sys.path` right after the leading repo entries (a notebook's `..`, `lib`), once → the lib path."""
    lib = str(ROOT / section / 'lib')
    sys.path[:] = [p for p in sys.path if os.path.abspath(p or '.') != lib]
    i = 0
    while i < len(sys.path) and _in_repo(sys.path[i]):
        i += 1
    sys.path.insert(i, lib)
    return lib
