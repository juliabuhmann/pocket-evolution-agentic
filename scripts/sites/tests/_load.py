"""Import helper: load numbered pipeline scripts (e.g. 02_build_sites.py) as modules."""
import importlib.util
import os
import sys

SITES = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, SITES)


def load(name: str):
    spec = importlib.util.spec_from_file_location(name.replace(".py", ""), os.path.join(SITES, name))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
