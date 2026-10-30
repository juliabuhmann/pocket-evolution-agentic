"""Single place where scripts read the locations of external (non-repository) data.

External inputs (the AFDB pocket atlas, AFDB v6 proteome tars, a PDB mirror, AlphaFold3 weights and cached
AF3 MSAs) are not shipped with this repository. Their locations are taken from environment variables, documented
in config/paths.example.env. If config/paths.env exists, its KEY=VALUE lines fill any variable that is not
already set in the environment.

An unset variable does not fail at import time (so toy tests that import shared modules still run); it fails
with a clear message as soon as the path is actually used (os.path.join, open, f-string, str()).
"""
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
ENV_FILE = os.path.join(ROOT, "config", "paths.env")
EXAMPLE = "config/paths.example.env"


def _load_env_file(path=ENV_FILE):
    if not os.path.exists(path):
        return
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#") or "=" not in line:
                continue
            key, val = line.split("=", 1)
            key = key.strip().removeprefix("export ").strip()
            val = val.strip().strip('"').strip("'")
            if key and val and not os.environ.get(key):
                os.environ[key] = val


class MissingPath:
    """Placeholder for an unset path variable; raises a clear error when used as a path or string."""

    def __init__(self, name):
        self.name = name

    def _fail(self, *_a, **_k):
        raise RuntimeError(f"Environment variable {self.name} is not set. "
                           f"Copy {EXAMPLE} to config/paths.env (or export it) and point it at the data.")

    __fspath__ = __str__ = __format__ = __add__ = __radd__ = __truediv__ = _fail

    def __repr__(self):
        return f"MissingPath({self.name!r})"


def env_path(name):
    """Return the value of environment variable `name`, or a MissingPath placeholder if it is unset."""
    _load_env_file()
    val = os.environ.get(name)
    return val if val else MissingPath(name)
