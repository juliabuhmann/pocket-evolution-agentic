#!/usr/bin/env bash
# Install the tool environments used by this project (rerunnable / idempotent).
#
#   bash scripts/install_envs.sh [ancestra|pocketcompare|all]   (default: all)
#
# Environments created (all under conda_envs/, git-ignored):
#   conda_envs/ancestra       conda prefix env: Ancestra (repos/ancestra-mvp-ai, editable) + its
#                             external binaries (diamond, mmseqs2, famsa, fasttree, foldseek, pyham),
#                             versions pinned in repos/ancestra-mvp-ai/environment.yml.
#                             Activate:  conda activate "$PWD/conda_envs/ancestra"
#   conda_envs/pocketcompare  uv venv (Python 3.12, the version the tools were developed with):
#                             burrow-pockets (repos/burrow, editable) + pocketcompare[search,test]
#                             (repos/pocketcompare, editable), versions pinned in their pyproject.toml.
#                             Activate:  source conda_envs/pocketcompare/bin/activate
#
# Repos must already be cloned at the pinned commits (scripts/setup_repos.sh).
# Logs go to $LOGDIR (default /tmp/install_envs_logs), never into the repo.
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT=$PWD
WHAT="${1:-all}"
LOGDIR="${LOGDIR:-/tmp/install_envs_logs}"
mkdir -p "$LOGDIR" conda_envs
# The shared default package cache may not be writable from the container; use a local one.
export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-$ROOT/conda_envs/.pkgs}"
PY_PC=3.12   # pocketcompare/burrow pyproject: "developed, frozen and evaluated" on Python 3.12.3

install_ancestra() {
  local P=$ROOT/conda_envs/ancestra
  if [ ! -x "$P/bin/python" ]; then
    echo "[ancestra] creating conda env at $P (log: $LOGDIR/ancestra_env.log)"
    mamba env create -y -p "$P" -f repos/ancestra-mvp-ai/environment.yml >"$LOGDIR/ancestra_env.log" 2>&1
  fi
  "$P/bin/python" -m pip install --no-deps -e repos/ancestra-mvp-ai >"$LOGDIR/ancestra_pip.log" 2>&1
  echo "[ancestra] versions:"
  for b in diamond mmseqs famsa FastTree foldseek; do
    printf '  %-9s ' "$b"; "$P/bin/$b" version 2>/dev/null | head -1 || "$P/bin/$b" 2>&1 | head -1 || echo missing
  done
}

install_pocketcompare() {
  local V=$ROOT/conda_envs/pocketcompare
  [ -x "$V/bin/python" ] || uv venv -q --python "$PY_PC" "$V"
  echo "[pocketcompare] installing burrow + pocketcompare into $V (log: $LOGDIR/pocketcompare_pip.log)"
  # burrow-pockets is not on PyPI: install it from the local clone first, then pocketcompare.
  VIRTUAL_ENV=$V uv pip install --python "$V/bin/python" \
      -e "repos/burrow[test]" -e "repos/pocketcompare[search,test]" >"$LOGDIR/pocketcompare_pip.log" 2>&1
  "$V/bin/pocketcompare" --help | head -3
}

case "$WHAT" in
  ancestra) install_ancestra ;;
  pocketcompare) install_pocketcompare ;;
  all) install_ancestra; install_pocketcompare ;;
  *) echo "usage: $0 [ancestra|pocketcompare|all]" >&2; exit 2 ;;
esac
echo "done ($WHAT)"
