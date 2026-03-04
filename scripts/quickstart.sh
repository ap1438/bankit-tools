#!/usr/bin/env bash
set -euo pipefail

# One-command local setup for development and CLI usage.
# Usage:
#   ./scripts/quickstart.sh
#   ./scripts/quickstart.sh --dev
#   ./scripts/quickstart.sh --python python3.12 --dev

PYTHON_BIN="python3"
INSTALL_DEV=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --python)
      PYTHON_BIN="$2"
      shift 2
      ;;
    --dev)
      INSTALL_DEV=1
      shift
      ;;
    -h|--help)
      sed -n '1,20p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown argument: $1" >&2
      exit 1
      ;;
  esac
done

"${PYTHON_BIN}" -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip

if [[ ${INSTALL_DEV} -eq 1 ]]; then
  python -m pip install -e '.[dev]'
else
  python -m pip install -e .
fi

echo "Done. Activate with: source .venv/bin/activate"
echo "Run tools: augustus2bankit --help | genbank2bankit --help | validate_bankit --help"
