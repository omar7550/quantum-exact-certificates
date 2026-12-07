#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
echo "[1/2] Python version:"
python3 --version

echo "[2/2] Running zero-float exact verification of K_G(3) < 1.4503918 and K_G(3) < 1.4505072..."
PYTHONPATH=src python3 scripts/certify_kg3_upper.py --check
