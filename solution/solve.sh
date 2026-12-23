#!/bin/bash
# Reference solution: installs the program at /app/baseline.py.
set -euo pipefail
APP_DIR="${APP_DIR:-/app}"
cp "$(dirname "$0")/baseline.py" "$APP_DIR/baseline.py"
