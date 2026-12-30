#!/bin/sh
set -eu
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 -B -c 'import sys; assert __debug__ and sys.version_info >= (3,10); print(sys.version)'
python3 -B triangle_check.py 64
python3 -B box.py
python3 -B fixed.py
python3 -B local_exact.py
python3 -B margins.py
python3 -B constants.py
python3 -B portable.py
