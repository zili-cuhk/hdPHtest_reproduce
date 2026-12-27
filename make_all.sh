#!/bin/sh
# makes all figures and tables of the paper from the stored numbers
cd "$(dirname "$0")" || exit 1
for f in Figure*/make.py Table*/make.py; do python3 "$f" || echo "FAILED: $f"; done
