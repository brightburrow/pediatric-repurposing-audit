#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
export PYTHONHASHSEED=0

echo "=== BrightBurrow Labs Verification Pipeline ==="
echo "1. Verifying pinned data SHA-256 checksums..."
if [ -f SHA256SUMS.txt ]; then
  python3 - << 'EOF'
import hashlib, pathlib, sys
bad = 0
for line in pathlib.Path("SHA256SUMS.txt").read_text().splitlines():
    line = line.strip()
    if not line: continue
    digest, rel = line.split(None, 1)
    p = pathlib.Path(rel)
    if not p.exists():
        print(f"MISSING: {rel}")
        bad += 1
        continue
    actual = hashlib.sha256(p.read_bytes()).hexdigest()
    if actual != digest:
        print(f"MISMATCH: {rel}")
        bad += 1
if bad:
    sys.exit(1)
print("  SHA256SUMS.txt verified OK.")
EOF
fi

echo "2. Recomputing all statistics, regressions, correlations, artifact forensics, 4 figures, and 4-page PDF brief..."
UV_BIN="${UV_BIN:-$(command -v uv || echo "${HOME}/.local/bin/uv")}"
if [ -x "$UV_BIN" ]; then
  "$UV_BIN" run --with pandas --with numpy --with scipy --with statsmodels --with matplotlib python3 scripts/reproduce_all.py
  "$UV_BIN" run --with reportlab --with pillow python3 scripts/build_brief_pdf.py
  "$UV_BIN" run python3 scripts/assert_claims.py
else
  python3 scripts/reproduce_all.py
  python3 scripts/build_brief_pdf.py
  python3 scripts/assert_claims.py
fi

echo "=== VERIFICATION PASSED ==="
