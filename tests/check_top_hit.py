#!/usr/bin/env python3
"""check_top_hit.py RESULTS VARIANT_ID [MIN_ROWS]: the smallest p-value must be VARIANT_ID."""
import sys

with open(sys.argv[1]) as fh:
    header = fh.readline().lstrip("#").split()
    rows = [line.split() for line in fh]
ident, p = header.index("ID"), header.index("P")
best = min((r for r in rows if r[p] != "NA"), key=lambda r: float(r[p]))
print(f"{sys.argv[1]}: {len(rows)} variants, top hit {best[ident]} p={best[p]}")
if best[ident] != sys.argv[2]:
    sys.exit(f"expected top hit {sys.argv[2]}")
if len(sys.argv) > 3 and len(rows) < int(sys.argv[3]):
    sys.exit(f"expected at least {sys.argv[3]} variants")
