#!/usr/bin/env python3
"""
Fix already-saved base_*.nwk files: ensure each ends with a trailing
semicolon, which ete3 requires when reading from disk with format=1.

Run this once on your existing phase1_base_trees directory and then
phase2_simple_clusters.py will be able to load the trees.
"""

import sys
from pathlib import Path

base_dir = Path(sys.argv[1] if len(sys.argv) > 1 else
    '/Users/analaurachenowethgalaz/Documents/PrimConsTreeTry3/outputs/phase1_base_trees')

if not base_dir.exists():
    print(f"❌ Directory not found: {base_dir}")
    sys.exit(1)

checked = 0
fixed = 0
for nwk in sorted(base_dir.rglob('base_*.nwk')):
    checked += 1
    content = nwk.read_text().strip()
    if not content.endswith(';'):
        nwk.write_text(content + ';\n')
        print(f"  ✓ fixed: {nwk.relative_to(base_dir)}")
        fixed += 1

print(f"\nChecked {checked} files, fixed {fixed}.")
if fixed == 0:
    print("All files already terminated correctly. No changes made.")