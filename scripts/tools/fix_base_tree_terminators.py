#!/usr/bin/env python3
"""
Fix base tree files to ensure they have proper Newick format.

This script ensures all base_*.nwk files end with a semicolon,
which ete3 requires when reading with format=1.

Usage:
    python scripts/tools/fix_base_tree_terminators.py [--base-dir BASE_DIR]

    If no directory is specified, defaults to outputs/eval_bio/base_trees
"""

import sys
import argparse
from pathlib import Path


def fix_tree_terminators(base_dir: Path, verbose: bool = True) -> tuple:
    """
    Ensure all .nwk files in base_dir end with a semicolon.
    
    Args:
        base_dir: Directory containing base tree files
        verbose: Print progress messages
    
    Returns:
        Tuple of (checked_count, fixed_count)
    """
    if not base_dir.exists():
        raise FileNotFoundError(f"Directory not found: {base_dir}")
    
    checked = 0
    fixed = 0
    
    for nwk in sorted(base_dir.rglob('base_*.nwk')):
        checked += 1
        content = nwk.read_text().strip()
        
        if not content.endswith(';'):
            nwk.write_text(content + ';\n')
            fixed += 1
            if verbose:
                print(f"  Fixed: {nwk.relative_to(base_dir)}")
    
    return checked, fixed


def main():
    """Main entry point."""
    parser = argparse.ArgumentParser(
        description="Fix base tree files to ensure proper Newick format"
    )
    parser.add_argument(
        "--base-dir",
        type=Path,
        default=Path("outputs/eval_bio/base_trees"),
        help="Directory containing base tree files (default: outputs/eval_bio/base_trees)"
    )
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="Suppress verbose output"
    )
    
    args = parser.parse_args()
    
    base_dir = args.base_dir
    
    if not args.quiet:
        print(f"\nFixing base tree terminators")
        print(f"Directory: {base_dir}")
        print(f"{'─'*50}")
    
    try:
        checked, fixed = fix_tree_terminators(base_dir, verbose=not args.quiet)
    except FileNotFoundError as e:
        print(f"Error: {e}")
        sys.exit(1)
    
    if not args.quiet:
        print(f"{'─'*50}")
        print(f"Checked: {checked} files")
        print(f"Fixed: {fixed} files")
        if fixed == 0:
            print("All files already terminated correctly. No changes made.")
        print()
    
    # Return exit code
    return 0


if __name__ == "__main__":
    sys.exit(main())