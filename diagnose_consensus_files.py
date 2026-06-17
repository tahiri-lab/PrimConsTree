#!/usr/bin/env python3
"""
Diagnostic: Check which consensus tree files exist
"""

from pathlib import Path
import argparse

def check_consensus_trees(consensus_dir: Path):
    """List all consensus tree files."""
    
    print(f"\n{'='*80}")
    print(f"DIAGNOSTIC: Checking Consensus Tree Files")
    print(f"{'='*80}\n")
    
    print(f"Looking in: {consensus_dir}\n")
    
    if not consensus_dir.exists():
        print(f"❌ Directory doesn't exist: {consensus_dir}")
        return
    
    methods = ["pct_v1", "fdct"]
    taxonomies = ["Amphibians", "Birds", "Mammals", "Sharks"]
    
    for method in methods:
        print(f"\n{'─'*80}")
        print(f"Method: {method}")
        print(f"{'─'*80}\n")
        
        method_dir = consensus_dir / method
        
        if not method_dir.exists():
            print(f"  ❌ Directory doesn't exist: {method_dir}")
            continue
        
        print(f"  ✓ Directory exists: {method_dir}")
        
        for taxonomy in taxonomies:
            tax_dir = method_dir / taxonomy
            
            if not tax_dir.exists():
                print(f"    ⚠️  {taxonomy}: directory not found")
                continue
            
            # Count consensus files
            consensus_files = list(tax_dir.glob("*_consensus.nwk"))
            
            if consensus_files:
                print(f"    ✓ {taxonomy}: {len(consensus_files)} files")
                for f in sorted(consensus_files):
                    size = f.stat().st_size
                    print(f"      - {f.name} ({size} bytes)")
            else:
                print(f"    ❌ {taxonomy}: NO consensus files found!")
    
    print(f"\n{'='*80}\n")

def main():
    parser = argparse.ArgumentParser(
        description="Check which consensus tree files exist"
    )
    parser.add_argument(
        "--consensus-dir",
        default="outputs/phase3_consensus_trees",
        help="Consensus trees directory"
    )
    
    args = parser.parse_args()
    
    consensus_dir = Path(args.consensus_dir)
    check_consensus_trees(consensus_dir)

if __name__ == "__main__":
    main()