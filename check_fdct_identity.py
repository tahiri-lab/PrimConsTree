#!/usr/bin/env python3
"""
Check if fdct consensus files are identical
"""

from pathlib import Path
import hashlib

def check_fdct_files(consensus_dir: Path):
    """Check if fdct consensus files are identical."""
    
    print(f"\n{'='*80}")
    print(f"CHECKING: Are fdct consensus files actually identical?")
    print(f"{'='*80}\n")
    
    methods = ["pct_v1", "fdct"]
    taxonomies = ["Amphibians", "Birds", "Mammals", "Sharks"]
    
    for taxonomy in taxonomies:
        print(f"\n{taxonomy}:")
        print(f"{'-'*60}")
        
        for method in methods:
            tax_dir = consensus_dir / method / taxonomy
            
            if not tax_dir.exists():
                print(f"  {method}: directory not found")
                continue
            
            files = sorted(tax_dir.glob("base_*_consensus.nwk"))
            
            if not files:
                print(f"  {method}: no files found")
                continue
            
            # Compute MD5 hashes
            hashes = {}
            for f in files:
                with open(f, 'rb') as fp:
                    content = fp.read()
                    h = hashlib.md5(content).hexdigest()
                    hashes[f.name] = h
            
            # Check if all hashes are identical
            unique_hashes = set(hashes.values())
            
            if len(unique_hashes) == 1:
                print(f"  {method}: ❌ ALL FILES ARE IDENTICAL (PROBLEM!)")
                print(f"           Hash: {list(unique_hashes)[0]}")
            else:
                print(f"  {method}: ✓ Files are different ({len(unique_hashes)} unique)")
                for fname, h in sorted(hashes.items()):
                    print(f"           {fname}: {h[:8]}...")
    
    print(f"\n{'='*80}\n")

if __name__ == "__main__":
    consensus_dir = Path("outputs/phase3_consensus_trees")
    
    if not consensus_dir.exists():
        print(f"❌ Directory not found: {consensus_dir}")
        print(f"   Make sure you're in the PrimConsTree directory")
        exit(1)
    
    check_fdct_files(consensus_dir)