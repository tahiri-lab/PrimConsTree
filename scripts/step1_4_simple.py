#!/usr/bin/env python3
"""
STEP 1.4 (SIMPLIFIED): Extract trees from VertLife NEXUS files and select 5 base trees per taxonomy.

This version:
- Parses NEXUS files directly (no external dependencies)
- Selects 5 representative trees by index (evenly-spaced)
- Outputs clean .nwk files ready for Step 2

USAGE:
    python3 step1_4_simple.py <vertlife_dir> <output_base_trees_dir>

Example:
    python3 step1_4_simple.py \
        /Users/analaurachenowethgalaz/Documents/PrimConsTree/datasets/biological/vertlife \
        /Users/analaurachenowethgalaz/Documents/PrimConsTree/outputs/phase1_base_trees
"""

import os
import re
import sys
import json
from pathlib import Path


def parse_nexus_file(filepath):
    """
    Parse a NEXUS file and extract all trees.
    Returns a dict of {tree_name: newick_string}
    """
    trees = {}
    with open(filepath, 'r') as f:
        content = f.read()
    
    # Extract TREES block
    trees_block_match = re.search(r'BEGIN TREES;(.*?)END;', content, re.DOTALL | re.IGNORECASE)
    if not trees_block_match:
        print(f"  ✗ No TREES block found in {filepath}")
        return trees
    
    trees_block = trees_block_match.group(1)
    
    # Extract each TREE line: TREE treename = newick;
    tree_pattern = r'TREE\s+(\w+)\s*=\s*([^;]+);'
    for match in re.finditer(tree_pattern, trees_block, re.IGNORECASE):
        tree_name = match.group(1)
        newick = match.group(2).strip()
        trees[tree_name] = newick
    
    return trees


def extract_trees_to_files(taxonomy_name, nexus_file, output_dir):
    """
    Extract all trees from NEXUS file and save as individual .nwk files.
    Returns list of output file paths (sorted by tree number).
    """
    print(f"\n  📂 Parsing {nexus_file.name}...")
    
    # Create output directory
    os.makedirs(output_dir, exist_ok=True)
    
    # Parse NEXUS
    trees = parse_nexus_file(str(nexus_file))
    print(f"     ✓ Extracted {len(trees)} trees")
    
    # Write individual tree files
    tree_files = []
    for tree_name in sorted(trees.keys(), key=lambda x: int(re.search(r'\d+', x).group() if re.search(r'\d+', x) else 0)):
        newick = trees[tree_name]
        output_file = os.path.join(output_dir, f"{tree_name}.nwk")
        with open(output_file, 'w') as f:
            if not newick.endswith(';'):
                newick += ';'
            f.write(newick + '\n')
        tree_files.append(output_file)
    
    return sorted(tree_files)


def select_representative_trees(tree_files, n_select=5):
    """
    Select n_select representative trees by evenly-spaced indices.
    """
    n_total = len(tree_files)
    
    if n_total <= n_select:
        # If we have fewer trees than requested, just use all
        indices = list(range(n_total))
    else:
        # Evenly space: select indices 0, 1/4, 1/2, 3/4, max
        indices = [int(i * (n_total - 1) / (n_select - 1)) for i in range(n_select)]
    
    selected_files = [tree_files[i] for i in indices]
    return selected_files, indices


def save_base_trees(taxonomy_name, selected_files, output_base_dir):
    """
    Copy selected trees to base_trees directory with clean naming.
    """
    output_dir = os.path.join(output_base_dir, taxonomy_name)
    os.makedirs(output_dir, exist_ok=True)
    
    file_mapping = {}
    for i, src_file in enumerate(selected_files, 1):
        with open(src_file, 'r') as f:
            newick = f.read()
        
        dst_file = os.path.join(output_dir, f"base_{i}.nwk")
        with open(dst_file, 'w') as f:
            f.write(newick)
        
        file_mapping[f"base_{i}"] = os.path.basename(src_file)
    
    return output_dir, file_mapping


def main():
    # Get input/output directories from command line or use defaults
    if len(sys.argv) >= 2:
        vertlife_dir = Path(sys.argv[1])
    else:
        # Default path
        vertlife_dir = Path('/datasets/biological/vertlife')
    
    if len(sys.argv) >= 3:
        output_base_dir = Path(sys.argv[2])
    else:
        # Default path
        output_base_dir = Path('/outputs/phase1_base_trees')
    
    if not vertlife_dir.exists():
        print(f"\n❌ VertLife directory not found: {vertlife_dir}")
        print(f"   Usage: python3 {sys.argv[0]} <vertlife_dir> <output_dir>")
        sys.exit(1)
    
    print(f"\n{'='*80}")
    print(f"STEP 1.4: Extract & Select Base Trees from VertLife Downloads")
    print(f"{'='*80}")
    print(f"\nInput:  {vertlife_dir}")
    print(f"Output: {output_base_dir}\n")
    
    # Create output directory
    os.makedirs(output_base_dir, exist_ok=True)
    
    # Configuration for each taxonomy
    taxonomies = {
        'Amphibians': 'AMPHIBIANS/output.nex',
        'Birds': 'BIRDS/output.nex',
        'Mammals': 'MAMMALS/output.nex',
        'Sharks': 'SHARKS/output.nex',
    }
    
    # Process each taxonomy
    summary = {}
    
    for tax_name, rel_path in taxonomies.items():
        print(f"{'─'*80}")
        print(f"Processing: {tax_name}")
        print(f"{'─'*80}")
        
        nexus_file = vertlife_dir / rel_path
        
        if not nexus_file.exists():
            print(f"  ✗ File not found: {nexus_file}")
            continue
        
        # Create temp directory for extracted trees
        temp_extract_dir = os.path.join(output_base_dir, f"_temp_{tax_name}")
        
        # Extract all trees to individual files
        tree_files = extract_trees_to_files(tax_name, nexus_file, temp_extract_dir)
        
        # Select 5 representative trees
        selected_files, selected_indices = select_representative_trees(tree_files, n_select=5)
        print(f"     Selected indices: {selected_indices}")
        
        # Save base trees with clean names
        base_tree_dir, file_mapping = save_base_trees(tax_name, selected_files, str(output_base_dir))
        print(f"     ✓ Saved 5 base trees to: {os.path.basename(base_tree_dir)}/")
        for clean_name, orig_name in file_mapping.items():
            print(f"       - {clean_name}.nwk (from {orig_name})")
        
        # Clean up temp directory
        import shutil
        shutil.rmtree(temp_extract_dir, ignore_errors=True)
        
        summary[tax_name] = {
            'total_trees_downloaded': len(tree_files),
            'selected_indices': selected_indices,
            'selected_trees': list(file_mapping.values()),
            'base_tree_directory': os.path.join(tax_name),
        }
    
    # Save summary
    print(f"\n{'='*80}")
    print(f"STEP 1.4 COMPLETE")
    print(f"{'='*80}\n")
    
    summary_file = os.path.join(output_base_dir, 'STEP_1_4_SUMMARY.json')
    with open(summary_file, 'w') as f:
        json.dump(summary, f, indent=2)
    
    print(f"📊 Summary:\n")
    for tax_name, info in summary.items():
        print(f"  {tax_name}:")
        print(f"    Total trees downloaded: {info['total_trees_downloaded']}")
        print(f"    Selected indices: {info['selected_indices']}")
        print(f"    Directory: {info['base_tree_directory']}/")
    
    print(f"\n✅ All base trees saved to: {output_base_dir}")
    print(f"✅ Summary saved to: {summary_file}")
    print(f"\n📋 Next Step: Step 2 (Perturbation & Clustering)")
    print(f"   You now have:")
    print(f"   - {len(summary)} taxonomies")
    print(f"   - 5 base trees per taxonomy")
    print(f"   - Total: 20 base trees (ready for perturbation)\n")


if __name__ == '__main__':
    main()