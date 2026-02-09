# 🌳 Noisy Phylogenetic Tree Generator

## 🧭 Overview

This script generates *m* noisy phylogenetic trees from a single reference tree provided in **Newick** format (*m = n_trees*).  
Each output tree is derived from the same leaf set and is modified through controlled perturbations of topology and/or branch lengths.

For each generated tree, the following steps are applied:

1. **📄 Tree duplication**  
   A deep copy of the reference tree is created to ensure all outputs start from the same leaf set.

2. **🔀 Topology perturbation (optional)**  
   One of the following noise models can be applied:
   - **Label swapping (`swap_labels`)**  
     A fraction of leaf labels and their associated pendant branch lengths are swapped.  
     The fraction is controlled by `swap_fraction` (e.g. `0.10` = 10% of leaves).
   - **Nearest Neighbor Interchange (`nni`)**  
     Local NNI moves are applied to slightly modify tree structure.  
     The number of moves can be specified as:
     - an integer (e.g. `10`), or
     - a fraction `< 1.0`, interpreted as a proportion of the number of leaves  
       (e.g. `0.05` ≈ 5% × number of leaves).

3. **📏 Branch-length perturbation (optional)**  
   Branch lengths can be modified using different scaling or jittering strategies  
   (global, edgewise, pendant-only, internal-only, or clade-local).

4. **💾 Output generation**  
   Each noisy tree is written to the specified output directory.

5. **📊 Metadata generation (optional)**  
   Configuration files, summary tables, and leaf coverage information can be saved  
   to facilitate reproducibility and comparison across experiments.

Randomness is applied independently at each run. Identical parameters will still produce different trees unless a fixed random seed is used.

---

## ▶️ Running the Script

```bash
python gen_noisy_trees.py --config config.yaml
