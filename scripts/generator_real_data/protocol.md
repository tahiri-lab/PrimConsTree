# Simulation protocol (real-data perturbed dataset)

## Inputs
- Reference/ground-truth tree (GT): `scripts/generator_real_data/reference_tree.txt`
- Generator config: `scripts/generator_real_data/config.yaml`

## Output locations
- Generated trees: `scripts/generator_real_data/output_noisy_trees/trees/sim_*.nwk`
- Combined file: `scripts/generator_real_data/output_noisy_trees/all_trees.txt`
- Copy of GT: `scripts/generator_real_data/output_noisy_trees/base_tree.nwk`
- Metadata (resolved config + summary): `scripts/generator_real_data/output_noisy_trees/metadata/`

## Procedure (tree generation)
For each replicate (n_trees):
1. Load the GT tree with positive branch lengths (any non-positive length is replaced by a small epsilon).
2. Apply topology perturbation:
   - Mode: NNI (rooted nearest-neighbor interchange)
   - Number of NNI moves: `nni_moves` (interpreted as a fraction of leaf count when < 1.0).
   - Anchor protection: `protect_anchors_in_noise` (when anchors are used; here anchors_explicit is empty).
3. Apply branch-length perturbation:
   - Mode: `edgewise_lognormal` scaling on each edge independently.
   - Parameters: lognormal(mu, sigma) from `length_scale_params`.
4. Optional renormalization:
   - `renormalize_root_height: to_base` rescales the tree so its root-to-tip height matches the GT.
5. (Optional) Contraction to introduce non-binary structure:
   - `contraction.mode` controls whether contraction probability is uniform or depth-dependent.
   - In the current baseline experiments: `contraction.mode = uniform` with `q=0.2`.

## Evaluation protocol
Consensus methods computed from the set of noisy trees:
- PCT v1: `outputs/eval/consensus_pct.nwk`
- PCT baseline (old_prim): `outputs/eval/consensus_pct[old_prim=True].nwk`
- Majority consensus: `outputs/eval/consensus_maj.nwk`
- FDCT (FDCT_new): `outputs/eval/consensus_fdct.nwk`

Metric:
- Kendall–Colijn distance (KC) between each consensus tree and the GT, evaluated for varying λ:
  - λ = 0 corresponds to pure topology.
  - λ > 0 incorporates branch-length information.

Scripts:
- Generate dataset: `python scripts/generator_real_data/gen_noisy_trees.py --config config.yaml` (run from `scripts/generator_real_data/`)
- Compute PCT/MAJ and summary json: `python scripts/eval_real_data.py`
- Compute FDCT: `scripts/tools/external/FDCT_new` pipeline (numeric nexus + remap)
- Plot and export tables: `python scripts/plot_kc_sweep.py ...`