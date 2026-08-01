#!/usr/bin/env python3
"""
Genus-Radiation Sample Generator
==================================================================
Replaces the previous "balanced" and "diversity" sampling strategies.

WHY THIS EXISTS
---------------
Sampling N species per taxonomic group by spreading them across MANY
genera/families (balanced or diversity-maximizing strategies) systematically
collapses topological uncertainty across the 100-tree VertLife posterior.
This happens regardless of which species are picked, because:

  - The VertLife posterior backbone (deep splits between families/genera)
    is usually well-resolved and nearly identical across posterior draws.
  - Phylogenetic UNCERTAINTY concentrates in recently-diverged, often
    cryptic species within a single genus / recent radiation.
  - Pruning a big backbone tree down to a handful of widely-scattered
    species keeps mostly the well-resolved deep splits and discards the
    uncertain shallow ones -- so the 100 pruned trees end up looking
    nearly identical to each other no matter how the species were chosen.

The fix is NOT a better selection algorithm downstream (Step 1 tree
selection, Step 2 perturbation strength) -- those operate on trees that
already lost their diversity. The fix is choosing species WITHIN a single,
recently-radiated, phylogenetically contentious genus, so that the
uncertainty the benchmark needs is actually present in the source data.

TARGET GENERA (chosen from literature evidence of recent rapid radiation
+ documented phylogenetic/species-limit uncertainty; see citations below)
----------------------------------------------------------------------------
  Amphibians : Pristimantis  -- most species-rich tetrapod genus on Earth;
               recent Andean radiation; extensive cryptic diversity and
               unstable species-level taxonomy (Mendoza et al. 2015;
               Pinto-Banda et al. 2019; multiple species-group revisions
               finding new cryptic lineages within the last decade).
  Birds      : Zosterops     -- textbook "great speciator"; described as
               having "phylogenetic history [that] remains equivocal"
               despite genome-scale data (Moyle et al. 2009; Cornetti et al.
               2021 UCE phylogeny; Afrotropical/Asiatic white-eye papers
               2020-2026 repeatedly finding underestimated diversity and
               pervasive introgression blurring species limits).
  Mammals    : Myotis        -- one of the most species-rich and most
               taxonomically contentious mammal genera; UCE phylogenomic
               work explicitly reports "short branch lengths and
               widespread conflict, hallmarks consistent with rapid
               adaptive radiations" (bioRxiv 2022); high rate of cryptic
               speciation widely documented.
  Sharks     : Bathyraja     -- largest genus in family Arhynchobatidae;
               mitogenomic phylogenies report Bathyraja "involved in a
               large polytomy" (Pinhal et al. 2020, Carcharhiniformes/
               Rajiformes mitogenome study) -- a polytomy is the most
               direct possible signature of genuine topological
               uncertainty in a phylogeny.

These four genera are exactly analogous to the Adenomera case that
originally worked well for Amphibians: species-rich, recently radiated,
and with phylogenetic uncertainty documented independently of this
project's own diagnostics.

FALLBACK BEHAVIOUR
-------------------
If the configured target genus does not have enough species in the input
CSV to reach --n-per-group, the script automatically falls back to the
genus with the MOST available species in that taxonomic group (logged
clearly), so the script never silently produces a smaller-than-requested
sample without telling you.

Usage
-----
    python stratify_sample_genus_radiation.py \\
        --input vertlife_taxonomies.csv \\
        --n-per-group 50 \\
        --output-dir .

    # Override a target genus for one group, e.g. try a different shark genus:
    python stratify_sample_genus_radiation.py --sharks-genus Carcharhinus
"""
import argparse
import warnings
from pathlib import Path
from typing import Dict, Optional

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')

# ============================================================================
# DEFAULT TARGET GENERA (see module docstring for literature justification)
# ============================================================================

DEFAULT_TARGET_GENERA = {
    'Amphibians': 'Pristimantis',
    'Birds': 'Zosterops',
    'Mammals': 'Crocidura',
    'Sharks': 'Bathyraja',
}


# ============================================================================
# DATA LOADING
# ============================================================================

def load_taxonomic_data(filepath: str) -> pd.DataFrame:
    df = pd.read_csv(filepath)
    if 'genus' not in df.columns:
        df['genus'] = df['scientificname'].apply(
            lambda x: x.split()[0] if isinstance(x, str) and len(x.split()) > 0 else x
        )
    print(f"✓ Data loaded: {len(df):,} species")
    return df


def explore_data(df: pd.DataFrame) -> None:
    print("\n" + "=" * 70)
    print("DATA EXPLORATION")
    print("=" * 70)
    print(f"\nTotal species: {len(df):,}")
    print("\nDistribution by taxonomic group:")
    for group, count in df['group'].value_counts().items():
        pct = (count / len(df)) * 100
        print(f"  {group}: {count:,} ({pct:.1f}%)")


# ============================================================================
# GENUS-RADIATION SAMPLING
# ============================================================================

def genus_radiation_sample(
    df: pd.DataFrame,
    target_genera: Dict[str, str],
    n_per_group: int = 50,
    seed: int = 42,
) -> pd.DataFrame:
    """
    For each taxonomic group, sample n_per_group species from a SINGLE
    target genus (the recently-radiated, phylogenetically-uncertain genus
    chosen for that group). This concentrates the sample within the part
    of the tree that actually has topological uncertainty in the VertLife
    posterior, instead of scattering it across the stable backbone.

    If the target genus does not have enough species, falls back to the
    largest available genus in that group and prints a clear warning --
    the script never silently under-delivers without telling you.

    Parameters
    ----------
    df : pd.DataFrame
        Full dataset (must have 'group', 'genus', 'scientificname' columns).
    target_genera : Dict[str, str]
        Mapping {group_name: genus_name} of the genus to sample from for
        each group.
    n_per_group : int
        Number of species to sample per group (default: 50).
    seed : int
        Random seed for reproducibility.

    Returns
    -------
    pd.DataFrame
        Sample with up to n_per_group species per group, all drawn from a
        single genus per group.
    """
    np.random.seed(seed)
    samples = []

    print(f"\nGenerating genus-radiation sample ({n_per_group} species per group):")
    print("-" * 70)

    for group in df['group'].unique():
        group_data = df[df['group'] == group]
        target_genus = target_genera.get(group)

        genus_data = group_data[group_data['genus'] == target_genus] if target_genus else group_data.iloc[0:0]
        n_available_target = len(genus_data)

        if target_genus is not None and n_available_target >= n_per_group:
            # Enough species in the target genus -- use it directly.
            chosen_genus = target_genus
            chosen_pool = genus_data
            fallback_used = False
        else:
            # Fallback: largest available genus in this group.
            genus_counts = group_data['genus'].value_counts()
            chosen_genus = genus_counts.index[0]
            chosen_pool = group_data[group_data['genus'] == chosen_genus]
            fallback_used = True

        n_samples = min(n_per_group, len(chosen_pool))
        sample = chosen_pool.sample(n=n_samples, random_state=seed)
        samples.append(sample)

        pct = (n_samples / len(chosen_pool)) * 100 if len(chosen_pool) else 0.0

        if fallback_used:
            print(f"  {group}: target genus '{target_genus}' has only "
                  f"{n_available_target} species (< {n_per_group} requested).")
            print(f"           ⚠️  FALLBACK -> using largest available genus "
                  f"'{chosen_genus}' instead ({len(chosen_pool)} species available).")
        else:
            print(f"  {group}: genus '{chosen_genus}' -> "
                  f"{n_samples}/{len(chosen_pool)} species sampled ({pct:.1f}% of genus)")

    result = pd.concat(samples, ignore_index=True)
    print(f"\n✓ Total sampled: {len(result)} species")
    return result


def report_genus_concentration(df_sample: pd.DataFrame) -> None:
    """
    Print a quick diagnostic confirming the sample is concentrated in a
    single genus per group (the whole point of this strategy), as opposed
    to the diversity/balanced strategies which deliberately spread species
    across many genera.
    """
    print("\n" + "=" * 70)
    print("GENUS CONCENTRATION CHECK")
    print("=" * 70)
    print("(Genus-radiation strategy should show 1 genus per group, unlike")
    print(" 'balanced'/'diversity' strategies which spread across many genera)\n")
    for group in df_sample['group'].unique():
        sub = df_sample[df_sample['group'] == group]
        n_genera = sub['genus'].nunique()
        top_genus = sub['genus'].value_counts().index[0]
        top_genus_n = sub['genus'].value_counts().iloc[0]
        print(f"  {group}: {n_genera} genus/genera used "
              f"({top_genus}: {top_genus_n}/{len(sub)} species)")


# ============================================================================
# SAVE RESULTS
# ============================================================================

def save_species_lists(df: pd.DataFrame, output_dir: str = '.') -> Dict[str, str]:
    """
    Save species lists as .txt files for the VertLife web tool, named
    <group>_species.txt as requested (e.g. amphibians_species.txt).
    """
    print("\n" + "=" * 70)
    print("SAVING SPECIES LISTS FOR VERTLIFE WEB TOOL")
    print("=" * 70)

    output_path = Path(output_dir)
    output_path.mkdir(parents=True, exist_ok=True)

    output_files = {}

    for group in df['group'].unique():
        species = df[df['group'] == group]['scientificname'].tolist()
        species.sort()

        filename = output_path / f"{group.lower()}_species.txt"

        with open(filename, 'w') as f:
            for sp in species:
                f.write(f"{sp}\n")

        output_files[group] = str(filename)

        print(f"\n{group}:")
        print(f"  File: {filename}")
        print(f"  Species: {len(species)}")
        print(f"  First 5:")
        for sp in species[:5]:
            print(f"    - {sp}")

    return output_files


def save_summary(df: pd.DataFrame, output_file: str) -> pd.DataFrame:
    summary = df.groupby('group').agg(
        num_species=('scientificname', 'count'),
        num_genera=('genus', 'nunique'),
    )
    summary['dominant_genus'] = df.groupby('group')['genus'].agg(
        lambda s: s.value_counts().index[0]
    )
    summary.to_csv(output_file)
    print(f"\n✓ Summary saved to: {output_file}")
    return summary


# ============================================================================
# MAIN
# ============================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Genus-radiation species sampler: concentrates each "
                     "group's sample within a single recently-radiated, "
                     "phylogenetically-uncertain genus instead of spreading "
                     "across many genera/families."
    )
    parser.add_argument(
        "--input",
        type=str,
        default='vertlife_taxonomies.csv',
        help="Input CSV file path (default: vertlife_taxonomies.csv)"
    )
    parser.add_argument(
        "--n-per-group",
        type=int,
        default=50,
        help="Number of species to sample from each group (default: 50)"
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
        help="Random seed for reproducibility (default: 42)"
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default='.',
        help="Output directory for files (default: current directory)"
    )
    # Per-group genus overrides, in case you want to try an alternative
    # candidate genus for any group without editing the script.
    parser.add_argument("--amphibians-genus", type=str, default=None,
                        help="Override target genus for Amphibians "
                             f"(default: {DEFAULT_TARGET_GENERA['Amphibians']})")
    parser.add_argument("--birds-genus", type=str, default=None,
                        help="Override target genus for Birds "
                             f"(default: {DEFAULT_TARGET_GENERA['Birds']})")
    parser.add_argument("--mammals-genus", type=str, default=None,
                        help="Override target genus for Mammals "
                             f"(default: {DEFAULT_TARGET_GENERA['Mammals']})")
    parser.add_argument("--sharks-genus", type=str, default=None,
                        help="Override target genus for Sharks "
                             f"(default: {DEFAULT_TARGET_GENERA['Sharks']})")

    args = parser.parse_args()

    target_genera = dict(DEFAULT_TARGET_GENERA)
    if args.amphibians_genus:
        target_genera['Amphibians'] = args.amphibians_genus
    if args.birds_genus:
        target_genera['Birds'] = args.birds_genus
    if args.mammals_genus:
        target_genera['Mammals'] = args.mammals_genus
    if args.sharks_genus:
        target_genera['Sharks'] = args.sharks_genus

    print("=" * 70)
    print(f"GENUS-RADIATION SAMPLE GENERATOR ({args.n_per_group} SPECIES PER GROUP)")
    print(f"Seed: {args.seed}")
    print("Target genera (recently-radiated, phylogenetically uncertain):")
    for group, genus in target_genera.items():
        print(f"  {group:12} -> {genus}")
    print("=" * 70)

    print("\nLoading data...")
    df = load_taxonomic_data(args.input)
    explore_data(df)

    print("\n" + "=" * 70)
    print("GENERATING GENUS-RADIATION SAMPLE")
    print("=" * 70)
    sample = genus_radiation_sample(
        df,
        target_genera=target_genera,
        n_per_group=args.n_per_group,
        seed=args.seed,
    )

    report_genus_concentration(sample)

    print("\n" + "=" * 70)
    files = save_species_lists(sample, output_dir=args.output_dir)

    summary_path = Path(args.output_dir) / f"sample_genus_radiation_{args.n_per_group}_summary.csv"
    summary = save_summary(sample, output_file=str(summary_path))
    print("\n" + "=" * 70)
    print(summary)

    full_sample_path = Path(args.output_dir) / f"sample_genus_radiation_{args.n_per_group}.csv"
    sample.to_csv(full_sample_path, index=False)

    print("\n" + "=" * 70)
    print("NEXT STEPS FOR VERTLIFE WEB TOOL")
    print("=" * 70)
    print("""
    1. Go to: https://vertlife.org/phylo_subsets/
    2. Select group: Amphibians, Birds, Mammals, or Sharks
    3. Copy the contents of the corresponding _species.txt file
    4. Paste into the text box
    5. Select tree set / fossil settings as before
    6. Select 100 trees, click "Get Trees"
    7. Place output.nex in the usual datasets/biological/vertlife/GROUP/ path

    AFTER REGENERATING TREES: before re-running Step 1/2/3, it's worth
    directly checking the posterior's topological diameter (max pairwise RF
    across ALL 100 trees, not just your selected 5) for at least one group
    to confirm this sampling actually restored meaningful topological
    spread. If it did, you should see between-cluster RF in Step 3's output
    return to the 0.6-1.0 range instead of the ~0.2-0.3 range seen with the
    balanced/diversity strategies.
    """)

    print("Files created:")
    for group, filename in files.items():
        print(f"  - {filename}")
    print(f"  - {full_sample_path}")
    print(f"  - {summary_path}")

    print("\n✅ DONE!")


if __name__ == "__main__":
    main()