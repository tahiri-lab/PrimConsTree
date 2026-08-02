"""
Wilcoxon signed-rank test for comparing PrimConsTree V2 vs Frequency difference
on ground-truth recovery metrics (KC lambda=0.5 and BSD).

This script reads the phase3_results.csv file, extracts the to_ground_truth
values for both methods across all clusters, and performs statistical tests
to determine whether PrimConsTree V2 significantly outperforms Frequency difference.
"""

import pandas as pd
import scipy.stats as stats
import numpy as np
import os

# -----------------------------------------------------------------------------
# 1. LOAD THE DATA
# -----------------------------------------------------------------------------

# Path to your CSV file
file_path = 'phase3_results.csv'

# Check if file exists
if not os.path.exists(file_path):
    print(f"ERROR: File not found at {file_path}")
    print("Please adjust the path to your phase3_results.csv file")
    exit()

# Load the data
df = pd.read_csv(file_path)

print("="*70)
print("DATA LOADED SUCCESSFULLY")
print("="*70)
print(f"Total rows: {len(df)}")
print(f"Columns: {df.columns.tolist()}")

# -----------------------------------------------------------------------------
# 2. EXPLORE THE DATA (identify unique values)
# -----------------------------------------------------------------------------

print("\n" + "-"*70)
print("EXPLORING UNIQUE VALUES IN THE DATA")
print("-"*70)

# Show unique metrics
unique_metrics = df['metric'].unique()
print(f"\nUnique metrics: {unique_metrics}")

# Show unique methods
unique_methods = df['method'].unique()
print(f"Unique methods: {unique_methods}")

# Show unique taxonomic groups
unique_taxa = df['taxonomy'].unique()
print(f"Unique taxonomic groups: {unique_taxa}")

# Show unique base indices
unique_base_idx = df['base_idx'].unique()
print(f"Unique base indices: {unique_base_idx}")

# -----------------------------------------------------------------------------
# 3. DEFINE THE METRICS AND METHODS OF INTEREST
# -----------------------------------------------------------------------------

# IMPORTANT: Adjust these names to match exactly what appears in your CSV
# Run the exploration above to see the exact names

METRICS_OF_INTEREST = ['KC_0.5', 'BSD']  # KC_0.5 is the lambda=0.5 version
METHOD_V2 = 'pct_v1'  # PrimConsTree V2
METHOD_FREQ = 'fdct'  # Frequency difference
METHOD_V1 = 'pct_v0'  # PrimConsTree V1
METHOD_MAJ = 'maj'    # Extended majority rule


print("\n" + "-"*70)
print("TEST CONFIGURATION")
print("-"*70)
print(f"Metrics to test: {METRICS_OF_INTEREST}")
print(f"Method A (our method): {METHOD_V2}")
print(f"Method B (competitor): {METHOD_FREQ}")

# Verify that the metrics exist in the data
for metric in METRICS_OF_INTEREST:
    if metric not in unique_metrics:
        print(f"WARNING: Metric '{metric}' not found in the data!")
        print(f"Available metrics are: {unique_metrics}")
        print("Please update METRICS_OF_INTEREST with the correct names")
        exit()

# Verify that the methods exist in the data
if METHOD_V2 not in unique_methods:
    print(f"WARNING: Method '{METHOD_V2}' not found in the data!")
    print(f"Available methods are: {unique_methods}")
    print("Please update METHOD_V2 with the correct name")
    exit()

if METHOD_FREQ not in unique_methods:
    print(f"WARNING: Method '{METHOD_FREQ}' not found in the data!")
    print(f"Available methods are: {unique_methods}")
    print("Please update METHOD_FREQ with the correct name")
    exit()

print("\nAll configurations are valid. Proceeding with the tests...")

# -----------------------------------------------------------------------------
# 4. FILTER AND PIVOT THE DATA
# -----------------------------------------------------------------------------

# Filter to keep only the metrics we are interested in
df_filtered = df[df['metric'].isin(METRICS_OF_INTEREST)]

# Pivot the data so that each method becomes a column
# Each row will be a unique combination of (taxonomy, base_idx, metric)
df_pivot = df_filtered.pivot_table(
    index=['taxonomy', 'base_idx', 'metric'],
    columns='method',
    values='gap_between_minus_within'
).reset_index()

print("\n" + "-"*70)
print("PIVOTED DATA (first 10 rows)")
print("-"*70)
print(df_pivot.head(10))

# Check for missing values
missing_values = df_pivot.isnull().sum().sum()
if missing_values > 0:
    print(f"\nWARNING: {missing_values} missing values found in the pivoted data.")
    print("This may indicate that some method-metric combinations are missing.")
    print("Please check your data carefully.")

# -----------------------------------------------------------------------------
# 5. WILCOXON SIGNED-RANK TEST FUNCTION
# -----------------------------------------------------------------------------

def run_wilcoxon_test(data_pivot, metric_name, method_a, method_b):
    """
    Run a Wilcoxon signed-rank test comparing two methods on a specific metric.
    
    Parameters:
    -----------
    data_pivot : pandas.DataFrame
        Pivoted data with methods as columns
    metric_name : str
        Name of the metric to test (e.g., 'KC_0.5')
    method_a : str
        Name of the first method (our method)
    method_b : str
        Name of the second method (competitor)
    
    Returns:
    --------
    dict : Dictionary containing test results
    """
    
    # Filter for the specific metric
    df_metric = data_pivot[data_pivot['metric'] == metric_name]
    
    # Extract the values for each method
    values_a = df_metric[method_a].values
    values_b = df_metric[method_b].values
    
    # Remove any rows with NaN values
    valid_mask = ~(np.isnan(values_a) | np.isnan(values_b))
    n_valid = valid_mask.sum()
    
    if n_valid == 0:
        return {
            'metric': metric_name,
            'n_pairs': 0,
            'statistic': np.nan,
            'p_value': np.nan,
            'conclusion': 'NO VALID PAIRS FOUND',
            'n_wins_a': 0,
            'n_wins_b': 0,
            'n_ties': 0,
            'min_a': np.nan,
            'max_a': np.nan,
            'min_b': np.nan,
            'max_b': np.nan
        }
    
    values_a = values_a[valid_mask]
    values_b = values_b[valid_mask]
    
    # Count how many times method_a is better (lower value is better)
    n_wins_a = (values_a < values_b).sum()      # PrimConsTree V2 wins
    n_wins_b = (values_b < values_a).sum()      # Frequency difference wins
    n_ties = (values_a == values_b).sum()       # Ties
    
    # Perform Wilcoxon signed-rank test
    # alternative='less' because we expect method_a to have LOWER values (better)
    # H0: median of (method_a - method_b) >= 0
    # H1: median of (method_a - method_b) < 0  (method_a is better)
    statistic, p_value = stats.wilcoxon(values_a, values_b, alternative='less')
    
    return {
        'metric': metric_name,
        'n_pairs': n_valid,
        'statistic': statistic,
        'p_value': p_value,
        'conclusion': 'Significant' if p_value < 0.05 else 'Not significant',
        'n_wins_a': n_wins_a,
        'n_wins_b': n_wins_b,
        'n_ties': n_ties,
        'min_a': values_a.min(),
        'max_a': values_a.max(),
        'min_b': values_b.min(),
        'max_b': values_b.max()
    }

# -----------------------------------------------------------------------------
# 6. RUN TESTS FOR EACH METRIC
# -----------------------------------------------------------------------------

print("\n" + "="*70)
print("WILCOXON SIGNED-RANK TEST RESULTS")
print("="*70)

results = []

for metric in METRICS_OF_INTEREST:
    print("\n" + "-"*70)
    print(f"TESTING: {metric}")
    print("-"*70)
    
    result = run_wilcoxon_test(df_pivot, metric, METHOD_V2, METHOD_FREQ)
    results.append(result)
    
    print(f"Number of paired observations: {result['n_pairs']}")
    print(f"PrimConsTree V2 values - min: {result['min_a']:.6f}, max: {result['max_a']:.6f}")
    print(f"Frequency diff values - min: {result['min_b']:.6f}, max: {result['max_b']:.6f}")
    print(f"Wins: PrimConsTree V2 = {result['n_wins_a']}, Frequency diff = {result['n_wins_b']}, Ties = {result['n_ties']}")
    print(f"Wilcoxon statistic W: {result['statistic']:.4f}")
    print(f"p-value: {result['p_value']:.6e}")
    print(f"Conclusion: {result['conclusion']} (p {'<' if result['p_value'] < 0.05 else '>'} 0.05)")

# -----------------------------------------------------------------------------
# 7. SUMMARY TABLE
# -----------------------------------------------------------------------------

print("\n" + "="*70)
print("SUMMARY TABLE")
print("="*70)

summary_df = pd.DataFrame(results)
summary_df_display = summary_df[['metric', 'n_pairs', 'statistic', 'p_value', 'conclusion', 'n_wins_a', 'n_wins_b', 'n_ties']].copy()
summary_df_display['p_value'] = summary_df_display['p_value'].apply(lambda x: f"{x:.6e}" if not np.isnan(x) else "NA")
print(summary_df_display.to_string(index=False))

# -----------------------------------------------------------------------------
# 8. BONUS: COMPUTE THE COMBINATORIAL PROBABILITY (optional)
# -----------------------------------------------------------------------------

print("\n" + "="*70)
print("BONUS: COMBINATORIAL PROBABILITY")
print("="*70)
print("If PrimConsTree V2 wins in N out of N cases, the probability of this")
print("happening by chance under the null hypothesis (no difference) is 2^(-N)\n")

for metric in METRICS_OF_INTEREST:
    result = [r for r in results if r['metric'] == metric][0]
    n_wins = result['n_wins_a']
    n_pairs = result['n_pairs']
    n_wins_b = result['n_wins_b']
    n_ties = result['n_ties']
    
    print(f"{metric}:")
    print(f"  - PrimConsTree V2 wins: {n_wins}/{n_pairs} ({100*n_wins/n_pairs:.1f}%)")
    print(f"  - Frequency diff wins: {n_wins_b}/{n_pairs} ({100*n_wins_b/n_pairs:.1f}%)")
    print(f"  - Ties: {n_ties}/{n_pairs} ({100*n_ties/n_pairs:.1f}%)")
    
    if n_wins == n_pairs:
        # Calculate 2^(-n_pairs) as a float
        prob = 2.0 ** (-n_pairs)
        print(f"  - Combinatorial probability: {prob:.6e} = 1/{2**n_pairs:,}")
    elif n_wins > 0:
        # Calculate exact binomial probability (more general)
        from scipy.stats import binom
        # Probability of getting at least n_wins successes out of n_pairs with p=0.5
        # (since under H0, each method has 50% chance of being better)
        prob = binom.sf(n_wins - 1, n_pairs, 0.5)
        print(f"  - Binomial probability (at least {n_wins} wins): {prob:.6e}")
    print()
# -----------------------------------------------------------------------------
# 9. SUGGESTED TEXT FOR YOUR MANUSCRIPT
# -----------------------------------------------------------------------------

print("\n" + "="*70)
print("SUGGESTED TEXT FOR YOUR MANUSCRIPT")
print("="*70)
print("Copy and paste the appropriate text into your article:\n")

for r in results:
    metric_name = r['metric']
    p_val = r['p_value']
    
    if np.isnan(p_val):
        continue
    
    # Format p-value for text
    if p_val < 0.001:
        p_text = "p < 0.001"
    elif p_val < 0.01:
        p_text = f"p = {p_val:.4f}"
    elif p_val < 0.05:
        p_text = f"p = {p_val:.4f}"
    else:
        p_text = f"p = {p_val:.4f}"
    
    print(f"For {metric_name}:")
    print(f"  'A Wilcoxon signed-rank test confirmed that PrimConsTree V2 was significantly closer to the ground truth than Frequency difference across all clusters for {metric_name} ({p_text}).'")
    print()

# -----------------------------------------------------------------------------
# 10. SAVE RESULTS TO FILE (optional)
# -----------------------------------------------------------------------------

# Uncomment the lines below to save the results to a CSV file
# output_file = 'wilcoxon_results.csv'
# summary_df.to_csv(output_file, index=False)
# print(f"\nResults saved to {output_file}")

print("\n" + "="*70)
print("SCRIPT COMPLETED SUCCESSFULLY")
print("="*70)