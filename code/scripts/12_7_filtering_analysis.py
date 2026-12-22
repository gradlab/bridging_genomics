#!/usr/bin/env python3
import pandas as pd
import os
from pathlib import Path
import numpy as np

# --- input: NOT in the repository -------------------------------------------
# This script reads the per-simulation pipeline output: fifty simulation
# directories, each holding filtering/filtering_summary.csv and
# filtering/dates.txt. That tree lives on the cluster and is far too large to
# commit, so this script cannot be run from a clone of this repository.
#
# It ships as the provenance record for output/main_analysis_rho/
# MASTER_filtering_aggregated.csv, which IS committed and is what the figure
# and table scripts actually read.
#
# To re-run it, point RUN_DIR at that tree. The name below is the directory as
# it exists on the cluster; the repository calls the same analysis
# main_analysis_rho, but renaming it here would not rename it there.
RUN_DIR = Path(
    "/n/netscratch/grad_lab/Lab/mkline/bridging_project/output"
    "/baseline_phylo_bridging_complete_fresh_v2"
)

# --- output: in the repository ----------------------------------------------
ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "output" / "main_analysis_rho"
# ---------------------------------------------------------------------------

base_dir = RUN_DIR
phylo_dir = base_dir / "phylo"

OUT_DIR.mkdir(parents=True, exist_ok=True)
output_detailed = OUT_DIR / "MASTER_filtering_detailed.csv"
output_aggregated = OUT_DIR / "MASTER_filtering_aggregated.csv"

# List to store all data
all_data = []

def format_population_name(pop_name):
    """Convert population name: remove underscores and capitalize first letters"""
    return ' '.join(word.capitalize() for word in pop_name.split('_'))

def format_proportion(value):
    """Format proportion with 2 significant figures, scientific notation only if < 0.1"""
    if pd.isna(value) or value == 0:
        return "0"
    
    if value >= 0.1:
        # Regular notation for values >= 0.1
        return f"{value:.2g}"
    else:
        # Scientific notation for values < 0.1
        return f"{value:.2g}"

# Iterate through all simulation directories
for sim_dir in sorted(phylo_dir.iterdir()):
    if sim_dir.is_dir():
        sim_id = sim_dir.name
        filtering_summary = sim_dir / "filtering" / "filtering_summary.csv"
        dates_file = sim_dir / "filtering" / "dates.txt"
        
        # Check if required files exist
        if not filtering_summary.exists() or not dates_file.exists():
            print(f"Skipping {sim_id}: missing required files")
            continue
        
        # Read total infections from dates.txt (first line)
        with open(dates_file, 'r') as f:
            total_infections = int(f.readline().strip())
        
        # Read filtering summary
        df = pd.read_csv(filtering_summary)
        
        # Add simulation ID and calculate proportion
        df['simulation_id'] = sim_id
        df['total_infections'] = total_infections
        df['proportion_of_total'] = df['n_sequences'] / total_infections
        
        # Convert downsample_rate to numeric (remove 'pct' suffix)
        df['downsample_rate'] = df['downsample_rate'].str.replace('pct', '').astype(int)
        
        # Select and reorder columns
        df_out = df[['simulation_id', 'population', 'dataset', 'downsample_rate', 
                     'replicate', 'n_sequences', 'proportion_of_total']]
        
        all_data.append(df_out)
        print(f"Processed {sim_id}: {len(df)} rows, total_infections={total_infections}")

# Combine all data
if all_data:
    detailed_df = pd.concat(all_data, ignore_index=True)
    
    # Define population order (original names for detailed)
    population_order_original = ['detected_only', 'symptomatic_only', 'symptomatic_men', 
                                'high_activity_symptomatic_men', 'random_subsample_high_activity']
    
    # Convert population to categorical with specified order
    detailed_df['population'] = pd.Categorical(detailed_df['population'], 
                                               categories=population_order_original, 
                                               ordered=True)
    
    # Define downsample rate order
    downsample_order = [100, 50, 25, 10, 5, 4, 3, 2, 1]
    detailed_df['downsample_rate'] = pd.Categorical(detailed_df['downsample_rate'],
                                                     categories=downsample_order,
                                                     ordered=True)
    
    # Save detailed output
    detailed_df_sorted = detailed_df.sort_values(['simulation_id', 'population', 'downsample_rate', 'replicate'])
    detailed_df_sorted.to_csv(output_detailed, index=False)
    print(f"\nSaved detailed output to {output_detailed}")
    print(f"Total rows: {len(detailed_df_sorted)}")
    
    # Create aggregated output
    # Separate complete (100) from downsampled data
    complete_data = detailed_df[detailed_df['downsample_rate'] == 100].copy()
    downsampled_data = detailed_df[detailed_df['downsample_rate'] != 100].copy()
    
    # For complete data: aggregate directly
    complete_agg = complete_data.groupby(['population', 'downsample_rate'], observed=True).agg({
        'n_sequences': ['median', 'min', 'max'],
        'proportion_of_total': ['median', 'min', 'max']
    }).reset_index()
    
    # For downsampled data: median within simulation first, then median of medians
    downsampled_sim_medians = downsampled_data.groupby(['simulation_id', 'population', 'downsample_rate'], observed=True).agg({
        'n_sequences': 'median',
        'proportion_of_total': 'median'
    }).reset_index()
    
    downsampled_agg = downsampled_sim_medians.groupby(['population', 'downsample_rate'], observed=True).agg({
        'n_sequences': ['median', 'min', 'max'],
        'proportion_of_total': ['median', 'min', 'max']
    }).reset_index()
    
    # Combine complete and downsampled aggregations
    aggregated_df = pd.concat([complete_agg, downsampled_agg], ignore_index=True)
    
    # Flatten column names
    aggregated_df.columns = ['population', 'downsample_rate', 
                             'median_n_sequences', 'min_n_sequences', 'max_n_sequences',
                             'median_proportion', 'min_proportion', 'max_proportion']
    
    # NOW FORMAT POPULATION NAMES FOR AGGREGATED OUTPUT
    aggregated_df['population'] = aggregated_df['population'].apply(format_population_name)
    
    # Define formatted population order for aggregated
    population_order_formatted = ['Detected Only', 'Symptomatic Only', 'Symptomatic Men', 
                                 'High Activity Symptomatic Men', 'Random Subsample High Activity']
    
    # Re-apply population and downsample rate ordering after concat
    aggregated_df['population'] = pd.Categorical(aggregated_df['population'], 
                                                  categories=population_order_formatted, 
                                                  ordered=True)
    aggregated_df['downsample_rate'] = pd.Categorical(aggregated_df['downsample_rate'],
                                                       categories=downsample_order,
                                                       ordered=True)
    
    # Format proportions with 2 significant figures
    aggregated_df['median_proportion_formatted'] = aggregated_df['median_proportion'].apply(format_proportion)
    
    # Create range columns with formatted proportions
    aggregated_df['range_n_sequences'] = aggregated_df.apply(
        lambda row: f"{row['min_n_sequences']:.0f}-{row['max_n_sequences']:.0f}", axis=1
    )
    aggregated_df['range_proportion'] = aggregated_df.apply(
        lambda row: f"{format_proportion(row['min_proportion'])}-{format_proportion(row['max_proportion'])}", axis=1
    )
    
    # Select final columns (use formatted median proportion)
    aggregated_df = aggregated_df[['population', 'downsample_rate', 
                                   'median_n_sequences', 'range_n_sequences',
                                   'median_proportion_formatted', 'range_proportion']]
    
    # Rename the formatted column back to median_proportion
    aggregated_df = aggregated_df.rename(columns={'median_proportion_formatted': 'median_proportion'})
    
    # Sort by population (with custom order) and downsample_rate
    aggregated_df = aggregated_df.sort_values(['population', 'downsample_rate'])
    
    # Save aggregated output
    aggregated_df.to_csv(output_aggregated, index=False)
    print(f"\nSaved aggregated output to {output_aggregated}")
    print(f"Total rows: {len(aggregated_df)}")
    
    print("\nPreview of aggregated data:")
    print(aggregated_df.head(20))
else:
    print("No data processed!")