import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
import pickle
import numpy as np

# analysiret nur die aptienten an sich ohne llm ergebnise, da gleiche pat. wie in der MA können ergebnisse direkt übernommen werden 
# ergebnisse vermutlich in "Z:\users\ahgerdc1\patient_plots"

def extract_oncotree_values(directories, mappings, column_name):
    values = []
    for entry in directories:
        if entry in mappings.index:
            raw_value = str(mappings.loc[entry, column_name])
            values.extend([val.strip() for val in raw_value.split(";") if val.strip()])
        else:
            print(f"Warning: {entry} not found in mapping file")
    return values

# === Argument parsing ===
parser = argparse.ArgumentParser(description="Analyze ONCOTREE or ONCOTREE_MAIN disease distribution.")
parser.add_argument('--use_main', action='store_true', help='Use ONCOTREE_MAIN instead of ONCOTREE')
parser.add_argument('--subset', action='store_true', help='Use subset of directories from selected_subdirs.pkl')
args = parser.parse_args()

# === Setup ===
column_name = "ONCOTREE_MAIN" if args.use_main else "ONCOTREE"
suffix = "_main" if args.use_main else ""
mapping_file = "/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv"
subset_file = "/home/ukt.ad.local/kimastd1/Daten/selected_subdirs.pkl"
base_dir = "/home/ukt.ad.local/kimastd1/Daten/patient_matching"

# === Load mappings ===
mappings = pd.read_csv(mapping_file, sep='\t', index_col=0)

# === Get all subdirectories ===
all_subdirs = [d for d in os.listdir(base_dir) if os.path.isdir(os.path.join(base_dir, d))]

# === If --subset is used ===
if args.subset:
    with open(subset_file, "rb") as f:
        selected_subdirs = pickle.load(f)

    # === Extract values ===
    all_values = extract_oncotree_values(all_subdirs, mappings, column_name)
    subset_values = extract_oncotree_values(selected_subdirs, mappings, column_name)

    # === Value counts ===
    all_counts = pd.Series(all_values).value_counts()
    subset_counts = pd.Series(subset_values).value_counts()

    print(f"Total subdirectories: {len(all_subdirs)}")
    print(f"Subset directories: {len(selected_subdirs)}")
    print(f"Unique {column_name} IDs in full set: {len(all_counts)}")
    print(f"Unique {column_name} IDs in subset: {len(subset_counts)}")

    pd.set_option('display.max_rows', None)
    print(f"\nFull {column_name} counts (subset):")
    print(subset_counts)

    # === Save TSVs ===
    subset_counts.to_csv(f"oncotree_distribution_subset{suffix}.tsv", sep='\t', header=True)
    all_counts.to_csv(f"oncotree_distribution_all{suffix}.tsv", sep='\t', header=True)

    # === Plot top 20 from subset bar chart ===
    if args.use_main:
        plot_subset = subset_counts.head(20)
    else:
        filtered = subset_counts[subset_counts >= 2]
        other = subset_counts[subset_counts < 2].sum()
        plot_subset = filtered.head(20)
        if other > 0 and len(filtered) > 20:
            # Add 'other' only if not already included
            plot_subset["other"] = other


    plt.figure(figsize=(10, 6))
    plot_subset.sort_values(ascending=False).plot(kind='bar')
    plt.title(f"Subset {column_name} Distribution")
    plt.ylabel("Number of Patients")
    plt.xlabel(column_name)
    plt.tight_layout()
    plt.savefig(f"oncotree_distribution_subset{suffix}.png")
    plt.close()

    # === Overlaid comparison plot (bars touching, top 20 + 'other') ===

    # Get top 20 from subset
    top_n = 20
    top_subset_counts = subset_counts.head(top_n)
    other_subset_sum = subset_counts.iloc[top_n:].sum()

    if other_subset_sum > 0:
        top_subset_counts["other"] = other_subset_sum

    # Get corresponding 'All' counts (matching keys of top_subset_counts)
    keys = top_subset_counts.index
    all_counts_matched = all_counts.reindex(keys, fill_value=0)

    # Build comparison DataFrame
    df_compare = pd.DataFrame({
        "All": all_counts_matched,
        "Subset": top_subset_counts
    })

    df_compare = df_compare.sort_values("Subset", ascending=False)
    indices = range(len(df_compare))
    bar_width = 0.8  # Full width = no spacing

    # Custom colors
    COLOR_ALL = "#bc6c25"
    COLOR_SUBSET = "#bc6c25"

    col_name = "Main Type" if column_name == "ONCOTREE_MAIN" else "OncoTree ID"

    fig, ax = plt.subplots(figsize=(10, 8))

    # Draw bars
    ax.bar(indices, df_compare["All"], label="All", width=bar_width, color=COLOR_ALL, alpha=0.5, align="center")
    ax.bar(indices, df_compare["Subset"], label="Subset", width=bar_width, color=COLOR_SUBSET, alpha=1.0, align="center")

    # Axis labels
    ax.set_xticks(indices) 
    ax.set_xticklabels(df_compare.index, rotation=90, fontsize=14)
    ax.tick_params(labelsize=14)

    ax.set_title(f"Patient Subset Disease Distribution by {col_name}", fontsize=16)
    ax.set_ylabel("Number of Patients", fontsize=14)
    #ax.set_xlabel(col_name, fontsize=14)
    ax.legend(fontsize=14, title_fontsize=14)

    # Tight bar spacing
    ax.set_xlim(-0.5, len(df_compare) - 0.5)

    plt.tight_layout()
    plt.savefig(f"oncotree_distribution_comparison{suffix}.png")
    plt.close()





else:
    # === Normal mode (no subset) ===
    oncotree_values = extract_oncotree_values(all_subdirs, mappings, column_name)
    counts = pd.Series(oncotree_values).value_counts()
    col_name = "Main Type" if column_name == "ONCOTREE_MAIN" else "OncoTree ID"

    print(f"Total number of subdirectories: {len(all_subdirs)}")
    print(f"Number of unique {column_name} disease IDs: {len(counts)}")

    pd.set_option('display.max_rows', None)
    print(f"\nFull {column_name} value counts:")
    print(counts)

    counts.to_csv(f"oncotree_distribution{suffix}.tsv", sep='\t', header=True)

    # === Always show top 20, summarize the rest as 'other' ===
    top_n = 20
    top_counts = counts.head(top_n)
    other_sum = counts.iloc[top_n:].sum()

    if other_sum > 0:
        top_counts["other"] = other_sum

    # === Plot top 20 + other ===
    plt.figure(figsize=(10, 6))
    top_counts.sort_values(ascending=False).plot(kind='bar', color="#bc6c25", width=0.8)
    plt.title(f"Patient Disease Distribution by {col_name}", size=16)
    plt.ylabel("Number of Patients", size=14)
    #plt.xlabel(col_name, size=14)
    plt.xticks(size=14)
    plt.yticks(size=14)
    plt.tight_layout()
    plt.savefig(f"oncotree_distribution{suffix}.png")
    plt.close()

print("Finished")

