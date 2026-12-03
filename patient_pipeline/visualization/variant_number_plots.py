import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
import argparse
import pickle

# analysiret nur die aptienten an sich ohne llm ergebnise, da gleiche pat. wie in der MA können ergebnisse direkt übernommen werden 
# ergebnisse vermutlich in "Z:\users\ahgerdc1\variant_plots\plots"


subset_file = "/home/ukt.ad.local/kimastd1/Daten/selected_subdirs.pkl"
parser = argparse.ArgumentParser()
parser.add_argument("--subset", action="store_true")

args = parser.parse_args()

# Load the data
file_path = '/home/ukt.ad.local/kimastd1/pipeline/patient_pipeline/visualization/summary.tsv'      #'../chatgpt/summary.tsv'
df = pd.read_csv(file_path, sep='\t')

if args.subset:
    with open(subset_file, "rb") as f:
        selected_subdirs = pickle.load(f)
    df = df[df["Patient"].isin(selected_subdirs)]

# Print dimensions of the table
print("Dimensions of the table:", df.shape)

# Create output directory if it doesn't exist
os.makedirs("plots", exist_ok=True)

# Define columns of interest
columns_main = ["CNVs", "Fusions", "CMCs", "Count_CMC"]
columns_comparison = ["CNVs", "CNVs_alt", "Count_CMC", "Count_CMC_alt"]

# Rename maps for nice labels
rename_main = {
    "CNVs": "CNVs",
    "Fusions": "Fusions",
    "CMCs": "SSMs",
    "Count_CMC": "Total"
}
rename_comparison = {
    "CNVs": "CNVs (total)",
    "CNVs_alt": "CNVs (filtered)",
    "Count_CMC": "Total",
    "Count_CMC_alt": "Total (filtered)"
}

# Custom color palette
custom_palette = {
    "CNVs": "#335C67",
    "CNVs (total)": "#335C67",
    "CNVs (filtered)": "#5B9CAE",
    "Fusions": "#287644",
    "SSMs": "#6C0E11",
    "Total": "#DD962C",
    "Total (filtered)": "#E5B061"
}

# Helper function to remove outliers using IQR
def remove_outliers_iqr(df_long, multiplier=3.0):
    def iqr_filter(group):
        print(group.name)
        if len(group) < 4:
            return group
        q1 = group["Count"].quantile(0.25)
        q3 = group["Count"].quantile(0.75)
        iqr = q3 - q1
        print(multiplier * iqr)
        if iqr == 0:
            return group
        return group[(group["Count"] >= q1 - multiplier * iqr) & (group["Count"] <= q3 + multiplier * iqr)]

    result = df_long.groupby("Variant Type", group_keys=False).apply(iqr_filter, include_groups=True).reset_index(drop=True)

    if len(result) == 0:
        print("Warning: All data was removed as outliers. Returning original data.")
        return df_long

    return result

def remove_patient_outliers(data, threshold=280):
    print(data.columns)
    row_sums = data["Count_CMC"]
    mask = row_sums <= threshold
    num_removed = (~mask).sum()
    if num_removed > 0:
        print(f"Removed {num_removed} patient(s) with total variant count > {threshold}")
    return data[mask]


def plot_box(data, rename_map, output_name, title, remove_outliers=False, subset=False):
    # Check for missing columns
    missing_cols = [col for col in data.columns if col not in df.columns]
    if missing_cols:
        print(f"Warning: Missing columns {missing_cols} in the dataset")
        return

    # Remove outlier rows BEFORE melting
    if remove_outliers:
        data = remove_patient_outliers(data, threshold=150)
        if data.empty:
            print(f"Warning: No data remaining after row-level outlier filtering for {output_name}")
            return

    # Melt to long format
    df_long = pd.melt(data, var_name="Variant Type", value_name="Count")
    df_long["Variant Type"] = df_long["Variant Type"].replace(rename_map)
    df_long = df_long.dropna()

    if df_long.empty:
        print(f"Warning: No data to plot for {output_name}")
        return

    # Ensure correct order of categories
    ordered_labels = [rename_map.get(col, col) for col in data.columns]

    subset_extension = "_subset" if subset else ""
    output_base = f"plots/{output_name}{subset_extension}"

    # Summary statistics based on filtered data
    df_wide_clean = df_long.pivot(columns="Variant Type", values="Count")
    stats = df_wide_clean.describe().transpose()
    stats.to_csv(f"{output_base}.tsv", sep="\t")
    print(f"Saved summary stats to {output_base}.tsv")

    # Plotting
    plt.figure(figsize=(4, 4))
    sns.boxplot(
        x="Variant Type",
        y="Count",
        data=df_long,
        palette=custom_palette,
        order=ordered_labels,
        flierprops=dict(marker='o', markersize=2, linestyle='none')
    )
    plt.title(title)
    plt.ylabel("Count", size=12)
    plt.xlabel("Variant Type", size=12)
    plt.xticks(rotation=45, size=12)
    plt.tight_layout()
    plt.savefig(f"{output_base}.png", dpi=300, bbox_inches='tight')
    plt.close()
    print(f"Plot saved as {output_base}.png")


# Available columns
print("Available columns:", df.columns.tolist())

subset_title_extension = " of Patient Subset " if args.subset else " "

# Generate plots
plot_box(df[columns_main], rename_main, "variant_distribution", "Variant Count Distribution", subset=args.subset)
plot_box(df[columns_main], rename_main, "variant_distribution_no_outliers", f"Variant Count Distribution{subset_title_extension}", remove_outliers=True, subset=args.subset)
plot_box(df[columns_comparison], rename_comparison, "comparison", f"Variant Count Distribution after Filtering", remove_outliers=True, subset=args.subset)
