import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
from collections import defaultdict

def parse_arguments():
    parser = argparse.ArgumentParser(description="Compare knowledge base treatment suggestions")
    parser.add_argument("--base_dir", default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help="Directory with patient subdirectories")
    parser.add_argument("--patient_info", default="/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv", help="Path to patient mappings file")
    parser.add_argument("--run_id", type=int, required=True, help="Run ID for LLM suggestions")
    return parser.parse_args()

def main():
    args = parse_arguments()
    
    # Load patient mappings
    mapping_df = pd.read_csv(args.patient_info, sep="\t", index_col=0)
    
    # Initialize result containers
    oncokb_dict = defaultdict(list)
    llm_dict = defaultdict(list)
    
    for subdir in os.listdir(args.base_dir):
        sub_path = os.path.join(args.base_dir, subdir)
        if not os.path.isdir(sub_path):
            continue
        
        if subdir not in mapping_df.index:
            continue  # skip if not found in mapping
        
        # Extract mapping info
        code = mapping_df.loc[subdir, "ONCOTREE"]
        main_type = mapping_df.loc[subdir, "ONCOTREE_MAIN"]
        related = mapping_df.loc[subdir, "ONCOTREE_RELATED"]

        # Load OncoKB suggestions
        oncokb_path = os.path.join(sub_path, "oncokb_final.tsv")
        if os.path.exists(oncokb_path):
            oncokb_df = pd.read_csv(oncokb_path, sep="\t")
            oncokb_df = oncokb_df.dropna(subset=["SCORE"])
            if oncokb_df.empty:
                oncokb_dict[main_type].append("no")
            else:
                min_score = oncokb_df["SCORE"].astype(float).min()
                if min_score in [1, 2]:
                    oncokb_dict[main_type].append("high")
                else:
                    oncokb_dict[main_type].append("no")

        else:
            oncokb_dict[main_type].append("no")

        # Load LLM suggestions
        llm_path = os.path.join(sub_path, f"llm_{args.run_id}_drug_repurposing_reannotated_full.tsv")
        if os.path.exists(llm_path):
            llm_df = pd.read_csv(llm_path, sep="\t")
            llm_df = llm_df[llm_df["RESISTANCE_GT"].astype(str) == "6"]
            print(llm_path)
            print(llm_df.columns)
            if llm_df.empty:
                llm_dict[main_type].append("no")
                continue
            if "RE_EVALUATION" not in llm_df.columns:
                llm_dict[main_type].append("no")
                continue

            llm_df = llm_df.dropna(subset="RE_EVALUATION")
            llm_df = llm_df[llm_df["RE_EVALUATION"].astype(int).lt(2)]
            llm_df = llm_df.dropna(subset=["ANNOTATION"])
            related_set = set(related.split(","))

            def has_related_disease(row):
                diseases = str(row).split(",")
                return any(d == code for d in diseases)
            #print(llm_df.columns)
            if "applicable_diseases" in llm_df.columns:
                llm_df = llm_df[llm_df["applicable_diseases"].apply(has_related_disease)]
                if llm_df.empty:
                    llm_dict[main_type].append("no")
                else:
                    min_annot = llm_df["ANNOTATION"].astype(float).min()
                    if min_annot < 4:
                        llm_dict[main_type].append("high")
                    else:
                        llm_dict[main_type].append("no")
            else:
                llm_dict[main_type].append("no")
        else:
            llm_dict[main_type].append("no")

    # Convert dicts to DataFrames
    def dict_to_df(d):
        df = pd.DataFrame.from_dict(d, orient="index").transpose()
        df = df.apply(pd.Series.value_counts).fillna(0).astype(int).transpose()
        
        # Ensure all expected columns exist
        for col in ["high", "no"]:
            if col not in df.columns:
                df[col] = 0
        
        # Group types with less than 2 entries into "other"
        print("before")
        print(df)
        count_per_type = df.sum(axis=1)
        print("counts per type")
        print(count_per_type)
        to_group_as_other = count_per_type[count_per_type < 4].index
        df["Main Cancer Type"] = df.index
        df.loc[to_group_as_other, "Main Cancer Type"] = "other"
        print("after")
        print(df)
        
        # Create a new dataframe that groups those less frequent types
        grouped_df = df.groupby("Main Cancer Type").sum()
        print("grouped")
        print(grouped_df)
        
        return grouped_df[["high", "no"]]


    llm_df = dict_to_df(llm_dict)
    oncokb_df = dict_to_df(oncokb_dict)

    # Plotting
    legend_labels = {
        'high': "FDA-approved or standard-of-care Treatment",
        'no': "No approved treatments for disease",
    }

    fig, ax = plt.subplots(figsize=(8, 6))

    # Initialize arrays to hold the stacked heights
    high_llm = llm_df["high"]
    high_oncokb = oncokb_df["high"] - high_llm  # Difference to make the total equal to oncokb["high"]
    no_llm = llm_df["no"]

    # Plot the stacked bars
    ax.bar(llm_df.index, high_llm, label="Treatment Found by LLM", color='#B3A50D')
    ax.bar(llm_df.index, high_oncokb, bottom=high_llm, label="Treatment Found by OncoKB only", color='#136A7C')
    ax.bar(llm_df.index, no_llm, bottom=high_llm + high_oncokb, label="No Treatment Found", color='#C2D3D6')

    # Add labels and title
    ax.set_ylabel("Number of Patients", size = 12)
    ax.set_xlabel("Main Cancer Type", size = 12)
    ax.set_title("FDA-approved Treatments Found by LLM and OncoKB")

    # Adjust the legend
    ax.legend(loc='upper right')

    plt.xticks(rotation=90)
    plt.tight_layout()
    plt.savefig("/home/ukt.ad.local/kimastd1/Daten/plots/fda_combined_stacked.png")
    plt.show()



if __name__ == "__main__":
    main()
