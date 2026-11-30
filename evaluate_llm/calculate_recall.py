# calculate_recall.py

import argparse
import pandas as pd
import os
import numpy as np
from pathlib import Path
import matplotlib.pyplot as plt

def main():
    parser = argparse.ArgumentParser(description="Run evaluator on selected patient run IDs.")

    parser.add_argument(
        "--run_ids",
        type=int,
        nargs="+",
        required=True,
        help="List of patient run IDs separated by spaces (e.g., --run_ids 101 102 103)"
    )

    parser.add_argument(
        "--drug_repurposing",
        action="store_true",
        help="Include this flag to enable drug-repurposing mode"
    )


    parser.add_argument(
        "--pp",
        action="store_true",
        help="Include this flag to analyse llm results per patient"
    )


    args = parser.parse_args()

    base_dir = Path("/home/ukt.ad.local/kimastd1/Daten/patient_matching").resolve()

    percentages_total = []
    big_df = pd.DataFrame()  # initialize empty DataFrame
    oncokb_patients = 0
    patients_total = 0
    patients_recommended = 0
    patients_reevaluated = 0
    for run_id in args.run_ids:
        print(f"Analysing run id {run_id}")
        for subdirectory in sorted(os.listdir(base_dir)):
            print(subdirectory)
            subdirectory_path = base_dir / subdirectory
            if not subdirectory_path.is_dir():
                continue  # skip files

            if args.drug_repurposing:
                x = 1
                #llm_path = subdirectory_path / f"llm_{run_id}_drug_repurposing{full_ext}.tsv"
            else:
                oncokb_path = subdirectory_path / f"oncokb_final_long_precision_annotated.tsv"

            # Read the TSV file into a DataFrame
            oncokb_df = pd.read_csv(oncokb_path, sep="\t")

            
            for setting in ["total", "recommended", "reannotated"]:
                score = calculate_precision(oncokb_df, setting, run_id)
                if any(oncokb_df["VARIANT"].str.contains("Exon_19")):
                    print(subdirectory)
                    print(oncokb_df)
                if score is not None:
                    oncokb_patients += 1
                    if score > 0:
                        if setting == "total":
                            patients_total += 1
                        elif setting == "recommended":
                            patients_recommended += 1
                        else:
                            patients_reevaluated += 1

            if args.pp:
                percentages_total.append(score)
            else:
                # ⬇️ Concatenate the new dataframe below the current one
                big_df = pd.concat([big_df, oncokb_df], ignore_index=True)
        if args.pp:
           print(pd.Series(percentages_total).dropna().describe()) 
                
        else:
            for setting in ["total", "recommended", "reannotated"]:
                score = calculate_precision(big_df, setting, run_id)
                print(f"{setting} recall: ", score)

                # Step 1: Create 'comb_name'
        pd.set_option('display.max_rows', None)

# Step 1: Create 'comb_name'


        big_df["comb_name"] = np.where(
            big_df["ABSENCE"],
            "no " + big_df["GENE"] + " " + big_df["VARIANT"],
            big_df["GENE"] + " " + big_df["VARIANT"]
        )

        # Step 2: Compute counts and percentage per comb_name
        summary_df = big_df.groupby("comb_name")[f"reannotated_{run_id}"].agg(
            found=lambda x: (x == 1).sum(),
            total="count"
        ).reset_index()

        summary_df["percentage_found"] = (summary_df["found"] / summary_df["total"]) * 100

        # Step 3: Sort by percentage_found
        summary_df = summary_df.sort_values(by="total", ascending=False).iloc[:10,]

        # Step 4: Display all unique comb_name entries
        print(summary_df)

        summary_df = summary_df.sort_values(by="total", ascending=True)
        summary_df.to_csv("/home/ukt.ad.local/kimastd1/Daten/variants_recall.tsv", sep="\t", index=False)

        # Calculate 'not found'
        summary_df["not_found"] = summary_df["total"] - summary_df["found"]

        # Plot
        fig, ax = plt.subplots(figsize=(9, 4))  # Wider than tall for horizontal bars

        # Horizontal stacked bars
        ax.barh(summary_df["comb_name"], summary_df["found"], label="Found", color='#B3A50D')
        ax.barh(summary_df["comb_name"], summary_df["not_found"], left=summary_df["found"], label="Not Found", color='#136A7C')

        # Axis labels and formatting
        plt.xticks(size=11)
        plt.yticks(size=11)
        plt.xlabel("Number of Occurrences", size=11)
        plt.title("Biomarker Detection", size=13)
        plt.ylabel("Biomarker", size=11)
        plt.legend(fontsize=11)

        plt.tight_layout()
        plt.savefig("/home/ukt.ad.local/kimastd1/Daten/variants_recall.png")






        print("TOTAL PATIENTS")
        print(patients_total)
        print("RECOMMENDED PATIENTS")
        print(patients_recommended)
        print("REEVALUATED PATIENTS")
        print(patients_reevaluated)
       


def calculate_precision(df, setting, run_id):
    if df.empty:
        return None
    if not f"{setting}_{run_id}" in df.columns:
        print("not found")
    tp = df[f"{setting}_{run_id}"].astype(int).eq(1).sum()
    n = len(df)
    print(n)
    print(n)
    
    return tp / n
    

def print_averages(name, percentage):
    # Convert list to pandas Series
    series = pd.Series(percentage)

    # Drop missing values (None/NaN)
    non_missing = series.dropna()

    # Print how many values are usable
    print(f"The {name} TPR rate could be calculated for {len(non_missing)} out of {len(series)} samples.")
    
    # Print basic statistics
    print("Stats:")
    print(non_missing.describe())

main()