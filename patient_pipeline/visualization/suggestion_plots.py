import os
import argparse
import pandas as pd
import matplotlib.pyplot as plt
from collections import Counter

def evaluate_diseases(base_dir, run_id, patient_info_path, reeval=False):
    # Load the patient info
    patient_info_df = pd.read_csv(patient_info_path, sep='\t', index_col=0)
    print("Patient info columns:", patient_info_df.columns)

    # Initialize dictionaries
    disease_evaluations_code = {}
    disease_evaluations_main = {}

    # Iterate over all subdirectories in the base directory
    for subdir, _, _ in os.walk(base_dir):
        # Skip if it's the base directory itself
        if subdir == base_dir:
            continue
        
        # Extract subdirectory name (assuming it matches patient info index)
        subdir_name = os.path.basename(subdir)
        
        # Ensure subdir_name exists as index in patient_info_df
        if subdir_name in patient_info_df.index:
            code = patient_info_df.loc[subdir_name, "ONCOTREE"]
            main_type = patient_info_df.loc[subdir_name, "ONCOTREE_MAIN"]
            
            # Load the llm output file
            file_path = os.path.join(subdir, f"llm_{run_id}_drug_repurposing_reannotated_full.tsv")
            if os.path.exists(file_path):
                df = pd.read_csv(file_path, sep='\t')
                
                # Filter the df for resistance_gt == 6
                filtered_df = df[df["RESISTANCE_GT"].astype(int) == 6]
                if filtered_df.empty:
                    disease_evaluations_code.setdefault(code, []).append("no")
                    disease_evaluations_main.setdefault(main_type, []).append("no")
                    continue
                if reeval:
                    filtered_df = filtered_df.dropna(subset=["RE_EVALUATION"])
                    filtered_df = filtered_df[filtered_df["RE_EVALUATION"].astype(int).lt(4)]
                    
                
                # Extract the minimum value of "ANNOTATION", treating as integer
                
                    

                filtered_df.loc[:, "ANNOTATION"] = pd.to_numeric(filtered_df["ANNOTATION"], errors='coerce')
                min_annotation = filtered_df["ANNOTATION"].min()
                
                # Evaluate based on the minimum annotation value for code
                if min_annotation < 4:
                    disease_evaluations_code.setdefault(code, []).append("high")
                elif min_annotation < 6:
                    disease_evaluations_code.setdefault(code, []).append("moderate")
                else:
                    disease_evaluations_code.setdefault(code, []).append("no")
                
                # Evaluate based on the minimum annotation value for main_type
                if min_annotation < 4:
                    disease_evaluations_main.setdefault(main_type, []).append("high")
                elif min_annotation < 6:
                    disease_evaluations_main.setdefault(main_type, []).append("moderate")
                else:
                    disease_evaluations_main.setdefault(main_type, []).append("no")

    # Summarize codes with fewer than 3 entries as "other"
    disease_evaluations_code = summarize_small_entries(disease_evaluations_code, threshold=4)
    disease_evaluations_main = summarize_small_entries(disease_evaluations_main, threshold=4)
    
    return disease_evaluations_code, disease_evaluations_main 

def summarize_small_entries(disease_evaluations, threshold=4):
    summarized = {}
    for disease, evaluations in disease_evaluations.items():
        if len(evaluations) < threshold:
            summarized.setdefault("other", []).extend(evaluations)
        else:
            summarized[disease] = evaluations
    return summarized

import matplotlib.pyplot as plt
import pandas as pd

def create_stacked_bar_plot(disease_evaluations_total, disease_evaluations_reeval, label, output_file):
    def get_counts(disease_evaluations):
        counts = {'high': [], 'moderate': [], 'no': []}
        diseases = []

        for disease, evaluations in disease_evaluations.items():
            counts['high'].append(evaluations.count("high"))
            counts['moderate'].append(evaluations.count("moderate"))
            counts['no'].append(evaluations.count("no"))
            diseases.append(disease)

        df = pd.DataFrame(counts, index=diseases)
        df = df.rename(columns=legend_labels)
        return df

    # Define custom colors and labels
    custom_colors = {
        "Valid Treatment of High Evidence": "#B3A50D",
        "Valid Treatment of Moderate Evidence": "#EFDF2E",
        "No Valid Treatments": "#C2D3D6"
    }

    legend_labels = {
        'high': "Valid Treatment of High Evidence",
        'moderate': "Valid Treatment of Moderate Evidence",
        'no': "No Valid Treatments"
    }

    # Get dataframes
    df_total = get_counts(disease_evaluations_total)
    df_reeval = get_counts(disease_evaluations_reeval)

    # Ensure same order of diseases in both
    common_diseases = sorted(set(df_total.index) & set(df_reeval.index))
    df_total = df_total.loc[common_diseases]
    df_reeval = df_reeval.loc[common_diseases]

    # Create subplots: 2 rows, 1 column, shared x-axis
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 14), sharex=True, gridspec_kw={'height_ratios': [1, 1]})

    # Top plot: total
    df_total.plot(kind='bar', stacked=True, color=[custom_colors[col] for col in df_total.columns], ax=ax1)
    ax1.set_title("Total Suggestions", fontsize=14)
    ax1.set_xlabel("")
    ax1.set_ylabel("Number of Patients", size=14)
    ax1.tick_params(axis='both', labelsize=14)
    

    # Bottom plot: reevaluated
    df_reeval.plot(kind='bar', stacked=True, color=[custom_colors[col] for col in df_reeval.columns], ax=ax2)
    ax2.set_title("Reevaluated Suggestions", fontsize=14)
    ax2.set_xlabel(f"Diseases Based on {label}", size=14)
    ax2.set_ylabel("Number of Patients", size=14)
    ax2.tick_params(axis='both', labelsize=14)
    ax2.set_xticklabels(common_diseases, rotation=90, ha='right')
    ax2.legend_.remove()  # remove legend from top
    # Main title
    fig.suptitle(
        f"Patients with Valid LLM-Generated Treatment Suggestions by Disease {label}",
        fontsize=16,
        y=0.99
    )

    # Add one legend only
    handles, labels_ = ax2.get_legend_handles_labels()
    ax1.legend(handles, labels_, title="Therapeutic Evidence", fontsize=14, title_fontsize=14)

    # Layout and save
    plt.tight_layout()
    plt.savefig(output_file)
    plt.close()

def main():
    # Set up argument parser
    parser = argparse.ArgumentParser(description="Evaluate diseases for drug repurposing")
    parser.add_argument("-d", "--base_dir", default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help="Base directory")
    parser.add_argument("run_id", help="Run ID for the drug repurposing task")
    parser.add_argument("--patient_info_path", default="/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv", help="Path to the patient info file")
    parser.add_argument("--reevaluated", action="store_true")
    
    args = parser.parse_args()

    total_code, total_main = evaluate_diseases(args.base_dir, args.run_id, args.patient_info_path, reeval=False)
    reeval_code, reeval_main = evaluate_diseases(args.base_dir, args.run_id, args.patient_info_path, reeval=True)
    

    #reeval_ext = "_reevaluated" if reeval else ""
    # Create a plot for disease evaluations based on code
    create_stacked_bar_plot(total_code, reeval_code, "Code", f"./performance_code_combined.png")
    
    # Create a plot for disease evaluations based on main_type
    create_stacked_bar_plot(total_main, reeval_main, "Main Type", f"./performance_main_combined.png")
    # Call the evaluation function
    

if __name__ == "__main__":
    main()
