import argparse
import pandas as pd
import os
from pathlib import Path
import pickle 
import sys
from matplotlib.patches import Patch



suggestion_counter_dict = {}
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
        "--resistance",
        action="store_true",
        help="Include this flag to enable resistance matching mode"
    )

    parser.add_argument(
        "--count_na",
        action="store_true",
        help="Include this flag to include None values in calculation"
    )

    parser.add_argument(
        "--full",
        action="store_true",
        help="Include this flag to include results from matching against entire kbs"
    )

    parser.add_argument(
        "--pp",
        action="store_true",
        help="Include this flag to analyse LLM results per patient"
    )

    parser.add_argument(
        "--reeval",
        action="store_true",
        help="Include this flag to analyse LLM results per patient"
    )

    parser.add_argument(
        "--high",
        action="store_true",
        help="Include this flag to only consider matches with high",
    )

    parser.add_argument(
        "--subset",
        action="store_true",
        help="Only consider subset of 100 patients"
    )
    parser.add_argument("--matches", action="store_true", help="Filter out any matches for which resistance is indicated")

    parser.add_argument("--tiny", action="store_true", help="analyse only tiny subset that way analysed with online search")
    parser.add_argument("--o4", action="store_true", help="consider o4 reevaluation")


    args = parser.parse_args()


    percentages_total = []
    percentages_disease = []
    percentages_recommended = []
    percentages_specific = []
    big_df = pd.DataFrame()  # initialize empty DataFrame

    base_dir = Path("/home/ukt.ad.local/kimastd1/Daten/patient_matching")

    if args.subset:
        with open('/home/ukt.ad.local/kimastd1/Daten/selected_subdirs.pkl', 'rb') as f:
            subdirs = pickle.load(f)
    elif args.tiny:
        patient_list_path = "/home/ukt.ad.local/kimastd1/Daten/gpt-o4.txt"

        patient_list_df = pd.read_csv(patient_list_path, sep="\t", header=None)
        patient_entries = patient_list_df.iloc[:, 0].dropna().astype(str).str.strip().tolist()
        subdirs = sorted(patient_entries)
    else:
        subdirs = sorted(os.listdir(base_dir))

    print(len(subdirs))
    for run_id in args.run_ids:
        for subdirectory in subdirs:
            drug_rep_str = "_drug_repurposing" if args.drug_repurposing else ""
            high_str = "_high" if args.high else ""
            match_str = "_matches" if args.matches else ""
            resistance_str = "_resistance" if args.resistance else ""
            
            path_str = f"/home/ukt.ad.local/kimastd1/Daten/results/{run_id}/venn_diagramm_percentages{drug_rep_str}{high_str}{match_str}"
            #if not subdirectory == "Somatic_DNA2404260A1_02-DNA2403913A1_02":
            #    continue
            subdirectory_path = base_dir / subdirectory
            if not subdirectory_path.is_dir():
                continue  # skip files

            full_ext = "_full" if args.full else ""
            eval_ext = "_reannotated" if args.reeval else ""

            if args.drug_repurposing:
                llm_path = subdirectory_path / f"llm_{run_id}_drug_repurposing_reannotated{full_ext}.tsv"
            else:
                llm_path = subdirectory_path / f"llm_{run_id}_disease_annotated_reannotated{full_ext}.tsv"
            
            print(llm_path)
            if not os.path.isfile(llm_path):
                continue
           
            # Read the TSV file into a DataFrame
            llm_df = pd.read_csv(llm_path, sep="\t")

            
            # ⬇️ Concatenate the new dataframe below the current one
            if not llm_df.empty:
                big_df = pd.concat([big_df, llm_df], ignore_index=True)
        else:
            if args.resistance:
                onco_total, cosmic_total, both_total, onco_recommended, cosmic_recommended, both_recommended, onco_reevaluated, cosmic_reevaluated, both_reevaluated, plot_data = calculate_percentage(big_df, path_str, na=args.count_na, resistance=True, high=True, matches=args.matches, o4 = args.o4)
            else:
                print(len(big_df))
                onco_total, cosmic_total, both_total, onco_recommended, cosmic_recommended, both_recommended, onco_reevaluated, cosmic_reevaluated, both_reevaluated, plot_data = calculate_percentage(big_df, path_str, na=args.count_na, hit=True, high=args.high, matches=args.matches, o4 = args.o4)

        if not args.pp:
            drug_repurposing = "_drug_repurposing" if args.drug_repurposing else ""
            reeval = "_reevaluated" if args.reeval else ""

            if args.resistance:
                path = f"/home/ukt.ad.local/kimastd1/Daten/results/{run_id}/percentage{reeval}_resistance.tsv"
            else:
                path = f"/home/ukt.ad.local/kimastd1/Daten/results/{run_id}/percentage{drug_repurposing}{reeval}.tsv"

            # Column name
            high_str = "_high" if args.high else ""
            match_str = "_matches" if args.matches else ""
            for kb in ["oncokb", "cosmic", "both"]:

                if kb == "oncokb":
                    score_total = onco_total
                    score_recommended = onco_recommended
                    score_reeval = onco_reevaluated
                elif kb == "cosmic":
                    score_total = cosmic_total
                    score_recommended = cosmic_recommended
                    score_reeval = cosmic_reevaluated
                else:
                    score_total = both_total
                    score_recommended = both_recommended
                    score_reeval = both_reevaluated
                column_name = f"Percentage_{kb}{match_str}{high_str}"
                
                
                
                # Load existing file or create new DataFrame
                if os.path.exists(path):
                    df = pd.read_csv(path, sep="\t", index_col=0)
                else:
                    df = pd.DataFrame(index=["Score_total", "Score_recommended", "Score_reeval"])

                # Fill in or update the column
                df[column_name] = [score_total, score_recommended, score_reeval]

                # Save updated file
                df.to_csv(path, sep="\t")
                
                resistance_str = "_resistance" if args.resistance else ""
                count_df = pd.DataFrame.from_dict(suggestion_counter_dict, orient='index').reset_index()
                print("COUNT DF")
                print(count_df)
                path = f"/home/ukt.ad.local/kimastd1/Daten/results/{run_id}/suggestion_counts{resistance_str}{drug_repurposing}{reeval}{match_str}{high_str}.tsv"
                #count_df.to_csv(path, sep="\t")

        final_plot(plot_data, path_str, suptitle="Reference Knowledge Bases of Treatment Suggestions")


def calculate_percentage(df, path_str, na=False, hit=False, resistance=False, high=False, matches=False, o4=False):

    score_total = None
    score_recommended = None
    score_reevaluated = None
    col = ""
    col_full = ""
    if hit:
        col = "ANNOTATION"
        col_full = "ANNOTATION_FULL"
    elif resistance:
        col = "RESISTANCE_ANNOTATION"
        col_full = "RESISTANCE_ANNOTATION_FULL"
    else:
        return None
    
    total_length = len(df)
    
    if df.empty:
        if na:
            return 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
        else:
            return None, None, None, None, None, None, None, None, None, None
    if resistance:
        df = df[df["indicated_resistance"] == "Yes"]
        total_length= len(df)

    df_na = df.dropna(subset=[col])

    if df_na.empty:
        if na:
            return 0, 0, 0, 0, 0, 0, 0, 0, 0, 0
        else:
            return None, None, None, None, None, None, None, None, None, None
    else:
        full_path = f"{path_str}_total.png"
        onco_total, cosmic_total, both_total, plot_data_total = percentage(df_na, full_path, total_length,col, col_full, setting="total", na=na, high=high, matches=matches)

    df_recommended = df_na[df_na["recommendation"] == "Yes"]
    recommended_length = len(df[df["recommendation"] == "Yes"])
    if not df_recommended.empty:
        df_recommended = df_recommended.dropna(subset=["recommendation"])
    if df_recommended.empty:
        if na:
            onco_recommended = 0
            cosmic_recommended = 0
        else:
            onco_recommended = None
            cosmic_recommended = None
    else:
        full_path = f"{path_str}_recommended.png"
        onco_recommended, cosmic_recommended, both_recommended, plot_data_recommended = percentage(df_recommended, full_path, recommended_length, col, col_full, setting="recommended", na=na, high=high, matches=matches)


    if o4: 
        reeval_col = "o4"
    else:
        reeval_col = "RE_EVALUATION"
    if reeval_col in df.columns:
        df_reeval = df_na.dropna(subset=reeval_col)
        df_reeval = df_reeval[df_reeval[reeval_col].astype(int).lt(4)]
        reeval_length = df[reeval_col].dropna().astype(int).lt(4).sum()
        
        if not df_reeval.empty:
            df_reeval = df_reeval.dropna(subset=["recommendation"])
        if df_reeval.empty:
            if na:
                cosmic_reevaluated = 0
                onco_reevaluated = 0
            else:
                onco_reevaluated = None
                cosmic_reevaluated = None
        else:
            full_path = f"{path_str}_reeval.png"
            onco_reevaluated, cosmic_reevaluated, both_reevaluated, plot_data_reeval = percentage(df_reeval, full_path, reeval_length, col, col_full, na=na, high=high)
    else: 
        cosmic_reevaluated = 0 if na else None
        onco_reevaluated = 0 if na else None

    plot_data = {"Total": plot_data_total, "Recommended": plot_data_recommended, "Reevaluated": plot_data_reeval}
        

    return onco_total, cosmic_total, both_total, onco_recommended, cosmic_recommended, both_recommended, onco_reevaluated, cosmic_reevaluated, both_reevaluated, plot_data

import matplotlib.pyplot as plt
from matplotlib_venn import venn2, venn2_circles


def percentage(df, full_path, na_length, col, col_full, setting=None, na=False, high=False, matches=False):
    global suggestion_counter_dict
    len_df = len(df)
    df = df.dropna(subset=[col])
    if matches:
        df = df[df["RESISTANCE_GT"].astype(int) == 6]

    if high:
        df = df[df[col].astype(int).lt(4)]
        onco_id_set = {1, 2}
        cosmic_id_set = {3}
    else:
        df = df[df[col].astype(int).lt(6)]
        onco_id_set = {1, 2, 4}
        cosmic_id_set = {3, 5}

    num_recommendations = len(df)
    suggestion_counter_dict[setting] = num_recommendations

    # Step 1: Split the column by ",", flatten the list and convert all entries to integers
    split_entries = df[col_full].astype(str).str.split(",").tolist()
    split_entries = [[int(float(entry)) for entry in sublist] for sublist in split_entries]

    # Step 2: Initialize sets to track IDs
    cosmic_ids = set()
    full_cosmic_ids = set()
    onco_ids = set()
    full_onco_ids = set()
    both_ids = set()

    # Step 3: Track actual IDs for cosmic, onco, and both
    for idx, sublist in enumerate(split_entries):
        cosmic_found = any(entry in cosmic_id_set for entry in sublist)
        onco_found = any(entry in onco_id_set for entry in sublist)
        
        if cosmic_found and onco_found:
            both_ids.add(idx)  # Add the index to the 'both' set
            full_cosmic_ids.add(idx)
            full_onco_ids.add(idx)
        elif cosmic_found:
            cosmic_ids.add(idx)  # Add the index to the 'cosmic' set
            full_cosmic_ids.add(idx)
        elif onco_found:
            onco_ids.add(idx)  # Add the index to the 'onco' set
            full_onco_ids.add(idx)

    # Step 4: Calculate percentages based on ID membership
    cosmic_count = len(cosmic_ids)
    onco_count = len(onco_ids)
    both_count = len(both_ids)

    cosmic_percentage = cosmic_count / num_recommendations * 100
    onco_percentage = onco_count / num_recommendations * 100
    both_percentage = both_count / num_recommendations * 100

    print(f"Cosmic ID percentage: {cosmic_percentage:.2f}%")
    print(f"Onco ID percentage: {onco_percentage:.2f}%")
    print(f"Both ID percentage: {both_percentage:.2f}%")

    # Step 5: Create the Venn diagram using actual IDs
    venn = venn2(subsets=(full_cosmic_ids, full_onco_ids), set_labels=('Cosmic IDs', 'Onco IDs'))

    venn.get_patch_by_id('10').set_color('#55824E')  # Left circle
    venn.get_patch_by_id('01').set_color('#136A7C')  # Right circle
    venn.get_patch_by_id('11').set_color('#89AEA5')  # Intersection
    #oncokb color = '#136A7C'
    #cosmic color = '#329852'
    # Optionally, add circle borders
    
    # Display the plot
    plt.title('Venn Diagram of Cosmic and Onco IDs')
    
    plt.savefig(full_path)
    plt.close()

    return onco_percentage, cosmic_percentage, both_percentage, [full_cosmic_ids, full_onco_ids]

def final_plot(data_dict, venn_path, suptitle=None):
    n = len(data_dict)
    ncols = 3
    nrows = (n + 1) // ncols  # ensure enough rows

    fig, axes = plt.subplots(nrows=nrows, ncols=ncols, figsize=(3 * ncols, 4 * nrows))
    axes = axes.flatten()

    for i, (title, (full_cosmic_ids, full_onco_ids)) in enumerate(data_dict.items()):
        ax = axes[i]

        venn = venn2(subsets=(full_cosmic_ids, full_onco_ids), set_labels=('COSMIC', 'OncoKB'), ax=ax)

        venn.get_patch_by_id('10').set_color('#55824E')  # Left circle
        venn.get_patch_by_id('01').set_color('#136A7C')  # Right circle
        venn.get_patch_by_id('11').set_color('#89AEA5')  # Intersection

        venn.get_label_by_id('10').set_fontsize(14)  # COSMIC only
        venn.get_label_by_id('01').set_fontsize(14)  # OncoKB only
        venn.get_label_by_id('11').set_fontsize(14)  # Intersection

        venn.set_labels[0].set_fontsize(16)  # "COSMIC"
        venn.set_labels[1].set_fontsize(16)

        ax.set_title(title, size=18)
        

    # Hide any unused axes
    for j in range(i + 1, len(axes)):
        fig.delaxes(axes[j])

    if suptitle:
        fig.suptitle(suptitle, fontsize=18)

    #legend_patches = [
    #    Patch(color='#55824E', label='COSMIC Only'),
    #    Patch(color='#136A7C', label='OncoKB Only'),
    #    Patch(color='#89AEA5', label='Both')
    #]
    #fig.legend(handles=legend_patches, loc='upper center', ncol=3, bbox_to_anchor=(0.5, 0.98))

    plt.tight_layout(rect=[0, 0, 1, 0.95])
    plt.savefig(venn_path)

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