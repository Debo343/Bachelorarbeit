# evaluate_failures_None.py

#python evaluate Nones (reasons for failures)

# Wertet aus, warum vorhersagaen fehlgeschlagen sind 
    # 7 = unbekannte Krankheit 
    # 8 = falsche Varianten-Syntax 
    # 9 = halluzinierte Variante 

import os
import matplotlib.pyplot as plt
import argparse 
import sys
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
import numpy as np

def parse_args():
    parser = argparse.ArgumentParser(description="Run evaluator on selected patient run IDs.")

    parser.add_argument(
        "--run_ids",
        type=int,
        nargs="+",
        required=True,
        help="List of patient run IDs separated by spaces (e.g., --run_ids 101 102 103)"
    )

    parser.add_argument(
        "--eval",
        action="store_true",
        help="Include this flag to consider reevaluated results"
    )

    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument(
        "--resistance",
        action="store_true",
        help="Run the evaluation focused on resistance analysis"
    )
    group.add_argument(
        "--suggestions",
        action="store_true",
        help="Run the evaluation focused on treatment suggestion analysis"
    )
    parser.add_argument(
        "-f", "--column",
        type=int,
        choices=[0, 1, 2],
        default=0,
        help='Select filter column: 0=None, 1="recommendation", 2="RE_EVALUATION"'
    )

    return parser.parse_args()

def main():
    args = parse_args()
    big_df = pd.DataFrame()  # initialize empty DataFrame
    base_dir = Path("/home/ukt.ad.local/kimastd1/Daten/patient_matching").resolve()

    empty_df_counter = 0

    counts = {}
    percentages = []
    for run_id in args.run_ids:
        for subdirectory in sorted(os.listdir(base_dir)):
            subdirectory_path = base_dir / subdirectory
            if not subdirectory_path.is_dir():
                continue  # skip files

            eval_ext = "_reevaluated" if args.eval else ""
            llm_path = subdirectory_path / f"llm_{run_id}_drug_repurposing_reannotated_full.tsv"

            if os.path.isfile(llm_path):
                llm_df = pd.read_csv(llm_path, sep="\t")

                if llm_df.empty:
                    empty_df_counter += 1
                else:
                    
                    test = llm_df.copy()
                    test = test.dropna(subset="ANNOTATION_FULL")
                    
                    test = test[test["ANNOTATION_FULL"].astype(str).str.contains("9")]
                    if not test.empty:
                        print(subdirectory)
                        print("------------hallucinated_variants------------")
                        print(test["treatment_basis"])
                    big_df = pd.concat([big_df, llm_df], ignore_index=True)
            else:
                continue

    if big_df.empty:
        print("No data collected from any run.")
        return

    for nr in [0,1,2]:
        if args.resistance:
            cnts = analyse_failures(big_df, run_id, resistance=True, consider_filter = nr)
        elif args.suggestions:
            percentage, cnts = analyse_failures(big_df, run_id, resistance=False, consider_filter = nr)
            counts[nr] = cnts
            percentages.append(percentage)
    print("COUNTS")
    print(counts)
    visualize_failures_filter(counts, run_id)
    visualize_failures_pie(percentages, run_id, resistance=args.resistance)


def visualize_failures_pie(percentages, run_id, resistance=False):
    labels = ['Failures', 'Valid']
    colors = ['tomato', '#FFDDBD']
    resistance_ext = "_resistance" if resistance else ""
    categories = ["Total Suggestions", "Recommended Suggestions", "Reevaluated Suggestions"]
    fig, axes = plt.subplots(1, 3, figsize=(8, 3))  # 1 row, 3 columns

    for i, (percentage, title) in enumerate(zip(percentages, categories)):
        sizes = [percentage, 100 - percentage]
        startangle = -((percentage / 200) * 360)  # Center failure at 90°

        axes[i].pie(
            sizes,
            labels=None,
            autopct='%1.1f%%',
            colors=colors,
            startangle=startangle
        )
        axes[i].set_title(title)

    # Add the legend only once (on the first axes)
    fig.legend(
        labels,
        loc='lower center',
        #bbox_to_anchor=(0.98, 0.45),
        ncol=2,
        frameon=False,
        fontsize=12
    )

    plt.suptitle("Failures vs Valid Predictions Across Filters", fontsize=13)
    plt.tight_layout()
    plt.subplots_adjust(top=0.8)  # Leave space for suptitle
    plt.savefig(f"/home/ukt.ad.local/kimastd1/Daten/plots/failure_grid_pie_{run_id}_combined{resistance_ext}.png")
    plt.show()


def analyse_failures(df: pd.DataFrame, run_id: int, resistance: bool, consider_filter = 0):
    print(consider_filter)
    if resistance:
        df = df[df["indicated_resistance"] == "Yes"]
        col1 = "RESISTANCE_ANNOTATION"
        col2 = "RESISTANCE_ANNOTATION_FULL"
    else:
        col1 = "ANNOTATION"
        col2 = "ANNOTATION_FULL"

    recc = "recommendation"
    pass_filter = "Yes"
    if consider_filter == 2:
        recc = "RE_EVALUATION"
        pass_filter = "1"
        df[recc] = pd.to_numeric(df[recc], errors="coerce").astype("Int64").astype(str)
        
    # Subset of rows where col1 is None or NaN
    print(len(df))
    if consider_filter != 0:
        df = df[df[recc].astype(str) == pass_filter]
    test = df.copy()
    test = test.dropna(subset="ANNOTATION_FULL")
    
    #failures = df[df[col1].isna()]

    #failures = df.dropna(subset=[col2])
    failures = df.copy()
    print(failures[failures[col1].isna()][[col1, col2]])
    failures = failures[failures[col2].astype(str).str.contains(r"7|8|9", na=False)]
    percentage_of_failures = (len(failures) / len(df)) * 100

    print("INITIAL PERCENTAGE") 
    print(percentage_of_failures)

    print(f"{percentage_of_failures:.2f}% of the returned elements were considered syntactically or logically wrong")

    # Extract reasons
    failure_reasons = failures[col2]
    bad_mask = pd.isna(failure_reasons) | (failure_reasons.astype(str).str.strip() == "")
    if bad_mask.any():
        print("\n❌ Some failures had no explanation (empty or None in col2):")
        print(failures[bad_mask])
        sys.exit(f"[ERROR] Missing explanation for failures in run {run_id}")


    


    failure_reasons_str = failure_reasons.dropna().astype(str)

    # Split, explode, and convert
    all_codes = (
        failure_reasons_str
        .apply(lambda x: [int(float(code.strip())) for code in x.split(",") if code.strip() != ""])
        .explode()
        .astype(int)
    )

    value_counts = all_codes.value_counts().sort_index()

    # Validation: ensure only 7, 8, 9
    expected_codes = {7, 8, 9}
    observed_codes = set(value_counts.index)

    if not observed_codes.issubset(expected_codes):
        print(f"\n❌ Unexpected error codes found: {observed_codes - expected_codes}")
        sys.exit("[ERROR] Failure explanation codes must only include 7, 8, and 9.")
    
    # Count codes
    
    print("\n📊 Failure code breakdown:")
    for code, count in value_counts.items():
        print(f"Code {code}: {count} occurrences ({(count / len(df)) * 100:.2f}%)")
    
    # Ensure all expected codes are represented
    for code in expected_codes:
        if code not in value_counts:
            value_counts[code] = 0
    value_counts = value_counts.sort_index()

    print("VALUE COUNTS")
    print(value_counts)

    print("TOTAL RECCOMENEDATION")
    print(len(df))
    
    print("NUMBER OF FAILURES")
    print(len(failures))

    
    visualize_failures(percentage_of_failures, value_counts, run_id, consider_filter)
    return percentage_of_failures, value_counts / len(df)
    

def visualize_failures(percentage_of_failures: float, value_counts: pd.Series, run_id, col_nr, resistance=False):
    os.makedirs("/home/ukt.ad.local/kimastd1/Daten/plots", exist_ok=True)
    if col_nr == 1:
        ext = "_recommended"
    elif col_nr == 0:
        ext = ""
    else:
        ext = "_reevaluated"


    resistance_ext = "_resistance" if resistance else ""

    # Pie chart: failures vs non-failures
    labels = ['Failures', 'Valid']
    sizes = [percentage_of_failures, 100 - percentage_of_failures]
    
    if percentage_of_failures:
        print("PERCENTAGE")
        print(percentage_of_failures)
        print(percentage_of_failures / 2 * 360)

    # Pie chart with adjusted legend, startangle and positioning
    plt.figure(figsize=(6, 4))

    # Calculate the startangle to center the failure section at 90 degrees (pointing right)
    # If failure is the first element in your data, use this calculation:
    startangle = -((percentage_of_failures/200) * 360) # Center the failure section at 90 degrees
    #startangle = (percentage_of_failures/2) * 360
    #startangle = (percentage_of_failures/200) * 360 + 270

    plt.pie(sizes, labels=None, autopct='%1.1f%%', colors=['tomato', '#FFDDBD'], 
            startangle=startangle)

    # Add a legend outside the pie chart to avoid overlap
    plt.legend(labels, loc='upper left', bbox_to_anchor=(-0.25, 0.9))
    plt.title("Failures vs Valid Predictions")
    plt.tight_layout()
    plt.savefig(f"/home/ukt.ad.local/kimastd1/Daten/plots/failure_pie_{run_id}{ext}{resistance_ext}.png")
    plt.close()

    # Bar chart for failure reasons
    reason_labels = {
        7: "Unknown disease specification",
        8: "Invalid variant syntax",
        9: "Hallucinated variant"
    }

    reasons = [reason_labels[code] for code in value_counts.index]
    counts = value_counts.values

    plt.figure(figsize=(8, 4))
    plt.barh(reasons, counts, color='tomato')
    plt.xlabel("Number of Failures")
    plt.title("Failure Reasons Breakdown")
    plt.tight_layout()
    plt.savefig(f"/home/ukt.ad.local/kimastd1/Daten/plots/failure_bar_{run_id}{ext}{resistance_ext}.png")
    plt.close()


def visualize_failures_filter(counts_dict, run_id, resistance=False):
    os.makedirs("/home/ukt.ad.local/kimastd1/Daten/plots", exist_ok=True)

    print("COUTNS DICT")
    print(counts_dict)

    resistance_ext = "_resistance" if resistance else ""
    # Bar chart for failure reasons
    reason_labels = {
        7: "Unknown Disease Specification",
        8: "Invalid Variant Syntax",
        9: "Hallucinated Variant"
    }

    # Safely get the data for key 0
    data_0 = counts_dict.get(0)
    data_1 = counts_dict.get(1)
    data_2 = counts_dict.get(2)

    if data_0 is not None and hasattr(data_0, 'index'):
        reasons = [reason_labels.get(code, f"Unknown ({code})") for code in data_0.index]
    else:
        reasons = []

    if reasons:
        counts = data_0.values if data_0 is not None else np.zeros(len(reasons))
        counts_recommended = data_1.values if data_1 is not None else np.zeros(len(reasons))
        counts_reevaluated = data_2.values if data_2 is not None else np.zeros(len(reasons))

        # Ensure all arrays are the same length to avoid shape mismatch
        length = len(reasons)
        counts = counts[:length]
        counts_recommended = counts_recommended[:length]
        counts_reevaluated = counts_reevaluated[:length]

        # Bar positions
        y = np.arange(length)
        bar_height = 0.4  # space for both bars

        # Plot
        plt.figure(figsize=(9, 4))
        plt.barh(y - bar_height/2, counts*100, height=bar_height/3, label="All Suggestions", color='tomato')
        plt.barh(y, counts_recommended*100, height=bar_height/3, label="Recommended Suggestions", color='#C53224')
        plt.barh(y + bar_height/2, counts_reevaluated*100, height=bar_height/3, label="Reevaluated Suggestions", color='darkred')

        # Labels and formatting
        plt.yticks(y, reasons, size=12)
        plt.xlabel("Percentage of Failure Reason in Considered Suggestions", size=12)
        plt.title("Failure Reasons Breakdown")
        plt.legend(fontsize=11)
        plt.tight_layout()

        # Save
        plt.savefig(f"/home/ukt.ad.local/kimastd1/Daten/plots/failure_bar_{run_id}_combined{resistance_ext}.png")
        plt.close()


    
if __name__ == "__main__":
    main()
