#sort_and_summarize.py

# Aus MA übernommen
# Einzige Änderung: leere LLM-Antworten ([]) führen nicht mehr zum Absturz,
# sondern ergeben eine leere Ergebnisdatei mit den 13 Spalten.

# sortiert gefundene Therapien/Medikamente nach medizinsicher Priorität bzw. Evidenz (z.B. ob es schon zugelassen (afmitted) ist oder in welcher klinischen Studiephase es sich befindet)
# Kann das für die Ergebnisse von oncokb, cosmic oder die llm ergebnisse machen
# speichert die sorteirten ergebnisse jewils in neuen Dateien -> cosmic_final.tsv, oncokb_final.tsv, chatgpt_..._output.tsv
# Speichert ach eine zusammenfassung -> eine zentrale summary.tsv datei propatient, die alle ergebnisse enthält
import os
import pandas as pd
import re
import argparse
from pathlib import Path
import sys
 

LLM_COLUMNS = ["#prompt", "treatment", "treatment_basis", "requirements", "approval_status", "applicable_diseases",
               "recommendation_for_patients_disease", "indicated_resistance", "resistance_basis", "sources",
               "specificity", "note", "recommendation"]
 
def parse_arguments():
    parser = argparse.ArgumentParser(description="Wrapper to run fastmatch.py with specific arguments.")
    parser.add_argument('-b', '--base_dir', default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help='Base directory')    
    parser.add_argument('-i', '--patient_dir', required=True, help='Path to the patient directory')
 
    # Add kb argument (accepts multiple values)
    parser.add_argument('--kb', nargs='+', required=True, help='Knowledge bases/LLM to use (cosmic, oncokb, llm)')    
    parser.add_argument('-r', '--run_id', required=False)
 
    args = parser.parse_args()
 
    # Validate kb arguments
    valid_kbs = {"cosmic", "oncokb", "llm"}    
    for kb in args.kb:
        if kb not in valid_kbs:
            parser.error(f"Invalid value for --kb: '{kb}'. Allowed values are: {', '.join(valid_kbs)}")
    if "llm" in args.kb and not args.run_id:    
        parser.error("Run ID is required when using 'llm' as a knowledge base.")   
 
    return args
 
files = {
    "cosmic": "cosmic_results_HM_summary_disease_match_resistances_removed.tsv",
    "oncokb": "oncokb_results_HM_summary_disease_match_resistances_removed.tsv"
    }
 
 
def sort_and_save_llm(df, output_path):    
 
    
    if df.empty:
        pd.DataFrame(columns=LLM_COLUMNS).to_csv(output_path, sep="\t", index=False)
        return [], []
 
    id_and_disease = df.iloc[0, 0]
 
    df_filtered = df.copy()  # use .copy()
    if not df_filtered.empty:
        df_filtered.iloc[0, 0] = id_and_disease
 
    drug_combinations = df_filtered["treatment"].dropna().astype(str).tolist()   
    drug_combinations_admitted = []
 
    df_filtered.to_csv(output_path, sep="\t", index=False)
 
    return drug_combinations, drug_combinations_admitted
 
def get_dev_priority(status):
    status = str(status).lower()
    if "admitted" in status:
        return 0
    elif "phase 4" in status:
        return 1
    elif "phase 3" in status:
        return 2
    elif "phase 2" in status:
        return 3
    elif "phase 1" in status:
        return 4
    else:
        return 5
 
def sort_and_save_cosmic(df, output_path):
    df_for_sorting = df.dropna(subset=["DEVELOPMENT_STATUS"]).copy()
 
    if df_for_sorting.empty:
        if "DEVELOPMENT_STATUS" in df.columns:
            cols = df.columns.tolist()
            cols.remove("DEVELOPMENT_STATUS")
            cols = cols[:1] + ["DEVELOPMENT_STATUS"] + cols[1:]
            df = df[cols]
 
        df.to_csv(output_path, sep="\t", index=False)
        return [], []
 
    # Assign sorting priority based on DEVELOPMENT_STATUS content
 
 
    df_for_sorting["DEV_SORT_ORDER"] = df_for_sorting["DEVELOPMENT_STATUS"].apply(get_dev_priority)
    df_for_sorting["ACTIONABILITY_RANK_SORT"] = df_for_sorting["ACTIONABILITY_RANK"].astype(float).astype(int)
 
    df_sorted = df_for_sorting.sort_values(by=["DEV_SORT_ORDER", "ACTIONABILITY_RANK_SORT"])
 
    sorted_indices = df_sorted["INDEX"].tolist()
    drug_combinations = df_sorted["DRUG_COMBINATION"].dropna().tolist()
 
    #admitted drugs
    admitted_mask = df_sorted["DEVELOPMENT_STATUS"].str.lower().str.contains("admitted", na=False)
    drug_combinations_admitted = df_sorted.loc[admitted_mask, "DRUG_COMBINATION"].dropna().tolist()
 
    # Reorder original df by sorted "INDEX"
    df["INDEX"] = df["INDEX"].astype(str)
    sorted_indices_str = [str(idx) for idx in sorted_indices]
    df_sorted_final = pd.concat([df[df["INDEX"] == idx] for idx in sorted_indices_str], ignore_index=True)
 
    if "DEVELOPMENT_STATUS" in df_sorted_final.columns:
        cols = df_sorted_final.columns.tolist()
        cols.remove("DEVELOPMENT_STATUS")
        cols = cols[:1] + ["DEVELOPMENT_STATUS"] + cols[1:]
        df_sorted_final = df_sorted_final[cols]
 
    df_sorted_final.to_csv(output_path, sep="\t", index=False)
    return drug_combinations, drug_combinations_admitted
 
 
def sort_and_save_oncokb(df, output_path):
    df_for_sorting = df.dropna(subset=["SCORE"]).copy()
 
    if df_for_sorting.empty:
        df.to_csv(output_path, sep="\t", index=False)
        return [], []
 
    df_for_sorting["SCORE_SORT"] = df_for_sorting["SCORE"].astype(float).astype(int)
 
    # Sort by SCORE_SORT
    df_sorted = df_for_sorting.sort_values(by="SCORE_SORT")
 
    # Extract sorted indices and drug combinations
    sorted_indices = df_sorted["INDEX"].tolist()
    drug_combinations = df_sorted["TREATMENT"].dropna().tolist()
    drug_combinations_admitted = df_sorted[df_sorted["SCORE"].astype(float) < 2]["TREATMENT"]
 
    # Sort the original dataframe based on sorted_indices
    df["INDEX"] = df["INDEX"].astype(str)
    sorted_indices_str = [str(idx) for idx in sorted_indices]
    df_sorted_final = pd.concat([df[df["INDEX"] == idx] for idx in sorted_indices_str], ignore_index=True)
 
    # Save to output path
    df_sorted_final.to_csv(output_path, sep="\t", index=False)
 
    return drug_combinations, drug_combinations_admitted
 
 
def sort_and_save(input_path, output_path, kb_type):
     # Check if input file exists
    if not os.path.exists(input_path):
        raise FileNotFoundError(f"Input file not found: {input_path}")
    if kb_type == "cosmic" or kb_type == "oncokb":
        try:
            df = pd.read_csv(input_path, sep="\t")
        except Exception as e:
            raise ValueError(f"Failed to read the input file '{input_path}': {e}")
    else:
        try:
            df = pd.read_json(input_path)
        except Exception as e:
            raise ValueError(f"Failed to read the input file '{input_path}': {e}")
        
        if df.empty:
            return sort_and_save_llm(df, output_path)
 
    if kb_type == "cosmic":
        required_columns = {"DEVELOPMENT_STATUS", "ACTIONABILITY_RANK", "INDEX", "DRUG_COMBINATION"}
    elif kb_type == "oncokb":
        required_columns = {"SCORE", "INDEX", "TREATMENT"}
    elif kb_type == "llm":   
        required_columns = {"treatment", "specificity", "recommendation"}
    else:
        raise ValueError(f"Invalid kb_type '{kb_type}'. Allowed values are: 'cosmic', 'oncokb'.")
 
    # Check that required columns exist
    missing = required_columns - set(df.columns)
    if missing:
        raise KeyError(f"Missing required columns for kb_type '{kb_type}': {', '.join(missing)}")
 
 
    if kb_type == "cosmic":
        return sort_and_save_cosmic(df, output_path)
    elif kb_type == "oncokb":
        return sort_and_save_oncokb(df, output_path)
    if kb_type == "llm":    
        return sort_and_save_llm(df, output_path)
 
def summarize_results(summary_file, results):
    # Load the file if it exists, otherwise create a new empty DataFrame
    if os.path.exists(summary_file):
        df = pd.read_csv(summary_file, sep="\t", index_col=0)
        # Convert any numeric columns to string to avoid dtype issues
        for col in ["TREATMENTS", "ADMITTED_TREATMENTS", "DRUGS", "ADMITTED_DRUGS"]:
            if col in df.columns:
                df[col] = df[col].astype(str)
                # Replace 'nan' strings with empty strings
                df[col] = df[col].replace('nan', '')
    else:
        # Create new DataFrame with string dtypes explicitly specified
        df = pd.DataFrame({
            "TREATMENTS": pd.Series(dtype="str"),
            "ADMITTED_TREATMENTS": pd.Series(dtype="str"),
            "DRUGS": pd.Series(dtype="str"),
            "ADMITTED_DRUGS": pd.Series(dtype="str")
        })
 
    # Process results
    for key in results:
        kb_results = results.get(key)
 
        # Initialize row if it doesn't exist
        if key not in df.index:
            df.loc[key] = ""
 
        # Process treatments and admitted treatments
        df.at[key, "TREATMENTS"] = ";".join(kb_results.get("treatments", []))
        df.at[key, "ADMITTED_TREATMENTS"] = ";".join(kb_results.get("admitted", []))
 
        # Process drug combinations
        combination_set = set()
        for entry in kb_results.get("treatments", []):
            drugs = sorted([d.strip().lower() for d in re.split(r"[+,]", entry)])
            combination_set.add(tuple(drugs))
 
        combination_set_admitted = set()
        for entry in kb_results.get("admitted", []):
            drugs_admitted = sorted([d.strip().lower() for d in re.split(r"[+,]", entry)])
            combination_set_admitted.add(tuple(drugs_admitted))
 
        # Extract individual drugs
        all_drugs = {drug for combo in combination_set for drug in combo}
        all_admitted_drugs = {drug for combo in combination_set_admitted for drug in combo}
 
        # Save to DataFrame
        df.at[key, "DRUGS"] = ";".join(sorted(all_drugs))
        df.at[key, "ADMITTED_DRUGS"] = ";".join(sorted(all_admitted_drugs))
 
    # Save the updated DataFrame
    df.to_csv(summary_file, sep="\t")
 
 
 
def main():
    args = parse_arguments()
 
    global files
    files["llm"] = f"llm_output_{args.run_id}.json"    
 
    results = {}
    patient_dir = Path(args.base_dir) / args.patient_dir
 
    if "cosmic" in args.kb:
        input_file = patient_dir / files.get("cosmic")
        output_file = patient_dir / "cosmic_final.tsv"
        treatments, admitted = sort_and_save(input_file, output_file, "cosmic")
        results["cosmic"] = {"treatments": treatments, "admitted": admitted}
    if "oncokb" in args.kb:
        input_file = patient_dir / files.get("oncokb")
        output_file = patient_dir / "oncokb_final.tsv"
        treatments, admitted = sort_and_save(input_file, output_file, "oncokb")
        results["oncokb"] = {"treatments": treatments, "admitted": admitted}
    if "llm" in args.kb:    
        input_file = patient_dir / files.get("llm")
        output_file = patient_dir / f"llm_{args.run_id}_output.tsv"    
        treatments, admitted = sort_and_save(input_file, output_file, "llm")
        results["llm"] = {"treatments": treatments, "admitted": admitted}
 
    summary_file = patient_dir / "summary.tsv"
    summarize_results(summary_file, results)
 
if __name__ == "__main__":
    main()
 
#usage python sort_and_summarize.py -i Somatic_DNA2300428A1_01-DNA2209796A1_01 --kb oncokb
 