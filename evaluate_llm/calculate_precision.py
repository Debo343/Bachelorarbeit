# calculate_precision.py 

#berehcnet precision & speichert Ergebnisse als vers. Spalten in einer ergebnistabelle + eine datei für llm ergebnis 
import argparse
import pandas as pd
import os
from pathlib import Path
import pickle 
import sys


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
        help="Include this flag to analyse llm results per patient"
    )

    parser.add_argument(
        "--reeval",
        action="store_true",
        help="Include this flag to analyse llm results per patient"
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
                print("The file could not be found")
                continue
           
            # Read the TSV file into a DataFrame
            llm_df = pd.read_csv(llm_path, sep="\t")

            if args.pp:
                if args.resistance:
                    score_total, score_specific, score_disease, score_recommended, score_reeval,_ = calculate_TPR(
                        llm_df, na=args.count_na, resistance=True, high=True, matches=args.matches
                    )
                    if score_total is not None:
                        print(subdirectory)
                        print(score_total)
    
                else:
                    score_total, score_specific, score_disease, score_recommended, score_reeval, _ = calculate_TPR(
                        llm_df, na=args.count_na, hit=True, high=args.high, matches=args.matches
                    )
                    if score_total is not None and score_reeval is not None:
                        print(subdirectory)
                        print(score_total)
                        print(score_reeval)
                    
                
                percentages_total.append(score_total)
                percentages_specific.append(score_specific)
                percentages_disease.append(score_disease)
                percentages_recommended.append(score_recommended)
            else:
                # ⬇️ Concatenate the new dataframe below the current one
                print(llm_df)
                if not llm_df.empty:
                    big_df = pd.concat([big_df, llm_df], ignore_index=True)
        if args.pp:
            for name, percentages in (("total", percentages_total), ("specific", percentages_specific), ("disease", percentages_disease), ("recommended", percentages_recommended)):
                print_averages(name, percentages)
        else:
            if args.resistance:
                score_total, score_specific, score_disease, score_recommended, score_reeval, score_reeval_rec = calculate_TPR(big_df, na=args.count_na, resistance=True, high=True, matches=args.matches, o4 = args.o4)
            else:
                print(len(big_df))
                score_total, score_specific, score_disease, score_recommended, score_reeval, score_reeval_rec = calculate_TPR(big_df, na=args.count_na, hit=True, high=args.high, matches=args.matches, o4 = args.o4)
                
            print("Score total: ", score_total, "; Score specific: ", score_specific, "; Score Patient Disease: ", score_disease, "; Score Recommend: ", score_recommended, "; Score Reeval: ", score_reeval, "; Score Reeval Rec: ", score_reeval_rec)

        if not args.pp:
            drug_repurposing = "_drug_repurposing" if args.drug_repurposing else ""
            reeval = "_reevaluated" if args.reeval else ""

            if args.resistance:
                path = f"/home/ukt.ad.local/kimastd1/Daten/evaluate_llm_results/precision_{run_id}_{reeval}_resistance.tsv"
            else:
                path = f"/home/ukt.ad.local/kimastd1/Daten/evaluate_llm_results/precision_{run_id}{drug_repurposing}{reeval}.tsv"

            # Column name
            high_str = "_high" if args.high else ""
            match_str = "_matches" if args.matches else ""
            column_name = f"Precision{match_str}{high_str}"

            # Load existing file or create new DataFrame
            if os.path.exists(path):
                df = pd.read_csv(path, sep="\t", index_col=0)
            else:
                df = pd.DataFrame(index=["Score_total", "Score_recommended", "Score_reeval"])

            # Fill in or update the column
            df[column_name] = [score_total, score_recommended, score_reeval]

            # Save updated file
            os.makedirs(os.path.dirname(path), exist_ok=True)
            df.to_csv(path, sep="\t")
            
            
            resistance_str = "_resistance" if args.resistance else ""
            count_df = pd.DataFrame.from_dict(suggestion_counter_dict, orient='index').reset_index()
            path = f"/home/ukt.ad.local/kimastd1/Daten/evaluate_llm_results/{run_id}/suggestion_counts{resistance_str}{drug_repurposing}{reeval}{match_str}{high_str}.tsv"
            os.makedirs(os.path.dirname(path), exist_ok=True)
            count_df.to_csv(path, sep="\t")


def calculate_TPR(df, na=False, hit=False, resistance=False, high=False, matches=False, o4=False):

    score_total = None
    score_disease = None
    score_recommended = None
    col = ""
    if hit:
        col = "ANNOTATION"
    elif resistance:
        col = "RESISTANCE_ANNOTATION"
    else:
        return None
    
    total_length = len(df)
    if total_length == 0:
        if na:
            return 0, 0, 0, 0, 0, 0
        else:
            return None, None, None, None, None, None

    if resistance:
        print(df)
        df = df[df["indicated_resistance"] == "Yes"]
        total_length= len(df)
    df_na = df.dropna(subset=[col])

    if df_na.empty:
        if na:
            return 0, 0, 0, 0, 0, 0
        else:
            return None, None, None, None, None, None
    else:
        score_total = TPR(df_na, total_length,col, setting="total", na=na, high=high, matches=matches)

    df_specific = df_na[df_na["specificity"] == "Yes"]
    specific_length = len(df[df["specificity"] == "Yes"])
    if not df_specific.empty:
        df_specific = df_specific.dropna(subset = ["specificity"])
    if df_specific.empty:
        if na:
            score_specific = 0
        else:
            score_specific = None
    else:
        score_specific = TPR(df_specific, specific_length, col, na=na, high=high, matches=matches)
    
    df_disease = df_na[df_na["recommendation_for_patients_disease"] == "Yes"]
    disease_length = len(df[df["recommendation_for_patients_disease"] == "Yes"])
    if not df_disease.empty:
        df_disease = df_disease.dropna(subset=["recommendation_for_patients_disease"])
    if df_disease.empty:
        if na:
            score_disease = 0
        else:
            score_disease = None
    else:
        score_disease = TPR(df_disease, disease_length, col, na=na, high=high, matches=matches)

    df_recommended = df_na[df_na["recommendation"] == "Yes"]
    recommended_length = len(df[df["recommendation"] == "Yes"])
    if not df_recommended.empty:
        df_recommended = df_recommended.dropna(subset=["recommendation"])
    if df_recommended.empty:
        if na:
            score_recommended = 0
        else:
            score_recommended = None
    else:
        score_recommended = TPR(df_recommended, recommended_length, col, setting="recommended", na=na, high=high, matches=matches)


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
                return score_total, score_specific, score_disease, score_recommended, 0, 0, 
            else:
                return score_total, score_specific, score_disease, score_recommended, None, None
        else:
            score_reevaluated = TPR(df_reeval, reeval_length, col, setting="reevaluated", na=na, high=high, matches=matches)
            df_reeval_recommended = df_reeval[df_reeval["recommendation"] == "Yes"]
            df_test = df[df["recommendation"] == "Yes"].dropna(subset=["recommendation",reeval_col])
            reeval_recommended_length = df[df["recommendation"] == "Yes"].dropna(subset=["recommendation","RE_EVALUATION"])["RE_EVALUATION"].astype(int).lt(4).sum
            score_reevaluated_recommended = TPR(df_reeval_recommended, reeval_recommended_length, col, na=na, high=high, matches=matches)
    else: 
        score_reevaluated = 0 if na else None
        score_reevaluated_recommended = 0 if na else None

    return score_total, score_specific, score_disease, score_recommended, score_reevaluated, score_reevaluated_recommended

def TPR(df, na_length, col, setting=None, na=False, high=False, matches=False):
    print("--------------------------------------")
    print("SETTING")
    print(setting)
    print("COL")
    print(col)
    print("MATCHES")
    print(matches)
    global suggestion_counter_dict
    len_df = len(df)
    df_initial = df.copy()
    if matches:
        df = df[df["RESISTANCE_GT"].astype(int) == 6]
        resistances = df_initial[df_initial["RESISTANCE_GT"].astype(int).lt(6)][[col, "RESISTANCE_GT"]]
        if high:
            positive_resistances = resistances[col].astype(int).lt(4).sum()
        else:
            positive_resistances = resistances[col].astype(int).lt(6).sum()
        print("POSISTIVE RESISTANCES")
        print(positive_resistances)
    if col == "RESISTANCE_ANNOTATION":
        resistances = df_initial[df_initial["RESISTANCE_ANNOTATION"].astype(int).lt(6)][["ANNOTATION", "RESISTANCE_ANNOTATION"]].dropna(subset=["ANNOTATION", "RESISTANCE_ANNOTATION"])
        positive_resistances = resistances["ANNOTATION"].astype(int).lt(6).sum()
        print(resistances)
        print("POSISTIVE RESISTANCES")
        print(positive_resistances)
        
    if high:
        positives = df[col].astype(int).lt(4).sum()
    else:
        positives = df[col].astype(int).lt(6).sum()

    print("TOTAL LENGTH")
    print(len_df)
    print("POSITIVES")
    print(positives)
    print("LENGTH AFTER RESISTNACE_GT")
    print(len(df))
    print("RESISTANCE GT")
    print(sum(df_initial["RESISTANCE_GT"].astype(float).astype(int).lt(6)))
    print("DIFFERENCE")
    print(len_df - len(df))
    

    if setting in ["total", "recommended", "reevaluated"]:
        counter_dict = {
            "total length": len_df,
            "positives": positives,
            "len_after_resistance_filter": len(df),
            "suggestions_with_known_resistances": len_df - len(df)
        }
        if matches:
            counter_dict["positive_resistances"] = positive_resistances
            
        suggestion_counter_dict[setting] = counter_dict
    if na:
        return positives / na_length
    else:
        return positives / len_df
    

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