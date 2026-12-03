import argparse
import pandas as pd
import os
from pathlib import Path
import tiktoken
import sys

# Token funktion stimmt noch nciht -> ist noch der chatgpt tokenizer 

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
        "--full",
        action="store_true",
        help="Include this flag to include results from matching against entire kbs"
    )


    parser.add_argument(
        "--eval",
        action="store_true",
        help="Include this flag to analyse llm results per patient"
    )

    parser.add_argument(
        "--prompt_table",
        default= "/home/ukt.ad.local/kimastd1/Daten/prompt_table_4.tsv",
        help="Prompt table path to calculate token length"
    )

    args = parser.parse_args()

    prompt_table = pd.read_csv(args.prompt_table, sep="\t", index_col=0)
    print(prompt_table.columns)
    value_dict = {}

    for run_id in args.run_ids:
        base_dir = Path("/home/ukt.ad.local/kimastd1/Daten/patient_matching")
        cnt = 0
        for subdirectory in sorted(os.listdir(base_dir)):
            cnt += 1
            #if cnt > 10:
            #    sys.exit()
            #if not subdirectory == "Somatic_DNA2404260A1_02-DNA2403913A1_02":
            #    continue
            subdirectory_path = base_dir / subdirectory
            if not subdirectory_path.is_dir():
                continue  # skip files

            full_ext = "_full" if args.full else ""
            eval_ext = "_reannotated" if args.eval else ""

            if args.drug_repurposing:
                llm_path = subdirectory_path / f"llm_{run_id}_drug_repurposing{eval_ext}{full_ext}.tsv"
            else:
                llm_path = subdirectory_path / f"llm_{run_id}_disease_annotated{eval_ext}{full_ext}.tsv"

            if not os.path.isfile(llm_path):
                continue
            print(llm_path)

            prompt = prompt_table.loc[subdirectory, "ALTERATIONS"]
            token_length = count_tokens(prompt)
            

            # Read the TSV file into a DataFrame
            llm_df = pd.read_csv(llm_path, sep="\t")

            score_total, score_specific, score_disease, score_recommended, score_reevaluated = calculate_TPR(
                llm_df, na=False, hit=True, high=False
            )
            #output = calculate_TPR(
            #    chatgpt_df, na=False, hit=True, high=False
            #)
            #print(output)
            print(score_recommended)
            print(score_reevaluated)
            value_dict[subdirectory] = {"token": token_length, "recommended": score_recommended, "reevaluated": score_reevaluated}
        plot_token_correlation(value_dict, "recommended")
        plot_token_correlation(value_dict, "reevaluated")



import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr
import os

import matplotlib.pyplot as plt
import seaborn as sns
from scipy.stats import pearsonr
import os
import numpy as np

def plot_token_correlation(patients_dict: dict, col: str = "recommended"):
    """
    Plot and save the correlation between token length and sensitivity (recommended or reevaluated),
    removing outliers only in token length using the IQR method.

    Parameters:
    - patients_dict: dict with structure {patient_id: {'token': int, 'recommended': float, 'reevaluated': float}}
    - col: str, either 'recommended' or 'reevaluated'
    """
    if col not in {"recommended", "reevaluated"}:
        raise ValueError("col must be either 'recommended' or 'reevaluated'.")

    # Extract raw data
    raw_data = [
        (data["token"], data[col])
        for data in patients_dict.values()
        if data.get("token") is not None and data.get(col) is not None
    ]

    if not raw_data:
        raise ValueError("No valid data found.")

    tokens, sensitivities = zip(*raw_data)
    tokens = np.array(tokens)
    sensitivities = np.array(sensitivities)

    # Compute IQR for token lengths
    q1, q3 = np.percentile(tokens, [25, 75])
    iqr = q3 - q1
    lower_bound = q1 - 1.5 * iqr
    upper_bound = q3 + 1.5 * iqr

    # Filter out token outliers
    mask = (tokens >= lower_bound) & (tokens <= upper_bound)
    filtered_tokens = tokens[mask]
    filtered_sensitivities = sensitivities[mask]

    # Compute correlation
    corr, p_value = pearsonr(filtered_tokens, filtered_sensitivities)

    # Plot
    plt.figure(figsize=(8, 6))
    sns.scatterplot(x=filtered_tokens, y=filtered_sensitivities)
    sns.regplot(x=filtered_tokens, y=filtered_sensitivities, scatter=False, color="red", label="Linear fit")

    plt.title(f"Token Length vs {col.capitalize()} Sensitivity\nPearson r = {corr:.2f}, p = {p_value:.2e}")
    plt.xlabel("Token Length (outliers removed)")
    plt.ylabel(f"{col.capitalize()} Sensitivity")
    plt.legend()

    # Save plot
    os.makedirs("plots", exist_ok=True)
    filename = f"/home/ukt.ad.local/kimastd1/Daten/plots/token_length_correlation_{col}.png"
    plt.tight_layout()
    plt.savefig(filename)
    plt.close()
    print(f"Plot saved to: {filename}")




def count_tokens(text: str, model: str = "gpt-4o") -> int:
    """
    Count the number of tokens in a string using OpenAI's tokenization rules.

    Parameters:
    - text: The input string to tokenize.
    - model: The model name to use for tokenization (e.g., "gpt-4o", uses same token as 4.1).

    Returns:
    - The number of tokens in the input string.
    """
    try:
        encoding = tiktoken.encoding_for_model(model)
    except KeyError:
        print("model not found")
        encoding = tiktoken.get_encoding("cl100k_base")  # fallback
    if pd.isna(text):
        return 0
    tokens = encoding.encode(text)
    return len(tokens)

def calculate_TPR(df, na=False, hit=False, resistance=False, high=False):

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
    
    if resistance:
        df = df[df["indicated_resistance"] == "Yes"]
        total_length= len(df)
    df_na = df.dropna(subset=[col])

    if df_na.empty:
        if na:
            return 0, 0, 0, 0, 0
        else:
            return None, None, None, None, None
    else:
        score_total = TPR(df_na, total_length, col,na=na, high=high)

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
        score_specific = TPR(df_specific, specific_length, col, na=na, high=high)
    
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
        score_disease = TPR(df_disease, disease_length, col, na=na, high=high)

    df_recommended = df_na[df_na["recommendation"] == "Yes"]
    recommended_length = len(df[df["recommendation"] == "Yes"])
    print(df_recommended)
    
    if not df_recommended.empty:
        df_recommended = df_recommended.dropna(subset=["recommendation"])
    if df_recommended.empty:
        if na:
            score_recommended = 0
        else:
            score_recommended = None
    else:
        score_recommended = TPR(df_recommended, recommended_length, col, na=na, high=high)



    if "RE_EVALUATION" in df.columns:
        df_reeval = df_na.dropna(subset="RE_EVALUATION")
        df_reeval = df_reeval[df_reeval["RE_EVALUATION"].astype(int).lt(4)]
        reeval_length = df["RE_EVALUATION"].dropna().astype(int).lt(4).sum()
        if not df_reeval.empty:
            df_reeval = df_reeval.dropna(subset=["recommendation"])
        if df_reeval.empty:
            score_reevaluated = 0 if na else None
        else:
            score_reevaluated = TPR(df_reeval, reeval_length, col, na=na, high=high)
    else: 
        score_reevaluated = 0 if na else None

    return score_total, score_specific, score_disease, score_recommended, score_reevaluated

def TPR(df, na_length, col, na=False, high=False):  
    if high:
        positives = df[col].astype(int).lt(4).sum()
    else:
        positives = df[col].astype(int).lt(6).sum()
    if na:
        return positives / na_length
    else:
        return positives / len(df)
    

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