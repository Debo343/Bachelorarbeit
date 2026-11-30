# match_all_llm.py

# Aus MA übernommen 

# Hauptskript, startet kompletten Run 1

# Aufruf: 
    # python match_all_llm.py --use_prompt_table -r 1    -> benutzt eine zentrale Datei & run id 1 
    # python match_all_llm.py -D "../../Daten/patient_mappings.tsv" -r 1    -> benutzt Rohdaten aus Pat Ordnern & run id 1


# wen es fehler gibt evtl batchsoze entfernen 

import sys
import os
# Add the subdirectory (where the script is) to the system path 
sys.path.append(os.path.join(os.path.dirname(__file__), 'patient_pipeline/matching'))   
import argparse
import json
import math
import numpy as np
import pandas as pd
import time
from io import StringIO
from pathlib import Path
from vllm import LLM, SamplingParams
from vllm.lora.request import LoRARequest 
from analyse_patient import analyse_patient_final 
from match_llm import get_prompt_from_patient_data 
from match_llm import call_local_vllm
import chardet 
import logging 
import time 
import pickle

logging.basicConfig(
    filename='/home/ukt.ad.local/kimastd1/errors/match_all_errors.log',
    level=logging.ERROR,
    format='%(asctime)s - %(levelname)s - %(message)s'
)

RANDOM_STATE = 444

def parse_input_args():
    parser = argparse.ArgumentParser(description="Analyze patient genomic data")

    # Define common arguments
    parser.add_argument('-b', '--base_dir', default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help="Base directory path")
    parser.add_argument('-c', '--cgc_path', default="/home/ukt.ad.local/kimastd1/Daten/Cosmic_CancerGeneCensus_v101_GRCh38.tsv",  help="Path to CGC file")   
    parser.add_argument('-m', '--min_amp', type=int, default=7, help="Minimum amplification threshold")
    parser.add_argument('-M', '--max_del', type=int, default=0, help="Maximum deletion threshold")
    parser.add_argument('-p', '--table_file', default="/home/ukt.ad.local/kimastd1/Daten/prompt_table_4.tsv")
    parser.add_argument('--model_path', default="/home/ukt.ad.local/kimastd1/models/Llama-3.1-8B-Instruct")
    parser.add_argument('--adapter_path', default="/home/ukt.ad.local/kimastd1/llama31_adapter")
    parser.add_argument('--random', action="store_true")
    parser.add_argument('-s', '--batch_size', type=int, default=1)     # Nicht ändern 
    parser.add_argument('-r', '--run_id', type=int, required = True)
    parser.add_argument('--subset', action="store_true")
    parser.add_argument('--tiny', action="store_true")
    parser.add_argument('--underscore', action="store_true")
    parser.add_argument('--semicolon', action="store_true")
    parser.add_argument('--and_separator', action="store_true")
    parser.add_argument('--fda', action="store_true")


    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--use_prompt_table', action="store_true")
    group.add_argument('-D', '--disease_file', help="File to Patient ID info file. Required if not using the prompt table and not specifying the disease name")

    # Parse arguments again after adding the mutually exclusive group
    args = parser.parse_args()

    return args

def split_and_save_dataframes(df, base_dir):
    print(df)
    # List to hold the start indices of sections
    patient_start_indices = []

    # Identify rows where the first column starts with "Patient ID:"
    for idx, row in df.iterrows():
        if str(row.iloc[0]).startswith("Patient ID:"):
            patient_start_indices.append(idx)

    # Add an additional end index for the last section
    patient_start_indices.append(len(df))

    # Loop through each section and save the data
    for i in range(len(patient_start_indices) - 1):
        # Get the start and end indices for the section
        start_idx = patient_start_indices[i]
        end_idx = patient_start_indices[i + 1]

        # Extract the patient data section
        patient_data = df.iloc[start_idx:end_idx]

        # Extract the Patient ID from the first row
        patient_id_row = patient_data.iloc[0, 0]
        patient_id = patient_id_row.split(":")[1].strip()  # Extract the ID after "Patient ID:"
        print("\n")
        print(patient_data)
        # Save the split dataframe as a CSV file
        patient_data.to_csv(os.path.join(base_dir, f"{patient_id}.csv"), index=False)

# Example usage:
# split_and_save_dataframes(df, "some_path")


'''
def overrride_applicable_diseases_with_oncotree(json_result, patient_id, mappings_path):
    if not mappings_path or not os.path.exists(mappings_path):
        print(f"Mapping datei nicht gefunden")
        return json_result 

    try: 
        mappings_df = pd.read_csv(mappings_path, sep="\t")
        if "ID" not in mappings_df.columns or "ONCOTREE" not in mappings_df.columns:
            print(f"Spalten ID oderONCOTREE fehlen. vorhandenen spalten: {mappings_df.columns.tolist()}")

        match=mappings_df[mappings_df["INDEX"] == patient_id]
        if not match.empty:
            true_oncotree = str(match.iloc[0]["ONCOTREE"]).strip()
            print(f"Treffer für pat. '{patient_id}', Setze Oncotree auf: {true_oncotree}")
            for row in json_result:
                if isinstance(row, dict) and "applicable_diseases" in row:
                    row["llm_raw_applicable_diseases"] = row.get("applicable_diseases", "")
                    row["applicable_diseases"] = true_oncotree
        else: 
            print(f" kein treffer in patient_mappings.tsv für patienten ID '{patient_id}")
    except Exception as e:
        print(f"Warning: Could not override applicable_diseases: {e}")
    return json_result


def normalize_applicable_diseases(json_result, oncotree_mappings_path="/home/ukt.ad.local/kimastd1/Daten/oncotree_mappings.pkl", dict_path="/home/ukt.ad.local/kimastd1/Daten/mapping_dict_onco_cosmic.pkl"):
    name_to_id = {}
    try: 
        with open(oncotree_mappings_path, "rb") as f:
            oncotree_data = pickle.load(f)
            for code, info in oncotree_data.items():
                if isinstance(info, dict) and 'name' in info: 
                    name_to_id[info['name'].strip().lower()] = code
                if code: 
                    name_to_id[code.strip().lower()] = code 
                    name_to_id[code.strip()] = code
    except Exception as e: 
        print(f"Could not load oncotree_mappings.pkl:  {e}")

    disease_dict = {}
    try: 
        with open(dict_path, "rb") as f:
            disease_dict = pickle.load(f)
    except Exception as e: 
        print(f"Could nnot load disease dictionary:  {e}")

    for row in json_result:
        if isinstance(row,dict) and "applicable_diseases" in row:
            raw_diseases = str(row.get("applicable_diseases", "")).strip()
            row["llm_raw_applicable_diseases"]=raw_diseases
            diseases_items = [d.strip() for d in raw_diseases.split(",") if d.strip()]
            resolved_items = []

            for item in diseases_items:
                item_lower = item.lower()

                if item_lower in name_to_id:
                    resolved_items.append(name_to_id[item_lower])
                elif item in disease_dict:
                    resolved_items.append(item)
                else: 
                    matched_id = None
                    for ot_id, val in disease_dict.items():
                        if isinstance(val, dict):
                            if any(item.lower() == str(v).lower() for v in val.values() if v):
                                matched_id = ot_id
                                break 
                    if matched_id: 
                        resolved_items.append(matched_id)
                    else: 
                        resolved_items.append(item)
            row["applicable_diseases"] = ",".join(resolved_items)

    return json_result
'''

def main():

    args = parse_input_args()

    # vllm starten
    print("vllm Modell laden")
    llm = LLM(
        model=args.model_path,
        enable_lora=True,
        tensor_parallel_size=1,
        gpu_memory_utilization=0.9 
    )


    use_random_seed = True

    subdirs = ""
    with open('/home/ukt.ad.local/kimastd1/Daten/selected_subdirs.pkl', 'rb') as f:    
        subdirs = pickle.load(f)

    if args.random:
        use_random_seed = False

    if use_random_seed:
        print(f"Using random seed: {RANDOM_STATE}")

    if args.use_prompt_table:
        prompt_df = pd.read_csv(args.table_file, sep="\t")
        if args.subset:
            prompt_df = prompt_df[prompt_df["Patient"].isin(subdirs)]
            print(prompt_df)
            if not len(prompt_df) == 100:
                print("filtering did not work")
                sys.exit()
        elif args.tiny:
            patient_list_path = "/home/ukt.ad.local/kimastd1/Daten/gpt-o4.txt"     # tiny subset -> 10 Pat.   # gpt-o4.txt Datei mit den 10 Patienten

            patient_list_df = pd.read_csv(patient_list_path, sep="\t", header=None)
            patient_entries = patient_list_df.iloc[:,0].dropna().astype(str).str.strip().tolist()

            prompt_df = prompt_df[prompt_df["Patient"].isin(patient_entries)]
            print(prompt_df)
            if not len(prompt_df) == 10:
                print("filtering did not work")
                sys.exit()

        prompt_df["ALTERATIONS"] =prompt_df["ALTERATIONS"].fillna("No alterations found")
        # Create the list of prompts by concatenating values from the columns
        prompts = "Patient_ID: " + prompt_df["Patient"].astype(str) + "\nDisease: " + prompt_df["DISEASE"] + "\nAlterations: " + prompt_df["ALTERATIONS"]
        for prompt in prompts:
            print(prompt)
        patient_dirs = [(Path(args.base_dir) / patient).resolve() for patient in prompt_df["Patient"]]

    else:
        prompts = []


        # Read the disease file
        disease_df = pd.read_csv(args.disease_file, sep="\t", index_col=0)

        # Get all subdirectories (patient directories) from the base directory
        patient_dirs = [d for d in os.listdir(args.base_dir) if os.path.isdir(os.path.join(args.base_dir, d))]

        # Process each subdirectory
        for patient_dir in patient_dirs:
            # Get the disease information for the patient from the disease DataFrame
            disease = disease_df.loc[patient_dir, "ONCOTREE_MAIN"]

            # Generate the prompt using the patient directory and disease info
            prompt = get_prompt_from_patient_data(patient_dir, disease, args)


            # Append the generated prompt to the list
            prompts.append(prompt)

    # Process the prompts in batches
    #for i in range(0, 10, args.batch_size):
    system_instructions = ""
    with open("/home/ukt.ad.local/kimastd1/Daten/instructions.txt", "rb") as f:      
        raw_data = f.read()
        result = chardet.detect(raw_data)
        encoding = result['encoding']

    system_instructions = raw_data.decode(encoding)
    if args.underscore:
        system_instructions = system_instructions.replace("$", "_")

    if args.fda:
        system_instructions += "\nPlease only return treatments that are either already approved or advanced clinical studies. Avoid suggesting experimental drugs or treaments with little scientific evidence"

    print(system_instructions)
    for i in range(0, len(prompts), args.batch_size):
    #for i in range(0, 5, args.batch_size):
        # Get the batch of prompts
        batch_prompts = prompts[i:i + args.batch_size]
        patients = patient_dirs[i:i + args.batch_size]

        # Join the batch prompts into a single string with each prompt separated by a newline
        print(batch_prompts)
        prompt = "\n".join(batch_prompts)
        if args.underscore:
            prompt = prompt.replace("$", "_")
        if args.semicolon:
            prompt = prompt.replace(",", ";")
        if args.and_separator:
            prompt = prompt.replace(",", " and ")

        print("\n\n", prompt, "\n\n")
  
        # Now you can use the 'prompt' variable to do further processing (e.g., pass to a model, save, etc.)
        json_result = call_local_vllm(llm, args.adapter_path, system_instructions, prompt, use_random_seed)   


        #Überprüft die Antwort der LLM, wenn kein ONCOTREE ID sondern Klartext im Ergebnis steht, wird dieser in die ID umgewandelt 
            # Wenn geändert wird, wird der original Text der llm  in der Spalte llm_raw_applicable_diseases gespeichert, die ID in der Spalte applicable_diseases
        patient_id = patients[0].name 
    
        #mappings_path = "/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv"
        #json_result = overrride_applicable_diseases_with_oncotree(json_result, patient_id, mappings_path)
        #json_result = normalize_applicable_diseases(json_result)

        if args.batch_size == 1:
            output_path = Path(patients[0]) /  f"llm_output_{args.run_id}.json"    #davor chatgpt_output_ID.json
            print(output_path)
            with open(output_path, "w") as f:
                json.dump(json_result, f, indent=2)  
        else:
            split_and_save_dataframes(df, patients)

if __name__ == '__main__':
    main()

#usage
#python match_all_llm.py --use_prompt_table -r {run_id}(-s 3)   