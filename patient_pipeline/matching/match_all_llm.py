import sys
import os
# Add the subdirectory (where the script is) to the system path
sys.path.append(os.path.dirname(__file__))    
import argparse
import json
import math
import numpy as np
import pandas as pd
import time
from io import StringIO
from pathlib import Path
from analyse_patient import analyse_patient_final    
from match_llm import get_prompt_from_patient_data    
from match_llm import call_local_llm                 
from match_llm import load_llm                      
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
    parser.add_argument('-c', '--cgc_path', default="/home/ukt.ad.local/kimastd1/Daten/Cosmic_CancerGeneCensus_v101_GRCh38.tsv", help="Path to CGC file")    
    parser.add_argument('-m', '--min_amp', type=int, default=7, help="Minimum amplification threshold")
    parser.add_argument('-M', '--max_del', type=int, default=0, help="Maximum deletion threshold")
    parser.add_argument('-p', '--table_file', default="/home/ukt.ad.local/kimastd1/Daten/prompt_table_4.tsv")    
    parser.add_argument('--model_path', default="/home/ukt.ad.local/kimastd1/models/Llama-3.1-8B-Instruct")
    parser.add_argument('--adapter_path', default="/home/ukt.ad.local/kimastd1/llama31_adapter")
    parser.add_argument('--random', action="store_true")
    parser.add_argument('-s', '--batch_size', type=int, default=1, choices=[1])    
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
 
 
def main():
 
    args = parse_input_args()
 
    
    llm = load_llm(args.model_path)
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
            patient_list_path = "/home/ukt.ad.local/kimastd1/Daten/gpt-o4.txt"    
 
            patient_list_df = pd.read_csv(patient_list_path, sep="\t", header=None)
            patient_entries = patient_list_df.iloc[:, 0].dropna().astype(str).str.strip().tolist()
 
            prompt_df = prompt_df[prompt_df["Patient"].isin(patient_entries)]
            print(prompt_df)
            if not len(prompt_df) == 10:
                print("filtering did not work")
                sys.exit()
 
        prompt_df["ALTERATIONS"] = prompt_df["ALTERATIONS"].fillna("No alterations found")
        # Create the list of prompts by concatenating values from the columns
        prompts = "Patient ID: " + prompt_df["Patient"].astype(str) + "\nDisease: " + prompt_df["DISEASE"] + "\nAlterations: " + prompt_df["ALTERATIONS"]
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
    # for i in range(0, 10, args.batch_size):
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
        json_result = call_local_llm(llm, args.adapter_path, system_instructions, prompt, use_random_seed)    
        if args.batch_size == 1:
            output_path = Path(args.base_dir) / patients[0] / f"llm_output_{args.run_id}.json"    
            print(output_path)
            with open(output_path, "w") as f:
                json.dump(json_result, f, indent=2)
        
if __name__ == '__main__':
    main()
 
#usage
#python match_all_llm.py --use_prompt_table -r {run_id}
#python match_all_llm.py --use_prompt_table -r {run_id} --adapter_path ""    
 