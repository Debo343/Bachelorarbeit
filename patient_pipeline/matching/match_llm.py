# match_llm.py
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
from vllm import LLM, SamplingParams              
from vllm.lora.request import LoRARequest          
from pathlib import Path
from analyse_patient import analyse_patient_final    
import chardet                                       
 
RANDOM_STATE = 444
 
import logging
 
# Set up logging
logging.basicConfig(
    filename='/home/ukt.ad.local/kimastd1/errors/match_errors.log',    
    level=logging.ERROR,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
 
 
def parse_input_args():
    parser = argparse.ArgumentParser(description="Analyze patient genomic data")
 
    # Define common arguments
    parser.add_argument('-b', '--base_dir', default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help="Base directory path")    
    parser.add_argument('-c', '--cgc_path', default="/home/ukt.ad.local/kimastd1/Daten/Cosmic_CancerGeneCensus_v101_GRCh38.tsv", help="Path to CGC file")    
    parser.add_argument('-m', '--min_amp', type=int, default=7, help="Minimum amplification threshold")
    parser.add_argument('-M', '--max_del', type=int, default=0, help="Maximum deletion threshold")
    parser.add_argument('-i', '--patient_dir', required=True)
    parser.add_argument('-p', '--table_file', default="/home/ukt.ad.local/kimastd1/Daten/prompt_table_4.tsv")    
    parser.add_argument('--model_path', default="/home/ukt.ad.local/kimastd1/models/Llama-3.1-8B-Instruct")
    parser.add_argument('--adapter_path', default="/home/ukt.ad.local/kimastd1/llama31_adapter")
    parser.add_argument('--random', action="store_true")
 
 
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument('--use_prompt_table', action="store_true")
    group.add_argument('-d', '--disease', help="Disease name (ONCOTREE) (required if not using the prompt table)")
    group.add_argument('-D', '--disease_file', help="File to Patient ID info file. Required if not using the prompt table and not specifying the disease name")
 
    # Parse arguments again after adding the mutually exclusive group
    args = parser.parse_args()
 
    return args
 
 

def load_llm(model_path):
    return LLM(
        model=model_path,
        enable_lora=True,
        max_lora_rank=16,          
        max_model_len=16384,       
        tensor_parallel_size=1,
        gpu_memory_utilization=0.9
    )
 
 

def call_local_llm(llm, adapter_path, system_instructions, prompt, use_random_seed):
    messages = [
        {"role": "system", "content": system_instructions},
        {"role": "user", "content": prompt}
    ]
 
    num_retries = 3
 
    lora_req = LoRARequest("llama31_adapter", 1, adapter_path) if adapter_path else None    
    temperature_setting = 0.2
    for i in range(num_retries):
        try:
            # Make a request to the local llm   
            if use_random_seed:
                sampling_params = SamplingParams(
                    temperature=temperature_setting,
                    seed=RANDOM_STATE + i,    
                    max_tokens=10000
                )
            else:
                sampling_params = SamplingParams(
                    temperature=temperature_setting,
                    max_tokens=10000
                )
            outputs = llm.chat(messages=messages, sampling_params=sampling_params, lora_request=lora_req)
 
            # Extract and clean the response
            answer = outputs[0].outputs[0].text.strip()
            finish_reason = outputs[0].outputs[0].finish_reason
            used_tokens = f"prompt_tokens={len(outputs[0].prompt_token_ids)}, completion_tokens={len(outputs[0].outputs[0].token_ids)}"
 
            print("Response from llm:")    
            print(answer, "\n\n")
            print("Tokens used:", used_tokens)
            print("Finish reason:", finish_reason, "\n\n")
 
            cleaned_answer = answer.replace("```json", "").replace("`", "")
            list_of_answers = json.loads(cleaned_answer)
 
            break  # Exit retry loop on success
 
        except Exception as e:
            logging.error(f"Attempt {i + 1} failed with {type(e).__name__}: {e}")
            if i < num_retries - 1:
                print(f"Caught {type(e)}: {e}")
                print(f"Retry in 30 seconds to get answer from llm! ({i + 1} out of {num_retries} tries)")    
                time.sleep(30)
                continue
            else:
                print(f"ERROR: Failed {num_retries} times! Execution stopped. Please investigate.")
                
 
    # Defensive check in case parsing or response fails all retries
    if 'list_of_answers' not in locals():
        list_of_answers = []
 
    # Ensure list type
    if not isinstance(list_of_answers, list):
        if isinstance(list_of_answers, dict):
            list_of_answers = [list_of_answers]
 
    print("List of answers:")
    print(list_of_answers, "\n\n")
 
    return list_of_answers
 
 
def get_prompt_from_table(prompt_df, patient_id):
    patient_disease = prompt_df.loc[patient_id, "DISEASE"]
    patient_variants = prompt_df.loc[patient_id, "ALTERATIONS"]
    return f"Patient ID: {patient_id}\nDisease: {patient_disease}\nAlterations: {patient_variants}"    
 
def get_prompt_from_patient_data(patient_id, patient_disease, args):
    cgc_path = os.path.abspath(args.cgc_path)
    patient_variants = analyse_patient_final(args.base_dir, patient_id, cgc_path, args.min_amp, args.max_del, pt = False)
    return f"Patient ID: {patient_id}\nDisease: {patient_disease}\nAlterations: {patient_variants}"    
 
def get_prompt(args, patient_id):   
    prompt = ""
    if args.use_prompt_table:
        prompt_df = pd.read_csv(args.table_file, sep="\t", index_col=0)
        prompt = get_prompt_from_table(prompt_df, patient_id)   
    else:
        if args.disease:
            prompt = get_prompt_from_patient_data(patient_id, args.disease, args)
        else:
            disease_df = pd.read_csv(args.disease_file, sep="\t", index_col=0)
            disease = disease_df.loc[patient_id, "ONCOTREE_MAIN"]
            prompt = get_prompt_from_patient_data(patient_id, disease, args)
    return prompt    
 
def main():
    args = parse_input_args()
    #variant_string = anayse_patient_final()
    patient_id = args.patient_dir
 
    prompt = get_prompt(args, patient_id)
    print(prompt)
 
    output_path = Path(args.base_dir) / "llm_results.tsv"    
 
    
    llm = load_llm(args.model_path)
    use_random_seed = True
 
    if args.random:
        use_random_seed = False
 
    if use_random_seed:
        print(f"Using random seed: {RANDOM_STATE}")
 
    system_instructions = ""
    
    with open("/home/ukt.ad.local/kimastd1/Daten/instructions.txt", "rb") as f:
        raw_data = f.read()
        result = chardet.detect(raw_data)
        encoding = result['encoding']
 
    system_instructions = raw_data.decode(encoding)
 
    #prompt = create_prompt(batch_size)
    result_table = pd.DataFrame(call_local_llm(llm, args.adapter_path, system_instructions, prompt, use_random_seed))  
    result_table.to_csv(output_path, sep = "\t", index=False)
    print(f"Result table:")
    print(result_table, "\n\n")
 
if __name__ == '__main__':
    main()
##usage
#python match_llm.py -i Somatic_DNA2303511A1_01-DNA2303339A1_01 --use_prompt_table
#python match_llm.py -i Somatic_DNA2303511A1_01-DNA2303339A1_01 -D "/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv"    
 