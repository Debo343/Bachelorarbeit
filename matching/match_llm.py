# match_llm.py
import sys
import os
# Add the subdirectory (where the script is) to the system path 
sys.path.append(os.path.join(os.path.dirname(__file__), 'patient_pipeline/matching'))  
import argparse
import json
import re
import math
import numpy as np
import pandas as pd
import time
import pickle 
from io import StringIO
from pathlib import Path 
from json_repair import repair_json
from analyse_patient import analyse_patient_final  

import difflib
from translate_and_extend_IDs import MappingObject

from vllm import LLM, SamplingParams
from vllm.lora.request import LoRARequest

# Skript aus MA übernommen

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


def call_local_vllm(llm, adapter_path, system_instructions, prompt, use_random_seed):
    messages = [
        {"role": "system", "content": system_instructions},
        {"role": "user", "content": prompt}
    ]

    num_retries = 3

    

    sampling_params = SamplingParams(
        temperature = 0.2,
        max_tokens=10000,
        stop=["<|eot_id|>"],
    )

    lora_req = LoRARequest("llama31_adapter", 1, adapter_path)     
    for i in range(num_retries):
        try:
            outputs = llm.chat(
                messages=messages,
                sampling_params=sampling_params,
                lora_request=lora_req
            )

            answer = outputs[0].outputs[0].text.strip()
            print("Response from vllm API:")
            print(answer, "\n\n")

            # list_of_answers = json.loads(answer)
            
            try: 
                cleaned_answer = answer.replace("```json", "").replace("```", "").strip()
                list_of_answers = json.loads(cleaned_answer)
            except Exception:
                repaired_string = repair_json(answer, return_objects=False)
                list_of_answers = json.loads(repaired_string)
                '''
                try: 
                    match = re.search(r'(\[.*\]|\{.*\})', answer, re.DOTALL)
                    if match: 
                        list_of_answers = json.loads(match.group(1))
                    else: raise ValueError("Keine JSON-Struktur gefunden")
                except Exception as inner_err:
                    print(f"Warnng: Konnte antwort nicht parsen: {inner_err}")
                    list_of_answers = [{"error": "JSONDecodeError", "raw_output": answer}]
                '''
                # Sicherstellen, dass das Ergebnis eine Liste von Dicts ist
            if isinstance(list_of_answers, dict):
                list_of_answers = [list_of_answers]
            elif not isinstance(list_of_answers, list):
                list_of_answers = []

            # --- HIER DIE VALIDIERUNG UND KORREKTUR EINBAUEN ---
            list_of_answers = clean_and_map_applicable_diseases(list_of_answers)
            # ---------------------------------------------------

            break  # Exit retry loop on success
            

            break  # Exit retry loop on success

        except Exception as e:
            logging.error(f"Attempt {i + 1} failed with {type(e).__name__}: {e}")
            if i < num_retries - 1:
                print(f"Caught {type(e)}: {e}")
                print(f"Retry in 30 seconds to get answer from local llm! ({i + 1} out of {num_retries} tries)")
                time.sleep(30)
                continue
            else:
                print(f"ERROR: Failed {num_retries} times! Execution stopped. Please investigate.")
                list_of_answers = [{"error": "ParsingError", "raew_output": str(e)}]
                #raise

    '''
    # Defensive check in case parsing or response fails all retries
    if 'list_of_answers' not in locals():
        list_of_answers = []
    '''

    # Ensure list type
    if isinstance(list_of_answers, dict):
        list_of_answers = [list_of_answers]
    elif not isinstance(list_of_answers, list):
            list_of_answers = []

    print("List of answers:")
    print(list_of_answers, "\n\n")

    return list_of_answers


def get_prompt_from_table(prompt_df, patient_id):
    patient_disease = prompt_df.loc[patient_id, "DISEASE"]
    patient_variants = prompt_df.loc[patient_id, "ALTERATIONS"]
    return f"Patient_ID: {patient_id}\nDisease: {patient_disease}\nAlterations: {patient_variants}"

def get_prompt_from_patient_data(patient_id, patient_disease, args):
    cgc_path = os.path.abspath(args.cgc_path)
    patient_variants = analyse_patient_final(args.base_dir, patient_id, cgc_path, args.min_amp, args.max_del, pt = False)
    return f"Patient_ID: {patient_id}\nDisease: {patient_disease}\nAlterations: {patient_variants}"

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


'''
#Überprüft die Antwort der LLM, wenn kein ONCOTREE ID sondern Klartext im Ergebnis steht, wird dieser in die ID umgewandelt 
# Wenn geändert wird, wird der original Text der llm  in der Spalte llm_raw_applicable_diseases gespeichert, die ID in der Spalte applicable_diseases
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

# Globales Caching für das Mapping, damit es nicht bei jedem Patienten neu geladen werden muss
_mapping_obj = None

def get_oncotree_dictionaries():
    global _mapping_obj
    if _mapping_obj is None:
        try:
            _mapping_obj = MappingObject()
        except Exception as e:
            print(f"Warnung: Konnte MappingObject nicht laden: {e}")
            return set(), {}
            
    valid_ids = set(_mapping_obj._oncotree_mappings.keys())
    name_to_id = {}
    for code, info in _mapping_obj._oncotree_mappings.items():
        if isinstance(info, dict):
            name = info.get("name")
            if name:
                name_to_id[name.lower().strip()] = code
            main = info.get("main")
            if main:
                name_to_id[main.lower().strip()] = code
    return valid_ids, name_to_id

def clean_and_map_applicable_diseases(list_of_answers):
    """
    Überprüft und korrigiert die Spalte 'applicable_diseases' anhand des OncoTrees.
    Unterstützt exakte IDs, ausgeschriebene Namen und Fuzzy Matching.
    """
    valid_ids, name_to_id = get_oncotree_dictionaries()
    if not valid_ids:
        return list_of_answers # Fallback, falls Mapping nicht verfügbar

    for item in list_of_answers:
        if not isinstance(item, dict):
            continue
            
        # Suche nach dem Spaltenschlüssel (flexibel bezüglich Groß-/Kleinschreibung)
        target_key = None
        for k in item.keys():
            if k.lower() in ["applicable_diseases", "applicable diseases", "diseases"]:
                target_key = k
                break
        
        if target_key and item[target_key]:
            raw_val = str(item[target_key])
            sub_entries = [s.strip() for s in raw_val.split(",")]
            corrected_list = []
            
            for entry in sub_entries:
                if not entry:
                    continue
                entry_clean = entry.strip()
                entry_lower = entry_clean.lower()
                
                # 1. Direkter Check: Ist es bereits eine gültige OncoTree-ID?
                if entry_clean in valid_ids or entry_clean.upper() in valid_ids:
                    corrected_list.append(entry_clean.upper())
                    continue
                    
                # 2. Check über den ausgeschriebenen Namen / Main-Typ
                if entry_lower in name_to_id:
                    corrected_list.append(name_to_id[entry_lower])
                    continue
                    
                # 3. Fuzzy Matching (Toleranz bei Tippfehlern oder ähnlichen Begriffen)
                all_candidates = list(valid_ids) + list(name_to_id.keys())
                matches = difflib.get_close_matches(entry_lower, [c.lower() for c in all_candidates], n=1, cutoff=0.75)
                
                if matches:
                    matched_str = matches[0]
                    if matched_str.upper() in valid_ids:
                        corrected_list.append(matched_str.upper())
                    elif matched_str in name_to_id:
                        corrected_list.append(name_to_id[matched_str])
                    else:
                        corrected_list.append(entry_clean)
                else:
                    # Wenn absolut nichts gefunden wird, Original beibehalten
                    corrected_list.append(entry_clean)
            
            item[target_key] = ",".join(corrected_list)
            
    return list_of_answers
    



def main():
    args = parse_input_args()

    # Pat. Daten einlesen
    patient_id = args.patient_dir

    prompt = get_prompt(args, patient_id)
    print(prompt)

    output_path = Path(args.base_dir) / "llm_results.tsv"   # davor chatgpt_results.tsv

    # vllm starten
    print("vllm Modell laden")
    llm = LLM(
        model=args.model_path,
        enable_lora=True,
        tensor_parallel_size=1,
        gpu_memory_utilization=0.9 
    )


    use_random_seed = True

    if args.random:
        use_random_seed = False

    if use_random_seed:
        print(f"Using random seed: {RANDOM_STATE}")

    with open("/home/ukt.ad.local/kimastd1/Daten/instructions.txt", "r", encoding="utf-8") as f:
        system_instructions = f.read()
    

    result_list = call_local_vllm(llm, args.adapter_path, system_instructions, prompt, use_random_seed)


    

    #mappings_path = "/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv"
    #result_list = overrride_applicable_diseases_with_oncotree(result_list, patient_id, mappings_path)
    #result_list = normalize_applicable_diseases(result_list)

    if isinstance(result_list, list):
        result_table = pd.DataFrame(result_list)
    else: 
        result_table = pd.DataFrame([result_list])
    
    result_table.to_csv(output_path, sep = "\t", index=False)
    print(f"Result table:")
    print(result_table, "\n\n")

if __name__ == '__main__':
    main()
##usage
#python match_llm.py -i Somatic_DNA2303511A1_01-DNA2303339A1_01 --use_prompt_table               
#python match_llm.py -i Somatic_DNA2303511A1_01-DNA2303339A1_01 -D "../patient_info/patient_mappings.tsv"  


#python match_llm.py -i Somatic_DNA2306192A1_01-DNA2305365A1_01 --use_prompt_table 