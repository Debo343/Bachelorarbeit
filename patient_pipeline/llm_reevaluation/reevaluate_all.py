#reevaluate_all.py

import os
import subprocess
import pandas as pd
import argparse
import pickle
from vllm import LLM, SamplingParams
from reevaluate_by_llm import evaluate_patient

def main():
    parser = argparse.ArgumentParser(description="Evaluate drug repurposing recommendations with ChatGPT.")
    parser.add_argument("--base_dir", default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help="Base directory containing patient data")
    parser.add_argument("--run_id", required=True)
    parser.add_argument('--model_path', default="/home/ukt.ad.local/kimastd1/models/Llama-3.1-8B-Instruct")
    parser.add_argument('--adapter_path', default="/home/ukt.ad.local/kimastd1/llama31_adapter")
    parser.add_argument("--subset", action="store_true")

    args = parser.parse_args()

    disease_mappings_path = "/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv"

    base_dir = "/home/ukt.ad.local/kimastd1/Daten/patient_matching"
    disease_mappings_path = "/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv"

    # Load disease mappings
    disease_mappings = pd.read_csv(disease_mappings_path, index_col=0, sep="\t")

    try: 
        with open("/home/ukt.ad.local/kimastd1/Daten/oncotree_mappings.pkl", "rb") as f: 
            disease_dict = pickle.load(f)
    except FileNotFoundError:
        print("File not found: /home/ukt.ad.local/kimastd1/Daten/oncotree_mappings.pkl")
        import sys
        sys.exit(1)
    except pickle.UnpicklingError:
        print("Error")

    print("Starte llama")
    llm = LLM(
        model=args.model_path,
        enable_lora=True,
        tensor_parallel_size=1,
        gpu_memory_utilization=0.9,
        max_lora_rank=16,
        max_model_len=16384
    )

    sampling_params = SamplingParams(
        max_tokens=1024, 
        temperature=0.2,
        stop=["<|eot_id|>"]
    )

    if args.subset:
        with open('/home/ukt.ad.local/kimastd1/Daten/selected_subdirs.pkl', 'rb') as f: 
            subdirs = pickle.load(f)
    else: subdirs = os.listdir(args.base_dir)


    # Loop through all subdirectories
    for subdirectory in subdirs:
        sub_path = os.path.join(base_dir, subdirectory)
        if os.path.isdir(sub_path):
            # Get disease name from mapping
            if subdirectory in disease_mappings.index:
                disease_name = disease_mappings.loc[subdirectory, "ONCOTREE_NAME"]


                print(f"\n Verarbeite Patient: {subdirectory} ({disease_name})")
                evaluate_patient(
                    llm=llm, 
                    sampling_params=sampling_params,
                    base_dir=args.base_dir,
                    patient_dir=subdirectory, 
                    run_id=args.run_id,
                    disease_name=disease_name,
                    disease_dict=disease_dict,
                    adapter_path=args.adapter_path
                )
                # Print or log what we are doing
                '''
                # Run the reevaluate script
                cmd = [
                    "python",
                    "reevaluate_by_llm.py",
                    "-i", subdirectory,
                    "-d", disease_name,
                    "--run_id", args.run_id,
                    "--model_path", args.model_path,
                    "--adapter_path", args.adapter_path
                ]
                subprocess.run(cmd)
                '''
            else:
                print(f"Warning: {subdirectory} not found in disease_mappings")

if __name__ == "__main__":
    main()
