#reevaluate_by_llm

import argparse
import pandas as pd
from pathlib import Path
import sys
import pickle
from vllm import LLM, SamplingParams
from vllm.lora.request import LoRARequest


def ask_llm(llm, messages, sampling_params, adapter_path):
    output = llm.chat(
        messages=messages,
        sampling_params=sampling_params,
        lora_request=LoRARequest("oncology_adapter", 1, adapter_path)
    )
    return output[0].outputs[0].text.strip()


def evaluate_patient(llm, sampling_params, base_dir, patient_dir, run_id, disease_name, disease_dict, adapter_path):
    output_path = Path(base_dir) / patient_dir / f"llm_{run_id}_reevaluated.tsv"

    # Build file path
    file_path = f"{base_dir}/{patient_dir}/llm_{run_id}_output.tsv"
    print("Input path: ", file_path)

    if not Path(file_path).exists():
        print(f"Warning: Input file not found for patient {patient_dir}: {file_path}")
        return

    df = pd.read_csv(file_path, sep="\t")
    
    
        #if "RE_EVALUATION" not in df.columns:
    df["RE_EVALUATION"] = None
        #else:
        #    print("Column was already present for patient {args.patient_dir}")
        #    return
        
       
    
 
    # Neuer mapping teil mit mehr fallback damit disease sicher gefunden wird   
    # Loop through rows
    for idx, row in df.iterrows():
        print("starting evaluation")
        treatments = row["treatment"]
        alterations = str(row["treatment_basis"])
        diseases = str(row["applicable_diseases"])
    
        disease_list = [d.strip() for d in diseases.split(", ")]
        print("disease from tsv file: ", disease_list)

        disease_list_valid = []
        for disease in disease_list:
            # Wenn der Wert in der tsv ein Oncotreecode ist 
            if disease in disease_dict:
                name = disease_dict.get(disease).get("name")
                if name and not pd.isna(name):
                    disease_list_valid.append(name)
            else: 
                # Wenn der Wert in der tsv der ausgeschriebene disease name ist 
                found = False 
                for k, v in disease_dict.items():
                    if isinstance(v, dict) and v.get("name") and v.get("name").lower() == disease.lower():
                        disease_list_valid.append(v.get("name"))
                        found = True
                        break 
                if not found and disease:
                    disease_list_valid.append(disease)


        print(f"Gefundene Krankheiten: {disease_list_valid}")
        if len(disease_list_valid) == 0:
            print("Achtung: keine valide disease gefunden, überspringe Zeile")
            continue
        else:
            diseases = ",".join(disease_list_valid)
        
            

        # Prepare messages
        messages = [
            {"role": "system", "content": "You are an expert in precision oncology and drug recommendations based on patient alterations. Please evaluate the suitability for the provided biomarker-treatment combinations."},
            {"role": "user", "content": f"Would you recommend to use {treatments} for any of the disease indications: {diseases} based on the following alterations: {alterations}"}
        ]
        print(messages[1]["content"])


        # First free-form answer
        first_reply = ask_llm(llm, messages, sampling_params, adapter_path)
        print(first_reply)
        messages.append({"role": "assistant", "content": first_reply})
        
        # Now ask for yes/no
        messages.append({"role": "user", "content": "Now please only respond with yes or no. Recommend a drug (reply yes) if it is FDA approved or standard practice given the biomarker, and if there is high evidence supporting its suitability. Your judgement should be independent of the availability of other, perhaps more suitable drugs. Respond no otherwise."})
        final_reply = ask_llm(llm, messages, sampling_params, adapter_path)
        print(final_reply)

        # Convert yes/no to 1 or 4
        if final_reply.lower().startswith("yes"):
            df.at[idx, "RE_EVALUATION"] = 1
        elif final_reply.lower().startswith("no"):
            df.at[idx, "RE_EVALUATION"] = 4
        else:
            print(f"Warning: Unexpected response '{final_reply}' at row {idx}")
            df.at[idx, "RE_EVALUATION"] = None

        print(f"Row {idx} evaluated: {final_reply}")

    # Save updated file
    #output_path = f"{args.base_dir}/{args.patient_dir}/chatgpt_{args.run_id}_reevaluated.tsv"
    df.to_csv(output_path, sep="\t", index=False)
    print(f"Evaluation completed. Saved to {output_path}")



def main():
    parser = argparse.ArgumentParser(description="Evaluate drug repurposing recommendations with ChatGPT.")
    parser.add_argument("--base_dir", default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help="Base directory containing patient data")
    parser.add_argument("--patient_dir", "-i", required=True)
    parser.add_argument("--run_id", required=True)
    parser.add_argument("--disease", "-d", required=True)
    parser.add_argument('--model_path', default="/home/ukt.ad.local/kimastd1/models/Llama-3.1-8B-Instruct")
    parser.add_argument('--adapter_path', default="/home/ukt.ad.local/kimastd1/llama31_adapter")


    args = parser.parse_args()


    try: 
        with open("/home/ukt.ad.local/kimastd1/Daten/oncotree_mappings.pkl", "rb") as f: 
            disease_dict = pickle.load(f)
    except FileNotFoundError:
        print("File not found: /home/ukt.ad.local/kimastd1/Daten/oncotree_mappings.pkl")
        sys.exit(1)
    except pickle.UnpicklingError:
        print("Error")

    print("Starte llama")
    llm = LLM(
        model=args.model_path,
        enable_lora=True,
        tensor_parallel_size=1,
        gpu_memory_utilization=0.9 
    )

    sampling_params = SamplingParams(
        max_tokens=1024, 
        temperature=0.2,
        stop=["<|eot_id|>"]
    )

    evaluate_patient(
        llm=llm, 
        sampling_params=sampling_params,
        base_dir=args.base_dir,
        patient_dir=args.patient_dir,  
        run_id=args.run_id,
        disease_name=args.disease,
        disease_dict=disease_dict,
        adapter_path=args.adapter_path
    )


if __name__ == "__main__":
    main()

#python reevaluate_by_chatgpt.py -i Somatic_DNA2401204A1_01-DNA2400922A1_01 -d "Lung Adenocarcinoma"