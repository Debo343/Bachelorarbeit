# analyse_patient.py

import argparse
from pathlib import Path
import pandas as pd

from identify_fusions_of_patient import fusion_evaluator
from identify_cnvs_for_patient import cnv_evaluator
from identify_mutations_for_patient import MutationEvaluator

def parse_input_args():
    parser = argparse.ArgumentParser(description="Analyze patient genomic data")
    parser.add_argument('-b', '--base_dir', default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help="Base directory path")
    parser.add_argument('-i', '--patient_dir', required=True, help="Directory of the patient to analyze")
    parser.add_argument('-c', '--cgc_path', default="/home/ukt.ad.local/kimastd1/Daten/Cosmic_CancerGeneCensus_v101_GRCh38.tsv", help="Path to CGC file")
    parser.add_argument('-m', '--min_amp', type=int, default=7, help="Minimum amplification threshold")
    parser.add_argument('-M', '--max_del', type=int, default=0, help="Maximum deletion threshold")

    args = parser.parse_args()
    return args

def parse_tsv_file(file_path):
    try:
        return pd.read_csv(file_path, sep='\t')
    except Exception as e:
        print(f"Error parsing {file_path}: {e}")
        return pd.DataFrame()  # Return empty dataframe if error

def analyse_patient(base_dir, patient_dir, cgc_path, min_amp, max_del, pt = True):
    
    base_dir = Path(base_dir)
    patient_dir = Path(patient_dir)
    directory_path = base_dir / patient_dir

    csq_path = directory_path / "CSQ2_extracted.tsv"
    cnv_path = directory_path / "cnvs_extracted.tsv"
    fusions_path = directory_path / "fusions_extracted.tsv"

    # Parse TSV files
    # Verificar si existen los archivos antes de parsear
    if csq_path.exists():
        csq_df = parse_tsv_file(csq_path)
        # Evaluate mutations
        mut_eval = MutationEvaluator(cgc_path, csq_df)
        num_cmc, cmc_string = mut_eval.count_and_extract_CMCs()

        num_high, high_string = mut_eval.count_and_extract_HIGH()

        num_moderate, moderate_string = mut_eval.count_medium_high()
    else:
        print(f"File not found: {csq_path}")
        csq_df = None
        num_high = 0
        num_moderate = 0
        cmc_string = ""
        high_string = ""
        moderate_string = ""

    if cnv_path.exists():
        cnv_df = parse_tsv_file(cnv_path)
        # Evaluate CNVs
        cnv_eval = cnv_evaluator(cgc_path, min_amp, max_del)
        num_cnv, cnv_string = cnv_eval.evaluate_cnvs(cnv_df)
    else:
        print(f"File not found: {cnv_path}")
        cnv_df = None
        num_cnv = 0
        cnv_string = ""

    if fusions_path.exists():
        fusions_df = parse_tsv_file(fusions_path)
        # Evaluate fusions
        fusion_eval = fusion_evaluator(cgc_path)
        num_fusions, fusions_string = fusion_eval.evaluate_patient_fusions(fusions_df)

    else:
        print(f"File not found: {fusions_path}")
        fusions_df = None
        num_fusions = 0
        fusions_string = ""

    
    
   
    
    if pt:
        print(f"Number of fusions found: {num_fusions}\nFusion details: {fusions_string}")
        print(f"Number of CNVs found: {num_cnv}\nCNV details: {cnv_string}")
        print(f"Number of CMC mutations: {num_cmc}\nCMC details: {cmc_string}")
        print(f"Number of HIGH mutations: {num_high}\nHIGH details: {high_string}")
        print(f"Number of MODERATE and HIGH mutations: {num_moderate}\nMODERATE details: {moderate_string}")


    return num_fusions, num_cnv, num_cmc, num_high, num_moderate, fusions_string, cnv_string, cmc_string, high_string, moderate_string

def analyse_patient_final(base_dir, patient_dir, cgc_path, min_amp, max_del, pt = True):
    
    base_dir = Path(base_dir)
    patient_dir = Path(patient_dir)
    directory_path = base_dir / patient_dir

    csq_path = directory_path / "CSQ2_extracted.tsv"
    cnv_path = directory_path / "cnvs_extracted.tsv"
    fusions_path = directory_path / "fusions_extracted.tsv"

    # Parse TSV files
    # Verificar si existen los archivos antes de parsear
    if csq_path.exists():
        csq_df = parse_tsv_file(csq_path)
        # Evaluate mutations
        mut_eval = MutationEvaluator(cgc_path, csq_df)
        _, cmc_string = mut_eval.count_and_extract_CMCs()

    else:
        print(f"File not found: {csq_path}")
        csq_df = None
        cmc_string = ""

    if cnv_path.exists():
        cnv_df = parse_tsv_file(cnv_path)
        # Evaluate CNVs
        cnv_eval = cnv_evaluator(cgc_path, min_amp, max_del)
        num_cnv, cnv_string = cnv_eval.evaluate_cnvs(cnv_df)
    else:
        print(f"File not found: {cnv_path}")
        cnv_df = None
        num_cnv = 0
        cnv_string = ""

    if fusions_path.exists():
        fusions_df = parse_tsv_file(fusions_path)
        # Evaluate fusions
        fusion_eval = fusion_evaluator(cgc_path)
        num_fusions, fusions_string = fusion_eval.evaluate_patient_fusions(fusions_df)

    else:
        print(f"File not found: {fusions_path}")
        fusions_df = None
        num_fusions = 0
        fusions_string = ""
    
    print(cmc_string)
    print(fusions_string)
    print(cnv_string)
    all_selected_variants = ",".join([variant_string for variant_string in [cmc_string, fusions_string, cnv_string] if not variant_string == ""])
    
    return all_selected_variants
    

def main():
    args = parse_input_args()
    analyse_patient(args.base_dir, args.patient_dir, args.cgc_path, args.min_amp, args.max_del)

if __name__ == "__main__":
    main()