#evaluate_llm.py

# benötigt
#    cosmic_reference.py
#    LLM_Evaluator.py


#problem: onco_kb_final_long.tsv ist bei (fast) allen Pat. leer -> Datei oncokb_final_long_precision_annotated.tsv die erstellt wird ist auch leer (beide sind aber auch bei MA immer leer..)


import re
from cosmic_reference import create_variant_list_snp, create_variant_list_wildtype, create_variant_list_cnv, create_variant_list_fusion, create_variant_list_noncoding
from LLM_Evaluator import LLM_Evaluator, create_drug_set
from pathlib import Path
import pandas as pd
import sys
import argparse
import os
import itertools
import pickle 
import warnings
from pandas.errors import EmptyDataError


endocrine_therapies = []
tki_drugs = []
dollar = False

hallucinated_variants = []
failure_basis_hallucinated_wildtypes = []
failure_basis_patient = []
def parse_arguments():
    parser = argparse.ArgumentParser(description="Run evaluator on selected patient run IDs.")

    parser.add_argument("--run_ids", type=int, nargs="+", required=True, help="List of patient run IDs separated by spaces (e.g., --run_ids 101 102 103)")
    parser.add_argument("--drug_repurposing", action="store_true", help="Include this flag to enable drug-repurposing mode")
    parser.add_argument("--resistance", action="store_true", help="Include this flag to enable resistance matching mode")
    parser.add_argument("--high", action="store_true", help="Include this flag to match against entire knowledgebases")
    parser.add_argument("--precision", action="store_true", help="Include this flag to calculate precision")
    parser.add_argument("--tki_path", default="/home/ukt.ad.local/kimastd1/Daten/tyrosine_kinase_inhibitors.txt", help="Path to TKI drugs")
    parser.add_argument("--endocrine_therapy_path", default="/home/ukt.ad.local/kimastd1/Daten/endocrine_therapy_drugs.txt", help="Path to endocrine drug list")
    parser.add_argument("--resistance_gt", action="store_true", help="Annotate resistance ground truths")
    parser.add_argument("--prompt_table", default="/home/ukt.ad.local/kimastd1/Daten/prompt_table_4.tsv", help="path to prompt table. Necessary to check for correctness of variants")
    parser.add_argument("--prompt_table_alt", default="/home/ukt.ad.local/kimastd1/Daten/prompt_table_4_alt.tsv", help="path to prompt table. Necessary to check for correctness of variants")  # geht nicht, datei gibts icht

    parser.add_argument("--subset", action="store_true")
    parser.add_argument("--reeval", action="store_true")
    parser.add_argument("--dollar", action="store_true")
    parser.add_argument("--cnv", action="store_true")

    args = parser.parse_args()

    # ----- Validation logic -----

    # Disallow combinations of resistance_gt, resistance, and precision together
    selected = sum([args.resistance_gt, args.resistance, args.precision])
    if selected > 1:
        parser.error("The flags --resistance_gt, --resistance, and --precision cannot be used together.")

    # If resistance_gt or resistance without --drug_repurposing → warning
    if (args.resistance_gt or args.resistance) and not args.drug_repurposing:
        warnings.warn("You specified --resistance_gt or --resistance without --drug_repurposing. This may not be intended.")

    # If precision + drug_repurposing → error
    if args.precision and args.drug_repurposing:
        parser.error("--precision cannot be used together with --drug_repurposing.")

    # If high → stop execution
    if args.high:
        sys.exit("The --high flag is currently not allowed. Exiting.")

    global dollar
    if args.dollar:
        dollar = True
    args = parser.parse_args()
    return args


def get_failure_of_hallucinated_wildtype(hallucination, evaluator):
    global failure_basis_patient
    if not "wildtype" in hallucination:
        return

    if not "$" in hallucination:
        return 
    gene = hallucination.split("$")[0]
    valid_variants = evaluator.valid_variants
    for valid_variant in valid_variants:
        if "$" in valid_variant:
            valid_genes = []
            valid_gene = valid_variant.split("$")[0]
            valid_genes.append(valid_gene)
            genes = valid_gene.split("_")
            valid_genes.extend(genes)
            valid_genes = [gene.lower() for gene in valid_genes]
            if gene.lower() in valid_genes:
                failure_basis_patient.append(valid_variant)

    
    

def annotate_treatment_classes(treatments):
    """
    COSMIC resistances include broader classes of treatments. TO match predicted diseases to resistance bases, some diseases are mapped against their treatment classes
    """
    if treatments is None:
        return set()
    
    TKI = False
    endocrine = False
    for treatment in treatments:
        if treatment.lower() in tki_drugs:
            TKI = True
        if treatment.lower() in endocrine_therapies:
            endocrine = True
    if endocrine:
        treatments.add("endocrine therapy")
    if TKI:
        treatments.add("tyrosine kinase inhibitor - ns")
    return treatments
    

def evaluate_variant_prediction(row, oncotree_id, evaluator, use_disease=False, resistance=False, precision=False):
    global hallucinated_variants
    disease_set_list = []

    def check_validity_of_variants(variants):
        pr = False
        variants = [variant for variant in variants if identify_variant(variant) is not None]
        if not variants:
            return None, "8"
        
        variants_filtered = [variant for variant in variants if evaluator.is_patient_variant(variant)]
        # If all variants are invalid, return None

        if not len(variants_filtered) == len(variants):
            incorrect_variants = [variant for variant in variants if not variant in variants_filtered]
            for incorrect_variant in incorrect_variants:
                get_failure_of_hallucinated_wildtype(incorrect_variant, evaluator)
                hallucinated_variants.append(incorrect_variant)
                
            return None, "9"
        return variants_filtered, ""

    #1. get variants
    if resistance:
        variants = re.split(r'[\s,+]+', row["resistance_basis"].strip()) if pd.notna(row["resistance_basis"]) else []
    else:
        variants = re.split(r'[\s,+]+', row["treatment_basis"].strip()) if pd.notna(row["treatment_basis"]) else []
    
    def reformat_variants(variant):
        splits = variant.split("_")
        if len(splits) < 2:
            return None
        if "fusion" in variant and not "fusions" in variant.lower():
            if len(splits) < 3:
                return None
            splits_genes = splits[:2]
            genes = "_".join(splits_genes)
            splits_dash = splits[2:]
            variant_dash = "_".join(splits_dash)
            variant = genes + "$" + variant_dash
        else:
            splits_dollar = splits[:2]
            variant_dollar = "$".join(splits_dollar)
            if len(splits) > 2:
                splits_dash = splits[2:]
                variant_dash = "_".join(splits_dash)
                variant = variant_dollar + "_" + variant_dash
            else:
                variant = variant_dollar
        return variant
    
    if dollar:
        variants = [reformat_variants(variant) for variant in variants if reformat_variants(variant) is not None]
    #2. Checke ob disease in valid keys
    if use_disease:
        diseases = [oncotree_id]
        disease_set_list = []
        valid_disease_list = []
        oncotree_ids = oncotree_id.split(";")
        for ot_id in oncotree_ids:
            ok = evaluator.get_oncotree_diseases(ot_id)
            
            if ok:
                valid_disease_list.extend(ok.split(";"))

        # Remove None values (if any) and convert the list to a set to remove duplicates
        valid_disease_set = set(filter(None, valid_disease_list))

        # Print the unique valid diseases
        disease_set_list.append(set(valid_disease_set))
    else:
        if not resistance: 
            if pd.isna(row["applicable_diseases"]):
                variants, annotations = check_validity_of_variants(variants)
                if variants is None:
                    if "9" in annotations:
                        return "6", ",".join(["7", annotations])
                    return None, ",".join(["7", annotations])
                return None, "7"
            val = row["applicable_diseases"]
            if pd.isna(val):
                diseases = []
            else: 
                diseases = str(val).split(",")
                #diseases = row["applicable_diseases"].split(",")

            # Check disease validity
            valid_diseases = [disease for disease in diseases if evaluator.is_valid_disease(disease)]

            # If all diseases are invalid, return None
            if not valid_diseases:
                variants, annotations = check_validity_of_variants(variants)

                if variants is None:
                    if "9" in annotations:
                        return "6", ",".join(["7", annotations])
                    return None, ",".join(["7", annotations])
                return None, "7"
            
            # Filter out invalid diseases
            cosmic_diseases = []
            oncotree_diseases = []
            
            disease_set_list = []
            for disease in valid_diseases:
                ok = evaluator.get_oncotree_diseases(disease)
                oncotree_diseases.append(ok)
                ca = evaluator.get_cosmic_diseases(disease)
                cosmic_diseases.append(ca)
                valid_disease_list = []

                # If ok and ca are not None, split them at ";" and add the parts to valid_disease_list
                if ok:
                    valid_disease_list.extend(ok.split(";"))
                if ca:
                    valid_disease_list.extend(ca.split(";"))

                # Remove None values (if any) and convert the list to a set to remove duplicates
                valid_disease_set = set(filter(None, valid_disease_list))

                # Print the unique valid diseases
                disease_set_list.append(set(valid_disease_set))
            cosmic_diseases = ";".join(d for d in cosmic_diseases if d.strip())
            oncotree_diseases = ";".join(d for d in oncotree_diseases if d.strip())
            evaluator.adjust_to_disease(oncotree_diseases, cosmic_diseases)
    
    #3.Filter out invalid variants
    variants, annotations = check_validity_of_variants(variants)
    if variants is None:
        if "9" in annotations:
            return "6", annotations
        return None, annotations
    if variants is None:
        return None, annotations

    #4. Extract treatments
    treatments = create_drug_set(row["treatment"])

    if resistance:
        treatments = annotate_treatment_classes(treatments)

    
    def select_correct_evaluation(classification):
        if classification == "snp":
            evaluate_snp(variant, disease, evaluator, use_disease=use_disease, resistance=resistance)
        elif classification == "cnv":
            evaluate_cnv(variant, disease, evaluator, use_disease=use_disease, resistance=resistance)
        elif classification == "fusion":
            evaluate_fusion(variant, disease, evaluator, use_disease=use_disease, resistance=resistance)
        elif classification == "wildtype":
            evaluate_wildtype(variant, disease, evaluator, use_disease=use_disease, resistance=resistance)
        elif classification == "noncoding":
            evaluate_noncoding(variant, disease, evaluator, use_disease=use_disease, resistance=resistance)
        else:
            print(f"Unknown classification {classification}. Exiting")
            sys.exit(1)


    if not resistance:
        # Generate combinations of treatments and diseases
        combinations = list(itertools.product(diseases, variants))
        
        # Append treatments to each combination
        combinations = [comb + (treatments,) for comb in combinations]

        for disease, variant, treatments in combinations:
            classification = identify_variant(variant)
            if classification is None:
                continue
            else:
                select_correct_evaluation(classification)
    else:
        for variant in variants:
            classification = identify_variant(variant)
            if classification is None:
                continue
            else:
                disease = None #invariant of disease
                select_correct_evaluation(classification)

    score, scores = evaluator.evaluate(treatments, resistance=resistance, diseases=disease_set_list)
    return score, scores

def evaluate_noncoding(gene_variant, disease, evaluator, use_disease=False, resistance=False):
    if disease is None and not resistance:
        return
    gene = gene_variant.split("$")[0]
    representations = create_variant_list_noncoding(resistance=resistance)
    if resistance:
        hgvsc_representation = annotate_noncoding_variant(gene, evaluator)
        for representation in hgvsc_representation:
            evaluator.evaluate_variant(gene, representation, noncoding=True)
    for representation in representations:
        evaluator.evaluate_variant(gene, representation)
    
def identify_variant(variant):
    pr=False
    
    variant = variant.lower()
    if not "$" in variant:
        return None
    if not len(variant.split("$")) == 2:
        return None
    for part in variant.split("$"):
        if len(part) == 0:
            return None
    if " " in variant:
        return None
    if variant.lower().endswith("fusion"):
        return "fusion"
    if variant.lower().endswith("fusions"):
        return "fusion"
    if variant.lower().endswith("amplification") or variant.lower().endswith("deletion"):
        return "cnv"
    if variant.lower().endswith("wildtype"):
        return "wildtype"
    if variant.lower().endswith("oncogenic_noncoding_variants"):
        return "noncoding"
    
    gene_variant = variant
    variant = gene_variant.split("$")[1]
    if re.search(r'\d', variant):
        return "snp"
    return None

def evaluate_snp(gene_variant, disease, evaluator, use_disease = False, resistance=False):
    if disease is None and not resistance:
        return 
    gene = gene_variant.split("$")[0]
    variant = gene_variant.split("$")[1]
    #Annotate Variant with Exon and Interpretation
    exon, consequences, is_oncogenic = annotate_variant(gene, variant, evaluator)
    #check oncokb
    results = []
    valid_representations = []
    for consequence in consequences:
        consequence_representations = create_variant_list_snp(gene, variant, exon, is_oncogenic, consequence)
        valid_representations.extend(consequence_representations)
    
    valid_representations = list(set(valid_representations))
    for representation in valid_representations:
        evaluator.evaluate_variant(gene, representation)
    #check cosmic

def evaluate_wildtype(gene_variant, disease, evaluator, use_disease=False, resistance=False):
    if disease is None and not resistance:
        return
    gene = gene_variant.split("$")[0]
    wildtype_representations = create_variant_list_wildtype()
    for representation in wildtype_representations:
        evaluator.evaluate_wildtype(gene, representation)

def annotate_variant(gene, variant, evaluator):
    """
    Annotate a variant with its associated exon (if variant in main transcript), annotated consequences of variant,
    and oncogenic status based on patient variant records.

    Args:
        gene (str): Gene name.
        variant (str): Variant identifier.
        patient_variants (pd.DataFrame): DataFrame with columns including 'GENE', 'VARIANT',
            'EXON', 'MAIN', 'Consequence', and 'VICC'.

    Returns:
        tuple: (exon (str or None), consequences (set of str), is_oncogenic (bool))
    """
    
    patient_variants = evaluator.get_variants()
    exon = None
    if variant is None:
            matches = patient_variants[(patient_variants["GENE"].str.lower() == gene.lower()) & (pd.isna(patient_variants["VARIANT"]))]
    else:
        matches = patient_variants[(patient_variants["GENE"].str.lower() == gene.lower()) & (patient_variants["VARIANT"].str.lower() == variant.lower())]

    matches_main = matches[matches["MAIN"].astype(str) == "True"]

    exons = list(set(matches_main.dropna(subset=["EXON"])["EXON"]))
    if len(exons) == 1:
        exon = exons[0]

    consequences_comb = list(set(matches["Consequence"]))
    consequences = {
        csq
        for consequence in consequences_comb if pd.notna(consequence)
        for csq in consequence.split("&")
    }
    consequences = sorted(list(consequences))

    is_oncogenic = matches["VICC"].str.lower().str.contains("oncogenic", na=False).any()

    if not exon is None:
        exon = str(int(exon))

    return exon, consequences, is_oncogenic

def annotate_fusion(gene_variant, evaluator):
    fusions = evaluator.get_fusions()
    if fusions is None:
        return []
    gene = gene_variant.split("$")[0]
    genes = gene.split("-")

    translocations = []
    if len(genes) == 2:
        gene1 = genes[0]
        gene2 = genes[1]

        # Find matching fusions in either direction

        found_fusions = fusions[
            ((fusions["gene1"].str.lower() == gene1.lower()) & (fusions["gene2"].str.lower() == gene2.lower())) |
            ((fusions["gene2"].str.lower() == gene1.lower()) & (fusions["gene1"].str.lower() == gene2.lower()))
        ]
        if not found_fusions.empty:
            for _, row in found_fusions.iterrows():
                bp1 = row["breakpoint1"]
                bp2 = row["breakpoint2"]

                # Extract chromosome parts
                chr1_part = bp1.split(":")[0].replace("chr", "").upper()
                chr2_part = bp2.split(":")[0].replace("chr", "").upper()

                numerical = []
                alphabetical = []

                for part in [chr1_part, chr2_part]:
                    if part.isdigit():
                        numerical.append(int(part))
                    elif part in {"X", "Y"}:
                        alphabetical.append(part)
                    else:
                        # Unrecognized chromosome part, skip this fusion
                        print(f"Skipping unrecognized chromosome: {part}")
                        continue

                # Generate translocation string based on what we have
                if len(numerical) == 2:
                    sorted_nums = sorted(numerical)
                    result_string = f"t({sorted_nums[0]};{sorted_nums[1]})_translocation"
                    translocations.append(result_string)

                elif len(numerical) == 1 and len(alphabetical) == 1:
                    result_string = f"t({numerical[0]};{alphabetical[0]})_translocation"
                    translocations.append(result_string)

                elif len(alphabetical) == 2:
                    sorted_alpha = sorted(alphabetical)
                    result_string = f"t({sorted_alpha[0]};{sorted_alpha[1]})_translocation"
                    translocations.append(result_string)

                else:
                    # Could not form a valid translocation
                    print(f"Skipping fusion: {chr1_part}, {chr2_part}")
                    continue

    return list(set(translocations))

def annotate_noncoding_variant(gene, evaluator):
    """
    Annotate a variant with its associated exon (if variant in main transcript), annotated consequences of variant,
    and oncogenic status based on patient variant records.

    Args:
        gene (str): Gene name.
        variant (str): Variant identifier.
        patient_variants (pd.DataFrame): DataFrame with columns including 'GENE', 'VARIANT',
            'EXON', 'MAIN', 'Consequence', and 'VICC'.

    Returns:
        tuple: (exon (str or None), consequences (set of str), is_oncogenic (bool))
    """
    patient_variants = evaluator.get_variants()
    exon = None
    # First attempt: noncoding variants (VARIANT is None)
    matches = patient_variants[
        (patient_variants["GENE"].str.lower() == gene.lower()) &
        (patient_variants["VARIANT"].isna())
    ]

    if matches.empty:
        return []
    
    # Fallback: rows where FEATURE and HGVSC are not null
    matches = matches.dropna(subset=["FEATURE", "HGVSC"])
    matches = matches[matches["VICC"].str.lower().str.contains("oncogenic")]
    if not matches.empty:
        matches["REPRESENTATION"] = matches["FEATURE"] + ":" + matches["HGVSC"]
        representation = list(set(matches["REPRESENTATION"]))
        return representation

    # If no matches found
    return []


def evaluate_fusion(gene_variant, disease, evaluator, use_disease=False, resistance=False):
    if disease is None and not resistance:
        return
    fusion_representations = create_variant_list_fusion(gene_variant)
    translocations = annotate_fusion(gene_variant, evaluator)
    fusion_representations.extend(translocations)
    for fusion in fusion_representations:
        gene = fusion.split("$")[0]
        variant = fusion.split("$")[1]
        evaluator.evaluate_variant(gene, variant)

def evaluate_cnv(gene_variant, disease, evaluator, use_disease=False, resistance=False):
    if disease is None and not resistance:
        return
    gene = gene_variant.split("$")[0]
    variant = gene_variant.split("$")[1]
    cnv_representations = create_variant_list_cnv(gene, variant)
    for cnv_representation in cnv_representations:
        gene_representation = cnv_representation.split("$")[0]
        variant_representation = cnv_representation.split("$")[1]
        evaluator.evaluate_variant(gene_representation, variant_representation)

def select_path(subdirectory, args, run_id, input_path=True):
    eval_ext = "_reevaluated" if args.reeval else "_output"
    full_ext = "_full" if not args.high else ""
    if input_path:
        if not args.drug_repurposing:
            #llm_path = subdirectory / #f"llm_{run_id}_disease_annotated_full.tsv"
            llm_path = subdirectory / f"llm_{run_id}_reannotated.tsv"
            if not llm_path.exists():
                llm_path = subdirectory / f"llm_{run_id}{eval_ext}.tsv"
        else:
            llm_path = subdirectory / f"llm_{run_id}_drug_repurposing_reannotated{full_ext}.tsv"
            if not llm_path.exists():
                llm_path = subdirectory / f"llm_{run_id}{eval_ext}.tsv"

    if not input_path:
        if not args.drug_repurposing:
            llm_path = subdirectory / f"llm_{run_id}_disease_annotated_reannotated{full_ext}.tsv"
        else:
            llm_path = subdirectory / f"llm_{run_id}_drug_repurposing_reannotated{full_ext}.tsv"
    return llm_path

def annotate_patient(subdirectory, run_ids, oncotree_id, oncotree_diseases, cosmic_diseases, evaluator, prompt, args):

    csq_path = subdirectory / "CSQ2_extracted.tsv"
    patient_csqs = load_df(csq_path)
    fusion_path = Path(subdirectory) / "fusions_extracted.tsv"

    if fusion_path.exists():
        patient_fusions = load_df(fusion_path)
    else:
        patient_fusions = None

    use_disease = not args.drug_repurposing
    resistance = args.resistance
    precision = args.precision
    if not precision:
        if use_disease:
            evaluator.adjust_to_patient(oncotree_diseases, cosmic_diseases, patient_csqs, patient_fusions, prompt)
        else:
            evaluator.adjust_to_patient_csqs(patient_csqs, patient_fusions, prompt)

    else:
        evaluator.adjust_to_patient_csqs(patient_csqs, patient_fusions, prompt)
    for run_id in run_ids:
        
        llm_path = select_path(subdirectory, args, run_id)
        llm_df = pd.read_csv(llm_path, sep="\t")
        if not precision:
            if resistance:
                llm_df["RESISTANCE_ANNOTATION"] = None
            else:
                llm_df["ANNOTATION"] = None
        if not precision:
            if not llm_df.empty:
                if resistance:
                    llm_df[["RESISTANCE_ANNOTATION", "RESISTANCE_ANNOTATION_FULL"]] = llm_df.apply(
                        lambda row: pd.Series(
                            evaluate_variant_prediction(row, oncotree_id, evaluator, use_disease=use_disease, resistance=True)
                        ), axis=1) 
                else:
                    llm_df[["ANNOTATION", "ANNOTATION_FULL"]] = llm_df.apply(lambda row: pd.Series(evaluate_variant_prediction(row, oncotree_id, evaluator, use_disease=use_disease, resistance=False)), axis=1)
                    if llm_df["ANNOTATION_FULL"].dropna().astype(str).str.contains("9").any():
                        test = llm_df.copy()
                        test = test.dropna(subset="ANNOTATION_FULL")
                        test = test[test["ANNOTATION_FULL"].astype(str).str.contains("9")]
            llm_output_path = select_path(subdirectory, args, run_id, input_path=False)
            llm_df.to_csv(llm_output_path, sep="\t", index=False)

        else:
            evaluations = {}
            for setting in ["total", "recommended", "reannotated"]:
                if setting == "recommended":
                    llm_df = llm_df[llm_df["recommendation"] == "Yes"]
                elif setting == "reannotated":
                    llm_df["RE_EVALUATION"] = llm_df["RE_EVALUATION"].fillna(4)
                    llm_df = llm_df[llm_df["RE_EVALUATION"].astype(int).lt(4)]
                    
                evaluation = evaluator.initialize_annotation(run_id, setting)
                if not llm_df.empty:
                    llm_df.apply(lambda row: evaluate_variant_prediction(row, oncotree_id, evaluator, use_disease=use_disease, resistance=False, precision=True), axis = 1)
                    evaluation_result = evaluator.evaluate_precision(run_id, setting)
                    if not evaluation_result is None:
                        evaluation = evaluation_result
                col_name = f"{setting}_{run_id}"
                evaluations[col_name] = evaluation
            evaluator.add_annotations(evaluations)
        #annotate_llm_results(df, csqs, oncotree_id, oncotree_diseases, cosmic_diseases)

def evaluate_resistance_gt(row, evaluator, kb):
    treatments = create_drug_set(row["treatment"])
    treatments = annotate_treatment_classes(treatments)
    #expand_treatments
    score = evaluator.evaluate_resistance_gt(treatments, kb)
    return score

def annotate_resistance_gt(subdirectory, evaluator, args, kb ="both"):
    for run_id in args.run_ids:
        llm_path = select_path(subdirectory, args, run_id)
        try:
            llm_df = pd.read_csv(subdirectory / llm_path, sep="\t")
        except EmptyDataError:
            print(f"Warning: {llm_path} is empty. Skipping.")
            llm_df = pd.DataFrame()  # Create empty DataFrame to avoid breaking code
        
        llm_df["RESISTANCE_GT"] = 6
        if not (evaluator.is_empty and llm_df.empty):
            evaluator.resistance_gt()
            print_result = llm_df.apply(lambda row: evaluate_resistance_gt(row, evaluator, kb=kb), axis = 1)
            if any(print_result.astype(int) == 1):
                print("RESISTACNE GT RESULT----------------------------")
                print(print_result)
            llm_df["RESISTANCE_GT"] = llm_df.apply(lambda row: evaluate_resistance_gt(row, evaluator, kb=kb), axis = 1)
     
        llm_output_path = select_path(subdirectory, args, run_id, input_path=False)
        llm_df.to_csv(llm_output_path, sep="\t", index=False)
        

def load_df(path):
    df = pd.read_csv(path, sep="\t")
    if "ABSENCE" in df.columns:
        if not pd.api.types.is_bool_dtype(df["ABSENCE"]):
            df["ABSENCE"] = df["ABSENCE"].map(lambda x: str(x).strip().lower() == "true")
    if "MAIN" in df.columns:
        if not pd.api.types.is_bool_dtype(df["MAIN"]):
            df["MAIN"] = df["MAIN"].map(lambda x: str(x).strip().lower() == "true")
    return df

def main():
    args = parse_arguments()

    global tki_drugs
    global endocrine_therapies
    global failure_basis_hallucinated_wildtypes
    global failure_basis_patient

    # Read TKI file
    with open(args.tki_path, 'r') as f:
        tki_drugs = [line.strip().lower() for line in f if line.strip()]

    # Read Endocrine Therapy file
    with open(args.endocrine_therapy_path, 'r') as f:
        endocrine_therapies = [line.strip().lower() for line in f if line.strip()]

    #write argparse that takes run_ids as input (should be several numbers separated by space in input=
    disease_mappings_path = "/home/ukt.ad.local/kimastd1/Daten/patient_mappings.tsv"
    disease_mappings = pd.read_csv(disease_mappings_path, index_col = 0, sep="\t")
    if not args.cnv:
        prompt_table = pd.read_csv(args.prompt_table, index_col = 0, sep="\t")
    else:
        prompt_table = pd.read_csv(args.prompt_table, index_col = 0, sep="\t")

    if args.high:
        oncokb = load_df("/home/ukt.ad.local/kimastd1/Daten/oncokb_high.tsv")
        cosmic = load_df("/home/ukt.ad.local/kimastd1/Daten/cosmic_high.tsv")
    elif args.resistance:
        oncokb = load_df("/home/ukt.ad.local/kimastd1/Daten/oncokb_resistances.tsv")
        cosmic = load_df("/home/ukt.ad.local/kimastd1/Daten/cosmic_resistances.tsv")
    elif not args.precision and not args.resistance_gt:
        oncokb = load_df("/home/ukt.ad.local/kimastd1/Daten/oncokb.tsv")
        cosmic = load_df("/home/ukt.ad.local/kimastd1/Daten/cosmic.tsv")
    # else: do nothing — oncokb and cosmic remain None
        
    try:
        with open("/home/ukt.ad.local/kimastd1/Daten/mapping_dict_onco_cosmic.pkl", "rb") as f:
            disease_dict = pickle.load(f)
    except FileNotFoundError:
        print("File not found: /home/ukt.ad.local/kimastd1/Daten/oncotree_mappings.pkl")
        sys.exit(1)
    except pickle.UnpicklingError:
        print("Error: Could not unpickle the file.")
        sys.exit(1)
    
    if not args.precision and not args.resistance_gt:
        evaluator = LLM_Evaluator(oncokb, cosmic, disease_dict)
        if args.resistance:
            evaluator.activate_resistance_mode()
    base_dir = Path("/home/ukt.ad.local/kimastd1/Daten/patient_matching").resolve()
    use_disease = not args.drug_repurposing
    if args.subset:
        with open('/home/ukt.ad.local/kimastd1/Daten/selected_subdirs.pkl', 'rb') as f:
            subdirectories = pickle.load(f)
    else:
        subdirectories = sorted(os.listdir(base_dir))
    for subdirectory in subdirectories:
        #if not subdirectory == "Somatic_DNA2308431A1_01-DNA2308154A1_01":
        #    continue
        print(subdirectory)
        subdirectory_path = base_dir / subdirectory
        if not subdirectory_path.is_dir():
            continue
                

        prompt = prompt_table.loc[subdirectory, "ALTERATIONS"]
        if args.precision:
            if args.drug_repurposing:
                pass
            elif args.resistance:
                pass
            else:
                oncokb_path = subdirectory_path / "oncokb_final_long.tsv"
            oncokb = load_df(oncokb_path)
            is_empty = False
            if not oncokb.empty:
                oncokb = oncokb[oncokb["SCORE"].astype(int) == 1]
            if oncokb.empty:
                is_empty = True
            evaluator = LLM_Evaluator(oncokb, None, disease_dict)
            evaluator.activate_precision_mode(is_empty)
            

        if args.resistance_gt:
            oncokb_path = subdirectory_path / "oncokb_resistances.tsv"
            cosmic_path = subdirectory_path / "cosmic_possible_resistances.tsv"
            kb = ""
            if oncokb_path.exists() and cosmic_path.exists():
                oncokb = load_df(oncokb_path)
                if not oncokb.empty:
                    oncokb = oncokb.dropna(subset="SCORE")
                cosmic = load_df(cosmic_path)
                evaluator = LLM_Evaluator(oncokb, cosmic, disease_dict)
                kb="both"

            elif oncokb_path.exists() and not cosmic_path.exists():
                oncokb = load_df(oncokb_path)
                if not oncokb.empty:
                    oncokb = oncokb.dropna(subset="SCORE")
                cosmic = None
                evaluator = LLM_Evaluator(oncokb, cosmic, disease_dict)
                kb="oncokb"
        
            elif cosmic_path.exists() and not oncokb_path.exists():
                print("ONCOKB DOESNT EXIST-----------------------------------")
                cosmic = load_df(cosmic_path)
                oncokb = None
                evaluator = LLM_Evaluator(oncokb, cosmic, disease_dict)
                kb="cosmic"

            if oncokb.empty and cosmic.empty:
                evaluator.is_empty=True
            else:
                evaluator.is_empty = True
            annotate_resistance_gt(subdirectory_path, evaluator, args, kb=kb)

        # Extract values from disease_mappings DataFrame
        oncotree_id = disease_mappings.loc[subdirectory, "ONCOTREE"]
        oncotree_diseases = disease_mappings.loc[subdirectory, "ONCOTREE_RELATED"]
        cosmic_diseases = disease_mappings.loc[subdirectory, "COSMIC_RELATED"]
        if not args.resistance_gt:
            annotate_patient(subdirectory_path, args.run_ids, oncotree_id, oncotree_diseases, cosmic_diseases, evaluator, prompt, args)

        if args.precision:
            # Convert to a Path object and resolve to absolute path
            oncokb_path = Path(oncokb_path).resolve()

            # Remove suffix and append new filename
            new_filename = oncokb_path.with_suffix('').name + "_precision_annotated.tsv"
            new_path = oncokb_path.parent / new_filename

            # Save using the new absolute path
            evaluator.save_oncokb(new_path)
        else:
            evaluator.refresh(oncokb, cosmic)

        if failure_basis_patient:
            failure_basis_unique = list(set(failure_basis_patient))
            for failure_basis_uq in failure_basis_unique:
                failure_basis_hallucinated_wildtypes.append(failure_basis_uq)
                failure_basis_patient = []

    #if not args.resistance and not args.precision and args.run_ids == 4:
    hallucinations = pd.DataFrame(hallucinated_variants, columns=['Item'])
    hallucinations.to_csv('/home/ukt.ad.local/kimastd1/Daten/hallucinated_variants.tsv', index=False, sep="\t")
    failures_hallucinations = pd.DataFrame(failure_basis_hallucinated_wildtypes, columns=["Item"])
    failures_hallucinations.to_csv("/home/ukt.ad.local/kimastd1/Daten/wildtype_failure_basis.tsv", index=False, sep="\t")
        

if __name__ == "__main__":
    main()

#python evaluate_llm.py --drug_repurposing
#python evaluate_llm.py --drug_repurposing --resistance