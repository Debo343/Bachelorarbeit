# LLMGPT_Evaluator.py

import pandas as pd
import sys 
import re 


def create_drug_set(entry):
        combination_set = set()
        if pd.isna(entry):
            return None
        segments = re.split(r',|\bor\b', entry)
        for segment in segments:
            drugs = [d.strip().lower() for d in segment.split("+")]
            drugs_sorted = tuple(sorted(drugs))
            combination_set.add(drugs_sorted)
        return {drug for drug_combination in combination_set for drug in drug_combination}


class LLM_Evaluator:
    def __init__(self, oncokb: pd.DataFrame, cosmic: pd.DataFrame, disease_dict: dict):
        """
        Initialize the LLMGPTEvaluator with two dataframes.

        Parameters:
        oncokb (pd.DataFrame): A dataframe containing OncoKB data.
        cosmic (pd.DataFrame): A dataframe containing COSMIC data.
        """
       
        self.disease_dict = disease_dict
        
        if oncokb is not None:
            self.oncokb = oncokb.copy()
            self.oncokb["MATCH"] = False
        else:
            self.oncokb = pd.DataFrame(columns=["MATCH"])  # ensure MATCH column exists

        # COSMIC setup
        if cosmic is not None:
            self.cosmic = cosmic.copy()
            self.cosmic["MATCH"] = False
        else:
            self.cosmic = pd.DataFrame(columns=["MATCH"])

        self.patient_cosmic = None 
        self.patient_oncokb = None
        
        self.csqs = None  # Will be set by adjust_to_patient
        self.fusions = None

        self.found_idxs = []
        self.precision_mode = False
        self.resistance_mode = False
        self.is_empty = False

        self.cosmic_resistances = []
        self.oncokb_resistances = []

        self.prompt = None
        self.valid_variants = []

        self.kb = "both"

    def adjust_to_patient(self, oncotree_diseases: str, cosmic_diseases: str, csqs, fusions, prompt):
        """
        Adjusts the evaluator's data to match a patient's disease profile.

        Parameters:
        oncotree_diseases (str): Comma-separated OncoTree disease codes.
        cosmic_diseases (str): Comma-separated COSMIC classification IDs.
        csqs: Any object to store (e.g., consequence annotations).
        """
        self.csqs = csqs
        self.fusions = fusions

        # Convert comma-separated strings to sets of trimmed values
        oncotree_set = set(d.strip() for d in oncotree_diseases.split(';') if d.strip())
        cosmic_set = set(d.strip() for d in cosmic_diseases.split(';') if d.strip())

        # Filter and store copies of filtered versions
        self.oncokb = self.oncokb[self.oncokb["DISEASE"].isin(oncotree_set)]
        self.cosmic = self.cosmic[self.cosmic["CLASSIFICATION_ID"].isin(cosmic_set)]

        self.patient_oncokb = self.oncokb.copy()
        self.patient_cosmic = self.cosmic.copy()

        self.prompt = prompt
        if prompt is not None and not pd.isna(prompt):
            self.valid_variants = [variant.lower() for variant in prompt.split(",")]
        else:
            self.valid_variants = []
    def adjust_to_patient_csqs(self, csqs, fusions, prompt):
        self.csqs = csqs
        self.fusions = fusions

        self.prompt = prompt
        if prompt is not None and not pd.isna(prompt):
            self.valid_variants = [variant.lower() for variant in prompt.split(",")]
        else:
            self.valid_variants = []
    def adjust_to_disease(self, oncotree_diseases, cosmic_diseases):
        """
        Filters the knowledge bases by provided disease strings and stores patient-specific copies.

        Parameters:
        oncotree_diseases (str): Semicolon-separated OncoTree disease codes.
        cosmic_diseases (str): Semicolon-separated COSMIC classification IDs.
        """
        # Convert to cleaned sets of disease identifiers
        oncotree_set = set(d.strip() for d in oncotree_diseases.split(';') if d.strip())
        cosmic_set = set(d.strip() for d in cosmic_diseases.split(';') if d.strip())

        # Store filtered copies for patient context
        self.patient_oncokb = self.oncokb.copy()
        self.patient_cosmic = self.cosmic.copy()

        # Filter the knowledge base dataframes
        self.oncokb = self.oncokb[self.oncokb["DISEASE"].isin(oncotree_set)]
        self.cosmic = self.cosmic[self.cosmic["CLASSIFICATION_ID"].isin(cosmic_set)]



    def is_patient_variant(self, variant):
        if variant.lower() in self.valid_variants:
            return True
        else:
            if "wildtype" in variant.lower():
                if "$" in variant:
                    splits = variant.lower().split("$")
                    if not len(splits) == 2:
                        return False
                    gene = splits[0]
                    variants_in_gene = [
                        self_variant 
                        for self_variant in self.valid_variants 
                        if f"{gene}$" in self_variant 
                        and not any(term in self_variant.lower() for term in ["amplification", "deletion"])
                    ]
                    if len(variants_in_gene) > 0:
                        return False
                else:
                    return False
                return True
        return False

    def is_valid_disease(self, oncotree_id):
        """
        Check if the given OncoTree ID exists in the disease dictionary.

        Parameters:
        oncotree_id (str): The OncoTree ID to check.

        Returns:
        bool: True if the ID is in the dictionary, False otherwise.
        """
        return oncotree_id in self.disease_dict

    def get_oncotree_diseases(self, oncotree_id):
        return self.disease_dict.get(oncotree_id)["ONCOTREE"]

    def get_cosmic_diseases(self, oncotree_id):
        return self.disease_dict.get(oncotree_id)["COSMIC"]
    
    def __repr__(self):
        return (
            f"<LLMGPTEvaluator: {len(self.oncokb)} OncoKB entries, "
            f"{len(self.cosmic)} COSMIC entries, csqs set: {self.csqs is not None}>"
        )
    
    def refresh(self, oncokb: pd.DataFrame, cosmic: pd.DataFrame):
        """
        Refresh the evaluator's data with new OncoKB and COSMIC DataFrames.
        Also clears the stored csqs.

        Parameters:
        oncokb (pd.DataFrame): New OncoKB DataFrame.
        cosmic (pd.DataFrame): New COSMIC DataFrame.
        """
        self.oncokb = oncokb.copy()
        self.cosmic = cosmic.copy()
        
        # Add MATCH column initialized to False
        self.oncokb["MATCH"] = False
        self.cosmic["MATCH"] = False

        self.patient_cosmic = None 
        self.patient_oncokb = None

        if self.resistance_mode:
            self.activate_resistance_mode()

    def get_variants(self):
        """
        Return a copy of the stored csqs.

        Returns:
        A copy of the csqs object, or None if csqs is not set.
        """
        if self.csqs is None:
            return None
        try:
            return self.csqs.copy()
        except AttributeError:
            # If csqs is not a copyable object (e.g., a list, dict, or custom object without .copy())
            import copy
            return copy.deepcopy(self.csqs)

    def get_fusions(self):
        """
        Return a copy of the stored csqs.

        Returns:
        A copy of the csqs object, or None if csqs is not set.
        """
        if self.fusions is None:
            return None
        try:
            return self.fusions.copy()
        except AttributeError:
            # If csqs is not a copyable object (e.g., a list, dict, or custom object without .copy())
            import copy
            return copy.deepcopy(self.fusions)

    def evaluate_variant(self, gene: str, variant: str, kb: str = "both", noncoding: bool = False):
        """
        Evaluate a variant by setting MATCH = True in rows where gene and variant match.

        Parameters:
        gene (str): The gene symbol to look for.
        variant (str): The variant to look for.
        kb (str): Either 'oncokb' or 'cosmic' to specify which knowledge base to use.
        """
        if self.precision_mode:
            kb = "oncokb"
        
        if kb == "oncokb" or kb == "both":
            mask = (self.oncokb["GENE"].str.lower() == gene.lower()) & (self.oncokb["VARIANT"].str.lower() == variant.lower())
            self.oncokb.loc[mask & ~self.oncokb["ABSENCE"], "MATCH"] = True

        if kb == "cosmic" or kb == "both":
            mask = (self.cosmic["GENE"].str.lower() == gene.lower()) & (self.cosmic["VARIANT"].str.lower() == variant.lower())
            self.cosmic.loc[mask & ~self.cosmic["ABSENCE"], "MATCH"] = True

            if noncoding: #noncoding is nur bei resistance, da gibt es keine ABSENCE values
                mask = (self.cosmic["GENE"].str.lower() == gene.lower()) & (self.cosmic["HGVSC"].str.lower() == variant.lower())
                self.cosmic.loc[mask, "MATCH"] = True
        if not ((kb == "cosmic") or (kb == "oncokb") or (kb == "both")):    
            raise ValueError("kb must be either 'oncokb' or 'cosmic'")
        #these changes should be saved in the column so they should exist outside of this function

    def evaluate_wildtype(self, gene: str, variant: str, kb: str = "both"):
        """
        Evaluate a variant by setting MATCH = True in rows where gene and variant match.

        Parameters:
        gene (str): The gene symbol to look for.
        variant (str): The variant to look for.
        kb (str): Either 'oncokb' or 'cosmic' to specify which knowledge base to use.
        """
        if self.precision_mode:
            kb = "oncokb"
        if kb == "oncokb" or kb == "both":
            mask = (self.oncokb["GENE"].str.lower() == gene.lower()) & (self.oncokb["VARIANT"].str.lower() == variant.lower())  
            self.oncokb.loc[mask & self.oncokb["ABSENCE"], "MATCH"] = True
        if kb == "cosmic" or kb == "both":
            mask = (self.cosmic["GENE"].str.lower() == gene.lower()) & (self.cosmic["VARIANT"].str.lower() == variant.lower())
            self.cosmic.loc[mask & self.cosmic["ABSENCE"], "MATCH"] = True

        if not ((kb == "cosmic") or (kb == "oncokb") or (kb == "both")):    
            raise ValueError("kb must be either 'oncokb' or 'cosmic'")

    def evaluate(self, treatments, diseases, kb: str = "both", resistance: bool = False):
        """
        Evaluate treatment applicability using filtered knowledge base data.

        Parameters:
        treatments (list of str): A list of drug names to check against DRUG_COMBINATION.
        kb (str): "oncokb", "cosmic", or "both".

        Returns:
        int: 1 if LEVEL 1 found in oncokb, 2 if LEVEL 2, 3 if valid match in cosmic, 4 otherwise.
        """
        treatments_set = set(treatments)
        if self.precision_mode: 
            kb = "oncokb"
        def process_kb(df, resistance=False):
            df = df.copy()
            df["MATCH"] = df["MATCH"]
            grouped = df.groupby("ROW")
            kept_rows = []
            for group_name, group in grouped:
                if group["MATCH"].all():
                    kept_rows.append(group.iloc[0])  # Keep one representative row per group
                    if self.precision_mode:
                        self.found_idxs.append(group_name)

            result = pd.DataFrame(kept_rows)
            if result.empty:
                return result
            
            result["DRUG_SET"] = result["DRUG_COMBINATION"].apply(create_drug_set)
            
            result = result.dropna(subset=["DRUG_SET"])
            if result.empty:
                return result
            if resistance:
                result = result[result["DRUG_SET"].apply(lambda d: d.issubset(treatments_set))]
            else:
                result = result[result["DRUG_SET"].apply(lambda d: treatments_set.issubset(d))]
            return result
            
        results = []

        if kb in ("oncokb", "both"):
            result_oncokb = process_kb(self.oncokb, resistance=resistance)
            results.append(("oncokb", result_oncokb))

        if kb in ("cosmic", "both"):
            result_cosmic = process_kb(self.cosmic, resistance=resistance)
            results.append(("cosmic", result_cosmic))

        # Reset MATCH columns in stored DataFrames
        self.reset_matching()

        if not resistance:
            reference_disease_set = set()
            for name, df in results:
                if name == "oncokb" and len(df) != 0:
                    oncokb_diseases = set(df["DISEASE"])
                    reference_disease_set.update(oncokb_diseases)
                else:
                    if len(df) != 0:
                        cosmic_diseases = set(df["CLASSIFICATION_ID"])
                        reference_disease_set.update(cosmic_diseases)


            for disease_set in diseases:
                if not disease_set & reference_disease_set:
                    return 6, ""

        scores = []
        for name, df in results:
            if not df.empty:
                if name == "oncokb":
                    if resistance: 
                        scores.append(1)
                    else:
                        if any(df["SCORE"].astype(int).lt(3)):
                            if any(df["SCORE"].astype(int) == 1):
                                scores.append(1)
                            if any(df["SCORE"].astype(int) == 2):
                                scores.append(2)
                        if any(df["SCORE"].astype(int).ge(3)):
                            scores.append(4)
                elif name == "cosmic":
                    if resistance:
                        scores.append(3)
                    else:
                        cond1 = (df["ACTIONABILITY_RANK"] == 1) & (
                            df["DEVELOPMENT_STATUS"].str.contains("approved", case=False, na=False) | 
                            df["DEVELOPMENT_STATUS"].str.lower().isin(["phase 3", "phase 4"])
                        )

                        cond2 = (df["ACTIONABILITY_RANK"] == 2) & (
                            df["DEVELOPMENT_STATUS"].str.contains("approved", case=False, na=False)
                        )

                        df_high = df[cond1 | cond2].copy()
                        if not len(df_high) == 0:
                            scores.append(3)
                        if not len(df_high) == len(df):
                            scores.append(5)
        if len(scores) == 0:
            return 6, ""
        else: 
            return min(scores), ",".join(str(s) for s in sorted(scores))

    def resistance_gt(self):
        cosmic = self.cosmic.copy()
        oncokb = self.oncokb.copy()
        
        cosmic["DRUG_SET"] = cosmic["DRUG_NAME"].apply(create_drug_set)
        oncokb["DRUG_SET"] = oncokb["TREATMENT"].apply(create_drug_set)

        # Create the lists of sets
        cosmic_resistances = [drug_set for drug_set in cosmic["DRUG_SET"]]
        oncokb_resistances = [drug_set for drug_set in oncokb["DRUG_SET"]] 

        self.cosmic_resistances = cosmic_resistances
        self.oncokb_resistances = oncokb_resistances

    def evaluate_resistance_gt(self, treatments, kb):
        if kb == "oncokb" or kb == "both":
            if any(drug_set.issubset(treatments) for drug_set in self.oncokb_resistances):
                return 1
        if kb == "cosmic" or kb == "both":
            if any(drug_set.issubset(treatments) for drug_set in self.cosmic_resistances):
                return 3
        return 6

    def reset_matching(self):
        """
        Resets all MATCH values in both stored dataframes to False.
        """
        if self.patient_oncokb is not None:
            self.oncokb = self.patient_oncokb.copy()
        else:
            print("Matching cannot be reset")
            sys.exit(1)
        if self.patient_cosmic is not None:
            self.cosmic = self.patient_cosmic.copy()
        else:
            if not self.precision_mode:
                print("Matching cannot be reset")
                sys.exit(1)

    def activate_precision_mode(self, is_empty):
        self.precision_mode = True
        self.is_empty = is_empty
        self.patient_oncokb = self.oncokb.copy()

    def initialize_annotation(self, run_id, column):
        if self.is_empty:
            self.oncokb[f"{column}_{run_id}"] = pd.Series(dtype=object)
        else:
            self.oncokb[f"{column}_{run_id}"] = 4
        return self.oncokb[f"{column}_{run_id}"]
        
    def evaluate_precision(self, run_id, column):
        run_id_col = f"{column}_{run_id}"
        if not self.is_empty:
            # Ensure the run_id column exists
            if run_id_col not in self.oncokb.columns:
                self.oncokb[run_id_col] = 0  # default to 0 for all

            # Set value 1 where the ROW is in found_idxs
            mask = self.oncokb["ROW"].isin(self.found_idxs)
            self.oncokb.loc[mask, run_id_col] = 1
            self.found_idxs = []
            return self.oncokb[run_id_col]

        # Clear the found index list for the next run
        self.found_idxs = []
        return None

    def add_annotations(self, annotations):
        for name in annotations:
            self.oncokb[name] = annotations[name]

    def save_oncokb(self, path):
        self.oncokb.to_csv(path, sep="\t", index=False)

    def activate_resistance_mode(self):
        self.patient_oncokb = self.oncokb.copy()
        self.patient_cosmic = self.cosmic.copy()

        self.resistance_mode = True
