#identify_fusions_for_patient.py

import pandas as pd

class fusion_evaluator:
    def __init__(self, cgc_path):
        self.cgc_path = cgc_path
        self.relevant_fusion_genes = self._load_fusion_genes()

    def _load_fusion_genes(self):
        try:
            cgc = pd.read_csv(self.cgc_path, sep="\t")
        except FileNotFoundError:
            raise FileNotFoundError(f"CGC file not found at: {self.cgc_path}")
        except pd.errors.EmptyDataError:
            raise ValueError(f"CGC file at {self.cgc_path} is empty or unreadable.")
        except Exception as e:
            raise RuntimeError(f"An unexpected error occurred while reading CGC file: {e}")

        if "ROLE_IN_CANCER" not in cgc.columns or "GENE_SYMBOL" not in cgc.columns:
            raise KeyError("Expected columns 'ROLE_IN_CANCER' and 'GENE_SYMBOL' not found in CGC file.")

        cgc = cgc.dropna(subset=["ROLE_IN_CANCER"])
        fusions = set(cgc[cgc["ROLE_IN_CANCER"].str.contains("fusion", case=False, na=False)]["GENE_SYMBOL"])

        return {gene.strip().upper() for gene in fusions}

    def evaluate_patient_fusions(self, df):
        relevant_fusions = []
        #df = df[df["confidence"].isin(["high", "medium"])]
        
        for _, row in df.iterrows():
            gene1 = str(row.get("gene1", "")).strip().upper()
            gene2 = str(row.get("gene2", "")).strip().upper()

            if gene1 in self.relevant_fusion_genes or gene2 in self.relevant_fusion_genes:
                if gene1 in self.relevant_fusion_genes:
                    fusion_name = f"{gene1}$fusion"
                    if gene2 in self.relevant_fusion_genes:
                        fusion_name = f"{gene1}_{gene2}$fusion"
                else:
                    fusion_name = f"{gene2}$fusion"
                relevant_fusions.append(fusion_name)
        relevant_fusions = set(relevant_fusions)
        num_fusions = len(relevant_fusions)
        fusions_string = ",".join(list(relevant_fusions))

        return num_fusions, fusions_string
