#identify_cnvs_for_patient.py
import pandas as pd

class cnv_evaluator:
    def __init__(self, cgc_path, min_amp=7, max_del=0):
        self.cgc_path = cgc_path
        self.min_amp = min_amp
        self.max_del = max_del
        self.oncogenes, self.tsgs = self._load_gene_sets()

    def _load_gene_sets(self):
        try:
            cgc = pd.read_csv(self.cgc_path, sep="\t").dropna(subset=["ROLE_IN_CANCER"])
        except FileNotFoundError:
            raise FileNotFoundError(f"CGC file not found at: {self.cgc_path}")
        except pd.errors.EmptyDataError:
            raise ValueError(f"CGC file at {self.cgc_path} is empty or unreadable.")
        except Exception as e:
            raise RuntimeError(f"Error reading CGC file: {e}")

        if "ROLE_IN_CANCER" not in cgc.columns or "GENE_SYMBOL" not in cgc.columns:
            raise KeyError("CGC file must contain 'ROLE_IN_CANCER' and 'GENE_SYMBOL' columns")

        oncogenes = set(cgc[cgc["ROLE_IN_CANCER"].str.contains("oncogene", case=False, na=False)]["GENE_SYMBOL"].str.strip().str.upper())
        tsgs = set(cgc[cgc["ROLE_IN_CANCER"].str.contains("TSG", case=False, na=False)]["GENE_SYMBOL"].str.strip().str.upper())
        return oncogenes, tsgs

    def evaluate_cnvs(self, df):
        if df.empty or not {"state", "tumor_CN_change", "genes"}.issubset(df.columns):
            return 0, ""

        # Drop NA values just in case
        df = df.dropna(subset=["genes", "state", "tumor_CN_change"])

        # Normalize gene strings and CN changes
        df["tumor_CN_change"] = df["tumor_CN_change"].astype(int)
        df["genes"] = df["genes"].astype(str)

        # Extract deletion and amplification genes
        del_entries = df[(df["state"] == "DEL") & (df["tumor_CN_change"] <= self.max_del)]["genes"]
        amp_entries = df[(df["state"] == "AMP") & (df["tumor_CN_change"] >= self.min_amp)]["genes"]

        del_genes = {gene.strip().upper() for entry in del_entries for gene in entry.split(",")}
        amp_genes = {gene.strip().upper() for entry in amp_entries for gene in entry.split(",")}

        # Intersect with TSGs and oncogenes
        relevant_dels = del_genes & self.tsgs
        relevant_amps = amp_genes & self.oncogenes

        # Annotated fusion strings
        del_str = ",".join(f"{gene}$deletion" for gene in sorted(relevant_dels))
        amp_str = ",".join(f"{gene}$amplification" for gene in sorted(relevant_amps))

        final_str = ",".join(filter(None, [del_str, amp_str]))
        total = len(relevant_dels) + len(relevant_amps)

        return total, final_str