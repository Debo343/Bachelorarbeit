#identify_mutations_for_patient.py

import pandas as pd

class MutationEvaluator:
    def __init__(self, file_path, df):
        self.cgc = self.load_tsv(file_path)
        self.df = df

    def load_tsv(self, file_path):
        """
        Loads a TSV file and handles common errors.
        """
        try:
            df = pd.read_csv(file_path, sep="\t")
        except FileNotFoundError:
            raise FileNotFoundError(f"CGC file not found at: {self.cgc_path}")
        except pd.errors.EmptyDataError:
            raise ValueError(f"CGC file at {self.cgc_path} is empty or unreadable.")
        except Exception as e:
            raise RuntimeError(f"An unexpected error occurred while reading CGC file: {e}")
        return df

    def count_and_extract_CMCs(self):
        """
        Counts and extracts unique gene-variant combinations where CMC is not null.
        Returns a comma-separated string and the number of unique variants.
        """
        cmc_df = self.df[self.df["CMC"].notnull()]
        variants = {f"{row['GENE']}${row['VARIANT']}" for _, row in cmc_df.iterrows()}
        return len(variants), ",".join(sorted(variants))

    def count_and_extract_HIGH(self):
        """
        Counts and extracts unique gene-variant combinations where IMPACT is "HIGH".
        Returns a comma-separated string and the number of unique variants.
        """
        high_df = self.df[self.df["IMPACT"] == "HIGH"]
        variants = {f"{row['GENE']}${row['VARIANT']}" for _, row in high_df.iterrows()}
        return len(variants), ",".join(sorted(variants))

    def count_medium_high(self):
        moderate_df = self.df[self.df["IMPACT"].isin(["MODERATE", "HIGH"])]
        variants = {f"{row['GENE']}${row['VARIANT']}" for _, row in moderate_df.iterrows()}
        return len(variants), ",".join(sorted(variants))
