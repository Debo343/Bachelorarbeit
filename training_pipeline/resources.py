from pathlib import Path 

import pandas as pd 

# Lädt alle Inputdateien die benötigt werden 

def load_exon_ranges(path: Path) -> dict:
    df = pd.read_csv(path, sep="\t")
    return {(str(g).upper(), int(e)): (int(lo), int(hi))
        for g, e, lo, hi in zip(df["GENE"], df["EXON"], df["FIRST_CODON"], df["LAST_CODON"])}


def load_instructions(path: Path) -> str:
    raw = Path(path).read_bytes()
    try: 
        return raw.decode("utf-8")
    except UnicodeDecodeError:
        return raw.decode("cp1252")

def load_drug_list(path: Path) -> set:
    if path is None or not Path(path).exists():
        return set()    
    with open(path, "r", encoding="utf-8") as f:
        return {line.strip().lower() for line in f if line.strip()}

def to_bool(x) -> bool:
    return str(x).strip().lower() == "true"

def load_kb(path: Path, kb: str) -> pd.DataFrame:
    if not Path(path).exists():
        print(f"{path} nicht gefunden, {kb} wird übersprungen")
        return pd.DataFrame()
    df = pd.read_csv(path, sep="\t", low_memory=False)
    if "ABSENCE" in df.columns: 
        df["ABSENCE"] = df["ABSENCE"].map(to_bool)
    else: 
        df["ABSENCE"] = False
    if "ROW" not in df.columns:
        df["ROW"] = df.index
    df["GENE"] = df["GENE"].astype(str).str.strip()
    df["VARIANT"] = df["VARIANT"].astype(str).str.strip()
    if "GENE0" in df.columns:
        is_pair = df["GENE"].str.contains("-") & df["VARIANT"].str.lower().str.startswith("fusion")
        df.loc[is_pair, "VARIANT"] = df.loc[is_pair, "GENE"] + "_Fusion"
        df.loc[is_pair, "GENE"] = df.loc[is_pair, "GENE0"].astype(str).str.strip()
        
    return df 

def load_cgc(path: Path):
    cgc = pd.read_csv(path, sep="\t").dropna(subset=["ROLE_IN_CANCER"])
    role = cgc["ROLE_IN_CANCER"].str.lower()
    genes = cgc["GENE_SYMBOL"].str.strip().str.upper()
    oncogenes = set(genes[role.str.contains("oncogene")])
    tsgs = set(genes[role.str.contains("tsg")])
    fusion_genes = set(genes[role.str.contains("fusion")])
    return set(genes), oncogenes, tsgs, fusion_genes