#!/usr/bin/env python3

# build_exon_ranges.py

# Berechnet die Codon-Bereiche für jedes Exon anhand des kanonischen Transkripts (= MANE Select) jedes Gens bei Ensembl (REST-API, GRCh38)
# Aufruf:
    # python build_exon_ranges.py   -> fragt Ensembl ab, speichert Rohdaten
    # python build_exon_ranges.py --from_raw    -> rechnet nur aus den gespeicherten Rohdaten 

# Output
    # exon_ranges.tsv               Ergebnis (+ alle Zwischenergebnisse)
    # exon_ranges_check.tsv         Gegenprobe für jede COSMIC-Variante
    # exon_ranges_source.json       Datum, Ensembl-Release, Assembly, abgefragte URLs, Transkripte
    # exon_ranges_raw/<GEN>.json    unveränderte Ensembl-Antworten
 
import argparse
import json
import re
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
 
import pandas as pd
 
SERVER = "https://rest.ensembl.org"
RE_EXON = re.compile(r"^exon_?(\d+)", re.I)
RE_HGVSP_POS = re.compile(r"p\.[A-Za-z]{3}(\d+)")
 
def get_json(path: str):
    req = urllib.request.Request(SERVER + path, headers={"Content-Type": "application/json"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.loads(r.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code in (400, 404):  
                return None
            if attempt == 2:
                raise
        except urllib.error.URLError:
            if attempt == 2:
                raise
        time.sleep(2)
    return None
 
 
def canonical_transcript(gene_json: dict):
    tx = [t for t in gene_json.get("Transcript", []) if t.get("is_canonical") == 1]
    return tx[0] if tx else None
 

def exon_table(tx: dict):
    strand = tx["strand"]
    tl = tx["Translation"]
    cds_start, cds_end = tl["start"], tl["end"]       
    exons = sorted(tx["Exon"], key=lambda e: e["start"], reverse=(strand == -1))
 
    rows, nt = [], 0
    for number, ex in enumerate(exons, 1):            
        s, e = max(ex["start"], cds_start), min(ex["end"], cds_end)
        if s > e:                                     
            continue
        coding_nt = e - s + 1
        rows.append({
            "EXON": number,
            "EXON_ID": ex.get("id", ""),
            "EXON_START": ex["start"], "EXON_END": ex["end"],
            "CODING_START": s, "CODING_END": e,
            "CODING_NT": coding_nt, "NT_BEFORE": nt,
            "FIRST_CODON": nt // 3 + 1,
            "LAST_CODON": (nt + coding_nt - 1) // 3 + 1,
        })
        nt += coding_nt
    return rows, nt, tl.get("length")
 

def exon_biomarkers(files) -> dict:
    needed = {}
    for f in files:
        if not f.exists():
            print(f"{f} nicht gefunden, wird übersprungen")
            continue
        df = pd.read_csv(f, sep="\t", low_memory=False, usecols=["GENE", "VARIANT"])
        for g, v in zip(df["GENE"].astype(str), df["VARIANT"].astype(str)):
            m = RE_EXON.match(v.strip().replace(" ", "_"))
            if m:
                needed.setdefault(g.strip().upper(), set()).add(int(m.group(1)))
    return needed
 
 
def load_cosmic_res(path: Path) -> pd.DataFrame:
    if not path.exists():
        return pd.DataFrame()
    cols = ["GENE", "TRANSCRIPT_ACCESSION", "GENOME_START", "HGVSP"]
    return pd.read_csv(path, sep="\t", low_memory=False, usecols=cols).dropna().drop_duplicates()
 
 
def cross_check(cosmic: pd.DataFrame, table: pd.DataFrame) -> pd.DataFrame:
    if cosmic.empty or table.empty:
        return pd.DataFrame()
    by_gene = {g: grp for g, grp in table.groupby("GENE")}
    rows = []
    for gene, tx_acc, gstart, hgvsp in cosmic.itertuples(index=False):
        grp = by_gene.get(str(gene).upper())
        if grp is None or str(tx_acc).split(".")[0] != grp["TRANSCRIPT"].iloc[0]:
            continue
        m = RE_HGVSP_POS.search(str(hgvsp))
        if not m:
            continue
        pos, g = int(m.group(1)), int(float(gstart))
        hit = grp[(grp["CODING_START"] <= g) & (g <= grp["CODING_END"])]
        if hit.empty:
            continue                                 
        r = hit.iloc[0]
        rows.append({"GENE": gene, "HGVSP": hgvsp, "GENOME_START": g, "EXON": int(r["EXON"]),
                     "PROTEIN_POS": pos, "FIRST_CODON": int(r["FIRST_CODON"]),
                     "LAST_CODON": int(r["LAST_CODON"]),
                     "OK": int(r["FIRST_CODON"]) <= pos <= int(r["LAST_CODON"])})
    return pd.DataFrame(rows)
 
 

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--resources_dir", default="/home/ukt.ad.local/kimastd1/Daten")
    p.add_argument("--out_dir", default=None)
    p.add_argument("--from_raw", action="store_true")
    a = p.parse_args()
    r = Path(a.resources_dir)
    out = Path(a.out_dir or r)
    raw_dir = out / "exon_ranges_raw"
    prov_path = out / "exon_ranges_source.json"
    raw_dir.mkdir(parents=True, exist_ok=True)
 
    kb_files = [r / "oncokb.tsv", r / "cosmic.tsv", r / "oncokb_resistances.tsv", r / "cosmic_resistances.tsv"]
    needed = exon_biomarkers(kb_files)
    
    if a.from_raw:
        prov = json.loads(prov_path.read_text(encoding="utf-8"))
        print(f"Rohdaten am {prov['retrieved_utc']} gedownloaded (Ensembl {prov['ensembl_release']})")
    else:
        info = get_json("/info/data") or {}
        asm = get_json("/info/assembly/homo_sapiens") or {}
        prov = {"retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "server": SERVER,
                "ensembl_release": str((info.get("releases") or ["?"])[0]),
                "assembly": asm.get("assembly_name", "?"),
                "transcript_choice": "is_canonical == 1 (Ensembl canonical = MANE Select)",
                "genes": {}}
        print(f"Ensembl-Release: {prov['ensembl_release']}; Assembly: {prov['assembly']}")
 
    rows, problems = [], []
    for gene in sorted(needed):
        raw_file = raw_dir / f"{gene}.json"
        if a.from_raw:
            if not raw_file.exists():
                problems.append(f"{gene}: Rohdaten nicht vorhanden")
                continue
            data = json.loads(raw_file.read_text(encoding="utf-8"))
        else:
            url = f"/lookup/symbol/homo_sapiens/{gene}?expand=1"
            data = get_json(url)
            time.sleep(0.2)                           
            if data is None:
                problems.append(f"{gene}: Gensymbol wurde nicht gefunden bei Ensembl")
                continue
            raw_file.write_text(json.dumps(data, indent=1), encoding="utf-8")
 
        tx = canonical_transcript(data)
        if tx is None or "Translation" not in tx:
            problems.append(f"{gene}: kein kanonisches Transkript mit Translation")
            continue
        if not a.from_raw:
            prov["genes"][gene] = {"url": SERVER + url, "gene_id": data.get("id"),
                                   "transcript": tx["id"], "transcript_version": tx.get("version"),
                                   "protein_length": tx["Translation"].get("length")}
 
        exon_rows, nt, aa_len = exon_table(tx)
        if aa_len and nt != 3 * (aa_len + 1):
            problems.append(f"{gene}: CDS-Länge {nt} nt passt nicht zu {aa_len} AS (+ Stopp)")
        for row in exon_rows:
            rows.append({"GENE": gene, **row, "REFERENCED_IN_KB": row["EXON"] in needed[gene],
                         "TRANSCRIPT": tx["id"], "STRAND": tx["strand"],
                         "ENSEMBL_RELEASE": prov["ensembl_release"]})
        for exon in sorted(needed[gene] - {row["EXON"] for row in exon_rows}):
            problems.append(f"{gene}: Exon {exon} in {tx['id']} nicht kodierend")
 
    if not a.from_raw:
        prov_path.write_text(json.dumps(prov, indent=2), encoding="utf-8")
 
    table = pd.DataFrame(rows)
    table.to_csv(out / "exon_ranges.tsv", sep="\t", index=False)
    print(f"\n{len(table)} {out / 'exon_ranges.tsv'} gespeichert")
    if not table.empty:
        show = ["GENE", "EXON", "FIRST_CODON", "LAST_CODON", "TRANSCRIPT"]
        print(table.loc[table["REFERENCED_IN_KB"], show].to_string(index=False))
 
    
    cosmic = load_cosmic_res(r / "cosmic_resistances.tsv")
    if not cosmic.empty and not table.empty:
        cos_tx = cosmic.assign(TX=cosmic["TRANSCRIPT_ACCESSION"].astype(str).str.split(".").str[0])
        for gene, tx_id in table.groupby("GENE")["TRANSCRIPT"].first().items():
            in_cosmic = set(cos_tx.loc[cos_tx["GENE"].str.upper() == gene, "TX"])
            if in_cosmic:
                print(f"  {gene}: {tx_id} {'ist in COSMIC vorhanden' if tx_id in in_cosmic else 'ist nicht in COSMIC'}")
 
  
    check = cross_check(cosmic, table)
    if not check.empty:
        check.to_csv(out / "exon_ranges_check.tsv", sep="\t", index=False)
        n_ok, n = int(check["OK"].sum()), len(check)
        if n_ok < n:
            print(check[~check["OK"]].head(20).to_string(index=False))
 
    if problems:
        print("\nProbleme:")
        for msg in problems:
            print("  -", msg)
 
 
if __name__ == "__main__":
    main()
 