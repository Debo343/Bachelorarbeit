# kb_check.py

# Abgleich mit oncokb & cosmic, ob eine von der llm vorgeschlagene Therapie für die Varainte des Pat. infrage kommt 

import pickle
import random
import re
from collections import Counter
from pathlib import Path
import pandas as pd
from diseases import DiseaseIndex
from knowledge_base import GroupIndex, build_groups, group_applies, group_satisfied, split_treatment_alternatives
from resources import load_cgc, load_exon_ranges, load_kb
from variants import Variant, VariantWorld




def pred_drug_set(treatment) -> frozenset:
    drugs = set()
    for seg in re.split(r",|\bor\b", str(treatment or "")):
        drugs |= {d.strip().lower() for d in seg.split("+") if d.strip()}
    return frozenset(drugs)


def parse_alterations(user_prompt: str) -> list:
    alts = user_prompt.split("Alterations: ", 1)[1].strip()
    if alts == "No alterations found":
        return []
    out = []
    for a in alts.split(","):
        if "$" in a:
            g, v = a.split("$", 1)
            out.append(Variant(g.strip(), v.strip()))
    return out


class KBChecker:
    def __init__(self, resources_dir):
        r = Path(resources_dir)
        with open(r / "mapping_dict_onco_cosmic.pkl", "rb") as f:
            disease_dict = pickle.load(f)
        names = {}
        if (r / "oncotree_mappings.pkl").exists():
            with open(r / "oncotree_mappings.pkl", "rb") as f:
                names = pickle.load(f)
        pm = pd.read_csv(r / "patient_mappings.tsv", sep="\t") if (r / "patient_mappings.tsv").exists() else None
        self.dindex = DiseaseIndex(disease_dict, names, pm)

        oncokb = load_kb(r / "oncokb.tsv", "OncoKB")
        cosmic = load_kb(r / "cosmic.tsv", "COSMIC")
        oncokb_res = load_kb(r / "oncokb_resistances.tsv", "OncoKB-Resistenzen")
        cosmic_res = load_kb(r / "cosmic_resistances.tsv", "COSMIC-Resistenzen")
        cgc = load_cgc(r / "Cosmic_CancerGeneCensus_v101_GRCh38.tsv")
        self.world = VariantWorld(*cgc, [oncokb, cosmic, oncokb_res, cosmic_res], random.Random(0))
        if (r / "exon_ranges.tsv").exists():
           self.world.exon_ranges = load_exon_ranges(r / "exon_ranges.tsv")
        self.groups = GroupIndex(build_groups(oncokb, cosmic, self.dindex, Counter()))
        print(f"KB-Prüfung: {len(self.groups)} Datenbank-Gruppen geladen (ohne Phasen-Filter)")

    def supported(self, user_prompt: str, patient_ot: str):
        variants = parse_alterations(user_prompt)
        genes = sorted({g for v in variants for g in v.genes})
        relevant = {id(g): g for gene in genes for g in self.groups.by_gene.get(gene, ())}
        relevant.update({id(g): g for g in self.groups.wt_only})
        out = []
        for g in relevant.values():
            on_label = group_applies(g, patient_ot, self.dindex)
            if not g.positives and not on_label:
                continue
            ok, _ = group_satisfied(g, variants, self.world)
            if not ok:
                continue
            for t in split_treatment_alternatives(g.drug_raw):
                out.append((frozenset(d.strip().lower() for d in t.split("+") if d.strip()), on_label, g.high))
        return out

    @staticmethod
    def classify(pred_key: frozenset, supported):
        best = "not_supported"
        order = {"on_high": 0, "on_low": 1, "off_label": 2, "not_supported": 3}
        for kb_key, on_label, high in supported:
            if pred_key and pred_key <= kb_key:
                cat = ("on_high" if high else "on_low") if on_label else "off_label"
                if order[cat] < order[best]:
                    best = cat
        return best