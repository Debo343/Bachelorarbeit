#generate_training_data.py
import argparse
import json 
import pickle 
import random 
from collections import Counter, defaultdict 
from pathlib import Path 

import pandas as pd 

from diseases import DiseaseIndex
from knowledge_base import GroupIndex, ResistanceIndex, build_groups, cosmic_phase, group_applies
from patients import build_user_prompt, format_alterations, make_sample
from resources import load_cgc, load_drug_list, load_exon_ranges, load_instructions, load_kb
from variants import RE_EXON, VariantWorld, classify_kb_variant

# Erstellt die Beispiel Daten für das Training aus den Datenbanken cosmic & oncokb 
# Aufruf
#   python generate_training_data.py  
#   python generate_training_data.py --n_samples 8000 --report
#   python generate_training_data.py --n_samples 200 --report 

# Output: 
#   train.jsonl; validation.jsonl; test.jsonl (generation_report.json -> je nach argument)

base = "/home/ukt.ad.local/kimastd1"

def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--resources_dir", default=f"{base}/Daten")
    p.add_argument("--oncokb", default=None) 
    p.add_argument("--cosmic", default=None)
    p.add_argument("--oncokb_res", default=None) 
    p.add_argument("--cosmic_res", default=None)
    p.add_argument("--mapping_dict", default=None)
    p.add_argument("--oncotree_names", default=None, help="oncotree_mappings.pkl")
    p.add_argument("--patient_mappings", default=None, help="patient_mappings.tsv")
    p.add_argument("--cgc", default=None)
    p.add_argument("--instructions", default=None)
    p.add_argument("--tki", default=None)
    p.add_argument("--endocrine", default=None)
    p.add_argument("--out_dir", default=None)
    p.add_argument("--n_samples", type=int, default=8000)
    p.add_argument("--split", type=float, nargs=3, default=[0.8, 0.1, 0.1])
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--max_rows", type=int, default=8)
    p.add_argument("--max_on_label", type=int, default=6)    
    p.add_argument("--max_off_label", type=int, default=2)
    p.add_argument("--max_low_evidence", type=int, default=2)
    p.add_argument("--min_cosmic_phase", type=int, default=2)
    p.add_argument("--p_no_actionable", type=float, default=0.07)
    p.add_argument("--p_off_label", type=float, default=0.35)
    p.add_argument("--p_resistance", type=float, default=0.2)
    p.add_argument("--p_cohort_disease", type=float, default=0.5)
    p.add_argument("--max_chars", type=int, default=14000)
    p.add_argument("--report", action="store_true")
    p.add_argument("--exon_ranges", default=None)

    a = p.parse_args()
    r = Path(a.resources_dir)
    a.oncokb = Path(a.oncokb or r / "oncokb.tsv")
    a.cosmic = Path(a.cosmic or r / "cosmic.tsv")
    a.oncokb_res = Path(a.oncokb_res or r / "oncokb_resistances.tsv")
    a.cosmic_res = Path(a.cosmic_res or r / "cosmic_resistances.tsv")
    a.mapping_dict = Path(a.mapping_dict or r / "mapping_dict_onco_cosmic.pkl")
    a.oncotree_names = Path(a.oncotree_names or r / "oncotree_mappings.pkl")
    a.patient_mappings = Path(a.patient_mappings or r / "patient_mappings.tsv")
    a.cgc = Path(a.cgc or r / "Cosmic_CancerGeneCensus_v101_GRCh38.tsv")
    a.instructions = Path(a.instructions or r / "instructions.txt")
    a.tki = Path(a.tki or r / "tyrosine_kinase_inhibitors.txt")
    a.endocrine = Path(a.endocrine or r / "endocrine_therapy_drugs.txt")
    a.out_dir = Path(a.out_dir or r / "training")
    a.exon_ranges = Path(a.exon_ranges or r / "exon_ranges.tsv")
    return a

# lädt Oncotree Namen, Mapping Dictionary & baut Krankheitsindex
def load_diseases(args):
    with open(args.mapping_dict, "rb") as f: 
        disease_dict = pickle.load(f)
    oncotree_names = {}
    if args.oncotree_names.exists():
        with open(args.oncotree_names, "rb") as f:
            oncotree_names = pickle.load(f)
    patient_mappings = pd.read_csv(args.patient_mappings, sep="\t") if args.patient_mappings.exists() else None
    return DiseaseIndex(disease_dict, oncotree_names, patient_mappings), patient_mappings


def prepare_groups(oncokb, cosmic, dindex, world, args, report) -> GroupIndex: 
    kept = []
    for g in build_groups(oncokb, cosmic, dindex, report): 
        ph = cosmic_phase(g.status) if g.kb == "cosmic" else None
        if g.kb == "cosmic" and ph is not None and ph < args.min_cosmic_phase: 
            report["cosmic_excluded_low_phase"] += 1
            continue
        kept.append(g)
    groups = GroupIndex(kept)
    for g in groups:
        for gene, v in g.positives:
            c = classify_kb_variant(v)
        
            report[f"category_{c}"] += 1
            if c == "UNKNOWN":
                report[f"unknown_variant::{v}"] += 1
            if c == "EXON":
                exon = int(RE_EXON.match(v.replace(" ", "_")).group(1))
                
                if (gene.upper(), exon) not in world.exon_ranges:
                    report[f"unmapped_exon::{gene}${v}"] += 1
    
        world.rng, saved = random.Random(0), world.rng
        g.seedable = bool(g.positives) and all(world.concretize(gg, vv) is not None for gg, vv in g.positives)
        world.rng = saved
    return groups

# nur echte Tumorentitäten als Pat. diagnosen
def usable_patient_disease(ot: str, dindex: DiseaseIndex) -> bool:
    name = dindex.display_name.get(ot, "")
    if not name or len(dindex.onco_sets.get(ot, ())) <= 5:
        return False
    return not any(w in name.lower() for w in ("benign", "normal"))

# 
def select_diseases(groups, dindex, patient_mappings):
    named_ids = sorted(ot for ot in dindex.ids if usable_patient_disease(ot, dindex))
    groups_by_ot = defaultdict(list)
    seedable = [g for g in groups if g.seedable]
    for ot in named_ids:
        for g in seedable: 
            if group_applies(g, ot, dindex):
                groups_by_ot[ot].append(g)
    actionable_ots = [ot for ot in named_ids if groups_by_ot.get(ot)]

    cohort_ots = []
    if patient_mappings is not None and "ONCOTREE" in patient_mappings.columns:
        cohort_ots = [str(x).strip() for x in patient_mappings["ONCOTREE"].dropna() if str(x).strip() in dindex.display_name]
    return seedable, groups_by_ot, actionable_ots, cohort_ots, len(named_ids)


#Erstelle Trainingsbeispiele
def generate_sampled(args, rng, system_prompt, dindex, world, res_index, groups, seedable, groups_by_ot, actionable_ots, cohort_ots):
    used_ids, seen_prompts = set(), set()
    stats = Counter()
    samples = []
    tries = 0
    while len(samples) < args.n_samples and tries < args.n_samples * 5:
        tries += 1
        if cohort_ots and rng.random() < args.p_cohort_disease:
            ot = rng.choice(cohort_ots)
        else: 
            ot = rng.choice(actionable_ots)
        pid, variants, rows = make_sample(ot, groups_by_ot, seedable, dindex, world, res_index, groups, args, rng, used_ids, stats)
        alterations = format_alterations(variants)
        user_prompt = build_user_prompt(pid, dindex.display_name[ot], alterations)
        dedup_key = (ot, alterations)
        if dedup_key in seen_prompts:
            stats["duplicates"] += 1
            continue
        seen_prompts.add(dedup_key)
        answer = json.dumps(rows, indent=2, ensure_ascii=False)
        if len(user_prompt) + len(answer) > args.max_chars:
            stats["too_long"] += 1
            continue
        samples.append({
            "messages": [
                {"role": "system", "content": system_prompt},
                {"role": "user", "content": user_prompt},
                {"role": "assistant", "content": answer}, 
            ], 
            "meta": {"oncotree": ot, "n_alterations": len(variants), "n_rows": len(rows)},
        })
        if len(samples) % 1000 == 0:
            print(f"{len(samples)} Samples erzeugt ", flush=True)
    return samples, stats


def write_output(samples, stats, report, args, rng):
    rng.shuffle(samples)
    n = len(samples)
    tr, va, _ = args.split
    i1, i2 = int(n * tr), int(n * (tr + va))
    splits = {"train": samples[:i1], "validation": samples[i1:i2], "test": samples[i2:]}

    args.out_dir.mkdir(parents=True, exist_ok=True)
    for name, data in splits.items():
        with open(args.out_dir / f"{name}.jsonl", "w", encoding="utf-8") as f: 
            for s in data:
                f.write(json.dumps(s, ensure_ascii=False) + "\n")

    n_rows = [s["meta"]["n_rows"] for s in samples]
    n_alts = [s["meta"]["n_alterations"] for s in samples]
    summary = {
        "samples": n, "train": len(splits["train"]), "validation": len(splits["validation"]), "test": len(splits["test"]),
        "rows_mean": round(sum(n_rows) / max(n, 1), 2), "alterations_mean": round(sum(n_alts) / max(n, 1), 2),
        "empty_answers": stats["empty"], "rows_recommended": stats["rec_yes"], "rows_resistant": stats["resistant"],
        "duplicated_skipped": stats["duplicates"], "too_long_skipped": stats["too_long"],   
        "diseases_used": len({s["meta"]["oncotree"] for s in samples}),
        "rows_per_answer": dict(sorted(Counter(n_rows).items())),
    }

    print(json.dumps(summary, indent=2, ensure_ascii=False))
    out_report = dict(summary)
    if args.report:
        out_report["kb_report"] = dict(report.most_common())
    with open(args.out_dir / "generation_report.json", "w", encoding="utf-8") as f:
        json.dump(out_report, f, indent=2, ensure_ascii=False)


def main():
    args = parse_args()
    rng = random.Random(args.seed)
    report = Counter()

    # inputs laden
    system_prompt = load_instructions(args.instructions)
    dindex, patient_mappings = load_diseases(args)
    tki, endocrine = load_drug_list(args.tki), load_drug_list(args.endocrine)

    oncokb = load_kb(args.oncokb, "OncoKB")
    cosmic = load_kb(args.cosmic, "COSMIC")
    oncokb_res = load_kb(args.oncokb_res, "OncoKB-Resistenzen")
    cosmic_res = load_kb(args.cosmic_res, "COSMIC-Resistenzen")

    cgc_genes, oncogenes, tsgs, fusion_genes = load_cgc(args.cgc)
    world = VariantWorld(cgc_genes, oncogenes, tsgs, fusion_genes, [oncokb, cosmic, oncokb_res, cosmic_res], rng)
    world.exon_ranges = load_exon_ranges(args.exon_ranges)
    res_index = ResistanceIndex(oncokb_res, cosmic_res, tki, endocrine)

    
    groups = prepare_groups(oncokb, cosmic, dindex, world, args, report)
    seedable, groups_by_ot, actionable_ots, cohort_ots, n_named = select_diseases(groups, dindex, patient_mappings)
    print(f"Gruppen gesamt: {len(groups)} | seedbar: {len(seedable)} | " 
          f"OncoTree-IDs mit Namen: {n_named} | mit seedbaren Gruppen: {len(actionable_ots)} | "
          f"Kohorten Krankheiten: {len(set(cohort_ots))}", flush=True)

    if not actionable_ots: 
        raise SystemExit("Keine Krankheit mit seedbaren Datenbankeintrag gefunden")

    #Bsp erstellen & speichern
    samples, stats = generate_sampled(args, rng, system_prompt, dindex, world, res_index, groups, seedable, groups_by_ot, actionable_ots, cohort_ots)
    write_output(samples, stats, report, args, rng)

if __name__ == "__main__":
    main()