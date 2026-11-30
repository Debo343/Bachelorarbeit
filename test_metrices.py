# test_metrices.py

# Gleicht LLM testergebnisse mit den Ground truth antworten ab

# Aufruf:
    # python test_metrices.py -r 1

import argparse
import json
import os
import pickle
import re
import sys
from collections import Counter
from pathlib import Path

import matplotlib 
matplotlib.use("Agg")
import matplotlib.pyplot as plt  
import pandas as pd  


BASE = "/home/ukt.ad.local/kimastd1"
COLUMNS = ["#prompt", "treatment", "treatment_basis", "requirements", "approval_status", "applicable_diseases",
           "recommendation_for_patients_disease", "indicated_resistance", "resistance_basis", "sources",
           "specificity", "note", "recommendation"]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("-r", "--run_id", default="1")
    p.add_argument("-b", "--base_dir", default=f"{BASE}/Daten/training/patient_matching")
    p.add_argument("-t", "--test_file", default=f"{BASE}/Daten/training/test.jsonl")
    p.add_argument("--mapping_dict", default=f"{BASE}/Daten/mapping_dict_onco_cosmic.pkl")
    p.add_argument("--out_dir", default=f"{BASE}/Daten/training/plots")
    p.add_argument("--kb_check", action="store_true")
    p.add_argument("--resources_dir", default=f"{BASE}/Daten")
    return p.parse_args()


def drug_key(treatment) -> frozenset:
    if treatment is None:
        return frozenset()
    drugs = set()
    for seg in re.split(r",|\bor\b", str(treatment)):
        drugs |= {d.strip().lower() for d in seg.split("+") if d.strip()}
    return frozenset(drugs)


def identify_variant(v):
    v = v.lower()
    if "$" not in v or len(v.split("$")) != 2 or any(not p for p in v.split("$")) or " " in v:
        return False
    return True


def is_patient_variant(variant, valid):
    v = variant.lower()
    if v in valid:
        return True
    if "wildtype" in v and "$" in v:
        gene = v.split("$")[0]
        return not [x for x in valid if f"{gene}$" in x and not any(t in x for t in ("amplification", "deletion"))]
    return False


def basis_valid(row, valid):
    vs = [x for x in re.split(r"[\s,+]+", str(row.get("treatment_basis", "") or "").strip()) if x]
    vs = [x for x in vs if identify_variant(x)]
    return bool(vs) and all(is_patient_variant(x, valid) for x in vs)


def prf(tp, fp, fn):
    p = tp / (tp + fp) if tp + fp else 0.0
    r = tp / (tp + fn) if tp + fn else 0.0
    f = 2 * p * r / (p + r) if p + r else 0.0
    return p, r, f


def load_prediction(pdir: Path, run_id):
    raw_path = pdir / f"llm_raw_{run_id}.txt"
    json_path = pdir / f"llm_output_{run_id}.json"
    if raw_path.exists():
        txt = raw_path.read_text(encoding="utf-8").replace("```json", "").replace("```", "").strip()
        try:
            pred = json.loads(txt)
            return (pred if isinstance(pred, list) else [pred]), True
        except json.JSONDecodeError:
            return [], False
    if json_path.exists():
        try:
            return json.loads(json_path.read_text(encoding="utf-8")), True
        except json.JSONDecodeError:
            return [], False
    return [], False


def main():
    args = parse_args()
    disease_ids = set()
    if args.mapping_dict and os.path.exists(args.mapping_dict):
        with open(args.mapping_dict, "rb") as f:
            disease_ids = set(pickle.load(f).keys())

    with open(args.test_file, encoding="utf-8") as f:
        samples = [json.loads(line) for line in f if line.strip()]

    checker = None
    kb = Counter()
    if args.kb_check:
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        from kb_check import KBChecker, pred_drug_set
        checker = KBChecker(args.resources_dir)

    tot = dict(tp=0, fp=0, fn=0, tp_rec=0, fp_rec=0, fn_rec=0, pred_rows=0, basis_ok=0, dis_rows=0, dis_ok=0,
               field_n=0, rfd_ok=0, res_ok=0, rec_ok=0, app_ok=0)
    per_sample = []
    n_valid = n_schema = n_pid = n_exact = 0

    for idx, s in enumerate(samples):
        user = next(m["content"] for m in s["messages"] if m["role"] == "user")
        pid = next((l.split(":", 1)[1].strip() for l in user.split("\n") if l.startswith("Patient ID:")), f"test_patient_{idx}")
        valid_variants = [x.lower() for x in user.split("Alterations: ", 1)[1].split(",")]
        gt = json.loads(next(m["content"] for m in s["messages"] if m["role"] == "assistant"))
        pred, ok = load_prediction(Path(args.base_dir) / pid, args.run_id)
        pred = [r for r in pred if isinstance(r, dict)]
        n_valid += ok
        schema = ok and all(list(r.keys()) == COLUMNS for r in pred)
        n_schema += schema
        pid_ok = ok and (not gt or (pred and str(pred[0].get("#prompt", "")).strip() == pid))
        n_pid += bool(pid_ok)

        gt_map = {drug_key(r["treatment"]): r for r in gt}
        pr_map = {}
        for r in pred:
            pr_map.setdefault(drug_key(r.get("treatment")), r)
        gt_keys, pr_keys = set(gt_map), set(pr_map) - {frozenset()}
        tp, fp, fn = len(gt_keys & pr_keys), len(pr_keys - gt_keys), len(gt_keys - pr_keys)
        tot["tp"] += tp; tot["fp"] += fp; tot["fn"] += fn
        n_exact += gt_keys == pr_keys

        gt_rec = {k for k, r in gt_map.items() if r["recommendation"] == "Yes"}
        pr_rec = {k for k, r in pr_map.items() if str(r.get("recommendation", "")).strip() == "Yes"}
        tot["tp_rec"] += len(gt_rec & pr_rec); tot["fp_rec"] += len(pr_rec - gt_rec); tot["fn_rec"] += len(gt_rec - pr_rec)

        for r in pred:
            tot["pred_rows"] += 1
            tot["basis_ok"] += basis_valid(r, valid_variants)
            if disease_ids:
                ids = [x.strip() for x in str(r.get("applicable_diseases", "")).split(",") if x.strip()]
                tot["dis_rows"] += 1
                tot["dis_ok"] += bool(ids) and all(x in disease_ids for x in ids)

        for k in gt_keys & pr_keys:
            g, p = gt_map[k], pr_map[k]
            tot["field_n"] += 1
            tot["rfd_ok"] += g["recommendation_for_patients_disease"] == str(p.get("recommendation_for_patients_disease", "")).strip()
            tot["res_ok"] += g["indicated_resistance"] == str(p.get("indicated_resistance", "")).strip()
            tot["rec_ok"] += g["recommendation"] == str(p.get("recommendation", "")).strip()
            tot["app_ok"] += set(g["applicable_diseases"].split(",")) == {x.strip() for x in str(p.get("applicable_diseases", "")).split(",")}

        if checker is not None:
            supported = checker.supported(user, s.get("meta", {}).get("oncotree", ""))
            for k, r in pr_map.items():
                if not k:
                    continue
                cat = checker.classify(pred_drug_set(r.get("treatment")), supported)
                kb[f"pred_{cat}"] += 1
                if str(r.get("recommendation", "")).strip() == "Yes":
                    kb[f"rec_{cat}"] += 1
            # Recall gegen ALLE passenden Therapien mit hoher Evidenz für die Krankheit des Patienten
            high_keys = {k for k, on, hi in supported if on and hi}
            pred_sets = [pred_drug_set(r.get("treatment")) for r in pr_map.values()]
            kb["kb_high_total"] += len(high_keys)
            kb["kb_high_found"] += sum(any(p and p <= k for p in pred_sets) for k in high_keys)

        per_sample.append(dict(patient_id=pid, oncotree=s.get("meta", {}).get("oncotree"), valid_json=ok, schema_ok=schema,
                               gt_treatments=len(gt_keys), pred_treatments=len(pr_keys), tp=tp, fp=fp, fn=fn,
                               exact_treatment_set=gt_keys == pr_keys))

    n = len(samples)
    p, r, f = prf(tot["tp"], tot["fp"], tot["fn"])
    pr_, rr_, fr_ = prf(tot["tp_rec"], tot["fp_rec"], tot["fn_rec"])
    pct = lambda a, b: 100 * a / b if b else 0.0  # noqa: E731
    summary = {
        "samples": n,
        "valid_json_%": pct(n_valid, n),
        "all_13_columns_%": pct(n_schema, n),
        "patient_id_correct_%": pct(n_pid, n),
        "exact_treatment_set_%": pct(n_exact, n),
        "treatment_precision": p, "treatment_recall": r, "treatment_f1": f,
        "recommended_precision": pr_, "recommended_recall": rr_, "recommended_f1": fr_,
        "treatment_basis_valid_%": pct(tot["basis_ok"], tot["pred_rows"]),
        "applicable_diseases_valid_ids_%": pct(tot["dis_ok"], tot["dis_rows"]) if disease_ids else None,
        "field_acc_rec_for_disease_%": pct(tot["rfd_ok"], tot["field_n"]),
        "field_acc_resistance_%": pct(tot["res_ok"], tot["field_n"]),
        "field_acc_recommendation_%": pct(tot["rec_ok"], tot["field_n"]),
        "field_acc_applicable_diseases_%": pct(tot["app_ok"], tot["field_n"]),
    }
    if checker is not None:
        n_pred = sum(kb[f"pred_{c}"] for c in ("on_high", "on_low", "off_label", "not_supported"))
        n_rec = sum(kb[f"rec_{c}"] for c in ("on_high", "on_low", "off_label", "not_supported"))
        summary.update({
            "kb_suggestions_total": n_pred,
            "kb_supported_%": pct(n_pred - kb["pred_not_supported"], n_pred),
            "kb_on_label_high_evidence_%": pct(kb["pred_on_high"], n_pred),
            "kb_on_label_low_evidence_%": pct(kb["pred_on_low"], n_pred),
            "kb_other_tumor_type_%": pct(kb["pred_off_label"], n_pred),
            "kb_not_supported_%": pct(kb["pred_not_supported"], n_pred),
            "kb_recommended_total": n_rec,
            "kb_recommended_on_label_high_%": pct(kb["rec_on_high"], n_rec),
            "kb_recommended_not_supported_%": pct(kb["rec_not_supported"], n_rec),
            "kb_recall_high_evidence_%": pct(kb["kb_high_found"], kb["kb_high_total"]),
        })
    print(json.dumps(summary, indent=2))

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(per_sample).to_csv(out_dir / f"test_per_sample_{args.run_id}.tsv", sep="\t", index=False)
    with open(out_dir / f"test_summary_{args.run_id}.json", "w") as fh:
        json.dump(summary, fh, indent=2)

    labels = ["Valides JSON", "13 Spalten", "Basis gültig", "Therapie-\nPrecision", "Therapie-\nRecall",
              "Empfohlen-\nPrecision", "Empfohlen-\nRecall"]
    values = [summary["valid_json_%"], summary["all_13_columns_%"], summary["treatment_basis_valid_%"],
              100 * p, 100 * r, 100 * pr_, 100 * rr_]
    fig, ax = plt.subplots(figsize=(9, 4))
    bars = ax.bar(labels, values, color="#136A7C")
    ax.set_ylim(0, 105)
    ax.set_ylabel("%")
    ax.set_title(f"Trainings Testset (Run {args.run_id}, n={n})")
    for b, v in zip(bars, values):
        ax.annotate(f"{v:.1f}", (b.get_x() + b.get_width() / 2, v), xytext=(0, 3),
                    textcoords="offset points", ha="center", va="bottom", fontsize=9)
    plt.tight_layout()
    plt.savefig(out_dir / f"test_evaluation_summary_{args.run_id}.png", dpi=150)
    print(f"Ergebnisse gespeichert in {out_dir}")


if __name__ == "__main__":
    main()