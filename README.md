# Bachelorarbeit


## Überblick


```
Bachelorarbeit/
├── README.md
├── training_pipeline/          => Erstellung der Patienten Beispiele für das Training, Modelltaining, Testsetlauf & Überprüfung
└── patient_pipeline/           => Patientendurchlauf 
    ├── matching/                  1. Pass -> Modell erstellt pro Pat. Therapievorschläge
    ├── llm_reevaluation/          2. Pass -> Reevalaution der Ergebnisse aus dem 1. Pass durch das Modell
    └── evaluate_llm/              Vergleich mit OncoKB/COSMIC, Berechnung von Precision &  Recall
```

## Training - Ablauf 

| Schritt | Skript | Wird aufgerufen von | Ergebnis |
| --- | --- | --- | --- |
| 0 | `build_exon_ranges.py` | von Hand, einmalig `python build_exon_ranges.py` | `exon_ranges.tsv` |
| 1 | `generate_training_data.py` (+ `resources.py, diseases.py  variants.py  knowledge_base.py  answers.py  patients.py`) | `training_pipeline.sh` | `train.jsonl`, `validation.jsonl`, `test.jsonl` |
| 2 | `train.py` | `training_pipeline.sh` | LoRA-Adapter `llama31_adapter/` |
| 3 | `evaluate_testset_neu.py` | `training_pipeline.sh` | Therapieempfehlung pro Bsp-Patient |
| 4 | `test_metrices.py` (+ `kb_check.py`) | `training_pipeline.sh` | Kennzahlen, Tabelle, Diagramm |


### Steuerung: `training_pipeline.sh`

* Führt Schritt 1–4 aus
* **Ruft auf:** `generate_training_data.py` → `train.py` → `evaluate_testset_neu.py` → `test_metrices.py` (mit `--kb_check`)







## Patienten - Ablauf

| Schritt | Skript | Wird aufgerufen von | Ergebnis |
| --- | --- | --- | --- |
| 1 | `matching/match_all_llm.py` (+ `match_llm.py`) | `patient_pipeline.sh` | 1. Pass Ergebnisse `llm_output_<run_id>.json` |
| 2 | `matching/sort_and_summarize_all.py` (+ `sort_and_summarize.py`) | `patient_pipeline.sh` | Übersichtstabelle pro Patient `llm_<run_id>_output.tsv` |
| 3 | `llm_reevaluation/reevaluate_all.py` (+ `reevaluate_by_llm.py`) | `patient_pipeline.sh` | 2. Pass Ergebnisse `llm_<run_id>_reevaluated.tsv` |
| 4 | `evaluate_llm/evaluate_llm.py` (+ `LLM_Evaluator.py`, `cosmic_reference.py`) | `evaluate_llm/rerun.sh` | Vorschläge und Resistenzen mit OncoKB/COSMIC-Annotation |
| 5 | `evaluate_llm/evaluate_failures_None.py` | `evaluate_llm/rerun.sh` | Fehlergründe: unbekannte Krankheit, falsche Syntax, halluzinierte Variante |
| 6 | `evaluate_llm/calculate_precision.py` | `evaluate_llm/rerun.sh` | Precision 
| 7 | `evaluate_llm/calculate_recall.py` | `evaluate_llm/rerun.sh` | Recall |




#### Steuerung: `patient_pipeline.sh`

* führt Schritt 1–3 aus
* **Ruft auf:** `match_all_llm.py` → `sort_and_summarize_all.py` → `reevaluate_all.py`
* `--base_model`: ohne Adapter, für Vergleich
* `--subset`: nur 100 Patienten


#### Steuerung: `evaluate_llm/rerun.sh`

* Führt Schritt 4–7 aus:
* **Ruft auf:** `evaluate_llm.py` → `evaluate_failures_None.py` → `calculate_precision.py` → `calculate_recall.py`
* `rerun_subsets.sh`: nur 100 Patienten

