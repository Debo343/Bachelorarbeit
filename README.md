# Bachelorarbeit


## Überblick


```
Bachelorarbeit/
├── README.md
├── training_pipeline/          => Erstellung der Patienten Beispiele für das Training, Modelltaining, Testsetlauf & Überprüfung
└── patient_pipeline/           => Patientendurchlauf 
    ├── matching/                  1. Pass -> Modell erstellt pro Pat. Therapievorschläge
    ├── llm_reevaluation/          2. Pass -> Reevalaution der Ergebnisse aus dem 1. Pass durch das Modell
    ├── evaluate_llm/              Vergleich mit OncoKB/COSMIC, Berechnung von Precision &  Recall
    └── visualization/             Abbildungen der Ergebnisse 
```

## Training - Ablauf 

| Schritt | Skript | Wird aufgerufen von | Ergebnis |
| --- | --- | --- | --- |
| 0 | `build_exon_ranges.py` | von Hand, einmalig `python build_exon_ranges.py` | `exon_ranges.tsv` |
| 1 | `generate_training_data.py` (+ `resources.py, diseases.py  variants.py  knowledge_base.py  answers.py  patients.py`) | `training_pipeline.sh` | `train.jsonl`, `validation.jsonl`, `test.jsonl` |
| 2 | `train.py` | `training_pipeline.sh` | Adapter `llama31_adapter/` |
| 3 | `evaluate_testset_neu.py` | `training_pipeline.sh` | Therapieempfehlung pro Bsp-Patient |
| 4 | `test_metrices.py` (+ `kb_check.py`) | `training_pipeline.sh` | Kennzahlen, Tabelle, Diagramm |


#### Steuerung: `training_pipeline.sh`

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
* `--subset`: nur 100 Patienten


#### Steuerung: `evaluate_llm/rerun.sh`

* Führt Schritt 4–7 aus:
* **Ruft auf:** `evaluate_llm.py` → `evaluate_failures_None.py` → `calculate_precision.py` → `calculate_recall.py`
* `rerun_subsets.sh`: nur 100 Patienten



## Visualisierung - Ablauf

| Schritt | Skript | Wird aufgerufen von | Ergebnis |
| --- | --- | --- | --- |
| 1 | `evaluate_llm/calculate_percentages.py` | `visualization_pipeline.sh` | Venn-Diagramme: Treffer in OncoKB / COSMIC / beiden `venn_diagramm_percentages*` |
| 2 | `visualization/suggestion_plots.py` | `visualization_pipeline.sh` | Patienten mit gültigen Vorschlägen je Krankheit `performance_*_combined_<run_id>.png` |
| 3 | `visualization/oncokb_suggestion_plots.py` | `visualization_pipeline.sh` | FDA-Therapien je Krankheitstyp, LLM vs. OncoKB `fda_combined_stacked_<run_id>.png` |
| 4 | `evaluate_llm/analyse_hallucinations.py` | `visualization_pipeline.sh` | Halluzinierte Varianten `hallucinated_variants_<run_id>.png` (MA Abb. 4.4) |
| 5 | `evaluate_llm/analyse_failure_reasons_of_wildtypes.py` | `visualization_pipeline.sh` | Fehlergründe bei Wildtypen `wildtype_failure_reasons_<run_id>.png` |


#### Steuerung: `visualization_pipeline.sh`

* Führt Schritt 1–5 aus
* `./visualization_pipeline.sh -r <run_id>`
* **Ruft auf:** `calculate_percentages.py` → `suggestion_plots.py` → `oncokb_suggestion_plots.py` → `analyse_hallucinations.py` → `analyse_failure_reasons_of_wildtypes.py`
* Alle plot werden in `Daten/plots/<run_id>/` gespeichert

