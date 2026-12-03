#!/bin/bash

# chmod +x rerun.sh 1
# ./rerun.sh

# Ausführen: rerun.sh 2 


RUN_ID="${1:-"2"}"
DATA_DIR="/home/ukt.ad.local/kimastd1/Daten"
RESULTS_DIR="/home/ukt.ad.local/kimastd1/Daten/evaluate_llm_results/$RUN_ID"
mkdir -p "$RESULTS_DIR"

# 4 getrennte Läufe, um verschiedene Aspekte abzudecken 

#bewertet die Therapievorschläge ob das Medikament generell für diese Mutation in den Datenbanken bekannt ist 
#Fügt die Saplten ANNOTATION & ANNOTATOIN_FULL zu der Datei llm_4_drug_repurposing_reannotated_full.stv hinzu
python evaluate_llm.py --run_ids "$RUN_ID" --drug_repurposing --reeval

# hallucinated_variants.tsv & wildtype_failure_basis.tsv werden bei jedem Aufruf von evaluate_llm.py neu geschrieben
    # -> nach --resistance_gt leer, nach --precision mehrfach gezählt
    # => alle Dateien sichern: (MA Abb. 4.4)
cp "$DATA_DIR/hallucinated_variants.tsv" "$RESULTS_DIR/hallucinated_variants.tsv"
cp "$DATA_DIR/wildtype_failure_basis.tsv" "$RESULTS_DIR/wildtype_failure_basis.tsv"

#prüft die von der llm vorhergesagten resistenzen gegen die Datenbanken
#Fügt die Saplten RESISTANCE_ANNOTATION & RESISTANCE_ANNOTATION_FULL zu der Datei llm_4_drug_repurposing_reannotated_full.stv hinzu
python evaluate_llm.py --run_ids "$RUN_ID" --resistance --reeval --drug_repurposing

# prüft ob die llm eine Medikament empfohlen hat, gegen das der Patient laut den Datenbanken eigentlich eine bekannte Resistenz aufweist
#Fügt die Saplten RESISTANCE_GT zu der Datei llm_4_drug_repurposing_reannotated_full.stv hinzu
python evaluate_llm.py --run_ids "$RUN_ID" --resistance_gt --reeval --drug_repurposing

# prüft welche der tatsächlichen für den Patienten relevanten OncoKB Einträge von der llm getroffen wurden
# Erzeugt die Datei oncokb_final_long_precision_annotated.tsv (wird für recall benötigt)
# oncokb_final_long.tsv ist nur bei den 97 Patienten mit OncoKB-Level-1-Therapie gefüllt (wie in der MA)
python evaluate_llm.py --run_ids "$RUN_ID" --reeval --precision



# Wertet aus, warum vorhersagaen fehlgeschlagen sind -> wird 2x aufgerufen da Therapie- & Resistenzvorschläge getrennt analysiert werden müssen
    # 7 = unbekannte Krankheit 
    # 8 = falsche Varianten-Syntax 
    # 9 = halluzinierte Variante 
# Reihenfolge: --resistance zuerst, (überschreibt sonst failure_pie_<run>.png / failure_bar_<run>.png)
# Wertet Fehlerquote in den Spalten RESISTANCE_ANNOTATION / RESISTANCE_ANNOTATION_FULL aus
python evaluate_failures_None.py --run_ids "$RUN_ID" --resistance
# Wertet Fehlerquote in den Spalten ANNOTATION / ANNOTATION_FULL aus
python evaluate_failures_None.py --run_ids "$RUN_ID" --suggestions



#berehcnet precision & speichert Ergebnisse als vers. Spalten in einer ergebnistabelle 
# vers. aufrufe für unetrshciedliche Strengegrade der Bewertung

#erstellt die Datei evaluate_llm_results/precision_runID_drug_repurposing_reevaluated.tsv und fügt darin die Spalte Precision hinzu, erstellt die Datei evaluate_llm_results/runID/suggestion_counts_drug_repurposing_reevaluated.tsv
python calculate_precision.py --run_id "$RUN_ID" --drug_repurposing --full --reeval

#fügt in evaluate_llm_results/precision_runID_drug_repurposing_reevaluated.tsv die Spalte Precision_high hinzu & erstellt die Datei evaluate_llm_results/runID/suggestion_counts_drug_repurposing_reevaluated_high.tsv
python calculate_precision.py --run_id "$RUN_ID" --drug_repurposing --full --reeval --high

#fügt in evaluate_llm_results/precision_runID_drug_repurposing_reevaluated.tsv die Spalte Precision_matches hinzu & erstellt die Datei evaluate_llm_results/runID/suggestion_counts_drug_repurposing_reevaluated_matches.tsv
python calculate_precision.py --run_id "$RUN_ID" --drug_repurposing --full --reeval --matches
python calculate_precision.py --run_id "$RUN_ID" --drug_repurposing --full --reeval --high --matches

# Präzision speziell für die von der llm vorhergesaten REsistenzen (separate Datei)
python calculate_precision.py --run_id "$RUN_ID" --resistance --full --drug_repurposing --reeval



# Recall zusätzlich zur Konsole in Datei speichern
# muss direkt nach dem --precision-Aufruf desselben Runs laufen (oncokb_final_long_precision_annotated.tsv wird pro Run neu geschrieben)
python calculate_recall.py --run_id "$RUN_ID" | tee "$RESULTS_DIR/recall_${RUN_ID}.txt"
 
# variants_recall.tsv/.png mit Run-ID im Namen speichern
cp "$DATA_DIR/variants_recall.tsv" "$RESULTS_DIR/variants_recall_${RUN_ID}.tsv"
cp "$DATA_DIR/variants_recall.png" "$RESULTS_DIR/variants_recall_${RUN_ID}.png"
