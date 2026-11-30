# chmod +x rerun.sh 1
# ./rerun.sh

#!/bin/bash

RUN_ID="${1:-"1"}"

# 4 getrennte Läufe, um verschiedene Aspekte abzudecken 

#bewertet die Therapievorschläge ob das Medikament generell für diese Mutation in den Datenbanken bekannt ist 
#Fügt die Saplten ANNOTATION & ANNOTATOIN_FULL zu der Datei llm_4_drug_repurposing_reannotated_full.stv hinzu
python evaluate_llm.py --run_ids "$RUN_ID" --drug_repurposing --reeval

#prüft die von der llm vorhergesagten resistenzen gegen die Datenbanken
#Fügt die Saplten RESISTANCE_ANNOTATION & RESISTANCE_ANNOTATION_FULL zu der Datei llm_4_drug_repurposing_reannotated_full.stv hinzu
python evaluate_llm.py --run_ids "$RUN_ID" --resistance --reeval --drug_repurposing

# prüft ob die llm eine Medikament empfohlen hat, gegen das der Patient laut den Datenbanken eigentlich eine bekannte Resistenz aufweist
#Fügt die Saplten RESISTANCE_GT zu der Datei llm_4_drug_repurposing_reannotated_full.stv hinzu
python evaluate_llm.py --run_ids "$RUN_ID" --resistance_gt --reeval --drug_repurposing

# prüft welche der tatsächlichen für den Patienten relevanten OncoKB Einträge von der llm getroffen wurden
# Erzeugt die Datei oncokb_final_long_precision_annotated.tsv (wird für recall benötigt)
#problem: onco_kb_final_long.tsv ist bei (fast) allen Pat. leer -> oncokb_final_long_precision_annotated.tsv ist auch leer (beide sind aber auch bei MA immer leer..)
python evaluate_llm.py --run_ids "$RUN_ID" --reeval --precision



# Wertet aus, warum vorhersagaen fehlgeschlagen sind -> wird 2x aufgerufen da Therapie- & Resistenzvorschläge getrennt analysiert werden müssen
    # 7 = unbekannte Krankheit 
    # 8 = falsche Varianten-Syntax 
    # 9 = halluzinierte Variante 
# Wertet Fehlerquote in den Spalten ANNOTATION / ANNOTATION_FULL aus
python evaluate_failures_None.py --run_ids "$RUN_ID"
# Wertet Fehlerquote in den Spalten RESISTANCE_ANNOTATION / RESISTANCE_ANNOTATION_FULL aus 
python evaluate_failures_None.py --run_ids "$RUN_ID" --resistance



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



python calculate_recall.py --run_id "$RUN_ID"
