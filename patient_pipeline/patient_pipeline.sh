#!/usr/bin/env bash

# Abbruch bei Fehlern
set -e

# Standardwerte für Variablen
RUN_ID="1"
BASE_DIR="/home/ukt.ad.local/kimastd1/Daten/patient_matching"
PROMPT_TABLE="/home/ukt.ad.local/kimastd1/Daten/prompt_table_4.tsv" 
SUBSET=""   # Optionen: "" = alle Pat.   /  "subset" = 100 Pat. 

# CLI-Argumente parsen
while [[ "$#" -gt 0 ]]; do
    case $1 in
        -r|--run_id) RUN_ID="$2"; shift ;;
        -b|--base_dir) BASE_DIR="$2"; shift ;;
        -p|--prompt_table) PROMPT_TABLE="$2"; shift ;;
        -h|--help)
            echo "Nutzung: ./patient_pipeline.sh [Optionen]"
            echo "  -r, --run_id        Run-ID für die Ergebnisse"
            echo "  -b, --base_dir      Basisverzeichnis für Patientenordner"
            echo "  -p, --prompt_table  Pfad zur Prompt-Tabelle"
            echo "      --subset        Nur 100 Pat."
            echo "  -h, --help          Zeigt diese Hilfe an"
            exit 0
            ;;
        *) echo "Unbekannte Option: $1"; exit 1 ;;
    esac
    shift
done

echo " Start LLM Patient Pipeline (Run ID: $RUN_ID)"

# 1. Pass - matching
    # python match_all_llm.py --use_prompt_table -r 1    -> benutzt eine zentrale Datei & run id 1 
    # python match_all_llm.py -D "../../Daten/patient_mappings.tsv" -r 1    -> benutzt Rohdaten aus Pat Ordnern & run id 1
python matching/match_all_llm.py  \
    --base_dir "$BASE_DIR" \
    --table_file "$PROMPT_TABLE" \
    --use_prompt_table \
    --run_id "$RUN_ID"
   $SUBSET 



# Zwischenschritt
    # python sort_and_summarize_all.py --kb cosmic oncokb llm -r 1         # gesamter Lauf für alle 3 Quellen, runID:1 
    # python sort_and_summarize_all.py --kb llm -r 1 --subset              # gesamter Lauf nur für llm, runID:1 

python matching/sort_and_summarize_all.py \
    --base_dir "$BASE_DIR" \
    --kb llm \
    -r "$RUN_ID" \
    $SUBSET


# 2. Pass - Reevaluierung / Validierung 

python llm_reevaluation/reevaluate_all.py \
    --run_id "$RUN_ID" \
    $SUBSET
   


echo " Pipeline beendet"
