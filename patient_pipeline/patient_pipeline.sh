#!/usr/bin/env bash
# patient_pipeline.sh

# Aufruf:
    # ./patient_pipeline.sh -r 1                     # Modell mit Adapter, alle Pat.
    # ./patient_pipeline.sh -r 1 --subset            
    # ./patient_pipeline.sh -r 2 --base_model        # Modell ohne Adapter 

set -euo pipefail

RUN_ID="2"
BASE_DIR="/home/ukt.ad.local/kimastd1/Daten/patient_matching"
PROMPT_TABLE="/home/ukt.ad.local/kimastd1/Daten/prompt_table_4.tsv"
ADAPTER="/home/ukt.ad.local/kimastd1/llama31_adapter"
SUBSET=""   # Optionen: "" = alle Pat.   /  "subset" = 100 Pat. 

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -r|--run_id) RUN_ID="$2"; shift ;;
        -b|--base_dir) BASE_DIR="$2"; shift ;;
        -p|--prompt_table) PROMPT_TABLE="$2"; shift ;;
        --adapter) ADAPTER="$2"; shift ;;
        --base_model) ADAPTER="" ;;
        --subset) SUBSET="--subset" ;;
        -h|--help)
            echo "Nutzung: ./patient_pipeline.sh"
            echo "  -r, --run_id        Run-ID"
            echo "  -b, --base_dir      Basisverzeichnis für Patientenordner"
            echo "  -p, --prompt_table  prompt_table Dateipfad"
            echo "      --adapter PATH  Adapter"
            echo "      --base_model    Ohne Adapter (nicht feingetuntes Modell)"
            echo "      --subset        Nur 100 Patienten"
            exit 0 ;;
        *) echo "Unbekannte Option: $1"; exit 1 ;;
    esac
    shift
done

echo "Start Patienten pipeline (Run ID: $RUN_ID, Adapter: ${ADAPTER:-keiner})"

# 1. Pass 
python matching/match_all_llm.py \
    --base_dir "$BASE_DIR" \
    --table_file "$PROMPT_TABLE" \
    --use_prompt_table \
    --adapter_path "$ADAPTER" \
    --run_id "$RUN_ID" \
    $SUBSET

# Zwischenschritt -> sortieren/zusammenfassen
python matching/sort_and_summarize_all.py \
    --base_dir "$BASE_DIR" \
    --kb llm \
    -r "$RUN_ID" \
    $SUBSET

# 2. Pass
python llm_reevaluation/reevaluate_all.py \
    --base_dir "$BASE_DIR" \
    --run_id "$RUN_ID" \
    --adapter_path "$ADAPTER" \
    $SUBSET 

echo "Pipeline beendet"
