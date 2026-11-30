#!/usr/bin/env bash
# training_pipeline.sh

# Aufruf
#   ./training_pipeline.sh -r 1
#   ./training_pipeline.sh -r 1 --skip_generate --skip_train     # Training & Testseterstellung überspringen -> nur Testset auswerten
#   ./training_pipeline.sh -r 0 --skip_generate --skip_train --base_model   # testsetauswertung nur mit Basismodell 

set -euo pipefail

RUN_ID="1"
N_SAMPLES="8000"
SKIP_GENERATE=0
SKIP_TRAIN=0
SCRIPT_DIR="/home/ukt.ad.local/kimastd1/pipeline/training"
DATA_DIR="/home/ukt.ad.local/kimastd1/Daten"
BASE_DIR="/home/ukt.ad.local/kimastd1/Daten/training/patient_matching"
TEST_FILE="/home/ukt.ad.local/kimastd1/Daten/training/test.jsonl"
ADAPTER="/home/ukt.ad.local/kimastd1/llama31_adapter"

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -r|--run_id) RUN_ID="$2"; shift ;;
        -b|--base_dir) BASE_DIR="$2"; shift ;;
        -p|--test_file) TEST_FILE="$2"; shift ;;
        -n|--n_samples) N_SAMPLES="$2"; shift ;;
        --adapter) ADAPTER="$2"; shift ;;
        --base_model) ADAPTER="" ;;
        --skip_generate) SKIP_GENERATE=1 ;;
        --skip_train) SKIP_TRAIN=1 ;;
        -h|--help)
            echo "Nutzung: ./training_pipeline.sh [Optionen]"
            echo "  -r, --run_id        Run-ID"
            echo "  -b, --base_dir      Ordner für Testpatienten"
            echo "  -p, --test_file     Pfad zu test.jsonl"
            echo "  -n, --n_samples     Anzahl Beispiel Patienten (Default 8000)"
            echo "      --adapter PATH  Adapter Pfad"
            echo "      --base_model    Ohne Adapter -> Base Model"
            echo "      --skip_generate Erstellung von Trainingsdaten überspringen"
            echo "      --skip_train    Training überspringen"
            exit 0 ;;
        *) echo "Unbekannte Option: $1"; exit 1 ;;
    esac
    shift
done

echo "Trainingspipeline startet (Run ID: $RUN_ID)"

if [[ $SKIP_GENERATE -eq 0 ]]; then
    echo "Trainingsdaten erstellen"
    python "$SCRIPT_DIR/generate_training_data.py" \
        --resources_dir "$DATA_DIR" \
        --n_samples "$N_SAMPLES" \
        --report
fi

if [[ $SKIP_TRAIN -eq 0 ]]; then
    echo "Training startet"
    python "$SCRIPT_DIR/train.py" \
        --train_file "$DATA_DIR/training/train.jsonl" \
        --val_file "$DATA_DIR/training/validation.jsonl" \
        --adapter_path "$ADAPTER" \
        --eval steps 200
fi

echo "Inferenz auf dem Testset"
python "$SCRIPT_DIR/evaluate_testset_neu.py" \
    --base_dir "$BASE_DIR" \
    --test_file "$TEST_FILE" \
    --adapter_path "$ADAPTER" \
    --run_id "$RUN_ID"

echo "Auswertung der Ergebnisse"
python "$SCRIPT_DIR/test_metrices.py" \
    --base_dir "$BASE_DIR" \
    --test_file "$TEST_FILE" \
    --mapping_dict "$DATA_DIR/mapping_dict_onco_cosmic.pkl" \
    --run_id "$RUN_ID" \
    --kb_check

echo "Pipeline beendet"
