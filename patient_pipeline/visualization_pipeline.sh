#!/usr/bin/env bash
# visualization_pipeline.sh

# Erstellt die plots der MA (Kap. 4) für einen Run

# Aufruf:
    # ./visualization_pipeline.sh -r 2                 

set -euo pipefail     

RUN_ID="2"
DATA_DIR="/home/ukt.ad.local/kimastd1/Daten"

while [[ "$#" -gt 0 ]]; do
    case $1 in
        -r|--run_id) RUN_ID="$2"; shift ;;
        -h|--help)
            echo "Nutzung: ./visualization_pipeline.sh -r <run_id>"
            echo "  -r, --run_id        Run-ID"
            exit 0 ;;
        *) echo "Unbekannte Option: $1"; exit 1 ;;
    esac
    shift
done

RESULTS_DIR="$DATA_DIR/evaluate_llm_results/$RUN_ID"   
PLOT_DIR="$DATA_DIR/plots/$RUN_ID"
mkdir -p "$PLOT_DIR" "$DATA_DIR/results/$RUN_ID"




echo "Start Visualisierungs-Pipeline (Run ID: $RUN_ID)"

# Venn-Diagramme: Treffer aus OncoKB / COSMIC / beiden
# Ouput: Daten/results/<run_id>/ => zusammengefasste Datei: venn_diagramm_percentages_drug_repurposing.tsv
python evaluate_llm/calculate_percentages.py --run_ids "$RUN_ID" --drug_repurposing --full --reeval

# Patienten mit gültigen Vorschlägen je Krankheit 
python visualization/suggestion_plots.py "$RUN_ID"
mv performance_code_combined.png "$PLOT_DIR/performance_code_combined_${RUN_ID}.png"
mv performance_main_combined.png "$PLOT_DIR/performance_main_combined_${RUN_ID}.png"

# FDA-Therapien je Krankheitstyp, LLM vs. OncoKB 
python visualization/oncokb_suggestion_plots.py --run_id "$RUN_ID"
mv "$DATA_DIR/plots/fda_combined_stacked.png" "$PLOT_DIR/fda_combined_stacked_${RUN_ID}.png"

# Halluzinationen  
cp "$RESULTS_DIR/hallucinated_variants.tsv" "$DATA_DIR/hallucinated_variants.tsv"
cp "$RESULTS_DIR/wildtype_failure_basis.tsv" "$DATA_DIR/wildtype_failure_basis.tsv"


python evaluate_llm/analyse_hallucinations.py
mv "$DATA_DIR/plots/hallucinated_variants.png" "$PLOT_DIR/hallucinated_variants_${RUN_ID}.png"

python evaluate_llm/analyse_failure_reasons_of_wildtypes.py
mv "$DATA_DIR/plots/wildtype_failure_reasons.png" "$PLOT_DIR/wildtype_failure_reasons_${RUN_ID}.png"

cp "$DATA_DIR/results/$RUN_ID"/venn_diagramm_percentages* "$PLOT_DIR"/

echo "Pipeline beendet"