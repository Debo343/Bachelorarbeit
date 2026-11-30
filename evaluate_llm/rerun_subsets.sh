# chmod +x rerun_subsets.sh
# ./rerun_subsets.sh
#!/bin/bash

bash -c "python evaluate_llm.py --run_ids 1 --drug_repurposing  --subset --reeval"
bash -c "python evaluate_llm.py --run_ids 1 --resistance --drug_repurposing --subset --reeval"
bash -c "python evaluate_llm.py --run_ids 1 --resistance_gt --drug_repurposing --subset --reeval"

#problem: onco_kb_final_long.tsv ist bei (fast) allen Pat. leer -> oncokb_final_long_precision_annotated.tsv ist auch leer (beide sind aber auch bei MA immer leer..)
bash -c "python evaluate_llm.py --run_ids 1 --precision --subset --reeval"

bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --subset --reeval"
bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --high --subset --reeval"
bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --matches --subset --reeval"
bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --high --matches --subset --reeval"

bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --resistance --subset --reeval"

bash -c "python evaluate_llm.py --run_ids 1 --drug_repurposing --subset --reeval"
bash -c "python evaluate_llm.py --run_ids 1 --resistance --drug_repurposing --subset --reeval"
bash -c "python evaluate_llm.py --run_ids 1 --resistance_gt --drug_repurposing --subset --reeval"
bash -c "python evaluate_llm.py --run_ids 1 --precision --subset --reeval"

bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --subset --reeval"
bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --high --subset --reeval"
bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --matches --subset --reeval"
bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --high --matches --subset --reeval"

bash -c "python calculate_precision.py --run_id 1 --drug_repurposing --full --resistance --subset --reeval"

##ID 7: dollar

#bash -c "python evaluate_chatgpt.py --run_ids 7 --drug_repurposing --reeval --subset --dollar"
#bash -c "python evaluate_chatgpt.py --run_ids 7 --resistance --reeval --drug_repurposing --subset --dollar"
#bash -c "python evaluate_chatgpt.py --run_ids 7 --resistance_gt --reeval --drug_repurposing --subset --dollar"
#bash -c "python evaluate_chatgpt.py --run_ids 7 --reeval --precision --subset --dollar"

#bash -c "python calculate_precision.py --run_id 7 --drug_repurposing --full --reeval --subset"
#bash -c "python calculate_precision.py --run_id 7 --drug_repurposing --full --reeval --high --subset"
#bash -c "python calculate_precision.py --run_id 7 --drug_repurposing --full --reeval --matches --subset"
#bash -c "python calculate_precision.py --run_id 7 --drug_repurposing --full --reeval --high --matches --subset"

#bash -c "python calculate_precision.py --run_id 7 --drug_repurposing --full --reeval --resistance --subset"

##ID8: ";" statt ","
#bash -c "python evaluate_chatgpt.py --run_ids 8 --drug_repurposing --reeval --subset"
#bash -c "python evaluate_chatgpt.py --run_ids 8 --resistance --reeval --drug_repurposing --subset"
#bash -c "python evaluate_chatgpt.py --run_ids 8 --resistance_gt --reeval --drug_repurposing --subset"
#bash -c "python evaluate_chatgpt.py --run_ids 8 --reeval --precision --subset"

#bash -c "python calculate_precision.py --run_id 8 --drug_repurposing --full --reeval --subset"
#bash -c "python calculate_precision.py --run_id 8 --drug_repurposing --full --reeval --high --subset"
#bash -c "python calculate_precision.py --run_id 8 --drug_repurposing --full --reeval --matches --subset"
#bash -c "python calculate_precision.py --run_id 8 --drug_repurposing --full --reeval --high --matches --subset"

#bash -c "python calculate_precision.py --run_id 8 --drug_repurposing --full --reeval --resistance --subset"

##ID9: alt cnvs
#bash -c "python evaluate_chatgpt.py --run_ids 9 --drug_repurposing --reeval --subset --cnv"
#bash -c "python evaluate_chatgpt.py --run_ids 9 --resistance --reeval --drug_repurposing --subset --cnv"
#bash -c "python evaluate_chatgpt.py --run_ids 9 --resistance_gt --reeval --drug_repurposing --subset --cnv"
#bash -c "python evaluate_chatgpt.py --run_ids 9 --reeval --precision --subset --cnv"

#bash -c "python calculate_precision.py --run_id 9 --drug_repurposing --full --reeval --subset"
#bash -c "python calculate_precision.py --run_id 9 --drug_repurposing --full --reeval --high --subset"
#bash -c "python calculate_precision.py --run_id 9 --drug_repurposing --full --reeval --matches --subset"
#bash -c "python calculate_precision.py --run_id 9 --drug_repurposing --full --reeval --high --matches --subset"

#bash -c "python calculate_precision.py --run_id 9 --drug_repurposing --full --reeval --resistance --subset"


##ID10:atr cnvs und dollar
#bash -c "python evaluate_chatgpt.py --run_ids 10 --drug_repurposing --reeval --subset --dollar --cnv"
#bash -c "python evaluate_chatgpt.py --run_ids 10 --resistance --reeval --drug_repurposing --subset --dollar --cnv"
#bash -c "python evaluate_chatgpt.py --run_ids 10 --resistance_gt --reeval --drug_repurposing --subset --dollar --cnv"
#bash -c "python evaluate_chatgpt.py --run_ids 10 --reeval --precision --subset --dollar --cnv"

#bash -c "python calculate_precision.py --run_id 10 --drug_repurposing --full --reeval --subset"
#bash -c "python calculate_precision.py --run_id 10 --drug_repurposing --full --reeval --high --subset"
#bash -c "python calculate_precision.py --run_id 10 --drug_repurposing --full --reeval --matches --subset"
#bash -c "python calculate_precision.py --run_id 10 --drug_repurposing --full --reeval --high --matches --subset"

#bash -c "python calculate_precision.py --run_id 10 --drug_repurposing --full --reeval --resistance --subset"

#bash -c "python evaluate_chatgpt.py --run_ids 12 --drug_repurposing --reeval --subset"
#bash -c "python evaluate_chatgpt.py --run_ids 12 --resistance --reeval --drug_repurposing --subset"
#bash -c "python evaluate_chatgpt.py --run_ids 12 --resistance_gt --reeval --drug_repurposing --subset"
#bash -c "python evaluate_chatgpt.py --run_ids 12 --reeval --precision --subset"

#bash -c "python calculate_precision.py --run_id 12 --drug_repurposing --full --reeval --subset"
#bash -c "python calculate_precision.py --run_id 12 --drug_repurposing --full --reeval --high --subset"
#bash -c "python calculate_precision.py --run_id 12 --drug_repurposing --full --reeval --matches --subset"
#bash -c "python calculate_precision.py --run_id 12 --drug_repurposing --full --reeval --high --matches --subset"

#bash -c "python calculate_precision.py --run_id 12 --drug_repurposing --full --reeval --resistance --subset"