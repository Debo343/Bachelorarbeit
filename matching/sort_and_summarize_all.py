#sort_and_summarize_all.py

# Aus MA übernommen 

# Ausführen
    # python sort_and_summarize_all.py --kb cosmic oncokb llm -r 1         # gesamter Lauf für alle 3 Quellen, runID:1 
    # python sort_and_summarize_all.py --kb llm -r 1 --subset              # gesamter Lauf nur für llm, runID:1 

# ruft für jeden Pat die sort_and_summarize.py auf 

import argparse
import pandas as pd
import subprocess
import sys  
import os 
import pickle

def parse_arguments():
    parser = argparse.ArgumentParser(description="Wrapper to run sort_and_summarize.py with specific arguments.")
    parser.add_argument('-b', '--base_dir', default="/home/ukt.ad.local/kimastd1/Daten/patient_matching", help='Base directory')

    # Add kb argument (accepts multiple values)
    parser.add_argument('--kb', nargs='+', required=True, help='Knowledge bases/LLM to use (cosmic, oncokb, llm)')
    parser.add_argument('-r', '--run_id', required=False)
    parser.add_argument('--subset', action="store_true")

    args = parser.parse_args()

    # Validate kb arguments
    valid_kbs = {"cosmic", "oncokb", "llm"}
    for kb in args.kb:
        if kb not in valid_kbs:
            parser.error(f"Invalid value for --kb: '{kb}'. Allowed values are: {', '.join(valid_kbs)}")
    if "llm" in args.kb and not args.run_id:
        parser.error("Run ID is required when using 'llm' as a knowledge base.")

    return args

def run_sort_and_summarize(subdir, args):
    # Placeholder function to call a subprocess for match_and_filter_cosmic.py
    print(f"Executing sort_and_summarize.py for patient {subdir}")
    command = [
        "python",
        "matching/sort_and_summarize.py",
        "-b", args.base_dir, 
        "-i", subdir, 
        "--kb", *args.kb
    ]
    if args.run_id:
        command.extend(["-r", args.run_id])
    subprocess.run(command)

def main():
    args = parse_arguments()

    # Iterate through the subdirectories in args.base_dir
    if args.subset:
        with open('/home/ukt.ad.local/kimastd1/Daten/selected_subdirs.pkl', 'rb') as f:
            subdirectories = pickle.load(f)
    else:
        subdirectories = sorted(os.listdir(args.base_dir))
    for subdir in subdirectories:
        run_sort_and_summarize(subdir, args)

if __name__ == '__main__':
    main()