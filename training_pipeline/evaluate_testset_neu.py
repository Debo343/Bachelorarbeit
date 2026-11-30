# evaluate_testset_neu.py

# Inferenz mit den Beispiel Pat. Daten test.jsonl

# Aufruf:
    # python evaluate_testset_neu.py -r 1
    # python evaluate_testset_neu.py -r 0 --adapter_path ""   -> ohne Adapter => nur Basismodell 

# Output: 
    # llm_output_<run_id>.json  (in Pat. Ordnern)
    # (+ llm_raw_<run_id>.txt)

import argparse
import json
from pathlib import Path

from vllm import LLM, SamplingParams
from vllm.lora.request import LoRARequest

BASE = "/home/ukt.ad.local/kimastd1"
RANDOM_STATE = 444


def parse_args():
    p = argparse.ArgumentParser(description="Inferenz auf dem synthetischen Testset")
    p.add_argument("-r", "--run_id", default="1")
    p.add_argument("-b", "--base_dir", default=f"{BASE}/Daten/training/patient_matching")
    p.add_argument("--model_path", default=f"{BASE}/models/Llama-3.1-8B-Instruct")
    p.add_argument("--adapter_path", default=f"{BASE}/llama31_adapter")
    p.add_argument("--test_file", default=f"{BASE}/Daten/training/test.jsonl")
    p.add_argument("--temperature", type=float, default=0.2)
    p.add_argument("--max_tokens", type=int, default=4096)
    p.add_argument("--max_model_len", type=int, default=8192)
    p.add_argument("--limit", type=int, default=0, help="Samplesanzahl (0 = alle)")
    p.add_argument("--batch_size", type=int, default=64)
    return p.parse_args()


def patient_id_from_prompt(messages, idx):
    user = next(m["content"] for m in messages if m["role"] == "user")
    for line in user.split("\n"):
        if line.startswith("Patient ID:"):
            return line.split(":", 1)[1].strip()
    return f"test_patient_{idx}"


def parse_answer(text):
    cleaned = text.replace("```json", "").replace("```", "").strip()
    try:
        result = json.loads(cleaned)
    except json.JSONDecodeError:
        return None
    if isinstance(result, dict):
        result = [result]
    return result if isinstance(result, list) else None


def main():
    args = parse_args()
    with open(args.test_file, encoding="utf-8") as f:
        samples = [json.loads(line) for line in f if line.strip()]
    if args.limit:
        samples = samples[: args.limit]
    print(f"{len(samples)} Testsamples aus {args.test_file}")

    llm = LLM(model=args.model_path, enable_lora=True, max_lora_rank=16, max_model_len=args.max_model_len,
              tensor_parallel_size=1, gpu_memory_utilization=0.9)
    params = SamplingParams(temperature=args.temperature, max_tokens=args.max_tokens, seed=RANDOM_STATE)
    lora = LoRARequest("oncology_adapter", 1, args.adapter_path) if args.adapter_path else None

    conversations = [[m for m in s["messages"] if m["role"] != "assistant"] for s in samples]
    n_invalid = 0
    for start in range(0, len(conversations), args.batch_size):
        batch = conversations[start:start + args.batch_size]
        outputs = llm.chat(messages=batch, sampling_params=params, lora_request=lora)
        for j, out in enumerate(outputs):
            idx = start + j
            text = out.outputs[0].text.strip()
            parsed = parse_answer(text)
            if parsed is None:
                n_invalid += 1
            pid = patient_id_from_prompt(conversations[idx], idx)
            pdir = Path(args.base_dir) / pid
            pdir.mkdir(parents=True, exist_ok=True)
            # Ungültiges JSON -> leere Liste speichern (wie match_all_llm.py), Rohtext separat
            with open(pdir / f"llm_output_{args.run_id}.json", "w", encoding="utf-8") as f:
                json.dump(parsed if parsed is not None else [], f, indent=2, ensure_ascii=False)
            (pdir / f"llm_raw_{args.run_id}.txt").write_text(text, encoding="utf-8")
        print(f"{min(start + args.batch_size, len(conversations))}/{len(conversations)} verarbeitet")

    print(f"Inferenz abgeschlossen. Ungültiges JSON: {n_invalid}/{len(samples)}")


if __name__ == "__main__":
    main()
