# train.py

# llama feintuning mit den aus den Datenbankdaten erstellten Beispieldaten

# Aufruf:
    # python train.py
    # python train.py --epochs 2 --lr 1e-4 --max_length 4096

import argparse
import json
import math

import torch
from datasets import load_dataset
from peft import LoraConfig, TaskType
from transformers import AutoModelForCausalLM, AutoTokenizer, EarlyStoppingCallback
from trl import SFTConfig, SFTTrainer

BASE = "/home/ukt.ad.local/kimastd1"


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--model_path", default=f"{BASE}/models/Llama-3.1-8B-Instruct")
    p.add_argument("--adapter_path", default=f"{BASE}/llama31_adapter")
    p.add_argument("--train_file", default=f"{BASE}/Daten/training/train.jsonl")
    p.add_argument("--val_file", default=f"{BASE}/Daten/training/validation.jsonl")
    p.add_argument("--epochs", type=float, default=2)
    p.add_argument("--lr", type=float, default=1e-4)
    p.add_argument("--max_length", type=int, default=4096)
    p.add_argument("--batch_size", type=int, default=2)
    p.add_argument("--grad_accum", type=int, default=8)
    p.add_argument("--lora_r", type=int, default=16)
    p.add_argument("--lora_alpha", type=int, default=32)
    p.add_argument("--eval_steps", type=int, default=100)
    p.add_argument("--max_steps", type=int, default=-1, help="Für Testläufe, z. B. 20")
    return p.parse_args()


def to_prompt_completion(ex):
    msgs = ex["messages"]
    return {"prompt": [m for m in msgs if m["role"] != "assistant"],
            "completion": [m for m in msgs if m["role"] == "assistant"]}


def count_tokens(tokenizer, messages) -> int:
    text = tokenizer.apply_chat_template(messages, tokenize=False)
    return len(tokenizer(text, add_special_tokens=False)["input_ids"])


def main():
    args = parse_args()

    tokenizer = AutoTokenizer.from_pretrained(args.model_path)
    pad = "<|finetune_right_pad_id|>"
    tokenizer.pad_token = pad if pad in tokenizer.get_vocab() else tokenizer.eos_token
    tokenizer.padding_side = "right"

    data = load_dataset("json", data_files={"train": args.train_file, "validation": args.val_file})
    data = data.map(to_prompt_completion, remove_columns=data["train"].column_names)

    ex = data["train"][0]
    prompt_txt = tokenizer.apply_chat_template(ex["prompt"], tokenize=False, add_generation_prompt=True)
    full_txt = tokenizer.apply_chat_template(ex["prompt"] + ex["completion"], tokenize=False)
    if not full_txt.startswith(prompt_txt):
        raise SystemExit("Prompt stimmt nicht -> Template prüfen!")
    

    # falls samples zu lang sind werden sie komplett entfernt, damit sie nicht abgeschnitten (-> unvollständig) sind
    def n_tokens(ex):
        return {"n_tok": count_tokens(tokenizer, ex["prompt"] + ex["completion"])}

    data = data.map(n_tokens)
    for split in data:
        before = len(data[split])
        data[split] = data[split].filter(lambda ex: ex["n_tok"] <= args.max_length)
        lens = data[split]["n_tok"]
        print(f"{split}: {len(data[split])}/{before} Samples <= {args.max_length} Tokens "
              f"(max {max(lens)}, Mittel {sum(lens) / len(lens):.0f})")
    data = data.remove_columns("n_tok")

    peft_config = LoraConfig(
        r=args.lora_r,
        lora_alpha=args.lora_alpha,
        target_modules=["q_proj", "k_proj", "v_proj", "o_proj", "gate_proj", "up_proj", "down_proj"],
        lora_dropout=0.05,
        bias="none",
        task_type=TaskType.CAUSAL_LM,
    )

    model = AutoModelForCausalLM.from_pretrained(args.model_path, dtype=torch.bfloat16, device_map="auto")
    model.gradient_checkpointing_enable()


    if args.max_steps > 0:
        total_steps = args.max_steps
    else:
        total_steps = math.ceil(len(data["train"]) / (args.batch_size * args.grad_accum)) * args.epochs
    warmup_steps = max(1, int(0.03 * total_steps))
    print(f"Komplette Schrittanzahl: {int(total_steps)} | Warmupsteps: {warmup_steps}")

    sft_config = SFTConfig(
        output_dir=args.adapter_path,
        num_train_epochs=args.epochs,
        max_steps=args.max_steps,
        max_length=args.max_length,
        per_device_train_batch_size=args.batch_size,
        per_device_eval_batch_size=args.batch_size,
        gradient_accumulation_steps=args.grad_accum,
        optim="paged_adamw_8bit",
        learning_rate=args.lr,
        lr_scheduler_type="cosine",
        warmup_steps=warmup_steps,
        weight_decay=0.01,
        logging_steps=5,
        eval_strategy="steps",
        eval_steps=args.eval_steps,
        save_strategy="steps",
        save_steps=args.eval_steps,
        save_total_limit=3,
        load_best_model_at_end=True,
        metric_for_best_model="eval_loss",
        greater_is_better=False,
        bf16=True,
        completion_only_loss=True,  
        packing=False,
        loss_type="nll",
        report_to="none",
    )

    trainer = SFTTrainer(
        model=model,
        train_dataset=data["train"],
        eval_dataset=data["validation"],
        peft_config=peft_config,
        processing_class=tokenizer,
        args=sft_config,
        callbacks=[EarlyStoppingCallback(early_stopping_patience=3)],
    )

    print("Training startet")
    trainer.train()


    trainer.model.save_pretrained(args.adapter_path)
    with open(f"{args.adapter_path}/training_args_used.json", "w") as f:
        json.dump(vars(args), f, indent=2)
    print(f"Training abgeschlossen. Bester Checkpoint: {trainer.state.best_model_checkpoint}")


if __name__ == "__main__":
    main()