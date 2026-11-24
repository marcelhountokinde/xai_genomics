"""
train.py -- block 3b: train one arm with one seed (DECISIONS 15).

    python train.py --data xai_corpus_v1.tsv.gz --arm natural --seed 1 --out runs/natural_s1
    python train.py ... --resume            # continue from runs/.../last.pt (Kaggle sessions stop at 12 h)
    python train.py ... --max-steps 300     # short trial: measures speed, checks everything runs

Each epoch: training windows (balanced over the 11 training species), then evaluation on fixed windows from the
validation families of (a) the training species, used to pick the best model and to stop early, and (b) the 4
held-out species, logged only. Logged: loss, accuracy, and accuracy at codon positions 1/2/3 (diagnostic; the
model never sees the frame). Saved: checkpoints at steps 0, 250, 500, 1k, 2k ... (doubling), best.pt (lowest
validation loss), last.pt (everything needed to resume), log.csv, config.json.
"""
from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F
from torch.utils.data import DataLoader

from data import Corpus, FixedWindows, TrainWindows
from model import ModelConfig, NucleotideTransformer

CHECKPOINT_STEPS = [0] + [250 * 2 ** k for k in range(12)]       # 0, 250, 500, 1k, 2k, ... 512k


def evaluate(model, loader, device) -> dict:
    model.eval()
    loss_sum, n, correct, pos_correct, pos_n = 0.0, 0, 0, np.zeros(3), np.zeros(3)
    with torch.no_grad():
        for b in loader:
            x, y, cp = b["input_ids"].to(device), b["labels"].to(device), b["codon_pos"].to(device)
            with torch.autocast(device_type=device.type, dtype=torch.float16, enabled=device.type == "cuda"):
                logits = model(x)
            sel = y != -100
            loss_sum += F.cross_entropy(logits[sel].float(), y[sel], reduction="sum").item()
            hit = logits[sel].argmax(-1) == y[sel]
            n += int(sel.sum())
            correct += int(hit.sum())
            for p in range(3):
                m = cp[sel] == p
                pos_correct[p] += int(hit[m].sum())
                pos_n[p] += int(m.sum())
    model.train()
    acc_pos = pos_correct / np.maximum(pos_n, 1)
    return dict(loss=loss_sum / n, acc=correct / n, acc_pos1=acc_pos[0], acc_pos2=acc_pos[1], acc_pos3=acc_pos[2])


def lr_at(step: int, base: float, warmup: int, total: int) -> float:
    if step < warmup:
        return base * (step + 1) / warmup
    progress = min(1.0, (step - warmup) / max(1, total - warmup))
    return base * (0.1 + 0.9 * 0.5 * (1 + math.cos(math.pi * progress)))      # cosine down to 10%


def main() -> int:
    ap = argparse.ArgumentParser(description="Train one arm of the nucleotide transformer.")
    ap.add_argument("--data", required=True)
    ap.add_argument("--arm", choices=["natural", "harmonised"], required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--batch", type=int, default=64)
    ap.add_argument("--lr", type=float, default=5e-4)
    ap.add_argument("--weight-decay", type=float, default=0.01)
    ap.add_argument("--warmup", type=int, default=1000)
    ap.add_argument("--max-epochs", type=int, default=100)
    ap.add_argument("--patience", type=int, default=10)
    ap.add_argument("--max-steps", type=int, default=0, help="stop after this many steps (short trials)")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--layers", type=int, default=8)
    ap.add_argument("--d-model", type=int, default=256)
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(args.seed)
    np.random.seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    harmonised = args.arm == "harmonised"

    corpus = Corpus.load(args.data)
    train_ds = TrainWindows(corpus, harmonised, args.seed)
    val_ds = FixedWindows(corpus, corpus.rows("train", "validation"), harmonised, seed=12345)
    held_ds = FixedWindows(corpus, corpus.rows("heldout", "validation"), harmonised, seed=12345)
    loader_kw = dict(batch_size=args.batch, num_workers=args.workers, pin_memory=device.type == "cuda")
    val_loader = DataLoader(val_ds, shuffle=False, **loader_kw)
    held_loader = DataLoader(held_ds, shuffle=False, **loader_kw)
    steps_per_epoch = math.ceil(len(train_ds) / args.batch)
    total_steps = args.max_steps or args.max_epochs * steps_per_epoch

    cfg = ModelConfig(n_layers=args.layers, d_model=args.d_model, n_heads=8, d_ff=4 * args.d_model)
    model = NucleotideTransformer(cfg).to(device)
    decay = [p for n, p in model.named_parameters() if p.dim() >= 2]
    no_decay = [p for n, p in model.named_parameters() if p.dim() < 2]
    opt = torch.optim.AdamW([{"params": decay, "weight_decay": args.weight_decay},
                             {"params": no_decay, "weight_decay": 0.0}], lr=args.lr, betas=(0.9, 0.98))
    scaler = torch.amp.GradScaler("cuda", enabled=device.type == "cuda")

    state = dict(epoch=0, step=0, best=float("inf"), bad_epochs=0, total_steps=total_steps)
    if args.resume and (out / "last.pt").exists():
        ck = torch.load(out / "last.pt", map_location=device, weights_only=False)
        model.load_state_dict(ck["model"])
        opt.load_state_dict(ck["opt"])
        scaler.load_state_dict(ck["scaler"])
        state = ck["state"]
        total_steps = state["total_steps"]           # the learning-rate schedule is fixed at the first launch
        torch.set_rng_state(ck["torch_rng"])
        print(f"resumed at epoch {state['epoch']}, step {state['step']}")
    else:
        (out / "config.json").write_text(json.dumps(dict(args=vars(args), model=cfg.to_dict(),
                                                         n_params=model.n_params(),
                                                         windows_per_epoch=len(train_ds),
                                                         steps_per_epoch=steps_per_epoch,
                                                         train_species=train_ds.species,
                                                         val_windows=len(val_ds), heldout_windows=len(held_ds)),
                                                    indent=2))
        with open(out / "log.csv", "w") as f:
            f.write("epoch,step,lr,train_loss,val_loss,val_acc,val_acc_pos1,val_acc_pos2,val_acc_pos3,"
                    "heldout_loss,heldout_acc,seconds\n")
    print(f"{args.arm} seed {args.seed} on {device}: {model.n_params() / 1e6:.2f} M parameters, "
          f"{len(train_ds)} windows/epoch, {steps_per_epoch} steps/epoch, {len(val_ds)} validation windows")

    def save_model(path: Path):
        torch.save(dict(model=model.state_dict(), config=cfg.to_dict(), step=state["step"],
                        epoch=state["epoch"], arm=args.arm, seed=args.seed), path)

    if state["step"] == 0:
        save_model(out / "ckpt_step0.pt")                              # untrained: the random-weights control
    model.train()
    done = False
    while state["epoch"] < args.max_epochs and not done:
        train_ds.set_epoch(state["epoch"])
        loader = DataLoader(train_ds, shuffle=False, drop_last=True, **loader_kw)
        t0, run_loss, run_n = time.time(), 0.0, 0
        for b in loader:
            x, y = b["input_ids"].to(device, non_blocking=True), b["labels"].to(device, non_blocking=True)
            for g in opt.param_groups:
                g["lr"] = lr_at(state["step"], args.lr, args.warmup, total_steps)
            with torch.autocast(device_type=device.type, dtype=torch.float16, enabled=device.type == "cuda"):
                logits = model(x)
                loss = F.cross_entropy(logits.view(-1, 4).float(), y.view(-1), ignore_index=-100)
            opt.zero_grad(set_to_none=True)
            scaler.scale(loss).backward()
            scaler.unscale_(opt)
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            scaler.step(opt)
            scaler.update()
            state["step"] += 1
            run_loss += loss.item()
            run_n += 1
            if state["step"] in CHECKPOINT_STEPS:
                save_model(out / f"ckpt_step{state['step']}.pt")
            if args.max_steps and state["step"] >= args.max_steps:
                done = True
                break
        v, h = evaluate(model, val_loader, device), evaluate(model, held_loader, device)
        secs = time.time() - t0
        lr = opt.param_groups[0]["lr"]
        with open(out / "log.csv", "a") as f:
            f.write(f"{state['epoch']},{state['step']},{lr:.3e},{run_loss / max(run_n, 1):.4f},{v['loss']:.4f},"
                    f"{v['acc']:.4f},{v['acc_pos1']:.4f},{v['acc_pos2']:.4f},{v['acc_pos3']:.4f},"
                    f"{h['loss']:.4f},{h['acc']:.4f},{secs:.0f}\n")
        tok_s = run_n * args.batch * 512 / secs
        print(f"epoch {state['epoch']:3d} step {state['step']:6d}  train {run_loss / max(run_n, 1):.4f}  "
              f"val {v['loss']:.4f} acc {v['acc']:.3f} (pos1 {v['acc_pos1']:.3f} pos2 {v['acc_pos2']:.3f} "
              f"pos3 {v['acc_pos3']:.3f})  held-out {h['loss']:.4f}  {secs:.0f}s ({tok_s / 1e3:.0f}k tok/s)",
              flush=True)
        state["epoch"] += 1
        if v["loss"] < state["best"] - 1e-4:
            state["best"], state["bad_epochs"] = v["loss"], 0
            save_model(out / "best.pt")
        else:
            state["bad_epochs"] += 1
        torch.save(dict(model=model.state_dict(), opt=opt.state_dict(), scaler=scaler.state_dict(), state=state,
                        torch_rng=torch.get_rng_state()), out / "last.pt")
        if state["bad_epochs"] >= args.patience:
            print(f"early stop: no validation improvement for {args.patience} epochs")
            break
    save_model(out / "final.pt")
    print(f"done: best validation loss {state['best']:.4f}; files in {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
