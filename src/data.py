"""
data.py -- block 3b: training and validation windows (DECISIONS 13 and 15).

Self-contained (numpy + torch only) so it runs on Kaggle without Biopython. The genetic code is written out here;
tests check it against harmonize.py.

Training windows: species chosen uniformly (balanced), then a gene with probability proportional to its length,
then a uniform start; 512 nt; shorter genes are padded. Each item draws its randomness from (seed, epoch, index),
so results do not depend on the number of data-loader workers. Harmonised arm: the codons covering the window are
redrawn uniformly among synonyms (start codon of the gene kept, stop among the three stops), afresh each epoch.
Masking: 15% of real positions, 80% mask token / 10% random base / 10% unchanged; labels -100 elsewhere.
Each item also carries the codon position (0, 1, 2) of every nucleotide, used only for diagnostics.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
import torch
from torch.utils.data import Dataset

from model import MASK, PAD

BASE_CODE = np.full(256, 255, dtype=np.uint8)
for _i, _b in enumerate("ACGT"):
    BASE_CODE[ord(_b)] = _i
_AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"   # standard code, codons in TCAG order
_TCAG = "TCAG"
CODE = {a + b + c: _AA[16 * i + 4 * j + k] for i, a in enumerate(_TCAG) for j, b in enumerate(_TCAG)
        for k, c in enumerate(_TCAG)}


def codon_index(codon: str) -> int:
    return 16 * "ACGT".index(codon[0]) + 4 * "ACGT".index(codon[1]) + "ACGT".index(codon[2])


_classes: dict[str, list[int]] = {}
for _c, _a in sorted(CODE.items()):
    _classes.setdefault(_a, []).append(codon_index(_c))
N_SYN = np.zeros(64, dtype=np.int64)
SYN_TABLE = np.zeros((64, 6), dtype=np.int64)          # SYN_TABLE[c, j] = j-th synonym of codon c
for _members in _classes.values():
    for _c in _members:
        N_SYN[_c] = len(_members)
        SYN_TABLE[_c, :len(_members)] = _members
CODON_BASES = np.array([[c // 16, (c // 4) % 4, c % 4] for c in range(64)], dtype=np.uint8)


def encode(seq: str) -> np.ndarray:
    arr = BASE_CODE[np.frombuffer(seq.encode(), dtype=np.uint8)]
    if (arr == 255).any():
        raise ValueError("non-ACGT letter in a CDS")
    return arr


def harmonise_window(gene: np.ndarray, start: int, length: int, rng: np.random.Generator) -> np.ndarray:
    """Harmonised version of gene[start:start+length]: every covered codon redrawn among its synonyms."""
    c0, c1 = start // 3, -(-(start + length) // 3)
    cod = gene[3 * c0:3 * c1].reshape(-1, 3).astype(np.int64)
    idx = 16 * cod[:, 0] + 4 * cod[:, 1] + cod[:, 2]
    pick = (rng.random(len(idx)) * N_SYN[idx]).astype(np.int64)
    new = SYN_TABLE[idx, pick]
    if c0 == 0:
        new[0] = idx[0]                                   # the start codon of the gene is kept
    off = start - 3 * c0
    return CODON_BASES[new].reshape(-1)[off:off + length]


def mask_tokens(tokens: np.ndarray, rng: np.random.Generator, p: float = 0.15):
    real = tokens != PAD
    chosen = (rng.random(len(tokens)) < p) & real
    if not chosen.any():
        chosen[rng.choice(np.flatnonzero(real))] = True
    inputs = tokens.astype(np.int64)                  # int64 first: -100 does not fit the uint8 tokens
    labels = np.where(chosen, inputs, -100)
    inputs = inputs.copy()
    u = rng.random(len(tokens))
    inputs[chosen & (u < 0.8)] = MASK
    rand = chosen & (u >= 0.8) & (u < 0.9)
    inputs[rand] = rng.integers(0, 4, rand.sum())
    return inputs, labels


@dataclass
class Corpus:
    table: pd.DataFrame
    seqs: list[np.ndarray]

    @classmethod
    def load(cls, path: str) -> "Corpus":
        table = pd.read_csv(path, sep="\t", compression="infer")   # .tsv.gz or .tsv (Kaggle unpacks uploads)
        seqs = [encode(s) for s in table["cds"]]
        return cls(table.drop(columns="cds").reset_index(drop=True), seqs)

    def rows(self, role: str, split: str) -> np.ndarray:
        t = self.table
        return np.flatnonzero((t["role"] == role).to_numpy() & (t["split"] == split).to_numpy())


def _window(seq: np.ndarray, start: int, length: int, harmonised: bool, rng) -> tuple[np.ndarray, np.ndarray]:
    n = min(length, len(seq) - start)
    w = harmonise_window(seq, start, n, rng) if harmonised else seq[start:start + n]
    tokens = np.full(length, PAD, dtype=np.uint8)
    tokens[:n] = w
    codon_pos = np.full(length, -1, dtype=np.int64)
    codon_pos[:n] = (start + np.arange(n)) % 3
    return tokens, codon_pos


class TrainWindows(Dataset):
    def __init__(self, corpus: Corpus, harmonised: bool, seed: int, length: int = 512,
                 windows_per_epoch: int | None = None):
        self.c, self.harmonised, self.seed, self.length = corpus, harmonised, seed, length
        rows = corpus.rows("train", "train")
        keys = corpus.table.loc[rows, "key"].to_numpy()
        self.species = sorted(set(keys))
        self.by_species = [rows[keys == s] for s in self.species]
        self.cum_len = [np.cumsum([len(corpus.seqs[r]) for r in rs]) for rs in self.by_species]
        total = sum(int(c[-1]) for c in self.cum_len)
        self.n = windows_per_epoch or round(total / length)
        self.epoch = 0

    def set_epoch(self, epoch: int) -> None:
        self.epoch = epoch

    def __len__(self) -> int:
        return self.n

    def __getitem__(self, i: int):
        rng = np.random.default_rng([self.seed, self.epoch, i])
        s = int(rng.integers(len(self.species)))
        cum = self.cum_len[s]
        row = self.by_species[s][int(np.searchsorted(cum, rng.random() * cum[-1], side="right"))]
        seq = self.c.seqs[row]
        start = int(rng.integers(0, len(seq) - self.length + 1)) if len(seq) > self.length else 0
        tokens, codon_pos = _window(seq, start, self.length, self.harmonised, rng)
        inputs, labels = mask_tokens(tokens, rng)
        return dict(input_ids=torch.from_numpy(inputs), labels=torch.from_numpy(labels),
                    codon_pos=torch.from_numpy(codon_pos), species=s)


class FixedWindows(Dataset):
    """Deterministic evaluation windows (same every epoch): up to `per_gene` windows per selected sequence."""

    def __init__(self, corpus: Corpus, rows: np.ndarray, harmonised: bool, seed: int, length: int = 512,
                 per_gene: int = 2):
        rng = np.random.default_rng([seed, 7])
        self.items = []
        for r in rows:
            seq = corpus.seqs[r]
            for _ in range(per_gene if len(seq) > length else 1):
                start = int(rng.integers(0, len(seq) - length + 1)) if len(seq) > length else 0
                tokens, codon_pos = _window(seq, start, length, harmonised, rng)
                inputs, labels = mask_tokens(tokens, rng)
                self.items.append(dict(input_ids=torch.from_numpy(inputs), labels=torch.from_numpy(labels),
                                       codon_pos=torch.from_numpy(codon_pos), species=0))

    def __len__(self) -> int:
        return len(self.items)

    def __getitem__(self, i: int):
        return self.items[i]
