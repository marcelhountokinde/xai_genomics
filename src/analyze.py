"""
analyze.py -- block 3c: from the extraction outputs to the tests fixed in DECISIONS 14 and 16.

    python src/analyze.py --results results --data data/interim/kaggle/xai_corpus_v1.tsv.gz

Reads results/ (written by extract.py on Kaggle), the corpus (for the baselines) and the TimeTree divergence matrix.
Writes results/analysis/:
    probes_by_model.csv   letter probes, mean over the 5 folds, per model, checkpoint, input, layer, task, test set
    probes_summary.csv    the same, mean / min / max over the 3 seeds of each arm
    probe_floors.csv      reference: "always the most frequent answer" for each task (no model at all)
    geometry.csv          per model, checkpoint, input, layer, species group, family set and distance:
                          Mantel rho vs divergence (TimeTree ties, and the epsilon tie-break), best baseline,
                          and for the main settings p-values and the partial Mantel controlling for that baseline
    baselines.csv         Mantel rho of every model-free baseline, per input, group, family set and distance
    seeds.csv             agreement of the species distance matrices between seeds (Mantel rho between them)
    draws.csv             harmonised draw 1 vs draw 2 (same model, best checkpoint): agreement of the matrices
    heldout.csv           placement of tomato, honeybee and the two fungi (expectations of DECISIONS 12)
    lineage.csv           lineage probe (animal vs plant) on per-gene vectors; what it answers for the fungi
    mlm.csv               masked-letter accuracy per condition, with arm and seed (confusion measure of case 3)
    summary.txt           the main numbers at the best checkpoint, for reading

Main settings (DECISIONS 16): family set "complete" (families present in every species of the test), distance
"zscore_cosine" (each dimension standardised over the genes of the test, then cosine). Sensitivity: family set
"pairwise" (all families shared by each pair) and distances "center_cosine" and "zscore_euclid".
"""
from __future__ import annotations

import argparse
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from data import CODE, Corpus                                         # noqa: E402
from extract import CLADE, LAMBDAS, N_FOLDS, accuracy, fit_logreg, input_genes, standardise   # noqa: E402
from mantel import mantel, mantel_rho, partial_mantel                 # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EPSILON = 0.001                                                       # DECISIONS 4.1
N_PERM = 9999
GROUPS = {
    "all15": sorted(CLADE),
    "animals": sorted(k for k, c in CLADE.items() if c == "animal"),
    "plants": sorted(k for k, c in CLADE.items() if c == "plant"),
}
HELDOUT = ["yeast", "pombe", "honeybee", "tomato"]                    # DECISIONS 12
METRICS = {"zscore_cosine": ("zscore", "cosine"), "center_cosine": ("center", "cosine"),
           "zscore_euclid": ("zscore", "euclid")}
MAIN_METRIC, MAIN_FAMSET = "zscore_cosine", "complete"
FAMSETS = ["complete", "pairwise"]
TAG = re.compile(r"(?P<arm>natural|harmonised)_s(?P<seed>\d+)__(?P<ckpt>[a-z0-9_]+)__(?P<input>[a-z0-9]+)")


# ---------------------------------------------------------------- divergence matrix
def divergence(species: list[str], eps: bool) -> np.ndarray:
    div = pd.read_csv(ROOT / "data" / "processed" / "divergence_mya.csv", index_col=0).round(6)
    d = div.loc[species, species].to_numpy(dtype=float).copy()
    if eps and "nematostella" in species:
        i = species.index("nematostella")
        for j, s in enumerate(species):
            if CLADE[s] == "animal" and s != "nematostella":
                d[i, j] += EPSILON
                d[j, i] += EPSILON
    return d


# ---------------------------------------------------------------- distances between species
class Geometry:
    """Species distance matrices from per-gene vectors: per family, the distance between two species' genes; then
    the median over families (DECISIONS 16)."""

    def __init__(self, genes: pd.DataFrame):
        self.hogs = sorted(genes["HOG"].unique())
        self.species = sorted(genes["key"].unique())
        self.idx = np.full((len(self.hogs), len(self.species)), -1)
        h = {x: i for i, x in enumerate(self.hogs)}
        s = {x: i for i, x in enumerate(self.species)}
        for g, (hog, key) in enumerate(zip(genes["HOG"], genes["key"])):
            self.idx[h[hog], s[key]] = g

    def family_index(self, group: list[str], famset: str) -> np.ndarray:
        idx = self.idx[:, [self.species.index(s) for s in group]]
        keep = (idx >= 0).all(1) if famset == "complete" else (idx >= 0).sum(1) >= 2
        return idx[keep]

    def n_families(self, group: list[str], famset: str) -> int:
        return len(self.family_index(group, famset))

    def matrix(self, vectors: np.ndarray, group: list[str], famset: str, metric: str) -> np.ndarray:
        """vectors: (genes, d). metric: a key of METRICS, or 'absdiff' for one-number features."""
        idx = self.family_index(group, famset)
        present = idx >= 0
        x = vectors[np.clip(idx, 0, None)].astype(np.float64)                 # (F, S, d)
        x[~present] = np.nan
        used = x[present]
        if metric == "absdiff":
            d = np.abs(x[:, :, None, 0] - x[:, None, :, 0])
        else:
            prep, dist = METRICS[metric]
            x = x - used.mean(0)
            if prep == "zscore":
                x = x / np.maximum(used.std(0), 1e-12)
            if dist == "cosine":
                xn = x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-12)
                d = 1.0 - np.einsum("fsd,ftd->fst", xn, xn)
            else:
                n2 = (x * x).sum(-1)
                d = np.sqrt(np.clip(n2[:, :, None] + n2[:, None, :] - 2 * np.einsum("fsd,ftd->fst", x, x), 0, None))
        d[~(present[:, :, None] & present[:, None, :])] = np.nan
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            m = np.nanmedian(d, axis=0)
        np.fill_diagonal(m, 0.0)
        return m


# ---------------------------------------------------------------- model-free baselines (DECISIONS 14)
SENSE = sorted(c for c, a in CODE.items() if a != "*")
AMINO20 = sorted(set(CODE.values()) - {"*"})


def kmer_freq(seq: np.ndarray, k: int) -> np.ndarray:
    code = np.zeros(len(seq) - k + 1, dtype=np.int64)
    for j in range(k):
        code = code * 4 + seq[j:len(seq) - k + 1 + j]
    f = np.bincount(code, minlength=4 ** k).astype(float)
    return f / f.sum()


def baseline_features(seqs: list[np.ndarray]) -> dict[str, np.ndarray]:
    feats: dict[str, list] = {k: [] for k in ["gc", "gc3", "codon_usage", "kmer1", "kmer2", "kmer3", "kmer4",
                                              "aa_composition", "dipeptide"]}
    sense_i = {c: i for i, c in enumerate(SENSE)}
    aa_i = {a: i for i, a in enumerate(AMINO20)}
    for s in seqs:
        cod = s[:len(s) - len(s) % 3].reshape(-1, 3)
        codons = ["".join("ACGT"[b] for b in c) for c in cod]
        if codons and CODE[codons[-1]] == "*":                    # GC and GC3 exclude the stop codon (DECISIONS 8)
            cod, codons = cod[:-1], codons[:-1]
        gcm = (cod == 1) | (cod == 2)                             # C = 1, G = 2
        feats["gc"].append([gcm.mean()])
        feats["gc3"].append([gcm[:, 2].mean()])
        cu = np.zeros(len(SENSE))
        prot = [CODE[c] for c in codons if CODE[c] != "*"]
        for c in codons:
            if c in sense_i:
                cu[sense_i[c]] += 1
        feats["codon_usage"].append(cu / max(cu.sum(), 1))
        for k in range(1, 5):
            feats[f"kmer{k}"].append(kmer_freq(s, k))
        ac = np.bincount([aa_i[a] for a in prot], minlength=20).astype(float)
        feats["aa_composition"].append(ac / max(ac.sum(), 1))
        dp = np.bincount([20 * aa_i[a] + aa_i[b] for a, b in zip(prot[:-1], prot[1:])], minlength=400).astype(float)
        feats["dipeptide"].append(dp / max(dp.sum(), 1))
    return {k: np.array(v, dtype=float) for k, v in feats.items()}


def baseline_metric(name: str, metric: str) -> str:
    return "absdiff" if name in ("gc", "gc3") else metric


# ---------------------------------------------------------------- lineage probe on per-gene vectors
def lineage_probe(v: np.ndarray, genes: pd.DataFrame) -> dict:
    """Animal vs plant, trained on training species, 5-fold by family; held-out species read on the test fold."""
    fold = genes["fold"].to_numpy()
    train_sp = (genes["role"] == "train").to_numpy()
    clade = genes["clade"].to_numpy()
    y_all = torch.from_numpy((clade == "animal").astype(np.int64))
    x_all = torch.from_numpy(v.astype(np.float32))
    out = {"train_species": [], "honeybee": [], "tomato": []}
    fungal_p, fungal_conf = [], []
    for k in range(N_FOLDS):
        tr = (fold != k) & train_sp
        inner = min(f for f in range(N_FOLDS) if f != k)
        itr, iva = tr & (fold != inner), tr & (fold == inner)
        a, b = standardise(x_all[itr], x_all[iva])
        scores = [accuracy(b, y_all[iva], fit_logreg(a, y_all[itr], 2, lam)) for lam in LAMBDAS]
        lam = LAMBDAS[int(np.argmax(scores))]
        test = fold == k
        a, t = standardise(x_all[tr], x_all[test])
        wb = fit_logreg(a, y_all[tr], 2, lam)
        prob = torch.softmax(t @ wb[0] + wb[1], 1)[:, 1].numpy()           # P(animal)
        keys = genes["key"].to_numpy()[test]
        yt = y_all[test].numpy()
        ok = (prob > 0.5).astype(int) == yt
        out["train_species"].append(ok[train_sp[test]])
        out["honeybee"].append(ok[keys == "honeybee"])
        out["tomato"].append(ok[keys == "tomato"])
        fung = np.isin(keys, ["yeast", "pombe"])
        fungal_p.append(prob[fung])
        fungal_conf.append(np.maximum(prob[fung], 1 - prob[fung]))
    res = {f"acc_{k}": float(np.concatenate(v).mean()) for k, v in out.items()}
    fp = np.concatenate(fungal_p)
    res.update(fungi_p_animal=float(fp.mean()), fungi_frac_animal=float((fp > 0.5).mean()),
               fungi_confidence=float(np.concatenate(fungal_conf).mean()), n_fungal_genes=int(len(fp)))
    return res


# ---------------------------------------------------------------- held-out placement (DECISIONS 12)
def heldout_placement(m: np.ndarray, species: list[str], gc3_m: np.ndarray) -> dict:
    """m, gc3_m: all-15 species distance matrices (model, and median |dGC3| on the same input)."""
    i = {s: n for n, s in enumerate(species)}
    train = [s for s in species if s not in HELDOUT]
    t_an = [s for s in train if CLADE[s] == "animal"]
    t_pl = [s for s in train if CLADE[s] == "plant"]

    def rank_of(target: str, of: str, mat: np.ndarray) -> int:          # 1 = nearest among training species
        d = {s: mat[i[of], i[s]] for s in train}
        return 1 + sum(v < d[target] for v in d.values())

    def mean_to(of: str, group: list[str]) -> float:
        return float(np.mean([m[i[of], i[s]] for s in group]))

    res = dict(
        tomato_nearest=min(train, key=lambda s: m[i["tomato"], i[s]]),
        tomato_rank_arabidopsis=rank_of("arabidopsis", "tomato", m),
        tomato_rank_soybean=rank_of("soybean", "tomato", m),
        tomato_plants_minus_animals=mean_to("tomato", t_pl) - mean_to("tomato", t_an),
        honeybee_rank_drosophila=rank_of("drosophila", "honeybee", m),
        honeybee_rank_drosophila_gc3=rank_of("drosophila", "honeybee", gc3_m),
    )
    for f in ["yeast", "pombe"]:
        res[f"{f}_animals_minus_plants"] = mean_to(f, t_an) - mean_to(f, t_pl)    # < 0: nearer the animals
        res[f"{f}_nearest"] = min(train, key=lambda s: m[i[f], i[s]])
    res["fungi_pair_distance"] = float(m[i["yeast"], i["pombe"]])
    res["fungi_min_to_training"] = float(min(m[i[f], i[s]] for f in ["yeast", "pombe"] for s in train))
    return res


# ---------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--results", default=str(ROOT / "results"))
    ap.add_argument("--data", default=str(ROOT / "data" / "interim" / "kaggle" / "xai_corpus_v1.tsv.gz"))
    ap.add_argument("--n-perm", type=int, default=N_PERM)
    args = ap.parse_args()
    res = Path(args.results)
    out = res / "analysis"
    out.mkdir(exist_ok=True)

    genes = pd.read_csv(res / "genes.csv")
    letters = pd.read_csv(res / "letters.csv")
    geo = Geometry(genes)
    assert geo.species == GROUPS["all15"], "the validation genes must cover the 15 species"
    divs = {(g, e): divergence(GROUPS[g], e) for g in GROUPS for e in (False, True)}
    lines = []

    def say(s: str = ""):
        print(s, flush=True)
        lines.append(s)

    say("Families per test (validation set): " + ", ".join(
        f"{g} {fs} {geo.n_families(GROUPS[g], fs)}" for g in GROUPS for fs in FAMSETS))

    # ---- conditions
    conds = []
    for f in sorted((res / "means").glob("*.npz")):
        m = TAG.fullmatch(f.stem)
        conds.append(dict(tag=f.stem, path=f, model=f"{m['arm']}_s{m['seed']}", arm=m["arm"], seed=int(m["seed"]),
                          ckpt=m["ckpt"], input=m["input"]))
    cond = pd.DataFrame(conds)
    # untrained checkpoints first: their matrices are the random-model baseline of the later checkpoints
    cond = cond.assign(first=cond.ckpt != "ckpt_step0").sort_values(["first", "tag"]).drop(columns="first")
    say(f"{len(cond)} conditions found")

    # ---- probes
    pr = pd.read_csv(res / "probes.csv")
    pr["arm"] = pr["model"].str.split("_").str[0]
    pr["seed"] = pr["model"].str.extract(r"_s(\d+)").astype(int)
    by_model = pr.groupby(["arm", "seed", "model", "ckpt", "input", "layer", "task", "test_set"]).acc.agg(
        acc="mean", fold_sd="std").reset_index()
    by_model.to_csv(out / "probes_by_model.csv", index=False)
    summ = by_model.groupby(["arm", "ckpt", "input", "layer", "task", "test_set"]).acc.agg(
        ["mean", "min", "max", "count"]).reset_index()
    summ.to_csv(out / "probes_summary.csv", index=False)
    floors = []
    for task, col in [("codon_pos", "codon_pos"), ("amino_acid", "aa")]:
        for rule in ["most_frequent_overall", "most_frequent_for_this_letter"]:
            accs = {"train_species": [], "heldout_species": []}
            for k in range(N_FOLDS):
                trn = letters[(letters.fold != k) & (letters.role == "train")]
                for ts, role in [("train_species", "train"), ("heldout_species", "heldout")]:
                    te = letters[(letters.fold == k) & (letters.role == role)]
                    if rule == "most_frequent_overall":
                        pred = pd.Series(trn[col].value_counts().idxmax(), index=te.index)
                    else:
                        pred = te.letter.map(trn.groupby("letter")[col].agg(lambda v: v.value_counts().idxmax()))
                    accs[ts].append((pred == te[col]).mean())
            for ts, v in accs.items():
                floors.append(dict(task=task, rule=rule, test_set=ts, acc=float(np.mean(v))))
    pd.DataFrame(floors).to_csv(out / "probe_floors.csv", index=False)

    # ---- mlm
    mlm = pd.read_csv(res / "mlm.csv")
    mlm.insert(1, "arm", mlm["model"].str.split("_").str[0])
    mlm.to_csv(out / "mlm.csv", index=False)

    # ---- baselines (computed on the DNA each condition reads)
    corpus = Corpus.load(args.data)
    seqs = {k: input_genes(corpus, genes, k) for k in ["natural", "harmonised"]}
    feats = {k: baseline_features(v) for k, v in seqs.items()}
    base_rows, base_m = [], {}
    for inp in feats:
        for g in GROUPS:
            for fs in FAMSETS:
                for met in METRICS:
                    for name, x in feats[inp].items():
                        bm = geo.matrix(x, GROUPS[g], fs, baseline_metric(name, met))
                        base_m[inp, g, fs, met, name] = bm
                        row = dict(input=inp, group=g, famset=fs, metric=met, baseline=name,
                                   rho=mantel_rho(bm, divs[g, False]), rho_eps=mantel_rho(bm, divs[g, True]))
                        if fs == MAIN_FAMSET and met == MAIN_METRIC:
                            row["p"] = mantel(bm, divs[g, False], n_perm=args.n_perm)["p"]
                        base_rows.append(row)
    base = pd.DataFrame(base_rows)
    base.to_csv(out / "baselines.csv", index=False)

    # ---- per condition and layer
    own_arm = {"natural": "natural", "harmonised": "harmonised"}
    geo_rows, held_rows, lin_rows, mats = [], [], [], {}
    vec_cache = {}

    def vectors(tag):
        if tag not in vec_cache:
            vec_cache.clear()
            vec_cache[tag] = np.load(res / "means" / f"{tag}.npz")["mean"].astype(np.float32)
        return vec_cache[tag]

    for c in cond.itertuples():
        if c.input == "harmonised2":
            continue
        v_all = vectors(c.tag)
        rand_tag = f"{own_arm[c.input]}_s{c.seed}__ckpt_step0__{c.input}"
        for layer in range(v_all.shape[1]):
            v = v_all[:, layer]
            for g in GROUPS:
                for fs in FAMSETS:
                    for met in METRICS:
                        mm = geo.matrix(v, GROUPS[g], fs, met)
                        mats[c.tag, layer, g, fs, met] = mm
                        row = dict(model=c.model, arm=c.arm, seed=c.seed, ckpt=c.ckpt, input=c.input, layer=layer,
                                   group=g, famset=fs, metric=met, rho=mantel_rho(mm, divs[g, False]),
                                   rho_eps=mantel_rho(mm, divs[g, True]))
                        cands = {n: base_m[c.input, g, fs, met, n] for n in feats[c.input]}
                        if (rand_tag, layer, g, fs, met) in mats:
                            cands["random_model"] = mats[rand_tag, layer, g, fs, met]
                        brho = {n: mantel_rho(b, divs[g, False]) for n, b in cands.items()}
                        best = max(brho, key=brho.get)
                        row.update(best_baseline=best, best_baseline_rho=brho[best])
                        if fs == MAIN_FAMSET and met == MAIN_METRIC:
                            row["p"] = mantel(mm, divs[g, False], n_perm=args.n_perm)["p"]
                            pm = partial_mantel(mm, divs[g, False], cands[best], n_perm=args.n_perm)
                            row.update(partial_rho=pm["rho"], partial_p=pm["p"],
                                       beyond_baselines=bool(row["rho"] > brho[best] and pm["p"] < 0.05))
                        geo_rows.append(row)
            for fs in FAMSETS:
                hp = heldout_placement(mats[c.tag, layer, "all15", fs, MAIN_METRIC], GROUPS["all15"],
                                       base_m[c.input, "all15", fs, MAIN_METRIC, "gc3"])
                held_rows.append(dict(model=c.model, arm=c.arm, seed=c.seed, ckpt=c.ckpt, input=c.input,
                                      layer=layer, famset=fs, **hp))
            lin_rows.append(dict(model=c.model, arm=c.arm, seed=c.seed, ckpt=c.ckpt, input=c.input, layer=layer,
                                 **lineage_probe(v, genes)))
        print(f"{c.tag} done", flush=True)
    geom = pd.DataFrame(geo_rows)
    geom.to_csv(out / "geometry.csv", index=False)
    held = pd.DataFrame(held_rows)
    held.to_csv(out / "heldout.csv", index=False)
    lin = pd.DataFrame(lin_rows)
    lin.to_csv(out / "lineage.csv", index=False)

    # ---- seeds agreement and the two harmonised draws
    seed_rows = []
    for (arm, ckpt, inp), sub in cond[cond.input != "harmonised2"].groupby(["arm", "ckpt", "input"]):
        tags = sorted(sub.tag)
        for layer in range(9):
            for g in GROUPS:
                key = lambda t: (t, layer, g, MAIN_FAMSET, MAIN_METRIC)      # noqa: E731
                if not all(key(t) in mats for t in tags):
                    continue
                pairs = [(a, b) for n, a in enumerate(tags) for b in tags[n + 1:]]
                rhos = [mantel_rho(mats[key(a)], mats[key(b)]) for a, b in pairs]
                if rhos:
                    seed_rows.append(dict(arm=arm, ckpt=ckpt, input=inp, layer=layer, group=g,
                                          mean_rho_between_seeds=float(np.mean(rhos)), min_rho=float(min(rhos))))
    pd.DataFrame(seed_rows).to_csv(out / "seeds.csv", index=False)
    draw_rows = []
    for c in cond[cond.input == "harmonised2"].itertuples():
        v2 = np.load(c.path)["mean"].astype(np.float32)
        t1 = f"{c.model}__best__harmonised"
        for layer in range(v2.shape[1]):
            m2 = geo.matrix(v2[:, layer], GROUPS["all15"], MAIN_FAMSET, MAIN_METRIC)
            draw_rows.append(dict(model=c.model, layer=layer,
                                  rho_draw1_vs_draw2=mantel_rho(mats[t1, layer, "all15", MAIN_FAMSET, MAIN_METRIC], m2)))
    pd.DataFrame(draw_rows).to_csv(out / "draws.csv", index=False)

    # ---- summary at the best checkpoint
    best = geom[(geom.ckpt == "best") & (geom.famset == MAIN_FAMSET) & (geom.metric == MAIN_METRIC)]
    say("\nMantel rho vs divergence at the best checkpoint (main settings), mean over seeds [min, max];")
    say("best baseline rho; partial rho (controlling for that baseline); seeds with rho > baseline and partial p < 0.05")
    for (arm, inp), sub in best.groupby(["arm", "input"]):
        say(f"\n{arm} model, {inp} DNA")
        for g in GROUPS:
            s = sub[sub.group == g].groupby("layer").agg(rho=("rho", "mean"), lo=("rho", "min"), hi=("rho", "max"),
                                                         base=("best_baseline_rho", "mean"),
                                                         partial=("partial_rho", "mean"),
                                                         beyond=("beyond_baselines", "sum"))
            say(f"  {g}:")
            for layer, r in s.iterrows():
                say(f"    layer {layer}: rho {r.rho:+.3f} [{r.lo:+.3f}, {r.hi:+.3f}]  baseline {r.base:+.3f}  "
                    f"partial {r.partial:+.3f}  beyond {int(r.beyond)}/3")
    say("\nBest model-free baselines (main settings), rho vs divergence:")
    mb = base[(base.famset == MAIN_FAMSET) & (base.metric == MAIN_METRIC)]
    for (inp, g), s in mb.groupby(["input", "group"]):
        top = s.sort_values("rho", ascending=False).head(3)
        say(f"  {inp:10s} {g:8s} " + ", ".join(f"{r.baseline} {r.rho:+.3f}" for r in top.itertuples()))
    (out / "summary.txt").write_text("\n".join(lines) + "\n")
    say(f"\nwritten to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
