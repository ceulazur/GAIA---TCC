"""External baselines for tissue text -> Uberon, on the same strings that GAIA maps.

    exact    label or exact synonym, after lower-casing and removing punctuation
    tfidf    nearest label/synonym by character 1-3-gram TF-IDF (the default method of text2term, rebuilt here)
    sapbert  nearest label/synonym by SapBERT embedding ([CLS] vector, cosine)

None of them can abstain except ``exact``. All of Uberon's labels and exact synonyms are candidates.

    python tissue_baselines.py UBERON.obo SAPBERT_DIR RUNS_DIR OUT.tsv

RUNS_DIR: the stored runs, whose inputs include the spelling damage of the stress tests.
"""

import csv
import json
import struct
import sys
import unicodedata

from pathlib import Path

import numpy as np
import torch
from sklearn.feature_extraction.text import TfidfVectorizer

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))

from gaia.ontology import load_obo   # noqa: E402
from gaia.textutil import norm_key   # noqa: E402

DATA = ROOT / "experiments/reeval_2026-12"


class SapBert:
    """Minimal BERT encoder that reads the published weights, so that no extra package is needed."""

    def __init__(self, folder):
        folder = Path(folder)
        self.vocab = {t: i for i, t in enumerate((folder / "vocab.txt").read_text(encoding="utf-8").split("\n"))}
        with open(folder / "model.safetensors", "rb") as fh:
            head = json.loads(fh.read(struct.unpack("<Q", fh.read(8))[0]))
            blob = fh.read()
        head.pop("__metadata__", None)
        kind = {"F32": np.float32, "I64": np.int64}
        self.w = {k.removeprefix("bert."): torch.from_numpy(np.frombuffer(
            blob[v["data_offsets"][0]:v["data_offsets"][1]], kind[v["dtype"]]).reshape(v["shape"]).copy())
            for k, v in head.items()}

    def tokens(self, text):
        text = "".join(c for c in unicodedata.normalize("NFD", text.lower()) if unicodedata.category(c) != "Mn")
        words = "".join(c if c.isalnum() else f" {c} " for c in text).split()
        out = [self.vocab["[CLS]"]]
        for w in words:
            i, pieces = 0, []
            while i < len(w):
                j = next((j for j in range(len(w), i, -1) if ("##" if i else "") + w[i:j] in self.vocab), None)
                if j is None:
                    pieces = [self.vocab["[UNK]"]]
                    break
                pieces.append(self.vocab[("##" if i else "") + w[i:j]])
                i = j
            out += pieces
        return out[:63] + [self.vocab["[SEP]"]]

    @torch.no_grad()
    def encode(self, texts, batch=256):
        ids = [self.tokens(t) for t in texts]
        order = sorted(range(len(ids)), key=lambda i: len(ids[i]))
        out = torch.zeros(len(ids), 768)
        for b in range(0, len(order), batch):
            part = order[b:b + batch]
            n = max(len(ids[i]) for i in part)
            x = torch.tensor([ids[i] + [0] * (n - len(ids[i])) for i in part])
            out[part] = self._forward(x, x != 0)
        return torch.nn.functional.normalize(out, dim=1).numpy()

    def _linear(self, x, name):
        return x @ self.w[f"{name}.weight"].T + self.w[f"{name}.bias"]

    def _norm(self, x, name):
        return torch.nn.functional.layer_norm(x, (768,), self.w[f"{name}.weight"], self.w[f"{name}.bias"], 1e-12)

    def _forward(self, x, mask):
        e = "embeddings"
        h = (self.w[f"{e}.word_embeddings.weight"][x] + self.w[f"{e}.position_embeddings.weight"][: x.shape[1]]
             + self.w[f"{e}.token_type_embeddings.weight"][0])
        h = self._norm(h, f"{e}.LayerNorm")
        n, m = x.shape
        for k in range(12):
            p = f"encoder.layer.{k}"
            q, key, v = (self._linear(h, f"{p}.attention.self.{s}").view(n, m, 12, 64).transpose(1, 2)
                         for s in ("query", "key", "value"))
            a = torch.nn.functional.scaled_dot_product_attention(q, key, v, attn_mask=mask[:, None, None, :])
            h = self._norm(h + self._linear(a.transpose(1, 2).reshape(n, m, 768), f"{p}.attention.output.dense"),
                           f"{p}.attention.output.LayerNorm")
            f = torch.nn.functional.gelu(self._linear(h, f"{p}.intermediate.dense"))
            h = self._norm(h + self._linear(f, f"{p}.output.dense"), f"{p}.output.LayerNorm")
        return h[:, 0]


def tissue_strings(runs):
    texts = set()
    clean = [DATA / n for n in ("data_nat/natural_input.tsv", "data_e2/gold_e2.tsv", "data_e1/gold_reconstructed_n50.tsv")]
    for path in clean + sorted(Path(runs).glob("*/*/input.tsv")):
        with open(path, newline="", encoding="utf-8") as fh:
            texts |= {r["Source_Tissue"].strip() for r in csv.DictReader(fh, delimiter="\t")}
    return sorted(texts - {""})


def main(obo, model, runs, out):
    torch.set_num_threads(32)
    onto = load_obo(obo)
    names, owner = [], []
    for key, ids in sorted(onto.index.items()):
        for i in sorted(ids):
            names.append(key)
            owner.append(i)
    texts = tissue_strings(runs)
    keys = [norm_key(t) for t in texts]
    exact = [(onto.exact_matches(t) or [""]) for t in texts]
    tf = TfidfVectorizer(analyzer="char_wb", ngram_range=(1, 3))
    m = tf.fit_transform(names)
    s1 = (tf.transform(keys) @ m.T).toarray()
    bert = SapBert(model)
    assert bert.w["embeddings.word_embeddings.weight"].shape == (30522, 768)
    s2 = bert.encode(keys) @ bert.encode(names).T
    with open(out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["text", "exact", "exact_label", "tfidf", "tfidf_label", "tfidf_score",
                    "sapbert", "sapbert_label", "sapbert_score"])
        for i, t in enumerate(texts):
            a = exact[i][0] if len(exact[i]) == 1 else ""
            j, k = int(s1[i].argmax()), int(s2[i].argmax())
            w.writerow([t, a, onto.label(a), owner[j], onto.label(owner[j]), f"{s1[i, j]:.3f}",
                        owner[k], onto.label(owner[k]), f"{s2[i, k]:.3f}"])
    print(len(texts), "strings,", len(names), "candidate names")


if __name__ == "__main__":
    main(*sys.argv[1:5])
