from __future__ import annotations
import json
import re
import os
from pathlib import Path
from typing import Dict, List, Any
from collections import defaultdict, OrderedDict

# Flair / HunFlair2
# pip install flair==0.13.1 torch
from flair.data import Sentence
from flair.nn import Classifier


ROOT       = Path(__file__).parent
SENTS_PATH = ROOT / "data/sentences/sentences.jsonl"
OUT_DIR    = ROOT / "data/annotations"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH   = OUT_DIR / "pubtator_mentions.jsonl"
NAMES_PATH = ROOT / "names.txt"

GREEK = {
    "α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon", "κ": "kappa",
    "λ": "lambda", "μ": "mu", "π": "pi", "ρ": "rho", "σ": "sigma", "τ": "tau", "φ": "phi",
    "ω": "omega", "θ": "theta", "η": "eta", "ν": "nu", "ξ": "xi", "ζ": "zeta", "χ": "chi",
}
def normalize_text(s: str) -> str:
    if not s:
        return ""
    for k, v in GREEK.items():
        s = s.replace(k, v).replace(k.upper(), v)
    s = re.sub(r"\s+", " ", s)
    return s.strip()


EXTRA_PATTERNS = [
    r"\binfertil\w*\b", r"\bsubfertil\w*\b", r"\bmale factor infertility\b",
    r"\binfertile (men|males)\b",
    r"\bazoosperm\w*\b",
    r"\boligozoosperm\w*\b", r"\boligosperm\w*\b",
    r"\basthenozoosperm\w*\b", r"\basthenosperm\w*\b",
    r"\bteratozoosperm\w*\b", r"\bteratosperm\w*\b",
    r"\bcryptozoosperm\w*\b",
    r"\bvaricocel\w*\b",
    r"\bnon[- ]?obstructive\s+azoosperm\w*\b",
    r"\bobstructive\s+azoosperm\w*\b",
    r"\bOAT\b|\boligoasthenoteratozoospermia\b",
    r"\bNOA\b", r"\bOA\b"
]

def read_terms(path: Path) -> List[str]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8").strip()
    return [t.strip() for t in text.split(",") if t.strip()]

def compile_term_regex(terms: List[str]) -> re.Pattern:

    safe = [re.escape(t) for t in terms]
    parts = list(OrderedDict.fromkeys(safe + EXTRA_PATTERNS))
    return re.compile(r"(?:%s)" % "|".join(parts), flags=re.IGNORECASE)

def load_sentences_by_pmid(sents_path: Path) -> Dict[str, List[Dict[str, Any]]]:
    by_id = defaultdict(list)
    with sents_path.open() as f:
        for line in f:
            r = json.loads(line)
            by_id[str(r["pmid"])].append({
                "sent_id": r["sent_id"],
                "sentence": normalize_text(r["sentence"]),
                "year": r.get("year", "")
            })
    return by_id

def sentence_contains(entity_text: str, sentence: str) -> bool:
    norm = lambda s: re.sub(r"\s+", " ", s).lower()
    return norm(entity_text) in norm(sentence)

def batch(iterable, n):
    buf = []
    for x in iterable:
        buf.append(x)
        if len(buf) >= n:
            yield buf
            buf = []
    if buf:
        yield buf

def main():
    if not SENTS_PATH.exists():
        raise FileNotFoundError()

    terms = read_terms(NAMES_PATH)
    term_re = compile_term_regex(terms)

    #HunFlair2

    model_id = os.getenv("HUNFLAIR_MODEL", "hunflair2")
    print(f"Загружаю модель: {model_id} …")
    tagger = Classifier.load(model_id)


    sents_index = load_sentences_by_pmid(SENTS_PATH)
    total_sents = sum(len(v) for v in sents_index.values())


    kept = 0
    sent_with_gene = 0
    sent_with_cond = 0


    BATCH_SIZE = int(os.getenv("HUNFLAIR_BATCH", "16"))

    with OUT_PATH.open("w", encoding="utf-8") as fout:
        for pmid, sents in sents_index.items():

            sentences_objs: List[Sentence] = [Sentence(s["sentence"]) for s in sents]
            print(f"{sentences_objs=}")


            for i_batch, group in enumerate(batch(sentences_objs, BATCH_SIZE), start=1):
                tagger.predict(group)
                print("predicting...")


                for sent_obj, rec in zip(group, sents[(i_batch-1)*BATCH_SIZE : (i_batch)*BATCH_SIZE]):
                    text = rec["sentence"]

                    ents = sent_obj.to_dict().get("entities", [])


                    genes = []
                    diseases = []
                    for e in ents:
                        print(f"{e=}")
                        labels = e.get("labels", [])
                        values = {lbl.get("value") for lbl in labels if "value" in lbl}
                        span_text = normalize_text(e.get("text") or "")
                        if not span_text:
                            print("not span text")
                            continue
                        if "Gene" in values:
                            print(f"Gene in values! {span_text}")
                            genes.append({"type": "Gene", "text": span_text, "id": ""})
                        elif "Disease" in values:
                            print(f"Disease in values! {span_text}")
                            diseases.append({"type": "Disease", "text": span_text, "id": ""})

                    has_cond = bool(term_re.search(text)) or any(sentence_contains(d["text"], text) for d in diseases)

                    if genes:
                        sent_with_gene += 1
                    if has_cond:
                        sent_with_cond += 1

                    if genes and has_cond:

                        d_final = diseases[:]
                        if not d_final:
                            for m in term_re.finditer(text):
                                d_final.append({"type": "Disease", "text": text[m.start():m.end()], "id": ""})

                        kept += 1
                        fout.write(json.dumps({
                            "pmid": pmid,
                            "year": rec.get("year", ""),
                            "sent_id": rec["sent_id"],
                            "sentence": text,
                            "genes": [{"text": g["text"], "ids": []} for g in genes],
                            "diseases": [{"text": d["text"], "ids": []} for d in d_final],
                        }, ensure_ascii=False) + "\n")




if __name__ == "__main__":
    main()
