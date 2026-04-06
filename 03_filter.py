from __future__ import annotations
import json
import re
from pathlib import Path
from collections import Counter

COND_CANON = {

    "infertility": None,
    "infertile": None,
    "male infertility": "male infertility",


    "spermatogenesis": None,
    "sperm motility": None,


    "azf": None,
    "azfa": None, "azfb": None, "azfc": None,


    "non-obstructive azoospermia": "nonobstructive azoospermia",
    "non obstructive azoospermia": "nonobstructive azoospermia",
    "noa": "nonobstructive azoospermia",
    "oa":  "obstructive azoospermia",


    "oat": "oligoasthenoteratozoospermia",
    "oligo-astheno-teratozoospermia": "oligoasthenoteratozoospermia",


    "multiple morphological abnormalities of the sperm flagella": "mmaf",
    "mmaf": "mmaf",
    "globozoospermia": "globozoospermia",


    "sertoli-cell-only syndrome": "sertoli cell-only syndrome",
    "scos": "sertoli cell-only syndrome",


    "cbavd": "congenital bilateral absence of the vas deferens",


    "pcd": "primary ciliary dyskinesia",
    "ks":  "kallmann syndrome",
}



def _precanon_cleanup(x: str) -> str:
    x = x.replace("–","-").replace("—","-")
    x = x.replace("non-obstructive", "nonobstructive")
    x = " ".join(x.split())  # сжать повторные пробелы
    return x


ROOT = Path(__file__).parent
IN_PATH  = ROOT / "data/annotations/pubtator_mentions.jsonl"
OUT_PATH = ROOT / "data/annotations/pubtator_mentions.cleaned.jsonl"


GENE_BLACKLIST = {
    "azf", "azoospermia factor", "azoospermic factor", "azoospermia factors",
    "azfa", "azfb", "azfc",
    "gr", "gr/gr", "b1/b3", "b2/b3",
    "transcription factor", "tf",
    "x-linked", "x linked", "x-linked genes", "x linked genes",
    "ycm", "ycms",
}


AZF_PATTERNS = [

    re.compile(r"\bazf(?:[ -]?[abc](?:\+[abc])*)?\b", re.I),

    re.compile(r"\bazf\s*[,:]?\s*[abc](?:\s*[,/]\s*[abc])+\b", re.I),

    re.compile(r"\bazoospermia(?:\s*[- ]?|\s*)factor(?:\s*\(azf\))?(?:\s*[abc])?\b", re.I),

    re.compile(r"\bazoospermic\s+factor(?:\s*[abc])?\b", re.I),
]


HORMONE_MARKERS = {
    "fsh", "lh", "prl", "prolactin",
    "follicle stimulating hormone", "follicle-stimulating hormone",
    "luteinizing hormone", "luteinising hormone",
}


HORMONE_PATTERNS = [
    re.compile(r"\b(fsh|lh|prl)\b", re.I),
    re.compile(r"\bprolactin\b", re.I),
    re.compile(r"\bfollicle[- ]?stimulating hormone\b", re.I),
    re.compile(r"\bluteini[sz]ing hormone\b", re.I),
]


ABBR_MAP = {
    "oa": "obstructive azoospermia",
    "noa": "non-obstructive azoospermia",
    "inoa": "non-obstructive azoospermia",
    "oat": "oligoasthenoteratozoospermia",
    "mmaf": "multiple morphological abnormalities of the sperm flagella",
    "scos": "Sertoli-cell-only syndrome",
    "cbavd": "congenital bilateral absence of the vas deferens",
}


ADJ_TO_NOUN_PATTERNS = [
    (re.compile(r"\bazoospermic\b", re.I), "azoospermia"),
    (re.compile(r"\boligozoospermic\b", re.I), "oligozoospermia"),
    (re.compile(r"\basthenozoospermic\b", re.I), "asthenozoospermia"),
    (re.compile(r"\bteratozoospermic\b", re.I), "teratozoospermia"),
    (re.compile(r"\boligospermi[ac]\b", re.I), "oligozoospermia"),
    (re.compile(r"\basthenospermi[ac]\b", re.I), "asthenozoospermia"),
    (re.compile(r"\bteratospermi[ac]\b", re.I), "teratozoospermia"),
]


CORE_CONDITIONS = {
    "male infertility", "azoospermia", "non-obstructive azoospermia", "obstructive azoospermia",
    "oligozoospermia", "asthenozoospermia", "teratozoospermia",
    "oligoasthenoteratozoospermia", "varicocele",
    "multiple morphological abnormalities of the sperm flagella",
    "Sertoli-cell-only syndrome", "congenital bilateral absence of the vas deferens",
    "spermatogenic failure", "impaired spermatogenesis",
}


DISEASE_BLACKLIST = {
    "cancers", "cancer", "testicular diseases", "karyotype abnormalities",
    "neuropsychiatry disorders", "genetic defects", "y cms", "ycms", "y-chromosome microdeletions",
}


REL_TRIGGERS = re.compile(
    r"\b(mutation|variant|microdeletion|deletion|duplication|polymorphism|association|associated|"
    r"down[- ]?regulated|up[- ]?regulated|overexpress(ed)?|loss[- ]of[- ]function|knockout|deficienc(y|ies)|"
    r"cause[sd]?|lead[s]? to|predict[^\w]|risk factor|linked to|correlat(e|ion)|affect[^\w])\b",
    re.I
)


GREEK = {"α":"alpha","β":"beta","γ":"gamma","δ":"delta","ε":"epsilon","κ":"kappa",
         "λ":"lambda","μ":"mu","π":"pi","ρ":"rho","σ":"sigma","τ":"tau","φ":"phi",
         "ω":"omega","θ":"theta","η":"eta","ν":"nu","ξ":"xi","ζ":"zeta","χ":"chi"}

def norm_text(s: str) -> str:
    if not s:
        return ""
    for k,v in GREEK.items():
        s = s.replace(k, v).replace(k.upper(), v)
    s = re.sub(r"\s+", " ", s).strip()
    return s

def _looks_like_azf_region(t: str) -> bool:

    if t in GENE_BLACKLIST:
        return True
    return any(p.search(t) for p in AZF_PATTERNS)

def _looks_like_hormone_marker(t: str) -> bool:

    if t in HORMONE_MARKERS:
        return True
    return any(p.search(t) for p in HORMONE_PATTERNS)

def normalize_gene(txt: str) -> str | None:
    t = norm_text(txt)
    tl = t.lower()


    if len(tl) < 3 and tl not in {"ar"}:
        return None
    if tl in GENE_BLACKLIST:
        return None


    if _looks_like_azf_region(tl):
        return None
    if _looks_like_hormone_marker(tl):
        return None


    return t


def _precanon_cleanup(x: str) -> str:
    x = x.strip()
    x = x.replace("–","-").replace("—","-")
    x = x.lower()
    x = x.replace("-", " ")
    x = " ".join(x.split())

    x = x.replace("non obstructive", "nonobstructive")
    x = x.replace("oligo astheno teratozoospermia", "oligoasthenoteratozoospermia")
    return x

def normalize_condition(txt: str) -> str | None:
    if not txt:
        return None
    s0 = norm_text(txt)
    s  = _precanon_cleanup(s0)


    if re.search(r"\bnoa\b", s): s = "nonobstructive azoospermia"
    if re.search(r"\boa\b",  s): s = "obstructive azoospermia"
    if re.search(r"\boat\b", s): s = "oligoasthenoteratozoospermia"
    if re.search(r"\bpcd\b", s): s = "primary ciliary dyskinesia"
    if re.search(r"\bks\b",  s): s = "kallmann syndrome"


    if 'ADJ_TO_NOUN_PATTERNS' in globals():
        for pat, repl in ADJ_TO_NOUN_PATTERNS:
            if pat.search(s0):
                s = _precanon_cleanup(repl)
                break


    if re.search(r"\b(impaired|reduced|low|decreased)\s+sperm\s+motility\b", s):
        s = "asthenozoospermia"


    if 'DISEASE_BLACKLIST' in globals() and s in DISEASE_BLACKLIST:
        return None


    if len(s) > 60:
        return None


    if s in COND_CANON:
        return COND_CANON[s]


    if any(k in s for k in [
        "infertil", "azoosperm", "oligozoosperm", "asthenozoosperm", "teratozoosperm",
        "oligoasthenoteratozoospermia", "varicocele",
        "spermatogenic failure", "impaired spermatogenesis",
        "mmaf", "scos", "cbavd",
        "primary ciliary dyskinesia", "kallmann syndrome"
    ]):
        s = s.replace("impaired spermatogenesis", "spermatogenic failure")
        if s in COND_CANON:
            return COND_CANON[s]
        return s

    return s



def dedup_by_lower(seq: list[str]) -> list[str]:
    seen = set()
    out = []
    for x in seq:
        k = x.lower()
        if k in seen:
            continue
        seen.add(k)
        out.append(x)
    return out

def min_char_distance(sentence: str, a: str, b: str) -> int | None:

    s = sentence
    try:
        positions_a = [m.start() for m in re.finditer(re.escape(a), s, flags=re.I)]
        positions_b = [m.start() for m in re.finditer(re.escape(b), s, flags=re.I)]
        if not positions_a or not positions_b:
            return None
        return min(abs(pa - pb) for pa in positions_a for pb in positions_b)
    except re.error:
        return None

def main():
    if not IN_PATH.exists():
        raise FileNotFoundError()

    n_in = 0
    n_out = 0
    dropped_far = 0
    gene_before = Counter()
    gene_after  = Counter()
    cond_before = Counter()
    cond_after  = Counter()

    with IN_PATH.open("r", encoding="utf-8") as fin, OUT_PATH.open("w", encoding="utf-8", newline="") as fout:

        for line in fin:
            n_in += 1
            r = json.loads(line)

            sent = r.get("sentence","")
            genes_raw = [g.get("text","") for g in r.get("genes",[])]
            conds_raw = [d.get("text","") for d in r.get("diseases",[])]

            for g in genes_raw:  gene_before[g] += 1
            for d in conds_raw:  cond_before[d] += 1


            genes = [normalize_gene(g) for g in genes_raw]
            genes = [g for g in genes if g]
            genes = dedup_by_lower(genes)

            conds = [normalize_condition(d) for d in conds_raw]
            conds = [d for d in conds if d]
            conds = dedup_by_lower(conds)

            for g in genes: gene_after[g] += 1
            for d in conds: cond_after[d] += 1

            if not genes or not conds:
                continue


            keep_any = False
            has_trigger = bool(REL_TRIGGERS.search(sent))
            for g in genes:
                for d in conds:
                    dist = min_char_distance(sent, g, d)
                    if dist is None:

                        keep_any = True
                        continue
                    if dist <= 250 or has_trigger:
                        keep_any = True
                        break
                if keep_any:
                    break
            if not keep_any:
                dropped_far += 1
                continue


            n_out += 1
            fout.write(json.dumps({
                "pmid": r.get("pmid"),
                "year": r.get("year"),
                "sent_id": r.get("sent_id"),
                "sentence": sent,
                "genes": [{"text": g, "ids": []} for g in genes],
                "diseases": [{"text": d, "ids": []} for d in conds],
            }, ensure_ascii=False) + "\n")




    def top(counter: Counter, k=15):
        return ", ".join([f"{t}×{c}" for t,c in counter.most_common(k)])



if __name__ == "__main__":
    main()
