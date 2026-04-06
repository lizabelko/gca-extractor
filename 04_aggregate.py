import re
import csv
import json
import math
from typing import Optional, Iterable, Tuple, List
from pathlib import Path
from collections import defaultdict


DERIVED   = Path("data/derived")


PUBTATOR_PATH = Path("data/annotations/pubtator_mentions.cleaned.jsonl")


REGEX_PATH    = DERIVED / "evidence_regex.jsonl"


OUT_PAIRS = DERIVED / "gene_condition_pairs.csv"
OUT_GENES = DERIVED / "genes.tsv"
OUT_CONDS = DERIVED / "conditions.tsv"
OUT_EVID  = DERIVED / "evidence.jsonl"


EVID_PER_PAIR = 3
SNIPPET_MARGIN = 120


APPLY_TARGET_FILTER = True

TRIGGERS = [
    "mutation", "variant", "polymorphism", "substitution", "missense", "nonsense",
    "frameshift", "deletion", "duplication", "microdeletion", "truncating",
    "pathogenic", "deleterious", "associated", "association", "linked",
    "affect", "affects", "impair", "impairs", "disrupt", "disrupts",
    "cause", "causes", "result in", "required", "essential", "defect", "defects",
]


TARGET_CONDS = {
    "nonobstructive azoospermia",
    "obstructive azoospermia",
    "azoospermia",
    "oligozoospermia",
    "asthenozoospermia",
    "teratozoospermia",
    "oligoasthenoteratozoospermia",
    "mmaf",
    "globozoospermia",
    "congenital bilateral absence of the vas deferens",
    "sertoli cell-only syndrome",
    "spermatogenic failure",
}


CANON_COND_MAP = {
    "non obstructive azoospermia": "nonobstructive azoospermia",
    "noa": "nonobstructive azoospermia",
    "oat": "oligoasthenoteratozoospermia",
    "o-a-t": "oligoasthenoteratozoospermia",
    "multiple morphological abnormalities of the sperm flagella": "mmaf",
    "sertoli-cell-only syndrome": "sertoli cell-only syndrome",
    "impaired spermatogenesis": "spermatogenic failure",
}
def canon_cond(s: str) -> str:
    s2 = (s or "").strip().lower()
    return CANON_COND_MAP.get(s2, s2)



LETTER_ONLY_KEEP = {"DAZ", "CLU", "SRY", "RBMY", "TSPY"}
EXCLUDE_MIRNAS = True

GENE_BLACKWORDS = {"PIRNA", "PIRNAS", "MIRNAS", "COVID19", "SARS2", "SARSCoV2", "HISTONEH4", "OPENISO1"}
ALLOW_HYPHEN_SYMBOLS = {"ERVW-1", "ERVFRD-1"}


def _to_text_list(values: Iterable) -> List[str]:

    out = []
    if not values:
        return out
    for v in values:
        if isinstance(v, str):
            s = v
        elif isinstance(v, dict):
            s = None
            for k in ("text", "mention", "name", "label", "surface", "value"):
                if k in v and isinstance(v[k], str):
                    s = v[k]
                    break
            if s is None:
                s = str(v)
        else:
            s = str(v)
        s = s.strip()
        if s:
            out.append(s)
    return out

def norm_cond(c) -> str:
    if not isinstance(c, str):
        c = str(c) if c is not None else ""
    return re.sub(r"\s+", " ", c.strip().lower())

def has_trigger(text: str) -> bool:
    tl = (text or "").lower()
    return any(t in tl for t in TRIGGERS)

def make_snippet(text: str, focus_terms):

    text = (text or "").strip()
    if not text:
        return ""
    tl = text.lower()
    pos = -1
    hit = ""
    for term in focus_terms:
        if not term:
            continue
        i = tl.find(term.lower())
        if i != -1:
            pos = i
            hit = term
            break
    if pos == -1:
        return (text[:SNIPPET_MARGIN*2] + "…") if len(text) > SNIPPET_MARGIN*2 else text
    start = max(0, pos - SNIPPET_MARGIN)
    end   = min(len(text), pos + len(hit) + SNIPPET_MARGIN)
    return ("…" if start>0 else "") + text[start:end] + ("…" if end < len(text) else "")

def safe_int(x, default=0):
    try:
        return int(x)
    except Exception:
        return default


def _phrase_to_symbol(s: str) -> Optional[str]:
    t = s.lower().strip()
    t = re.sub(r"^\s*tat[-\s]+", "", t)


    m = re.search(r"(?:hsa|mmu|rno)?[-\s_]*mi[cr]?na?[-\s_]*([0-9]+[a-z]?(?:-\d+)?[a-z]?(?:[-\s_][35]p)?)", t)
    if not m:
        m = re.search(r"^hsa[-\s_]*mir[-\s_]*([0-9]+[a-z]?(?:-\d+)?[a-z]?)p?$", t)
    if m:
        core = m.group(1).upper().replace(" ", "").replace("_", "")
        core = core.replace("-3P", "").replace("-5P", "")
        return None if EXCLUDE_MIRNAS else f"MIR{core}"


    m = re.search(r"^[\'‘’`]\s*BOX(\d+)$", s.strip(), flags=re.IGNORECASE)
    if m:
        return f"SOX{m.group(1)}"


    if re.search(r"\bsry\s*(?:β|b|beta)\b", t):
        return "SRY"


    if re.search(r"\bclusterin\b", t):
        return "CLU"


    if re.search(r"\bcyclin\s*b\s*1\b", t) or re.fullmatch(r"cyclinb1", t):
        return "CCNB1"
    if re.search(r"\bcyclin\s*b\s*2\b", t) or re.fullmatch(r"cyclinb2", t):
        return "CCNB2"


    if re.search(r"\bcaspase\s*-?\s*3\b", t) or re.fullmatch(r"caspase3", t):
        return "CASP3"


    if "perk" in t and "eif2" in t:
        return "EIF2AK3"


    if re.search(r"\bsyncytin\s*1\b", t) or re.fullmatch(r"syncytin1", t):
        return "ERVW-1"
    if re.search(r"\bsyncytin\s*2\b", t) or re.fullmatch(r"syncytin2", t):
        return "ERVFRD-1"


    m = re.search(r"\bx[-\s]*linked\s+testis\s+expressed\s+(\d+)\b", t)
    if m:
        return f"TEX{m.group(1)}"


    if re.search(r"\bsteroid\s*5\s*alpha\s*reductase\s*type\s*2\b", t):
        return "SRD5A2"


    m = re.search(r"\baurora\s+kinase\s*([abc])\b", t)
    if m:
        return f"AURK{m.group(1).upper()}"


    m = re.search(r"\bfibroblast\s+growth\s+factor\s*(\d+)\b", t)
    if m:
        return f"FGF{m.group(1)}"


    m = re.search(r"\bperoxiredoxin\s*(\d+)\b", t)
    if m:
        return f"PRDX{m.group(1)}"


    if re.search(r"\bestrogen\s+receptor\s+alpha\b", t):
        return "ESR1"
    if re.search(r"\bestrogen\s+receptor\s+beta\b", t):
        return "ESR2"


    m = re.search(r"\bprotamine\s*(1|2)\b", t)
    if m:
        return f"PRM{m.group(1)}"


    if "interferon" in t:
        return None
    return None

def link_gene(surface) -> Optional[str]:
    if surface is None:
        return None
    s = surface if isinstance(surface, str) else str(surface)
    s = s.strip()
    if not s:
        return None


    s_clean = s.replace("’","'").replace("‘","'").replace("“","\"").replace("”","\"")
    s_clean = s_clean.replace("‐","-").replace("–","-").replace("—","-").replace("·","-")
    s_clean = re.sub(r"^[\"'`]+", "", s_clean)
    sym = re.sub(r"[\s\.\-_/]+", "", s_clean)
    sym = re.sub(r"[^A-Za-z0-9]", "", sym).upper()


    for suf in ("MUTATED","MUTATION","VARIANT","VARIANTS",
                "DEFICIENT","DEFICIENCY",
                "KNOCKOUT","KO","NULL",
                "OVEREXPRESSION","OVEREXPRESSED","SILENCING",
                "RELATED","LINKED","FAMILY","GENE","PROTEIN","PATHWAY"):
        if sym.endswith(suf):
            sym = sym[: -len(suf)]
            break


    m = re.match(r"SEPTIN(\d+)$", sym)
    if m: sym = f"SEPT{m.group(1)}"
    m = re.match(r"([A-Z]+)LIKE(\d+)$", sym)
    if m: sym = f"{m.group(1)}{m.group(2)}"
    if sym.endswith("LIKE"): sym = sym[:-4]


    ALIAS_BY_SYM = {
        "CYCLINB1": "CCNB1",
        "CYCLINB2": "CCNB2",
        "CASPASE3": "CASP3",
        "PERKEIF2": "EIF2AK3",
        "SYNCYTIN1": "ERVW-1",
        "SYNCYTIN2": "ERVFRD-1",
    }
    if sym in ALIAS_BY_SYM:
        return ALIAS_BY_SYM[sym]


    mapped = _phrase_to_symbol(s)
    if mapped is not None:
        if mapped in ALLOW_HYPHEN_SYMBOLS:
            return mapped
        return mapped


    if sym.isalpha() and len(sym) > 4 and sym not in LETTER_ONLY_KEEP:
        return None
    if sym.startswith("CFAP") and not re.match(r"CFAP\d+$", sym):
        return None

    LONG_OK = {"HORMAD1","HORMAD2","CFAP43","CFAP44","CFAP69","CFAP251",
               "SEPTIN12","SEPT14","RAD21L1","CLU","SRY","IZUMO1","IZUMO2","IZUMO3","IZUMO4",
               "SERINC1","SERINC2","SERINC3","SERINC4","SERINC5"}
    if len(sym) < 2 or len(sym) > 12:
        return None
    if not re.match(r"^[A-Z]{2,8}\d{0,3}$", sym) and sym not in LONG_OK:
        return None

    return sym


def _sent_key(pmid: str, sentence: str) -> str:
    s = (sentence or "").strip().lower()
    s = re.sub(r"\s+", " ", s)
    return f"{pmid}||{s}"

def _load_regex_index(regex_path: Path):

    idx = defaultdict(set)
    if not regex_path.exists():
        return idx
    with regex_path.open("r", encoding="utf-8") as f:
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            try:
                rec = json.loads(ln)
            except Exception:
                continue
            pmid = str(rec.get("pmid") or "").strip()
            sent = rec.get("sentence") or ""
            gene = (rec.get("gene") or "").strip().upper()
            if pmid and sent and gene:
                idx[_sent_key(pmid, sent)].add(gene)
   
    return idx


def _collect_conditions(row: dict) -> Tuple[List[str], Optional[str]]:

    candidates = (
        "target_conditions",
        "conditions_norm",
        "conditions",
        "diseases",
        "phenotypes",
        "traits",
        "cond",
    )
    out = []
    used_key = None

    def _push_list(lst):
        for x in lst:
            if isinstance(x, str) and x.strip():
                out.append(x.strip())
            elif isinstance(x, dict):
                for k in ("text", "name", "label"):
                    v = x.get(k)
                    if isinstance(v, str) and v.strip():
                        out.append(v.strip())
                        break

    for k in candidates:
        if k not in row:
            continue
        v = row.get(k)
        used_key = k
        if isinstance(v, list):
            _push_list(v)
            break
        if isinstance(v, str):
            parts = re.split(r"[;,|\t]+", v)
            _push_list([p for p in parts if p])
            break
        if isinstance(v, dict):
            _push_list([v])
            break

    if not out:

        ments = row.get("mentions")
        if isinstance(ments, list):
            tmp = []
            for m in ments:
                if isinstance(m, dict) and (m.get("type") or "").lower() in {"disease", "condition", "phenotype"}:
                    t = (m.get("text") or "").strip()
                    if t:
                        tmp.append(t)
            if tmp:
                out = tmp
                used_key = "mentions[*].type in {disease,condition,phenotype}"

    return out, used_key


def main():
    if not PUBTATOR_PATH.exists():
        raise FileNotFoundError()
    DERIVED.mkdir(parents=True, exist_ok=True)


    pair_stats = {}
    gene_stats = defaultdict(lambda: {"n_sent": 0, "pmids": set()})
    cond_stats = defaultdict(lambda: {"n_sent": 0, "genes": set()})
    pair_evidence = defaultdict(list)


    cond_key_counter = defaultdict(int)

    total_rows = used_rows = skip_missing = skip_notarget = broken_lines = 0


    regex_idx = _load_regex_index(REGEX_PATH)

    with PUBTATOR_PATH.open("r", encoding="utf-8") as fin:
        for raw in fin:
            raw = raw.strip()
            if not raw:
                continue
            total_rows += 1
            try:
                row = json.loads(raw)
            except Exception:
                broken_lines += 1
                continue

            pmid = row.get("pmid")
            sentence = (row.get("sentence") or "").strip()
            year = safe_int(row.get("year") or 0, 0)
            if not pmid or not sentence:
                skip_missing += 1
                continue


            raw_conds, used_cond_key = _collect_conditions(row)
            cset = {canon_cond(norm_cond(c)) for c in raw_conds if c}
            cset = {c for c in cset if c}
            if APPLY_TARGET_FILTER:
                cset = {c for c in cset if c in TARGET_CONDS}


            if APPLY_TARGET_FILTER:
                cset = {c for c in cset if c in TARGET_CONDS}

            if not cset:
                skip_notarget += 1
                continue

            if used_cond_key:
                cond_key_counter[used_cond_key] += 1


            raw_genes_base = set()
            base_candidates = ("genes", "gene_symbols", "gene_mentions")
            for k in base_candidates:
                v = row.get(k)
                if isinstance(v, list):
                    raw_genes_base.update(_to_text_list(v))
                elif isinstance(v, str):
                    parts = re.split(r"[;,|\t]+", v)
                    raw_genes_base.update([p.strip() for p in parts if p and p.strip()])


            ments = row.get("mentions")
            if isinstance(ments, list):
                for m in ments:
                    if isinstance(m, dict) and (m.get("type") or "").lower() == "gene":
                        t = (m.get("text") or "").strip()
                        if t:
                            raw_genes_base.add(t)


            genes_regex = regex_idx.get(_sent_key(str(pmid), sentence), set())


            raw_genes = set()
            for g in raw_genes_base:
                if isinstance(g, str) and g.strip():
                    raw_genes.add(g.strip())
            for g in genes_regex:
                if isinstance(g, str) and g.strip():
                    raw_genes.add(g.strip())


            gset = set()
            for g in raw_genes:
                lg = link_gene(g)
                if lg:
                    gset.add(lg)

            if not gset:
                skip_notarget += 1
                continue

            used_rows += 1
            trig = has_trigger(sentence)


            for g in gset:
                gene_stats[g]["n_sent"] += 1
                gene_stats[g]["pmids"].add(pmid)
            for c in cset:
                cond_stats[c]["n_sent"] += 1


            for g in gset:
                for c in cset:
                    key = (g, c)
                    d = pair_stats.setdefault(key, {
                        "pmids": set(), "n_sent": 0, "n_trig": 0,
                        "first_year": 9999, "last_year": 0
                    })
                    d["pmids"].add(pmid)
                    d["n_sent"] += 1
                    d["n_trig"] += int(trig)
                    if year:
                        d["first_year"] = min(d["first_year"], year)
                        d["last_year"]  = max(d["last_year"], year)

                    pair_evidence[key].append({
                        "pmid": pmid, "year": year,
                        "sentence": sentence,
                        "snippet": make_snippet(sentence, [g, c]),
                        "has_trigger": trig
                    })
                    cond_stats[c]["genes"].add(g)


    with OUT_PAIRS.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene","condition","n_sentences","n_pmids",
                    "first_year","last_year","trigger_ratio","score"])
        def sort_key(item):
            (g,c), d = item
            return (len(d["pmids"]), d["n_sent"])
        for (g,c), d in sorted(pair_stats.items(), key=sort_key, reverse=True):
            n_sent = d["n_sent"]; n_pmids = len(d["pmids"])
            trig_ratio = d["n_trig"]/max(1,n_sent)
            recent_bonus = 0.5 if d["last_year"] and d["last_year"] >= 2022 else 0.0
            score = math.log1p(n_sent) + 0.7*math.log1p(n_pmids) + 0.8*trig_ratio + recent_bonus
            w.writerow([g,c,n_sent,n_pmids,d["first_year"],d["last_year"],
                        f"{trig_ratio:.2f}", f"{score:.3f}"])

    with OUT_GENES.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["gene_symbol","n_sentences","n_pmids"])
        for g, d in sorted(gene_stats.items(),
                           key=lambda kv: (len(kv[1]["pmids"]), kv[1]["n_sent"]),
                           reverse=True):
            w.writerow([g, d["n_sent"], len(d["pmids"]) ])

    with OUT_CONDS.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["condition","n_genes","n_sentences"])
        for c, d in sorted(cond_stats.items(),
                           key=lambda kv: (len(kv[1]["genes"]), kv[1]["n_sent"]),
                           reverse=True):
            w.writerow([c, len(d["genes"]), d["n_sent"]])

    if EVID_PER_PAIR and EVID_PER_PAIR > 0:
        with OUT_EVID.open("w", encoding="utf-8") as f:
            for (g,c), evs in pair_evidence.items():
                evs_sorted = sorted(evs, key=lambda e: (e["has_trigger"], e["year"]), reverse=True)
                seen_pmids = set(); kept = []
                for e in evs_sorted:
                    if e["pmid"] in seen_pmids:
                        continue
                    kept.append({
                        "gene": g, "condition": c, "pmid": e["pmid"],
                        "year": e["year"], "snippet": e["snippet"],
                        "has_trigger": e["has_trigger"]
                    })
                    seen_pmids.add(e["pmid"])
                    if len(kept) >= EVID_PER_PAIR:
                        break
                for row in kept:
                    f.write(json.dumps(row, ensure_ascii=False) + "\n")




if __name__ == "__main__":
    main()
