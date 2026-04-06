import csv
import json
import math
import os
import re
from collections import defaultdict, Counter
from datetime import datetime
from pathlib import Path
from typing import Dict, List, Tuple, Any

DERIVED = Path("data/derived")
FINAL = Path("data/final")
FINAL.mkdir(parents=True, exist_ok=True)

PAIRS_HGNC_CSV = DERIVED / "gene_condition_pairs_hgnc.csv"
EVIDENCE_JSONL = DERIVED / "evidence.jsonl"
GENES_TSV = DERIVED / "genes_hgnc.tsv"

OUT_PAIRS = FINAL / "final_pairs_ranked.csv"
OUT_TOP_BY_COND = FINAL / "top_genes_by_condition.csv"
OUT_TOP_BY_GENE = FINAL / "top_conditions_by_gene.csv"
OUT_EDGES = FINAL / "network_edges.csv"
OUT_NODES = FINAL / "network_nodes.csv"
OUT_EVID_JSONL = FINAL / "evidence_topN.jsonl"


W_SENTENCES = 1.00
W_PMIDS = 1.20
W_RECENCY = 0.80
W_TRIGGER = 0.60
PENALTY_OLD = 0.50

TOP_K_PER_COND = 50
TOP_K_PER_GENE = 50


def sniff_delimiter(path: Path) -> str:
    with path.open("r", encoding="utf-8", newline="") as f:
        sample = f.read(4096)
    try:
        return csv.Sniffer().sniff(sample, delimiters=",\t;").delimiter
    except Exception:
        return ","

def as_int(x: Any, default: int = 0) -> int:
    try:
        return int(x)
    except Exception:
        return default


def as_float(x: Any, default: float = 0.0) -> float:
    try:
        return float(x)
    except Exception:
        return default


def clamp01(v: float) -> float:
    if v < 0: return 0.0
    if v > 1: return 1.0
    return v


def compute_recency(last_year: int, now_year: int) -> float:

    if last_year <= 0:
        return 0.0
    age = now_year - last_year
    return clamp01(1.0 - (age / 10.0))


def safe_lower(s: str) -> str:
    return (s or "").strip().lower()


def safe_upper(s: str) -> str:
    return (s or "").strip().upper()



def load_pairs(path: Path) -> List[Dict[str, Any]]:
    if not path.exists():
        raise SystemExit()
    delim = sniff_delimiter(path)
    rows: List[Dict[str, Any]] = []
    with path.open("r", encoding="utf-8", newline="") as f:
        rdr = csv.DictReader(f, delimiter=delim)
        for r in rdr:
            rows.append(r)
    return rows


def load_evidence(path: Path) -> Dict[Tuple[str, str], List[Dict[str, Any]]]:

    ev: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    if not path.exists():
        return ev
    with path.open("r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            try:
                obj = json.loads(line)
            except Exception:
                continue
            g = safe_upper(obj.get("gene") or obj.get("approved_symbol") or obj.get("symbol") or "")
            c = safe_lower(obj.get("condition") or "")
            if not g or not c:
                continue
            ev[(g, c)].append(obj)
    return ev


def load_gene_meta(path: Path) -> Dict[str, Dict[str, str]]:
    meta = {}
    if not path.exists():
        return meta
    with path.open("r", encoding="utf-8", newline="") as f:
        rdr = csv.DictReader(f, delimiter="\t")
        for r in rdr:
            sym = safe_upper(r.get("approved_symbol") or r.get("symbol") or "")
            if not sym:
                continue
            meta[sym] = dict(r)
    return meta



def score_pair(n_sentences: int, n_pmids: int, last_year: int, trigger_ratio: float, now_year: int) -> float:
    s = 0.0
    s += W_SENTENCES * math.log1p(max(0, n_sentences))
    s += W_PMIDS * math.log1p(max(0, n_pmids))
    s += W_RECENCY * compute_recency(last_year, now_year)
    s += W_TRIGGER * clamp01(trigger_ratio)

    if last_year > 0 and last_year < (now_year - 8):
        s -= PENALTY_OLD
    return round(s, 6)



def main():
    now_year = datetime.now().year

    pairs = load_pairs(PAIRS_HGNC_CSV)
    evidence_by_pair = load_evidence(EVIDENCE_JSONL)
    gene_meta = load_gene_meta(GENES_TSV)

    if not pairs:
        raise SystemExit()


    def get(r, *candidates, default=""):
        for c in candidates:
            if c in r:
                return r.get(c, default)
        return default


    out_rows: List[Dict[str, Any]] = []
    cond_to_genes: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    gene_to_conds: Dict[str, List[Dict[str, Any]]] = defaultdict(list)

    for r in pairs:
        gene = safe_upper(get(r, "approved_symbol", "gene", "symbol"))
        cond = safe_lower(get(r, "condition", "phenotype", "trait"))

        n_sent = as_int(get(r, "n_sentences", "n_sents", "sentences", default=0))
        n_pmids = as_int(get(r, "n_pmids", "pmids", default=0))
        first_y = as_int(get(r, "first_year", default=0))
        last_y = as_int(get(r, "last_year", default=0))
        trig = as_float(get(r, "trigger_ratio", "trigger", default=0.0))

        sc = score_pair(n_sent, n_pmids, last_y, trig, now_year)

        row = {
            "gene": gene,
            "condition": cond,
            "n_sentences": n_sent,
            "n_pmids": n_pmids,
            "first_year": first_y,
            "last_year": last_y,
            "trigger_ratio": round(trig, 4),
            "score": sc,
        }


        meta = gene_meta.get(gene, {})
        row.update({
            "hgnc_id": meta.get("hgnc_id", ""),
            "entrez_id": meta.get("entrez_id", ""),
            "ensembl_gene_id": meta.get("ensembl_gene_id", ""),
            "gene_name": meta.get("gene_name", meta.get("name", "")),
        })

        out_rows.append(row)
        cond_to_genes[cond].append(row)
        gene_to_conds[gene].append(row)


    out_rows.sort(key=lambda x: (x["condition"], -x["score"], -x["n_pmids"], -x["n_sentences"]))
    with OUT_PAIRS.open("w", encoding="utf-8", newline="") as f:
        fields = ["gene", "condition", "score", "n_pmids", "n_sentences", "first_year", "last_year", "trigger_ratio",
                  "hgnc_id", "entrez_id", "ensembl_gene_id", "gene_name"]
        wr = csv.DictWriter(f, fieldnames=fields)
        wr.writeheader()
        for r in out_rows:
            wr.writerow(r)


    with OUT_TOP_BY_COND.open("w", encoding="utf-8", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["condition", "rank", "gene", "score", "n_pmids", "n_sentences", "last_year"])
        for cond, arr in cond_to_genes.items():
            arr = sorted(arr, key=lambda x: (-x["score"], -x["n_pmids"], -x["n_sentences"]))[:TOP_K_PER_COND]
            for i, r in enumerate(arr, 1):
                wr.writerow([cond, i, r["gene"], r["score"], r["n_pmids"], r["n_sentences"], r["last_year"]])


    with OUT_TOP_BY_GENE.open("w", encoding="utf-8", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["gene", "rank", "condition", "score", "n_pmids", "n_sentences", "last_year"])
        for gene, arr in gene_to_conds.items():
            arr = sorted(arr, key=lambda x: (-x["score"], -x["n_pmids"], -x["n_sentences"]))[:TOP_K_PER_GENE]
            for i, r in enumerate(arr, 1):
                wr.writerow([gene, i, r["condition"], r["score"], r["n_pmids"], r["n_sentences"], r["last_year"]])


    with OUT_EDGES.open("w", encoding="utf-8", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["source", "target", "type", "score", "n_pmids", "n_sentences"])
        for r in out_rows:
            wr.writerow([r["gene"], r["condition"], "gene_to_condition", r["score"], r["n_pmids"], r["n_sentences"]])


    node_rows = {}
    for r in out_rows:
        g = r["gene"];
        c = r["condition"]
        if ("gene", g) not in node_rows:
            node_rows[("gene", g)] = {"id": g, "label": g, "type": "gene"}
        if ("cond", c) not in node_rows:
            node_rows[("cond", c)] = {"id": c, "label": c, "type": "condition"}

    with OUT_NODES.open("w", encoding="utf-8", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=["id", "label", "type"])
        wr.writeheader()
        for _, node in node_rows.items():
            wr.writerow(node)


    if EVIDENCE_JSONL.exists():
        with OUT_EVID_JSONL.open("w", encoding="utf-8") as fout:
            score_map = {(r["gene"], r["condition"]): r["score"] for r in out_rows}
            with EVIDENCE_JSONL.open("r", encoding="utf-8") as fin:
                for line in fin:
                    line = line.strip()
                    if not line:
                        continue
                    try:
                        obj = json.loads(line)
                    except Exception:
                        continue
                    g = safe_upper(obj.get("gene") or obj.get("approved_symbol") or "")
                    c = safe_lower(obj.get("condition") or "")
                    obj["pair_score"] = score_map.get((g, c), None)
                    fout.write(json.dumps(obj, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
