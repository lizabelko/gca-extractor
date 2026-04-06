

from __future__ import annotations
import os, json
from pathlib import Path
from typing import List, Dict, Iterable
from collections import OrderedDict

from dotenv import load_dotenv
from Bio import Entrez, Medline
from tqdm import tqdm
import pysbd


load_dotenv()
NCBI_EMAIL = os.getenv("NCBI_EMAIL", "your_email@example.com")
YEAR_FROM = int(os.getenv("YEAR_FROM", "2015"))
YEAR_TO = int(os.getenv("YEAR_TO", "2025"))
EFETCH_BATCH = int(os.getenv("EFETCH_BATCH", "200"))
RETMAX = int(os.getenv("RETMAX", "50000"))


ROOT = Path(__file__).parent
NAMES_TXT = ROOT / "names.txt"
SEEDS_TXT = ROOT / "seeds.txt"

DATA_DIR = ROOT / "data"
RAW_DIR = DATA_DIR / "raw"
SENT_DIR = DATA_DIR / "sentences"
RAW_DIR.mkdir(parents=True, exist_ok=True)
SENT_DIR.mkdir(parents=True, exist_ok=True)

RAW_JSONL = RAW_DIR / "pubmed_records.jsonl"
SENT_JSONL = SENT_DIR / "sentences.jsonl"


# Генетико-молекулярный фильтр

GENETIC_KW = [
    'genetic*[Title/Abstract]',
    'mutation*[Title/Abstract]',
    'variant*[Title/Abstract]',
    'polymorphism*[Title/Abstract]',
    'SNP*[Title/Abstract]',
    '"gene expression"[Title/Abstract]',
    'expression[Title/Abstract]',
    'transcript*[Title/Abstract]',
    'mRNA[Title/Abstract]',
    'RNA-Seq[Title/Abstract]',
    '"Gene Expression Profiling"[MeSH]',
    '"Y chromosome"[Title/Abstract]',
    'AZF[Title/Abstract]',
    'microdeletion*[Title/Abstract]'
]


HUMANS = '"Humans"[MeSH Terms]'



def read_csv_line(path: Path) -> List[str]:
    if not path.exists():
        return []
    text = path.read_text(encoding="utf-8").strip()
    items = [t.strip() for t in text.split(",") if t.strip()]
    return list(OrderedDict.fromkeys(items))


def unique_keep_order(seq: Iterable[str]) -> List[str]:
    return list(OrderedDict.fromkeys(seq))


def build_term(base_term: str, seed_genes: List[str]) -> str:

    seeds_ta = [f'{g}[Title/Abstract]' for g in seed_genes] if seed_genes else []
    genetic_block = " OR ".join(GENETIC_KW + seeds_ta) if (GENETIC_KW or seeds_ta) else ""
    if genetic_block:
        genetic_block = f"({genetic_block})"
        term = f"({base_term}) AND {genetic_block} AND {HUMANS} AND " \
               f'("{YEAR_FROM}"[Date - Publication] : "{YEAR_TO}"[Date - Publication])'
    else:
        term = f"({base_term}) AND {HUMANS} AND " \
               f'("{YEAR_FROM}"[Date - Publication] : "{YEAR_TO}"[Date - Publication])'
    return term


def esearch_pmids(query_term: str, retmax: int) -> List[str]:
    handle = Entrez.esearch(db="pubmed", term=query_term, retmax=retmax, sort="relevance")
    record = Entrez.read(handle);
    handle.close()
    return record.get("IdList", [])


def efetch_medline(pmids: List[str], batch: int) -> List[Dict]:
    out: List[Dict] = []
    for i in range(0, len(pmids), batch):
        sub = pmids[i:i + batch]
        handle = Entrez.efetch(db="pubmed", id=",".join(sub), rettype="medline", retmode="text")
        records = Medline.parse(handle)
        for rec in records:
            pmid = str(rec.get("PMID", "")).strip()
            title = (rec.get("TI", "") or "").strip()
            journal = (rec.get("JT", "") or "").strip()
            dp = (rec.get("DP", "") or "").strip()
            year = dp.split(" ")[0] if dp else ""
            abstr = (rec.get("AB", "") or "").strip()
            mesh = rec.get("MH", []) or []
            langs = [l.lower() for l in (rec.get("LA", []) or [])]
            if langs and "eng" not in langs:
                continue
            if pmid and abstr:
                out.append({
                    "pmid": pmid,
                    "title": title,
                    "journal": journal,
                    "year": year,
                    "mesh": mesh,
                    "abstract": abstr,
                    "language": langs,
                })
        handle.close()
    return out


def write_jsonl(path: Path, rows: Iterable[Dict]):
    with path.open("w", encoding="utf-8") as f:
        for r in rows:
            f.write(json.dumps(r, ensure_ascii=False) + "\n")


def split_into_sentences(abstract: str, seg) -> List[str]:
    if not abstract:
        return []
    sents = seg.segment(abstract)
    return [s.strip() for s in sents if s and s.strip()]



def main():

    Entrez.email = NCBI_EMAIL

    base_terms = read_csv_line(NAMES_TXT)
    seed_genes = read_csv_line(SEEDS_TXT)

    if not base_terms:
        raise ValueError()


    all_pmids: List[str] = []
    for bt in tqdm(base_terms, desc="Esearch"):
        term = build_term(bt, seed_genes)
        pmids = esearch_pmids(term, RETMAX)
        all_pmids.extend(pmids)

    pmids_unique = unique_keep_order(all_pmids)
    print(f"PMIDs найдено: всего={len(all_pmids)}, уникальных={len(pmids_unique)}")

    if not pmids_unique:

        return



    records = []
    for i in tqdm(range(0, len(pmids_unique), EFETCH_BATCH), desc="Efetch"):
        batch = pmids_unique[i:i + EFETCH_BATCH]
        recs = efetch_medline(batch, EFETCH_BATCH)
        records.extend(recs)


    seen = set()
    clean = []
    for r in records:
        key = (r["pmid"], r["abstract"])
        if not r["abstract"] or key in seen:
            continue
        seen.add(key)
        clean.append(r)



    write_jsonl(RAW_JSONL, clean)
    print(f"→ {RAW_JSONL}")


    seg = pysbd.Segmenter(language="en", clean=True)
    sent_rows = []
    for r in clean:
        sents = split_into_sentences(r["abstract"], seg)
        for idx, s in enumerate(sents, start=1):
            sent_rows.append({
                "pmid": r["pmid"],
                "year": r["year"],
                "sent_id": idx,
                "sentence": s
            })

    write_jsonl(SENT_JSONL, sent_rows)
    print(f"→ {SENT_JSONL}")


if __name__ == "__main__":
    main()
