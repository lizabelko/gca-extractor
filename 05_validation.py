
import csv
import json
from pathlib import Path
from typing import Dict, Optional, Tuple, Set

import re   # <— если не было


PATCH_ALIASES = {
    "SEPT12": "SEPTIN12",
    "CKIT": "KIT",
    "ATPASE6": "MT-ATP6",
    "GRP78": "HSPA5",
    "NFB1": "NFKB1",
    "‘BOX9": "SOX9",
    "'BOX9": "SOX9",
    "`BOX9": "SOX9",
}


FAMILY_ROOTS_RE = re.compile(
    r"^(WNT|SOD|HOX|SOX|FOX|KLF|SMAD|STAT|MAPK|FGF|BMP|IL|TNF|IFN|HSP|KRT|CYP)$",
    re.IGNORECASE
)


GENE_BLACKLIST = {"NOA", "MMAF", "OAT", "AZF", "PCD", "CBAVD", "DAZV", "YQH"}

def _preclean_token(tok: str) -> str:

    s = re.sub(r"[\s\-\u00A0]+", "", str(tok or "").upper())
    s = re.sub(r"(KNOCKOUT|MUTATED|DEFICIENT|RELATED)$", "", s)
    return s

def resolve_symbol(raw_tok: str, hgnc):

    if not raw_tok:
        return None, "empty"

    t = _preclean_token(raw_tok)


    if t in GENE_BLACKLIST:
        return None, "blacklist"


    if FAMILY_ROOTS_RE.match(t) and not re.search(r"\d", t):
        return None, "family_root_no_number"


    if t in PATCH_ALIASES:
        t = PATCH_ALIASES[t]


    if t in hgnc.approved:
        return t, None


    if t in hgnc.alias2approved:
        return sorted(hgnc.alias2approved[t])[0], None


    if t in hgnc.prev2approved:
        return sorted(hgnc.prev2approved[t])[0], None

    return None, "no_hgnc_match"


DATA_DIR = Path("data")
DERIVED = DATA_DIR / "derived"
IN_CSV  = DERIVED / "gene_condition_pairs.csv"

HGNC_TSV = DATA_DIR / "hgnc" / "hgnc.tsv"

OUT_CSV          = DERIVED / "gene_condition_pairs_hgnc.csv"
OUT_GENES_TSV    = DERIVED / "genes_hgnc.tsv"
OUT_DROPPED_CSV  = DERIVED / "dropped_pairs_no_hgnc.csv"
OUT_STATS_JSON   = DERIVED / "hgnc_validation_stats.json"


def _split_aliases(s: str) -> Set[str]:
    if not s:
        return set()
    s = s.replace(";", ",")
    arr = [a.strip().upper() for a in s.split(",")]
    return {a for a in arr if a}

def _norm_sym(s: str) -> str:
    return (s or "").strip().upper()


from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Set, DefaultDict
from collections import defaultdict
import csv, re

@dataclass
class HGNCMap:
    approved: Set[str]
    alias2approved: DefaultDict[str, Set[str]]
    prev2approved: DefaultDict[str, Set[str]]
    approved_info: Dict[str, Dict[str, str]]

def _norm_header(h: str) -> str:
    s = (h or "").replace("\u00A0", " ")   # NBSP -> space
    s = re.sub(r"\s+", " ", s.strip().lower())

    mapping = {
        "hgnc id": "hgnc_id",
        "approved symbol": "symbol",
        "approved name": "name",
        "status": "status",
        "alias symbols": "alias_symbol",
        "alias names": "alias_symbol",
        "previous symbols": "prev_symbol",
        "previous symbol": "prev_symbol",
        "ncbi gene id": "entrez_id",
        "ensembl gene id": "ensembl_gene_id",
        "locus type": "locus_type",
        "locus group": "locus_group",
        "symbol": "symbol", "name": "name", "alias_symbol": "alias_symbol",
        "prev_symbol": "prev_symbol", "hgnc_id": "hgnc_id",
        "entrez_id": "entrez_id", "ensembl_gene_id": "ensembl_gene_id",
        "locus_type": "locus_type", "locus_group": "locus_group",
    }
    if s in mapping:
        return mapping[s]

    if s.startswith("ncbi gene id"):
        return "entrez_id"
    if s.startswith("ensembl") and "id" in s:
        return "ensembl_gene_id"
    if s.startswith("approved symbol"):
        return "symbol"
    if s.startswith("approved name"):
        return "name"
    return ""

def _split_multi(val: str) -> Set[str]:

    if not val:
        return set()
    parts = re.split(r"[|,;]\s*", val)
    return {p.strip().upper() for p in parts if p and p.strip()}

def load_hgnc_map(path: Path) -> HGNCMap:
    if not path.exists():
        raise SystemExit(f"Не найден файл HGNC TSV: {path}")


    with path.open("r", encoding="utf-8", newline="") as fpeek:
        sample = fpeek.read(4096)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
            delim = dialect.delimiter
        except Exception:
            delim = "\t"

    with path.open("r", encoding="utf-8", newline="") as f:
        rdr = csv.reader(f, delimiter=delim)
        raw_headers = next(rdr)
        headers = [_norm_header(h) for h in raw_headers]

        required = {"symbol", "status", "alias_symbol", "name", "hgnc_id", "entrez_id", "ensembl_gene_id"}
        missing = required - set(h for h in headers if h)
        has_prev = "prev_symbol" in headers
        if missing:
            raise SystemExit()



        idx = {h: i for i, h in enumerate(headers) if h}

        approved: Set[str] = set()
        alias2approved: DefaultDict[str, Set[str]] = defaultdict(set)
        prev2approved:  DefaultDict[str, Set[str]] = defaultdict(set)
        approved_info: Dict[str, Dict[str, str]] = {}

        for row in rdr:
            if len(row) < len(headers):
                continue
            status = (row[idx["status"]] if "status" in idx else "").strip().lower()
            if status != "approved":
                continue

            sym = (row[idx["symbol"]]).strip().upper()
            if not sym:
                continue
            approved.add(sym)


            approved_info[sym] = {
                "hgnc_id": (row[idx["hgnc_id"]] if "hgnc_id" in idx else "").strip(),
                "entrez_id": (row[idx["entrez_id"]] if "entrez_id" in idx else "").strip(),
                "ensembl_gene_id": (row[idx["ensembl_gene_id"]] if "ensembl_gene_id" in idx else "").strip(),
                "name": (row[idx["name"]] if "name" in idx else "").strip(),
            }


            for a in _split_multi(row[idx["alias_symbol"]] if "alias_symbol" in idx else ""):
                if a != sym:
                    alias2approved[a].add(sym)


            if has_prev:
                for p in _split_multi(row[idx["prev_symbol"]]):
                    if p != sym:
                        prev2approved[p].add(sym)

    return HGNCMap(approved=approved,
                   alias2approved=alias2approved,
                   prev2approved=prev2approved,
                   approved_info=approved_info)


def _sniff_delimiter(path: Path) -> str:
    import csv
    with path.open("r", encoding="utf-8", newline="") as f:
        sample = f.read(4096)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
            return dialect.delimiter
        except Exception:
            # эвристика: табов больше, чем запятых?
            return "\t" if sample.count("\t") >= sample.count(",") else ","

def _pick_col(headers, candidates):

    hmap = {h.lower(): h for h in headers}
    for c in candidates:
        if c.lower() in hmap:
            return hmap[c.lower()]
    return None

def main():

    if not IN_CSV.exists():
        raise SystemExit()


    hgnc = load_hgnc_map(HGNC_TSV)
    print(f"HGNC loaded: approved={len(hgnc.approved)}, "
          f"aliases={len(hgnc.alias2approved)}, previous={len(hgnc.prev2approved)}")


    for test in ("CFTR", "CATSPER3", "NANOS3", "KATNAL1", "DPY19L2", "CFAP43"):
        if test not in hgnc.approved and test not in hgnc.alias2approved and test not in hgnc.prev2approved:
            print(f" Предупреждение: тестовый символ '{test}' не найден в HGNC-карте. "
                  f"Проверь выгрузку HGNC (колонки и формат).")


    delim_in = _sniff_delimiter(IN_CSV)
    with IN_CSV.open(encoding="utf-8", newline="") as fpeek:
        rdr = csv.reader(fpeek, delimiter=delim_in)
        headers = next(rdr, [])
    if not headers:
        raise SystemExit()


    gene_col = _pick_col(headers, ["gene_symbol", "gene", "symbol", "approved_symbol"])
    cond_col = _pick_col(headers, ["condition", "phenotype", "trait"])
    if not gene_col:
        raise SystemExit()
    if not cond_col:
        cond_col = "condition"


    kept = 0
    dropped = 0
    total = 0
    from collections import Counter
    drop_reasons = Counter()

    seen_pairs = set()
    gene_agg_info: Dict[str, Dict[str, str]] = {}

    with IN_CSV.open(encoding="utf-8", newline="") as fin, \
         OUT_CSV.open("w", encoding="utf-8", newline="") as fout, \
         OUT_DROPPED_CSV.open("w", encoding="utf-8", newline="") as fdropped:

        rdr = csv.DictReader(fin, delimiter=delim_in)
        in_fields = rdr.fieldnames or []


        out_fields = list(in_fields)
        for extra in ["approved_symbol", "hgnc_id", "entrez_id", "ensembl_gene_id", "gene_name"]:
            if extra not in out_fields:
                out_fields.append(extra)

        wr = csv.DictWriter(fout, fieldnames=out_fields)
        wr.writeheader()

        wr_drop = csv.DictWriter(fdropped, fieldnames=in_fields + ["drop_reason", "raw_gene"])
        wr_drop.writeheader()

        for row in rdr:
            total += 1
            raw_sym = (row.get(gene_col) or "").strip()
            if not raw_sym:
                dropped += 1
                row["drop_reason"] = "empty_symbol"
                row["raw_gene"] = ""
                wr_drop.writerow(row)
                drop_reasons["empty_symbol"] += 1
                continue

            approved, reason = resolve_symbol(raw_sym, hgnc)

            if not approved:
                dropped += 1
                row["drop_reason"] = reason or "no_hgnc_match"
                row["raw_gene"] = raw_sym
                wr_drop.writerow(row)
                drop_reasons[row["drop_reason"]] += 1
                continue

            cond = (row.get(cond_col) or "").strip().lower()
            pair_key = (approved, cond)
            if pair_key in seen_pairs:
                continue
            seen_pairs.add(pair_key)

            meta = hgnc.approved_info.get(approved, {"hgnc_id": "", "entrez_id": "", "ensembl_gene_id": "", "name": ""})

            out_row = dict(row)
            out_row["approved_symbol"] = approved
            out_row["hgnc_id"] = meta.get("hgnc_id", "")
            out_row["entrez_id"] = meta.get("entrez_id", "")
            out_row["ensembl_gene_id"] = meta.get("ensembl_gene_id", "")
            out_row["gene_name"] = meta.get("name", "")

            wr.writerow(out_row)
            kept += 1

            if approved not in gene_agg_info:
                gene_agg_info[approved] = {
                    "approved_symbol": approved,
                    "hgnc_id": meta.get("hgnc_id", ""),
                    "entrez_id": meta.get("entrez_id", ""),
                    "ensembl_gene_id": meta.get("ensembl_gene_id", ""),
                    "gene_name": meta.get("name", ""),
                }


    with OUT_GENES_TSV.open("w", encoding="utf-8", newline="") as fgenes:
        fields = ["approved_symbol", "hgnc_id", "entrez_id", "ensembl_gene_id", "gene_name"]
        wrg = csv.DictWriter(fgenes, fieldnames=fields, delimiter="\t")
        wrg.writeheader()
        for sym in sorted(gene_agg_info.keys()):
            wrg.writerow(gene_agg_info[sym])


    with OUT_STATS_JSON.open("w", encoding="utf-8") as f:
        json.dump({
            "input_rows": total,
            "kept_pairs": kept,
            "dropped_pairs": dropped,
            "drop_reasons": dict(drop_reasons),
            "unique_genes_kept": len(gene_agg_info),
            "in_paths": {
                "pairs": str(IN_CSV),
                "hgnc_tsv": str(HGNC_TSV),
            },
            "out_paths": {
                "pairs_hgnc": str(OUT_CSV),
                "genes_hgnc": str(OUT_GENES_TSV),
                "dropped": str(OUT_DROPPED_CSV),
                "stats": str(OUT_STATS_JSON),
            },
            "chosen_columns": {"gene": gene_col, "condition": cond_col},
            "delimiter_in": delim_in
        }, f, ensure_ascii=False, indent=2)




if __name__ == "__main__":
    main()
