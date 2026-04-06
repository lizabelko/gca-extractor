import json
import re
import sys
import csv
from pathlib import Path
from collections import defaultdict

BASE = Path(__file__).resolve().parent
SENT_JSONL = BASE / "data" / "sentences" / "sentences.jsonl"
# Официальная документациия HGNC доступна для скачивания по ссылке: https://www.genenames.org/download/
# Документация не представлена в репозитории
HGNC_TSV = BASE / "data" / "hgnc" / "hgnc.tsv"

OUT_REGEX_EVID = BASE / "data" / "derived" / "evidence_regex.jsonl"
OUT_MERGED = BASE / "data" / "derived" / "evidence_merged.jsonl"
OUT_STATS = BASE / "data" / "derived" / "evidence_regex_stats.json"

EXISTING_EVID = BASE / "data" / "derived" / "evidence.jsonl"

MAX_SYM_LEN = 20

FAMILY_ROOTS = {
    "CFAP", "DNAH", "CATSPER", "TEX", "DAZ", "USP", "RBMY", "TSPY", "WNT", "SOD", "GST", "GPX", "HSA"
}


def _norm_tok(s: str) -> str:
    return (s or "").strip().upper()


def _split_aliases(s: str):
    if not s:
        return []
    s = s.replace(";", ",")
    return [a.strip().upper() for a in s.split(",") if a.strip()]


def _load_hgnc_symbols(path: Path):
    if not path.exists():
        print(f"[ERR] HGNC file not found: {path}", file=sys.stderr)
        sys.exit(1)

    with path.open("r", encoding="utf-8", newline="") as fpeek:
        sample = fpeek.read(4096)
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters="\t,;")
            delim = dialect.delimiter
        except Exception:
            delim = "\t"

    def norm_header(h: str) -> str:
        s = (h or "").strip().lower()
        s = s.replace("\u00a0", " ")
        s = re.sub(r"\s+", " ", s)
        mapping = {
            "approved symbol": "symbol",
            "alias symbols": "alias_symbol",
            "previous symbols": "prev_symbol",
            "status": "status",
        }
        if s in mapping:
            return mapping[s]
        if s.startswith("approved symbol"):
            return "symbol"
        if s.startswith("alias"):
            return "alias_symbol"
        if s.startswith("previous"):
            return "prev_symbol"
        if s == "status":
            return "status"
        return ""

    with path.open("r", encoding="utf-8", newline="") as f:
        rdr = csv.reader(f, delimiter=delim)
        raw_headers = next(rdr)
        headers = [norm_header(h) for h in raw_headers]

        try:
            i_status = headers.index("status")
            i_sym = headers.index("symbol")
        except ValueError:

            sys.exit(1)

        i_alias = headers.index("alias_symbol") if "alias_symbol" in headers else -1
        i_prev = headers.index("prev_symbol") if "prev_symbol" in headers else -1

        approved_set = set()
        alias2approved = defaultdict(set)
        prev2approved = defaultdict(set)

        for row in rdr:
            if len(row) < len(headers):
                continue
            status = (row[i_status] or "").strip().lower()
            if status != "approved":
                continue

            sym = _norm_tok(row[i_sym])
            if not sym:
                continue
            approved_set.add(sym)

            if i_alias >= 0:
                for a in _split_aliases(row[i_alias]):
                    alias2approved[a].add(sym)
            if i_prev >= 0:
                for p in _split_aliases(row[i_prev]):
                    prev2approved[p].add(sym)

    return approved_set, alias2approved, prev2approved


def _is_family_root(sym: str) -> bool:
    if sym in FAMILY_ROOTS:
        return True

    if any(sym == root for root in FAMILY_ROOTS):
        return True

    for root in FAMILY_ROOTS:
        if sym.startswith(root) and not re.search(r"\d", sym):
            return True
    return False


def _mk_boundary_regex(sym: str) -> re.Pattern:
    esc = re.escape(sym)
    pattern = rf"(?<![A-Za-z0-9]){esc}(?![A-Za-z0-9])"
    return re.compile(pattern)


def _extract_candidate_tokens(sentence: str):
    toks = re.findall(r"[A-Za-z][A-Za-z0-9\-\._]{0,19}", sentence)
    return [_norm_tok(t) for t in toks if 1 < len(t) <= MAX_SYM_LEN]


def main():
    if not SENT_JSONL.exists():
        sys.exit(1)

    approved_set, alias2approved, prev2approved = _load_hgnc_symbols(HGNC_TSV)

    regex_cache = {}

    out_dir = OUT_REGEX_EVID.parent
    out_dir.mkdir(parents=True, exist_ok=True)

    n_lines = 0
    n_hits = 0
    per_gene = defaultdict(int)
    per_pmid = defaultdict(int)
    unmatched_tokens = defaultdict(int)  # для отладки

    with SENT_JSONL.open("r", encoding="utf-8") as fin, \
            OUT_REGEX_EVID.open("w", encoding="utf-8") as fout:

        for line in fin:
            n_lines += 1
            try:
                rec = json.loads(line)
            except Exception:
                continue
            sent = rec.get("sentence") or ""
            if not sent:
                continue

            pmid = str(rec.get("pmid") or "")
            year = str(rec.get("year") or "")
            cand = _extract_candidate_tokens(sent)

            for tok in sorted(set(cand), key=len, reverse=True):
                if _is_family_root(tok):
                    continue

                approved = None
                if tok in approved_set:
                    approved = tok
                elif tok in alias2approved:

                    approved = sorted(alias2approved[tok])[0]
                elif tok in prev2approved:
                    approved = sorted(prev2approved[tok])[0]
                else:
                    unmatched_tokens[tok] += 1
                    continue

                if approved not in regex_cache:
                    regex_cache[approved] = _mk_boundary_regex(approved)
                rgx = regex_cache[approved]

                m = rgx.search(sent)
                if not m:

                    if tok not in regex_cache:
                        regex_cache[tok] = _mk_boundary_regex(tok)
                    m2 = regex_cache[tok].search(sent)
                    if not m2:
                        continue
                    span = m2.span()
                    trigger = tok
                else:
                    span = m.span()
                    trigger = approved

                fout.write(json.dumps({
                    "pmid": pmid,
                    "year": year,
                    "sentence": sent,
                    "gene": approved,
                    "trigger": trigger,
                    "method": "regex",
                    "span_start": span[0],
                    "span_end": span[1]
                }, ensure_ascii=False) + "\n")

                n_hits += 1
                per_gene[approved] += 1
                if pmid:
                    per_pmid[pmid] += 1

    merged = 0
    if EXISTING_EVID.exists():
        with OUT_MERGED.open("w", encoding="utf-8") as fmerge:

            with EXISTING_EVID.open("r", encoding="utf-8") as f0:
                for ln in f0:
                    fmerge.write(ln)
                    merged += 1

            with OUT_REGEX_EVID.open("r", encoding="utf-8") as f1:
                for ln in f1:
                    fmerge.write(ln)
                    merged += 1

    stats = {
        "sent_lines_scanned": n_lines,
        "regex_hits": n_hits,
        "unique_genes_hit": len(per_gene),
        "unique_pmids_hit": len(per_pmid),
        "merged_written": merged if merged else None,
        "paths": {
            "sentences": str(SENT_JSONL),
            "hgnc_tsv": str(HGNC_TSV),
            "regex_evidence": str(OUT_REGEX_EVID),
            "merged_evidence": str(OUT_MERGED) if merged else None,
            "existing_evidence": str(EXISTING_EVID) if EXISTING_EVID.exists() else None
        }
    }
    OUT_STATS.write_text(json.dumps(stats, ensure_ascii=False, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
