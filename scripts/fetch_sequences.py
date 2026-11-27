#!/usr/bin/env python
"""Download laccase sequences from UniProt.

Uses the UniProtKB REST search with cursor pagination. Writes a FASTA plus a
metadata table (organism, length, EC, cofactor annotation) so downstream steps
can label the tree without a second query.
"""
from __future__ import annotations

import argparse
import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests
import yaml

SEARCH = "https://rest.uniprot.org/uniprotkb/search"
NEXT = re.compile(r'<(.+?)>; rel="next"')


def paginated(url: str, params: dict | None = None, retries: int = 4):
    while url:
        for attempt in range(retries):
            try:
                r = requests.get(url, params=params, timeout=120)
                r.raise_for_status()
                break
            except requests.RequestException as exc:
                if attempt == retries - 1:
                    raise
                print(f"  retry after {exc}", file=sys.stderr)
                time.sleep(2 ** attempt)
        yield r.json()
        params = None
        m = NEXT.search(r.headers.get("Link", ""))
        url = m.group(1) if m else None


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--config", required=True)
    p.add_argument("--fasta", required=True)
    p.add_argument("--metadata", required=True)
    a = p.parse_args()

    cfg = yaml.safe_load(open(a.config))["uniprot"]
    params = {"query": cfg["query"], "fields": ",".join(cfg["fields"]),
              "format": "json", "size": 500}

    rows = []
    for payload in paginated(SEARCH, params):
        for e in payload.get("results", []):
            seq = e.get("sequence", {}).get("value", "")
            if not (cfg["min_length"] <= len(seq) <= cfg["max_length"]):
                continue
            name = (e.get("proteinDescription", {}).get("recommendedName", {})
                     .get("fullName", {}).get("value", ""))
            rows.append({
                "accession": e["primaryAccession"],
                "entry_name": e.get("uniProtkbId", ""),
                "protein": name,
                "organism": e.get("organism", {}).get("scientificName", ""),
                "lineage": "; ".join(e.get("organism", {}).get("lineage", [])[:4]),
                "length": len(seq),
                "sequence": seq,
            })
        print(f"  collected {len(rows)}", file=sys.stderr)
        if len(rows) >= cfg["max_results"]:
            break

    if not rows:
        raise SystemExit("UniProt returned no sequences - check the query.")

    df = pd.DataFrame(rows).drop_duplicates("accession").head(cfg["max_results"])
    Path(a.fasta).parent.mkdir(parents=True, exist_ok=True)
    with open(a.fasta, "w") as fh:
        for _, r in df.iterrows():
            fh.write(f">{r.accession}|{r.entry_name}|{r.organism.replace(' ', '_')}\n")
            for i in range(0, len(r.sequence), 60):
                fh.write(r.sequence[i:i + 60] + "\n")
    df.drop(columns=["sequence"]).to_csv(a.metadata, sep="\t", index=False)
    print(f"{len(df)} sequences -> {a.fasta}")
    print(df["organism"].value_counts().head(8).to_string())


if __name__ == "__main__":
    main()
