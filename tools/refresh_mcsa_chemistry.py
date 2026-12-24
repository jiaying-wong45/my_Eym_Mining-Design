"""Refresh the chemistry-only index used for non-Rhea hydrolysis identification."""

import argparse
import json
from pathlib import Path
import re

from enzyme_miner.compatibility.inputs import pull
from enzyme_miner.mcsa_reactions import CATALOGUE, SOURCE
from enzyme_miner.sources import write_json


def refresh(output):
    rows, seen = [], set()
    url, pages, expected = SOURCE, set(), None
    while url:
        if url in pages or not (url == SOURCE or re.fullmatch(re.escape(SOURCE) + r"\?page=[1-9]\d*", url)):
            raise ValueError("Outside the M-CSA entries pagination")
        pages.add(url)
        body, _ = pull(url, "application/json", timeout=20, retry_delays=(0, 1, 3), max_bytes=12_000_000)
        page = json.loads(body)
        expected = page["count"] if expected is None else expected
        if page["count"] != expected:
            raise ValueError("M-CSA catalogue changed during the refresh")
        for entry in page["results"]:
            entry_id = str(entry["mcsa_id"])
            if not entry_id.isdecimal() or entry_id in seen:
                raise ValueError("M-CSA entry ID is invalid or repeated")
            seen.add(entry_id)
            compounds = (entry.get("reaction") or {}).get("compounds") or ()
            fields = ("name", "type", "count", "chebi_id", "mol_file")
            participants = [{field: item[field] for field in fields} for item in compounds if all(field in item for field in fields)]
            if participants and len(participants) == len(compounds):
                rows.append({"source": f"https://www.ebi.ac.uk/thornton-srv/m-csa/entry/{entry_id}/", "compounds": participants})
        url = page["next"]
    if len(seen) != expected:
        raise ValueError("M-CSA catalogue is incomplete")
    write_json(output, {"source": SOURCE, "entry_count": expected, "reactions": rows})
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=CATALOGUE)
    args = parser.parse_args()
    count = refresh(args.output)
    print(f"{count} chemistry records written to {args.output}")


if __name__ == "__main__":
    main()
