"""Shared family evidence and current-method export for live workbench results."""

from collections import Counter
import csv
import io
import re

from .mining_union import values


MODELS = ("EzHit", "CatPred", "EnzymeCAGE", "EZSpecificity")
METHODS = ("V3", "V4", "V5", "V6")
TRACK = {"V3": "fixed", "V4": "adaptive", "V5": "fixed", "V6": "adaptive"}

# Catalytic family/profile mappings, at the CAZy GH family level.
GH_PROFILES = {"PF00232": "GH1", "IPR001360": "GH1", "PF00933": "GH3", "IPR002772": "GH3"}


def candidate_family(candidate):
    sources = {key: set() for key in ("GH1", "GH3")}
    records = [candidate, *(record for rows in candidate.get("source_records", {}).values() for record in rows)]
    for record in records:
        for field in ("pfam", "interpro", "pfam_full_domains"):
            for item in values(record.get(field)):
                matches = set(re.findall(r"\b(?:PF\d{5}|IPR\d{6})\b", str(item)))
                for profile in matches & GH_PROFILES.keys():
                    sources[GH_PROFILES[profile]].add(profile)
    supported = [key for key, profiles in sources.items() if profiles]
    evidence = "; ".join(f"{key} ({', '.join(sorted(sources[key]))})" for key in supported)
    return {"family_scheme": "CAZy GH" if supported else "", "family_id": supported[0] if len(supported) == 1 else "",
            "family_source": evidence, "family_status": "confirmed" if len(supported) == 1 else "ambiguous" if supported else "unknown"}


def decision_sets(candidates, decision, method):
    union = list(candidates)
    retained = decision.get("candidate_ids", [])
    ranking = decision.get("rankings", {}).get(method, [])
    top = ranking[:decision.get("k", 5)]
    if (len(set(retained)) != len(retained) or len(set(ranking)) != len(ranking)
            or not set(ranking) <= set(retained) or not set(retained) <= set(union)):
        raise ValueError("Live decision IDs do not match the verified retrieval set")
    return {"U": union, "D": retained, "T": top}


def family_counts(candidates, ids):
    profiles = [candidate_family(candidates[key]) for key in dict.fromkeys(ids)]
    counts = Counter(item["family_id"] for item in profiles if item["family_status"] == "confirmed")
    return {"sequences": len(profiles), "confirmed_sequences": sum(counts.values()), "family_count": len(counts),
            "families": dict(sorted(counts.items())), "unknown": sum(item["family_status"] == "unknown" for item in profiles),
            "ambiguous": sum(item["family_status"] == "ambiguous" for item in profiles)}


def candidate_scores(decision, method, key):
    observed = decision.get("trajectory_predictions", {}).get(TRACK[method], {})
    return {name: observed.get(name, {}).get(key, {}) for name in MODELS}


def display_values(candidate):
    return {"accession": candidate.get("accession", ""),
            "accessions": "; ".join(values(candidate.get("accessions"))),
            "organism": "; ".join(str(item) for item in values(candidate.get("organism"))),
            "channels": "; ".join(values(candidate.get("channels")))}


def decision_rows(candidates, decision, method):
    sets = decision_sets(candidates, decision, method)
    track = decision.get(TRACK[method], {})
    participating = "; ".join(decision.get("participating_models", {}).get(method, ()))
    rows = []
    for position, key in enumerate(sets["T"], 1):
        candidate = candidates[key]
        row = {"method": method, "rank": position, "sequence_id": key, **display_values(candidate),
               **candidate_family(candidate), "participating_models": participating, "rank_score": track.get("score", {}).get(key),
               "votes": track.get("votes", {}).get(key) if method in {"V5", "V6"} else None}
        for name, item in candidate_scores(decision, method, key).items():
            row[name] = item.get("score")
            row[f"{name}_unit"] = item.get("unit")
            row[f"{name}_source"] = item.get("source")
            row[f"{name}_reason"] = item.get("reason")
        rows.append(row)
    return rows


def rows_csv(rows):
    if not rows:
        return ""
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(dict.fromkeys(key for row in rows for key in row)))
    writer.writeheader()
    writer.writerows(rows)
    return stream.getvalue()
