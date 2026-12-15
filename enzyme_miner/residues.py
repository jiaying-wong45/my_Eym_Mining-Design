"""Retrieve literature and check numbered sites from verified enzyme reference profiles."""

import hashlib
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlencode

from .literature_review import (
    PATENT_URL, literature_key, online_literature_text, paper_ids, read_snapshot, review_counts, verify_papers,
)
from .seeds import UNIPROT_ID, align_to_seeds, passes_homology
from .sources import EPMC, QUERY_ONLY, RAW, digest, fetch
from .structures import AMINO_ACIDS, EXPERIMENTAL_PDB

PROFILES = json.loads(Path(__file__).with_name("residue_profiles.json").read_text(encoding="utf-8"))
GOAL_TERMS = {
    "kcat": ("catalysis", "activity", "cofactor", "mutagenesis", "active site"),
    "tm": ("thermostability", "thermal stability", "melting temperature"),
    "solubility": ("solubility", "soluble expression"),
}
LITERATURE_STATUS_LABELS = {
    "no_records": "本次检索未返回文献",
    "source_unavailable": "公开文献接口暂不可用",
    "not_cached": "本地暂无文献快照",
    "invalid_snapshot": "文献快照未通过校验",
}
REFERENCE_BASIS_LABELS = {
    "structure": "本步结构参考酶",
    "provided": "用户示例酶",
    "case": "案例文献中的酶",
    "candidate": "有反应证据的候选酶",
    "database": "自动检索的文献参考酶",
}
# Automatic site import is limited to vetted organisms, including Allomeiothermus silvanus VI-R2.
ANNOTATION_TAXA = {9606, 83333, 416870, 4932, 559292, 526227}
SITE_PRIORITY_TAXA = ANNOTATION_TAXA | {224308, 7955, 10090}
AUTOMATIC_ACTIVITY_REACTIONS = {16825, 17825, 24400, 41732, 55268}
SITE_USE_LABELS = {"retain": "保守位点筛选", "prioritize": "结构复核后参与排序", "contextual": "辅助证据"}
NON_ARTICLE_TYPES = {"book", "book-chapter", "component", "dataset", "peer-review", "reference-book", "reference-entry"}
ANNOTATION_TERMS = {
    "kcat": ("activity", "cataly", "kinetic", "affinity", "activation", "inhibition", "binding"),
    "tm": ("thermal stability", "thermostability", "thermosensitiv", "melting temperature"),
    "solubility": ("solubility", "soluble expression"),
}
SITE_REVIEW_LABELS = {
    "matched": "结构支持保留",
    "different": "结构对应残基不同",
    "caution": "结构定位到论文所述风险残基",
    "uncharacterized": "已结构定位，缺少该残基的实验记录",
    "pending": "结构证据不足",
}
SITE_REVIEW_REASONS = {
    "aligner_unavailable": "缺少 US-align 或未运行",
    "no_reference_structure": "缺少参考酶结构",
    "no_structure": "缺少可用候选结构",
    "alignment_failed": "未取得该参考酶的结构比对",
    "same_reference": "与参考序列相同，跳过自比对",
    "predicted_reference": "参考酶只有预测结构",
    "shared_template": "候选模型与参考酶共享模板",
    "template_dependent": "候选或参考结构来自模板坐标重建",
    "below_threshold": "整体结构相似度或覆盖率不足",
    "unmapped_site": "对应位点缺少可用坐标或未对齐",
    "weak_local_fit": "局部 Cα 叠合不足",
}


def paper_url(paper):
    if number := paper.get("patent_number"):
        return PATENT_URL.format(number=number)
    if doi := paper.get("doi"):
        return f"https://doi.org/{doi}"
    if pmid := paper.get("pmid"):
        return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
    return paper.get("evidence_url")


def literature_search(seed, profile, metric, sync):
    terms = " OR ".join(f'"{term}"' for term in GOAL_TERMS[metric])
    cited = [f"(EXT_ID:{pmid} AND SRC:MED)" for pmid in seed.get("pubmed", ()) if str(pmid).isdigit()]
    if profile:
        subjects = " OR ".join(f'"{name}"' for name in profile["search_names"])
        known = [f'DOI:"{site["doi"]}"' for site in profile["sites"].get(metric, ())]
        query = " OR ".join(dict.fromkeys([f"(({subjects}) AND ({terms}))", *known, *cited]))
        title_search = profile["search_names"][-1]
        name = f"site_literature_{profile['id']}_{metric}.json"
    else:
        accession = seed["accession"]
        names = [seed.get("name"), *seed.get("gene_names", [])]
        organism = " ".join(seed.get("organism", "").replace('"', " ").split()[:2])
        names = [value.replace('"', " ") for value in names if value and value != accession]
        subjects = [f'"{accession}"']
        if names and organism:
            named = " OR ".join(f'"{value}"' for value in dict.fromkeys(names))
            subjects.append(f'(({named}) AND "{organism}")')
        query = " OR ".join(dict.fromkeys([f"(({' OR '.join(subjects)}) AND ({terms}))", *cited]))
        title_search = " ".join([*(names[:1] or [accession]), organism]).strip()
        key = hashlib.sha256(query.encode("utf-8")).hexdigest()[:20]
        name = f"seed_literature_{key}.json"
    primary = EPMC + "search?" + urlencode({"query": query, "format": "json", "pageSize": 12})
    fallback = "https://api.crossref.org/works?" + urlencode({
        "query.bibliographic": " ".join([title_search, *GOAL_TERMS[metric]]),
        "rows": 12,
    })
    search = literature_snapshot(name, [primary + "&resultType=core", fallback, primary], sync)
    if search["status"] == "no_records" and search["provider"] == "Europe PMC":
        other = literature_snapshot(name.removesuffix(".json") + "_crossref.json", [fallback], sync)
        if other["status"] == "ok":
            return {**other, "europe_pmc_status": "no_records"}
        search["crossref_status"] = other["status"]
    return search


def literature_snapshot(name, urls, sync):
    path = RAW / name
    metadata = path.with_name(path.name + ".meta.json")
    failure = "not_cached"
    if sync == QUERY_ONLY:
        sources = [(url, False) for url in urls] + [(url, QUERY_ONLY) for url in urls]
        for source, mode in sources:
            if content := read_snapshot(name, source, mode):
                try:
                    doc = json.loads(content)
                except ValueError:
                    continue
                if isinstance(doc, dict) and ("resultList" in doc or "message" in doc):
                    break
        else:
            return {"status": "source_unavailable", "papers": []}
    elif sync:
        downloaded = fetch(path.name, urls, "Europe PMC or Crossref bibliographic metadata", timeout=12)
        failure = "source_unavailable" if "errors" in downloaded else "invalid_snapshot"
    if sync != QUERY_ONLY:
        if not path.is_file() or not metadata.is_file():
            return {"status": failure, "papers": []}
        try:
            receipt = json.loads(metadata.read_text(encoding="utf-8"))
            source = receipt.get("requested_url")
            if source not in urls or receipt.get("sha256") != digest(path):
                return {"status": "invalid_snapshot", "papers": []}
            doc = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return {"status": "invalid_snapshot", "papers": []}
    if not isinstance(doc, dict):
        return {"status": "invalid_snapshot", "papers": []}
    if source.startswith(EPMC):
        rows = doc.get("resultList", {}).get("result")
        provider = "Europe PMC"
    else:
        rows = doc.get("message", {}).get("items")
        provider = "Crossref"
    if not isinstance(rows, list):
        return {"status": "invalid_snapshot", "papers": []}
    if provider == "Europe PMC":
        papers = [{"title": row["title"], "doi": row.get("doi"), "pmid": row.get("pmid"),
                   "abstract": row.get("abstractText"), "pmcid": row.get("pmcid"),
                   "isOpenAccess": row.get("isOpenAccess")}
                  for row in rows if row.get("title")]
    else:
        papers = [{"title": row["title"][0], "doi": row.get("DOI"),
                   "abstract": row.get("abstract"), "type": row.get("type")}
                  for row in rows if row.get("title") and row.get("type") not in NON_ARTICLE_TYPES]
    return {"status": "ok" if papers else "no_records", "provider": provider, "papers": papers,
            "source": source, "snapshot": path.name if sync != QUERY_ONLY else None}


def literature_links(screen):
    seen = set()
    for entry in screen["references"]:
        search = entry["literature"]
        for papers, provider in ((search["papers"], search.get("provider")),
                                 (entry.get("database_papers", []), "UniProt")):
            for paper in papers:
                title = paper["title"]
                doi, pmid = paper.get("doi"), paper.get("pmid")
                key = ("doi", doi.casefold()) if doi else ("pmid", pmid) if pmid else ("title", title.casefold())
                key = (entry["accession"], key)
                if key in seen:
                    continue
                seen.add(key)
                yield {"seed": entry["seed"], "accession": entry["accession"],
                       "reference_basis": entry.get("reference_basis"), "title": title,
                       "provider": provider, "url": paper_url(paper)}


def experimental_sites(seed, step, metric):
    if not seed.get("reviewed"):
        return []
    reaction_ids = set(step["rhea"])
    directions = set(step.get("required_rhea_directions") or ())
    reactions = [reaction for reaction in seed.get("reactions", ())
                 if reaction_ids.intersection(reaction["rhea_master"]) or directions.intersection(reaction.get("rhea", ()))]
    if not seed.get("exact_reaction_annotation") and not reactions:
        return []
    reaction_papers = {
        str(ev["id"]) for reaction in reactions
        if not directions or directions.intersection([*reaction.get("rhea", ()), *reaction.get("physiological_rhea", ())])
        for ev in reaction.get("evidence", ())
        if ev.get("evidenceCode") == "ECO:0000269" and ev.get("source") == "PubMed" and ev.get("id")
    }
    rank_activity = (metric == "kcat" and bool(reaction_ids & AUTOMATIC_ACTIVITY_REACTIONS)
                     and not step.get("direction_note") and step.get("discovery_method") != "reaction_analogy")
    sites = {}
    sequence = seed["sequence"]
    features = [
        (feature, "UniProt 收录的位点实验。" + feature["description"], False)
        for feature in seed.get("experimental_site_annotations", ())
        if any(term in feature["description"].casefold() for term in ANNOTATION_TERMS[metric])
    ]
    if metric == "kcat":
        features.extend((feature, "UniProt 经实验支持的活性位点注释。", True)
                        for feature in seed.get("active_sites", ()))
    for feature, evidence, catalytic in features:
        location = feature.get("location", {})
        start, end = location.get("start", {}), location.get("end", {})
        position = start.get("value")
        if (not isinstance(position, int) or position != end.get("value") or not 1 <= position <= len(sequence)
                or any(bound.get("modifier", "EXACT") != "EXACT" for bound in (start, end))):
            continue
        papers = [str(item["id"]) for item in feature.get("evidences", ())
                  if item.get("evidenceCode") == "ECO:0000269" and item.get("source") == "PubMed"
                  and str(item.get("id")).isdigit()]
        if not papers:
            continue
        detail = feature.get("description", "").strip().casefold()
        decrease = re.fullmatch(r"(?:more than )?(\d+)-fold decrease in catalytic activity\.?", detail)
        experimentally_important = catalytic or (decrease and int(decrease[1]) >= 10)
        matched_paper = next((pmid for pmid in papers if pmid in reaction_papers), None)
        if seed.get("taxonomy_id") not in ANNOTATION_TAXA and not (directions and matched_paper):
            continue
        priority = experimentally_important and matched_paper and (rank_activity or bool(directions and catalytic))
        if position not in sites or priority:
            change = feature.get("alternativeSequence") or {}
            alternates = change.get("alternativeSequences") or ()
            mutation = (alternates[0] if len(alternates) == 1 and re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]", alternates[0])
                        and change.get("originalSequence") == sequence[position - 1] else None)
            sites[position] = {"position": position, "reference": sequence[position - 1],
                               "mode": "prioritize" if priority else "contextual",
                               "pmid": matched_paper or papers[0], "evidence": evidence,
                               **({"reported_residue": mutation} if mutation else {}),
                               "requires_direction_check": True}
    return list(sites.values())


MCSA = "https://www.ebi.ac.uk/thornton-srv/m-csa/"


def mcsa_reaction_entries(step, sync, **filters):
    """Require exact ChEBI participants, stoichiometry and reaction direction."""
    participants = step.get("rhea_participants") or ()
    if (sync != QUERY_ONLY or not step.get("rhea_direction_id") or len(participants) != 2
            or any(not side or any(not item.get("chebi") for item in side) for side in participants)):
        return []

    def counts(side, field):
        result = Counter()
        for item in side:
            result[str(item[field]).removeprefix("CHEBI:")] += item["count"]
        return result

    expected = tuple(counts(side, "chebi") for side in participants)
    query = urlencode({"format": "json", **filters})
    try:
        entries = json.loads(online_literature_text(MCSA + "api/entries/?" + query))["results"]
    except (OSError, ValueError, KeyError, TypeError):
        return []
    if not isinstance(entries, list):
        return []
    matched = []
    for entry in entries:
        if not entry.get("is_reference_uniprot_id"):
            continue
        reaction = entry.get("reaction") or {}
        compounds = reaction.get("compounds", ())
        try:
            observed = tuple(counts((item for item in compounds if item.get("type") == role), "chebi_id")
                             for role in ("reactant", "product"))
        except (KeyError, TypeError):
            continue
        if observed == expected:
            matched.append(entry)
    return matched


def mcsa_reference_accessions(step, sync):
    codes = sorted({code for code in step.get("ec", ()) if re.fullmatch(r"(?:\d+\.){3}\d+", code)})
    if not codes:
        return []
    entries = mcsa_reaction_entries(step, sync, **{"entries.reactions.ecs.codes": ",".join(codes)})
    return list(dict.fromkeys(accession for entry in entries if entry.get("residues")
                              and UNIPROT_ID.fullmatch(accession := entry.get("reference_uniprot_id") or "")))


def mcsa_sites(seed, step, sync):
    """Import curated reference residues for the same accession and directed chemistry."""
    accession = seed["accession"]
    if not UNIPROT_ID.fullmatch(accession) or (seed.get("reference_sequence_check") or {}).get("status") \
            == "sequence_version_mismatch":
        return []
    entries = mcsa_reaction_entries(step, sync, **{"entries.proteins.sequences.uniprot_ids": accession})
    sites = {}
    for entry in entries:
        if entry.get("reference_uniprot_id") != accession:
            continue
        reaction = entry["reaction"]
        publications = [{"pmid": row.get("pubmed_id"), "doi": row.get("doi"), "title": row.get("title")}
                        for mechanism in reaction.get("mechanisms", ()) for row in mechanism.get("references", ())
                        if row.get("pubmed_id") or row.get("doi")]
        for residue in entry.get("residues", ()):
            for row in residue.get("residue_sequences", ()):
                if row.get("uniprot_id") != accession or not row.get("is_reference"):
                    continue
                position = row.get("resid")
                reference = AMINO_ACIDS.get(str(row.get("code")).upper())
                if isinstance(position, int) and 1 <= position <= len(seed["sequence"]) \
                        and seed["sequence"][position - 1] == reference:
                    sites[position] = {"position": position, "reference": reference, "mode": "prioritize",
                                       "evidence": "M-CSA 人工核验的催化位点",
                                       "evidence_url": MCSA + f"entry/{entry['mcsa_id']}/",
                                       "publications": publications}
    return list(sites.values())


def verified_site_profile(step, seed):
    sequence_hash = None
    for entry in PROFILES:
        if seed["accession"] not in entry["accessions"]:
            continue
        if "directions" in entry and not set(step.get("required_rhea_directions") or ()).intersection(entry["directions"]):
            continue
        if not (("reactants" in entry and step.get("activity_reactants") == entry["reactants"])
                or ("rhea" in entry and set(entry["rhea"]).intersection(step["rhea"]))):
            continue
        if sequence_hash is None:
            sequence_hash = hashlib.sha256(seed["sequence"].encode("ascii")).hexdigest()
        if sequence_hash == entry["sequence_sha256"]:
            return entry
    return None


def prepare_sites(step, goals, sync, *, reference_basis=None, advisory_only=False, screening_goals=None,
                  submitted_literature=None):
    selected = [metric for metric in GOAL_TERMS if metric in goals]
    if not selected:
        return None
    entries = []
    jobs = []
    for seed in step["seed_records"]:
        accession = seed["accession"]
        sequence = seed["sequence"]
        profile = verified_site_profile(step, seed)
        for metric in selected:
            sites = [
                site for site in (profile["sites"].get(metric, ()) if profile else ())
                if 1 <= site["position"] <= len(sequence) and sequence[site["position"] - 1] == site["reference"]
            ]
            if profile and step.get("required_rhea_directions") and "directions" not in profile:
                sites = [{**site, "requires_direction_check": True} for site in sites]
            positions = {site["position"] for site in sites}
            sites.extend(site for site in experimental_sites(seed, step, metric) if site["position"] not in positions)
            if metric == "kcat":
                positions.update(site["position"] for site in sites)
                sites.extend(site for site in mcsa_sites(seed, step, sync) if site["position"] not in positions)
            if advisory_only or (screening_goals is not None and metric not in screening_goals):
                sites = [{**site, "mode": "contextual", "adverse": None}
                         if site["mode"] != "contextual" or "adverse" in site
                         else site for site in sites]
            citations = list(seed.get("literature_citations", ()))
            if sync == QUERY_ONLY and accession in step.get("site_reference_accessions", ()):
                if (doi := step.get("case_literature_doi")) and not any(paper.get("doi") == doi for paper in citations):
                    citations.append({"title": doi, "doi": doi})
            indexed = {paper.get("pmid") for paper in citations}
            citations.extend({"title": f"UniProt 反应注释引用的 PubMed 记录 {pmid}", "pmid": pmid}
                             for pmid in seed.get("pubmed", ()) if pmid not in indexed)
            name = profile.get("label", seed["name"]) if profile else seed["name"]
            entry = {"seed": name, "accession": accession, "metric": metric, "sites": sites,
                     "database_papers": citations, "verified_profile": bool(profile),
                     "reference_basis": reference_basis}
            entries.append(entry)
            jobs.append((seed, profile, metric))
    with ThreadPoolExecutor(max_workers=4) as pool:
        searches = pool.map(lambda job: literature_search(*job, sync), jobs)
        for entry, search in zip(entries, searches, strict=True):
            entry["literature"] = search
    by_accession = {}
    for entry in entries:
        if screening_goals is None or entry["metric"] in screening_goals:
            by_accession.setdefault(entry["accession"], []).append(entry)
    paper_review = []
    if step.get("equation"):
        for seed in step["seed_records"]:
            if selected_entries := by_accession.get(seed["accession"]):
                if profile := verified_site_profile(step, seed):
                    seed = {**seed, "literature_names": profile.get("search_names", ())}
                paper_review.extend(verify_papers(step, seed, selected_entries, sync, submitted=submitted_literature))
        reviewed_papers = {(row["accession"], identity): row for row in paper_review for identity in paper_ids(row)}
        direct_statuses = {"verified", "site_missing", "context_insufficient"}
        for entry in entries:
            qualified, pending = [], []
            for site in entry["sites"]:
                if not site.get("requires_direction_check"):
                    qualified.append(site)
                    continue
                matching = [review for identity in paper_ids(site)
                            if (review := reviewed_papers.get((entry["accession"], identity)))]
                if any(review["status"] in direct_statuses for review in matching):
                    qualified.append(site)
                elif supplemental := next((review for review in matching
                                           if review["status"] == "direction_from_reaction_record"), None):
                    qualified.append({**site, "mode": "contextual",
                                      "direction_check": supplemental["direction_check"],
                                      "direction_evidence_rhea": supplemental["direction_evidence_rhea"]})
                else:
                    reason = next((row["status"] for row in matching), "direction_unconfirmed")
                    pending.append({**site, "review_status": reason})
            entry["sites"] = qualified
            if pending:
                entry["pending_sites"] = pending
            sites = {site["position"]: site for site in entry["sites"]}
            strength = {"contextual": 0, "prioritize": 1, "retain": 2}
            for paper in paper_review:
                if paper["accession"] != entry["accession"]:
                    continue
                for site in paper.get("verified_sites", ()):
                    if site["metric"] != entry["metric"]:
                        continue
                    incoming = {**site, "pmid": paper.get("pmid"), "doi": paper.get("doi")}
                    if advisory_only or screening_goals is not None and entry["metric"] not in screening_goals:
                        incoming["mode"] = "contextual"
                    previous = sites.get(site["position"])
                    if previous is None or strength[incoming["mode"]] > strength[previous["mode"]]:
                        sites[site["position"]] = incoming
            entry["sites"] = list(sites.values())
    for entry in entries:
        for paper in entry["literature"]["papers"]:
            paper.pop("abstract", None)
    return {"references": entries, "counts": {}, "paper_review": paper_review, "online": sync}


def recheck_literature(step, examples, screen, selected_keys, *, submitted=None):
    """Recheck selected papers against the saved reference sequences and reaction."""
    references = {seed["accession"]: seed for seed in examples}
    entries = screen["references"]
    checked = {}
    selected_rows = [row for row in screen["paper_review"] if literature_key(row) in selected_keys]
    for accession in dict.fromkeys(row["accession"] for row in selected_rows):
        if accession not in references:
            raise ValueError(f"未找到参考酶 {accession} 的已保存序列。")
        seed = references[accession]
        if profile := verified_site_profile(step, seed):
            seed = {**seed, "literature_names": profile.get("search_names", ())}
        papers = [row for row in selected_rows if row["accession"] == accession]
        citations = [paper for entry in entries if entry["accession"] == accession
                     for paper in entry["database_papers"]]
        cited_ids = {identity for citation in citations for identity in paper_ids(citation)}
        cited_keys = {literature_key(citation) for citation in citations}
        cited = [paper for paper in papers
                 if cited_ids.intersection(paper_ids(paper)) or literature_key(paper) in cited_keys]
        selected = {"sites": [], "database_papers": cited, "literature": {"papers": papers}}
        for row in verify_papers(step, seed, [selected], False if submitted else QUERY_ONLY,
                                 submitted=submitted, explicitly_selected=True):
            if submitted and row.get("provider") != "用户提交":
                continue
            identity = set(paper_ids(row))
            matches = [paper for paper in papers if literature_key(paper) == literature_key(row)
                       or identity.intersection(paper_ids(paper))]
            if len(matches) == 1:
                existing, = matches
                if not submitted and existing.get("source") and (
                    not row.get("source") or existing.get("provider") == "用户提交" and row["source"] != "公开全文"
                ):
                    row = existing
                checked[(accession, literature_key(existing))] = {**row, "rechecked": True}
    expected = {(row["accession"], literature_key(row)) for row in selected_rows}
    if not expected or checked.keys() != expected:
        raise ValueError("补充材料与当前文献记录不一致，请重新选择论文。")
    reviews = [checked.get((row["accession"], literature_key(row)), row) for row in screen["paper_review"]]
    updated_entries = []
    for entry in entries:
        accession = entry["accession"]
        sites = [site for site in entry["sites"] if (accession, site.get("supplement_key")) not in checked]
        occupied = {site["position"] for site in sites}
        for (reference, paper_key), paper in checked.items():
            if reference != accession:
                continue
            for site in paper.get("verified_sites", ()):
                if site["metric"] == entry["metric"] and site["position"] not in occupied:
                    sites.append({**site, "mode": "contextual", "pmid": paper.get("pmid"), "doi": paper.get("doi"),
                                  "supplement_key": paper_key})
                    occupied.add(site["position"])
        updated_entries.append({**entry, "sites": sites})
    return {**screen, "paper_review": reviews, "references": updated_entries}


def sites_by_reference(screen):
    sites = {}
    for entry in (screen or {}).get("references", ()):
        if entry["sites"]:
            sites.setdefault(entry["accession"], []).extend(
                {**site, "metric": entry["metric"]} for site in entry["sites"]
            )
    return sites


def site_screen_summary(step, excluded=0):
    if step["role"] == "chemical":
        return "自发反应，无需筛选"
    screen = step.get("literature_site_screen")
    if not screen:
        return "本次未执行位点筛选"
    required = set()
    advisory = set()
    structure_sites = set()
    priority_sites = set()
    for entry in screen["references"]:
        for site in entry["sites"]:
            if site["mode"] == "prioritize":
                priority_sites.add((entry["accession"], site["position"]))
                continue
            positions = required if site["mode"] == "retain" else advisory
            positions.add((entry["accession"], site["position"]))
            if entry.get("reference_basis") == "structure":
                structure_sites.add((entry["accession"], site["position"]))
    if required:
        counts = screen["counts"]
        if counts.get("matched") or counts.get("different"):
            return f"{len(required)} 个必需位点已用于复核，排除 {excluded} 条候选"
        return f"{len(required)} 个必需位点，结构复核待完成"
    if priority_sites:
        counts = screen["counts"]
        up = counts.get("priority_supported", 0)
        down = counts.get("priority_caution", 0)
        if up or down:
            return f"{len(priority_sites)} 个位点参与筛选，{up} 条获排序支持，{down} 条降低优先级"
        structure_refs = (step.get("structure_search") or {}).get("references", ())
        identifiers = {accession for accession, _ in priority_sites}
        sources = [ref["structure"]["type"] for ref in structure_refs if ref["accession"] in identifiers]
        if sources and EXPERIMENTAL_PDB not in sources:
            return f"已核验 {len(priority_sites)} 个位点，缺少参考酶实验结构，待结构复核"
        return f"{len(priority_sites)} 个位点符合筛选目标，本次暂无可计入排序的结构证据"
    if advisory:
        if screen["counts"].get("checked"):
            return f"{len(advisory)} 个文献位点用于辅助比较"
        if any(entry.get("reference_basis") == "structure" for entry in screen["references"]):
            count = len(structure_sites)
            other = len(advisory - structure_sites)
            suffix = f"，另有 {other} 个其他参考位点" if other else ""
            return f"结构参考酶核验 {count} 个位点{suffix}，供辅助参考"
        return f"{len(advisory)} 个文献位点已核对参考序列，供辅助参考"
    if articles := review_counts(screen):
        unavailable = articles.get("unavailable", 0)
        uncached = articles.get("not_cached", 0)
        read = sum(articles.values()) - unavailable - uncached - articles.get("organism_only_lead", 0)
        missing = unavailable + uncached
        if read:
            scope = f"已检查 {read} 篇文献"
            if missing:
                scope += f"，另有 {missing} 篇可补充"
            return f"{scope}。未确认符合该步的筛选位点"
        if missing:
            return f"{missing} 篇文献可补充，见文献清单"
        return "题录仅关联物种，暂无本步筛选证据"
    if any(entry["literature"]["status"] == "ok" for entry in screen["references"]):
        return "有文献线索，本次结果未保存逐篇核验记录"
    if screen["references"] and all(entry["literature"]["status"] == "not_cached" for entry in screen["references"]):
        return "本地暂无这些参考酶的文献快照或可核验位点"
    return "暂无经核验的筛选位点，详见文献检索状态"


def site_positions(sites):
    return {position for site in sites for position in range(max(1, site["position"] - 3), site["position"] + 4)}


def compare_sites(reference, candidate, alignment, sites):
    mapping = alignment.get("mapped_positions", {})
    well_aligned = passes_homology(alignment)
    details = []
    for site in sites:
        position = site["position"]
        mapped = mapping.get(position)
        anchors = sum(
            reference[index - 1] == candidate[mapping[index] - 1]
            for index in range(max(1, position - 3), min(len(reference), position + 3) + 1)
            if index != position and index in mapping
        )
        residue = candidate[mapped - 1] if mapped is not None else None
        if not well_aligned or anchors < 2 or residue is None:
            status = "unresolved"
        elif residue == site["reference"]:
            status = "matched"
        elif site["mode"] == "retain":
            status = "different"
        elif residue == site.get("adverse"):
            status = "caution"
        else:
            status = "uncharacterized"
        details.append({**site, "candidate_position": mapped, "candidate_residue": residue, "status": status})
    return details


def annotate_sequence_sites(row, seed, alignment, sites):
    details = compare_sites(seed["sequence"], row["sequence"], alignment, sites)
    row["residue_screen"] = {
        "seed_accession": seed["accession"], "sites": details,
        "sequence_disagreement": any(site["status"] == "different" for site in details),
    }


def assign_sequence_sites(row, references, rules):
    """Use the best sequence-compatible reference before the three-dimensional review."""
    if not rules:
        return
    length = len(row["sequence"])
    comparable = {ref["accession"]: ref for ref in references
                  if min(length, len(ref["sequence"])) >= 0.75 * max(length, len(ref["sequence"]))}
    if not comparable:
        return
    alignment = align_to_seeds(row["sequence"], comparable.values(),
                               {key: site_positions(rules.get(key, ())) for key in comparable})
    accession = alignment["seed_accession"]
    if passes_homology(alignment) and (sites := rules.get(accession)):
        annotate_sequence_sites(row, comparable[accession], alignment, sites)


def site_review_blocker(row, screen, search):
    alignment = screen.get("structure_alignment")
    if not alignment:
        status = search.get("status")
        if status in {"aligner_unavailable", "no_reference_structure"}:
            return status
        if row.get("structure_status") == "no_structure":
            return "no_structure"
        if row.get("structure_status") == "reference":
            return "same_reference"
        if not any(ref["accession"] == screen["seed_accession"] for ref in search.get("references", ())):
            return "no_reference_structure"
        return "alignment_failed"
    if alignment["reference_structure"]["type"] != EXPERIMENTAL_PDB:
        return "predicted_reference"
    if alignment.get("template_dependent"):
        return "template_dependent"
    if alignment["shared_template"]:
        return "shared_template"
    if not alignment["eligible"]:
        return "below_threshold"
    return None


def review_structure_sites(row, search):
    screen = row["residue_screen"]
    mapping = screen.pop("coordinate_mapping", {})
    blocker = site_review_blocker(row, screen, search)
    for site in screen["sites"]:
        position = site["position"]
        pair = mapping.get(position)
        equivalent = pair["candidate_position"] if pair else None
        residue = row["sequence"][equivalent - 1] if equivalent is not None else None
        anchors = sum(
            near["close"] for index in site_positions([site]) - {position}
            if (near := mapping.get(index)) is not None
        )
        reason = blocker
        if not reason and pair is None:
            reason = "unmapped_site"
        elif not reason and (not pair["close"] or anchors < 2):
            reason = "weak_local_fit"
        if reason:
            status = "pending"
        elif residue == site["reference"]:
            status = "matched"
        elif site["mode"] == "retain":
            status = "different"
        elif residue == site.get("adverse"):
            status = "caution"
        else:
            status = "uncharacterized"
        site["structure"] = {
            "status": status, "reason": reason,
            "candidate_position": equivalent, "candidate_residue": residue,
            "ca_within_5_A": pair["close"] if pair else None, "close_neighbors": anchors,
        }
        if pair and "candidate_plddt" in pair:
            site["structure"]["candidate_plddt"] = pair["candidate_plddt"]
    counts = Counter(site["structure"]["status"] for site in screen["sites"])
    required = {site["structure"]["status"] for site in screen["sites"] if site["mode"] == "retain"}
    if not required:
        outcome = "pending" if screen.get("requires_sites") else "advisory"
        if any(site["mode"] == "prioritize" for site in screen["sites"]):
            outcome = "priority_review"
    elif "different" in required:
        outcome = "different"
    elif "pending" in required:
        outcome = "pending"
    else:
        outcome = "matched"
    screen.update(
        review=outcome, matched=counts["matched"], cautions=counts["caution"],
        direct_evidence_exception=outcome in {"different", "pending"} and row["evidence"] == "A",
    )


def site_ranking_signals(row):
    """Use at most one experimentally supported structural signal per selected metric."""
    signals = {}
    for site in row.get("residue_screen", {}).get("sites", ()):
        if site["mode"] != "prioritize" or row.get("taxonomy_id") not in SITE_PRIORITY_TAXA:
            continue
        metric = site["metric"]
        status = site.get("structure", {}).get("status")
        if status == "caution" and row["evidence"] != "A":
            signals[metric] = -1
        elif status == "matched":
            signals.setdefault(metric, 1)
    return signals


def record_site_review(counts, row):
    screen = row["residue_screen"]
    counts["checked"] += 1
    counts[screen["review"]] += 1
    if screen["direct_evidence_exception"]:
        counts["direct_evidence_exception"] += 1
    signals = site_ranking_signals(row).values()
    if 1 in signals:
        counts["priority_supported"] += 1
    if -1 in signals:
        counts["priority_caution"] += 1


def residue_gate_priority(row):
    if row["evidence"] == "A":
        return 0
    return {"pending": 1, "different": 2}.get(row.get("residue_screen", {}).get("review"), 0)


def residue_priority(row):
    counts = Counter(site.get("structure", {}).get("status")
                     for site in row.get("residue_screen", {}).get("sites", ())
                     if site["mode"] in {"retain", "prioritize"})
    return counts["caution"], -counts["matched"]


def residue_label(site):
    position = site.get("candidate_position")
    return f"{site['candidate_residue']}{position}" if position is not None else "未定位"


def structure_site_label(site):
    structure = site["structure"]
    description = SITE_REVIEW_LABELS[structure["status"]]
    if reason := structure["reason"]:
        description += f" · {SITE_REVIEW_REASONS[reason]}"
    return description
