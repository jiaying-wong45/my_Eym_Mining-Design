"""Check the accessible text of papers returned by the site literature search."""

import hashlib
import json
import re
from collections import Counter
from functools import lru_cache
from html import unescape
from html.parser import HTMLParser
from io import BytesIO
from urllib.parse import quote, urlencode, urlsplit
from xml.etree import ElementTree
from zipfile import BadZipFile, ZipFile

from .reactions import ALIASES, COMMON_SEARCH_PARTICIPANTS, equation_parts
from .sources import EPMC, QUERY_ONLY, RAW, digest, fetch

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EFETCH = EUTILS + "efetch.fcgi?"
PMC_ID_CONVERTER = "https://pmc.ncbi.nlm.nih.gov/tools/idconv/api/v1/articles/?"
OPENAIRE = "https://api.openaire.eu/graph/v4/research-products?"
SEMANTIC_SCHOLAR = "https://api.semanticscholar.org/graph/v1/paper/DOI:"
PATENT_URL = "https://patents.google.com/patent/{number}/en"
MISSING_TEXT = {"unavailable", "not_cached"}
SUBMISSION_LIMIT = 150_000
AMINO_ACIDS = dict(zip(
    "ala cys asp glu phe gly his ile lys leu met asn pro gln arg ser thr val trp tyr".split(),
    "ACDEFGHIKLMNPQRSTVWY", strict=True,
))
SITE = re.compile(r"\b(" + "|".join(AMINO_ACIDS) + r")[\s-]*(\d{1,5})\b", re.I)
VARIANT = re.compile(r"\b([ACDEFGHIKLMNPQRSTVWY])(\d{1,5})([ACDEFGHIKLMNPQRSTVWY])\b")
TESTED_VARIANT = re.compile(r"\b(?:mutants?|variants?|mutations?|substitutions?|mutagenesis)\b", re.I)
AMBIGUOUS_VARIANT = re.compile(
    r"\b(?:double|triple|combined|multiple|truncated|chimera|isoform|predicted|suggested|may|might|could|not|"
    r"unlike|whereas|while|but)\b", re.I,
)
LOSS_OF_ACTIVITY = re.compile(
    r"\b(?:abolished|eliminated|completely lost)\s+(?:all\s+|the\s+)?"
    r"(?:(?:catalytic|enzymatic|enzyme)\s+)?activity\b|\b(?:had|showed|exhibited|retained)\s+no detectable activity\b",
    re.I,
)
EXPERIMENTAL_OUTCOMES = {
    "kcat": re.compile(r"\b(?:reduced|decreased|increased|improved|impaired)\s+(?:the\s+)?"
                       r"(?:(?:catalytic|enzymatic|enzyme)\s+)?(?:activity|turnover|kcat)\b", re.I),
    "tm": re.compile(r"\b(?:reduced|decreased|increased|improved)\s+(?:the\s+)?"
                     r"(?:thermostability|thermal stability|melting temperature)\b", re.I),
    "solubility": re.compile(r"\b(?:reduced|decreased|increased|improved)\s+(?:the\s+)?"
                             r"(?:solubility|soluble expression)\b", re.I),
}
CONVERSION = re.compile(r"\b(?:convert\w*|conversion|cataly[sz]\w*|oxidi[sz]\w*|oxidation|reduc\w*|"
                        r"hydroly[sz]\w*|hydrolysis|deamin\w*|transform\w*)\b", re.I)
FORMATION = re.compile(r"\b(?:produc\w*|form(?:s|ed|ation|ing)?|generat\w*|yield\w*|synthesi[sz]\w*|synthesis)\b", re.I)
UNCONFIRMED = re.compile(r"\b(?:not|no|never|cannot|fail(?:ed|s)?|unable|hypothetical|hypothesized|"
                         r"predicted|expected|proposed|may|might|would|previously|known to|has been reported)\b", re.I)
TEXT_DIRECTIONS = {
    "verified": "已有经核验的方向证据",
    "site_missing": "符合本步方向",
    "context_insufficient": "符合本步方向",
    "direction_from_reaction_record": "摘要与反应记录共同支持本步方向",
    "opposite_direction": "与本步相反",
    "direction_unconfirmed": "方向未确认",
}
REVIEW_LABELS = {
    "verified": "已有关联到该酶和反应的实验位点依据",
    "reference_missing": "可查文本中未确认对应参考酶",
    "reaction_missing": "可查文本中未找到本步的目标底物及产物",
    "direction_unconfirmed": "文本提及目标底物和产物，未确认本步转化方向",
    "opposite_direction": "文本描述的是与本步相反的转化方向",
    "site_missing": "可查文本中未找到与参考序列吻合的残基编号",
    "context_insufficient": "可查文本中有相符残基编号，位点的实验作用仍待核验",
    "direction_from_reaction_record": "摘要省略一个产物，已用关联的反应记录补核",
    "unavailable": "未取得可核验的摘要或正文",
    "not_cached": "本次记录缺少本地文献文本",
    "organism_only_lead": "题录仅关联物种，尚无本步参考酶或反应的证据",
}


def paper_ids(row):
    return tuple((kind, value) for kind, pattern in (
        ("pmid", r"\d+"), ("doi", r"10\.\d{4,9}/[^\s\"\\]+"),
    ) if re.fullmatch(pattern, value := str(row.get(kind) or "").strip().casefold()))


@lru_cache(maxsize=24)
def online_literature_text(url):
    from .compatibility.inputs import pull_interactive

    body, _ = pull_interactive(url, "application/json, application/xml, text/xml, text/html")
    if len(body) > 10_000_000:
        raise ValueError("Literature response exceeds the single-record size limit.")
    return body.decode("utf-8-sig")


def read_snapshot(filename, url, sync):
    path = RAW / filename
    try:
        if sync and sync != QUERY_ONLY:
            fetch(filename, [url], "Public literature text and metadata; applicable article terms apply", timeout=15)
        meta = json.loads(path.with_name(path.name + ".meta.json").read_text(encoding="utf-8"))
        if (meta.get("requested_url") == url and path.stat().st_size <= 10_000_000
                and meta.get("sha256") == digest(path)):
            return path.read_text(encoding="utf-8")
    except (OSError, ValueError, AttributeError):
        pass
    if sync == QUERY_ONLY:
        try:
            return online_literature_text(url)
        except (OSError, ValueError):
            pass
    return None


def europe_pmc_records(query, sync):
    key = hashlib.sha256(query.encode("utf-8")).hexdigest()[:20]
    url = EPMC + "search?" + urlencode({
        "query": query, "format": "json", "resultType": "core", "pageSize": 40,
    })
    if content := read_snapshot(f"site_review_{key}.json", url, sync):
        try:
            rows = json.loads(content).get("resultList", {}).get("result", [])
            if isinstance(rows, list):
                return [{**row, "abstract_provider": "Europe PMC"} for row in rows if isinstance(row, dict)]
        except (ValueError, AttributeError):
            pass
    return []


def article_records(identifiers, sync):
    records = {}
    if sync == QUERY_ONLY:
        pmids = {value for kind, value in identifiers if kind == "pmid"}
        for row in pubmed_records(pmids, sync, include_metadata=True).values():
            for identity in paper_ids(row):
                records[identity] = row
        dois = {value for kind, value in set(identifiers) - records.keys() if kind == "doi"}
        records.update(pubmed_doi_records(dois, sync))
    # A single article can appear under both identifiers or several search goals.
    identifiers = sorted(set(identifiers) - records.keys()) if sync == QUERY_ONLY else sorted(identifiers)
    for start in range(0, len(identifiers), 20):
        batch = identifiers[start:start + 20]
        query = " OR ".join(
            f"(EXT_ID:{value} AND SRC:MED)" if kind == "pmid" else f'DOI:"{value}"'
            for kind, value in batch
        )
        for row in europe_pmc_records(query, sync):
            for identifier in paper_ids(row):
                if identifier not in records or row.get("abstractText"):
                    records[identifier] = row
    missing = {value for kind, value in set(identifiers) | records.keys() if kind == "pmid"
               and not records.get((kind, value), {}).get("abstractText")}
    for pmid, fallback in pubmed_records(missing, sync, include_metadata=True).items():
        record = records.get(("pmid", pmid), {})
        merged = {**record, **fallback}
        for identifier in paper_ids(merged):
            records[identifier] = merged
    if sync != QUERY_ONLY:
        unresolved_dois = {value for kind, value in identifiers if kind == "doi"
                           and not any(records.get((kind, value), {}).get(field)
                                       for field in ("abstractText", "pmid", "pmcid"))}
        for key, row in pubmed_doi_records(unresolved_dois, sync).items():
            records[key] = {**records.get(key, {}), **row}
    return records


def pubmed_doi_records(dois, sync):
    matches = {}
    unresolved_dois = sorted(dois)
    for start in range(0, len(unresolved_dois), 20):
        batch = unresolved_dois[start:start + 20]
        terms = [f'"{doi}"[AID]' for doi in batch]
        for row in pubmed_search_records(terms, "dois", sync):
            doi = dict(paper_ids(row)).get("doi")
            if doi in batch:
                matches["doi", doi] = row
    return matches


def pubmed_records(pmids, sync, *, include_metadata=False):
    if not pmids:
        return {}
    query = urlencode({"db": "pubmed", "id": ",".join(sorted(pmids)), "retmode": "xml"})
    key = hashlib.sha256(query.encode()).hexdigest()[:20]
    root = read_xml(f"site_review_pubmed_{key}.xml", EFETCH + query, sync)
    records = {}
    if root is not None:
        for row in root.findall("PubmedArticle"):
            citation = row.find("MedlineCitation")
            if citation is None:
                continue
            pmid = citation.findtext("PMID")
            if pmid not in pmids:
                continue
            abstract = "\n".join("".join(node.itertext()) for node in
                                 citation.findall("Article/Abstract/AbstractText"))
            if abstract.strip() or include_metadata:
                records[pmid] = {"pmid": pmid, "abstractText": abstract, "abstract_provider": "PubMed"}
                if (title := citation.find("Article/ArticleTitle")) is not None:
                    records[pmid]["title"] = "".join(title.itertext())
                for article_id in row.findall("PubmedData/ArticleIdList/ArticleId"):
                    if article_id.get("IdType") == "doi" and article_id.text:
                        records[pmid]["doi"] = article_id.text
                    elif article_id.get("IdType") == "pmc" and re.fullmatch(r"PMC\d+", article_id.text or ""):
                        records[pmid]["pmcid"] = article_id.text
    return records


def read_xml(filename, url, sync):
    if content := read_snapshot(filename, url, sync):
        try:
            return ElementTree.fromstring(content)
        except ElementTree.ParseError:
            pass
    return None


def pmc_links(identifiers, sync):
    links = {}
    for kind in ("doi", "pmid"):
        values = sorted(value for source, value in identifiers if source == kind and "," not in value)
        for start in range(0, len(values), 30):
            batch = values[start:start + 30]
            params = urlencode({"ids": ",".join(batch), "idtype": kind, "format": "json", "tool": "enzyme_miner"})
            key = hashlib.sha256(params.encode()).hexdigest()[:20]
            if not (content := read_snapshot(f"site_review_pmc_links_{key}.json", PMC_ID_CONVERTER + params, sync)):
                continue
            try:
                rows = json.loads(content).get("records")
            except (ValueError, AttributeError):
                continue
            if not isinstance(rows, list):
                continue
            for row in rows:
                if not isinstance(row, dict):
                    continue
                pmcid = str(row.get("pmcid") or "")
                returned = dict(paper_ids(row)).get(kind)
                if returned in batch and re.fullmatch(r"PMC\d+", pmcid):
                    links[kind, returned] = pmcid
    return links


def open_article(record, sync):
    pmcid = record.get("pmcid", "")
    if not re.fullmatch(r"PMC\d+", pmcid or ""):
        return "", ""
    sources = []
    if record.get("isOpenAccess") == "Y" and sync != QUERY_ONLY:
        sources.append((f"site_review_{pmcid}.xml", EPMC + f"{pmcid}/fullTextXML", "Europe PMC"))
    query = urlencode({"db": "pmc", "id": pmcid[3:], "retmode": "xml"})
    sources.append((f"site_review_{pmcid}_ncbi.xml", EFETCH + query, "PubMed Central"))
    if record.get("isOpenAccess") != "Y" or sync == QUERY_ONLY:
        sources.append((f"site_review_{pmcid}.xml", EPMC + f"{pmcid}/fullTextXML", "Europe PMC"))
    for filename, url, provider in sources:
        root = read_xml(filename, url, sync)
        if root is None:
            continue
        articles = [root] if root.tag == "article" else root.findall("article")
        for article in articles:
            identifiers = {node.text for node in article.findall("front/article-meta/article-id")
                           if node.get("pub-id-type") in {"pmc", "pmcid"}}
            if identifiers.isdisjoint({pmcid, pmcid[3:]}):
                continue
            if (body := article.find("body")) is not None:
                result = "\n".join("".join(node.itertext()) for tag in ("p", "table-wrap") for node in body.iter(tag))
                if result.strip():
                    return result, provider
    return "", ""


@lru_cache(maxsize=16)
def public_supplements(pmcid):
    """Read text-bearing attachments from the linked Europe PMC article in memory."""
    from .compatibility.inputs import pull_interactive

    url = EPMC + f"{pmcid}/supplementaryFiles"
    try:
        body, _ = pull_interactive(url, "application/zip", max_bytes=10_000_000)
        with ZipFile(BytesIO(body)) as archive:
            result = []
            for item in archive.infolist():
                if item.is_dir() or item.file_size > 500_000 or len(result) >= 8:
                    continue
                extension = item.filename.rsplit(".", 1)[-1].casefold()
                if extension not in {"txt", "csv", "tsv", "xml"}:
                    continue
                data = archive.read(item)
                if extension == "xml":
                    text = "\n".join(" ".join(node.itertext()) for node in ElementTree.fromstring(data).iter()
                                     if node.tag in {"p", "table-wrap", "tr"})
                else:
                    text = data.decode("utf-8-sig", errors="replace")
                if text.strip():
                    result.append((item.filename, text))
            return tuple(result)
    except (OSError, ValueError, BadZipFile, ElementTree.ParseError, NotImplementedError, RuntimeError):
        return ()


def openalex_text(doi, sync):
    if not doi:
        return ""
    identifier = f"https://doi.org/{doi}"
    key = hashlib.sha256(doi.encode()).hexdigest()[:20]
    work_url = "https://api.openalex.org/works/" + quote(identifier, safe=":/")
    url = work_url + "?select=doi,abstract_inverted_index"
    if not (content := read_snapshot(f"site_review_openalex_{key}.json", url, sync)):
        return ""
    try:
        record = json.loads(content)
    except ValueError:
        return ""
    if not isinstance(record, dict):
        return ""
    index = record.get("abstract_inverted_index")
    if not isinstance(index, dict) or not index:
        return ""
    resolved = str(record.get("doi") or "").casefold()
    if resolved != identifier and not matching_doi_alias(doi, resolved, work_url, key, sync):
        return ""
    words = {}
    for word, positions in index.items():
        if not word.strip() or not isinstance(positions, list):
            return ""
        for position in positions:
            if type(position) is not int or not 0 <= position < 25_000 or position in words:
                return ""
            words[position] = word
    if len(words) != max(words, default=-1) + 1:
        return ""
    return " ".join(words[position] for position in range(len(words)))


def searchable(text):
    return " ".join(re.sub(r"[\W_]+", " ", text.casefold()).split())


def title_key(title):
    return searchable(unescape(re.sub(r"<[^>]+>", " ", title or "")))


def semantic_scholar_record(doi, title, sync):
    if not doi:
        return {}
    key = hashlib.sha256(doi.encode()).hexdigest()[:20]
    url = SEMANTIC_SCHOLAR + quote(doi, safe="/") + "?fields=externalIds,title,abstract,openAccessPdf"
    content = read_snapshot(f"site_review_semantic_scholar_{key}.json", url, sync)
    if not content:
        return {}
    try:
        record = json.loads(content)
        if str((record.get("externalIds") or {}).get("DOI", "")).casefold() != doi:
            return {}
        indexed_title = record.get("title")
        if isinstance(indexed_title, str) and title not in ("", doi) and title_key(indexed_title) != title_key(title):
            return {}
        return record
    except (ValueError, AttributeError):
        return {}


def organism_only_lead(title, seed, sides):
    text = f" {title_key(title)} "
    organism = searchable(" ".join((seed.get("organism") or "").split()[:2]))
    if not organism or f" {organism} " not in text:
        return False
    if re.search(r"\b(?:\w+ases?|enzym\w*|mutagenesis|mutations?|kinetics|activity|substrate|protein)\b", text):
        return False
    name = seed.get("name") or ""
    names = [seed["accession"], name, *seed.get("gene_names", ())]
    anchors = {searchable(name) for name in names if name}
    anchors |= {word for word in searchable(name).split()
                if len(word) >= 4 and word not in organism.split()}
    anchors.update(term for side in sides for group in side for term in group if term)
    return not any(f" {anchor} " in text for anchor in anchors if anchor)


def openaire_texts(papers, sync):
    titles = {}
    for paper in papers:
        doi = dict(paper_ids(paper)).get("doi")
        if doi and not any(delimiter in doi for delimiter in ",|"):
            title = paper.get("title")
            expected = title_key(title) if title not in {doi, paper.get("pmid")} else ""
            titles.setdefault(doi, set()).add(expected)
    texts = {}
    dois = sorted(titles)
    for start in range(0, len(dois), 10):
        batch = dois[start:start + 10]
        params = urlencode({"filter": "ids.doi:" + "|".join(batch),
                            "select": "pids,mainTitle,descriptions", "page_size": 20})
        key = hashlib.sha256(params.encode()).hexdigest()[:20]
        if not (content := read_snapshot(f"site_review_openaire_{key}.json", OPENAIRE + params, sync)):
            continue
        try:
            rows = json.loads(content).get("results")
        except (ValueError, AttributeError):
            continue
        if not isinstance(rows, list):
            continue
        for row in rows:
            if not isinstance(row, dict) or not isinstance(row.get("mainTitle"), str):
                continue
            title = title_key(row["mainTitle"])
            identifiers, descriptions = row.get("pids"), row.get("descriptions")
            if not title or not isinstance(identifiers, list) or not isinstance(descriptions, list):
                continue
            text = max((description.strip() for description in descriptions
                        if isinstance(description, str)
                        and (normalized := title_key(description)) and normalized != title), key=len, default="")
            if not text:
                continue
            for identifier in identifiers:
                if not isinstance(identifier, dict) or identifier.get("scheme") != "doi":
                    continue
                doi = str(identifier.get("value") or "").casefold()
                if doi in batch:
                    for expected in titles[doi].intersection({"", title}):
                        texts.setdefault((doi, expected), text)
    return texts


def literature_key(paper):
    ids = dict(paper_ids(paper))
    if doi := ids.get("doi"):
        return f"doi:{doi}"
    if pmid := ids.get("pmid"):
        return f"pmid:{pmid}"
    return "title:" + hashlib.sha256(title_key(paper.get("title")).encode()).hexdigest()


def pending_literature(steps, *, allow_resubmission=False):
    papers = {}
    for step in steps:
        for row in (step.get("literature_site_screen") or {}).get("paper_review", ()):
            incomplete_submission = (allow_resubmission and row["status"] != "verified" and
                                     (row.get("provider") == "用户提交" or row.get("source") == "期刊摘要"))
            if row["status"] not in MISSING_TEXT and not incomplete_submission:
                continue
            key = literature_key(row)
            entry = papers.setdefault(key, {**row, "key": key, "steps": [], "references": []})
            if step["label"] not in entry["steps"]:
                entry["steps"].append(step["label"])
            if row["accession"] not in entry["references"]:
                entry["references"].append(row["accession"])
    return list(papers.values())


def validate_literature_text(paper, text):
    text = text.strip()
    if not 80 <= len(text) <= SUBMISSION_LIMIT:
        raise ValueError("请提交包含摘要或正文段落的材料，文本限 150,000 字符。")
    heading = title_key(text[:12_000]).replace(" ", "")
    title = title_key(paper.get("title")).replace(" ", "")
    doi = dict(paper_ids(paper)).get("doi")
    has_doi = doi and re.search(r"(?<![\w.])" + re.escape(doi) + r"(?![\w/-])", text[:12_000], re.I)
    if not (has_doi or (len(title) >= 15 and title in heading)):
        raise ValueError("材料开头须包含这篇文献的标题或 DOI，便于核对原篇。")
    if len(title_key(text).replace(" ", "").replace(title, "", 1)) < 55:
        raise ValueError("请补充摘要或正文段落，题录本身不够核验。")
    return text


class PatentMetadata(HTMLParser):
    def __init__(self):
        super().__init__()
        self.fields = {}

    def handle_starttag(self, tag, attrs):
        if tag == "meta":
            attributes = dict(attrs)
            name = (attributes.get("name") or "").casefold()
            if name in {"citation_patent_number", "dc.title", "dc.description"} and attributes.get("content"):
                self.fields[name] = attributes["content"].strip()


def patent_document(number, sync):
    url = PATENT_URL.format(number=number)
    if not (page := read_snapshot(f"site_review_patent_{number}.html", url, sync)):
        return None
    metadata = PatentMetadata()
    metadata.feed(page)
    fields = metadata.fields
    indexed = re.sub(r"[-:\s]", "", fields.get("citation_patent_number", "")).upper()
    if indexed not in {number, number.removesuffix("A")}:
        return None
    if not fields.get("dc.title") or not fields.get("dc.description"):
        return None
    return fields["dc.title"], fields["dc.description"]


def patent_notice(paper):
    if paper.get("type") != "journal-article" or paper.get("pmid"):
        return None
    match = re.match(r"^\s*(?:US\s*)?(\d{7,8}|\d{1,2}(?:,\d{3}){2})\s+(.+)", paper.get("title") or "", re.I)
    if match and len((title := title_key(match[2])).split()) >= 5:
        return f"US{match[1].replace(',', '')}A", title
    return None


def crossref_by_doi(doi, sync):
    key = hashlib.sha256(doi.encode()).hexdigest()[:20]
    url = "https://api.crossref.org/works/" + quote(doi, safe="/")
    if content := read_snapshot(f"site_review_doi_crossref_{key}.json", url, sync):
        try:
            record = json.loads(content)["message"]
            if str(record.get("DOI") or "").casefold() == doi:
                return record
        except (ValueError, KeyError, TypeError, AttributeError):
            pass
    return {}


class JStageArticle(HTMLParser):
    def __init__(self):
        super().__init__()
        self.fields = {}
        self.abstract = []
        self.abstract_depth = 0

    def handle_starttag(self, tag, attrs):
        attributes = dict(attrs)
        if tag == "meta" and (name := attributes.get("name")):
            self.fields[name.casefold()] = attributes.get("content") or ""
        if tag == "div":
            if attributes.get("id") == "article-overiew-abstract-wrap":
                self.abstract_depth = 1
            elif self.abstract_depth:
                self.abstract_depth += 1

    def handle_endtag(self, tag):
        if tag == "div" and self.abstract_depth:
            self.abstract_depth -= 1

    def handle_data(self, data):
        if self.abstract_depth and data.strip():
            self.abstract.append(data.strip())


def jstage_text(doi, record, sync):
    """Retrieve the publisher copy only after the landing page confirms the requested DOI."""
    if sync != QUERY_ONLY:
        return "", ""
    try:
        locator = (record.get("resource") or {}).get("primary") or {}
        location = urlsplit(locator.get("URL") or "")
    except (AttributeError, TypeError, ValueError):
        return "", ""
    if location.scheme not in {"http", "https"} or location.netloc not in {"jstage.jst.go.jp", "www.jstage.jst.go.jp"}:
        return "", ""
    match = re.fullmatch(r"(/article/[A-Za-z0-9._-]+/[A-Za-z0-9._-]+/[A-Za-z0-9._-]+/[A-Za-z0-9._-]+)/_article"
                         r"(?:/-char/[a-z]{2})?/?", location.path)
    if match is None:
        return "", ""
    base = "https://www.jstage.jst.go.jp" + match[1]
    key = hashlib.sha256(doi.encode()).hexdigest()[:20]
    page = read_snapshot(f"site_review_jstage_{key}.html", base + "/_article/-char/en", sync)
    if not page:
        return "", ""
    article = JStageArticle()
    article.feed(page)
    if article.fields.get("citation_doi", "").strip().casefold() != doi:
        return "", ""
    if article.fields.get("citation_pdf_url") or "citation_fulltext_world_readable" in article.fields:
        from .compatibility.inputs import pull

        for suffix in ("/_pdf/-char/en", "/_pdf"):
            try:
                data, _ = pull(base + suffix, "application/pdf", timeout=16, retry_delays=(0,),
                               max_bytes=10 * 1024 * 1024)
                if not data.startswith(b"%PDF"):
                    continue
                from pypdf import PdfReader

                pdf = PdfReader(BytesIO(data))
                if len(pdf.pages) <= 60:
                    body = "\n".join(page.extract_text() or "" for page in pdf.pages).strip()
                    if len(body) >= 200:
                        return body[:SUBMISSION_LIMIT], "公开全文"
            except Exception:
                continue
    abstract = " ".join(article.abstract) or article.fields.get("abstract", "").strip()
    return (abstract, "期刊摘要") if len(abstract) >= 80 else ("", "")


def crossref_by_title(title, sync):
    if not title:
        return {}
    query = urlencode({"query.title": title, "rows": 8, "select": "DOI,title,abstract"})
    key = hashlib.sha256(query.encode()).hexdigest()[:20]
    url = "https://api.crossref.org/works?" + query
    if not (content := read_snapshot(f"site_review_crossref_title_{key}.json", url, sync)):
        return {}
    try:
        exact = {}
        for item in json.loads(content)["message"]["items"]:
            if item.get("title") and title_key(item["title"][0]) == title:
                if doi := dict(paper_ids({"doi": item.get("DOI")})).get("doi"):
                    exact[doi] = {"doi": doi, "title": item["title"][0], "abstractText": item.get("abstract"),
                                  "abstract_provider": "Crossref"}
        if len(exact) == 1:
            return next(iter(exact.values()))
    except (ValueError, KeyError, TypeError, AttributeError):
        pass
    return {}


def matching_doi_alias(doi, resolved, work_url, key, sync):
    alias = resolved.removeprefix("https://doi.org/")
    if not paper_ids({"doi": alias}) or alias == resolved:
        return False
    openalex_url = work_url + "?select=doi,title,biblio,publication_year"
    source = crossref_by_doi(doi, sync)
    alternate = read_snapshot(f"site_review_doi_openalex_{key}.json", openalex_url, sync)
    if not source or not alternate:
        return False
    try:
        indexed = json.loads(alternate)
        title = title_key(source["title"][0]).replace(" ", "")
        pages = re.fullmatch(r"\s*([0-9]+)\s*[-–]\s*([0-9]+)\s*", source["page"])
        bibliography = indexed["biblio"]
        return bool(
            title and pages and source["DOI"].casefold() == doi and indexed["doi"].casefold() == resolved
            and title == title_key(indexed["title"]).replace(" ", "")
            and source["issued"]["date-parts"][0][0] == indexed["publication_year"]
            and source["volume"] == bibliography["volume"]
            and pages.groups() == (bibliography["first_page"], bibliography["last_page"])
        )
    except (ValueError, KeyError, IndexError, TypeError, AttributeError):
        return False


def title_records(papers, sync):
    titles = sorted({title_key(paper.get("title")) for paper in papers} - {""})
    by_title = {}
    for start in range(0, len(titles), 6):
        batch = titles[start:start + 6]
        query = " OR ".join(f'TITLE:"{title}"' for title in batch)
        for row in europe_pmc_records(query, sync):
            if (key := title_key(row.get("title"))) in batch:
                by_title.setdefault(key, []).append(row)
        # An earlier isolated title search may have succeeded when a batch did not.
        if len(batch) > 1:
            for title in batch:
                if not by_title.get(title):
                    by_title[title] = [row for row in europe_pmc_records(f'TITLE:"{title}"', False)
                                       if title_key(row.get("title")) == title]
        missing = [title for title in batch if not any(row.get("abstractText") or row.get("pmcid")
                                                       for row in by_title.get(title, ()))]
        for row in pubmed_titles(missing, sync):
            if (key := title_key(row.get("title"))) in missing:
                by_title.setdefault(key, []).append(row)
    recovered = {}
    for paper in papers:
        key = title_key(paper.get("title"))
        known = dict(paper_ids(paper))
        matches = [row for row in by_title.get(key, ()) if paper_ids(row) and all(
            dict(paper_ids(row)).get(kind, value) == value for kind, value in known.items()
        )]
        if confirmed := [row for row in matches if set(paper_ids(row)).intersection(known.items())]:
            matches = confirmed
        if not matches:
            if not known and (row := crossref_by_title(key, sync)):
                recovered["title", key] = row
            continue
        identities = {kind: {value for row in matches for source, value in paper_ids(row) if source == kind}
                      for kind in ("pmid", "doi")}
        if any(len(values) > 1 for values in identities.values()):
            continue
        row = max(matches, key=lambda item: (bool(item.get("abstractText")), bool(item.get("pmcid"))))
        if len(matches) > 1 and not all(set(paper_ids(row)).intersection(paper_ids(other)) for other in matches):
            continue
        recovered[next(iter(paper_ids(paper)), ("title", key))] = row
    return recovered


def pubmed_titles(titles, sync):
    if not titles:
        return []
    terms = []
    for title in titles:
        # PubMed's phrase index does not cover every complete article title.
        words = sorted(set(title.split()), key=lambda word: (-len(word), word))[:5]
        terms.append("(" + " AND ".join(f'"{word}"[Title]' for word in words) + ")")
    return pubmed_search_records(terms, "titles", sync)


def pubmed_search_records(terms, index, sync):
    params = urlencode({"db": "pubmed", "term": " OR ".join(terms), "retmode": "json", "retmax": 40})
    key = hashlib.sha256(params.encode()).hexdigest()[:20]
    content = read_snapshot(f"site_review_pubmed_{index}_{key}.json", EUTILS + "esearch.fcgi?" + params, sync)
    if not content:
        return []
    try:
        ids = json.loads(content).get("esearchresult", {}).get("idlist", [])
        if not isinstance(ids, list):
            return []
        return list(pubmed_records({pmid for pmid in ids if isinstance(pmid, str) and pmid.isdigit()}, sync,
                                   include_metadata=True).values())
    except (ValueError, AttributeError):
        return []


def reaction_terms(step):
    auxiliary = COMMON_SEARCH_PARTICIPANTS | {
        "water", "hydrogen peroxide", "ammonia", "ammonium", "nh3", "nh4(+)", "chebi:28938", "chebi:16134",
    }
    for equation in (step.get("input_equation"), step.get("equation"), step.get("kegg_equation")):
        if not equation:
            continue
        try:
            left, _, right = equation_parts(equation)
        except ValueError:
            continue
        terms = [{name for _, name in side if name not in auxiliary and searchable(name)} for side in (left, right)]
        if all(terms) and not any(name.startswith("chebi:") for side in terms for name in side):
            return tuple(
                [{searchable(term)} | {searchable(alias) for alias, name in ALIASES.items() if name == term}
                 for term in sorted(side)]
                for side in terms
            )
    return []


def has_participants(text, groups, opposing=()):
    other_matches = [
        match.span() for group in opposing for term in group if term
        for match in re.finditer(rf"(?<!\w){re.escape(term)}(?!\w)", text)
    ]
    return all(any(
        not any(start <= match.start() and match.end() <= end and end - start > len(term)
                for start, end in other_matches)
        for term in group if term
        for match in re.finditer(rf"(?<!\w){re.escape(term)}(?!\w)", text)
    ) for group in groups)


def reference_names(seed):
    names = {searchable(value) for value in [seed["accession"], seed.get("name"), *seed.get("gene_names", ()),
                                           *seed.get("literature_names", ())]
             if value}
    words = searchable(seed.get("name") or "").split()
    if 3 <= len(words) <= 8:
        names.add("".join(word[0] for word in words))
    return {name for name in names if len(name) >= 3}


def relevant_literature_lead(paper, seed, sides):
    text = f" {title_key(' '.join((paper.get('title') or '', paper.get('abstract') or '')))} "
    return any(f" {name} " in text for name in reference_names(seed)) or (
        bool(sides) and all(has_participants(text, side) for side in sides)
    )


def reported_variants(text, seed):
    """Report explicitly identified experimental variants as contextual site evidence."""
    sequence = seed["sequence"]
    names = reference_names(seed)
    found = {}
    for passage in text.splitlines():
        normalized = f" {title_key(passage)} "
        if not any(f" {name} " in normalized for name in names):
            continue
        if not re.search(r"\b(?:mutants?|variants?|mutagenesis)\b", normalized):
            continue
        if not re.search(r"\b(?:measur\w*|assay\w*|kinetic\w*|inhibit\w*|activity|thermostability|half life)\b",
                         normalized):
            continue
        for reference, number, alternate in VARIANT.findall(passage):
            position = int(number)
            if 1 <= position <= len(sequence) and sequence[position - 1] == reference and reference != alternate:
                found[position, alternate] = {"position": position, "reference": reference, "reported_residue": alternate}
    return list(found.values())


def experimental_variant_sites(text, seed, *, source, sides=(), exact_citation=False):
    """Import explicit single-site experimental outcomes for a verified paper and reaction."""
    accession = searchable(seed["accession"])
    aliases = reference_names(seed) - {accession}
    sequence = seed["sequence"]
    for passage in re.split(r"(?<=[.!?。！？])\s+|[\n;；]+", text):
        normalized = f" {searchable(passage)} "
        if f" {accession} " not in normalized and not (
            exact_citation and any(f" {alias} " in normalized for alias in aliases)
        ):
            continue
        matches = list(VARIANT.finditer(passage))
        if len(matches) != 1 or not TESTED_VARIANT.search(passage) or AMBIGUOUS_VARIANT.search(passage):
            continue
        variant, = matches
        reference, number, substitute = variant.groups()
        position = int(number)
        if not 1 <= position <= len(sequence) or sequence[position - 1] != reference or reference == substitute:
            continue
        outcome = passage[variant.end():]
        if LOSS_OF_ACTIVITY.search(outcome):
            reaction_in_assay = bool(sides) and all(has_participants(normalized, side) for side in sides)
            metric, mode = "kcat", "retain" if reaction_in_assay else "prioritize"
        else:
            metric = next((name for name, pattern in EXPERIMENTAL_OUTCOMES.items() if pattern.search(outcome)), None)
            if metric is None:
                continue
            mode = "prioritize" if re.search(r"\b(?:reduced|decreased|impaired)\b", outcome, re.I) else "contextual"
        yield {"position": position, "reference": reference, "reported_residue": substitute,
               "metric": metric, "mode": mode, "evidence": "原始文献的单残基突变实验",
               "evidence_source": source, "evidence_text": " ".join(passage.split()[:22])[:360]}


def directed_passages(text):
    for sentence in re.split(r"(?<=[.!?。！？])\s+|[;；\n]+|\b(?:but|whereas|however)\b", text, flags=re.I):
        if UNCONFIRMED.search(sentence):
            continue
        for relation in re.finditer(r"(?<!<)(?:->|=>|→)|<-(?!>)|←|"
                                    r"\b(?:to|into|from|yields?|yielded|produces?|produced)\b", sentence, re.I):
            marker = relation[0].casefold()
            before, after = sentence[:relation.start()], sentence[relation.end():]
            if marker in {"to", "into"} and not CONVERSION.search(before):
                continue
            if marker == "from" and not FORMATION.search(before):
                continue
            if marker in ("from", "<-", "←"):
                before, after = after, before
            yield searchable(before), searchable(after), f" {searchable(sentence)} "


def explicit_participants(text, groups, expected):
    stated = [part.strip().removeprefix("the ") for part in re.split(r"\s+(?:and|plus)\s+", text)]
    matched = {index for index, group in enumerate(groups) if any(part in group for part in stated)}
    return expected > 0 and len(stated) == len(matched) == expected and all(
        any(part in group for group in groups) for part in stated
    )


def inspect_text(text, seed, sides, *, cited, allow_omitted_product=False):
    cleaned = unescape(re.sub(r"</?[A-Za-z][^<>]*>", " ", text))
    normalized = f" {searchable(cleaned)} "
    accession = searchable(seed["accession"])
    organism = searchable(" ".join((seed.get("organism") or "").split()[:2]))
    names = reference_names(seed) - {accession}
    known_organism = organism and f" {organism} " in normalized

    def names_reference(passage):
        return f" {accession} " in passage or (
            (cited or known_organism) and any(f" {name} " in passage for name in names if name)
        )

    if not names_reference(normalized):
        return "reference_missing"
    if not sides:
        return "reaction_missing"
    mentions_all = all(has_participants(normalized, side) for side in sides)
    if not mentions_all and not allow_omitted_product:
        return "reaction_missing"
    left, right = sides
    opposite = False
    partial_forward = partial_reverse = False
    title_names_reference = "\n" in cleaned and names_reference(f" {searchable(cleaned.splitlines()[0])} ")
    for before, after, passage in directed_passages(cleaned):
        if not names_reference(passage) and not (
            title_names_reference and re.search(r"\b(?:the|this|purified|recombinant) enzyme\b", passage)
        ):
            continue
        if has_participants(before, left, right) and has_participants(after, right, left):
            break
        if has_participants(before, right, left) and has_participants(after, left, right):
            opposite = True
        if allow_omitted_product:
            # The enzyme name itself can contain a substrate name. Use the
            # explicitly named reactants and products in the conversion clause.
            reactants = CONVERSION.split(before)[-1].strip().removeprefix("of ")
            products = FORMATION.split(after)[-1].strip().removeprefix("of ")
            partial_forward |= (explicit_participants(reactants, left, len(left))
                                and explicit_participants(products, right, len(right) - 1))
            partial_reverse |= (explicit_participants(reactants, right, len(right))
                                and explicit_participants(products, left, len(left) - 1))
    else:
        if opposite:
            return "opposite_direction"
        if partial_forward and not partial_reverse:
            return "direction_from_reaction_record"
        return "direction_unconfirmed" if mentions_all else "reaction_missing"
    sequence = seed["sequence"]
    positions = [(AMINO_ACIDS[aa.casefold()], int(index)) for aa, index in SITE.findall(cleaned)]
    positions.extend((aa, int(index)) for aa, index, _ in VARIANT.findall(cleaned))
    if any(1 <= index <= len(sequence) and sequence[index - 1] == aa for aa, index in positions):
        return "context_insufficient"
    return "site_missing"


def verify_papers(step, seed, entries, sync, *, submitted=None, explicitly_selected=False):
    candidates = {}
    cited = set()
    verified = set()
    indexed_details = {}
    sides = reaction_terms(step)
    directions = set(step.get("required_rhea_directions") or ())
    direction_id = step.get("rhea_direction_id")
    master_ids = set(step.get("rhea", ()))
    canonical_sides = reaction_terms({"equation": step.get("equation")})
    # Use a curated experimental citation for this exact reference and resolved reaction.
    # An undirected database annotation alone never establishes the direction.
    completion_citations = set()
    exact_reference = seed.get("reviewed") and (seed.get("reference_sequence_check") or {}).get("status") == "exact_sequence"
    if (exact_reference and direction_id and direction_id in directions and len(master_ids) == 1 and canonical_sides
            and not step.get("direction_note") and step.get("discovery_method") != "reaction_analogy"):
        for reaction in seed.get("reactions", ()):
            if not master_ids.intersection(reaction.get("rhea_master", ())):
                continue
            physiological = reaction.get("physiological_rhea") or ()
            annotated = reaction.get("rhea") or ()
            if physiological and not directions.intersection(physiological):
                continue
            if step.get("opposite_rhea_id") in annotated and not directions.intersection(annotated):
                continue
            completion_citations.update(("pmid", str(item["id"])) for item in reaction.get("evidence", ())
                                        if item.get("source") == "PubMed" and item.get("id")
                                        and item.get("evidenceCode") == "ECO:0000269")

    def review_text(text, linked, ids):
        status = inspect_text(text, seed, sides, cited=linked)
        if status in {"reaction_missing", "direction_unconfirmed"} and completion_citations.intersection(ids):
            resolved = inspect_text(text, seed, canonical_sides, cited=True, allow_omitted_product=True)
            if resolved == "direction_from_reaction_record":
                return resolved
        return status

    directional_citations = {("pmid", str(item["id"])) for reaction in seed.get("reactions", ())
                             if directions.intersection([*reaction.get("rhea", ()),
                                                         *reaction.get("physiological_rhea", ())])
                             for item in reaction.get("evidence", ()) if item.get("source") == "PubMed"
                             and item.get("evidenceCode") == "ECO:0000269" and item.get("id")}
    explicit_citations = {("pmid", str(item["id"])) for reaction in seed.get("reactions", ())
                          if set(reaction.get("rhea_master", ())) & set(step.get("rhea", ()))
                          for item in reaction.get("evidence", ())
                          if item.get("source") == "PubMed" and item.get("id")}
    case_references = step.get("site_reference_accessions") or ()
    if (doi := step.get("case_literature_doi")) and (not case_references or seed["accession"] in case_references):
        explicit_citations.add(("doi", doi.casefold()))
    for entry in entries:
        screening_sites = [site for site in entry["sites"] if site["mode"] in {"retain", "prioritize"}]
        literature = entry["literature"]
        reviewed_sites = [site for site in screening_sites if not site.get("requires_direction_check")]
        pending_sites = [site for site in entry["sites"] if site.get("requires_direction_check")]
        for group, source in ((entry["database_papers"], cited), (reviewed_sites, verified),
                              (pending_sites, cited), (literature["papers"], set())):
            for paper in group:
                identifiers = paper_ids(paper)
                title = title_key(paper.get("title"))
                if (sync == QUERY_ONLY and not explicitly_selected
                        and (group is entry["database_papers"] or group is literature["papers"])
                        and not explicit_citations.intersection(identifiers)
                        and not (submitted and literature_key(paper) in submitted)
                        and not relevant_literature_lead(paper, seed, sides)):
                    continue
                if identifiers or title:
                    candidates.setdefault(identifiers[0] if identifiers else ("title", title), paper)
                source.update(identifiers)
                provider = literature.get("provider")
                if group is not literature["papers"] or provider not in {"Crossref", "Europe PMC"}:
                    continue
                details = {field: paper[field] for field in ("pmcid", "isOpenAccess") if paper.get(field)}
                if isinstance(text := paper.get("abstract"), str) and text.strip():
                    details.update(abstractText=text, abstract_provider=provider)
                for identity in identifiers or (("title", title),):
                    indexed_details.setdefault(identity, {}).update(details)
    if not candidates:
        return []
    identifiers = {key for paper in candidates.values() for key in paper_ids(paper)}
    records = article_records(identifiers, sync)
    papers_by_key = {
        key: next((records[identifier] for identifier in paper_ids(paper) if identifier in records), {})
        for key, paper in candidates.items()
    }
    for key, paper in candidates.items():
        details = {}
        for identity in paper_ids(paper) or (key,):
            details.update(indexed_details.get(identity, {}))
        record = papers_by_key[key]
        if not record.get("abstractText"):
            record = {**record, **{field: details[field] for field in ("abstractText", "abstract_provider")
                                  if field in details}}
        if not record.get("pmcid") and details.get("pmcid"):
            record = {**record, "pmcid": details["pmcid"], "isOpenAccess": details.get("isOpenAccess")}
        papers_by_key[key] = record
    missing = [paper for key, paper in candidates.items() if not papers_by_key[key].get("abstractText")
               and not (sync == QUERY_ONLY and (paper_ids(paper) or papers_by_key[key].get("pmcid")))
               and not set(paper_ids(paper)).intersection(verified)]
    for key, recovered in title_records(missing, sync).items():
        papers_by_key[key] = {**papers_by_key[key], **{field: value for field, value in recovered.items() if value}}
    discovered = {identity for row in papers_by_key.values() if not (row.get("abstractText") or row.get("pmcid"))
                  for identity in paper_ids(row) if identity[0] == "doi"} - identifiers
    if discovered:
        new_records = article_records(discovered, sync)
        for key, row in papers_by_key.items():
            refreshed = new_records.get(("doi", str(row.get("doi") or "").casefold()), {})
            papers_by_key[key] = {**row, **{field: value for field, value in refreshed.items() if value}}
    recovered_pmids = {row["pmid"] for row in papers_by_key.values()
                       if row.get("pmid") and ("pmid", row["pmid"]) not in records and not row.get("abstractText")}
    fallback = pubmed_records(recovered_pmids, sync)
    reviewed = []
    missing_text = []
    seen = set()
    patents = {}
    seen_patents = set()
    full_text_attempts = 0
    for identifier, paper in candidates.items():
        record = papers_by_key[identifier]
        record = {**record, **fallback.get(record.get("pmid"), {})}
        ids = set(paper_ids(record)) | set(paper_ids(paper))
        if seen.intersection(ids):
            continue
        seen.update(ids)
        title = record.get("title") or paper.get("title")
        abstract = record.get("abstractText") or ""
        source = "摘要" if abstract else ""
        provider = record.get("abstract_provider") if abstract else ""
        linked = bool(cited.intersection(ids))
        relevant = linked or inspect_text(f"{title or ''}\n{abstract}", seed, sides, cited=False) != "reference_missing"
        body = ""
        if record.get("pmcid") and (not abstract or (relevant and full_text_attempts < 4)):
            full_text_attempts += bool(abstract)
            body, full_text_provider = open_article(record, sync)
            if body:
                source = "公开全文"
                provider = full_text_provider
        has_verified_evidence = bool(ids.intersection(verified))
        doi = record.get("doi") or paper.get("doi")
        patent = None
        if not (has_verified_evidence or abstract or body) and (notice := patent_notice(paper)):
            number, cited_title = notice
            if number not in patents:
                patents[number] = patent_document(number, sync)
            if (document := patents[number]) and (title_key(document[0]) + " ").startswith(cited_title + " "):
                if number in seen_patents:
                    continue
                seen_patents.add(number)
                patent = number
                title, abstract = document
                source, provider = "专利摘要", "Google Patents"
        supplied = (submitted or {}).get(literature_key(paper))
        if not (has_verified_evidence or abstract or body or supplied):
            identifier_doi = dict(paper_ids({"doi": doi})).get("doi")
            if sync == QUERY_ONLY and identifier_doi:
                crossref = crossref_by_doi(identifier_doi, sync)
                if text := crossref.get("abstract"):
                    abstract, source, provider = text, "摘要", "Crossref"
                else:
                    body, source = jstage_text(identifier_doi, crossref, sync)
                    if body:
                        provider = "J-STAGE"
            elif text := openalex_text(identifier_doi, sync):
                abstract, source, provider = text, "索引文本", "OpenAlex"
            elif identifier_doi and (text := crossref_by_doi(identifier_doi, sync).get("abstract")):
                abstract, source, provider = text, "摘要", "Crossref"
        citation = {"title": title or identifier[1], "pmid": record.get("pmid") or paper.get("pmid"), "doi": doi}
        if not has_verified_evidence and submitted:
            supplied = submitted.get(literature_key(citation)) or submitted.get(literature_key(paper))
            if supplied:
                body = validate_literature_text(citation, supplied)
                source, provider = "补交文献文本", "用户提交"
        if has_verified_evidence:
            status = "verified"
            source = source or "已核验的位点注释或文献记录"
        elif abstract or body:
            status = review_text(f"{title or ''}\n{abstract}\n{body}", linked, ids)
        else:
            status = "unavailable" if sync or (record and not record.get("pmcid")) else "not_cached"
        reviewed.append({
            **citation, "accession": seed["accession"], "source": source, "status": status, "provider": provider,
            **({"patent_number": patent} if patent else {}),
        })
        if status in {"verified", "site_missing", "context_insufficient"} and (variants := reported_variants(
            f"{abstract}\n{body}", seed
        )):
            reviewed[-1]["reported_sites"] = variants
        exact_citation = bool(directional_citations.intersection(ids))
        if not patent and (seed.get("reference_sequence_check") or {}).get("status") != "sequence_version_mismatch" \
                and (status in {"site_missing", "context_insufficient"}
                           or status == "verified" and exact_citation):
            outcome = list(experimental_variant_sites(f"{abstract}\n{body}", seed, sides=sides,
                                                      source=source, exact_citation=exact_citation))
            pmcid = record.get("pmcid") or ""
            if not outcome and sync == QUERY_ONLY and exact_citation and record.get("isOpenAccess") == "Y" \
                    and re.fullmatch(r"PMC\d+", pmcid):
                for filename, text in public_supplements(pmcid):
                    outcome.extend(experimental_variant_sites(text, seed, sides=sides,
                                                              source=f"Europe PMC 补充材料 · {filename}",
                                                              exact_citation=exact_citation))
            if outcome:
                reviewed[-1].update(verified_sites=outcome, status="verified")
        if status in MISSING_TEXT:
            missing_text.append((reviewed[-1], linked))
    indexed_texts = {} if sync == QUERY_ONLY else openaire_texts((row for row, _ in missing_text), sync)
    unresolved = []
    for row, linked in missing_text:
        doi = dict(paper_ids(row)).get("doi")
        title = row["title"]
        expected = title_key(title) if title not in {doi, row.get("pmid")} else ""
        if text := indexed_texts.get((doi, expected)):
            status = review_text(f"{title}\n{text}", linked, paper_ids(row))
            row.update(source="索引文本", status=status, provider="OpenAIRE")
        else:
            unresolved.append((row, linked))
    links = pmc_links({identity for row, _ in unresolved for identity in paper_ids(row)}, sync)
    for row, linked in unresolved:
        matches = {links[key] for key in paper_ids(row) if key in links}
        if len(matches) == 1:
            body, provider = open_article({"pmcid": matches.pop()}, sync)
            if body:
                status = review_text(f"{row['title']}\n{body}", linked, paper_ids(row))
                row.update(source="公开全文", status=status, provider=provider)
                if status in {"site_missing", "context_insufficient"} and (variants := reported_variants(body, seed)):
                    row["reported_sites"] = variants
                continue
        if sync == QUERY_ONLY:
            continue
        doi = dict(paper_ids(row)).get("doi")
        indexed = semantic_scholar_record(doi, row["title"], sync)
        abstract = indexed.get("abstract")
        if isinstance(abstract, str) and abstract.strip():
            status = review_text(f"{row['title']}\n{abstract}", linked, paper_ids(row))
            row.update(source="索引摘要", status=status, provider="Semantic Scholar")
        elif not linked and organism_only_lead(row["title"], seed, sides):
            row.update(source="仅核对题录", status="organism_only_lead")
        elif isinstance(open_pdf := indexed.get("openAccessPdf"), dict) and open_pdf.get("status") == "CLOSED":
            row["access_note"] = "公开索引仅返回题录，未检出开放全文"
    for row in reviewed:
        if direction := TEXT_DIRECTIONS.get(row["status"]):
            row["direction_check"] = direction
        if row["status"] == "direction_from_reaction_record":
            row["direction_evidence_rhea"] = direction_id
    return reviewed


def review_counts(screen):
    return Counter(row["status"] for row in screen.get("paper_review", ()))
