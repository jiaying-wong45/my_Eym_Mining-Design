"""Download and verify complete UniProt cursor searches, with page-level checkpoints."""

import gzip
import hashlib
import json
import re
from email.utils import parsedate_to_datetime
from http.client import HTTPException
from threading import Lock
from time import monotonic, sleep, time
from urllib.error import HTTPError
from urllib.parse import parse_qs, urljoin, urlsplit
from urllib.request import ProxyHandler, Request, build_opener
from uuid import uuid4

from .sources import https_proxy


NEXT = re.compile(r'<([^>]+)>\s*;\s*rel="?next"?(?:[,;\s]|$)')
RETRYABLE = {408, 425, 429, 500, 502, 503, 504}
_rate_lock = Lock()
_retry_after = 0.0


class CatalogueChanged(ValueError):
    """A cursor no longer belongs to the release that started the search."""


def retry_delay(header):
    if not header:
        return 0
    try:
        return max(0, float(header))
    except ValueError:
        try:
            return max(0, parsedate_to_datetime(header).timestamp() - time())
        except (ValueError, TypeError, OverflowError):
            return 0


def request_page(url, accept):
    global _retry_after
    request = Request(url, headers={"User-Agent": "enzyme_miner/1.0", "Accept": accept,
                                    "Accept-Encoding": "gzip"})
    proxy = https_proxy()
    opener = build_opener(ProxyHandler({"https": proxy} if proxy else {}))
    for attempt in range(6):
        while True:
            with _rate_lock:
                wait = _retry_after - monotonic()
            if wait <= 0:
                break
            sleep(wait)
        try:
            with opener.open(request, timeout=45) as response:
                body = response.read()
                while body.startswith(b"\x1f\x8b"):
                    body = gzip.decompress(body)
                return body, response.headers
        except HTTPError as error:
            if error.code not in RETRYABLE or attempt == 5:
                raise
            delay = max(2 ** attempt, retry_delay(error.headers.get("Retry-After")))
            if error.code == 429 or error.headers.get("Retry-After"):
                with _rate_lock:
                    _retry_after = max(_retry_after, monotonic() + delay)
            error.close()
        except (OSError, HTTPException, EOFError):
            if attempt == 5:
                raise
            delay = 2 ** attempt
        sleep(delay)


def validate_next(original, current, link):
    following = urljoin(current, link)
    origin, target = urlsplit(original), urlsplit(following)
    original_params = parse_qs(origin.query)
    target_params = parse_qs(target.query)
    cursor = target_params.pop("cursor", ())
    # UniProt can add its default sort key to the server-generated cursor links.
    if "sort" not in original_params:
        target_params.pop("sort", None)
    if (target.scheme, target.netloc, target.path) != (origin.scheme, origin.netloc, origin.path):
        raise ValueError("Unexpected UniProt cursor host or endpoint")
    if target_params != original_params or len(cursor) != 1:
        raise ValueError("UniProt cursor changed the search parameters")
    return following


def page_cache_path(cache, url):
    return cache / (hashlib.sha256(url.encode()).hexdigest() + ".json.gz")


def write_page(path, value):
    temporary = path.with_name(f".{path.name}.{uuid4().hex}.tmp")
    try:
        with gzip.open(temporary, "wt", encoding="utf-8") as handle:
            json.dump(value, handle, ensure_ascii=False, separators=(",", ":"))
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def collect_pages(first_url, cache, accept, parse, key, *, request=request_page, refresh=False, online=True):
    cache.mkdir(parents=True, exist_ok=True)
    records, pages, seen = [], [], set()
    release = total = None
    url = first_url
    cached_pages = 0
    error = None
    try:
        while url:
            if url in pages:
                raise ValueError("Repeated UniProt cursor")
            path = page_cache_path(cache, url)
            saved = None
            if path.is_file() and not refresh:
                try:
                    with gzip.open(path, "rt", encoding="utf-8") as handle:
                        saved = json.load(handle)
                except (OSError, ValueError, EOFError):
                    pass
            if saved is None:
                if not online:
                    raise OSError("Verified UniProt page is unavailable in the local cache")
                body, headers = request(url, accept)
                link = NEXT.search(headers.get("Link", ""))
                page = {"url": url, "release": headers.get("x-uniprot-release"),
                        "total": int(headers["x-total-results"]), "next": link[1] if link else None,
                        "records": parse(body)}
            else:
                page = saved
            if page["url"] != url or not page["release"] or page["total"] < 0:
                raise ValueError("Invalid UniProt page metadata")
            if release is not None and (release, total) != (page["release"], page["total"]):
                raise CatalogueChanged("UniProt release or reported count changed during the download")
            release, total = page["release"], page["total"]
            following = validate_next(first_url, url, page["next"]) if page["next"] else None
            identifiers = [key(row) for row in page["records"]]
            if not all(identifiers) or len(set(identifiers)) != len(identifiers) or seen.intersection(identifiers):
                raise ValueError("UniProt returned missing or duplicate record identifiers")
            received = len(records) + len(identifiers)
            if received > total or (following and (not identifiers or received == total)):
                raise ValueError("UniProt cursor and reported record count disagree")
            terminal_short = not following and received != total
            if saved is None and not terminal_short:
                write_page(path, page)
            elif saved is not None:
                cached_pages += 1
            records.extend(page["records"])
            pages.append(url)
            seen.update(identifiers)
            if terminal_short:
                raise ValueError("UniProt stopped before the reported record count")
            url = following
        if len(records) != total:
            raise ValueError("UniProt stopped before the reported record count")
    except (OSError, HTTPException, EOFError, KeyError, TypeError, ValueError) as exc:
        expired = isinstance(exc, HTTPError) and exc.code in {400, 410} and url != first_url
        if online and cached_pages and not refresh and (expired or isinstance(exc, CatalogueChanged)):
            return collect_pages(first_url, cache, accept, parse, key, request=request, refresh=True)
        error = {"url": url or (pages[-1] if pages else first_url), "reason": str(exc)}
    return {"release": release, "total": total, "complete": error is None, "pages": pages, "records": records,
            "cached_pages": cached_pages, "error": error}


def json_records(body):
    records = json.loads(body)["results"]
    if not isinstance(records, list):
        raise ValueError("Expected a UniProt JSON result list")
    return records
