"""
Queries GBIF's species search API (class=Aves) for each vernacular name,
keeps only ACCEPTED, SPECIES-rank candidates with a matching vernacular
name, and aggregates the resulting speciesKey/acceptedKey/scientificName
per query. A name can resolve to several keys (child taxa, synonyms) -
`query_matches` returns all of them for manual review.
"""
import time
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
import pandas as pd
from typing import List, Dict, Any

GBIF_BASE = "https://api.gbif.org/v1"


def make_session(retries=3, backoff_factor=0.3, status_forcelist=(500, 502, 503, 504)):
    s = requests.Session()
    retry = Retry(total=retries, read=retries, connect=retries, backoff_factor=backoff_factor,
                   status_forcelist=status_forcelist, allowed_methods=frozenset(["GET", "POST"]))
    s.mount("https://", HTTPAdapter(max_retries=retry))
    s.headers.update({"User-Agent": "gbif-best-match/1.0"})
    return s


session = make_session()


def fetch_species_search(query: str, class_str: str = "Aves", lang: str = "en", limit: int = 20) -> Dict[str, Any]:
    resp = session.get(f"{GBIF_BASE}/species/search",
                        params={"q": query, "lang": lang, "limit": limit, "class": class_str}, timeout=15)
    resp.raise_for_status()
    return resp.json()


def normalize(s: str) -> str:
    return " ".join(s.lower().strip().split()) if s else ""


def candidate_vernacular_strings(candidate: Dict[str, Any], query: str) -> List[str]:
    """Vernacular names for a candidate, best match to `query` first. ["-9999"] if none."""
    names = []
    if candidate.get("vernacularName"):
        names.append(normalize(candidate["vernacularName"]))
    for item in candidate.get("vernacularNames") or []:
        if isinstance(item, str):
            names.append(normalize(item))
        elif isinstance(item, dict):
            name = item.get("vernacularName") or item.get("vernacular")
            if name:
                names.append(normalize(name))
    if not names:
        return ["-9999"]

    q = normalize(query)
    if q in names:
        return [q]

    best, best_score = None, 0
    for n in names:
        if q in n and len(q) / len(n) > best_score:
            best, best_score = n, len(q) / len(n)
        elif n in q and len(n) / len(q) > best_score:
            best, best_score = n, len(n) / len(q)
    return [best or names[0]]


def is_valid_candidate(candidate: Dict[str, Any], query: str) -> bool:
    """Aves, species rank, accepted status, has a speciesKey and a matching vernacular name."""
    vern = candidate_vernacular_strings(candidate, query)
    return (
        str(candidate.get("class")).upper() == "AVES"
        and str(candidate.get("rank")).upper() == "SPECIES"
        and str(candidate.get("taxonomicStatus")).upper() == "ACCEPTED"
        and candidate.get("speciesKey") is not None
        and vern[0] != "-9999"
    )


def _agg(candidates, field, default=-9999):
    return [c.get(field) if c.get(field) is not None else default for c in candidates]


def _join(values) -> str:
    return "-9999" if not values or all(str(v) == "-9999" for v in values) else ", ".join(map(str, values))


def lists_of_matches(name: str, lang: str = "en", limit: int = 100, sleep: float = 0.15) -> Dict[str, Any]:
    try:
        results = fetch_species_search(name, lang=lang, limit=limit).get("results", []) or []
    except Exception as e:
        return {"query": name, "error": f"API error: {e}", "matches": []}

    valid = [c for c in results if is_valid_candidate(c, name)]
    time.sleep(sleep)
    if not valid:
        return {"query": name, "error": "no valid candidates", "matches": []}

    vernaculars = [v for c in valid for v in candidate_vernacular_strings(c, name)]
    return {"query": name, "error": None, "matches": [{
        "vernaculars": _join(vernaculars),
        "speciesKey": _join(_agg(valid, "speciesKey")),
        "acceptedKey": _join(_agg(valid, "acceptedKey")),
        "scientificName": _join(_agg(valid, "scientificName")),
        "canonicalName": _join(_agg(valid, "canonicalName")),
        "match_count": len(valid),
    }]}


def query_matches(names: List[str], lang: str = "en", limit: int = 100, sleep_between: float = 0.15) -> pd.DataFrame:
    """Run `lists_of_matches` for each name; one output row per name."""
    rows = []
    for name in names:
        res = lists_of_matches(name, lang=lang, limit=limit, sleep=sleep_between)
        row = {"query": res["query"], "vernaculars": None, "speciesKey": None, "acceptedKey": None,
               "scientificName": None, "canonicalName": None, "match_count": 0, "error": res.get("error")}
        if res["matches"]:
            row.update(res["matches"][0])
            row["error"] = None
        rows.append(row)
    return pd.DataFrame(rows)
