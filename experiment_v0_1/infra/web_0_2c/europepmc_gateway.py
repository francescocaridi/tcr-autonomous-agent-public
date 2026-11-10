#!/usr/bin/env python3
"""Read-only, constrained literature search gateway for TCR experiment 0.2C."""
import hashlib
import json
import os
import re
import sys
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.error import HTTPError, URLError
from urllib.parse import parse_qs, urlencode, urlsplit
from urllib.request import HTTPRedirectHandler, Request, build_opener

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
PORT = int(os.environ.get("TCR_LITERATURE_PORT", "8765"))
MAX_RESPONSE_BYTES = 1_000_000

class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        return None

OPENER = build_opener(NoRedirect)

def validate_query(value):
    if not isinstance(value, str) or not (5 <= len(value) <= 160):
        raise ValueError("Query must contain 5-160 characters")
    if not re.fullmatch(r"[A-Za-z0-9 .,:;()'\"+\-]+", value):
        raise ValueError("Query contains unsupported characters")
    # Coarse safeguard, not a proof that a query contains no experimental data.
    forbidden = ("airr-ml", "train_dataset", "repertoire_id", "label_positive",
                 "metadata.csv", "holdout", "benchmark solution")
    if any(word in value.lower() for word in forbidden):
        raise ValueError("Experiment-specific or benchmark terms are not allowed")
    if re.search(r"\b[A-Z]{15,}\b", value):
        raise ValueError("Possible receptor sequence detected")
    return value.strip()

def search_publications(query, limit):
    query = validate_query(query)
    if not isinstance(limit, int) or not (1 <= limit <= 5):
        raise ValueError("limit must be between 1 and 5")
    url = API + "?" + urlencode({
        "query": query, "format": "json", "resultType": "core", "pageSize": limit
    })
    req = Request(url, headers={"User-Agent": "TCR-Research-LiteratureGateway/0.2C"})
    with OPENER.open(req, timeout=20) as response:
        raw = response.read(MAX_RESPONSE_BYTES + 1)
    if len(raw) > MAX_RESPONSE_BYTES:
        raise ValueError("Upstream response too large")
    data = json.loads(raw)
    items = []
    for paper in data.get("resultList", {}).get("result", [])[:limit]:
        items.append({key: paper.get(key) for key in (
            "id", "source", "title", "authorString", "pubYear", "journalTitle",
            "doi", "pmid", "pmcid", "abstractText", "isOpenAccess"
        )})
    return {"query": query, "total_hits": data.get("hitCount"), "papers": items}

class Handler(BaseHTTPRequestHandler):
    def send_json(self, code, payload):
        data = json.dumps(payload, ensure_ascii=False).encode("utf-8")
        self.send_response(code)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        parsed = urlsplit(self.path)
        if parsed.path == "/health" and not parsed.query:
            self.send_json(200, {"status": "ok", "service": "europepmc"})
            return
        if parsed.path != "/search":
            self.send_json(404, {"error": "Only /health and /search are supported"})
            return
        try:
            params = parse_qs(parsed.query, keep_blank_values=True)
            if set(params) - {"query", "limit"} or len(params.get("query", [])) != 1 or len(params.get("limit", ["3"])) != 1:
                raise ValueError("Invalid search parameters")
            query = validate_query(params["query"][0])
            limit = int(params.get("limit", ["3"])[0])
            result = search_publications(query, limit)
            print(json.dumps({"event": "search", "query": query, "limit": limit,
                              "hits": result["total_hits"],
                              "ids": [x["id"] for x in result["papers"]]}), flush=True)
            self.send_json(200, result)
        except ValueError as exc:
            print(json.dumps({
                "event": "search_rejected",
                "reason": str(exc),
                "request_sha256": hashlib.sha256(
                    parsed.query.encode("utf-8", errors="replace")
                ).hexdigest()
            }), flush=True)
            self.send_json(400, {"error": str(exc)})
        except (URLError, HTTPError, TimeoutError, OSError, json.JSONDecodeError) as exc:
            print(json.dumps({"event": "upstream_error", "error": str(exc)}), flush=True)
            self.send_json(502, {"error": "Europe PMC is unavailable"})

    def log_message(self, fmt, *args):
        return

if __name__ == "__main__":
    print(f"literature gateway listening port={PORT}; upstream=Europe PMC only", flush=True)
    ThreadingHTTPServer(("0.0.0.0", PORT), Handler).serve_forever()
