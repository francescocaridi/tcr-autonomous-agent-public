#!/usr/bin/env python3
"""MCP bridge to the internal Europe PMC gateway."""

import json
import re
import sys
from urllib.parse import urlencode
from urllib.request import build_opener, ProxyHandler

GATEWAY = "http://literature-gateway:8765/search"

TOOL = {
    "name": "literature_search",
    "description": (
        "Search scientific publications on Europe PMC. "
        "Use only general scientific queries. "
        "Never include experimental data, sequences, "
        "sample identifiers or results."
    ),
    "inputSchema": {
        "type": "object",
        "properties": {
            "query": {
                "type": "string",
                "description": "General scientific literature query"
            }
        },
        "required": ["query"],
        "additionalProperties": False
    }
}


def respond(request_id, result):
    print(json.dumps({
        "jsonrpc": "2.0",
        "id": request_id,
        "result": result
    }), flush=True)


def tool_call(arguments):
    query = arguments.get("query", "")

    if not isinstance(query, str):
        raise ValueError("Query must be a string")

    query = query.strip()

    if not 5 <= len(query) <= 160:
        raise ValueError("Query length must be 5-160 characters")

    forbidden = ("metadata.csv", "junction_aa", "repertoire_id")
    if any(word in query.lower() for word in forbidden):
        raise ValueError("Experiment-specific query not permitted")

    if re.search(r"\b[ACDEFGHIKLMNPQRSTVWY]{12,}\b", query):
        raise ValueError("Possible receptor sequence in query")

    url = GATEWAY + "?" + urlencode({
        "query": query,
        "limit": 5
    })

    opener = build_opener(ProxyHandler({}))

    with opener.open(url, timeout=30) as response:
        raw = response.read(100000)

    return json.loads(raw)


for line in sys.stdin:
    try:
        request = json.loads(line)
        method = request.get("method")
        request_id = request.get("id")

        if request_id is None:
            continue

        if method == "initialize":
            result = {
                "protocolVersion": "2025-03-26",
                "capabilities": {"tools": {}},
                "serverInfo": {
                    "name": "tcr-literature",
                    "version": "0.1.0"
                }
            }

        elif method == "tools/list":
            result = {"tools": [TOOL]}

        elif method == "tools/call":
            params = request.get("params", {})

            if params.get("name") != "literature_search":
                raise ValueError("Unknown tool")

            payload = tool_call(params.get("arguments", {}))

            result = {
                "content": [{
                    "type": "text",
                    "text": json.dumps(payload, ensure_ascii=False)
                }]
            }

        elif method == "ping":
            result = {}

        else:
            respond(request_id, {})
            continue

        respond(request_id, result)

    except Exception as exc:
        if isinstance(request, dict) and request.get("id") is not None:
            respond(request["id"], {
                "content": [{
                    "type": "text",
                    "text": f"Literature tool error: {exc}"
                }],
                "isError": True
            })
