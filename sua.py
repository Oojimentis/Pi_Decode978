import urllib.request
import urllib.parse
import json
import csv

services = [
    ("SUA", "https://arcgis.com"),
    ("MTR", "https://arcgis.com")
]

fields = ["GLOBAL_ID", "NAME", "TYPE_CODE", "LOWER_VAL", "LOWER_UOM", "UPPER_VAL", "UPPER_UOM", "TIMESOFUSE"]
rows = []
seen = set()

for kind, base_url in services:
    offset = 0
    page_size = 1000

    while True:
        params = urllib.parse.urlencode({
            "where": "1=1",
            "outFields": "*",
            "returnGeometry": "false",
            "resultOffset": offset,
            "resultRecordCount": page_size,
            "f": "json"
        })
        url = f"{base_url}?{params}"
        req = urllib.request.Request(url, headers={
            "User-Agent": "Mozilla/5.0",
            "Accept": "application/json"
        })

        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                raw = resp.read().decode("utf-8", errors="replace").strip()
        except Exception as e:
            print(f"HTTP error fetching {kind} at offset {offset}: {e}")
            break

        if not raw or not raw.startswith("{"):
            print(f"Non-JSON response from {kind} (first 200 chars): {raw[:200]}")
            break

        data = json.loads(raw)
        if "error" in data:
            print(f"ArcGIS API error on {kind}: {data['error']}")
            break

        features = data.get("features", [])
        if not features:
            break

        for feat in features:
            a = feat.get("attributes", {})
            name = str(a.get("NAME") or a.get("ROUTE_ID") or a.get("IDENT") or "").strip()
            if not name or (kind, name) in seen:
                continue
            seen.add((kind, name))

            rows.append({
                "GLOBAL_ID":  a.get("GLOBAL_ID") or a.get("OBJECTID") or "",
                "NAME":       name,
                "TYPE_CODE":  a.get("TYPE_CODE") or a.get("ROUTE_TYPE") or kind,
                "LOWER_VAL":  a.get("LOWER_VAL") if a.get("LOWER_VAL") is not None else (a.get("MIN_ALT") or ""),
                "LOWER_UOM":  a.get("LOWER_UOM") or "FT",
                "UPPER_VAL":  a.get("UPPER_VAL") if a.get("UPPER_VAL") is not None else (a.get("MAX_ALT") or ""),
                "UPPER_UOM":  a.get("UPPER_UOM") or "FT",
                "TIMESOFUSE": a.get("TIMESOFUSE") or a.get("OPER_HOURS") or "BY NOTAM"
            })

        if len(features) < page_size and not data.get("exceededTransferLimit"):
            break
        offset += len(features)

with open("sua_lookup.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

print(f"Wrote {len(rows)} combined SUA/MTR records to sua_lookup.csv")
