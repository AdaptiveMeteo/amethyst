"""WOUDC ozonesonde profiles (pressure, O3 partial pressure, temperature) in 35-52N 7W-25E, June-August 2021-2023,
from the public OGC API api.woudc.org, saved as woudc/woudc_YYYY.json (features with properties)."""
import json, urllib.request, sys
B = "https://api.woudc.org/collections/ozonesonde/items?f=json&bbox=-7,35,25,52"
for y in (2021, 2022, 2023):
    feats, off = [], 0
    while True:
        u = f"{B}&datetime={y}-06-01T00:00:00Z/{y}-08-31T23:59:59Z&limit=100&offset={off}"
        d = json.load(urllib.request.urlopen(u, timeout=120)); f = d.get("features", [])
        feats += f; off += len(f)
        if not f or off >= d.get("numberMatched", 0): break
    json.dump(feats, open(f"woudc/woudc_{y}.json", "w")); print(y, d.get("numberMatched"), len(feats), flush=True)
