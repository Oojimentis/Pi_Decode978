import zipfile
import io
import xml.etree.ElementTree as ET
import csv
import sys

if len(sys.argv) < 2:
    print("Usage: python3 parse_saa_aixm.py <SAA_AIXM.zip>")
    sys.exit(1)

fields = ["GLOBAL_ID", "NAME", "TYPE_CODE", "LOWER_VAL", "LOWER_UOM", "UPPER_VAL", "UPPER_UOM", "TIMESOFUSE"]
rows = []
seen = set()

def parse_xml_bytes(xml_bytes, filename):
    root = ET.fromstring(xml_bytes)
    for elem in root.iter():
        tag = elem.tag.split("}")[-1]
        if tag in ("Airspace", "AirspaceTimeSlice", "SpecialUseAirspace", "SpecialActivityAirspace"):
            cat_id, name, atype = "", "", ""
            low_val, low_uom = "", "FT"
            high_val, high_uom = "", "FT"

            for child in elem.iter():
                ctag = child.tag.split("}")[-1]
                txt = (child.text or "").strip()
                if not txt:
                    continue
                if ctag in ("identifier", "saaId", "catalogId", "id") and not cat_id:
                    cat_id = txt
                elif ctag in ("designator", "localType") and not name:
                    name = txt
                elif ctag == "name" and not name:
                    name = txt
                elif ctag in ("type", "airspaceType") and not atype:
                    atype = txt
                elif ctag == "lowerLimit":
                    low_val = txt
                    low_uom = child.attrib.get("uom", "FT")
                elif ctag == "upperLimit":
                    high_val = txt
                    high_uom = child.attrib.get("uom", "FT")

            key = (cat_id, name)
            if (cat_id or name) and key not in seen:
                seen.add(key)
                rows.append({
                    "GLOBAL_ID":  cat_id,
                    "NAME":       name,
                    "TYPE_CODE":  atype,
                    "LOWER_VAL":  low_val,
                    "LOWER_UOM":  low_uom,
                    "UPPER_VAL":  high_val,
                    "UPPER_UOM":  high_uom,
                    "TIMESOFUSE": "BY NOTAM / FIS-B"
                })

def walk_zip(zf):
    for info in zf.infolist():
        low = info.filename.lower()
        if low.endswith(".xml") or low.endswith(".aixm"):
            parse_xml_bytes(zf.read(info.filename), info.filename)
        elif low.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(zf.read(info.filename))) as inner:
                walk_zip(inner)

with zipfile.ZipFile(sys.argv[1], "r") as zf:
    print("Archive contents:", zf.namelist()[:10])
    walk_zip(zf)

with open("sua_lookup.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=fields)
    w.writeheader()
    w.writerows(rows)

print(f"Wrote {len(rows)} SAA/SUA records to sua_lookup.csv")
