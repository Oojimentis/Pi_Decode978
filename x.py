import glob, json
for f in sorted(glob.glob("*.geojson")):
    try:
        json.load(open(f))
        print("OK:  ", f)
    except Exception as e:
        print("FAIL:", f, "->", e)