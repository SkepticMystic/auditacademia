"""List the public names, dates and descriptions of one Synapse folder, and which page heading covers which item. No account, no file download.
usage: python -I synapse_listing.py"""
import datetime, json, re, urllib.error, urllib.request
API = "https://repo-prod.prod.sagebase.org/repo/v1"
def get(path, body=None):
    r = urllib.request.Request(API + path, data=json.dumps(body).encode() if body else None, headers={"Content-Type": "application/json", "User-Agent": "python-urllib"})
    return json.load(urllib.request.urlopen(r, timeout=60))
def kids(i): return get("/entity/children", {"parentId": i, "includeTypes": ["file", "folder"], "sortBy": "NAME", "sortDirection": "ASC"})["page"]
def walk(i, token=None):
    r = get("/entity/children", {"parentId": i, "includeTypes": ["file", "folder", "link", "table"], "sortBy": "NAME", "sortDirection": "ASC", **({"nextPageToken": token} if token else {})})
    for k in r["page"]:
        yield k
        if k["type"].endswith("Folder"): yield from walk(k["id"])
    if r.get("nextPageToken"): yield from walk(i, r["nextPageToken"])
print("read", datetime.date.today(), "from", API)
for i in ("syn1703335", "syn1703357", "syn2203662"):
    e = get(f"/entity/{i}"); print(f"\n{i}  {e['name']}  (created {e['createdOn'][:10]}, https://www.synapse.org/Synapse:{i})")
    for k in kids(i): print(f"   {k['id']:11s} {k['name']:44s} created {k['createdOn'][:10]} changed {k['modifiedOn'][:10]}")
print("\nHeadings on the page of syn1703335 and the items listed under each")
for l in get("/entity/syn1703335/wiki")["markdown"].splitlines():
    if l.startswith("{entitylist") or l.startswith("${entitylist"):
        for p in l.split("list=")[1].rstrip("}").split(";"): i = p.split("/")[0]; print("     ", i, get(f"/entity/{i}")["name"])
    elif l.strip(): print("  ", l.strip())
for i in ("syn1703335", "syn2203662"):
    w = get(f"/entity/{i}/wiki"); print(f"   page of {i} last edited {w['modifiedOn'][:10]}, first line: {w['markdown'].splitlines()[0]}")
every = list(walk("syn1703335")); names = [k["name"] for k in every]
print(f"\nAll levels of syn1703335: {len(every)} items")
print("   names with swap, anneal, pair or correl:", [n for n in names if re.search("swap|anneal|pair|correl", n, re.I)])
print("   names ending .m, .r, .py, .pl or .sh:", [n for n in names if re.search(r"\.(m|r|py|pl|sh)$", n, re.I)])
print("\nLines of the public descriptions that name the paper or the columns")
for i, keys in (("syn1710466", ("4957", "level_3_qc", "abs_")), ("syn1710464", ("3852",)), ("syn1713985", ("GISTIC to",))):
    for l in get(f"/entity/{i}/wiki")["markdown"].splitlines():
        if any(k in l for k in keys): print(f"   {i}: {l.strip()[:230]}")
print("\nFile requests without an account")
for i in ("syn1720045", "syn1710466", "syn1710456", "syn2204268"):
    try: get(f"/entity/{i}/file?redirect=false"); print("  ", i, "open")
    except urllib.error.HTTPError as x: print("  ", i, "HTTP", x.code, json.load(x).get("reason"))
