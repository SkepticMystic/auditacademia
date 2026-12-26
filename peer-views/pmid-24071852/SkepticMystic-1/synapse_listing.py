"""List the public names, dates and descriptions of the Synapse folder that names this paper. No account, no file download.
usage: python -I synapse_listing.py"""
import datetime, json, urllib.error, urllib.request
API = "https://repo-prod.prod.sagebase.org/repo/v1"
def get(path, body=None):
    r = urllib.request.Request(API + path, data=json.dumps(body).encode() if body else None, headers={"Content-Type": "application/json", "User-Agent": "python-urllib"})
    return json.load(urllib.request.urlopen(r, timeout=60))
def kids(i): return get("/entity/children", {"parentId": i, "includeTypes": ["file", "folder"], "sortBy": "NAME", "sortDirection": "ASC"})["page"]
print("read", datetime.date.today(), "from", API)
for i in ("syn1703335", "syn1703357", "syn2203662"):
    e = get(f"/entity/{i}"); print(f"\n{i}  {e['name']}  (created {e['createdOn'][:10]}, https://www.synapse.org/Synapse:{i})")
    for k in kids(i): print(f"   {k['id']:11s} {k['name']:44s} created {k['createdOn'][:10]} changed {k['modifiedOn'][:10]}")
print("\nLines of the public descriptions that name the paper or the columns")
for i, keys in (("syn1703335", ("Published", "frozen", "Frozen")), ("syn1710466", ("4957", "level_3_qc", "abs_")), ("syn1710464", ("3852",)), ("syn1713985", ("GISTIC to",))):
    for l in get(f"/entity/{i}/wiki")["markdown"].splitlines():
        if any(k in l for k in keys): print(f"   {i}: {l.strip()[:230]}")
print("\nFile requests without an account")
for i in ("syn1720045", "syn1710466", "syn1710456", "syn2204268"):
    try: get(f"/entity/{i}/file?redirect=false"); print("  ", i, "open")
    except urllib.error.HTTPError as x: print("  ", i, "HTTP", x.code, json.load(x).get("reason"))
