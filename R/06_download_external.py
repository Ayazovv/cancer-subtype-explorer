"""Downloads 30 open-access gene count files from other studies (NCI Genomic Data Commons).
The choice is fixed before looking at any result: first files by ID, one per patient."""
import csv, hashlib, json, os, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
OUT = "cache/external"; API = "https://api.gdc.cancer.gov/"
GROUPS = [  # label, project, site, sample type, diagnosis contains, how many
    ("Lung cancer", "CPTAC-3", "Bronchus and lung", "Primary Tumor", "adenocarcinoma", 8),
    ("Normal lung", "CPTAC-3", "Bronchus and lung", "Solid Tissue Normal", "", 4),
    ("Breast cancer", "CPTAC-2", "Breast", "Primary Tumor", "", 8),
    ("Colon cancer", "TCGA-COAD", None, "Primary Tumor", "", 3),
    ("Prostate cancer", "TCGA-PRAD", None, "Primary Tumor", "", 3),
    ("Liver cancer", "TCGA-LIHC", None, "Primary Tumor", "", 2),
    ("Kidney cancer", "TCGA-KIRC", None, "Primary Tumor", "", 2)]

def choose(label, project, site, kind, diagnosis, n):
    want = {"cases.project.project_id": project, "cases.samples.sample_type": kind, "access": "open",
            "analysis.workflow_type": "STAR - Counts", "data_type": "Gene Expression Quantification"}
    if site: want["cases.primary_site"] = site
    query = {"filters": {"op": "and", "content": [{"op": "in", "content": {"field": k, "value": [v]}} for k, v in want.items()]},
             "fields": "file_id,file_size,md5sum,cases.submitter_id,cases.samples.sample_type,cases.diagnoses.primary_diagnosis",
             "size": 1000, "sort": "file_id:asc", "format": "JSON"}
    req = urllib.request.Request(API + "files", json.dumps(query).encode(), {"Content-Type": "application/json"})
    picked, seen = [], set()
    for h in json.load(urllib.request.urlopen(req, timeout=60))["data"]["hits"]:
        if len(h["cases"]) != 1: continue
        c = h["cases"][0]; dx = (c.get("diagnoses") or [{}])[0].get("primary_diagnosis", "")
        if c["submitter_id"] in seen or {s["sample_type"] for s in c["samples"]} != {kind}: continue
        if diagnosis and diagnosis not in dx.lower(): continue
        seen.add(c["submitter_id"])
        picked.append(dict(file=h["file_id"] + ".tsv", truth=label, project=project, patient=c["submitter_id"], diagnosis=dx, size=h["file_size"], md5=h["md5sum"]))
        if len(picked) == n: break
    assert len(picked) == n, (label, len(picked))
    return picked

def fetch(r):
    path = os.path.join(OUT, r["file"])
    if not (os.path.exists(path) and hashlib.md5(open(path, "rb").read()).hexdigest() == r["md5"]):
        for attempt in range(5):      # the server sometimes drops a connection
            try: data = urllib.request.urlopen(API + "data/" + r["file"][:-4], timeout=120).read(); break
            except OSError:
                if attempt == 4: raise
                time.sleep(2 * (attempt + 1))
        assert hashlib.md5(data).hexdigest() == r["md5"], "damaged download: " + r["file"]
        with open(path, "wb") as f: f.write(data)
    return r["size"]

os.makedirs(OUT, exist_ok=True)
rows = [r for g in GROUPS for r in choose(*g)]
with ThreadPoolExecutor(4) as pool: total = sum(pool.map(fetch, rows))
with open(os.path.join(OUT, "samples.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)
print(len(rows), "files,", round(total / 1e6), "MB, checksums correct")
