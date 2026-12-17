#!/usr/bin/env python3
"""Fallback: push all tracked files to GitHub via REST Git Data API using gh cli."""
from __future__ import annotations

import base64
import json
import subprocess

OWNER = "wds123w"
REPO = "ai4s-microbiome-pipeline"
API = f"repos/{OWNER}/{REPO}"


def call(method, path, payload=None):
    cmd = ["gh", "api", f"{API}{path}", "--method", method]
    if payload is not None:
        p = ".gh_payload.json"
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, ensure_ascii=False)
        cmd += ["--input", p]
    out = subprocess.check_output(cmd, text=True)
    return json.loads(out)


# Get current HEAD commit & tree
ref = call("GET", "/git/ref/heads/main")
base_commit_sha = ref["object"]["sha"]
base_commit = call("GET", f"/git/commits/{base_commit_sha}")
base_tree = base_commit["tree"]["sha"]

files = subprocess.check_output(["git", "ls-files"], text=True).splitlines()
print(f"Uploading {len(files)} files via API ...")

tree_entries = []
for i, path in enumerate(files, 1):
    raw = open(path, "rb").read()
    blob = call("POST", "/git/blobs", {"content": base64.b64encode(raw).decode(),
                                       "encoding": "base64"})
    tree_entries.append({"path": path, "mode": "100644", "type": "blob", "sha": blob["sha"]})
    if i % 15 == 0 or i == len(files):
        print(f"  blobs {i}/{len(files)}")

print("Creating tree ...")
tree = call("POST", "/git/trees", {"base_tree": base_tree, "tree": tree_entries})

print("Creating commit ...")
commit = call("POST", "/git/commits", {
    "message": "feat: AI4S microbiome analysis with self-built SKILL and GitHub Pages report\n\n"
               "- Custom SKILL skills/microbiome-ai4s (workflow + 8 scripts + QC gates)\n"
               "- Reproduce Caporaso 2011: PERMANOVA p<1e-4, R2=0.426\n"
               "- 300dpi figures, statistical tables, interactive Plotly web report\n"
               "- WORKFLOW_LOG.md invocation record",
    "tree": tree["sha"],
    "parents": [base_commit_sha],
})

print("Updating ref refs/heads/main ...")
call("PATCH", "/git/refs/heads/main", {"sha": commit["sha"], "force": True})
import os
os.remove(".gh_payload.json")
print(f"DONE. Commit {commit['sha'][:12]}")
