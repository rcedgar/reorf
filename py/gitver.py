#!/usr/bin/env python3
# Generate gitver.h containing the short git hash of HEAD, with suffix
# "-dirty" if tracked files have uncommitted changes. gitver.h is listed
# in .gitignore so it never affects the hash or the dirty state.
# Rewrites the file only if its content changes, to avoid needless rebuilds.
# Usage: gitver.py [output_path]   (default: gitver.h in repo root)

import os
import subprocess
import sys

repo_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(repo_dir, "gitver.h")

try:
    v = subprocess.check_output(
        ["git", "describe", "--always", "--dirty", "--abbrev=7", "--exclude=*"],
        cwd=repo_dir, stderr=subprocess.DEVNULL, text=True).strip()
    if v == "":
        v = "nogit"
except Exception:
    v = "nogit"

text = '#define GIT_HASH "%s"\n' % v

try:
    with open(out) as f:
        if f.read() == text:
            sys.exit(0)
except FileNotFoundError:
    pass

with open(out, "w") as f:
    f.write(text)
