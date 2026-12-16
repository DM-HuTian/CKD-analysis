#!/usr/bin/env python3
"""Block data files and participant identifiers from entering the Git repository.

Used by the pre-commit hook (.githooks/pre-commit) and runnable by hand.

Checks
  1. File type: data, object, image, document and archive files are refused
     unless the path is listed in tools/sensitive_allowlist.txt.
  2. File size: anything larger than 2 MB is refused.
  3. Content of text files:
     - exact identifiers listed in the protected denylist
       (default: <data_root>/metadata/sensitive_ids.txt, or $HIAC_SENSITIVE_IDS);
     - patterns that look like identifiers: 12-digit participant numbers,
       sample barcodes (one letter + 9 digits), scATAC/scRNA library names (Nh + 3 digits),
       and dates with a year before 1980 (birth dates; dd.mm.yyyy and yyyy-mm-dd, except the
       SAS epoch 1960-01-01).

Usage
  python3 tools/check_sensitive.py --staged      # files staged for commit (hook)
  python3 tools/check_sensitive.py --tracked     # every tracked file
  python3 tools/check_sensitive.py --history     # every file version in the whole history
  python3 tools/check_sensitive.py PATH [PATH..] # given files or folders

Exit status 0 = clean, 1 = something was found (details on stderr; identifiers are masked).
"""
import argparse
import fnmatch
import os
import re
import subprocess
import sys

MAX_BYTES = 2 * 1024 * 1024
BLOCKED_SUFFIXES = (
    ".rds", ".rdata", ".rda", ".qs", ".h5", ".h5ad", ".h5seurat", ".loom", ".mtx", ".mtx.gz",
    ".tsv.gz", ".csv.gz", ".txt.gz", ".bed", ".bed.gz", ".tbi", ".bam", ".bai", ".cram", ".fastq", ".fastq.gz",
    ".fq", ".fq.gz", ".sif", ".simg", ".img", ".xlsx", ".xls", ".sav", ".sas7bdat", ".dta", ".parquet",
    ".feather", ".pkl", ".pickle", ".npz", ".npy", ".docx", ".doc", ".pptx", ".pdf", ".png", ".jpg",
    ".jpeg", ".tif", ".tiff", ".svg", ".ai", ".zip", ".tar", ".tgz", ".gz", ".7z", ".csv", ".tsv",
)
PATTERNS = [
    ("12-digit participant number", re.compile(r"(?<!\d)\d{12}(?!\d)")),
    ("sample barcode (letter + 9 digits)", re.compile(r"(?<![A-Za-z0-9])[A-Z]\d{9}(?!\d)")),
    ("library name (Nh + 3 digits)", re.compile(r"(?<![A-Za-z0-9])[Nn][Hh]\d{3}(?!\d)")),
    ("date before 1980 (birth date?)", re.compile(r"(?<!\d)(0?[1-9]|[12]\d|3[01])\.(0?[1-9]|1[0-2])\.(19[0-7]\d)(?!\d)")),
    ("ISO date before 1980 (birth date?)", re.compile(r"(?<!\d)(?!1960-01-01)19[0-7]\d-(0[1-9]|1[0-2])-(0[1-9]|[12]\d|3[01])(?!\d)")),
]
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)


def load_allowlist():
    p = os.path.join(HERE, "sensitive_allowlist.txt")
    if not os.path.exists(p):
        return []
    with open(p, encoding="utf-8") as f:
        return [l.strip() for l in f if l.strip() and not l.startswith("#")]


def data_root():
    """data_root from config/local.yaml (simple 'data_root: path' line), else ../hiac-data."""
    p = os.path.join(REPO, "config", "local.yaml")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as f:
            for line in f:
                m = re.match(r"\s*data_root\s*:\s*['\"]?([^'\"#]+?)['\"]?\s*(#.*)?$", line)
                if m:
                    d = os.path.expanduser(m.group(1).strip())
                    return d if os.path.isabs(d) else os.path.normpath(os.path.join(REPO, d))
    return os.path.join(os.path.dirname(REPO), "hiac-data")


def load_denylist():
    p = os.environ.get("HIAC_SENSITIVE_IDS") or os.path.join(data_root(), "metadata", "sensitive_ids.txt")
    if not os.path.exists(p):
        return [], p
    with open(p, encoding="utf-8") as f:
        ids = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    return sorted(set(ids), key=len, reverse=True), p


def mask(s):
    return s[:2] + "*" * max(0, len(s) - 2)


def check_blob(path, data, allow, deny):
    problems = []
    allowed = any(fnmatch.fnmatch(path, a) for a in allow)
    low = path.lower()
    if not allowed and low.endswith(BLOCKED_SUFFIXES):
        problems.append("data/document/image/archive file type (add to tools/sensitive_allowlist.txt only if it holds no data)")
    if len(data) > MAX_BYTES:
        problems.append(f"larger than 2 MB ({len(data) // 1024} kB)")
    if b"\0" in data[:8000]:
        if not allowed and "data/document" not in " ".join(problems):
            problems.append("binary file")
        return problems
    text = data.decode("utf-8", errors="replace")
    for ident in deny:
        if ident in text:
            problems.append(f"contains a listed identifier ({mask(ident)})")
    for name, rx in PATTERNS:
        for m in rx.finditer(text):
            line = text.count("\n", 0, m.start()) + 1
            problems.append(f"line {line}: looks like a {name} ({mask(m.group(0))})")
    return problems


def git(*args):
    return subprocess.run(["git", "-C", REPO, *args], check=True, capture_output=True).stdout


def iter_staged():
    names = git("diff", "--cached", "--name-only", "--diff-filter=ACMR", "-z").split(b"\0")
    for n in filter(None, names):
        n = n.decode()
        yield n, git("show", f":{n}")


def iter_tracked():
    for n in filter(None, git("ls-files", "-z").split(b"\0")):
        n = n.decode()
        with open(os.path.join(REPO, n), "rb") as f:
            yield n, f.read()


def iter_history():
    seen = set()
    revs = git("rev-list", "--all").split()
    for rev in revs:
        for line in git("ls-tree", "-r", "-z", rev).split(b"\0"):
            if not line:
                continue
            meta, name = line.split(b"\t", 1)
            sha = meta.split()[2].decode()
            if sha in seen:
                continue
            seen.add(sha)
            yield f"{name.decode()} @ {rev.decode()[:8]}", git("cat-file", "-p", sha)


def _rel(fp):
    a = os.path.abspath(fp)
    return os.path.relpath(a, REPO) if a.startswith(REPO + os.sep) else os.path.relpath(a)


def iter_paths(paths):
    for p in paths:
        files = [p]
        if os.path.isdir(p):
            files = []
            for root, dirs, fs in os.walk(p):
                dirs[:] = [d for d in dirs if d != ".git"]
                files += [os.path.join(root, f) for f in fs]
        for fp in files:
            with open(fp, "rb") as f:
                yield _rel(fp), f.read()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--staged", action="store_true")
    g.add_argument("--tracked", action="store_true")
    g.add_argument("--history", action="store_true")
    ap.add_argument("paths", nargs="*")
    a = ap.parse_args()
    allow = load_allowlist()
    deny, deny_path = load_denylist()
    if not deny:
        print(f"check_sensitive: WARNING - denylist not found at {deny_path}; only patterns are checked.", file=sys.stderr)
    if a.staged:
        items = iter_staged()
    elif a.tracked:
        items = iter_tracked()
    elif a.history:
        items = iter_history()
    else:
        items = iter_paths(a.paths or ["."])
    bad = 0
    n = 0
    for path, data in items:
        n += 1
        probs = check_blob(path.split(" @ ")[0], data, allow, deny)
        if probs:
            bad += 1
            for p in probs[:5]:
                print(f"BLOCKED {path}: {p}", file=sys.stderr)
            if len(probs) > 5:
                print(f"BLOCKED {path}: ... and {len(probs) - 5} more", file=sys.stderr)
    print(f"check_sensitive: {n} file(s) checked, {bad} with problems.", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
