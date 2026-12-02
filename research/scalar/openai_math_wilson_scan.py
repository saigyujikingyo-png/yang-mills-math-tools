"""Scan both publisher snapshots' PDF texts. All downloaded material stays in --cache."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import sha1, sha256
import json
from pathlib import Path
import re
import subprocess
import tempfile
import time
from urllib.parse import quote, unquote
from urllib.request import Request, urlopen


INDEX = Path(__file__).resolve().parents[1] / "math_tools" / "frontier_2026"
EDITIONS = ("2026-12-02", "2026-10-06")
DASH = r"[\s\-‐‑‒–—−]+"
PATTERNS = {
    "yang_mills": rf"\byang{DASH}mills\b",
    "wilson_action_loop": rf"\bwilson{DASH}(?:loops?|actions?|plaquettes?|gauge|measure)\b",
    "stress_tensor": rf"\b(?:stress(?:{DASH}energy)?|energy{DASH}momentum){DASH}tensor\b",
    "ward_identity": rf"\bward(?:{DASH}takahashi)?{DASH}(?:identity|identities)\b",
    "reflection_positivity": rf"\breflection{DASH}positiv(?:ity|e)\b",
    "transfer_operator": rf"\btransfer{DASH}(?:matrix|matrices|operators?)\b",
    "spectral_gap": rf"\b(?:spectral|mass){DASH}gaps?\b",
    "bernstein_polynomial": rf"\bbernstein{DASH}polynomials?\b",
    "finite_size": rf"\bfinite{DASH}size{DASH}(?:criterion|criteria|estimate|bounds?|scaling)\b",
    "doubling": r"\b(?:doubling|dyadic)\b",
}
COMPILED = {key: re.compile(pattern, re.I) for key, pattern in PATTERNS.items()}


def fetch(url):
    for attempt in range(5):
        try:
            request = Request(url, headers={"User-Agent": "YM-Wilson-manuscript-audit"})
            with urlopen(request, timeout=75) as response:
                return response.read()
        except OSError:
            if attempt == 4:
                raise
            time.sleep(1 << attempt)


def fetch_tree(cache, commit):
    local = cache / f"preprints-tree-{commit}.json"
    if not local.exists():
        base = "https://api.github.com/repos/openai/math/git/trees/"
        root = json.loads(fetch(base + commit))
        subtree = next(x["sha"] for x in root["tree"] if x["path"] == "preprints")
        local.write_bytes(fetch(base + subtree + "?recursive=1"))
    tree = json.loads(local.read_bytes())
    if tree["truncated"]:
        raise ValueError("Incomplete recursive preprints tree")
    return {x["path"]: x["sha"] for x in tree["tree"] if x["type"] == "blob"}


def scan_blob(task):
    cache, blob, url = task
    pdf = cache / f"{blob}.pdf"
    txt = pdf.with_suffix(".txt")
    try:
        data = pdf.read_bytes() if pdf.exists() else fetch(url)
        if sha1(b"blob " + str(len(data)).encode() + b"\0" + data).hexdigest() != blob:
            raise ValueError("PDF digest differs from the publisher's Git blob")
        if not pdf.exists():
            pdf.write_bytes(data)
        if not txt.exists():
            result = subprocess.run(["pdftotext", "-layout", "-enc", "UTF-8", str(pdf), "-"],
                                    capture_output=True, check=True)
            txt.write_bytes(result.stdout)
        body = txt.read_bytes()
        source = body.decode("utf-8")
        words = len(source.split())
        hits = [key for key, pattern in COMPILED.items() if pattern.search(source)]
        return {"status": "ok" if words else "empty", "words": words,
                "text_sha256": sha256(body).hexdigest(), "hits": hits}
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        return {"status": "failed", "detail": str(exc), "hits": []}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path,
                        default=Path(tempfile.gettempdir()) / "ym-openai-math-wilson-scan")
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    editions = {}
    sources = {}
    for edition in EDITIONS:
        with (INDEX / f"openai-{edition}.tsv").open(encoding="utf-8") as source:
            entries = list(csv.DictReader(source, delimiter="\t"))
        commit = entries[0]["pinned_paper"].split("/blob/")[1].split("/")[0]
        paths = fetch_tree(args.cache, commit)
        indexed = []
        for entry in entries:
            relative = unquote(entry["pinned_paper"].split(f"/blob/{commit}/preprints/")[1])
            blob = paths[relative]
            sources.setdefault(blob, f"https://raw.githubusercontent.com/openai/math/{commit}"
                                     f"/preprints/{quote(relative)}")
            indexed.append((entry["family_id"], entry["manuscript"], blob))
        editions[edition] = indexed
    with ThreadPoolExecutor(args.workers) as pool:
        results = dict(zip(sources, pool.map(scan_blob, [(args.cache, blob, url)
                                                        for blob, url in sources.items()])))
    report = {"patterns": PATTERNS, "blobs": results, "editions": editions}
    (args.cache / "scan.json").write_text(json.dumps(report, ensure_ascii=False), encoding="utf-8")
    print("unique_pdf_blobs", len(results), "across both editions")
    failed = False
    for edition, entries in editions.items():
        stats = Counter(results[blob]["status"] for _, _, blob in entries)
        hits = Counter(key for _, _, blob in entries for key in results[blob]["hits"])
        print(edition, len(entries), dict(stats), {key: hits[key] for key in PATTERNS})
        failed |= stats["ok"] != len(entries)
    if failed:
        raise SystemExit(f"Some texts are unavailable. See {args.cache / 'scan.json'}")


if __name__ == "__main__":
    main()
