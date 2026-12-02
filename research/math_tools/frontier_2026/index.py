"""Rebuild the two complete bibliographic snapshots from the publisher's pinned maps."""
import argparse
import csv
import html
import re
from pathlib import Path
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parent
REPO = "https://github.com/openai/math"
INITIAL = "adc7f1241b42e322a6451854ab7e4b4c146bf78a"
CURRENT = "3344da59991ed94f9ba711217b29c1d760badfa6"
TITLE = re.compile(r'^(?:<a name="family-\d+"></a>)?\*\*(\d{3})\. (.*?)\*\*')
PAPER = re.compile(r'^&emsp;\[(.*)\]\((preprints/.+?\.pdf)\)')


def clean(s):
    return html.unescape(re.sub(r"<[^>]+>", "", s)).replace("$\x60", "$").replace("\x60$", "$")


def snapshot(text, revision):
    entries = []
    family = None
    for line in text.splitlines():
        if head := TITLE.match(line):
            family = (head[1], clean(head[2]).rstrip("."), "lean/docs/" in line)
        if paper := PAPER.match(line):
            if family is None:
                raise ValueError("Paper has no family")
            num, label, family_lean = family
            entries.append((num, label, clean(paper[1]), f"{REPO}/blob/{revision}/{paper[2]}",
                            f"{REPO}/blob/{revision}/lean/docs/{num}.md" if family_lean else ""))
    counts = re.search(r"\*\*(\d+) manuscripts covering (\d+) result families\.\*\*", text)
    if counts is None or (len(entries),len({r[0] for r in entries})) != tuple(map(int,counts.groups())):
        raise ValueError("Parsed count differs from the publisher's catalogue")
    if len({r[3] for r in entries}) != len(entries):
        raise ValueError("Duplicate manuscript URL")
    return entries


def write_snapshot(path, items):
    with path.open("w", newline="", encoding="utf-8") as f:
        out = csv.writer(f, delimiter="\t", lineterminator="\n")
        out.writerow(["family_id","family","manuscript","pinned_paper","family_Lean_guide_if_listed"])
        out.writerows(items)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--initial-file", type=Path, help="Optional local CONTENTS.md from the first pin")
    cli.add_argument("--current-file", type=Path, help="Optional local CONTENTS.md from the second pin")
    args = cli.parse_args()
    for date, sha, local in (("2026-10-06",INITIAL,args.initial_file),
                             ("2026-12-02",CURRENT,args.current_file)):
        if local:
            source = local.read_text(encoding="utf-8")
        else:
            url = f"https://raw.githubusercontent.com/openai/math/{sha}/CONTENTS.md"
            with urlopen(Request(url,headers={"User-Agent":"YM-math-bibliography"}), timeout=30) as r:
                source = r.read().decode("utf-8")
        items = snapshot(source, sha)
        write_snapshot(ROOT / f"openai-{date}.tsv",items)
        print(date, len(items), "entries,", len({r[0] for r in items}), "families")


if __name__ == "__main__":
    main()
