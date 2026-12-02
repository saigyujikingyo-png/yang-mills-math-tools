"""Poll a small public bibliography. No workspace contents are sent."""

import json
import re
import time
import urllib.request
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor
from html import unescape
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode

from library import STATE, read_json, write_changed

PUBLIC_HOURS = 48
SOURCES = {
    "Yang–Mills 公开核验仓": "https://api.github.com/repos/yang-mills-group/YM/commits?per_page=3",
    "Gaugefields.jl 独立代码": "https://api.github.com/repos/akio-tomiya/Gaugefields.jl/commits?per_page=3",
    "SDPB 独立代码": "https://api.github.com/repos/davidsd/sdpb/commits?per_page=3",
    "OpenAI 数学手稿": "https://api.github.com/repos/openai/math/commits?per_page=3",
    "Anthropic 费马形式化": "https://api.github.com/repos/anthropics/fermats-last-theorem/commits?per_page=3",
    "Anthropic formal-math": "https://api.github.com/repos/anthropics/formal-math/commits?per_page=3",
    "DeepMind Superhuman": "https://api.github.com/repos/google-deepmind/superhuman/commits?per_page=3",
    "DeepMind AlphaProof Nexus": "https://api.github.com/repos/google-deepmind/alphaproof-nexus-results/commits?per_page=3",
    "arXiv 数学物理": "https://rss.arxiv.org/rss/math-ph",
    "arXiv 格点": "https://rss.arxiv.org/rss/hep-lat",
    "INSPIRE 高能文献库": "https://inspirehep.net/api/literature?" + urlencode({
        "q": '(title:"Yang-Mills" and (title:lattice or title:"mass gap")) or (title:spectral and title:Euclidean)',
        "sort": "mostrecent", "size": 12,
    }),
}
TERMS = re.compile(r"yang[\s–—-]*mills|mass gap|glueball|electric flux|wilson loop|lattice gauge|"
                   r"spectral (?:function|densit|reconstruction)|semidefinite|reflection posi", re.I)


def clean(value):
    return " ".join(re.sub(r"<[^>]+>", " ", unescape(value)).split())


def fetch(task):
    label, url, previous = task
    headers = {"User-Agent": f"YM-research-library/1.0 (bibliography, {PUBLIC_HOURS}h polling)"}
    if previous.get("etag"):
        headers["If-None-Match"] = previous["etag"]
    now = time.time()
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=10) as r:
            raw = r.read(4_000_001)
            if len(raw) > 4_000_000:
                raise ValueError("公开源回复超过读取上限")
            etag = r.headers.get("ETag")
        if "api.github.com" in url:
            items = [{"title": clean(v["commit"]["message"].splitlines()[0])[:160], "url": v["html_url"]}
                     for v in json.loads(raw)]
            status = f"取得 {len(items)} 个近期提交"
        elif "inspirehep.net/api/literature" in url:
            hits = json.loads(raw)["hits"]["hits"]
            items = [{"title": clean(v["metadata"]["titles"][0]["title"])[:180],
                      "url": f"https://inspirehep.net/literature/{int(v['id'])}"}
                     for v in hits if v.get("metadata", {}).get("titles")]
            status = f"取得 {len(items)} 项近期文献记录"
        else:
            root = ET.fromstring(raw)
            entries = [e for e in root.iter() if e.tag.split("}")[-1] == "item"]
            items = []
            for e in entries:
                vals = {c.tag.split("}")[-1]: clean("".join(c.itertext())) for c in e}
                if TERMS.search(vals.get("title", "") + " " + vals.get("description", "")):
                    if vals.get("link", "").startswith(("https://arxiv.org/", "http://arxiv.org/")):
                        items.append({"title": vals["title"][:180], "url": vals["link"]})
            status = f"本次公告 {len(entries)} 篇，关键词命中 {len(items)} 篇"
        # Preserve previous candidates across days with no announcement.
        combined = {v["url"]: v for v in items + previous.get("items", [])}
        return label, {"status": status, "items": list(combined.values())[:20], "checked": now,
                       "etag": etag, "last_ok": now}
    except HTTPError as exc:
        if exc.code == 304:
            return label, {**previous, "checked": now, "last_ok": now,
                           "status": "公开源确认内容无更新"}
        error = f"HTTP {exc.code}"
    except (OSError, URLError, ValueError, ET.ParseError, KeyError, TypeError) as exc:
        error = type(exc).__name__
    return label, {**previous, "checked": now, "status": f"此次读取失败（{error}），保留上次候选"}


def update(force=False):
    cache = STATE / "feeds.json"
    prior = read_json(cache, {})
    now = time.time()
    tasks = [(name, url, prior.get(name, {})) for name, url in SOURCES.items()
             if force or now - prior.get(name, {}).get("checked", 0) >= PUBLIC_HOURS * 3600]
    if tasks:
        with ThreadPoolExecutor(max_workers=2) as pool:
            prior.update(dict(pool.map(fetch, tasks)))
        write_changed(cache, json.dumps(prior, ensure_ascii=False, indent=2) + "\n")
    return prior
