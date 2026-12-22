"""Verify this dossier's block quotations, adapting _briefs/tools/qverify.py."""
import argparse
import datetime
import hashlib
import html
import json
import re
import subprocess
import unicodedata
from pathlib import Path
from urllib.parse import urlparse

DOC = Path("docs/research/DOSSIER_OmicsFlow.md")
CACHE = Path(".cache/qv")
BROWSER = "reddit.sentinel-team.org"


def digest(s):
    return hashlib.sha256(s.encode()).hexdigest()


def norm(s):
    s = unicodedata.normalize("NFKC", html.unescape(s))
    s = s.translate(str.maketrans("“”‘’–—", "\"\"''--"))
    return re.sub(r"[\s\u200b`]+|\*\*", "", s).casefold()


def parse(text):
    sec = text.split("## 4. ", 1)[1].split("## 6. ", 1)[0]
    rows = re.findall(r"^\*\*E-(S\d-\d+[a-z]?)\*\*[^\n]*\n> “(.+)”\n> URL: (https://\S+) ｜抓取: (\d{4}-\d\d-\d\d)$", sec, re.M)
    if (not rows or len(set(r[0] for r in rows)) != len(rows)
            or len(rows) != sec.count("**E-") or sec.count("\n> ") != len(rows)*2+1):
        raise ValueError("Missing, malformed or duplicate quote. Inspect §§4–5.")
    return rows


def load(url, refresh):
    uri = urlparse(url)
    if uri.hostname == BROWSER:
        return (CACHE / Path(uri.path).name).read_text()
    if uri.hostname not in {"api.github.com", "www.gofair.foundation", "www.ga4gh.org",
                            "www.ncbi.nlm.nih.gov", "usegalaxy.org", "www.ebi.ac.uk", "itunes.apple.com"}:
        raise ValueError("Unexpected source")
    file = CACHE / digest(url)
    if refresh or not file.exists():
        raw = subprocess.check_output(["curl", "-fsSL", "--proto", "=https", "--compressed",
                                       "--max-time", "45", url])
        file.write_bytes(raw)
    return file.read_text()


def body(url, raw):
    host = urlparse(url).hostname
    if host == "api.github.com":
        return json.loads(raw)["body"]
    if host == "www.ebi.ac.uk":
        rec, = json.loads(raw)["resultList"]["result"]
        return rec["title"] + "\n" + (rec.get("abstractText") or "")
    if host == "usegalaxy.org":
        return re.search(r'<meta name="description" content="([^"]+)"', raw)[1]
    if host == BROWSER:
        if len(raw) < 2500 or "r/bioinformatics" not in raw:
            raise ValueError("NEEDS_BROWSER")
        return raw
    if host == "itunes.apple.com":
        return json.dumps(json.loads(raw)["results"], separators=(",", ":"))
    return re.sub("<[^>]+>", " ", re.sub(r"<(script|style)\b.*?</\1>", "", raw, flags=re.S | re.I))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--refresh", action="store_true")
    args = parser.parse_args()
    CACHE.mkdir(parents=True, exist_ok=True)
    doc = DOC.read_text()
    pages, results, repos = {}, [], []
    for sid, quote, url, date in parse(doc):
        method = "Chrome innerText" if urlparse(url).hostname == BROWSER else "HTTP"
        row = dict(id=sid, url=url, date=date, method=method, quote=quote)
        try:
            if url not in pages:
                pages[url] = norm(body(url, load(url, args.refresh)))
            page = pages[url]
            offset = page.find(norm(quote))
            row.update(offset=offset, sha256=digest(page),
                       status="MATCH" if offset >= 0 and 0 < len(quote) <= 60 else "REVIEW")
        except (OSError, ValueError, subprocess.SubprocessError, KeyError, TypeError, IndexError):
            row.update(status="NEEDS_BROWSER" if method != "HTTP" else "UNREACHABLE")
        results.append(row)
    for url in re.findall(r"\| (https://api.github.com/repos/[^ ]+) \|", doc.split("### 2.6 ")[1].split("### 2.7 ")[0]):
        try:
            meta = json.loads(load(url, args.refresh))
            if meta["full_name"].lower() == url.split("/repos/")[1].lower():
                repos.append(dict(url=url, pushed_at=meta["pushed_at"], license=(meta.get("license") or {}).get("spdx_id")))
        except (OSError, ValueError, subprocess.SubprocessError, KeyError):
            print("UNREACHABLE", url)
    bad = [r for r in results if r["status"] != "MATCH"]
    valid = {r["url"] for r in results if r["status"] == "MATCH"}
    official = {r["url"] for r in results if r["id"][1] in "12" and r["url"] in valid}
    extra = {r["url"] for r in repos}
    counts = dict(quotes=len(results), matches=len(results)-len(bad),
                  sources=len(valid | extra), S1_S2=len(official | extra), extra=len(extra))
    print(counts)
    for item in bad:
        print(item["id"], item["status"])
    report = dict(checked=datetime.date.today().isoformat(), dossier_sha256=digest(doc),
                  counts=counts, quotes=results, repositories=repos)
    DOC.with_name("QUOTE_AUDIT.json").write_text(json.dumps(report, indent=2, ensure_ascii=False)+"\n")
    return int(bool(bad) or counts["sources"] < 40 or counts["S1_S2"] < 20 or len(extra) < 4)


if __name__ == "__main__":
    raise SystemExit(main())
