"""Second parser and matching engine. No changes to the adjacent verifier."""
from pathlib import Path
import argparse
import hashlib
import json
from urllib.parse import urlparse

from crosscheck import sources
from scripts.verify_dossier import DOC, CACHE, BROWSER, digest, body


class Snapshots:
    offline = True

    def __init__(self):
        self.hashes = {}

    def fetch(self, url):
        uri = urlparse(url)
        browser = uri.hostname == BROWSER
        path = CACHE / (Path(uri.path).name if browser else digest(url))
        try:
            raw = path.read_text()
            self.hashes[url] = digest(raw)
            result = body(url, raw)
        except (ValueError, KeyError, OSError, IndexError, TypeError):
            return sources.FetchResult(url, 'needs_browser' if browser else 'unreachable')
        return sources.FetchResult(url,'ok',result,'Chrome innerText' if browser else 'HTTP snapshot')


def validate(entries, audit):
    seen = [(r['id'], r['quote'], r['urls']) for r in entries]
    expected = [('E-'+r['id'], r['quote'], [r['url']]) for r in audit['quotes']]
    if not seen or seen != expected or digest(DOC.read_text()) != audit['dossier_sha256']:
        raise ValueError('Source and parser coverage differ. Refresh both audits.')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--live', action='store_true', help='Use the upstream HTTP client with its own cache')
    args = parser.parse_args()
    audit = json.loads(DOC.with_name('QUOTE_AUDIT.json').read_text())
    fetcher = sources.Fetcher('.cache/crosscheck',timeout=18) if args.live else Snapshots()
    report = sources.verify_dossier(DOC,fetcher,workers=3)
    validate(report['entries'],audit)
    print(report['counts'])
    report.update(engine='crosscheck.sources.verify_dossier',
                  module_sha256=hashlib.sha256(Path(sources.__file__).read_bytes()).hexdigest(),
                  dossier_sha256=audit['dossier_sha256'])
    if not args.live:
        report['snapshot_sha256']=fetcher.hashes
    name='CROSSCHECK_HTTP.json' if args.live else 'CROSSCHECK_SNAPSHOTS.json'
    DOC.with_name(name).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    return int(any(r['status']!='VERBATIM' for r in report['entries']))


if __name__=='__main__':
    raise SystemExit(main())
