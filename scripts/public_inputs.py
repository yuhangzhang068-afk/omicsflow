"""Verify public input archives independently of downstream execution."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import time
from urllib.parse import urlsplit

SOURCES={'raw.githubusercontent.com','cdn.jsdelivr.net','ftp.ncbi.nlm.nih.gov',
         'cf.10xgenomics.com','exampledata.scverse.org'}


def validate(item,cache):
    relative=Path(item['path'])
    path=cache/relative
    if (not relative.parts or relative.is_absolute() or '..' in relative.parts
            or path.resolve()!=path or not path.is_relative_to(cache)):
        raise ValueError('Path outside external cache')
    if not re.fullmatch('[a-f0-9]{64}',item['sha256']) or not 0<item['bytes']<=500_000_000:
        raise ValueError('Invalid size or digest')
    if not item['urls']:
        raise ValueError('Missing download source')
    for url in item['urls']:
        u=urlsplit(url)
        if u.scheme!='https' or u.netloc not in SOURCES or u.query or u.fragment:
            raise ValueError('Untrusted source')
    return path


def matches(path,item):
    if not path.is_file() or path.stat().st_size!=item['bytes']:
        return False
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()==item['sha256']


def verify(cache,item,online=False):
    path=validate(item,cache)
    if path.exists() and not matches(path,item):
        return 'cache mismatch',None
    if not online:
        return ('cached' if path.exists() else 'missing'),None
    path.parent.mkdir(exist_ok=True,parents=True)
    for url in item['urls']:
        with tempfile.NamedTemporaryFile(dir=path.parent) as tmp:
            # Fetch full content so an HTML error page returned with HTTP 200 fails too.
            cmd=['curl','--fail','--silent','--location','--proto','=https','--proto-redir','=https',
                 '--connect-timeout','15','--max-time','300','--max-filesize',str(item['bytes']),
                 '--output',tmp.name,url]
            if subprocess.run(cmd).returncode or not matches(Path(tmp.name),item):
                continue
            if not path.exists():
                os.link(tmp.name,path)
            return 'verified',url
    return 'source unavailable or mismatch',None


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--online',action='store_true')
    args=parser.parse_args()
    cache=Path(os.environ['OMICSFLOW_CACHE'])
    catalog=json.loads(Path('datasets/public_inputs.json').read_text())
    rows=[]
    seen=set()
    for key,group in catalog.items():
        for item in group['files']:
            if item['path'] in seen:
                raise ValueError('Repeated input destination')
            seen.add(item['path'])
            start=time.monotonic()
            status,url=verify(cache,item,args.online)
            rows.append(dict(dataset=key,path=item['path'],status=status,source=url,
                             elapsed_seconds=round(time.monotonic()-start,3),sha256=item['sha256'],bytes=item['bytes']))
            print(key,item['path'],status,flush=True)
    report=cache/('public-online.json' if args.online else 'public-local.json')
    report.write_text(json.dumps(rows,indent=2)+'\n')
    return int(not rows or any(r['status'] not in ('cached','verified') for r in rows))


if __name__=='__main__':
    raise SystemExit(main())
