"""Fetch official archives into the external cache. Heavy installation is serial."""
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
from urllib.parse import urlparse


def filename(row):
    url=urlparse(row['URL'])
    name=row['Package']
    if (url.scheme!='https' or url.netloc not in {'cloud.r-project.org','bioconductor.org'}
            or not re.fullmatch(r'[A-Za-z][A-Za-z0-9.]*',name)
            or not re.fullmatch('[0-9a-f]{32}',row['MD5sum'])
            or not re.fullmatch('[0-9.-]+',row['Version'])
            or '..' in url.path.split('/') or url.query or url.fragment):
        raise ValueError('Invalid archive record '+name)
    file=Path(url.path).name
    if file not in [name+'_'+row['Version']+ext for ext in ('.tgz','.tar.gz')]:
        raise ValueError('Wrong filename '+file)
    return file


def digest(path,algorithm):
    with path.open('rb') as f:
        return hashlib.file_digest(f,algorithm).hexdigest()


def acquire(root,row):
    dest=root/filename(row)
    if not dest.is_file() or digest(dest,'md5')!=row['MD5sum']:
        partial=dest.with_suffix(dest.suffix+'.part')
        cmd=['curl','-fsSL','--proto','=https','--connect-timeout','15','--max-time','240',
             '--retry','2','--max-filesize','450000000','-o',str(partial),row['URL']]
        rc=subprocess.run(cmd).returncode
        if rc:
            return dict(**row,status='curl exit '+str(rc))
        if digest(partial,'md5')!=row['MD5sum']:
            return dict(**row,status='index checksum mismatch')
        partial.replace(dest)
    return dict(**row,status='verified',sha256=digest(dest,'sha256'),bytes=dest.stat().st_size)


def main():
    root=Path(os.environ['OMICSFLOW_ROOT'])/'Rarchives'
    batch=os.environ.get('OMICSFLOW_R_BATCH','initial')
    prefix={'initial':'','github':'github-','secondary':'secondary-'}[batch]
    with (root/(prefix+'plan.csv')).open() as f:
        plan=list(csv.DictReader(f))
    if not plan or len({filename(r) for r in plan})!=len(plan):
        raise ValueError('Empty or duplicated download plan')
    with ThreadPoolExecutor(4) as pool:
        jobs=[pool.submit(acquire,root,r) for r in plan]
        results=[]
        for job in jobs:
            record=job.result()
            results.append(record)
            print(len(results),record['Package'],record['status'],flush=True)
            (root/(prefix+'sources.json')).write_text(json.dumps(results,indent=2)+'\n')
    print('Total bytes',sum(r.get('bytes',0) for r in results))
    return int(any(r['status']!='verified' for r in results))


if __name__=='__main__':
    raise SystemExit(main())
