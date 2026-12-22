"""Verify installed conda artifacts or rebuild into a new external prefix."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess
from scripts.verify_control import compare

LOCK_DIR=Path('environments')


def manifests():
    for name in ('control','python311'):
        path=LOCK_DIR/(name+'-osx-arm64.artifacts.json')
        yield name,json.loads(path.read_text())
    for kind in ('native','extra'):
        path=LOCK_DIR/(kind+'-osx-arm64.json')
        if kind=='extra' and not path.exists():
            continue
        for parts in json.loads(path.read_text()).values():
            for key,row in parts.items():
                if not re.fullmatch('[a-z0-9-]+',key):
                    raise ValueError('Invalid environment name')
                if row['status']=='installed':
                    yield 'native-'+key,row['builds']


def explicit(builds):
    if not builds:
        raise ValueError('Empty manifest')
    lines=['@EXPLICIT']
    for key,row in sorted(builds.items()):
        group,package=key.split('::')
        name,pin=package.split('==')
        version,build=pin.split('=')
        if not re.fullmatch(r'(bioconda|conda-forge)/(osx-arm64|noarch)',group):
            raise ValueError('Unexpected channel or platform')
        if not all(re.fullmatch(r'[A-Za-z0-9_.+!-]+',s) for s in (name,version,build)):
            raise ValueError('Invalid package pin')
        url=f'https://conda.anaconda.org/{group}/{name}-{version}-{build}'
        if row['url'] not in (url+'.conda',url+'.tar.bz2') or not re.fullmatch('[a-f0-9]{64}',row['sha256']):
            raise ValueError('Invalid archive identity for '+name)
        lines.append(row['url']+'#'+row['sha256'])
    return '\n'.join(lines)+'\n'


def verify(prefix,builds):
    explicit(builds)
    if not (prefix/'conda-meta/history').is_file():
        raise ValueError('Missing transaction history')
    records=[json.loads(p.read_text()) for p in (prefix/'conda-meta').glob('*.json')]
    actual=compare(builds,records)
    if actual!=builds:
        raise ValueError('Archive URL or SHA-256 does not match lock')
    return len(actual)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--replay',help='Recreate this locked environment in a clean external directory')
    p.add_argument('--offline',action='store_true')
    opts=p.parse_args()
    root=Path(os.environ['CONDA_ENVS_PATH'])
    entries=dict(manifests())
    if opts.replay:
        builds=entries[opts.replay]
        prefix=root/('replay-'+opts.replay)
        if prefix.is_symlink():
            raise ValueError('Unexpected replay symlink')
        if not prefix.exists():
            lock=Path(os.environ['TMPDIR'])/(prefix.name+'.explicit')
            lock.write_text(explicit(builds))
            args=['conda','create','--yes','--no-default-packages','--prefix',str(prefix),'--file',str(lock)]
            if opts.offline:
                args.append('--offline')
            env=dict(os.environ,PATH=str(prefix/'bin')+os.pathsep+os.environ['PATH'])
            subprocess.run(args,check=True,env=env)
        else:
            print('Existing prefix, checking only')
        print(prefix.name,verify(prefix,builds),'verified')
    else:
        for name,builds in entries.items():
            print(name,verify(root/name,builds),'verified',flush=True)


if __name__=='__main__':
    main()
