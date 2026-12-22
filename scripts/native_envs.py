"""Install isolated native prefixes, retaining an explicit failure for every unresolved requirement."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys

import yaml
from scripts.verify_control import compare


def groups():
    result={}
    for lock in sorted(Path('environments').glob('*-linux-64.lock.yml')):
        group=lock.name.removesuffix('-linux-64.lock.yml')
        specs=yaml.safe_load(lock.with_name(group+'.yml').read_text())['dependencies']
        result[group]=specs
    return result


def supplement():
    return yaml.safe_load(Path('environments/native-supplement.yml').read_text())


def reconcile():
    names={'salmon','bcftools','samtools','mafft','bracken'}
    with Path('docs/TOOLING_MATRIX.csv').open() as stream:
        versions={r['实现'].lower():r['核对版本'] for r in csv.DictReader(stream)
                  if r['类型']=='conda' and r['实现'].lower() in names}
    if versions.keys()!=names or not all(re.fullmatch(r'[a-z0-9.]+',v) for v in versions.values()):
        raise ValueError('Missing matrix pin')
    return {'extra-pinned':[k+'='+versions[k] for k in sorted(names)]}


def command(root,group,packages):
    if not re.fullmatch(r'[a-z0-9-]+',group):
        raise ValueError(group)
    return ['conda','create','--use-index-cache','--repodata-fn','repodata.json','--yes','--platform','osx-arm64','--override-channels',
            '-c','conda-forge','-c','bioconda','--prefix',str(root/('native-'+group)),*packages]


def snapshot(prefix,specs):
    records=[json.loads(p.read_text()) for p in (prefix/'conda-meta').glob('*.json')]
    installed={r['name']:r['version'] for r in records}
    for spec in specs:
        name,_,version=spec.partition('=')
        if name not in installed or (version and not (installed[name]+'.').startswith(version+'.')):
            raise ValueError('Missing direct requirement '+spec)
    if any(r['subdir'] not in ('osx-arm64','noarch') for r in records):
        raise ValueError('Non-native package found')
    return compare([r['url'].split('/')[-3]+'/'+r['subdir']+'::'+r['name']+'=='+r['version']+'='+r['build']
                    for r in records],records)


def install(root,key,specs,logdir):
    prefix=root/('native-'+key)
    log=logdir/(key+'.log')
    print('Checking',key,specs,flush=True)
    if not (prefix/'conda-meta/history').exists():
        try:
            with log.open('w') as stream:
                env=dict(os.environ,PATH=str(prefix/'bin')+os.pathsep+os.environ['PATH'])
                run=subprocess.run(command(root,key,specs),stdout=stream,stderr=subprocess.STDOUT,
                                   timeout=1200,env=env)
        except subprocess.TimeoutExpired:
            return {key:dict(requested=specs,status='timeout')}
        if run.returncode:
            text=log.read_text(errors='replace').lower()
            unsat=any(k in text for k in ('could not solve','incompatible','does not exist','unsatisfiable','packagesnotfounderror'))
            if unsat and len(specs)>1:
                mid=len(specs)//2
                return {**install(root,key+'-a',specs[:mid],logdir),
                        **install(root,key+'-b',specs[mid:],logdir)}
            return {key:dict(requested=specs,status='unsatisfiable' if unsat else 'install failed')}
    try:
        builds=snapshot(prefix,specs)
    except ValueError as error:
        print(key,str(error)[:240],flush=True)
        return {key:dict(requested=specs,status='invalid environment')}
    print(key,len(builds),'builds verified',flush=True)
    return {key:dict(requested=specs,status='installed',builds=builds)}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('groups',nargs='*')
    args=parser.parse_args()
    extra=bool(args.groups and args.groups[0].startswith('extra-'))
    all_groups={**supplement(),**reconcile()} if extra else groups()
    root=Path(os.environ['CONDA_ENVS_PATH'])
    logs=Path(os.environ['OMICSFLOW_ROOT'])/'native-logs'
    logs.mkdir(exist_ok=True)
    path=Path('environments/extra-osx-arm64.json' if extra else 'environments/native-osx-arm64.json')
    results=json.loads(path.read_text()) if path.exists() else {}
    selected=args.groups or list(all_groups)
    for key in selected:
        if key not in all_groups:
            raise ValueError(key)
        results[key]=install(root,key,all_groups[key],logs)
        path.write_text(json.dumps(results,indent=2)+'\n')
    return int(any(row['status']!='installed' for key in selected for row in results[key].values()))


if __name__=='__main__':
    sys.exit(main())
