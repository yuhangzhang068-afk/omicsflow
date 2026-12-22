"""Resolve project Python tools in external virtualenvs without changing host packages."""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import subprocess
import yaml

MATRIX=Path('docs/TOOLING_MATRIX.csv')
GROUPS={
    'mass':['pyOpenMS'],
    'ms2':['MS2Query'],
    'copy-number':['infercnvpy'],
    'scanpy':['scanpy','PAGA'],
    'single':['BBKNN','scrublet','CellTypist','scVelo','Scanorama'],
    'latent':['scVI','scANVI','CellAssign','Stereoscope','cell2location'],
    'squidpy':['Squidpy'],
    'spatial':['SpaGCN','CellCharter','bin2cell','Tangram'],
    'signals':['CellPhoneDB','pySCENIC'],
    'imaging':['Cellpose'],
    'spatialde':['SpatialDE'],
    'composition':['scCODA'],
    'stagate':['STAGATE'],
}
SOURCE_NAMES={'Tangram':'tangram-sc','CellTypist':'celltypist','scrublet':'scrublet','STAGATE':'STAGATE'}


def requirement(row):
    name=row['实现']
    version=row['核对版本']
    if version and re.fullmatch(r'[\w.-]+',version):
        return name+'=='+version
    sha=row['提交号']
    link=re.fullmatch(r'https://github.com/([\w.-]+/[\w.-]+)/blob/([0-9a-f]{40})/.+',row['许可依据'])
    if not link or sha!=link[2] or name not in SOURCE_NAMES:
        raise ValueError('Missing pin '+name)
    return f'{SOURCE_NAMES[name]} @ https://github.com/{link[1]}/archive/{sha}.zip'


def profiles():
    with MATRIX.open() as stream:
        records={r['工具名']:r for r in csv.DictReader(stream) if r['类型']=='PyPI'}
    inputs=yaml.safe_load(Path('environments/analysis.yml').read_text())['dependencies']
    pip=next(x['pip'] for x in inputs if isinstance(x,dict))
    plan={}
    for group,names in GROUPS.items():
        specs=sorted({requirement(records[n]) for n in names})
        plan[group]=dict(tools=names,requirements=specs)
    known={line.split('==')[0].split(' @ ')[0].lower() for row in plan.values() for line in row['requirements']}
    plan['matchms']=dict(tools=[],requirements=['matchms>=0.32','spectrum_utils>=0.3.2','numpy>=2.2.0'])
    plan['analysis']=dict(tools=[],requirements=sorted(set(pip)-known))
    if sorted(records)!=sorted(n for names in GROUPS.values() for n in names):
        raise ValueError('Unassigned tool in matrix')
    for group,row in plan.items():
        row['python']={'copy-number':'3.13','scanpy':'3.13','squidpy':'3.13','ms2':'3.11','composition':'3.10','stagate':'3.10'}.get(group,'3.12')
    return plan


def execute(group,plan):
    root=Path(os.environ['OMICSFLOW_ROOT'])/'python'
    root.mkdir(exist_ok=True)
    prefix=root/group
    exe=prefix/'bin/python'
    logs=root/(group+'.log')
    envs=Path(os.environ['CONDA_ENVS_PATH'])
    interpreters={'3.10':'native-variation','3.11':'python311','3.12':'control','3.13':'native-read-qc'}
    control=envs/interpreters[plan['python']]/'bin'/('python'+plan['python'])
    if not control.is_file():
        return 'missing interpreter '+plan['python']
    if exe.exists():
        actual=subprocess.check_output([str(exe),'-I','-c','import sys; print("%s.%s"%sys.version_info[:2])'],text=True).strip()
        if actual!=plan['python']:
            return 'interpreter mismatch '+actual
    lock=Path('environments/python')/(group+'.lock')
    lock.parent.mkdir(exist_ok=True)
    source=root/(group+'.in')
    source.write_text('\n'.join(plan['requirements'])+'\n')
    env=dict(os.environ,UV_PYTHON_INSTALL_DIR=str(root/'managed'),UV_PYTHON_DOWNLOADS='never',
             UV_LINK_MODE='hardlink',UV_CONCURRENT_BUILDS='1',UV_CONCURRENT_INSTALLS='1',
             UV_CONCURRENT_DOWNLOADS='4',UV_HTTP_TIMEOUT='90')
    commands=[]
    if not exe.exists():
        commands.append(['uv','venv','--python',str(control),str(prefix)])
    commands.append(['uv','pip','compile','--python',str(exe),'--generate-hashes','--no-header',
                     '--no-annotate','--output-file',str(lock),str(source)])
    commands.append(['uv','pip','install','--python',str(exe),'--require-hashes','--no-deps','-r',str(lock)])
    commands.append(['uv','pip','check','--python',str(exe)])
    with logs.open('w') as f:
        for cmd in commands:
            try:
                process=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=1200,env=env)
            except subprocess.TimeoutExpired:
                return 'timeout'
            if process.returncode:
                return 'failed '+' '.join(cmd[:3])
    return 'installed'


def main():
    p=argparse.ArgumentParser()
    p.add_argument('groups',nargs='*')
    p.add_argument('--install',action='store_true')
    args=p.parse_args()
    plan=profiles()
    if not args.install:
        print(json.dumps(plan,indent=2))
        return 0
    results=Path('environments/python-install.json')
    data=json.loads(results.read_text()) if results.exists() else {}
    groups=args.groups or list(plan)
    for group in groups:
        status=execute(group,plan[group])
        data[group]=dict(**plan[group],status=status)
        print(group,status,flush=True)
        results.write_text(json.dumps(data,indent=2)+'\n')
    return int(any(data[g]['status']!='installed' for g in groups))


if __name__=='__main__':
    raise SystemExit(main())
