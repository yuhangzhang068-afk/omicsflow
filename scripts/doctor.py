"""Run offline smoke probes. Never run a shell pipeline from a CSV field."""
import ast
import csv
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def read_catalog():
    with (ROOT/'docs/TOOLING_MATRIX.csv').open() as f:
        rows = list(csv.DictReader(f))
    names = {r['工具名'] for r in rows}
    if len(names) != len(rows) or not rows:
        raise ValueError('Duplicate or missing tool inventory')
    return rows


def python_probe(cmd):
    program, flag, imports = shlex.split(cmd)
    if program != 'python' or flag != '-c':
        raise ValueError('Expected a Python import')
    nodes = ast.parse(imports).body
    if not nodes or not all(isinstance(n,(ast.Import,ast.ImportFrom)) for n in nodes):
        raise ValueError('Only imports are accepted')
    return imports


def native_executable(root, groups, package, executable, expected=None):
    if not re.fullmatch(r'[\w.-]+',executable):
        raise ValueError('Invalid executable name')
    mismatches=set()
    for entries in groups.values():
        for prefix,entry in entries.items():
            if entry['status']!='installed' or not re.fullmatch(r'[a-z0-9-]+',prefix):
                continue
            requested={name.split('=')[0] for name in entry['requested']}
            if package.lower() not in requested:
                continue
            directory=root/('native-'+prefix)
            if expected:
                ids=[k for k in entry.get('builds',{}) if '::'+package.lower()+'==' in k]
                if len(ids)!=1:
                    continue
                pin=ids[0].split('::')[1]
                actual=pin.split('==')[1].split('=')[0]
                if actual!=expected:
                    mismatches.add(actual)
                    continue
                record=directory/'conda-meta'/(pin.replace('==','-').replace('=','-')+'.json')
                if not record.is_file():
                    continue
                installed=json.loads(record.read_text())
                if installed.get('sha256')!=entry['builds'][ids[0]]['sha256'] or installed.get('version')!=expected:
                    continue
            path=directory/'bin'/executable
            if path.is_file() and path.resolve().is_relative_to(root.resolve()) and os.access(path,os.X_OK):
                return path
    if mismatches:
        raise ValueError('expected '+expected+', found '+','.join(sorted(mismatches)))
    return None


def python_executable(root, profiles, tool):
    matches=[key for key,r in profiles.items() if tool in r['tools'] and r['status']=='installed']
    if len(matches)!=1 or not re.fullmatch(r'[a-z0-9-]+',matches[0]):
        return None
    exe=root/matches[0]/'bin/python'
    if exe.is_file() and os.access(exe,os.X_OK):
        return exe
    return None


def run(args, timeout=60, env=None):
    try:
        p = subprocess.run(args, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                           cwd=ROOT, timeout=timeout, errors='replace',env=env)
        return p.returncode, p.stdout
    except (OSError,subprocess.TimeoutExpired) as e:
        return 1, str(e)


def python_results(rows,profiles):
    groups={}
    results={}
    for r in rows:
        if r['类型']!='PyPI' or not r['许可依据'] or not r['许可证'] or 'UNRESOLVED' in r['许可证']:
            continue
        name=r['工具名']
        interp=python_executable(Path(os.environ['OMICSFLOW_ROOT'])/'python',profiles,name)
        if not interp:
            results[name]=(False,'missing verified Python profile')
            continue
        task=dict(name=name,package=r['实现'],version=r['核对版本'],commit=r['提交号'],
                  imports=python_probe(r['冒烟测试方法']))
        groups.setdefault(interp,[]).append(task)
    for interp,tasks in groups.items():
        rc,out=run([str(interp),'-I','scripts/python_smoke.py',json.dumps(tasks)],timeout=300)
        pairs=[json.loads(line.removeprefix('OMICSFLOW_PROBE ')) for line in out.splitlines()
               if line.startswith('OMICSFLOW_PROBE ')] if not rc else []
        if [row[0] for row in pairs]!=[task['name'] for task in tasks]:
            for task in tasks:
                results[task['name']]=(False,'profile incomplete or timed out')
            continue
        for name,status in pairs:
            results[name]=(status=='imported',status)
    return results



def format_probe(name,tool,env):
    with tempfile.TemporaryDirectory(dir=os.environ['TMPDIR']) as tmp:
        base=Path(tmp)
        if name=='bedGraphToBigWig':
            env=dict(env,DYLD_LIBRARY_PATH=str(tool.parent.parent/'lib'))
            (base/'data.bg').write_text('track1\t0\t1\t1.25\n')
            (base/'sizes').write_text('track1\t10\n')
            target=base/'out.bw'
            rc,_=run([str(tool),str(base/'data.bg'),str(base/'sizes'),str(target)],env=env)
            if not rc and target.is_file() and target.read_bytes()[:4]==bytes.fromhex('26fc8f88'):
                return True,'BigWig header verified'
        elif name=='Picard MarkDuplicates':
            src=base/'input.sam'
            src.write_text('@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:ref\tLN:50\n@RG\tID:test\tSM:test\tLB:test\n'
                           'probe\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\tRG:Z:test\n')
            dst=base/'output.sam'
            report=base/'metrics'
            rc,_=run([str(tool),'-Xmx512m','MarkDuplicates','I='+str(src),'O='+str(dst),
                      'M='+str(report),'TMP_DIR='+tmp],env=env)
            if (not rc and dst.is_file() and report.is_file() and '\nprobe\t4\t' in dst.read_text()
                    and 'UNMAPPED_READS' in report.read_text()):
                return True,'SAM record and duplicate metrics verified'
        return False,'file conversion or validation failed'

def probe(r, r_status, native=None, python_status=None):
    env=None
    name = r['工具名']
    if not r['许可依据'] or not r['许可证'] or 'UNRESOLVED' in r['许可证']:
        return False, 'license unresolved'
    if r['核对层级']=='R':
        return r_status.get(r['实现'],(False,'R smoke not recorded'))
    cmd = r['冒烟测试方法']
    if name.startswith('nf-core/') or cmd.startswith('核对'):
        return False, 'requires local data, workflow or terms evidence'
    if r['类型']=='PyPI':
        return (python_status or {}).get(name,(False,'Python smoke not recorded'))
    else:
        file_tools={'Picard MarkDuplicates':'picard','bedGraphToBigWig':'bedGraphToBigWig'}
        if name in file_tools:
            if native is None or r['类型']!='conda':
                return False,'missing file probe prefix'
            args=[file_tools[name]]
        else:
            args=shlex.split(cmd)
        if name not in file_tools and (not args or not re.fullmatch(r'[\w.-]+',args[0]) or args[-1] not in {
                '-h','--help','-v','--version','-version','version'}):
            return False, 'unsupported probe'
        if name in ('Nextflow','Snakemake','mamba'):
            args[0]=str(Path(os.environ['OMICSFLOW_CONTROL'])/'bin'/args[0])
        elif r['类型']=='conda' and native is not None:
            tool=native_executable(Path(os.environ['CONDA_ENVS_PATH']),native,r['实现'],args[0],r['核对版本'])
            if tool is None:
                return False,'missing from native prefixes'
            args[0]=str(tool)
            env=dict(os.environ,PATH=str(tool.parent)+os.pathsep+os.environ['PATH'],CONDA_PREFIX=str(tool.parent.parent))
            jvm=tool.parent.parent/'lib/jvm'
            if (jvm/'bin/java').is_file():
                env['JAVA_HOME']=str(jvm)
            if name in ('Picard MarkDuplicates','bedGraphToBigWig'):
                return format_probe(name,tool,env)
        if not shutil.which(args[0]):
            return False, 'executable missing'
    rc,out = run(args,env=env,timeout=180 if name=='qcatch' else 60)
    if rc:
        return False,'probe exit '+str(rc)
    if name=='SINTAX' and '--sintax' not in out:
        return False,'VSEARCH missing SINTAX'
    return True,'CLI responded'


def main():
    os.environ.update(NXF_OFFLINE='true', NXF_DISABLE_CHECK_LATEST='true')
    rows = read_catalog()
    r_env=os.environ.copy()
    if 'OMICSFLOW_R_LD_PATH' in r_env:
        r_env['R_LD_LIBRARY_PATH']=r_env['OMICSFLOW_R_LD_PATH']
    rc,out = run(['Rscript','--vanilla','scripts/doctor.R'],600,env=r_env)
    status = {pkg:(ok=='OK',reason.strip()) for ok,pkg,reason in
              re.findall(r'^(OK|FAIL) (\S+) (.+)$',out,re.M)}
    inventory=ROOT/'environments/native-osx-arm64.json'
    native=json.loads(inventory.read_text()) if inventory.exists() else {}
    extras=ROOT/'environments/extra-osx-arm64.json'
    if extras.exists():
        native.update(json.loads(extras.read_text()))
    profile_file=ROOT/'environments/python-install.json'
    profiles=json.loads(profile_file.read_text()) if profile_file.exists() else {}
    python_status=python_results(rows,profiles)
    results = []
    for r in rows:
        try:
            passed, summary = probe(r,status,native,python_status)
        except (ValueError, SyntaxError) as e:
            passed, summary = False,str(e)
        results.append(dict(name=r['工具名'],passed=passed,summary=summary))
        if not passed:
            print('FAIL',r['工具名'],summary)
    failed = sum(not r['passed'] for r in results)
    file=ROOT/'.cache/doctor.json'
    file.parent.mkdir(exist_ok=True)
    file.write_text(json.dumps(dict(r_exit=rc,tools=results),indent=2,ensure_ascii=False)+'\n')
    print(f"R dependencies {sum(ok for ok,_ in status.values())}/{len(status)}")
    print(f"Tool probes {len(rows)-failed}/{len(rows)}; failed {failed}")
    return int(bool(rc or failed or not status))


if __name__=='__main__':
    sys.exit(main())
