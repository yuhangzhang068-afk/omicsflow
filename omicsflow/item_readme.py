"""Render one item's six-section guide from its actual output directory."""
import csv
import json
from pathlib import Path
import re
import sysconfig

from jinja2 import Environment, StrictUndefined

TEMPLATES = Path(__file__).resolve().parents[1] / 'docs/readme_templates'
if not TEMPLATES.is_dir():
    TEMPLATES = Path(sysconfig.get_path('data')) / 'share/omicsflow/readme_templates'


def checked(value):
    if not isinstance(value,str) or not value.strip() or re.search(
            r'[\r\n`<>]|\{\{|待实现|待核实|待填写|\b(TBD|TODO|placeholder)\b',value,re.I):
        raise ValueError('Missing or invalid metadata')
    return value.strip()


def inventory(root, files):
    if not isinstance(files,dict) or root.is_symlink() or not root.is_dir():
        raise ValueError('Expected a real output directory')
    children = list(root.iterdir())
    if any(child.is_symlink() for child in children):
        raise ValueError('Links are not delivery files')
    actual = {p.name+('/' if p.is_dir() else '') for p in children if p.name!='README.md'}
    if set(files)!=actual:
        raise ValueError('Run inventory differs from disk')
    lines = []
    for name, meta in sorted(files.items()):
        path = root/name
        lines.append(f"- `{checked(name)}`")
        lines.append('  '+checked(meta.get('title')))
        if path.is_dir():
            continue
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f'{name}: empty or invalid output')
        if path.suffix.lower() not in ('.csv','.tsv'):
            continue
        with path.open(encoding='utf-8-sig', newline='') as fh:
            reader = csv.reader(fh,delimiter='\t' if path.suffix.lower()=='.tsv' else ',')
            header = next(reader,[])
            first = next(reader,[])
        columns = meta.get('columns')
        if (not header or len(header)!=len(set(header)) or len(first)!=len(header)
                or not isinstance(columns,dict) or set(columns)!=set(header)):
            raise ValueError(f'{name}: header and column definitions differ')
        for column in header:
            lines.append(f"  - `{checked(column)}` {checked(columns[column])}")
    return '\n'.join(lines)


def render(directory, modality, record):
    """Require runtime evidence. Never infer methods from a planned tool name."""
    if not re.fullmatch('[a-z_]+', modality) or not re.fullmatch('[A-Z]{2}[0-9]+',record['id']):
        raise ValueError('Invalid template key')
    for key,kind in [('method',str),('inputs',list),('params',dict),('versions',dict),
                     ('files',dict),('references',list)]:
        if not record.get(key) or not isinstance(record[key],kind):
            raise ValueError(f'{key}: missing run evidence')
    source = (TEMPLATES / modality / (record['id']+'.md')).read_text()
    template = Environment(undefined=StrictUndefined, keep_trailing_newline=True).from_string(
        re.sub(r'<!-- 复核项目 .*? -->\n','',source))
    runtime = {
        'method':checked(record['method']),
        'software':'本次使用 '+'、'.join(checked(k)+' '+checked(v) for k,v in record['versions'].items())+'。',
        'inputs':'输入为'+'、'.join(checked(x) for x in record['inputs'])+'。',
        'parameters':'本次运行记录\n\n'+'\n'.join(
            f"- `{checked(k)}` = `{checked(json.dumps(v,ensure_ascii=False,allow_nan=False))}`"
            for k,v in record['params'].items()),
        'inventory':inventory(Path(directory),record['files']),
        'references':'\n'.join('- '+checked(x) for x in record['references']),
    }
    return template.render(runtime=runtime)
