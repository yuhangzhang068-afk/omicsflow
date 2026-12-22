"""Reconcile reference-page ordering and historical figure files. Never infer equivalence."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

import yaml
from scripts.stage_plan import PARITY

REPORT=PARITY/'vendor_evidence.json'
GUIDE=PARITY/'REFERENCE_SOURCES.md'
PLAN=PARITY/'vendor_plan.yaml'


def headings(html):
    content=html.split('<div class="content-content">',1)[1].split('<div class="footer ',1)[0]
    content=re.sub(r'<!--.*?-->','',content,flags=re.S)
    matches=re.findall(r'<p[^>]*>\s*([^<>\n]{1,45})\s*</p>',content)
    return [s.strip() for s in matches if s.strip() not in
            {'差异基因展示','参考文献','标准分析','个性化分析','多组学关联分析'}]


def figure(root, key):
    if not key:
        return None
    manifests=sorted(root.glob('*SupFile/*deep_manifest.json'))
    if any(not p.resolve().is_relative_to(root.resolve()) for p in manifests):
        raise ValueError('Manifest outside historical root')
    if len({p.read_bytes() for p in manifests})!=1:
        raise ValueError('Missing or conflicting manifests for '+str(root))
    manifest=manifests[0]
    entry,=(r for r in json.loads(manifest.read_text())['figures'] if r['id'].split('.')[-1]==key)
    paths={}
    for ext,signature in [('png',b'\x89PNG\r\n\x1a\n'),('pdf',b'%PDF-')]:
        path=(root/entry[ext]).resolve(strict=True)
        if not path.is_relative_to(root.resolve()) or path.suffix!='.'+ext:
            raise ValueError(path)
        data=path.read_bytes()
        if not data.startswith(signature):
            raise ValueError(path)
        paths[ext]=dict(path=entry[ext],sha256=sha256(data).hexdigest())
    return dict(id=key,method=entry['method'],**paths)


def collect(refresh):
    results=[]
    for index,plan in enumerate(yaml.safe_load(PLAN.read_text())):
        path=Path('.cache/vendor')/f'{index}.html'
        if refresh:
            path.parent.mkdir(parents=True,exist_ok=True)
            page=subprocess.check_output(['curl','--proto','=https','--max-time','35','-fsSL',plan['url']])
            path.write_bytes(page)
        titles=headings(path.read_text())
        root=Path('.cache/gate')/plan['dataset']/'run1/delivery'
        rows=[]
        for title,(fragment,items,key) in zip(titles,plan['rows'],strict=True):
            if fragment not in title:
                raise ValueError((fragment,title))
            rows.append(dict(heading_sha256=sha256(title.encode()).hexdigest(),items=items,
                             historical=figure(root,key)))
        results.append(dict(url=plan['url'],dataset=plan['dataset'],name=plan['name'],
                            modality=plan['modality'],entries=rows))
    return results


def registry(modality):
    data=yaml.safe_load((PARITY/f'items_{modality}.yaml').read_text())
    return {r['id']:r for r in data['items']}


def check(results):
    plans=yaml.safe_load(PLAN.read_text())
    for page,plan,n in zip(results,plans,(9,10,23,19),strict=True):
        if len(page['entries'])!=n or any(page[k]!=plan[k] for k in ('url','modality','name','dataset')):
            raise ValueError('Page mismatch')
        ids=set(registry(plan['modality']))
        seen=set()
        for row,(_,items,key) in zip(page['entries'],plan['rows'],strict=True):
            if row['items']!=items or not items or set(items)-ids or row['heading_sha256'] in seen:
                raise ValueError(row)
            seen.add(row['heading_sha256'])
            if (row['historical'] or {}).get('id')!=key:
                raise ValueError(key)


def render(pages):
    lines=['# 公开展示项目与本地交付缺口','',
           '按附录 A 的四个原始链接及页面顺序逐项核对。单细胞页的差异基因总标题下分两张图，按两项计。项目名称采用本仓库术语。标题散列、两个图形格式的文件散列及历史方法见 [核对记录](vendor_evidence.json)。','',
           '历史列只表示同主题文件的真实路径，未确认算法、实验设计、档案或四维展开等价。两个代谢页面共用的旧图只定位一次实物，不能据此认定完成了两种检测。空间小鼠脑不能验证肿瘤适用性。所有行均待正式交付复验。','',
           '重采集需备妥下列公开演示历史目录，执行 `python -m scripts.vendor_plan --refresh --write`。只核对登记和报告一致性用 `python -m scripts.vendor_plan`。','']
    for page in pages:
        reg=registry(page['modality'])
        lines += [f"## [{page['name']}]({page['url']}) · {len(page['entries'])} 项",'',
                  f"历史根目录为 `.cache/gate/{page['dataset']}/run1/delivery/`。",'',
                  '|序号|注册项|规划层级|历史 PNG，配套 PDF 见记录|','|---|---|---|---|']
        for n,row in enumerate(page['entries'],1):
            ids=row['items']
            labels='、'.join(f"{i} {reg[i]['name']}" for i in ids)
            dirs='、'.join(sorted({reg[i]['level'] for i in ids}))
            hist=row['historical']
            ref='`'+hist['png']['path']+'`' if hist else '未绑定'
            lines.append(f'|{n}|{labels}|{dirs}|{ref}|')
        lines.append('')
    return '\n'.join(lines)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--refresh',action='store_true')
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    data=collect(args.refresh) if args.write or args.refresh else json.loads(REPORT.read_text())
    check(data)
    if args.write:
        REPORT.write_text(json.dumps(data,ensure_ascii=False,indent=2)+'\n')
        GUIDE.write_text(render(data))
    if data!=json.loads(REPORT.read_text()) or GUIDE.read_text()!=render(data):
        raise ValueError('Reference evidence changed')
    refs=[x['historical'] for d in data for x in d['entries'] if x['historical']]
    print('61 mappings,',len(refs),'historical links,',len({r['png']['sha256'] for r in refs}),'distinct PNGs')


if __name__=='__main__':
    main()
