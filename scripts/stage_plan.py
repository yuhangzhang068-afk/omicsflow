"""Validate the S1–S9 design against item and tool registries. No execution claims."""
from pathlib import Path
import argparse
import csv
import re

import yaml
from scripts.floor_calc import MODALITIES, PARITY_DIR as PARITY, validate_items

STAGES = ('订单与输入校验','原始数据质控','预处理与定量','数据级 QC 与探索','差异与统计',
          '功能与通路','高阶分析','整合与关联','文档与复现')


def expand(spec):
    out = []
    if not spec:
        return out
    for block in spec.split(','):
        if not re.fullmatch(r'[1-9]\d*(?:-[1-9]\d*)?',block):
            raise ValueError(block)
        a, _, b = block.partition('-')
        if int(b or a)<int(a):
            raise ValueError(block)
        out.extend(range(int(a),int(b or a)+1))
    if len(out)!=len(set(out)):
        raise ValueError(spec)
    return out


def stage_rows(modality):
    plan=yaml.safe_load((PARITY/'stage_plan.yaml').read_text())
    if set(plan)!=set(MODALITIES) or len(plan[modality])!=len(STAGES):
        raise ValueError('Six modalities and nine stages required')
    spec=yaml.safe_load((PARITY/f'items_{modality}.yaml').read_text())
    items=validate_items(spec,modality)
    by_number={int(item['id'][2:]):item for item in items}
    if len(by_number)!=len(items):
        raise ValueError('Duplicate item suffix')
    with (PARITY.parent/'TOOLING_MATRIX.csv').open(encoding='utf-8-sig') as file:
        registered={r['工具名'] for r in csv.DictReader(file)}
    rows=[]
    for n, (numbers,tools,deliverable,*extra) in enumerate(plan[modality],1):
        group=[by_number.pop(i) for i in expand(numbers)]
        dirs=sorted({r['level'] for r in group}.union(extra[0] if extra else []))
        if not tools or set(tools)-registered or not dirs or not deliverable.strip():
            raise ValueError((modality,n,set(tools)-registered))
        for path in dirs:
            if Path(path).is_absolute() or '..' in Path(path).parts or not path:
                raise ValueError(path)
        for item in group:
            template=PARITY.parent/'readme_templates'/modality/(item['id']+'.md')
            if not template.is_file() or item['level'] not in template.read_text():
                raise ValueError(template)
        rows.append(dict(stage=f'S{n}', name=STAGES[n-1],tools=tools,deliverable=deliverable,
                         items={x['id']:x['name'] for x in group},paths=[d+'/README.md' for d in dirs]))
    if by_number:
        raise ValueError(f'{modality} missing {sorted(by_number)}')
    return rows


def render(modality,rows):
    lines=[f'# {modality} 的九段交付设计','',
           '依据 P1 附录 B 第二节。下列路径相对交付根目录。按主要阶段登记一次，后续阶段可读取上游文件。每个结果子目录还须有独立六段说明。',
           '工具列列出计划采用的主要实现。安装、许可和真实文件须另验。矩阵入口缺少原始数据时须披露边界，入口 B 仍须独立实跑。','']
    for row in rows:
        lines.extend([f"## {row['stage']}　{row['name']}",'',row['deliverable']+'。','',
                      '计划工具包括 '+'、'.join(row['tools'])+'。','',
                      '目录说明见 '+'、'.join(f'`{path}`' for path in row['paths'])+'。',''])
        if row['items']:
            lines.extend([f"- [{key} {title}](../readme_templates/{modality}/{key}.md)"
                          for key,title in row['items'].items()])
        else:
            lines.append('此段单独验收，不计入分析项当量。')
        lines.append('')
    return '\n'.join(lines)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    for modality in MODALITIES:
        path=PARITY/f'stages_{modality}.md'
        rows=stage_rows(modality)
        text=render(modality,rows)
        if args.write:
            path.write_text(text)
        if path.read_text()!=text:
            raise ValueError(f'Outdated {path}')
        print(modality,len(rows),'stages',sum(len(r['items']) for r in rows),'planned items')


if __name__ == '__main__':
    main()
