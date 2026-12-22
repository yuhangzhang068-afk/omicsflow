"""Read-only adapters for historical public runs. No assay or inference logic."""
import csv
from itertools import combinations
import json
import math
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

from .item_readme import render
from .package_contract import check_readmes

PAIR_FIELDS = dict(
    sample_a='样本对的第一个样本',sample_b='样本对的第二个样本',
    same_group='两个样本的分组标签是否相同',group_a='第一个样本所属组',group_b='第二个样本所属组',
    pearson_vst='方差稳定化表达向量的 Pearson 相关系数',
    spearman_vst='方差稳定化表达向量的 Spearman 秩相关系数',
    euclidean_distance='两个表达向量的欧氏距离',
    corr_distance='相关距离，等于 1 减去 Pearson 相关系数，下限为 0')
QC_FIELDS = dict(
    sample='样本标识',n_cells='与过滤后细胞索引匹配的细胞数',
    n_feature_median='每细胞检出基因数中位数',n_feature_min='每细胞检出基因数最小值',
    n_feature_max='每细胞检出基因数最大值',n_count_median='每细胞总计数中位数',
    pct_mt_median='线粒体计数百分比的中位数',pct_ribo_median='核糖体计数百分比的中位数',
    pass_qc_fraction='汇总子集内通过质量筛选的比例，分母为本行 n_cells',
    pass_doublet_fraction='汇总子集内通过双细胞筛选的比例，分母为本行 n_cells')
STAGES = dict(stage='原始、质量筛选后或双细胞筛选后的阶段',n_cells='阶段结束时的细胞数',
              n_genes='阶段结束时的基因数',delta_cells='较上一阶段增减的细胞数',
              retained_fraction='当前细胞数除以原始细胞数',note='本阶段的处理说明')


def validate_pairs(rows, samples):
    expected = {frozenset(pair) for pair in combinations(samples,2)}
    if not expected or len(expected)!=len(rows) or len(samples)!=len(set(samples)):
        raise ValueError("Incomplete pair set")
    for row in rows:
        pair = frozenset([row['sample_a'],row['sample_b']])
        r = float(row['pearson_vst'])
        if (pair not in expected or str(row['group_a']==row['group_b'])!=row['same_group']
                or not -1 <= r <= 1 or not -1 <= float(row['spearman_vst']) <= 1
                or not math.isclose(float(row['corr_distance']),1-r,abs_tol=1e-8)
                or not 0 <= float(row['euclidean_distance']) < math.inf):
            raise ValueError("Inconsistent sample pair")
        expected.remove(pair)


def validate_qc(rows, counts):
    if ([x['stage'] for x in rows]!=['raw','after_qc_filter','after_doublet_filter']
            or [int(x['n_cells']) for x in rows]!=counts or counts[0]<=0
            or counts!=sorted(counts,reverse=True) or min(counts)<0):
        raise ValueError('Inconsistent filtering stages')
    for row, n in zip(rows,counts):
        if not math.isclose(float(row['retained_fraction']),n/counts[0],abs_tol=1e-6):
            raise ValueError('Retention denominator is not the input population')


def validate_retained(cells, rows, counts):
    """The PBMC3k example has one sample. Reject pooled inputs."""
    from statistics import median
    if (len(rows)!=1 or len({r['cell'] for r in cells})!=len(cells)
            or any(c[k] not in ('True','False') for c in cells for k in ('pass_qc','pass_doublet'))):
        raise ValueError('Expected a single sample with unique cell IDs and boolean flags')
    first=[r for r in cells if r['pass_qc']=='True']
    kept=[r for r in first if r['pass_doublet']=='True']
    if not kept or [len(cells),len(first),len(kept)]!=counts:
        raise ValueError('Cell flags disagree with QC counts')
    checks=dict(n_cells=len(kept),pass_qc_fraction=1,pass_doublet_fraction=1)
    for key in ('n_feature','n_count','pct_mt','pct_ribo'):
        values=[float(r[key]) for r in kept]
        checks[key+'_median']=median(values)
        if key=='n_feature':
            checks.update(n_feature_min=min(values),n_feature_max=max(values))
    for key,value in checks.items():
        if not math.isclose(float(rows[0][key]),value,rel_tol=5e-6):
            raise ValueError('Retained summary mismatch for '+key)


def validate_distances(path, rows):
    import pandas as pd
    import numpy as np
    frame=pd.read_csv(path,sep='\t',index_col=0)
    pearson=frame.corr()
    spearman=frame.rank().corr()
    for row in rows:
        a,b=row['sample_a'],row['sample_b']
        checks=dict(pearson_vst=pearson.at[a,b],spearman_vst=spearman.at[a,b],
                    euclidean_distance=np.linalg.norm(frame[a]-frame[b]))
        for key,value in checks.items():
            if not math.isclose(float(row[key]),value,abs_tol=1e-7):
                raise ValueError(f'{key} differs from the published matrix for {a} and {b} by {value-float(row[key])}')


def read_source(root, relative):
    path = (root / relative).resolve(strict=True)
    if not path.is_relative_to(root) or not path.is_file():
        raise ValueError('Source outside result directory')
    return path


def example(source, item):
    """Validate selected evidence and return a guide without modifying the delivery."""
    root = Path(source).resolve(strict=True)

    def load(path):
        return json.loads(read_source(root,path).read_text())

    if item=='RN09':
        modality='rnaseq'
        sup='0.SupFile/'
        manifest=load(sup+'deep_manifest.json')
        engine=load('4.Differential/engine.json')
        vst='4.Differential/'+engine['tables']['vst_counts']
        with read_source(root,vst).open() as f:
            if next(csv.reader(f,delimiter='\t'))[1:]!=engine['samples']:
                raise ValueError('VST sample order mismatch')
        versions=load(sup+'software_versions.json')['python']
        tools={k:versions[k] for k in (engine['engine'],'pandas','scipy')}
        if tools[engine['engine']]!=engine['engine_version']:
            raise ValueError('Inconsistent engine versions')
        method='对方差稳定化表达矩阵逐样本配对，计算线性相关、秩相关及样本距离。直方图按是否同组分开显示 Pearson 相关。'
        tables={'qc_sample_pair_correlation':PAIR_FIELDS}
        fig_id='qc_corr_distribution'
        inputs=[vst,engine['inputs']['observations']]
        references=['Love, Huber & Anders (2014). DESeq2. doi:10.1186/s13059-014-0550-8',
                    'Muzellec et al. (2023). PyDESeq2. doi:10.1093/bioinformatics/btad547']
    elif item=='SC01':
        modality='scrna'
        sup='98.SupFile/'
        manifest=load(sup+'scrna_deep_manifest.json')
        config=load(sup+'params.json')
        qc=load('02.QC/qc.json')
        versions=load(sup+'software_versions.json')['packages']
        tools={k:versions[k] for k in ('scanpy','scrublet','pandas')}
        tables={'qc_summary_by_sample':QC_FIELDS,'qc_filter_comparison':STAGES}
        method='按样本汇总与保留细胞索引匹配的质控记录。样本摘要中的两个通过比例均以保留子集为分母，全流程留存率另用原始细胞数作分母。'
        fig_id='qc_filter_retention_bar'
        inputs=['02.QC/cell_qc.tsv','02.QC/qc.json']
        references=['Wolf, Angerer & Theis (2018). SCANPY. doi:10.1186/s13059-017-1382-0',
                    'Wolock, Lopez & Klein (2019). Scrublet. doi:10.1016/j.cels.2018.11.005']
    else:
        raise ValueError(f'No verified binding for {item}')
    fig, = (f for f in manifest['figures'] if f['id']==fig_id)
    params=dict(fig['params'])
    if item=='SC01':
        params.update(mad_k=config['qc']['mad_k'],min_cells=config['qc']['min_cells'],
                      doublet=config['doublet'])
        for key,t in config['qc']['thresholds'].items():
            if t['applied']:
                params[key+'_'+t['direction']]=t[t['direction']+'_value']
    files={}
    with TemporaryDirectory() as tmp:
        out=Path(tmp)
        for tid, columns in tables.items():
            rec, = (x for x in manifest['tables'] if x['id']==tid)
            src=read_source(root,rec['path'])
            with src.open(encoding='utf-8-sig',newline='') as stream:
                values=list(csv.DictReader(stream,delimiter='\t'))
            if len(values)!=rec['rows']:
                raise ValueError('Row count differs from manifest')
            if item=='RN09':
                validate_pairs(values,engine['samples'])
                validate_distances(read_source(root,vst),values)
                params.update(rec['params'])
            elif tid=='qc_filter_comparison':
                validate_qc(values,[qc[k] for k in ('n_cells_raw','n_cells_after_qc_filter','n_cells_filtered')])
            else:
                with read_source(root,inputs[0]).open() as fh:
                    cells=list(csv.DictReader(fh,delimiter='\t'))
                validate_retained(cells,values,[qc[k] for k in ('n_cells_raw','n_cells_after_qc_filter','n_cells_filtered')])
            shutil.copyfile(src,out/src.name)
            files[src.name]=dict(title=rec['title'],columns=columns)
        for ext in ('pdf','png'):
            src=read_source(root,fig[ext])
            shutil.copyfile(src,out/src.name)
            files[src.name]=dict(title=fig['title'])
        record=dict(id=item,files=files,versions=tools,params=params,inputs=inputs,
                    references=references,method=method)
        text=render(out,modality,record)
        (out/'README.md').write_text(text)
        result=check_readmes(out)
        if not result['passed']:
            raise ValueError(result['problems'])
        return text
