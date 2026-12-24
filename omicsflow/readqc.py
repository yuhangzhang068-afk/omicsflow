"""Read-level QC layer (1.QC/1.Error, 2.GC, 3.Filter, 4.Stat) written from the fastp reports of the FASTQ entry.

fastp keeps per-cycle quality and base-content curves before and after filtering, the filtering outcome
and duplication/adapter statistics; this module turns them into per-sample figures, cohort overviews and tables.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from .alignment import _figure, _save, _tsv, _write_manifest

FILTER_KEYS = [("passed_filter_reads", "通过"), ("low_quality_reads", "低质量"), ("too_many_N_reads", "N 过多"),
               ("adapter_dimer_reads", "接头二聚体"), ("too_short_reads", "过短")]


def _load(work: Path, name: str, runs: int) -> dict:
    """Reads of all runs of one sample, combined (curves weighted by read count)."""
    reports = [json.loads((work / "fastp" / name / f"run{n}.json").read_text()) for n in range(1, runs + 1)]
    total = sum(r["summary"]["before_filtering"]["total_reads"] for r in reports)
    combined: dict = {"reports": reports, "reads_before": total}
    for stage in ("read1_before_filtering", "read1_after_filtering"):
        curves: dict[str, dict[str, list[float]]] = {"quality_curves": {}, "content_curves": {}}
        for kind in curves:
            for key in reports[0][stage][kind]:
                length = max(len(r[stage][kind][key]) for r in reports)
                acc = [0.0] * length
                for r in reports:
                    weight = r["summary"]["before_filtering"]["total_reads"] / total
                    for i, v in enumerate(r[stage][kind][key]):
                        acc[i] += v * weight
                curves[kind][key] = acc
        combined[stage] = curves
    return combined


def write_read_qc(package: Path, work: Path, samples: dict, groups: dict[str, str] | None = None) -> dict:
    plt, theme = _figure(package)
    data = {name: _load(work, name, len(runs)) for name, runs in samples.items()}
    names = list(data)
    palette = {"A": theme.categorical(0), "T": theme.categorical(1), "C": theme.categorical(2), "G": theme.categorical(3),
               "N": theme.neutral_color(), "GC": theme.categorical(4), "mean": "black"}
    stats, filters, quality_rows, content_rows = [], [], [], []
    for name, d in data.items():
        before, after = [r["summary"]["before_filtering"] for r in d["reports"]], [r["summary"]["after_filtering"] for r in d["reports"]]
        counts = {k: sum(r["filtering_result"].get(k, 0) for r in d["reports"]) for k, _ in FILTER_KEYS}
        adapter = sum(r.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0) for r in d["reports"])
        dup = sum(r.get("duplication", {}).get("rate", 0.0) * r["summary"]["before_filtering"]["total_reads"]
                  for r in d["reports"]) / d["reads_before"]
        stats.append({"sample": name, "runs": len(d["reports"]), "reads_before": d["reads_before"],
                      "reads_after": sum(a["total_reads"] for a in after),
                      "bases_after": sum(a["total_bases"] for a in after),
                      "q20_after": round(sum(a["q20_bases"] for a in after) / max(sum(a["total_bases"] for a in after), 1), 4),
                      "q30_after": round(sum(a["q30_bases"] for a in after) / max(sum(a["total_bases"] for a in after), 1), 4),
                      "q30_before": round(sum(b["q30_bases"] for b in before) / max(sum(b["total_bases"] for b in before), 1), 4),
                      "gc_after": round(sum(a["gc_content"] * a["total_reads"] for a in after) / max(sum(a["total_reads"] for a in after), 1), 4),
                      "mean_length_after": max(a["read1_mean_length"] for a in after),
                      "duplication_rate": round(dup, 4), "adapter_trimmed_reads": adapter})
        filters.append({"sample": name, **{k: counts[k] for k, _ in FILTER_KEYS}})
        for stage, label in (("read1_before_filtering", "before"), ("read1_after_filtering", "after")):
            for key, series in d[stage]["quality_curves"].items():
                quality_rows.append({"sample": name, "stage": label, "series": key, **{f"c{i + 1}": round(v, 3) for i, v in enumerate(series)}})
            for key, series in d[stage]["content_curves"].items():
                content_rows.append({"sample": name, "stage": label, "series": key, **{f"c{i + 1}": round(v, 5) for i, v in enumerate(series)}})
    _tsv(package / "1.QC" / "4.Stat" / "read_stats.tsv", pd.DataFrame(stats))
    _tsv(package / "1.QC" / "4.Stat" / "filter_result.tsv", pd.DataFrame(filters))
    _tsv(package / "1.QC" / "4.Stat" / "base_quality_by_cycle.tsv", pd.DataFrame(quality_rows))
    _tsv(package / "1.QC" / "4.Stat" / "base_content_by_cycle.tsv", pd.DataFrame(content_rows))

    error_dir, gc_dir, filter_dir = package / "1.QC" / "1.Error", package / "1.QC" / "2.GC", package / "1.QC" / "3.Filter"
    manifests: dict[Path, list[dict]] = {error_dir: [], gc_dir: [], filter_dir: []}
    for name, d in data.items():
        fig, ax = plt.subplots(figsize=(6, 3.8))
        for key in ("A", "T", "C", "G"):
            ax.plot(range(1, len(d["read1_before_filtering"]["quality_curves"][key]) + 1), d["read1_before_filtering"]["quality_curves"][key],
                    lw=0.6, color=palette[key], alpha=0.7, label=key)
        ax.plot(range(1, len(d["read1_before_filtering"]["quality_curves"]["mean"]) + 1), d["read1_before_filtering"]["quality_curves"]["mean"],
                lw=1.2, color="black", label="过滤前均值")
        ax.plot(range(1, len(d["read1_after_filtering"]["quality_curves"]["mean"]) + 1), d["read1_after_filtering"]["quality_curves"]["mean"],
                lw=1.2, color=theme.up_color(), label="过滤后均值")
        ax.set_xlabel("读段位置（cycle）"); ax.set_ylabel("平均碱基质量（Phred）"); ax.legend(ncol=3, fontsize=6)
        _save(plt, fig, error_dir, f"{name}_base_quality", manifests[error_dir], f"碱基质量沿读段的变化：{name}",
              f"样本 {name}（{len(d['reports'])} 个 run，{d['reads_before']:,} 条读段）fastp 统计的各位置平均碱基质量。",
              "曲线越高越好，3' 端质量下降是常见现象；过滤后均值应高于过滤前均值。", d["reads_before"], "descriptive (fastp)")
        fig, ax = plt.subplots(figsize=(6, 3.8))
        for key in ("A", "T", "C", "G", "GC"):
            series = d["read1_after_filtering"]["content_curves"][key]
            ax.plot(range(1, len(series) + 1), [v * 100 for v in series], lw=1.0, color=palette[key], label=key)
        ax.set_xlabel("读段位置（cycle）"); ax.set_ylabel("碱基占比（%）"); ax.legend(ncol=5, fontsize=6)
        _save(plt, fig, gc_dir, f"{name}_base_content", manifests[gc_dir], f"碱基组成沿读段的变化：{name}",
              f"样本 {name} 过滤后读段各位置 A、T、C、G 与 GC 占比（fastp）。",
              "随机打断的文库各碱基占比应平稳；起始 10 个碱基的波动是随机引物偏好，属常见现象；GC 曲线应接近物种基因组 GC。", d["reads_before"], "descriptive (fastp)")
        row = next(f for f in filters if f["sample"] == name)
        fig, ax = plt.subplots(figsize=(5, 3.4))
        values = [row[k] for k, _ in FILTER_KEYS]
        ax.barh([label for _, label in FILTER_KEYS][::-1], [v / sum(values) * 100 for v in values][::-1], color=theme.categorical(0))
        ax.set_xlabel("占输入读段的百分比（%）"); ax.set_xscale("symlog", linthresh=0.01)
        _save(plt, fig, filter_dir, f"{name}_filter_result", manifests[filter_dir], f"过滤结果：{name}",
              f"样本 {name} 各类读段占输入读段的比例（对数轴；通过 {values[0] / sum(values):.1%}）。",
              "通过比例应接近 100%；低质量或接头二聚体比例明显偏高说明建库或测序出了问题。", int(sum(values)), "descriptive (fastp)")
    fig, ax = plt.subplots(figsize=(max(6, 0.45 * len(names) + 3), 3.8))
    for name, d in data.items():
        series = d["read1_after_filtering"]["quality_curves"]["mean"]
        ax.plot(range(1, len(series) + 1), series, lw=0.8, color=theme.categorical(sorted(set((groups or {}).values())).index((groups or {}).get(name, "")) if groups else 0))
    ax.set_xlabel("读段位置（cycle）"); ax.set_ylabel("过滤后平均碱基质量")
    _save(plt, fig, error_dir, "all_samples_mean_quality", manifests[error_dir], "全部样本的平均碱基质量",
          f"全部样本（n={len(names)}）过滤后沿读段的平均碱基质量，颜色表示分组。", "同批样本的曲线应重合；独立偏低的曲线对应质量较差的文库。", len(names), "descriptive (fastp)")
    fig, ax = plt.subplots(figsize=(max(6, 0.45 * len(names) + 3), 3.8))
    frame = pd.DataFrame(stats)
    ax.bar(frame["sample"], frame["gc_after"] * 100, color=theme.categorical(0)); ax.set_ylabel("过滤后读段 GC 含量（%）")
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    _save(plt, fig, gc_dir, "all_samples_gc", manifests[gc_dir], "全部样本的读段 GC 含量", f"全部样本（n={len(names)}）过滤后读段的整体 GC 含量。",
          "同一物种、同一建库方法的样本 GC 应非常接近；个别偏离提示污染或建库偏差。", len(names), "descriptive (fastp)")
    fig, ax = plt.subplots(figsize=(max(6, 0.45 * len(names) + 3), 3.8))
    fr = pd.DataFrame(filters).set_index("sample")
    bottom = [0.0] * len(fr)
    for key, label in FILTER_KEYS:
        share = (fr[key] / fr.sum(axis=1) * 100).tolist()
        ax.bar(fr.index, share, bottom=bottom, label=label)
        bottom = [b + v for b, v in zip(bottom, share)]
    ax.set_ylabel("占输入读段的百分比（%）"); ax.legend(ncol=5, fontsize=6, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    _save(plt, fig, filter_dir, "all_samples_filter_result", manifests[filter_dir], "全部样本的过滤结果",
          f"全部样本（n={len(names)}）读段过滤去向的堆叠比例。", "通过部分（最下层）应占绝大多数。", len(names), "descriptive (fastp)")
    for directory, manifest in manifests.items():
        _write_manifest(directory, manifest)
    return {"samples": len(names), "figures": sum(len(m) for m in manifests.values())}
