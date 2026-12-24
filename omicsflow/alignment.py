"""Alignment layer of the bulk RNA-seq FASTQ entry: STAR -> mapping statistics, rMATS (6.AS), bcftools (7.SNP).

Salmon alone has no BAM, so the splicing and variant layers need a genome alignment. ``--align`` adds it:
fastp -> STAR (sparse suffix array, fits 16 GB) -> samtools -> rMATS per comparison and bcftools per sample.
Every step uses the same marker mechanism as ``fastq.Steps`` and records time and peak memory.
"""

from __future__ import annotations

import bisect
import gzip
import json
import math
import re
import shutil
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

from .fastq import Steps, fail, find_tool, signature, tool_version

AS_TYPES = ("SE", "A5SS", "A3SS", "MXE", "RI")
AS_NAMES = {"SE": "外显子跳跃", "A5SS": "5' 剪接位点", "A3SS": "3' 剪接位点", "MXE": "互斥外显子", "RI": "内含子保留"}
FDR_CUT, DPSI_CUT = 0.05, 0.10
CANONICAL = [f"chr{i}" for i in range(1, 20)] + ["chrX", "chrY", "chrM"]
HUMAN = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
LIB_RMATS = {"ISR": "fr-firststrand", "SR": "fr-firststrand", "ISF": "fr-secondstrand", "SF": "fr-secondstrand"}


def _plain(path: Path, target: Path) -> Path:
    """Uncompressed copy of a possibly gzipped reference (STAR, rMATS and samtools need plain files)."""
    if target.is_file() and target.stat().st_size > 0:
        return target
    target.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as source, target.open("wb") as out:
        shutil.copyfileobj(source, out, 1 << 22)
    return target


def genome_length(fasta: Path) -> int:
    fai = Path(str(fasta) + ".fai")
    return sum(int(line.split("\t")[1]) for line in fai.read_text().splitlines())


def build_star_index(steps: Steps, work: Path, star: str, samtools: str, genome: Path, gtf: Path,
                     threads: int, ram_gb: int, sparse: int, read_length: int) -> Path:
    fasta = _plain(genome, work / "reference" / "genome.fa")
    annotation = _plain(gtf, work / "reference" / "annotation.gtf")
    fai = Path(str(fasta) + ".fai")
    if not fai.is_file():
        steps.run("faidx", signature(fasta), [fai], [[samtools, "faidx", str(fasta)]])
    bases = min(14, int(math.log2(genome_length(fasta)) / 2 - 1))
    overhang = max(read_length - 1, 49)
    key = signature(fasta, annotation, sparse, bases, overhang, tool_version(star))
    index = work / "star_index" / key[:16]
    steps.run("star_index", key, [index / "SA", index / "Genome"],
              [[star, "--runMode", "genomeGenerate", "--genomeDir", str(index), "--genomeFastaFiles", str(fasta),
                "--sjdbGTFfile", str(annotation), "--sjdbOverhang", str(overhang),
                "--genomeSAsparseD", str(sparse), "--genomeSAindexNbases", str(bases),
                "--limitGenomeGenerateRAM", str(ram_gb * 10 ** 9), "--runThreadN", str(threads),
                "--outFileNamePrefix", str(work / "logs" / "star_index_")]])
    return index


def _star_log(path: Path) -> dict:
    fields: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if "|" in line:
            key, value = line.split("|", 1)
            fields[key.strip()] = value.strip()

    def number(key: str) -> float:
        value = fields.get(key, "0").rstrip("%").replace(",", "")
        return float(value) if value else 0.0

    return {
        "input_reads": int(number("Number of input reads")), "mean_read_length": number("Average input read length"),
        "unique_percent": number("Uniquely mapped reads %"), "multi_percent": number("% of reads mapped to multiple loci"),
        "too_many_percent": number("% of reads mapped to too many loci"),
        "unmapped_short_percent": number("% of reads unmapped: too short"),
        "unmapped_other_percent": number("% of reads unmapped: other"),
        "splices_total": int(number("Number of splices: Total")),
        "splices_annotated": int(number("Number of splices: Annotated (sjdb)")),
        "mismatch_rate_percent": number("Mismatch rate per base, %"),
        "deletion_rate_percent": number("Deletion rate per base"), "insertion_rate_percent": number("Insertion rate per base"),
    }


def align_sample(steps: Steps, work: Path, fastp: str, star: str, samtools: str, index: Path, name: str,
                 runs: list[tuple[Path, Path | None]], threads: int, ram_gb: int) -> dict:
    paired = runs[0][1] is not None
    trimmed = work / "align_trimmed" / name
    out = work / "align" / name
    trimmed.mkdir(parents=True, exist_ok=True)
    out.mkdir(parents=True, exist_ok=True)
    commands, first, second = [], [], []
    for number, (read1, read2) in enumerate(runs, start=1):
        clean1, clean2 = trimmed / f"run{number}_1.fq", trimmed / f"run{number}_2.fq"  # plain text: STAR's readFilesCommand fails to spawn on this macOS build
        command = [fastp, "-i", str(read1), "-o", str(clean1), "-j", str(trimmed / f"run{number}.json"),
                   "-h", str(trimmed / f"run{number}.html"), "-w", str(min(threads, 8))]
        if paired:
            command += ["-I", str(read2), "-O", str(clean2), "--detect_adapter_for_pe"]
            second.append(str(clean2))
        commands.append(command)
        first.append(str(clean1))
    if len(first) > 1:
        # STAR cannot spawn its multi-file reader on this macOS build; one plain file per mate instead
        merged1, merged2 = trimmed / "reads_1.fq", trimmed / "reads_2.fq"
        commands.append(["bash", "-c", f"cat {' '.join(first)} > {merged1}"])
        first = [str(merged1)]
        if paired:
            commands.append(["bash", "-c", f"cat {' '.join(second)} > {merged2}"])
            second = [str(merged2)]
    bam = out / "Aligned.sortedByCoord.out.bam"
    tmp = work / "align_tmp" / name
    shutil.rmtree(tmp, ignore_errors=True)  # STAR refuses to reuse its temporary directory
    tmp.parent.mkdir(parents=True, exist_ok=True)  # ... but wants the parent to exist
    commands.append([star, "--runThreadN", str(threads), "--genomeDir", str(index),
                     "--readFilesIn", ",".join(first), *([",".join(second)] if paired else []),
                     "--outFileNamePrefix", f"{out}/",
                     "--outSAMtype", "BAM", "SortedByCoordinate", "--outSAMstrandField", "intronMotif",
                     "--outSAMattributes", "NH", "HI", "AS", "nM", "--limitBAMsortRAM", str(ram_gb * 10 ** 9),
                     "--outTmpDir", str(tmp), "--genomeLoad", "NoSharedMemory"])
    commands.append([samtools, "index", "-@", str(min(threads, 4)), str(bam)])
    key = signature(*[p for pair in runs for p in pair if p is not None], index.name, tool_version(fastp))
    steps.run(f"align_{name}", key, [bam, Path(str(bam) + ".bai"), out / "Log.final.out"], commands)
    shutil.rmtree(trimmed, ignore_errors=True)
    shutil.rmtree(tmp, ignore_errors=True)
    row = {"sample": name, "layout": "paired" if paired else "single", "bam": bam, **_star_log(out / "Log.final.out")}
    return row


def bam_stats(steps: Steps, work: Path, samtools: str, name: str, bam: Path) -> dict:
    flagstat, idxstats = work / "align" / name / "flagstat.txt", work / "align" / name / "idxstats.tsv"
    steps.run(f"bamstats_{name}", signature(bam), [flagstat, idxstats],
              [["bash", "-c", f"{samtools} flagstat -@ 2 -O tsv {bam} > {flagstat}"],
               ["bash", "-c", f"{samtools} idxstats {bam} > {idxstats}"]])
    pairs = [line.split("\t") for line in idxstats.read_text().splitlines() if line]
    return {"idxstats": [(row[0], int(row[2])) for row in pairs]}


def rmats_contrast(steps: Steps, work: Path, rmats: str, gtf: Path, contrast: str, bams1: list[Path],
                   bams2: list[Path], paired: bool, read_length: int, libtype: str, threads: int) -> Path:
    out = work / "rmats" / contrast
    out.mkdir(parents=True, exist_ok=True)
    tmp = work / "rmats_tmp" / contrast
    shutil.rmtree(tmp, ignore_errors=True)
    tmp.mkdir(parents=True)
    (out / "b1.txt").write_text(",".join(map(str, bams1)))
    (out / "b2.txt").write_text(",".join(map(str, bams2)))
    key = signature(*bams1, *bams2, gtf, read_length, libtype, tool_version(rmats))
    steps.run(f"rmats_{contrast}", key, [out / f"{kind}.MATS.JC.txt" for kind in AS_TYPES],
              [[rmats, "--b1", str(out / "b1.txt"), "--b2", str(out / "b2.txt"), "--gtf", str(gtf),
                "-t", "paired" if paired else "single", "--readLength", str(read_length), "--variable-read-length",
                "--libType", libtype, "--nthread", str(threads), "--od", str(out), "--tmp", str(tmp)]])
    shutil.rmtree(tmp, ignore_errors=True)
    return out


def call_variants(steps: Steps, work: Path, bcftools: str, genome: Path, name: str, bam: Path, organism: str,
                  threads: int) -> Path:
    out = work / "variants" / name
    out.mkdir(parents=True, exist_ok=True)
    vcf = out / f"{name}.vcf.gz"
    contigs = [line.split("\t")[0] for line in Path(str(genome) + ".fai").read_text().splitlines()]
    preferred = [c for c in (HUMAN if organism == "human" else CANONICAL) if c in contigs]
    chroms = ",".join(preferred or contigs[:100])  # primary chromosomes; every contig when the names are not chrN
    fasta = str(genome)
    pileup = (f"{bcftools} mpileup -f {fasta} -r {chroms} -q 20 -Q 20 -d 500 -a FORMAT/AD,FORMAT/DP -Ou {bam} "
              f"| {bcftools} call -mv -Ou "
              f"| {bcftools} filter -i 'QUAL>=30 && INFO/DP>=10' -Oz -o {vcf}")
    steps.run(f"variants_{name}", signature(bam, genome, chroms), [vcf],
              [["bash", "-o", "pipefail", "-c", pileup], [bcftools, "index", "-f", str(vcf)]])
    return vcf


# ---------------------------------------------------------------------------- summaries and figures

def _figure(path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from . import theme
    theme.apply_rcparams(plt)
    return plt, theme


def _save(plt, fig, directory: Path, stem: str, manifest: list[dict], title: str, caption: str, how: str, n: int,
          test: str) -> None:
    directory.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(directory / f"{stem}.png", dpi=200)
    fig.savefig(directory / f"{stem}.pdf")
    plt.close(fig)
    manifest.append({"id": stem, "file_png": f"{stem}.png", "file_pdf": f"{stem}.pdf", "title": title,
                     "caption_zh": caption, "how_to_read_zh": how, "n": n, "test": test})


def _write_manifest(directory: Path, manifest: list[dict]) -> None:
    if manifest:
        (directory / "figures_manifest.json").write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")


def _tsv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


def write_mapping(package: Path, rows: list[dict], idx: dict[str, list[tuple[str, int]]], groups: dict[str, str]) -> None:
    base = package / "2.Mapping" / "star"
    table = pd.DataFrame([{k: v for k, v in r.items() if k != "bam"} for r in rows])
    _tsv(base / "star_mapping_summary.tsv", table)
    seen = Counter()
    for pairs in idx.values():
        for contig, mapped in pairs:
            if contig != "*":
                seen[contig] += mapped
    # at most the 30 contigs with the most reads, in reference order
    keep = {c for c, _ in seen.most_common(30)}
    chroms = [c for c, _ in next(iter(idx.values())) if c in keep]
    per_chrom = pd.DataFrame({s: dict(pairs) for s, pairs in idx.items()}).reindex(chroms).fillna(0).astype(int)
    per_chrom.insert(0, "chromosome", per_chrom.index)
    _tsv(base / "mapped_reads_per_chromosome.tsv", per_chrom)
    plt, theme = _figure(base)
    manifest: list[dict] = []
    names = table["sample"].tolist()
    fig, ax = plt.subplots(figsize=(max(6, 0.5 * len(names) + 3), 4))
    bottom = [0.0] * len(names)
    for column, label, colour in (("unique_percent", "唯一比对", theme.up_color()), ("multi_percent", "多重比对", theme.categorical(2)),
                                  ("too_many_percent", "过多位点", theme.categorical(3)),
                                  ("unmapped_short_percent", "未比对：过短", theme.neutral_color()),
                                  ("unmapped_other_percent", "未比对：其他", theme.down_color())):
        ax.bar(names, table[column], bottom=bottom, label=label, color=colour)
        bottom = [b + v for b, v in zip(bottom, table[column])]
    ax.set_ylabel("占输入读段的百分比"); ax.set_ylim(0, 100); ax.legend(ncol=3, loc="lower center", bbox_to_anchor=(0.5, 1.0))
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    _save(plt, fig, base, "star_mapping_rates", manifest, "STAR 比对率构成",
          f"全部样本（n={len(names)}）读段的比对去向：唯一比对、多重比对、过多位点与未比对。",
          "每根柱为一个样本，柱内各段相加为 100%；唯一比对比例越高越好。", len(names), "descriptive (STAR Log.final.out)")
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.scatter(table["splices_total"] / 1e6, table["unique_percent"], c=[theme.categorical(sorted(set(groups.values())).index(groups[s])) for s in names])
    for x, y, s in zip(table["splices_total"] / 1e6, table["unique_percent"], names):
        ax.annotate(s, (x, y), fontsize=6, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel("剪接读段数（百万）"); ax.set_ylabel("唯一比对率（%）")
    _save(plt, fig, base, "splices_vs_unique", manifest, "剪接读段数与唯一比对率",
          f"每个样本（n={len(names)}）的 STAR 剪接计数与唯一比对率，颜色表示分组。",
          "同组样本应聚在一起；偏离同组的样本值得回看文库。", len(names), "descriptive")
    fig, ax = plt.subplots(figsize=(6, 4))
    frac = table["splices_annotated"] / table["splices_total"].replace(0, float("nan")) * 100
    ax.bar(names, frac, color=theme.categorical(0)); ax.set_ylabel("已注释剪接位点占比（%）"); ax.set_ylim(0, 100)
    plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    _save(plt, fig, base, "annotated_splice_fraction", manifest, "已注释剪接位点占比",
          f"每个样本（n={len(names)}）检出的剪接位点中，落在注释剪接位点上的比例。",
          "比例高说明比对遵循现有注释；很低可能是参考或物种不匹配。", len(names), "descriptive")
    data = per_chrom.drop(columns="chromosome")
    fig, ax = plt.subplots(figsize=(8, 4))
    share = data / data.sum() * 100
    share.plot(kind="bar", ax=ax, width=0.85, legend=False)
    ax.set_ylabel("该染色体比对读段占比（%）"); ax.set_xlabel("")
    _save(plt, fig, base, "reads_per_chromosome", manifest, "各染色体的比对读段占比",
          f"每个样本（n={len(names)}）比对到各染色体的读段占该样本比对读段的百分比。",
          "各样本的分布形状应相近；Y 染色体读段可用于性别核对，线粒体比例偏高提示文库质量问题。", len(names), "descriptive (samtools idxstats)")
    _write_manifest(base, manifest)


def _psi(value: str) -> float:
    numbers = [float(v) for v in str(value).split(",") if v not in ("NA", "")]
    return sum(numbers) / len(numbers) if numbers else float("nan")


def write_as(package: Path, contrast: str, source: Path, reference: str, target: str) -> dict:
    base = package / "6.AS" / "1.daslist" / contrast        # tables
    plots = package / "6.AS" / "2.dasplot" / contrast       # figures
    plt, theme = _figure(base)
    manifest: list[dict] = []
    counts: dict[str, dict] = {}
    top_rows: list[pd.DataFrame] = []
    frames = {}
    for kind in AS_TYPES:
        frame = pd.read_csv(source / f"{kind}.MATS.JC.txt", sep="\t")
        frame["psi_reference"] = frame["IncLevel1"].map(_psi)
        frame["psi_target"] = frame["IncLevel2"].map(_psi)
        frame["delta_psi_target_minus_reference"] = -frame["IncLevelDifference"]  # rMATS reports sample1 - sample2
        frame["significant"] = (frame["FDR"] < FDR_CUT) & (frame["delta_psi_target_minus_reference"].abs() >= DPSI_CUT)
        frames[kind] = frame
        _tsv(base / f"{kind}_events.tsv", frame)
        sig = frame[frame["significant"]]
        counts[kind] = {"tested": int(frame["FDR"].notna().sum()), "significant": int(len(sig)),
                        "higher_in_target": int((sig["delta_psi_target_minus_reference"] > 0).sum()),
                        "lower_in_target": int((sig["delta_psi_target_minus_reference"] < 0).sum()),
                        "genes": int(sig["geneSymbol"].nunique())}
        top_rows.append(sig.assign(event_type=kind))
    summary = pd.DataFrame([{"event_type": k, "event_name": AS_NAMES[k], **v} for k, v in counts.items()])
    _tsv(base / "event_summary.tsv", summary)
    significant = pd.concat(top_rows) if top_rows else pd.DataFrame()
    cols = ["event_type", "ID", "GeneID", "geneSymbol", "chr", "strand", "psi_reference", "psi_target",
            "delta_psi_target_minus_reference", "PValue", "FDR"]
    _tsv(base / "significant_events.tsv",
         significant[cols].sort_values("FDR") if len(significant) else pd.DataFrame(columns=cols))
    _tsv(base / "significant_genes.tsv",
         pd.DataFrame({"geneSymbol": sorted(set(significant["geneSymbol"]))}) if len(significant) else pd.DataFrame(columns=["geneSymbol"]))
    if not sum(c["tested"] for c in counts.values()):
        # nothing testable (e.g. a reference without annotated introns): tables only, no empty figures
        return {"contrast": contrast, **{f"{k}_significant": 0 for k in AS_TYPES}, "tested": 0, "genes": 0}
    note = f"{target} 对 {reference}；显著 = FDR < {FDR_CUT} 且 |ΔPSI| ≥ {DPSI_CUT}（rMATS junction-count 模型）"
    fig, axes = plt.subplots(1, 5, figsize=(16, 3.6), sharey=False)
    for ax, kind in zip(axes, AS_TYPES):
        f = frames[kind].dropna(subset=["FDR"])
        colour = [theme.up_color() if (s and d > 0) else theme.down_color() if s else theme.neutral_color()
                  for s, d in zip(f["significant"], f["delta_psi_target_minus_reference"])]
        ax.scatter(f["delta_psi_target_minus_reference"], -f["FDR"].clip(lower=1e-300).map(math.log10), s=4, c=colour)
        ax.axvline(DPSI_CUT, ls=":", lw=0.6, c="grey"); ax.axvline(-DPSI_CUT, ls=":", lw=0.6, c="grey")
        ax.set_title(f"{kind}（{counts[kind]['significant']}/{counts[kind]['tested']}）"); ax.set_xlabel("ΔPSI")
    axes[0].set_ylabel("-log10 FDR")
    _save(plt, fig, plots, "as_volcano", manifest, f"可变剪切火山图：{contrast}",
          f"{note}。五类事件各一幅，括号为显著事件数/可检验事件数。",
          "横轴是目标组减参考组的剪接比例（PSI）差，纵轴越高越显著；右上与左上的彩色点是显著事件。", int(sum(c["tested"] for c in counts.values())),
          "rMATS likelihood-ratio test on junction counts, Benjamini-Hochberg FDR")
    fig, ax = plt.subplots(figsize=(6, 4))
    width = 0.38
    xs = range(len(AS_TYPES))
    ax.bar([x - width / 2 for x in xs], [counts[k]["higher_in_target"] for k in AS_TYPES], width, color=theme.up_color(), label=f"{target} 更高")
    ax.bar([x + width / 2 for x in xs], [counts[k]["lower_in_target"] for k in AS_TYPES], width, color=theme.down_color(), label=f"{target} 更低")
    ax.set_xticks(list(xs)); ax.set_xticklabels(AS_TYPES); ax.set_ylabel("显著事件数"); ax.legend()
    _save(plt, fig, plots, "as_event_counts", manifest, f"显著可变剪切事件数：{contrast}", f"{note}。",
          "按事件类型统计显著事件数，红色表示目标组中包含形式的比例更高。", int(sum(c["significant"] for c in counts.values())),
          "rMATS, FDR and |ΔPSI| thresholds")
    both = pd.concat([frames[k].dropna(subset=["psi_reference", "psi_target"]) for k in AS_TYPES])
    fig, ax = plt.subplots(figsize=(4.8, 4.6))
    ax.scatter(both["psi_reference"], both["psi_target"], s=3, c=theme.neutral_color(), alpha=0.4)
    sig = both[both["significant"]]
    ax.scatter(sig["psi_reference"], sig["psi_target"], s=5, c=theme.up_color())
    ax.plot([0, 1], [0, 1], lw=0.6, c="grey"); ax.set_xlabel(f"PSI（{reference}）"); ax.set_ylabel(f"PSI（{target}）")
    _save(plt, fig, plots, "psi_scatter", manifest, f"两组平均 PSI：{contrast}", f"{note}；全部可检验事件 n={len(both)}。",
          "点越靠近对角线两组越相同；彩色点为显著事件。", int(len(both)), "descriptive")
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    ax.hist(both["delta_psi_target_minus_reference"].dropna(), bins=60, color=theme.categorical(0))
    ax.set_xlabel("ΔPSI"); ax.set_ylabel("事件数"); ax.set_yscale("log")
    _save(plt, fig, plots, "delta_psi_distribution", manifest, f"ΔPSI 分布：{contrast}", f"{note}；n={len(both)}。",
          "分布集中在 0 附近属正常；两侧拖尾越长，组间剪接差异越多。", int(len(both)), "descriptive")
    # inclusion vs skipping junction counts for the most significant events (one figure each)
    if len(significant):
        for _, event in significant.sort_values("FDR").head(5).iterrows():
            raw = frames[event["event_type"]]
            raw = raw[raw["ID"] == event["ID"]].iloc[0]
            inc1, skip1 = [float(v) for v in str(raw["IJC_SAMPLE_1"]).split(",")], [float(v) for v in str(raw["SJC_SAMPLE_1"]).split(",")]
            inc2, skip2 = [float(v) for v in str(raw["IJC_SAMPLE_2"]).split(",")], [float(v) for v in str(raw["SJC_SAMPLE_2"]).split(",")]
            labels = [f"{reference}-{i + 1}" for i in range(len(inc1))] + [f"{target}-{i + 1}" for i in range(len(inc2))]
            fig, ax = plt.subplots(figsize=(5, 3.6))
            ax.bar(labels, inc1 + inc2, label="包含形式读段", color=theme.categorical(0))
            ax.bar(labels, skip1 + skip2, bottom=inc1 + inc2, label="跳跃形式读段", color=theme.categorical(2))
            ax.set_ylabel("跨剪接读段数"); ax.legend(fontsize=6); plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
            stem = f"event_{event['event_type']}_{raw['geneSymbol']}_{int(event['ID'])}".replace("/", "_")
            _save(plt, fig, plots, stem, manifest, f"{event['event_type']} 事件：{raw['geneSymbol']}",
                  f"{contrast} 中 FDR 最低的事件之一：{raw['geneSymbol']}（{raw['chr']}，{raw['strand']}），"
                  f"ΔPSI={event['delta_psi_target_minus_reference']:.2f}，FDR={event['FDR']:.2g}。",
                  "每根柱是一个样本的跨剪接读段，下部为包含形式、上部为跳跃形式；两组柱的比例不同即剪接差异。", len(labels),
                  "rMATS junction counts")
    _write_manifest(plots, manifest)
    return {"contrast": contrast, **{f"{k}_significant": counts[k]["significant"] for k in AS_TYPES},
            "tested": sum(c["tested"] for c in counts.values()), "genes": int(len(set(significant["geneSymbol"]))) if len(significant) else 0}


def _gene_index(gtf: Path) -> dict[str, tuple[list[int], list[int], list[str]]]:
    """Per chromosome sorted gene starts, ends and symbols (for annotating variants)."""
    genes: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    attribute = re.compile(r'(\w+) "([^"]*)"')
    with gtf.open() as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) > 8 and fields[2] == "gene":
                values = dict(attribute.findall(fields[8]))
                genes[fields[0]].append((int(fields[3]), int(fields[4]), values.get("gene_name") or values.get("gene_id", "")))
    return {c: ([g[0] for g in sorted(v)], [g[1] for g in sorted(v)], [g[2] for g in sorted(v)]) for c, v in genes.items()}


def write_snp(package: Path, vcfs: dict[str, Path], bcftools: str, gtf: Path, groups: dict[str, str],
              contrasts: list[tuple[str, str, str]]) -> dict:
    import subprocess
    base = package / "7.SNP" / "1.snpsite"     # tables
    stat = package / "7.SNP" / "3.stat"        # figures
    plt, theme = _figure(base)
    manifest: list[dict] = []
    genes = _gene_index(gtf)
    records, per_sample = [], {}
    for sample, vcf in vcfs.items():
        text = subprocess.run([bcftools, "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t[%DP]\t[%GT]\n", str(vcf)],
                              capture_output=True, text=True, check=True).stdout
        rows = [line.split("\t") for line in text.splitlines() if line]
        per_sample[sample] = rows
        for chrom, pos, ref, alt, qual, depth, gt in rows:
            records.append((chrom, int(pos), ref, alt, sample, float(qual), int(depth) if depth.isdigit() else 0, gt))
    frame = pd.DataFrame(records, columns=["chrom", "pos", "ref", "alt", "sample", "qual", "depth", "genotype"])
    frame["type"] = ["SNP" if len(r) == 1 and len(a) == 1 else "indel" for r, a in zip(frame["ref"], frame["alt"])]
    if len(frame):
        def symbol(chrom: str, pos: int) -> str:
            starts, ends, names = genes.get(chrom, ([], [], []))
            i = bisect.bisect_right(starts, pos) - 1
            hits = [names[j] for j in range(max(i - 5, 0), i + 1) if ends[j] >= pos]
            return hits[-1] if hits else ""
        keys = frame[["chrom", "pos"]].drop_duplicates()
        lookup = {(c, p): symbol(c, p) for c, p in zip(keys["chrom"], keys["pos"])}
        frame["gene"] = [lookup[(c, p)] for c, p in zip(frame["chrom"], frame["pos"])]
    else:
        frame["gene"] = []
    names = list(vcfs)
    _tsv(base / "variants_per_sample.tsv", frame)
    stats = []
    for sample in names:
        sub = frame[frame["sample"] == sample]
        snp = sub[sub["type"] == "SNP"]
        transitions = sum(1 for r, a in zip(snp["ref"], snp["alt"]) if {r, a} in ({"A", "G"}, {"C", "T"}))
        stats.append({"sample": sample, "group": groups.get(sample, ""), "variants": len(sub), "snps": len(snp),
                      "indels": int((sub["type"] == "indel").sum()), "ti_tv": round(transitions / max(len(snp) - transitions, 1), 3),
                      "heterozygous": int((sub["genotype"].str.contains("0[/|]1|1[/|]0|0[|/]2", regex=True)).sum()),
                      "median_depth": float(sub["depth"].median()) if len(sub) else 0.0})
    _tsv(base / "variant_summary.tsv", pd.DataFrame(stats))
    present = frame.assign(key=frame["chrom"] + ":" + frame["pos"].astype(str) + ":" + frame["ref"] + ">" + frame["alt"])
    matrix = pd.crosstab(present["key"], present["sample"]).reindex(columns=names, fill_value=0) if len(present) else pd.DataFrame(columns=names)
    merged = matrix.reset_index()
    _tsv(base / "variants_merged_presence.tsv", merged)
    group_rows = []
    for contrast, reference, target in contrasts:
        ref_samples = [s for s in names if groups.get(s) == reference]
        tgt_samples = [s for s in names if groups.get(s) == target]
        if not len(matrix) or not ref_samples or not tgt_samples:
            continue
        only_t = matrix[(matrix[tgt_samples].sum(axis=1) == len(tgt_samples)) & (matrix[ref_samples].sum(axis=1) == 0)]
        only_r = matrix[(matrix[ref_samples].sum(axis=1) == len(ref_samples)) & (matrix[tgt_samples].sum(axis=1) == 0)]
        rows = [(k, f"{target} 全部检出、{reference} 均未检出") for k in only_t.index] + \
               [(k, f"{reference} 全部检出、{target} 均未检出") for k in only_r.index]
        table = pd.DataFrame(rows, columns=["variant", "pattern"])
        if len(table):
            parts = table["variant"].str.extract(r"^(?P<chrom>[^:]+):(?P<pos>\d+):(?P<ref>[^>]+)>(?P<alt>.+)$")
            table = pd.concat([parts, table["pattern"]], axis=1)
            table["gene"] = [lookup.get((c, int(p)), "") if len(frame) else "" for c, p in zip(table["chrom"], table["pos"])]
        else:
            table = pd.DataFrame(columns=["chrom", "pos", "ref", "alt", "pattern", "gene"])
        _tsv(base / f"group_specific_variants_{contrast}.tsv", table)
        group_rows.append({"contrast": contrast, "only_in_target": len(only_t), "only_in_reference": len(only_r)})
    if group_rows:
        _tsv(base / "group_specific_variant_counts.tsv", pd.DataFrame(group_rows))
    ordered = pd.DataFrame(stats)
    fig, ax = plt.subplots(figsize=(max(6, 0.5 * len(names) + 3), 4))
    ax.bar(names, ordered["snps"], label="SNP", color=theme.categorical(0))
    ax.bar(names, ordered["indels"], bottom=ordered["snps"], label="indel", color=theme.categorical(2))
    ax.set_ylabel("变异数"); ax.legend(); plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    _save(plt, fig, stat, "variant_counts", manifest, "每个样本的变异数",
          f"RNA 比对上的变异检测（bcftools，QUAL≥30、深度≥10），样本 n={len(names)}。",
          "SNP 与插入缺失各一段；同组样本数量应接近。样本与参考基因组的品系差异会让所有样本共有大量变异。", len(names), "descriptive")
    fig, ax = plt.subplots(figsize=(5, 3.8))
    ax.bar(names, ordered["ti_tv"], color=theme.categorical(0)); ax.axhline(2.0, ls=":", c="grey", lw=0.7)
    ax.set_ylabel("转换/颠换比（Ti/Tv）"); plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    _save(plt, fig, stat, "ti_tv", manifest, "转换/颠换比", f"每个样本（n={len(names)}）SNP 的 Ti/Tv，虚线为 2.0。",
          "真实变异的 Ti/Tv 通常明显大于 0.5；明显偏低提示假阳性占比高。", len(names), "descriptive")
    subs = Counter()
    for r, a in zip(frame.loc[frame["type"] == "SNP", "ref"], frame.loc[frame["type"] == "SNP", "alt"]):
        subs[f"{r}>{a}"] += 1
    fig, ax = plt.subplots(figsize=(7, 3.8))
    labels = sorted(subs)
    ax.bar(labels, [subs[k] for k in labels], color=theme.categorical(0)); plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    ax.set_ylabel("SNP 数（全部样本合计）")
    _save(plt, fig, stat, "substitution_spectrum", manifest, "碱基替换谱",
          f"全部样本合计的 12 种单碱基替换计数，SNP n={int(sum(subs.values()))}。",
          "A>G 与 T>C 同时偏高是 RNA 编辑（A-to-I）的特征；其余类型反映品系差异和测序错误。", int(sum(subs.values())), "descriptive")
    fig, ax = plt.subplots(figsize=(5.5, 3.8))
    for sample in names:
        d = frame.loc[frame["sample"] == sample, "depth"].clip(upper=300)
        ax.hist(d, bins=60, histtype="step", label=sample)
    ax.set_xlabel("变异位点深度"); ax.set_ylabel("变异数"); ax.set_yscale("log")
    if len(names) <= 8:
        ax.legend(fontsize=6)
    _save(plt, fig, stat, "depth_distribution", manifest, "变异位点的深度分布", f"每个样本（n={len(names)}）变异位点的覆盖深度，大于 300 的并入 300。",
          "深度集中在较高处说明检出的是稳定覆盖的位点。", len(names), "descriptive")
    order = HUMAN if any(c in HUMAN[19:] for c in frame["chrom"]) else CANONICAL
    counts = frame.groupby("chrom").size()
    per_chrom = counts.reindex([c for c in order if c in counts.index] or list(counts.index)).fillna(0)
    fig, ax = plt.subplots(figsize=(8, 3.6))
    ax.bar(per_chrom.index, per_chrom.values, color=theme.categorical(0)); plt.setp(ax.get_xticklabels(), rotation=60, ha="right")
    ax.set_ylabel("变异数（全部样本合计）")
    _save(plt, fig, stat, "variants_per_chromosome", manifest, "各染色体的变异数",
          f"全部样本合计的变异在染色体上的分布，n={len(frame)}。", "染色体越长、基因越多，变异通常越多；个别染色体异常集中提示区域性差异。", int(len(frame)), "descriptive")
    if len(names) > 1 and len(matrix):
        sets = {s: set(matrix.index[matrix[s] > 0]) for s in names}
        jac = pd.DataFrame([[len(sets[a] & sets[b]) / max(len(sets[a] | sets[b]), 1) for b in names] for a in names], index=names, columns=names)
        _tsv(base / "sample_variant_jaccard.tsv", jac.reset_index().rename(columns={"index": "sample"}))
        fig, ax = plt.subplots(figsize=(5.2, 4.6))
        image = ax.imshow(jac.values, cmap=theme.continuous_cmap(), vmin=0, vmax=1)
        ax.set_xticks(range(len(names))); ax.set_xticklabels(names, rotation=60, ha="right", fontsize=6)
        ax.set_yticks(range(len(names))); ax.set_yticklabels(names, fontsize=6); fig.colorbar(image, ax=ax, label="Jaccard 相似度")
        _save(plt, fig, stat, "sample_variant_similarity", manifest, "样本间变异相似度",
              f"两两样本检出变异集合的 Jaccard 相似度，样本 n={len(names)}。",
              "同一个体或同品系来源的样本相似度高；个别样本明显偏低可能是样本混淆或污染。", len(names), "descriptive")
    _write_manifest(stat, manifest)
    return {"variants": int(len(frame)), "samples": len(names)}


def run_alignment(*, work: Path, package: Path, samples: dict, qc_rows: list[dict], per_sample: Path,
                  genome: Path, gtf: Path, fastp: str, design: dict, organism: str, threads: int, ram_gb: int,
                  sparse: int, prebuilt_index: Path | None = None) -> dict:
    """Align every sample, then write ``2.Mapping/star``, ``6.AS`` and ``7.SNP`` into ``package``."""
    from .oneclick import _design_from_meta
    steps = Steps(work)
    star, samtools, bcftools = find_tool("STAR"), find_tool("samtools"), find_tool("bcftools")
    rmats = find_tool("rmats.py")
    sheet = per_sample
    resolved = _design_from_meta(sheet, group_column=design.get("group_column"), reference=design.get("reference"),
                                 target=design.get("target"), contrasts_path=design.get("contrasts"), name="align")
    from .inputs import read_table
    groups = {str(r["sample"]): str(r[resolved.group_column]).strip() for r in read_table(sheet)}
    probe = [r for r in qc_rows]
    read_length = int(max(r.get("mean_read_length", 0) for r in probe) or 0) if probe and "mean_read_length" in probe[0] else 0
    index = prebuilt_index or build_star_index(steps, work, star, samtools, genome, gtf, threads, ram_gb, sparse,
                                                read_length or 100)
    reference_gtf = work / "reference" / "annotation.gtf"
    _plain(gtf, reference_gtf)
    reference_fa = work / "reference" / "genome.fa"
    _plain(genome, reference_fa)
    rows = []
    for name, runs in samples.items():
        rows.append(align_sample(steps, work, fastp, star, samtools, index, name, runs, threads, ram_gb))
    idx = {r["sample"]: bam_stats(steps, work, samtools, r["sample"], r["bam"])["idxstats"] for r in rows}
    write_mapping(package, rows, idx, groups)
    paired = all(r["layout"] == "paired" for r in rows)
    read_length = int(math.ceil(max(r["mean_read_length"] for r in rows)))
    libraries = Counter(q["library_type"] for q in qc_rows)
    top = libraries.most_common(1)[0][0]
    libtype = LIB_RMATS.get(top, "fr-unstranded")
    bam_of = {r["sample"]: r["bam"] for r in rows}
    summaries = []
    for contrast in resolved.contrasts:
        b1 = [bam_of[s] for s in samples if groups[s] == contrast.reference]
        b2 = [bam_of[s] for s in samples if groups[s] == contrast.target]
        if not b1 or not b2:
            continue
        source = rmats_contrast(steps, work, rmats, reference_gtf, contrast.id, b1, b2, paired, read_length, libtype, threads)
        summaries.append(write_as(package, contrast.id, source, contrast.reference, contrast.target))
    if summaries:
        _tsv(package / "6.AS" / "1.daslist" / "all_contrasts_summary.tsv", pd.DataFrame(summaries))
    vcfs = {r["sample"]: call_variants(steps, work, bcftools, reference_fa, r["sample"], r["bam"], organism, threads) for r in rows}
    snp = write_snp(package, vcfs, bcftools, reference_gtf, groups,
                    [(c.id, c.reference, c.target) for c in resolved.contrasts])
    _tsv(package / "0.SupFile" / "upstream" / "alignment_steps.tsv",
         pd.DataFrame([{k: r[k] for k in ("step", "seconds", "peak_rss_mb")} for r in steps.records]))
    (package / "0.SupFile" / "upstream" / "alignment_parameters.json").write_text(json.dumps({
        "star": tool_version(star), "samtools": tool_version(samtools), "bcftools": tool_version(bcftools),
        "rmats": tool_version(rmats), "genomeSAsparseD": sparse, "rmats_libType": libtype, "rmats_readLength": read_length,
        "rmats_thresholds": {"FDR": FDR_CUT, "abs_delta_psi": DPSI_CUT},
        "variant_filter": "QUAL>=30 && INFO/DP>=10; mpileup -q20 -Q20 -d500", "variants": snp,
    }, ensure_ascii=False, indent=2) + "\n")
    return {"index": str(index), "contrasts": [s["contrast"] for s in summaries]}
