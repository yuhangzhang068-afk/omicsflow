#!/usr/bin/env python3
"""Evaluate the preregistered claims C1-C13 of docs/VALIDATION_GSE60450.md against a delivery package.

The criteria below are copied from that document as written before the full run; do not change them here
without changing (and re-dating) the document.  Usage: validate_gse60450.py <delivery_dir>
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
D = Path(sys.argv[1])
diff = {n: pd.read_csv(D / "4.Differential" / "differential" / f"{n}.tsv", sep="\t")
        for n in ("luminal_lactate_vs_pregnant", "basal_lactate_vs_pregnant", "luminal_lactate_vs_virgin")}
tpm = pd.read_csv(D / "2.Mapping" / "salmon" / "gene_tpm.tsv", sep="\t")
# a symbol shared by several gene ids is resolved to the id with the larger total TPM
tpm = tpm.assign(_t=tpm.drop(columns=["gene_id", "gene_name"]).sum(axis=1)).sort_values("_t", ascending=False).drop_duplicates("gene_name").set_index("gene_name")
# a symbol shared by several gene ids is resolved to the id with the larger baseMean
LP, BP, LV = (diff[k].sort_values("baseMean", ascending=False).drop_duplicates("gene_name").set_index("gene_name") for k in ("luminal_lactate_vs_pregnant", "basal_lactate_vs_pregnant", "luminal_lactate_vs_virgin"))
out: list[str] = []


def say(tag: str, verdict: str, note: str) -> None:
    out.append(f"{tag}\t{verdict}\t{note}")


def row(table, gene):
    return table.loc[gene] if gene in table.index and not isinstance(table.loc[gene], pd.DataFrame) else None


def fc(table, gene):
    r = row(table, gene)
    return None if r is None else (float(r["log2FoldChange"]), float(r["padj"]) if pd.notna(r["padj"]) else float("nan"))


sig = lambda t: set(t.index[(t["padj"] < 0.05) & (t["log2FoldChange"].abs() >= 1)])
sl, sb = sig(LP), sig(BP)
say("C1", "一致" if len(sl) >= 1.5 * len(sb) else "不一致", f"luminal {len(sl)} 个，basal {len(sb)} 个，比值 {len(sl) / max(len(sb), 1):.2f}")
inter = sl & sb
say("C2", "一致" if len(inter) < 0.5 * min(len(sl), len(sb)) else "不一致", f"交集 {len(inter)}，较小集合 {min(len(sl), len(sb))}，占 {len(inter) / max(min(len(sl), len(sb)), 1):.1%}")
m = fc(LP, "Mcl1")
say("C3", "无法核对" if m is None else ("一致" if -2 <= m[0] <= 0 else "不一致"), f"Mcl1 log2FC {m[0]:.2f}，padj {m[1]:.3g}" if m else "结果表中没有 Mcl1")
up = LP[(LP["padj"] < 0.05) & (LP["log2FoldChange"] > 0)].sort_values("log2FoldChange", ascending=False)
names = list(up.index)
e = fc(LP, "Egf")
rank = names.index("Egf") + 1 if "Egf" in names else None
say("C4", "无法核对" if e is None else ("一致" if rank and rank <= 10 else "不一致"), f"Egf log2FC {e[0]:.2f}，padj {e[1]:.3g}，在 {len(names)} 个显著上调基因中第 {rank}" if e else "没有 Egf")
say("C5", "无法核对" if e is None else ("一致" if e[1] < 0.05 and e[0] >= 3 else "不一致"), f"Egf log2FC {e[0]:.2f}（{2 ** e[0]:.1f} 倍），padj {e[1]:.3g}" if e else "没有 Egf")
gmt = {}
for line in (ROOT / "omicsflow" / "datasets" / "m5.go.mf.v2023.2.Mm.symbols.gmt").read_text().splitlines():
    p = line.split("\t"); gmt[p[0]] = set(p[2:])
pool = (gmt["GOMF_CYTOKINE_ACTIVITY"] | gmt["GOMF_GROWTH_FACTOR_ACTIVITY"]) & set(up.index)
top = up.loc[sorted(pool, key=lambda g: -up.loc[g, "log2FoldChange"])]
say("C6", "一致" if len(top) and top.index[0] == "Egf" else "不一致",
    "上调的细胞因子/生长因子前 5：" + "；".join(f"{g} {up.loc[g, 'log2FoldChange']:.2f}" for g in top.index[:5]))
rec = {g: fc(LP, g) for g in ("Egfr", "Erbb2", "Erbb3")}
say("C7", "无法核对" if None in rec.values() else ("一致" if all(abs(v[0]) < 2 for v in rec.values()) else "不一致"),
    "；".join(f"{g} {v[0]:.2f}" if v else f"{g} 缺失" for g, v in rec.items()))
lig = ["Tgfa", "Areg", "Btc", "Hbegf", "Ereg", "Epgn", "Nrg1", "Nrg2", "Nrg3", "Nrg4"]
hits = [(g, fc(LP, g)) for g in lig]
bad = [g for g, v in hits if v and v[1] < 0.05 and v[0] >= 1]
say("C8", "一致" if not bad else "不一致", "；".join(f"{g} {v[0]:.2f}(padj {v[1]:.2g})" if v else f"{g} 缺失" for g, v in hits) + (f"。显著上调：{bad}" if bad else ""))
grp = {"basal_pregnant": ["basal_pregnant_1", "basal_pregnant_2"], "luminal_pregnant": ["luminal_pregnant_1", "luminal_pregnant_2"],
       "basal_lactate": ["basal_lactate_1", "basal_lactate_2"], "luminal_lactate": ["luminal_lactate_1", "luminal_lactate_2"]}
mean = lambda g, k: float(tpm.loc[g, grp[k]].mean())
ok9, notes = True, []
for g in ("Nrg1", "Nrg2"):
    for st in ("pregnant", "lactate"):
        b, l = mean(g, f"basal_{st}"), mean(g, f"luminal_{st}")
        ok9 &= b > l
        notes.append(f"{g} {st} basal {b:.2f} / luminal {l:.2f}")
say("C9", "一致" if ok9 else "不一致", "；".join(notes))
r10 = {g: fc(LV, g) for g in ("Btc", "Areg")}
say("C10", "无法核对" if None in r10.values() else ("一致" if all(v[0] <= -2 and v[1] < 0.05 for v in r10.values()) else "不一致"),
    "；".join(f"{g} {v[0]:.2f}(padj {v[1]:.2g})" if v else f"{g} 缺失" for g, v in r10.items()))
r11 = {g: fc(LP, g) for g in ("Huwe1", "Fbxw7", "Trim17", "Usp9x")}
say("C11", "无法核对" if None in r11.values() else ("一致" if all(abs(v[0]) < 1 for v in r11.values()) else "不一致"),
    "；".join(f"{g} {v[0]:.2f}" if v else f"{g} 缺失（表达量过低，被过滤）" for g, v in r11.items()))


def terms(name, pattern):
    t = pd.read_csv(D / "5.Enrichment" / "tables" / "gsea" / "go_bp" / f"{name}_GSEA.tsv", sep="\t")
    t = t[(t["padj"] < 0.25) & (t["nes"] > 0)]
    return t[t["term"].str.contains(pattern, regex=True)][["term", "nes", "padj"]]


syn = terms("luminal_lactate_vs_pregnant", r"LIPID.*BIOSYNTHETIC|FATTY_ACID.*BIOSYNTHETIC|STEROL.*BIOSYNTHETIC|PHOSPHOLIPID.*BIOSYNTHETIC")
trn = terms("luminal_lactate_vs_pregnant", r"LIPID.*TRANSPORT|FATTY_ACID.*TRANSPORT|LIPID_LOCALIZATION|LIPID.*EXPORT")
say("C12", "一致" if len(syn) and len(trn) else "不一致",
    f"合成类 {len(syn)} 条（{'；'.join(syn['term'].head(2))}）；转运类 {len(trn)} 条（{'；'.join(trn['term'].head(2))}）")
con = terms("basal_lactate_vs_pregnant", r"MUSCLE|CONTRACTION|ACTOMYOSIN|MYOFIBRIL|SARCOMERE")
say("C13", "一致" if len(con) else "不一致", f"{len(con)} 条（{'；'.join(con['term'].head(3))}）")
print("\n".join(out))
