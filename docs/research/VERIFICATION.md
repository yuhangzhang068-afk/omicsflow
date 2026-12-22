# 调研引文复核

核验对象是档案第 4、5 节的逐字引文。按引用编号、原文和 URL 对齐两套解析结果，并绑定档案 SHA-256。GitHub 项目元数据单独计为补充来源，不能充当引文。这里没有独立评审意见。

## 重跑顺序

从仓库根目录执行。浏览器需要本机 Chrome 和 web 依赖。最后两步只读引用同级仓库的核查模块。核查时该模块仍在开发，回执记录了实际源码散列。

```sh
node scripts/research_browser.cjs
python3 scripts/verify_dossier.py --refresh
export PYTHONPATH=../agent-crosscheck PYTHONDONTWRITEBYTECODE=1
python3 -m scripts.crosscheck_dossier --live
python3 -m scripts.crosscheck_dossier
python3 -m unittest tests.test_dossier
```

- QUOTE_AUDIT.json 记录了第一轮 49 条命中及正文位置。Reddit 五个快照取自匿名 Chrome 正文。若抓取被阻拦，保留 NEEDS_BROWSER，重新采集前不作内容判断。
- CROSSCHECK_HTTP.json 使用核查器自带客户端和独立缓存，39 条命中。GitHub 的 10 条返回 HTTP 403，此步退出非零，保留失败记录。
- CROSSCHECK_SNAPSHOTS.json 以独立核查器重新解析整个档案，读取第一轮缓存中的原始页面或 API 响应。此步没有联网再抓取。解析器输入为正文，不读第一轮匹配位置或判定结果。49 条全部命中，原始响应哈希可逐 URL 追溯。
- 两套检查都执行字符规范化。第一套要求连续匹配。快照仅本地缓存，后续抓取可能因内容变更产生差异。不能从本次回执推断未来网络可用性。
