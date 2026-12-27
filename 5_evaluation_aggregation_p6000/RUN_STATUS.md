# p6000 阶段 5 正式运行状态（已全部完成 ✅）

> 最后更新：2026-12-26 19:20（Asia/Shanghai）
> 运行方式：`setsid nohup bash scripts/run_full_detached.sh`（脱离 DSH/GUI 会话，PPID=1）。
> 正式运行 2026-12-26 17:55 → 19:11，**`_logs/full_detached.exit = 0`，无失败**；
> `_logs/full_detached.failed` 为空。

## 运行进度（全部完成）

| arm | 状态 | 结果摘要 |
|---|---|---|
| P12 / ADI-98218_seed_10086 / `seed_44_rep0` | ✅ 完成 | 1000/1000，0 缺失；antibody 8、ppi 3、interface 1；TM0.5/0.7/0.8=1 簇、TM0.95=2 簇；1 个稳定家族；记录 0.497 GPU-h（含缓存复用） |
| P123 / h-NbBCII10 / `seed_43_rep0` | ✅ 完成 | 1000/1000，0 缺失；antibody 1、ppi 0、interface 0；TM0.5/0.7/0.8=1 簇、TM0.95=10 簇；0 稳定家族；2.924 GPU-h |
| P123 / h-NbBCII10 / `seed_45_rep4` | ✅ 完成 | 1000/1000，0 缺失；antibody 1、ppi 1、interface 1；TM0.5/0.7/0.8=1 簇、TM0.95=8 簇；0 稳定家族；2.976 GPU-h |
| 跨模式/候选对比（`modes`） | ✅ 完成 | 3000 chain 统一聚类；所有 checks=true；mode 判定 P12/P123 均为 `hold_no_stable_family`；记录 GPU-h 合计 6.397 |

补充：`smoke --mode all` 三个 arm 均 AUDIT PASS；`report` 已重新生成并纳入冒烟时间。
`RSA`/`TM` 等结论详见 `reports/modes/mode_comparison.md` 与 `reports/RESULTS_SUMMARY.md`。

## 查看结果

```bash
cd /data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000
python3 scripts/collect_results.py              # 重新生成汇总
cat reports/RESULTS_SUMMARY.md                  # 一页汇总（三 arm + 跨模式）
# Word 排版版：reports/RESULTS_SUMMARY.docx（9 页，封面+核心结论+表格+附录）
# 重新生成 Word：/data1/lxg/venvs/office-docs/bin/python scripts/make_results_docx.py
cat reports/P12/ADI-98218_seed_10086/seed_44_rep0/evaluation_report.md
cat reports/P123/h-NbBCII10/seed_43_rep0/evaluation_report.md
cat reports/P123/h-NbBCII10/seed_45_rep4/evaluation_report.md
cat reports/modes/mode_comparison.md            # P12 vs P123 / 候选 arm 对比
cat _logs/full_detached.latest.out              # 运行日志
```

## 关键产物

- 逐设计主表：`evaluation/<mode>/<framework>/<arm>/evaluation_metrics/per_example_metrics.csv`
  （每 arm 1000 行 × 117 列，0 缺失）
- 单 arm：`reports/<mode>/<framework>/<arm>/`（`evaluation_report.md`、`pass_rate_summary.json`、
  `top_families.tsv`、`singleton_outliers.tsv`、`foldseek_clusters_tm*.tsv`、`provenance.json`、
  `completeness*.json`、`expected_columns.txt`、`smoke_timing.json` 等）
- 跨模式：`reports/modes/mode_comparison.{csv,md,json}`、`mode_designs.tsv`、`mode_passers.tsv`、
  `mode_top_clusters.tsv`、`mode_chains/pool/`（3000 条）
- 汇总：`reports/RESULTS_SUMMARY.{md,json}`；Word 排版版 `reports/RESULTS_SUMMARY.docx`
- 报告生成脚本：`scripts/collect_results.py`（汇总）、`scripts/make_results_docx.py`（Word）
