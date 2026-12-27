# P12/ADI-98218 500 设计规模化生成报告

生成时间：2026-11-30T00:53:16+08:00
批次：5 × 100 = 500 个设计（全局 rep0..499）
参数：~metrics、4 卡官方分片（每卡 25）、batch_size=25、seed=[42, 46, 50, 54, 58]

## 账本

- scale 设计数：500（全账本 514）
- scale 指标观测行：4000
- 事件类型：{'design': 514, 'metrics': 570, 'oracle_evaluation': 28, 'oracle_prediction': 28, 'run_status': 19}
- reconcile：PASS
- evaluate-passers：未执行（评估阶段才可执行）

## 预算

- 生成 GPU-hours：2.1733 / 6.0（OK）

## 唯一性诊断（L0）

- VHH 链长范围：[118, 118]
- 唯一序列 sha256：474 / 500
- 逐位重复序列数：20
- L0 明细表（500 行）：/home/usr001/CD3-VHH/0_campaign_ledger/reports/unique_v1_l0_sequences.tsv
- L1 95% 簇：AF3 评估后按 unique_v1 契约计算（execution_status=NOT_YET_COMPUTED）

## 批次

| batch | seed | rep offset | 设计数 | elapsed s | GPU-h | verify | 账本设计 |
|---|---|---|---|---|---|---|---|
| b01 | 42 | 0 | 100 | 387 | 0.430 | OK | 100 |
| b02 | 46 | 100 | 100 | 392 | 0.436 | OK | 100 |
| b03 | 50 | 200 | 100 | 391 | 0.434 | OK | 100 |
| b04 | 54 | 300 | 100 | 387 | 0.430 | OK | 100 |
| b05 | 58 | 400 | 100 | 399 | 0.443 | OK | 100 |
