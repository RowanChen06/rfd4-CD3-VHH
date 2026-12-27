# Attempt 01（已作废，保留证据）

时间：2026-11-29
现象：`runs.started_at` / `runs.finished_at` 为空。

根因：`campaign_emit_events.py` 读取 `run_status.tsv` 的键是 `started` / `finished`，
但事件里写的是 `started_at` / `finished_at`，取不到值后写入 NULL。

处置：按官方契约“已导入事件不可编辑”，不修补旧库，而是整份重跑一次账本；
旧库、旧事件与旧导出整体移入本目录留档。新账本自 `attempt 02` 起生效。
