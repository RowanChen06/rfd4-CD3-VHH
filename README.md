# CD3-VHH：CD3ε 纳米抗体从头设计（RFD4-Proteina + AlphaFold3 双 oracle）

本仓库是 **CD3-VHH** 项目的代码、配置、文档与结果汇总快照：以 **CD3δ/ε 异二聚体** 为靶点，在固定表位上用
**RFD4-Proteina** 从头设计 **VHH 单域抗体**（只重设计 CDR1–3，框架与靶点保持不动），再用 **AlphaFold3 双 oracle**
（on-target 重折叠 + apo 重折叠）筛选，最后对通过者做 **partial diffusion** 局部精修与重打分。

> 源目录 `/data1/cyx/CD3-VHH` 共约 **25 GB / 7.6 万个文件**（63,913 个常规文件 + 12,196 个软链接）。本仓库收录其中约 **18 GB**（44,184 个文件 + 12,196 个相对软链接）：
> 全部代码、配置、文档、报告与输入结构；`0_campaign_ledger`、`1_environment`、`2_annotated-cif`、
> `3_small_generate_eval_p6000`、`4_expend_generate_p6000`、`5_evaluation_aggregation_p6000`、`6_refine_eval_p6000`、`VHH`
> 八个目录已完整纳入，以及 `highlights/` 中的通过设计子集。
> Git 压缩后 `.git` 约 **1.7 GiB**；未纳入的旧阶段原始产出（约 7 GB）见文末「仓库范围与未纳入数据」。

## 关键结果速览

### 旧服务器完整闭环（阶段 0–6）

| 阶段 | 投料 | 通过 / 保留 | 通过率 | GPU·h |
|---|---|---|---|---|
| 阶段 3 pilot（seed=42） | 14 个设计 | 1（双判据） | 7.1% | 0.598 |
| 阶段 3 复跑（5 个 seed） | 70 个任务 | 1（仅 ppi） | 1.4% | — |
| 阶段 4 + 5 扩产与评估 | 500 个设计 | 12 | 2.4% | 4.118 |
| 阶段 6 精修（12 父本 × 3 档 × 12 复制） | 432 个子代 | 288 keep | 66.7% | 2.347 |
| **合计** | **1016 个结构** | **12 + 288** | — | **≈7.06** |

三条核心结论（详见 [`reports/CD3-VHH_全流程复盘_v1.md`](reports/CD3-VHH_全流程复盘_v1.md)）：

1. **瓶颈在判别，不在生成**：生成器几乎总能"够到"热点，但 AF3 重折叠一刀砍掉 97.6% 的设计；
   单纯增加生成算力不能线性换来更多通过者。
2. **多样性坍缩是最大隐性成本**：500 个设计只收敛出 1 个结构家族、1 个表位、1 套 paratope 拓扑；
   改 seed 无效，必须改条件（换支架、换表位、换热点组合）。
3. **阶段 6 的"66.7% 提升"含重折叠噪声**：145 个序列与父本完全相同的子代中，仍有 108 个（74.5%）被判"改进"。

### RTX PRO 6000 适配与大规模验证（`*_p6000`）

- **阶段 3 初筛**：3 个通过设计（[`3_small_generate_eval_p6000/pass_candidates.json`](3_small_generate_eval_p6000/pass_candidates.json)）；
  另一轮 490 设计初筛为 0 通过（[`3_small_generate_eval_490/`](3_small_generate_eval_490/)）。
- **阶段 4 扩产**：P12（ADI-98218）1 个 arm × 1000 + P123（h-NbBCII10）2 个 arm × 1000 = **3000 个设计**
  （[`4_expend_generate_p6000/README_p6000.md`](4_expend_generate_p6000/README_p6000.md)）。
- **阶段 5 评估**：3000/3000 完成 AF3 双 oracle 评估；按 antibody / ppi 判据筛出 **12 个 passer**
  （antibody pass 10 个、ppi pass 4 个）；3 个 arm 在 TM=0.5 下均只有 1 个簇，P123 无稳定家族，
  mode 判定 `hold_no_stable_family`（[`RESULTS_SUMMARY.md`](5_evaluation_aggregation_p6000/reports/RESULTS_SUMMARY.md)、
  [`mode_comparison.md`](5_evaluation_aggregation_p6000/reports/modes/mode_comparison.md)）。
- **阶段 6 精修**：在 p6000 阶段 5 父本池上做 partial diffusion（`f015` / `f025` / `f035` 三档）与 AF3 双 oracle 重打分；
  本轮按 `--parents` 完成 P12（`seed_44_rep0`，父本 `p246`）与 P123（`seed_45_rep4`，父本 `p602`）两个 arm，
  各 36 个子代、共 **72 个子代**，按 `refine_keep_v1`（6 条 OR 判据）保留 **55 个（76.39%）**
  （P12 22/36 = 61.11%，P123 33/36 = 91.67%），记录 GPU 合计 0.57 h。脚本、配置、精修/重折叠结构、
  评估指标与报告见 [`6_refine_eval_p6000/`](6_refine_eval_p6000/)（[`README_p6000.md`](6_refine_eval_p6000/README_p6000.md)、
  [`REFINE_RESULTS_SUMMARY_ALL.md`](6_refine_eval_p6000/reports/REFINE_RESULTS_SUMMARY_ALL.md)）；
  P123 `seed_43_rep0` 仅保留 prep 记录，未参与本轮 GPU 运行。
- 12 个 passer 的生成与 AF3 重折叠结构见 [`highlights/p6000_passers/`](highlights/p6000_passers/)；
  3 个 pilot 通过设计见 [`highlights/pilot_passers/`](highlights/pilot_passers/)。

### 序列审计

- [`sequence_comparison_report.md`](sequence_comparison_report.md)：3 个通过生成结构的链组成（D/E/H）与序列差异。
- [`vhh_native_sequence_comparison_report.md`](vhh_native_sequence_comparison_report.md)：生成 H 链 vs 原生 VHH 的 FR/CDR 对比
  （FR1–FR4 与母本 100% 一致，差异集中在重设计的三个 CDR）。

## 目录结构

```
CD3-VHH/
├── 0_campaign_ledger/                 阶段 0：SQLite 账本、配置、判据、导出与报告（含 artifacts/ 工件库）
├── 1_environment/                     环境入口 env.sh / env_p6000.sh、preflight 日志与 cache/msa_cache/smoke 输出
├── 2_annotated-cif/                   输入构建脚本、带注解 CIF、P12/P123 输入
├── VHH/                               7 个 VHH 框架来源与 10 个 seed 样本结构（29 个 CIF/ZST）
├── generate/                          热点采样辅助脚本
├── 3_small_generate_eval_490/         阶段 3 另一轮 490 设计初筛（0 通过；仅日志与候选）
├── 3_small_generate_eval_p6000/       阶段 3 PRO 6000 初筛：完整生成结构、AF3 重折叠、590 份 resolved config、汇总
├── 4_expend_generate_p6000/           阶段 4 PRO 6000 扩产（3000 设计）：完整生成/重折叠结构、脚本、汇总
├── 5_evaluation_aggregation_p6000/    阶段 5 评估（PRO 6000，3000 设计）：完整评估样本、重折叠结构、聚类链、报告、清单
├── 6_refine_eval_p6000/               阶段 6 PRO 6000 精修与重评估（2 父本 / 72 子代）：精修/重折叠结构、评估指标、脚本、报告
├── reports/                           全流程复盘、作业手册、汇报、序列/框架审计与 5 张统计图
├── canvases/                          阶段 5/6 可视化画布
├── _report_work/                      报告图表生成脚本与中间数据
├── highlights/                        15 个通过设计的结构 + AF3 重折叠 + 置信度 JSON
├── sequence_comparison_report.md      3 个生成结构的链条/序列对比
└── vhh_native_sequence_comparison_report.md  生成 H 链 vs 原生 VHH 序列对比
```

重点阅读入口：

- 全流程复盘：[`reports/CD3-VHH_全流程复盘_v1.md`](reports/CD3-VHH_全流程复盘_v1.md)（配 5 张图 + 参数速查 + 复现命令）
- 作业手册：[`reports/CD3-VHH_作业手册_v1.md`](reports/CD3-VHH_作业手册_v1.md)
- 账本说明：[`0_campaign_ledger/README.md`](0_campaign_ledger/README.md)
- PRO 6000 阶段 5：[`5_evaluation_aggregation_p6000/README_p6000.md`](5_evaluation_aggregation_p6000/README_p6000.md)
- PRO 6000 阶段 6：[`6_refine_eval_p6000/README_p6000.md`](6_refine_eval_p6000/README_p6000.md)、
  [`REFINE_RESULTS_SUMMARY_ALL.md`](6_refine_eval_p6000/reports/REFINE_RESULTS_SUMMARY_ALL.md)
- 通过设计结构说明：[`highlights/README.md`](highlights/README.md)

## 仓库范围与未纳入数据

源目录总计约 **25 GB / 7.6 万个文件**（63,913 个常规文件 + 12,196 个软链接）；本仓库现收录约 **18 GB**
（44,184 个常规文件 + 12,196 个软链接；Git 压缩后 `.git` 约 **1.7 GiB**）。以下 8 个目录已**完整纳入**：
`0_campaign_ledger`、`1_environment`、`2_annotated-cif`、`3_small_generate_eval_p6000`、`4_expend_generate_p6000`、
`5_evaluation_aggregation_p6000`、`6_refine_eval_p6000`、`VHH`，包括：

- 阶段 0 的 SQLite 账本、配置、判据、报告与完整 `artifacts/sha256/` 内容寻址工件库（741 个文件，约 544 MB）；
- 阶段 1 的环境入口、preflight 日志，以及 `cache/`、`msa_cache/`、`smoke/` 输出（约 1.74 GB）；
- 阶段 2 的输入构建脚本与带注解 CIF；
- 阶段 3/4 的生成结构、AF3 `af3_ppi` / `af3_apo` 重折叠结构、置信度 JSON；
- 阶段 5 的 3000 个设计评估样本（含 FoldSeek chain CIF）、`evaluation_metrics`、`hydra` 配置与 `smoke` / `_probes`；
- 阶段 6 的 2 个 arm × 36 子代精修结构、AF3 重折叠、`evaluation_metrics`、`reports`、`scripts`、`config`、`_logs`，
  以及 `refine_inputs/`、`eval_inputs/` 软链接；
- `VHH/` 的 7 个框架来源与 10 个 seed 样本结构；
- 输入/评估软链接农场（`5_evaluation_aggregation_p6000/inputs/`、`6_refine_eval_p6000/**/refine_inputs/` 与 `eval_inputs/`）、
  `reports/modes/mode_chains/pool/`、`_logs/aborted_flat_layout/` 等共 12,196 个软链接。

以下旧阶段内容未纳入本仓库（`.gitignore` 已列出对应路径），合计约 **7 GB**：

| 位置 | 内容 | 体积 |
|---|---|---:|
| `3_small_generate_eval/` | 旧服务器阶段 3 全部内容（脚本/日志/生成结构，按要求不公开） | ~360 MB |
| `3_small_generate_eval_490/{P12,P123}/` | 490 设计初筛生成结构 | 1.26 GB |
| `4_expend_generate/` | 旧服务器阶段 4 全部内容（脚本/日志/生成结构，按要求不公开） | ~1.4 GB |
| `5_evaluation_aggregation/` | 旧服务器阶段 5 全部内容（脚本/报告/生成与评估结构，按要求不公开） | ~1.9 GB |
| `6_refine_eval/` | 旧服务器阶段 6 全部内容（脚本/报告/评估指标/精修输入输出等，按要求不公开） | ~2.1 GB |

说明：

- **旧服务器阶段 3/4/5/6 已移除**：`3_small_generate_eval/`、`4_expend_generate/`、`5_evaluation_aggregation/`
  与 `6_refine_eval/` 已从仓库和 Git 历史中清除；本仓库保留的 `*_p6000` 目录（含 `6_refine_eval_p6000/`）
  是 PRO 6000 上的独立重跑/子集结果，与旧服务器阶段分开。
  `reports/` 等文档中出现的相关路径与命令仅作为旧服务器运行记录保留，脚本与原始数据请到服务器
  `/data1/cyx/CD3-VHH/` 获取。
- **软链接处理**：源目录中指向 `/data1/cyx/CD3-VHH/...` 的绝对软链接已全部改写为相对链接（共 12,195 个；
  另有 1 个原有相对链接；全仓库共 12,196 个软链接）；克隆到 Linux 后可直接解析，
  GitHub 网页上则显示为链接目标文本。目标全部位于本项目内。
- **运行时杂项**：现有快照中的 `__pycache__/`、`*.pyc`、`*.pid`、`*.lock`（共 34 个文件，含 `4_expend_generate_p6000/.expand.lock`
  与阶段 6 各 arm 的 `.run_refine.lock`）已按“完整上传”一并纳入；`.gitignore` 仍保留这些模式，仅用于忽略今后新产生的运行时文件。
  空日志与空文件（如 `*.failed`、`_logs/config/*.log`）按原结构保留。
- **空目录**：源目录中有 5 个空目录（`1_environment/cache/af3_jax/xla_gpu_per_fusion_autotune_cache_dir/tmp`、
  `1_environment/cache/torch_compile`、`3_small_generate_eval_p6000/runs/pretrained/autoencoder/val_stuff`、
  `4_expend_generate_p6000/runs/pretrained/autoencoder/val_stuff`、`5_evaluation_aggregation_p6000/_logs/aborted_flat_layout/evaluation_P123`）；
  Git 不跟踪空目录，因此仓库中不会出现这些空目录（其中没有文件）。
- **精选结构**：[`highlights/`](highlights/) 仍是 3 个 pilot + 12 个 p6000 阶段 5 passer 的精选子集（36 MB），
  便于快速浏览；完整数据在对应阶段目录中。
- **账本与工件库**：`campaign.sqlite` 与 `artifacts/sha256/`（741 个内容寻址工件）均已收录，DB 中的 artifact 记录可在仓库内解析；
  事件流、配置快照、判据、报告与导出仍在。
- **未纳入的旧阶段原始数据**（约 7 GB）仍保留在项目服务器 `/data1/cyx/CD3-VHH`；如需一并公开可继续增量提交。
- **阶段 6 文档说明**：`6_refine_eval_p6000/README_p6000.md` 第 10 节是正式运行前的零 GPU 检测记录，其中“未运行正式生成/评估”等表述为当时状态；
  实际运行结果（P12 `p246` + P123 `p602`，72 子代 / 55 keep）以 `6_refine_eval_p6000/reports/REFINE_RESULTS_SUMMARY_ALL.{md,json}`
  及各 arm `reports/summary.md` 为准。
- 脚本与报告中仍保留旧服务器 `/home/usr001/CD3-VHH` 或本机 `/data1/cyx/CD3-VHH` 的绝对路径；
  `*_p6000` 脚本已改为从脚本位置推导项目根，旧目录保持原样以便追溯。

## 克隆与数据规模

完整克隆包含约 18 GB 工作树（`.git` 约 1.7 GiB），首次克隆需要一定时间与磁盘。若只需要代码、报告与汇总表，
推荐使用部分克隆 + 稀疏检出：

```bash
git clone --filter=blob:none --sparse https://github.com/RowanChen06/rfd4-CD3-VHH.git
cd rfd4-CD3-VHH
git sparse-checkout set reports 0_campaign_ledger highlights \
  5_evaluation_aggregation_p6000/reports 5_evaluation_aggregation_p6000/clusters \
  6_refine_eval_p6000/reports 6_refine_eval_p6000/config 6_refine_eval_p6000/scripts \
  6_refine_eval_p6000/README_p6000.md
```

需要完整结构数据时，在仓库内执行 `git sparse-checkout disable` 或直接完整克隆即可。

## 复现与环境

- **旧管线环境入口**：`1_environment/env.sh`（路径指向 `/home/usr001/...`，仅适用于旧服务器）。
- **PRO 6000 环境入口**：`1_environment/env_p6000.sh`、`5_evaluation_aggregation_p6000/scripts/env_eval.sh`
  与 `6_refine_eval_p6000/scripts/env_refine.sh`
  （本机 `/data1/cyx/CD3-VHH`、`/data1/lxg/RFD4-Proteina`、conda `rfd4_py312`）。
- **PRO 6000 阶段 6 运行**：主入口 `6_refine_eval_p6000/scripts/run_refine.sh`；本轮以 `--parents` 选定 `p246`、`p602`，
  实际运行日志见 `6_refine_eval_p6000/_logs/full_selected_p246_p602_20261227_154749.out`，
  结果见 `6_refine_eval_p6000/reports/REFINE_RESULTS_SUMMARY_ALL.md` 与各 arm `reports/summary.md`。
- 各阶段 README 给出 FROZEN 配置、`--check` / smoke / 生产运行命令与 GPU 分片说明。
- **口径提醒**：p6000 阶段 5 使用单序列（`msa_dir=null`），绝对置信度低于注入 MSA 的 pilot 管线，
  仅用于排序与相对比较；完整口径声明见 [`5_evaluation_aggregation_p6000/README_p6000.md`](5_evaluation_aggregation_p6000/README_p6000.md)。
- 旧服务器阶段 3/4/5/6 目录已按要求不公开；完整的流程、参数与结果记录仍保留在 `reports/`
  （全流程复盘、作业手册）等文档中，原始数据在服务器 `/data1/cyx/CD3-VHH/`。

## 引用与许可

本仓库为研究代码与结果记录，未指定开源许可证；如需使用代码/数据或引用，请联系仓库所有者 **RowanChen06**。
