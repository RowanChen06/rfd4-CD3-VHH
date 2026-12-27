# CD3-VHH：CD3ε 纳米抗体从头设计（RFD4-Proteina + AlphaFold3 双 oracle）

本仓库是 **CD3-VHH** 项目的代码、配置、文档与结果汇总快照：以 **CD3δ/ε 异二聚体** 为靶点，在固定表位上用
**RFD4-Proteina** 从头设计 **VHH 单域抗体**（只重设计 CDR1–3，框架与靶点保持不动），再用 **AlphaFold3 双 oracle**
（on-target 重折叠 + apo 重折叠）筛选，最后对通过者做 **partial diffusion** 局部精修与重打分。

> 源目录 `/data1/cyx/CD3-VHH` 共约 **24 GB / 6.3 万个文件**。受 GitHub 仓库体积限制，本仓库收录 **2,094 个文件（约 216 MB）**：
> 全部代码、配置、文档与报告、输入结构、各阶段汇总与评估指标表，以及 15 个通过设计的结构文件。
> 未纳入的大型原始产出见文末「仓库范围与未纳入数据」。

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
- 12 个 passer 的生成与 AF3 重折叠结构见 [`highlights/p6000_passers/`](highlights/p6000_passers/)；
  3 个 pilot 通过设计见 [`highlights/pilot_passers/`](highlights/pilot_passers/)。

### 序列审计

- [`sequence_comparison_report.md`](sequence_comparison_report.md)：3 个通过生成结构的链组成（D/E/H）与序列差异。
- [`vhh_native_sequence_comparison_report.md`](vhh_native_sequence_comparison_report.md)：生成 H 链 vs 原生 VHH 的 FR/CDR 对比
  （FR1–FR4 与母本 100% 一致，差异集中在重设计的三个 CDR）。

## 目录结构

```
CD3-VHH/
├── 0_campaign_ledger/                 阶段 0：SQLite 账本、配置、判据、导出与报告（不含 artifacts/）
├── 1_environment/                     环境入口 env.sh / env_p6000.sh 与 preflight 日志
├── 2_annotated-cif/                   输入构建脚本、带注解 CIF、P12/P123 输入
├── VHH/                               7 个 VHH 框架来源与 10 个 seed 样本结构（29 个 CIF/ZST）
├── generate/                          热点采样辅助脚本
├── 3_small_generate_eval/             阶段 3 pilot（旧服务器）：脚本、日志、汇总（不含生成结构）
├── 3_small_generate_eval_490/         阶段 3 另一轮 490 设计初筛（0 通过；仅日志与候选）
├── 3_small_generate_eval_p6000/       阶段 3 PRO 6000 初筛：590 份 resolved config、汇总（不含生成结构）
├── 4_expend_generate/                 阶段 4 扩产（旧服务器）：脚本与验证报告
├── 4_expend_generate_p6000/           阶段 4 PRO 6000 扩产（3000 设计）：脚本、汇总、归档摘要
├── 5_evaluation_aggregation/          阶段 5 评估（旧服务器，500 设计）：脚本、报告、聚类
├── 5_evaluation_aggregation_p6000/    阶段 5 评估（PRO 6000，3000 设计）：脚本、报告、聚类、清单
├── 6_refine_eval/                     阶段 6 partial diffusion 精修：脚本、报告、评估指标（不含结构输出）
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
- 旧服务器阶段 5：[`5_evaluation_aggregation/README.md`](5_evaluation_aggregation/README.md)
- PRO 6000 阶段 5：[`5_evaluation_aggregation_p6000/README_p6000.md`](5_evaluation_aggregation_p6000/README_p6000.md)
- 阶段 6 汇总：[`6_refine_eval/reports/summary.md`](6_refine_eval/reports/summary.md)
- 通过设计结构说明：[`highlights/README.md`](highlights/README.md)

## 仓库范围与未纳入数据

源目录总计约 **24 GB**，本仓库只纳入约 **216 MB**。以下大型内容未纳入（`.gitignore` 已列出对应路径）：

| 位置 | 内容 | 体积 |
|---|---|---:|
| `0_campaign_ledger/artifacts/` | 内容寻址工件库（输入/配置/结构副本） | 546 MB |
| `1_environment/{cache,msa_cache,smoke}/` | MSA/编译缓存与 smoke 输出 | ~1.7 GB |
| `3_small_generate_eval/{P12,P123,_h200_results_20261202_archive}/` | 生成结构 | 350 MB |
| `3_small_generate_eval_490/{P12,P123}/` | 生成结构 | 1.2 GB |
| `3_small_generate_eval_p6000/{P12,P123}/` | 生成结构 | 3.0 GB |
| `4_expend_generate/{scale,_archive,_probes}/` | 生成结构与探针 | 1.3 GB |
| `4_expend_generate_p6000/{P12,P123}/` | 生成结构 | 7.2 GB |
| `5_evaluation_aggregation/{inputs,evaluation,smoke,inputs_smoke}/` | AF3 输入与重折叠结构 | 1.8 GB |
| `5_evaluation_aggregation_p6000/{evaluation,smoke,_probes}/` | 重折叠结构 | 4.5 GB |
| `6_refine_eval/{refine_inputs,refine_output,eval_inputs,eval_output/evaluation_samples,smoke}/` | 精修输入/输出与重折叠结构 | 2.1 GB |
| 其余 | 约 1.2 万个绝对路径软链接、空日志、缓存、备份文件 | — |

说明：

- **通过设计结构已部分收录**：[`highlights/`](highlights/) 含 3 个 pilot 通过设计 + 12 个 p6000 阶段 5 passer 的
  `generated.cif`、`af3_ppi_refolded.cif`、`apo_af3_apo_refolded.cif` 与置信度 JSON（共 36 MB）。
- **账本 `campaign.sqlite` 已收录**，但 `artifacts/sha256/` 未纳入，因此 DB 中的 artifact 记录无法在本仓库内直接解析；
  事件流、配置快照、判据、报告与导出仍在。
- **全量数据**保留在项目服务器 `/data1/cyx/CD3-VHH`；如需公开完整数据（约 24 GB），建议通过 Zenodo 或机构存储发布，
  并在本仓库补充 DOI 与数据清单。
- 脚本与报告中仍保留旧服务器 `/home/usr001/CD3-VHH` 或本机 `/data1/cyx/CD3-VHH` 的绝对路径；
  `*_p6000` 脚本已改为从脚本位置推导项目根，旧目录保持原样以便追溯。

## 复现与环境

- **旧管线环境入口**：`1_environment/env.sh`（路径指向 `/home/usr001/...`，仅适用于旧服务器）。
- **PRO 6000 环境入口**：`1_environment/env_p6000.sh` 与 `5_evaluation_aggregation_p6000/scripts/env_eval.sh`
  （本机 `/data1/cyx/CD3-VHH`、`/data1/lxg/RFD4-Proteina`、conda `rfd4_py312`）。
- 各阶段 README 给出 FROZEN 配置、`--check` / smoke / 生产运行命令与 GPU 分片说明。
- **口径提醒**：p6000 阶段 5 使用单序列（`msa_dir=null`），绝对置信度低于注入 MSA 的 pilot 管线，
  仅用于排序与相对比较；完整口径声明见 [`5_evaluation_aggregation_p6000/README_p6000.md`](5_evaluation_aggregation_p6000/README_p6000.md)。
- 阶段 6 精修与阶段 0–5 旧管线属于同一套旧服务器闭环；`6_refine_eval/` 的汇总与指标表已收录，
  但其 432 个子代结构文件未纳入本仓库。

## 引用与许可

本仓库为研究代码与结果记录，未指定开源许可证；如需使用代码/数据或引用，请联系仓库所有者 **RowanChen06**。
