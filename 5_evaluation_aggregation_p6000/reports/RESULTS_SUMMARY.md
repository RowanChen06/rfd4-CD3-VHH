# p6000 阶段 5 结果汇总

> 由 `scripts/collect_results.py` 从 artifact 自动生成；只读统计，不重算指标。

## 各候选 arm

| mode | framework | arm | 状态 | scored/expected | missing | 列数 | antibody pass | ppi pass | TM0.5/0.95 簇数 | 稳定家族 | 记录 GPU-h |
|---|---|---|---|---|---|---|---|---|---|---|---|
| P12 | ADI-98218_seed_10086 | `seed_44_rep0` | done | 1000/1000 | 0 | 117 | 8 (0.80%) | 3 (0.30%) | 1/2 | 1 | 0.497 |
| P123 | h-NbBCII10 | `seed_43_rep0` | done | 1000/1000 | 0 | 117 | 1 (0.10%) | 0 (0.00%) | 1/10 | 0 | 2.924 |
| P123 | h-NbBCII10 | `seed_45_rep4` | done | 1000/1000 | 0 | 117 | 1 (0.10%) | 1 (0.10%) | 1/8 | 0 | 2.976 |

### 关键列非空率 / 门禁

- `P12/seed_44_rep0`：门禁 PASS；key nonnull={'oracle_ppi.overall_plddt': 1.0, 'oracle_ppi.ptm_coi': 1.0, 'oracle_ppi.min_ipae_coi': 1.0, 'refolded_backbone_rmsd.rmsd': 1.0, 'refolded_target_aligned_binder_rmsd.rmsd': 1.0, 'refolded_target_backbone_aligned_binder_rmsd.rmsd': 1.0, 'refolded_apo_holo_rmsd.apo.rmsd': 1.0}；all_metrics_present={'antibody': 1.0, 'ppi': 1.0}；foldseek_cluster_id_nonnull=1.0
- `P123/seed_43_rep0`：门禁 PASS；key nonnull={'oracle_ppi.overall_plddt': 1.0, 'oracle_ppi.ptm_coi': 1.0, 'oracle_ppi.min_ipae_coi': 1.0, 'refolded_backbone_rmsd.rmsd': 1.0, 'refolded_target_aligned_binder_rmsd.rmsd': 1.0, 'refolded_target_backbone_aligned_binder_rmsd.rmsd': 1.0, 'refolded_apo_holo_rmsd.apo.rmsd': 1.0}；all_metrics_present={'antibody': 1.0, 'ppi': 1.0}；foldseek_cluster_id_nonnull=1.0
- `P123/seed_45_rep4`：门禁 PASS；key nonnull={'oracle_ppi.overall_plddt': 1.0, 'oracle_ppi.ptm_coi': 1.0, 'oracle_ppi.min_ipae_coi': 1.0, 'refolded_backbone_rmsd.rmsd': 1.0, 'refolded_target_aligned_binder_rmsd.rmsd': 1.0, 'refolded_target_backbone_aligned_binder_rmsd.rmsd': 1.0, 'refolded_apo_holo_rmsd.apo.rmsd': 1.0}；all_metrics_present={'antibody': 1.0, 'ppi': 1.0}；foldseek_cluster_id_nonnull=1.0

### 稳定家族（top_families.tsv 摘要）

- `P12/seed_44_rep0`：
  - rank 1 (TM=tm0.5) cluster 0：members=1000, passers=8, rep=`design_P12_ADI-98218_seed_10086_seed_44_rep0_s54_rep035`, passer min_ipae=1.681±0.174, rmsd=1.814±0.145
- `P123/seed_43_rep0`：无稳定家族（top_families 为空）
- `P123/seed_45_rep4`：无稳定家族（top_families 为空）

## 跨模式/候选对比（reports/modes）

- 文件：`/data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000/reports/modes/mode_comparison.csv`；`/data1/cyx/CD3-VHH/5_evaluation_aggregation_p6000/reports/modes/mode_comparison.md`
- 设计总数：3000；缺失：{'P12': 0, 'P123': 0}
- mode 判定：{'P12': 'hold_no_stable_family', 'P123': 'hold_no_stable_family'}
- arm 判定：{'seed_44_rep0': 'informational', 'seed_43_rep0': 'informational', 'seed_45_rep4': 'informational'}

| scope | mode | framework | arm | n_attempts | n_missing | gpu_hours_eval | af3dual pass | antibody pass | ppi pass | interface pass | clusters(TM.5) | stable(antibody) | verdict |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| mode | P12 | ADI-98218_seed_10086 | ALL | 1000 | 0 | 0.4969 | 0 | 8 | 3 | 1 | 1 | 1 | hold_no_stable_family |
| mode | P123 | h-NbBCII10 | ALL | 2000 | 0 | 5.9 | 0 | 2 | 1 | 1 | 1 | 0 | hold_no_stable_family |
| framework | P12 | ADI-98218_seed_10086 | ALL | 1000 | 0 | 0.4969 | 0 | 8 | 3 | 1 | 1 | 1 | hold_no_stable_family |
| framework | P123 | h-NbBCII10 | ALL | 2000 | 0 | 5.9 | 0 | 2 | 1 | 1 | 1 | 0 | hold_no_stable_family |
| arm | P12 | ADI-98218_seed_10086 | seed_44_rep0 | 1000 | 0 | 0.4969 | 0 | 8 | 3 | 1 | 1 | 1 | informational |
| arm | P123 | h-NbBCII10 | seed_43_rep0 | 1000 | 0 | 2.9236 | 0 | 1 | 0 | 0 | 1 | 0 | informational |
| arm | P123 | h-NbBCII10 | seed_45_rep4 | 1000 | 0 | 2.9764 | 0 | 1 | 1 | 1 | 1 | 0 | informational |
| batch | P12 | ADI-98218_seed_10086 | seed_44_rep0 | 200 | 0 | 0.0994 | 0 | 3 | 1 | 0 | 1 | 1 | informational |
| batch | P12 | ADI-98218_seed_10086 | seed_44_rep0 | 200 | 0 | 0.0994 | 0 | 3 | 1 | 1 | 1 | 1 | informational |
| batch | P12 | ADI-98218_seed_10086 | seed_44_rep0 | 200 | 0 | 0.0994 | 0 | 1 | 1 | 0 | 1 | 0 | informational |
| batch | P12 | ADI-98218_seed_10086 | seed_44_rep0 | 200 | 0 | 0.0994 | 0 | 1 | 0 | 0 | 1 | 0 | informational |
| batch | P12 | ADI-98218_seed_10086 | seed_44_rep0 | 200 | 0 | 0.0994 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_43_rep0 | 200 | 0 | 0.5847 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_43_rep0 | 200 | 0 | 0.5847 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_43_rep0 | 200 | 0 | 0.5847 | 0 | 1 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_43_rep0 | 200 | 0 | 0.5847 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_43_rep0 | 200 | 0 | 0.5847 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_45_rep4 | 200 | 0 | 0.5953 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_45_rep4 | 200 | 0 | 0.5953 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_45_rep4 | 200 | 0 | 0.5953 | 0 | 0 | 0 | 0 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_45_rep4 | 200 | 0 | 0.5953 | 0 | 1 | 1 | 1 | 1 | 0 | informational |
| batch | P123 | h-NbBCII10 | seed_45_rep4 | 200 | 0 | 0.5953 | 0 | 0 | 0 | 0 | 1 | 0 | informational |

