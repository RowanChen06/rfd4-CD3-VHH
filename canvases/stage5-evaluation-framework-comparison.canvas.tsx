import { Divider, Grid, H1, H2, Stack, Stat, Table, Text } from 'qoder/canvas';

export default function Stage5EvaluationFrameworkComparison() {
  return (
    <Stack gap={20}>
      <Stack gap={6}>
        <H1>阶段 5 事后评估聚合 + 3.1 / 3.2 框架对比 — 完成报告</H1>
        <Text tone="secondary">
          500 个 canonical 设计 · AF3 af3_ppi + af3_apo 单序列重折叠 · FoldSeek TM 0.5/0.7/0.8/0.95 ·
          版本化 passer 判据 cd3vhh-af3dual-v1 · 账本只读（sha256 前后一致）
        </Text>
      </Stack>

      <Grid columns={4} gap={16}>
        <Stat value="500 / 500" label="设计评出（缺失 0）" />
        <Stat value="12" label="antibody 判据通过（2.4%）" />
        <Stat value="1.945" label="GPU-h 实耗（上限 16.0）" />
        <Stat value="1" label="TM 0.5 结构家族" />
        <Stat value="0 / 514" label="af3dual v1 通过" tone="warning" />
        <Stat value="0.238" label="ADI-98218 通过簇 / GPU-h" />
        <Stat value="1 keep / 6 hold" label="框架处置" />
        <Stat value="ok" label="账本 sha256 未变" />
      </Grid>

      <Divider />

      <H2>完成摘要</H2>
      <Stack gap={6}>
        <Text>
          2.1 四个 shard（GPU 0-3，各 125 设计）全部 exit 0，聚合出 500 行设计级主表；
          2.2 TM 0.5 聚类 foldseek_cluster_id 非空率 100%，簇数 1；2.3 聚合与 2.4 审计均通过。
          主表 500 行 × 116 列，宽表 500 × 123 列，missing = 0，关键列非空率 100%，
          antibody / ppi 的 all_metrics_present = 100%。
        </Text>
        <Text>
          3.1 把 AF3 双阈值固化为不可变判据：pAE &lt; 5.0 且 pLDDT &gt; 90.0 且 min_ipae_coi ≤ 2.0；
          灰区 4 ≤ pAE &lt; 7 只作备用池。严格口径下本轮 0 / 514 通过，报告如实给出而非放宽阈值。
          3.2 对 514 条 designed chain 做一次全池聚类后按 framework 聚合：仅 ADI-98218 有可用分母
          （502 attempts，界面口径 13 通过者，1 簇），其余 6 框架只有 n=2 的 pilot 证据。
        </Text>
        <Text>
          淘汰规则按“通过簇数 / 总尝试数 &lt; 最高者 1/3，或无任何簇含 ≥3 个独立设计”执行，
          并附加 n &lt; 10 不淘汰的功效护栏：ADI-98218 keep，其余 6 个 hold_underpowered。
          保留框架的 top cluster 已写入阶段 4 交接物。
        </Text>
      </Stack>

      <Divider />

      <H2>关键步骤与门禁</H2>
      <Table
        headers={['阶段', '结果', '证据']}
        rows={[
          ['0 配置 / 农场', '通过', '500 个文件级软链，_shards 泄漏 0；resolved yaml 解析出 af3_ppi / af3_apo'],
          ['1 冒烟 + 预算外推', '通过', '2 设计 112 s，列基线写入 expected_columns.txt，外推 7.78 GPU-h ≤ 14.0 → 单遍'],
          ['2.1 分片评估', '通过', '4 × 125 行，exit 0，墙钟 1745/1747/1752/1758 s'],
          ['2.2 TM 0.5 聚类', '通过', 'foldseek_cluster_id 非空率 100%，簇数 1（single_family 已明示，非静默失败）'],
          ['2.3 / 2.4 聚合审计', '通过', 'completeness_2_1 / 2_2 pass；manifest 集合相等 = true；per-batch 三态双分母'],
          ['3.1 / 3.2 聚类敏感性', '通过', 'TM 0.7/0.8/0.95 共用同一 foldseek_input_chains/，簇数 1/1/2'],
          ['3.1 / 3.2 框架对比', '通过', '514 chain 全池聚类；comparison.csv/md/json + passers + top_clusters + 注册提案'],
          ['4 报表与 artifact', '通过', 'evaluation_report.md、provenance.json、六件套齐全，GPU 仅 0-3'],
        ]}
      />

      <Divider />

      <H2>框架对比（framework 层）</H2>
      <Table
        headers={['framework', 'attempts', 'af3dual pass', 'interface pass', 'passer clusters', 'GPU-h', 'clusters / GPU-h', 'verdict']}
        rows={[
          ['ADI-98218', '502', '0', '13', '1（最大簇 13）', '4.207', '0.238', 'keep'],
          ['60E11', '2', '0', '0', '0', '0.083', '0', 'hold_underpowered'],
          ['ADI-98226', '2', '0', '0', '0', '0.096', '0', 'hold_underpowered'],
          ['caplacizumab', '2', '0', '0', '0', '0.087', '0', 'hold_underpowered'],
          ['h-NbBCII10', '2', '0', '0', '0', '0.082', '0', 'hold_underpowered'],
          ['ozoralizumab', '2', '0', '0', '0', '0.076', '0', 'hold_underpowered'],
          ['vobarilizumab', '2', '0', '0', '0', '0.086', '0', 'hold_underpowered'],
        ]}
        rowTone={['success', undefined, undefined, undefined, undefined, undefined, undefined]}
      />
      <Text tone="secondary">
        GPU-h 口径：pilot = 账本 runs.gpu_hours；scale = 5 个 run_scale_* 之和 2.1733 + 阶段 5 实耗 1.945。
        其余 6 个框架若机械套用字面规则会被判 eliminate，但 n=2 的证据不足以支撑淘汰，故显式 hold。
      </Text>

      <Divider />

      <H2>验收对照（计划 §七，8 条）</H2>
      <Table
        headers={['#', '验收项', '证据', '结论']}
        rows={[
          ['1', 'oracle 解析为 af3_ppi / af3_apo', 'resolved_evaluate.yaml L157/L180/L207', '通过'],
          ['2', '设计级主表 500 行、唯一、与 manifest 集合相等', 'completeness.gates：rows / unique / manifest_set_equal 均 true', '通过'],
          ['3', '6 个关键列非空率 100%', 'key_metrics_nonnull_rate 全 1.0', '通过'],
          ['4', 'all_metrics_present 比例 100%', 'antibody / ppi 均 1.0', '通过'],
          ['5', 'cluster 非空率 100%；per_task 含 cluster_diversity 与两个 clustered_pass_rate', 'nonnull 1.0；per_task 值 0.002 = 1/500（CLI 口径）', '通过'],
          ['6', 'TM 0.7/0.8 与 0.5 共用 chain 目录，簇数非减', '1 / 1 / 1 / 2；foldseek_input_chains_present = true', '通过（非严格递增）'],
          ['7', '六件套 artifact 齐全，provenance 可复现', '命令 / tags / njobs / foldseek 版本+sha256 / config sha256', '通过'],
          ['8', 'GPU 仅 0-3，GPU-h 与 16.0 对照', 'gpus = [0,1,2,3]；1.945 GPU-h = 12.16%', '通过'],
        ]}
      />

      <Divider />

      <H2>诚实边界与两处命名偏差</H2>
      <Table
        headers={['事项', '事实', '处理']}
        rows={[
          ['af3dual v1 零通过', '13 个界面通过者的整体 pAE 仍为 5.45-6.61 Å（灰区），整体 pAE 被 CD3 跨链 PAE 主导', '不放宽阈值；并列报告界面口径 cd3vhh-antibody-v1'],
          ['500 行表名', '本环境把逐设计表写入 per_example_metrics.csv；aggregated_metrics.csv 是 task=all 的单行聚合', '在设计级表上验证 500 行语义，未伪造 aggregated 表'],
          ['簇数“单调递增”', 'TM 0.5/0.7/0.8 均为 1 簇；全对全最小 alntmscore 0.926 > 0.8', '按非减报告，0.95 才分裂为 2 簇'],
          ['clustered_pass_rate 双口径', 'CLI = 通过簇数 / 设计数（0.002）；家族级小数 = 通过簇数 / 总簇数（1.0）', '两个字段分开命名，均不得读作家族级 100%'],
          ['pilot 样本量', '其余 6 框架每格 n=1、合计 n=2', 'hold_underpowered，要求补到 ≥10 再淘汰'],
        ]}
      />

      <Divider />

      <H2>交付文件</H2>
      <Table
        headers={['路径（5_evaluation_aggregation 下）', '角色']}
        rows={[
          ['config/eval_plan.json · config/criteria_af3dual_v1.json', '冻结事实源；3.1 不可变判据（immutable: true）'],
          ['scripts/build_inputs.py · run_evaluate.sh · post_eval.py · framework_compare.py', '建农场、编排、审计/报表、框架对比'],
          ['reports/per_design_wide.csv · completeness.json', '500 × 123 宽表；行数 / 唯一性 / 非空率 / manifest 集合门禁'],
          ['reports/pass_rate_summary.json · per_batch_summary.csv', '三态双分母、各 TM 簇数、CLI 与家族级两个簇指标'],
          ['reports/foldseek_clusters_tm{50,70,80,95}.tsv', 'design 粒度聚类表（含 is_representative）'],
          ['reports/evaluation_report.md · provenance.json', '人读报告；命令、tags、njobs、foldseek 版本+sha256'],
          ['reports/framework_comparison.{csv,md,json}', '3.2 主表（arm / framework 两层）+ checks'],
          ['reports/framework_passers.tsv · framework_top_clusters.tsv', '13 个通过者明细；阶段 4 交接的 top cluster'],
          ['reports/framework_registration_proposal.json', '待协调者入库：514 evaluations / 1542 results（本仓不写库）'],
          ['reports/unique_v2_proposal.json', 'L2 结构聚类提案（PROPOSED_NOT_FROZEN，不写 unique_v1）'],
        ]}
      />

      <Divider />

      <Text tone="secondary" size="small">
        账本只读可证：campaign.sqlite sha256 前后一致（f821adcc…），mtime 保持 2026-11-30 00:54；
        framework_comparison.json → checks 五项全 true。复现：bash scripts/run_evaluate.sh
        {' '}report / frameworks。
      </Text>
    </Stack>
  );
}
