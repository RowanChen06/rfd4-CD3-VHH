import { Divider, Grid, H1, H2, Stack, Stat, Table, Text } from 'qoder/canvas';

export default function Cd3VhhCampaignLedgerReport() {
  return (
    <Stack gap={20}>
      <Stack gap={6}>
        <H1>CD3-VHH Campaign Ledger — 目标完成报告</H1>
        <Text tone="secondary">
          0_campaign_ledger · SQLite 官方 schema v1 + 3 张附加表 · Initialization 与 Discover 完成，
          Compare &amp; Scale 与 Refine 已就绪但未启动
        </Text>
      </Stack>

      <Grid columns={4} gap={16}>
        <Stat value="14" label="输入 / 配置 / run / 设计" />
        <Stat value="28" label="AF3 评估（apo + on-target）" />
        <Stat value="1477" label="指标观测（114 条 missing）" />
        <Stat value="1/14" label="主闸门通过" tone="warning" />
        <Stat value="188" label="归档工件（43.66 MB）" />
        <Stat value="154" label="不可变事件（14 个 run）" />
        <Stat value="0.598" label="pilot GPU-hours" />
        <Stat value="ok" label="reconcile / integrity" />
      </Grid>

      <Divider />

      <H2>四个阶段的状态</H2>
      <Table
        headers={['阶段', '状态', '已完成内容', '边界']}
        rows={[
          [
            '1 初始化',
            'COMPLETE',
            '14 份 annotated CIF、14 份 resolved config + CLI overrides、13 份项目文档、campaign 元数据',
            '因 pilot 先于账本执行，按“身份链完整重建”补登记；后续 wave 必须 plan-run 前置',
          ],
          [
            '2 Discover',
            'COMPLETE',
            '14 个设计、28 次 AF3 评估、28 个预测结构与置信度、1477 条指标、双判据判决',
            '口径：pilot 全量产物；reconcile 通过',
          ],
          [
            '3 Compare & Scale',
            'PREPARED_NOT_LAUNCHED',
            'arm-stats 四维度查询、Wilson 95% CI、decision_grade、docs/02 协议',
            '未提交任何大规模生成；预算与停止条件未设定',
          ],
          [
            '4 Refine',
            'PREPARED_NOT_LAUNCHED',
            'refine-parents 仅取 generated.cif、refold 衍生结构作正证据、docs/03 协议',
            '未运行 partial diffusion；唯一性/聚类未冻结',
          ],
        ]}
      />

      <Divider />

      <H2>每个设计的可追溯链</H2>
      <Text tone="secondary">
        design → run → input（annotated CIF）→ config（resolved YAML + overrides）→ 2 次 AF3 oracle
        → 2 个预测结构 + 置信度 JSON → 1477 条指标 → 2 套判据的通过/拒绝证据
      </Text>
      <Table
        headers={['环节', '账本表', 'pilot 实测']}
        rows={[
          ['输入', 'inputs → artifacts.annotated_cif', '14 份，归档 SHA-256 与 sidecar 记录一致'],
          ['配置', 'config_snapshots（resolved + overrides_json）', '14 份，含完整 CLI 覆盖与 config_hash'],
          ['运行', 'runs（started_at / finished_at / gpu_hours）', '14 个全部 completed，0.598 GPU-h'],
          ['设计', 'designs（generated.cif, parent_design_id）', '14 个，谱系字段均为原始生成结构'],
          ['评估', 'oracle_evaluations + oracle_predictions', '28 + 28，模型与重折叠方式逐条记录'],
          ['指标', 'metric_observations（computed / missing）', '1477 条，其中 504 条绑定预测'],
          ['判决', 'passer_evaluations + criterion_results', '28 + 70，存 actual_value 与 status'],
        ]}
      />

      <Divider />

      <H2>验证证据</H2>
      <Table
        headers={['检查项', '结果', '证据']}
        rows={[
          ['SQLite 完整性', '通过', 'PRAGMA integrity_check = ok；foreign_key_check 为空'],
          ['账本对账', '通过', 'reconcile ok=true：188 个工件存在、SHA-256 一致、关系无断裂'],
          ['可恢复性', '通过', '整条 Discover 链（init → emit → ingest → report）重跑后各表计数与 154 条事件完全不变'],
          ['输入一致性', '通过', '14/14 份归档 CIF 的 SHA-256 等于输入 sidecar 记录值'],
          ['判据一致性', '通过', '阈值与官方 all_pass_criteria.yaml 的 antibody / ppi 完全一致（2.0/2.0；80/1.5/2.5）'],
          ['指标归属', '通过', '504 条 oracle/refolded/ppi/antibody 指标全部绑定预测；973 条为设计级指标'],
          ['时间戳', '通过', 'run 起止时间、指标 observed_at 均非空（attempt01 的 NULL 缺陷未复发）'],
          ['宽表导出', '通过', '官方 export 语义；上游重复列 227 → 124，103 个重复列逐行校验一致后去重'],
          ['文档一致性', '通过', 'pilot_report.md、README、docs/02、docs/03 的数字与 ledger_summary 一致'],
        ]}
      />

      <Divider />

      <H2>Pilot 科学结论</H2>
      <Table
        headers={['发现', '数据', '含义']}
        rows={[
          [
            '仅 1 个设计通过双闸门',
            'design_P12_ADI-98218_rep01：min_ipae 1.35、RMSD 1.4551、ptm 88',
            '主/副闸门各 1/14；不代表通过率估计',
          ],
          [
            'P12 热点抽样坍缩',
            '7 个 P12 arm 均抽到 E:105:PRO:CD，5 项热点指标完全一致',
            'seed=42 与相同靶点几何导致；P3 维度暂不可比，scale 需改 seed 或显式枚举',
          ],
          [
            '失败集中在界面姿态',
            '被拒 min_ipae 13.22–25.55 A；14/14 设计 ptm ≥ 80',
            '复合物折叠可信，衰减来自对接姿态而非单体质量',
          ],
          [
            '唯一通过数不可计算',
            '聚类/唯一性未冻结',
            '所有报告禁止声称 unique passers；Refine 候选 eligible=false',
          ],
        ]}
      />

      <Divider />

      <H2>交付文件</H2>
      <Table
        headers={['路径（0_campaign_ledger 下）', '角色']}
        rows={[
          ['campaign.sqlite', '账本本体（1.1 MB）'],
          ['artifacts/sha256/', '内容寻址工件库（188 件，43.66 MB）'],
          ['runs/<run_id>/events.jsonl', '14 条不可变事件流（导入后禁改）'],
          ['config/campaign.json · criteria_*_v1.json · registry.json', 'campaign 定义、冻结判据、稳定 ID 映射'],
          ['scripts/campaign_common.py · campaign_init.py · campaign_emit_events.py', '共享层、阶段 1、阶段 2 事件生成'],
          ['scripts/campaign_queries.py · campaign_query.py · campaign_report.py', '查询层、追溯 CLI、reconcile + 导出 + 报告'],
          ['scripts/run_discover_stage.sh', '一键编排（init → emit → ingest → report，幂等）'],
          ['exports/designs_wide.csv', '16 身份列 + 108 指标列（每设计一行）'],
          ['reports/pilot_report.md · arm_stats.csv · passers_*.csv · lineage_*.json', 'pilot 报告、聚合统计、逐判据证据、完整谱系'],
          ['README.md · docs/02_compare_and_scale_protocol.md · docs/03_refine_protocol.md', '定位/不变量/操作手册，阶段 3 与 4 协议'],
          ['_attempts/attempt01_timestamp_bug/', '作废尝试留档（根因与处置），不是事实来源'],
        ]}
      />

      <Divider />

      <H2>未决事项与下一步（需显式授权）</H2>
      <Stack gap={4}>
        <Text>1. 冻结唯一性/聚类定义（unique_v1）——Refine 选父本的前置条件。</Text>
        <Text>2. 设定大规模生成的算力预算与停止条件——Compare &amp; Scale 的前置条件。</Text>
        <Text>3. 按 docs/02 查询框架 / CDR 长度 / 热点组合的通过率与尝试数，记录决策后再 plan-run。</Text>
        <Text>4. P3 维度比较前，先改 seed 或显式枚举 P3，避免抽样坍缩。</Text>
        <Text>5. Refine 只允许以 generated.cif 为父本，AF3 重折叠结构永不作为父本。</Text>
      </Stack>

      <Divider />

      <Text tone="secondary" size="small">
        账本是唯一事实来源；exports/ 与 reports/ 均可由账本重生成。复现命令：bash scripts/run_discover_stage.sh（需先
        source /home/usr001/CD3-VHH/1_environment/env.sh，Python ≥ 3.11）。
      </Text>
    </Stack>
  );
}
