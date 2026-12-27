import { Divider, Grid, H1, H2, Stack, Stat, Table, Text } from 'qoder/canvas';

type Row = string[];

const pipeline: Row[] = [
  ['0 配置', 'config/refine_plan.json（FROZEN）+ scripts/refine_paths.py', '唯一事实源 / 路径与 Hydra 数组单一来源', 'DONE'],
  ['1 父本', 'scripts/select_parents.py → parents.tsv + parent_selection.json', '12 个 passer，fallback_all_passers 已落盘', 'G0'],
  ['2 G0 校验', 'scripts/check_parents.py → parents_qc.json', '12 父本 × 6 项 CIF 注解/几何断言全过', 'G0'],
  ['3 输入', 'scripts/build_refine_inputs.py', '36 条软链 refine_inputs/<ftag>/<design_id>__<ftag>.cif', 'DONE'],
  ['4 驱动', 'scripts/run_refine.sh', 'check/smoke/generate/collect/eval/aggregate/compare/report/status', 'DONE'],
  ['5 零 GPU 检查', 'run_refine.sh check', '36 任务 × 21 项 resolved 断言全绿', 'PASS'],
  ['6 冒烟', 'run_refine.sh smoke（1 父本 × 4 复制品）', '六项结构/评估/对比门禁全过，外推入预算', 'G1'],
  ['7 全量生成', 'run_refine.sh generate（36 任务 / 4 卡 / 20 s 错峰）', '432/432 子代，36/36 exit=0，wall 11.5 min', 'G2'],
  ['8 收集', 'scripts/collect_offspring.py', '432 条扁平农场 + _manifest.tsv，零子目录', 'G3'],
  ['9 评估+聚合', 'run_refine.sh eval + aggregate（4 分片，70 s 错峰）', '4×108=432 行，112 列，post_eval --audit PASS', 'G4'],
  ['10 对比', 'scripts/compare_offspring.py', '432 行逐条比较，288 keep / 144 drop', 'G5'],
  ['11 报告', 'scripts/write_summary.py → reports/summary.md', '双分母保留率、三档敏感性、逐父本、Top-5、provenance', 'DONE'],
  ['12 文档', 'README.md', '口径/父本规则/参数/判据/结果摘要/目录语义/恢复策略/禁止项', 'DONE'],
];

const files: Row[] = [
  ['config/refine_plan.json', '唯一事实源（父本规则、三档、生成/评估 Hydra 参数、6 条判据、预算、禁止项）', '179 行'],
  ['scripts/refine_paths.py', 'plan 载入校验、路径单一来源、TSV/CSV 嗅探读写、任务展开、seed 规则、--check/--shell/--tasks', '约 470 行'],
  ['scripts/select_parents.py', '硬过滤 pass==1 → 优先 representative → fallback 全 passer，排序取 K=12，sha256 校验', '290 行'],
  ['scripts/check_parents.py', 'G0 父本校验（默认）+ G1 冒烟六项结构门禁（--smoke-gates）', '375 行'],
  ['scripts/build_refine_inputs.py', '36 条软链，幂等 --check', '107 行'],
  ['scripts/collect_offspring.py', '扫生成产物 → 扁平农场 + _manifest.tsv，10 余项硬断言', '约 203 行'],
  ['scripts/compare_offspring.py', 'manifest 唯一映射 join 评估 CSV 与父本，6 条 OR 判据 + delta + keeper 排序', '约 323 行'],
  ['scripts/write_summary.py', '只读三张表生成 summary.md（8 节）', '256 行'],
  ['scripts/run_refine.sh', '薄驱动：env/gpu_guard/disk_guard/flock + 全部子命令', '约 660 行'],
  ['README.md', '方案、父本 fallback、参数、判据、结果摘要、目录语义、恢复策略、禁止项', '174 行'],
];

const gates: Row[] = [
  ['G0 父本', '12 个父本、fallback 已记录、sha 全对、CIF 解析与注解校验全过', 'PASS', 'H=118 残基；<M>=30 残基/3 段；D/E 坐标条件覆盖率 1.00、H=0.00；annotation_expsegmin/max 全 -1'],
  ['G1 冒烟', '1 父本 × 4 复制品的六项门禁', 'PASS', '产物 4 个、0 违规；链集 {D,E,H}；靶标 CA RMSD < 0.5 Å；子代 H-CA RMSD 在 (0.05,10) 且两两独立；评估 4 行 + AUDIT PASS；compare 4 行 0 NaN'],
  ['G2 全量生成', '432 个；每父本 36、每 ftag 144；0 .zst/_input/_job；36 个 exit=0', 'PASS', 'cif 432/432，非零退出 0，wall 11.5 min，生成 0.656 GPU-h'],
  ['G3 农场', '432 条、零子目录、stem 唯一、parents_sha256 一致', 'PASS', '432 条软链 + _manifest.tsv；每档 144；parents.tsv sha256 校验一致'],
  ['G4 评估', '分片合计 432；聚合 432 行且 example_id 唯一；112 列齐；H_1 全过', 'PASS', '4×108=432；审计 20 项全 OK；非空率 100%；antibody.pass 280/432、ppi.pass 221/432；1.691 GPU-h'],
  ['G5 报告', '432 行全关联、分组计数齐、keep 自洽', 'PASS', '288 keep/144 drop；每父本 36、每档 144；keep==any(6) 独立重算 432 行 0 不一致'],
];

const tiers: Row[] = [
  ['f015', '0.15', '9 / 60', '144', '103', '71.53%', '+0.0450', '+0.1856', '65.97%'],
  ['f025', '0.25', '15 / 60', '144', '94', '65.28%', '+0.0725', '+0.1716', '68.75%'],
  ['f035', '0.35', '21 / 60', '144', '91', '63.19%', '+0.0700', '+0.2142', '59.72%'],
];

const criteria: Row[] = [
  ['ipae', '子代 < 父本（oracle_ppi.min_ipae_coi）', '159', '36.81%'],
  ['rmsd', '子代 < 父本（refolded_target_aligned_binder_rmsd.rmsd）', '148', '34.26%'],
  ['hbond', '子代 > 父本（interchain hbond_atom_pair_count_coi）', '145', '33.56%'],
  ['saltbridge', '子代 > 父本（interchain saltbridge_residue_pair_count_coi）', '25', '5.79%'],
  ['pistack', '子代 > 父本（interchain pistack_residue_pair_count_coi）', '0', '0.00%'],
  ['pass_flip', '子代=1 且父本=0（本次结构性恒假）', '0', '0.00%'],
];

const checks: Row[] = [
  ['1 语法', 'python3 -m py_compile scripts/*.py + bash -n scripts/run_refine.sh', 'PASS'],
  ['2 零 GPU check', 'run_refine.sh check：36 任务 × 21 项 resolved 断言（收尾复核 11:19 仍全绿）', 'PASS'],
  ['3 冒烟', 'run_refine.sh smoke：六项门禁 + smoke_timing.json（稳态 2.60 / 保守 5.67 GPU-h）', 'PASS'],
  ['4 幂等', 'select_parents / build_refine_inputs / collect --check 连跑两轮：stdout 字节一致，manifest 与 parents.tsv sha256 未变', 'PASS'],
  ['5 判据交叉验证', '不复用 compare 中间量，直接从评估原始 CSV + parents.tsv + manifest 重算 keep/n_reasons：432 行 0 不一致', 'PASS'],
  ['6 数字自洽', 'offspring_vs_parent.csv 432 行 = keepers 288 = compare_summary.keep_count；每档 144', 'PASS'],
  ['7 只读性', '0_campaign_ledger / 5_evaluation_aggregation / 4_expend_generate / RFD4 源码：state_sha256 前后完全一致，无 mtime 晚于 10:26 的文件', 'PASS'],
];

const fixes: Row[] = [
  ['AF3 预热被摊到每个设计', '冒烟外推把首个 fold 的 66 s 编译预热平均到 4 个设计上，得出 5.97 GPU-h（贴近 6.0 上限）', '改为解析日志 fold_batch 时间戳：稳态中位间隔 8.56 s，双套口径（稳态 2.60 / 保守 5.67），STOP 用稳态、WARN 取更悲观者'],
  ['condition_coordinate_1_atom 语义', '计划假设其为 0/1 布尔，实际是 (n_atoms,3) 坐标数组、无条件处为 NaN', 'G0 改判为「D/E 坐标条件覆盖率 ≥99% 且 H=0」，在 parents_qc.json 记录该口径'],
  ['num_workers=0 断言误判', '`int(x or -1)` 中 0 被视为 falsy → -1，resolved 断言假失败', '新增 as_int() 只对 None/"" 取默认值'],
  ['生成侧旁产物干扰门禁', 'rfd4-generate 会生成 foldseek_input_chains/<hash>/<eid>_chain.cif，导致「每目录恰一个」断言失败', '门禁只统计可解析为 eid 的子目录，禁止项精确限定 .zst/_input.cif/_job*，_chain.cif 仅记录'],
  ['collect 目录层级错位', '软链溯源用 parents[1]/[2]，把 ftag 当成 design_id', '改为 [3]=design_id、[2]=ftag，7 项失败归零'],
  ['smoke 分组断言用 prod 基数', '冒烟只有 1 档却按 3 档校验每父本行数', '按 scope 分支设置 n_ftag/n_parent/reps/expect_tags'],
];

export default function Stage6RefineCompletion() {
  return (
    <Stack gap={20}>
      <Stack gap={6}>
        <H1>阶段 6 · Partial Diffusion 局部微调与 AF3 重打分</H1>
        <Text tone="secondary">
          12 父本 × 3 档回退 × 12 复制品 = 432 子代；AF3 双 oracle 重打分；6 条 OR 判据父子对比。
          全部闸门 G0–G5 通过，实际消耗 2.347 GPU-h（上限 6.0，告警线 3.0）。
        </Text>
      </Stack>

      <Grid columns={5} gap={16}>
        <Stat value="432 / 432" label="子代生成" />
        <Stat value="288" label="保留子代（66.67%）" tone="success" />
        <Stat value="2.347" label="GPU 小时（生成+评估）" />
        <Stat value="6 / 6" label="闸门 G0–G5 通过" tone="success" />
        <Stat value="7 / 7" label="测试计划项通过" tone="success" />
      </Grid>

      <Divider />

      <H2>完成摘要</H2>
      <Text>
        在 6_refine_eval 下交付 8 个脚本 + 1 份冻结配置 + README，打通「父本选择 → partial diffusion
        → AF3 重打分 → 父子对比 → 报告」闭环。父本取阶段 5 的 12 个 antibody.pass==1 设计（因代表与通过交集为空，
        必然走 fallback_all_passers 并落盘记录）。三档回退幅度 0.15/0.25/0.35 对应 nsteps=60 下的 9/15/21 步，
        全部产品落在 refine_inputs → refine_output → eval_inputs 三层各自唯一生产者/消费者的目录语义内。
      </Text>
      <Table
        headers={['项', '口径', '实测']}
        rows={[
          ['规模', '12 父本 × 3 档 × 12 复制品', '432 子代'],
          ['生成', '36 任务 / 4 卡 / 20 s 错峰，禁用 gen_njobs 分片', '432/432，36/36 exit=0，wall 11.5 min，0.656 GPU-h'],
          ['评估', '4 分片 / 70 s 错峰 / 与阶段 5 逐字同协议', '4×108=432 行，112 列，wall 30 min，1.691 GPU-h'],
          ['保留', '6 条判据 OR：任一命中即 keep', '288 keep / 144 drop = 66.67%（双分母同为 66.67%）'],
          ['最优子代', '按 n_reasons↓ / d_ipae↑ / d_rmsd↑ 排序', 'rep017__f035_rep8：ipae+rmsd+hbond+saltbridge，d_ipae −0.005、d_rmsd −0.276 Å'],
          ['预算', '合计上限 6.0、告警线 3.0 GPU-h', '2.347 GPU-h（未触线）'],
        ]}
      />

      <H2>关键步骤</H2>
      <Table
        headers={['阶段', '脚本 / 命令', '产出与要点', '闸门']}
        rows={pipeline}
        rowTone={[undefined, undefined, 'success', undefined, undefined, undefined, 'success', 'success', 'success', 'success', 'success', undefined, undefined]}
      />

      <H2>判据命中（432 子代）</H2>
      <Table headers={['判据', '定义', '命中数', '占比']} rows={criteria} />
      <Text tone="secondary" size="small">
        pass_flip 结构性恒假：12 个父本 antibody.pass 全为 1，子代不可能「由 0 翻 1」，compare_summary.json
        以 pass_flip_structurally_impossible=true 标注，非漏算。
      </Text>

      <H2>三档敏感性</H2>
      <Table
        headers={['档位', 'fraction', '回退步数', '子代', '保留', '保留率', 'median d_ipae', 'median d_rmsd', 'antibody.pass 率']}
        rows={tiers}
      />
      <Text tone="secondary" size="small">
        d_* 统一为「子代 − 父本」。最保守的 f015 保留率最高（71.53%），幅度越大保留率越低（f035 63.19%）；
        median d_ipae 为正说明子代 IPAE 普遍略差于父本，保留主要来自 rmsd / hbond 两条独立判据（hbond 总增量 +177）。
      </Text>

      <H2>改动文件</H2>
      <Table headers={['文件', '职责', '规模']} rows={files} />

      <H2>验证证据</H2>
      <Table
        headers={['闸门', '通过条件', '结论', '实测证据']}
        rows={gates}
        rowTone={['success', 'success', 'success', 'success', 'success', 'success']}
      />

      <Table headers={['测试计划项', '执行方式', '结论']} rows={checks} rowTone={checks.map(() => 'success')} />

      <H2>过程中修正的六处判断</H2>
      <Table headers={['问题', '根因', '处理']} rows={fixes} />

      <H2>最终结论</H2>
      <Stack gap={10}>
        <Text>
          管线完整可复现：从零 GPU 的 resolved 断言到 432 条农场评估，每一层都有硬计数与唯一性断言，
          任一层不符即停；compare 的 keep 判据经独立重算交叉验证 432 行零偏差。
        </Text>
        <Text>
          科学结论：在单序列（msa_dir=null）、单簇、无 MSA 的重打分口径下，12 个父本经局部微调后
          有 288/432 子代至少改进一项指标，其中 hbond 上升 145 条（ΔΣ +177）、rmsd 改善 148 条、
          IPAE 改善 159 条；但 median d_ipae 为正，说明整体亲和力未系统性提升，改进集中在界面氢键与
          局部骨架贴合。最保守的 f015 档保留率最高，与「回退越少越保真」的预期一致。
        </Text>
        <Text>
          预算与只读性：生成 0.656 + 评估 1.691 = 2.347 GPU-h，低于告警线 3.0；上游
          0_campaign_ledger / 5_evaluation_aggregation / 4_expend_generate / RFD4 源码的
          state_sha256 在整轮运行前后完全一致，零写入、未重跑阶段 5。
        </Text>
      </Stack>

      <Divider />
      <Text tone="secondary" size="small">
        证据来源：reports/summary.md、reports/compare_summary.json、reports/eval_audit.json、smoke/reports/smoke_gates.json、
        _logs/run_status/*.tsv、_logs/run_status_job*.tsv；均为 2026-11-30 本机实测产物。
      </Text>
    </Stack>
  );
}
