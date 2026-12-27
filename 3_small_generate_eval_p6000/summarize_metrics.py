"""汇总 3_small_generate_eval_p6000 下所有 (分区, 框架, seed) 任务的指标并做交付校验。

目录（与 run_small_generate_eval.sh 一致）：
  {P12,P123}/<framework>/seed_<seed>/inference_metrics/per_example_metrics.csv
  框架从 2_annotated-cif/inputs/{P12,P123} 动态发现（当前 17 个）；默认根目录为
  本脚本所在目录（--root 可覆盖）；seed 集合默认 43 44 45 46 47（5 个），
  每个 seed 7 个 replicate（每框架每组 35 个候选），可用环境变量 CD3_SEEDS 或 --seeds 覆盖。

输出：
  <out>/summary_metrics.csv  仅关键指标（每个 design 1 行，便于直接查看/汇报）
  <out>/summary_full.csv     全部指标列（并集，每个 design 1 行）
  <out>/summary.json         结构与指标完整性校验结果

校验项：
  1) 目录结构为 {P12,P123}/<framework>/seed_<seed>；
  2) 每个 seed 任务有 7 个 *_generated.cif，且 metrics CSV 为 7 行；
  3) 关键列存在且数值完整：oracle_ppi / refolded_* / oracle_apo / refolded_apo_holo_rmsd；
  4) antibody.all_metrics_present 与 ppi.all_metrics_present 均为 1（AF3 oracle 确实运行）。
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path

import pandas as pd

DEFAULT_ROOT = Path(__file__).resolve().parent
DEFAULT_INPUT_ROOT = Path(os.environ.get(
    'CD3_INPUT_ROOT_EVAL', str(DEFAULT_ROOT.parent / '2_annotated-cif' / 'inputs')))
BATCHES = ('P12', 'P123')
DEFAULT_SEEDS = ('43', '44', '45', '46', '47')
REPLICATES = 7
REQUIRED = (
    'oracle_ppi.overall_plddt',
    'oracle_ppi.ptm_coi',
    'oracle_ppi.min_ipae_coi',
    'refolded_backbone_rmsd.rmsd',
    'refolded_target_aligned_binder_rmsd.rmsd',
    'refolded_target_backbone_aligned_binder_rmsd.rmsd',
    'oracle_apo.apo.overall_plddt',
    'oracle_apo.apo.ptm_coi',
    'refolded_apo_holo_rmsd.apo.rmsd',
)
KEY = (
    'oracle_ppi.overall_plddt',
    'oracle_ppi.overall_ptm',
    'oracle_ppi.plddt_coi',
    'oracle_ppi.ptm_coi',
    'oracle_ppi.min_ipae_coi',
    'oracle_ppi.ipae_coi',
    'oracle_ppi.iptm_coi',
    'refolded_backbone_rmsd.rmsd',
    'refolded_target_aligned_binder_rmsd.rmsd',
    'refolded_target_backbone_aligned_binder_rmsd.rmsd',
    'refolded_apo_holo_rmsd.apo.rmsd',
    'oracle_apo.apo.overall_plddt',
    'oracle_apo.apo.ptm_coi',
    'hotspot_obedience.hotspot_obedience',
    'sequence_adherence.n_violations',
    'contact_molecular_surface.contact_ms',
    'antibody_contacts.cdr_contact_count',
    'antibody_contacts.cdr_contact_fraction',
    'ppi.pass',
    'ppi.all_metrics_present',
    'antibody.pass',
    'antibody.all_metrics_present',
)


def discover_frameworks(input_root: Path, out_root: Path) -> tuple[str, ...]:
    """从输入根目录（优先）或输出根目录下 P12/P123 子目录动态发现框架名。"""
    for root in (input_root, out_root):
        if not root.is_dir():
            continue
        names = set()
        for batch in BATCHES:
            batch_dir = root / batch
            if not batch_dir.is_dir():
                continue
            names.update(
                p.name for p in batch_dir.iterdir()
                if p.is_dir() and not p.name.startswith('_'))
        if names:
            return tuple(sorted(names))
    raise FileNotFoundError(f'未在 {input_root} 或 {out_root} 下发现任何框架目录')


def main() -> int:
    parser = argparse.ArgumentParser(description='汇总小规模生成 + AF3 评估指标')
    parser.add_argument('--root', type=Path, default=DEFAULT_ROOT,
                        help='输出根目录（默认脚本所在目录）')
    parser.add_argument('--input-root', type=Path, default=DEFAULT_INPUT_ROOT,
                        help='输入根目录，用于动态发现框架（默认 2_annotated-cif/inputs）')
    parser.add_argument('--seeds', default=None,
                        help='seed 列表，空格分隔（默认取 CD3_SEEDS 或 43 44 45 46 47）')
    parser.add_argument('--replicates', type=int, default=REPLICATES,
                        help=f'每个 seed 期望的 replicate 数（默认 {REPLICATES}）')
    args = parser.parse_args()
    out_root = args.root.resolve()
    input_root = args.input_root.resolve()
    replicates = args.replicates
    frameworks = discover_frameworks(input_root, out_root)
    seeds = tuple((args.seeds if args.seeds is not None
                   else os.environ.get('CD3_SEEDS', ' '.join(DEFAULT_SEEDS))).split())
    if not seeds:
        parser.error('seed 列表为空')

    rows, full_rows, problems = [], [], []
    n_tasks = 0
    n_ok = 0
    for batch in BATCHES:
        for framework in frameworks:
            for seed in seeds:
                n_tasks += 1
                label = f'{batch}/{framework}/seed_{seed}'
                task_dir = out_root / batch / framework / f'seed_{seed}'
                csv = task_dir / 'inference_metrics' / 'per_example_metrics.csv'
                cifs = sorted((task_dir / 'inference_samples').glob('*/*_generated.cif'))
                if not task_dir.is_dir():
                    problems.append(f'{label}: 目录缺失')
                    continue
                if len(cifs) != replicates:
                    problems.append(f'{label}: 期望 {replicates} 个生成 CIF，实际 {len(cifs)}')
                if not csv.is_file() or csv.stat().st_size == 0:
                    problems.append(f'{label}: metrics CSV 缺失或为空')
                    continue
                df = pd.read_csv(csv)
                if len(df) != replicates:
                    problems.append(f'{label}: 期望 {replicates} 行指标，实际 {len(df)}')
                missing = [c for c in REQUIRED if c not in df.columns]
                if missing:
                    problems.append(f'{label}: 关键列缺失 {missing}')
                for col in REQUIRED:
                    if col not in df.columns:
                        continue
                    values = pd.to_numeric(df[col], errors='coerce')
                    if values.isna().any():
                        problems.append(f'{label}: 关键列 {col} 存在缺失/非数值')
                for col in ('ppi.all_metrics_present', 'antibody.all_metrics_present'):
                    if col not in df.columns:
                        problems.append(f'{label}: {col} 列缺失（oracle 指标不完整）')
                        continue
                    values = pd.to_numeric(df[col], errors='coerce')
                    if values.isna().any() or (values != 1.0).any():
                        problems.append(f'{label}: {col} 存在 != 1 的行（oracle 指标不完整）')
                n_ok += 1
                for _, row in df.iterrows():
                    example_id = row.get('example_id')
                    record = {'group': batch, 'framework': framework, 'seed': seed,
                              'example_id': example_id,
                              'generated_cif': row.get('designed_structure_path'),
                              'metrics_csv': str(csv)}
                    record.update({k: row.get(k) for k in KEY if k in df.columns})
                    rows.append(record)
                    full_rows.append({'group': batch, 'framework': framework, 'seed': seed,
                                      'example_id': example_id, **row.to_dict()})

    summary = pd.DataFrame(rows)
    summary.to_csv(out_root / 'summary_metrics.csv', index=False)
    if full_rows:
        pd.DataFrame(full_rows).to_csv(out_root / 'summary_full.csv', index=False)

    report = {
        'n_tasks': n_tasks,
        'n_ok': n_ok,
        'n_designs': len(full_rows),
        'n_problems': len(problems),
        'problems': problems,
        'seeds': list(seeds),
        'frameworks': list(frameworks),
        'replicates_per_seed': replicates,
        'required_columns': list(REQUIRED),
    }
    (out_root / 'summary.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')

    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 50)
    show = [c for c in ('group', 'framework', 'seed', 'example_id',
                        'oracle_ppi.overall_plddt', 'oracle_ppi.plddt_coi',
                        'oracle_ppi.ptm_coi', 'oracle_ppi.min_ipae_coi',
                        'refolded_backbone_rmsd.rmsd', 'refolded_target_aligned_binder_rmsd.rmsd',
                        'oracle_apo.apo.overall_plddt', 'hotspot_obedience.hotspot_obedience',
                        'antibody.pass', 'ppi.pass') if c in summary.columns]
    print(summary[show].head(20).to_string(index=False))
    print(f'\n任务 {n_ok}/{n_tasks} 个 seed 任务读取成功，design {len(full_rows)} 个, '
          f'问题 {len(problems)} 项（summary_metrics.csv 共 {len(rows)} 行）')
    for p in problems:
        print('  -', p)
    return 0 if not problems else 1


if __name__ == '__main__':
    raise SystemExit(main())
