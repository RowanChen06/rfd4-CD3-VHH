"""汇总 3_small_generate_eval 下 14 个任务的指标并做交付校验。

输出：
  <out>/summary_metrics.csv  仅关键指标（每任务 1 行，便于直接查看/汇报）
  <out>/summary_full.csv     全部指标列（并集）
  <out>/summary.json         结构与指标完整性校验结果

校验项：
  1) 目录结构严格为 {P12,P123}/{7 frameworks}；
  2) 每任务仅有 1 个 *_generated.cif，且 metrics CSV 非空；
  3) 关键列存在：overall_plddt / ptm_coi / min_ipae_coi / refolded_backbone_rmsd；
  4) antibody.all_metrics_present 与 ppi.all_metrics_present 均为 1（oracle 确实运行）。
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

OUT_ROOT = Path('/home/usr001/CD3-VHH/3_small_generate_eval')
FRAMEWORKS = ('60E11', 'ADI-98218', 'ADI-98226', 'caplacizumab',
              'h-NbBCII10', 'ozoralizumab', 'vobarilizumab')
BATCHES = ('P12', 'P123')
REQUIRED = (
    'oracle_ppi.overall_plddt',
    'oracle_ppi.ptm_coi',
    'oracle_ppi.min_ipae_coi',
    'refolded_backbone_rmsd.rmsd',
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


def main() -> int:
    rows, full_rows, problems = [], [], []
    for batch in BATCHES:
        for framework in FRAMEWORKS:
            task_dir = OUT_ROOT / batch / framework
            csv = task_dir / 'inference_metrics' / 'per_example_metrics.csv'
            cifs = sorted((task_dir / 'inference_samples').glob('*/*_generated.cif'))
            record = {'group': batch, 'framework': framework,
                      'n_generated_cif': len(cifs),
                      'generated_cif': str(cifs[0]) if cifs else None,
                      'metrics_csv': str(csv)}
            if not task_dir.is_dir():
                problems.append(f'{batch}/{framework}: 目录缺失')
            if len(cifs) != 1:
                problems.append(f'{batch}/{framework}: 期望 1 个生成 CIF，实际 {len(cifs)}')
            if not csv.is_file() or csv.stat().st_size == 0:
                problems.append(f'{batch}/{framework}: metrics CSV 缺失或为空')
                rows.append(record)
                continue
            df = pd.read_csv(csv)
            if len(df) != 1:
                problems.append(f'{batch}/{framework}: 期望 1 行指标，实际 {len(df)}')
            row = df.iloc[0]
            missing = [c for c in REQUIRED if c not in df.columns]
            if missing:
                problems.append(f'{batch}/{framework}: 关键列缺失 {missing}')
            for col in ('ppi.all_metrics_present', 'antibody.all_metrics_present'):
                if col not in df.columns or float(row[col]) != 1.0:
                    problems.append(f'{batch}/{framework}: {col} != 1（oracle 指标不完整）')
            record.update({k: row.get(k) for k in KEY if k in df.columns})
            rows.append(record)
            full = {'group': batch, 'framework': framework, **row.to_dict()}
            full_rows.append(full)

    summary = pd.DataFrame(rows)
    summary.to_csv(OUT_ROOT / 'summary_metrics.csv', index=False)
    if full_rows:
        pd.DataFrame(full_rows).to_csv(OUT_ROOT / 'summary_full.csv', index=False)

    report = {
        'n_tasks': len(BATCHES) * len(FRAMEWORKS),
        'n_ok': len(full_rows),
        'n_problems': len(problems),
        'problems': problems,
        'required_columns': list(REQUIRED),
    }
    (OUT_ROOT / 'summary.json').write_text(
        json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')

    pd.set_option('display.width', 250)
    pd.set_option('display.max_columns', 50)
    show = [c for c in ('group', 'framework', 'oracle_ppi.overall_plddt', 'oracle_ppi.plddt_coi',
                        'oracle_ppi.ptm_coi', 'oracle_ppi.min_ipae_coi',
                        'refolded_backbone_rmsd.rmsd', 'refolded_target_aligned_binder_rmsd.rmsd',
                        'oracle_apo.apo.overall_plddt', 'hotspot_obedience.hotspot_obedience',
                        'antibody.pass', 'ppi.pass') if c in summary.columns]
    print(summary[show].to_string(index=False))
    print(f'\n任务 {report["n_ok"]}/{report["n_tasks"]} 完成, 问题 {len(problems)} 项')
    for p in problems:
        print('  -', p)
    return 0 if not problems else 1


if __name__ == '__main__':
    raise SystemExit(main())
