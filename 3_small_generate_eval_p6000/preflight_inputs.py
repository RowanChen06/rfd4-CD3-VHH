"""输入预检：动态发现 INPUT_ROOT/{P12,P123} 下全部 VHH 框架（当前 17 个）x 2 组共 34 个 annotated CIF。

复用 generate/cd3_hotspot_sampling.py 的 ResampleP3Hotspot.inspect()：
  - 固定热点必须恰好是 E56 GLU OE2 与 E79 GLU OE1；
  - P3 区域 E100-105 必须是 PRGSKP，且存在可抽样的暴露原子；
  - P123 额外要求固定 E101 ARG NH2；
  - 抗原 D/E 链必须整链固定序列与坐标。

只读输入，不生成任何结构。默认报告写入脚本目录 _logs/preflight_inputs.json。
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

CD3_ROOT = Path(__file__).resolve().parent.parent
GENERATE_DIR = Path(os.environ.get('CD3_GENERATE_DIR', str(CD3_ROOT / 'generate')))
if str(GENERATE_DIR) not in sys.path:
    sys.path.insert(0, str(GENERATE_DIR))

import numpy as np
import rfproteina.conditions  # noqa: F401  注册条件后再解析 CIF
from atomworks.io import parse
from rfproteina.conditions import C_HOT
from rfproteina.utils.parse_presets import ANNOTATED_CIF

from cd3_hotspot_sampling import ResampleP3Hotspot

INPUT_ROOT = Path(os.environ.get(
    'CD3_INPUT_ROOT_EVAL', str(CD3_ROOT / '2_annotated-cif' / 'inputs')))
GROUPS = ('P12', 'P123')


def discover_frameworks() -> tuple[str, ...]:
    """发现 INPUT_ROOT 各组下的全部框架目录（以目录名为准，含 seed 标注）。"""
    names = set()
    for group in GROUPS:
        group_root = INPUT_ROOT / group
        if not group_root.is_dir():
            raise FileNotFoundError(f'输入分区目录不存在: {group_root}')
        for entry in group_root.iterdir():
            if entry.is_dir() and not entry.name.startswith('.'):
                names.add(entry.name)
    if not names:
        raise FileNotFoundError(f'{INPUT_ROOT} 下未发现任何框架目录')
    return tuple(sorted(names))


def check_one(path: Path, group: str) -> dict:
    sampler = ResampleP3Hotspot()
    array = parse(str(path), config=ANNOTATED_CIF)['assemblies']['1'][0]
    fixed, candidates, areas, distances = sampler.inspect(array)
    hot = C_HOT.mask(array, default='generate')
    expected = fixed.copy()
    if group == 'P123':
        selected = ((array.chain_id == 'E') & (sampler._auth_ids(array) == '101')
                    & (array.res_name == 'ARG') & (array.atom_name == 'NH2'))
        if selected.sum() != 1:
            raise ValueError(f'{path.name}: 缺少固定 P3 原子 E101 ARG NH2')
        expected |= selected
    if not np.array_equal(hot, expected):
        raise ValueError(
            f'{path.name}: CIF 热点注解与约定不一致（P12 应为 E56/E79，P123 应为 E56/E79/E101）；'
            f'实际 {int(hot.sum())} 个热点原子')
    record = {
        'input': str(path),
        'group': group,
        'framework': path.name.split('__')[1],
        'hotspots_in_source_cif': int(hot.sum()),
        'P3_resampling': group == 'P12',
        'eligible_P3_atoms': len(candidates),
        'eligible_P3_residues_auth': sorted({int(array.auth_seq_id[i]) for i in candidates}),
    }
    if group == 'P12':
        record['P3_pool'] = [
            sampler.describe_atom(array, int(i))
            | {'atom_sasa_A2': round(float(areas[i]), 3),
               'distance_to_P1_P2_A': [round(float(d), 3) for d in distances[i]]}
            for i in candidates
        ]
    return record


def main() -> int:
    default_report = Path(__file__).resolve().parent / '_logs' / 'preflight_inputs.json'
    report_path = Path(sys.argv[1]) if len(sys.argv) > 1 else default_report
    report_path.parent.mkdir(parents=True, exist_ok=True)
    frameworks = discover_frameworks()
    print(f'发现 {len(frameworks)} 个框架目录：{" ".join(frameworks)}')
    records, failures = [], []
    for group in GROUPS:
        for framework in frameworks:
            path = INPUT_ROOT / group / framework / f'CD3__{framework}__{group}.cif'
            try:
                if not path.is_file():
                    raise FileNotFoundError(str(path))
                record = check_one(path, group)
                records.append(record)
                print(f'PASS {group}/{framework}: 热点 {record["hotspots_in_source_cif"]} 个, '
                      f'P3 可用原子 {record["eligible_P3_atoms"]} 个')
            except Exception as exc:  # noqa: BLE001  逐项收集，便于一次看全
                failures.append({'input': str(path), 'group': group,
                                 'framework': framework, 'error': f'{type(exc).__name__}: {exc}'})
                print(f'FAIL {group}/{framework}: {type(exc).__name__}: {exc}', file=sys.stderr)
    report = {
        'input_root': str(INPUT_ROOT),
        'n_inputs': len(records) + len(failures),
        'n_passed': len(records),
        'n_failed': len(failures),
        'P3_sequence': 'PRGSKP',
        'failures': failures,
        'inputs': records,
    }
    report_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(f'\n预检结果: {len(records)} 通过 / {len(failures)} 失败 -> {report_path}')
    return 0 if not failures else 1


if __name__ == '__main__':
    raise SystemExit(main())
