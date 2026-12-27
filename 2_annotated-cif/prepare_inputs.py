"""批量生成 CD3-VHH 复合物 annotated CIF 输入。

依据 RFD4-Proteina 官方技能 rfd4-proteina-annotated-cif
（skills/rfd4-proteina-annotated-cif/，含 python-authoring.md、
annotators-and-selections.md、validation.md）的编写规范：

1. 合并结构：ensure_annotations -> concatenate_atom_array_plus ->
   add_id_and_entity_annotations -> add_iid_annotations -> label_entity_id
   重建 -> sync_index_groups，将抗原 CD3 与 VHH 框架合并为单一 annotated CIF。
2. 框架残基固定：VHH 框架残基（非 CDR、非 sentinel）主干原子（仅 N/CA/C/O）
   标记为固定内部坐标（CoordinateGroup=1），侧链与 sentinel 为 -1；
   convert_to_internal_coords + materialize_internal_coords 填充 C_INTCRD。
3. CDR 可设计：insert_expandable_segment 在 CDR 首残基位置插入 sentinel
   （seg_min=seg_max=样例原生 CDR 长度）并删除 CDR 全部原子，形成折叠的
   可扩展段；CDR 边界按 IMGT 锚点规则（C23->W41->C104->WG）定位。
4. Hotspot 精确标记：按 design_spec.json 的 hotspot_atoms_auth 定义设置
   C_HOT；P12 标记 P1+P2（2 原子），P123 额外包含 P3（3 原子）。
5. 输出验证：代码内 validate()（run_pipeline_validation +
   check_index_group_res_id_gaps + check_index_group_molecule_consistency）、
   导出后 reload 再 validate + compare_structures 往返一致性、
   validate_exported_entity_references 实体引用校验、以及技能推荐的
   check_annotated_cif.sh（pipeline validation + chemistry checks）。
6. 增量转化：遍历 VHH 下每个子目录（含带 seed 标注的来源目录，如
   <框架>_seed_<N>），按 group 逐项检查 inputs/<组>/<目录名>/ 下 CIF+sidecar
   JSON 是否齐全且 sha256 一致；已完成的记为 already_done（不计失败），
   仅对未完成/半成品项执行转化；--overwrite 强制重做。

用法示例（必须先激活 rfd4 环境）:

    source /data1/cyx/CD3-VHH/1_environment/env_p6000.sh
    python3 /data1/cyx/CD3-VHH/2_annotated-cif/prepare_inputs.py --p12 all --p123 all
    python3 /data1/cyx/CD3-VHH/2_annotated-cif/prepare_inputs.py   # 交互式两步选择
    python3 .../prepare_inputs.py --p12 pending --p123 pending     # 仅转换未完成项

只读输入：VHH/<框架>/ 目录（框架来源，目录名原样保留，含 seed 标注）、
CD3_ecto_D22-105_E23-126.cif（抗原）、design_spec.json（规格）。
输出：inputs/{P12,P123}/<框架>/CD3__<框架>__<组>.cif 及同名 sidecar JSON
（<框架> 镜像 VHH 目录名，如 117G03_seed_101）、组级 validation_report.json、
根级 prepare_summary.json。
本脚本只产出输入文件，绝不运行蛋白生成，也不写入任何只读目录。
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import os
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# M1 环境自检与复用层
# ---------------------------------------------------------------------------

# 必须先注册 rfproteina 条件类，否则解析 annotated CIF 时会静默丢弃条件列。
try:
    import rfproteina.conditions  # noqa: F401  (import for registry side-effect ONLY)
except ImportError as exc:  # pragma: no cover - 环境自检路径
    print('错误：无法导入 rfproteina。请先激活 CD3-VHH 独立环境后重试：\n'
          '  source /data1/cyx/CD3-VHH/1_environment/env_p6000.sh', file=sys.stderr)
    raise SystemExit(1) from exc

import gemmi
from atomworks.io.transforms.atom_array import add_id_and_entity_annotations, add_iid_annotations
from atomworks.io.utils.annotator import ANNOTATOR_REGISTRY, ensure_annotations, remove_annotations
from atomworks.io.utils.atom_array_plus import concatenate_atom_array_plus
from atomworks.io.utils.io_utils import to_cif_file
from atomworks.ml.conditions import C_CRD, C_IDX, C_SEQ
from atomworks.ml.utils.expandable_segment import insert_expandable_segment
import biotite.structure as bs
from biotite.structure import BondType, get_residue_starts
from rfproteina.conditions import C_CRDGRP, C_HOT, C_IDXGRP, C_INTCRD
from rfproteina.conditions_reporting import (
    sync_index_groups,
    summarize_conditions,
)
from rfproteina.transforms.utils.conditioning_utils import (
    convert_to_internal_coords,
    materialize_internal_coords,
)
from rfproteina.utils.condition_resolution import set_cath_condition
from rfproteina.utils.parse_presets import ANNOTATED_CIF

SCRIPT_DIR = Path(__file__).resolve().parent
CD3_ROOT = SCRIPT_DIR.parent
VHH_ROOT = CD3_ROOT / 'VHH'
ANTIGEN_PATH = SCRIPT_DIR / 'CD3_ecto_D22-105_E23-126.cif'
SPEC_PATH = SCRIPT_DIR / 'design_spec.json'
# 旧实现输出目录（仅用于回归对比记录；默认 None 跳过对比，可经 --regression-root 指定）
OLD_OUTPUTS_ROOT = None
OUT_ROOT = SCRIPT_DIR / 'inputs'
CONVERTED_DIR = SCRIPT_DIR / '.converted'
CHECK_CIF_SCRIPT = Path(os.environ.get('RFD4_PROJECT_ROOT', '/data1/lxg/RFD4-Proteina')) / (
    'skills/rfd4-proteina-annotated-cif/scripts/check_annotated_cif.sh')

# 固定目标链（组合后 C_CRD 全固定、C_SEQ 全固定）
FIXED_TARGET_CHAINS = ('D', 'E')
# 新样例中 CD3 链与抗原链的 auth 区间对应关系（用于姿态叠加）
SUPERIMPOSE_SPEC = (('D', 'A1', 22, 105), ('E', 'A2', 23, 126))
# VHH 链候选长度范围与 CDR 长度范围
VHH_LEN_RANGE = (100, 140)
CDR_LEN_RANGE = (3, 30)
# 叠加序列不匹配或主干 RMSD 超过该值（A）时回退保留原坐标
MAX_SUPERIMPOSE_RMSD = 5.0
BACKBONE_ATOMS = ('N', 'CA', 'C', 'O')
# IMGT 标准 CDR 编号区间（序列 1-based 闭区间；仅作文档参照，实际按锚点定位）
CDR_IMGT = ((27, 38), (56, 65), (105, 117))
# CDR 长度范围预留放宽余量（当前 0：min=max=样例原生 CDR 长度）
CDR3_SLACK = 0

AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
              'ARNDCQEGHILKMFPSTWYV'))

# 结构/IO 辅助函数内联在同目录 annotated_cif_ops.py（脚本自包含，无外部旧实现依赖）
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))
from annotated_cif_ops import (  # noqa: E402
    auth_numbers as _auth_numbers,
    compare_structures as _compare_structures,
    compare_values as _compare_values,
    load as _load_once,
    prepare_target as _prepare_target_old,
    restore_author_numbering_and_precision as _restore_author_numbering_and_precision,
    segment_ranges as _segment_ranges,
    validate as _validate,
    validate_exported_entity_references as _validate_exported_entity_references,
)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_retry(path, preset, max_tries=5):
    """包装旧 load()：atomworks parse 存在偶发失败，超限抛错。全程串行处理。"""
    last_error = None
    for _ in range(max_tries):
        try:
            result = _load_once(path, preset)
            if result is not None and result[0] is not None:
                return result
        except Exception as exc:  # 解析偶发失败，重试
            last_error = exc
    raise RuntimeError(f'解析失败（已重试 {max_tries} 次）：{path}：{last_error}')


# ---------------------------------------------------------------------------
# M2 框架发现与交互选择
# ---------------------------------------------------------------------------

def discover_frameworks(vhh_root):
    """按字母序列出 VHH 根目录下全部子目录（忽略隐藏项）。目录数为 0 时报错退出。"""
    root = Path(vhh_root)
    if not root.is_dir():
        raise NotADirectoryError(f'VHH 根目录不存在：{root}')
    frameworks = {}
    with os.scandir(root) as entries:
        for entry in entries:
            if entry.is_dir() and not entry.name.startswith('.'):
                frameworks[entry.name] = Path(entry.path)
    if not frameworks:
        raise FileNotFoundError(f'{root} 下没有找到任何框架目录')
    return dict(sorted(frameworks.items()))


_STATE_LABELS = {'done': '已完成', 'pending': '待生成', 'incomplete': '半成品'}


def _parse_selection_tokens(tokens, framework_names, pending_names=None):
    """把 all/A/pending/编号/目录名 白名单解析为有序框架名列表；非法 token 抛 ValueError。

    ``pending`` 仅在提供 pending_names 时有效（选择所有未完成项）。
    """
    selected, seen = [], set()

    def add(name):
        if name not in seen:
            selected.append(name)
            seen.add(name)

    for token in tokens:
        token = token.strip()
        if not token:
            continue
        lowered = token.lower()
        if lowered == 'a':
            token = 'all'
        if token == 'all':
            for name in framework_names:
                add(name)
        elif lowered == 'pending':
            if pending_names is None:
                raise ValueError('当前上下文不支持 pending 选择')
            pending_set = set(pending_names)
            for name in framework_names:
                if name in pending_set:
                    add(name)
        elif token.isdigit():
            index = int(token) - 1
            if not 0 <= index < len(framework_names):
                raise ValueError(f'编号 {token} 超出范围 1..{len(framework_names)}')
            add(framework_names[index])
        elif token in framework_names:
            add(token)
        else:
            raise ValueError(
                f'无法识别的框架：{token!r}（支持 all/A、pending、编号或目录名）')
    if not selected:
        raise ValueError('未选择任何框架')
    return selected


def _print_framework_list(framework_names, group_label, states=None):
    print(f'为 {group_label} 生成输入，发现 {len(framework_names)} 个框架目录：')
    for i, name in enumerate(framework_names, start=1):
        suffix = ''
        if states and name in states:
            suffix = f'  （{_STATE_LABELS.get(states[name], states[name])}）'
        print(f'  [{i}] {name}{suffix}')
    print('输入 all/A 全选，pending 仅选择未完成项，或输入编号/目录名（多个用空格或逗号分隔）：')


def select_frameworks(framework_names, group_label, cli_value, states=None, pending_names=None):
    """CLI 值存在则直接解析；否则交互询问。非法或空输入重新询问。"""
    if cli_value is not None:
        tokens = re.split(r'[\s,]+', cli_value.strip())
        try:
            return _parse_selection_tokens(tokens, framework_names, pending_names)
        except ValueError as exc:
            raise ValueError(f'--{group_label.lower()} 参数错误：{exc}') from exc
    while True:
        _print_framework_list(framework_names, group_label, states)
        try:
            answer = input('> ').strip()
        except EOFError:
            raise SystemExit('标准输入结束，交互选择中止')
        tokens = re.split(r'[\s,]+', answer)
        try:
            return _parse_selection_tokens(tokens, framework_names, pending_names)
        except ValueError as exc:
            print(f'  输入无效：{exc}，请重新输入。')


# ---------------------------------------------------------------------------
# M3 结构文件选择与格式转换
# ---------------------------------------------------------------------------

def _gemmi_integrity_ok(path):
    """用 gemmi 读文件头做完整性预检：各聚合物链原子残基数与 _entity_poly_seq
    一致，且 ATOM 记录坐标均为有限值。失败返回 False。"""
    try:
        doc = gemmi.cif.read_file(str(path))
        block = doc.sole_block()
    except Exception:
        return False
    entity_len = {}
    for row in block.find('_entity_poly_seq.', ['entity_id', 'num']):
        try:
            entity_len[row[0]] = max(entity_len.get(row[0], 0), int(row[1]))
        except (TypeError, ValueError):
            return False
    if not entity_len:
        return False
    site = block.find('_atom_site.', ['group_PDB', 'label_entity_id', 'label_seq_id',
                                      'auth_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z'])
    if not site:
        return False
    chain_res = {}
    for row in site:
        if row[0] == 'HETATM':
            continue
        seq = row[2]
        if '.' in seq:
            seq = row[3]  # gemmi PDB 转换产物 label_seq_id 常缺，回退 auth_seq_id
        if '.' in seq:
            continue
        try:
            chain_res.setdefault(row[1], set()).add(int(seq))
        except (TypeError, ValueError):
            return False
        for value in (row[4], row[5], row[6]):  # gemmi Row 不支持切片
            text = value.strip()
            if text in ('.', '?'):
                continue
            try:
                if not np.isfinite(float(text)):
                    return False
            except ValueError:
                return False
    for entity, expected in entity_len.items():
        if entity not in chain_res or len(chain_res[entity]) != expected:
            return False
    return True


def _convert_to_cif(source, target):
    """把 .pdb/.ent 结构转换为 mmCIF，写入 .converted 暂存目录（不污染源目录）。

    gemmi 的 PDB 转换产物 label_seq_id 列常为空（'.'），而 atomworks 解析要求
    聚合物残基必须有序列编号；用 auth_seq_id 回填后写出。
    """
    target.parent.mkdir(parents=True, exist_ok=True)
    structure = gemmi.read_structure(str(source))
    document = structure.make_mmcif_document()
    block = document.sole_block()
    site = block.find('_atom_site.', ['label_seq_id', 'auth_seq_id'])
    for row in site:
        if '.' in row[0]:
            row[0] = row[1]
    document.write_file(str(target))
    return target


def choose_structure_file(fw_dir, framework):
    """逐级选择框架结构文件，返回 (path, selection_reason, converted_from)。

    1. 存在 *_cdr123.cif* -> 旧 annotated 模板路径，优先 .cif.zst。
    2. 否则 *.cif/*.bcif 按 (非压缩优先, 字母序) 逐个完整性预检，取首个通过者。
    3. 仅 .pdb/.ent -> gemmi 转换到 .converted/<框架>_converted.cif。
    4. 目录为空/无可用结构 -> 返回 (None, reason, None)。
    """
    directory = Path(fw_dir)
    cdr_templates = sorted(
        p for p in directory.glob('*_cdr123.cif*')
        if p.is_file() and p.name.endswith(('.cif', '.cif.zst', '.cif.gz', '.bcif')))
    if cdr_templates:
        # 优先压缩官方模板（atomworks 原生支持 zstd，无需预解压）
        chosen = sorted(cdr_templates, key=lambda p: (not p.name.endswith('.cif.zst'), str(p)))[0]
        return chosen, '官方 annotated 模板', None

    plain = sorted(
        p for pattern in ('*.cif', '*.bcif') for p in directory.glob(pattern) if p.is_file())
    if plain:
        # 非压缩文件优先，其次按字母序；逐个完整性预检
        plain.sort(key=lambda p: (p.name.endswith('.zst') or p.name.endswith('.gz'), str(p)))
        for candidate in plain:
            if _gemmi_integrity_ok(candidate):
                return candidate, '字母序首个结构完整样例', None
        return None, '所有 CIF/BCIF 完整性预检均未通过', None

    legacy = sorted(
        p for pattern in ('*.pdb', '*.ent') for p in directory.glob(pattern) if p.is_file())
    if legacy:
        source = legacy[0]
        target = CONVERTED_DIR / f'{framework}_converted.cif'
        try:
            _convert_to_cif(source, target)
            # 转换产物立即解析+完整性检查，失败则视为不可用
            if not _gemmi_integrity_ok(target):
                return None, f'转换产物完整性预检未通过（{source.name}）', None
            return target, f'pdb/ent 转换样例（源文件 {source.name}）', str(source)
        except Exception as exc:
            return None, f'pdb/ent 转换失败（{source.name}）：{exc}', None
    return None, '目录为空或没有可用的结构文件', None


# ---------------------------------------------------------------------------
# M4 VHH 链识别与 CDR 定位
# ---------------------------------------------------------------------------

def _residue_sequence(aa):
    """从 AtomArray 提取残基名列表与单字母序列（非标准残基记作 X）。"""
    starts = get_residue_starts(aa)
    names = [str(aa.res_name[i]) for i in starts]
    sequence = ''.join(AA.get(name, 'X') for name in names)
    return names, sequence


def detect_vhh_chain(aa):
    """候选 = 残基数在 100~140 的聚合物链，取最长者（并列取字母序小者）。
    无候选返回 None。"""
    candidates = []
    for chain in np.unique(aa.chain_id):
        length = len(set(np.asarray(aa.res_id[aa.chain_id == chain])))
        if VHH_LEN_RANGE[0] <= length <= VHH_LEN_RANGE[1]:
            candidates.append((str(chain), length))
    if not candidates:
        return None
    candidates.sort(key=lambda item: (-item[1], item[0]))
    return candidates[0][0]


def _number_cdrs_anarcii(sequence):
    """anarcii 主方案：IMGT 编号得 CDR1/2/3 实残基区间。失败返回 None。"""
    try:
        from anarcii.pipeline import Anarcii
        result = Anarcii(verbose=False).number({'VHH': sequence})
        record = result.get('VHH', {})
        numbering = record.get('numbering')
        if not numbering:
            return None
        cdrs = []
        for (lo, hi) in CDR_IMGT:
            present = [int(pos) for pos, info in numbering
                       if isinstance(info, str) and not info.isdigit()
                       and int(re.sub(r'[^0-9]', '', str(pos))) in range(lo, hi + 1)]
            if not present:
                return None
            cdrs.append((present[0], present[-1]))
        return tuple(cdrs)
    except Exception:
        return None


def _number_cdrs_anchor(sequence):
    """保守锚点回退算法（序列坐标 1-based 闭区间）。

    C23 = 首个 Cys 且 20<=pos<=28（否则前 35 内首个 Cys）；
    W41 = C23 之后窗口内首个 Trp；CDR1=[C23+4, W41-3]；CDR2=[W41+15, W41+24]；
    WG = rfind('WG')；C104 = WG 前最后 Cys；CDR3=[C104+1, WG-1]。
    校验：顺序 C23<W41<FR3<C104<WG、FR3 起点正则 RFT[SIF]（回退 S[RKP]D）、
    CDR 长度范围、FR4 尾部 V(?:TV)?SS（回退 ...SS）。
    """
    n = len(sequence)
    positions = [i for i in range(19, min(28, n)) if sequence[i] == 'C']  # 20<=pos<=28
    if not positions:
        positions = [i for i in range(min(35, n)) if sequence[i] == 'C']
    if not positions:
        raise ValueError('未找到 C23 锚点')
    c23 = positions[0]
    w_candidates = [i for i in range(c23 + 10, min(c23 + 25, n)) if sequence[i] == 'W']
    if not w_candidates:
        raise ValueError('未找到 W41 锚点')
    w41 = w_candidates[0]
    cdr1 = (c23 + 4, w41 - 3)            # IMGT 27-38
    cdr2 = (w41 + 15, w41 + 24)          # IMGT 56-65
    wg = sequence.rfind('WG')
    if wg < 0:
        raise ValueError('未找到 FR4 WG 锚点')
    c104 = sequence.rfind('C', 0, wg)
    if c104 < 0 or c104 <= c23:
        raise ValueError('未找到 C104 锚点')
    cdr3 = (c104 + 1, wg - 1)            # IMGT 105-117
    # FR3 起点一致性校验（CDR2 结束的下一残基应命中 FR3 特征序列）
    fr3 = re.search(r'RFT[SIF]', sequence[cdr2[1]:wg])
    if not fr3:
        fr3 = re.search(r'S[RKP]D', sequence[cdr2[1]:wg])
    if not fr3:
        raise ValueError('未找到 FR3 起点特征序列')
    # sequence[cdr2[1]:wg] 的 0-based 起点对应 1-based 残基 cdr2[1]+1
    fr3_start = cdr2[1] + fr3.start() + 1
    if not (c23 < cdr1[0] <= cdr1[1] < cdr2[0] <= cdr2[1] < fr3_start <= c104 < cdr3[0] <= cdr3[1] < wg):
        raise ValueError('CDR/FR 锚点顺序非法')
    for lo, hi, name in [(*cdr1, 'CDR1'), (*cdr2, 'CDR2'), (*cdr3, 'CDR3')]:
        if not (CDR_LEN_RANGE[0] <= hi - lo + 1 <= CDR_LEN_RANGE[1]):
            raise ValueError(f'{name} 长度异常：{hi - lo + 1}')
    if not re.search(r'V(?:TV)?SS$', sequence[wg:]):
        if not sequence[wg:].endswith('SS'):
            raise ValueError('FR4 尾部模式异常')
    return cdr1, cdr2, cdr3


def number_cdrs(sequence):
    """CDR 定位：anarcii 主方案 -> 锚点回退方案。皆失败抛 ValueError。"""
    cdrs = _number_cdrs_anarcii(sequence)
    if cdrs is not None:
        return cdrs, 'anarcii'
    return _number_cdrs_anchor(sequence), 'anchor'


# ---------------------------------------------------------------------------
# M5 框架构建：叠加 -> 折叠 -> 条件构造（仅新样例路径）
# ---------------------------------------------------------------------------

def place_vhh_onto_antigen(sample, vhh, antigen):
    """将样例 CD3（A1 auth 22-105 + A2 auth 23-126 主干）经 biotite
    superimpose 对齐到抗原 D/E 对应区间，同一刚体变换施加于 VHH 全部原子。

    返回 (vhh, rmsd)：序列/原子名不匹配或主干 RMSD > 阈值时回退保留原坐标，
    返回 (vhh, None) 并告警（设计允许框架位姿自由变化）。
    """
    backbone_ag = np.isin(antigen.atom_name, BACKBONE_ATOMS)
    backbone_sample = np.isin(sample.atom_name, BACKBONE_ATOMS)
    fixed_parts, mobile_parts = [], []
    for chain_target, chain_source, lo, hi in SUPERIMPOSE_SPEC:
        fixed = antigen[(antigen.chain_id == chain_target)
                        & (antigen.auth_seq_id.astype(int) >= lo)
                        & (antigen.auth_seq_id.astype(int) <= hi) & backbone_ag]
        mobile = sample[(sample.chain_id == chain_source)
                        & (sample.auth_seq_id.astype(int) >= lo)
                        & (sample.auth_seq_id.astype(int) <= hi) & backbone_sample]
        if len(fixed) == 0 or len(mobile) == 0:
            print('  警告：叠加配对缺少链（样例中无 CD3 链），保留原坐标', flush=True)
            return vhh, None
        # 逐残基序列/原子名比对，不匹配即回退（避免错误姿态）
        fixed_keys = [(int(fixed.auth_seq_id[i]), str(fixed.res_name[i]),
                       str(fixed.atom_name[i])) for i in range(len(fixed))]
        mobile_keys = [(int(mobile.auth_seq_id[i]), str(mobile.res_name[i]),
                        str(mobile.atom_name[i])) for i in range(len(mobile))]
        if fixed_keys != mobile_keys:
            print(f'  警告：叠加配对 {chain_target}/{chain_source} 序列不一致，'
                  '保留原坐标', flush=True)
            return vhh, None
        fixed_parts.append(fixed)
        mobile_parts.append(mobile)
    fixed = concatenate_atom_array_plus(fixed_parts)
    mobile = concatenate_atom_array_plus(mobile_parts)
    fitted, transformation = bs.superimpose(fixed, mobile)
    rmsd = float(np.sqrt(((fitted.coord - fixed.coord) ** 2).sum(axis=1).mean()))
    if rmsd > MAX_SUPERIMPOSE_RMSD:
        print(f'  警告：叠加主干 RMSD {rmsd:.2f} A 超过阈值 {MAX_SUPERIMPOSE_RMSD} A，'
              '保留原坐标', flush=True)
        return vhh, None
    transformation.apply(vhh)
    return vhh, rmsd


def _fold_cdr(vhh, lo, hi):
    """在 CDR 首残基位置插入 sentinel（seg_min=seg_max=CDR 原生长度），删除
    CDR 全部原子，并补齐 sentinel 与后邻残基 N 原子的肽键（对照旧模板
    C/N 双侧键接语义）。返回折叠后的数组。"""
    n_residues = hi - lo + 1
    # sentinel 插在 CDR 首残基第一个原子之前（insert_before=True 要求残基首原子）
    first_idx = int(np.flatnonzero(vhh.res_id == lo)[0])
    if str(vhh.atom_name[first_idx]) != 'N':
        raise ValueError(f'CDR {lo}-{hi} 首残基锚点应为残基首原子 N，'
                         f'实际 {vhh.atom_name[first_idx]}')
    vhh = insert_expandable_segment(vhh, seg_min=n_residues, seg_max=n_residues,
                                    atom_idx=first_idx, insert_before=True)
    # 插入使 CDR 及之后残基整体 +1，删除 [lo+1, hi+1]
    cdr_mask = (vhh.res_id >= lo + 1) & (vhh.res_id <= hi + 1)
    if len(set(np.asarray(vhh.res_id[cdr_mask]))) != n_residues:
        raise ValueError(f'CDR {lo}-{hi} 残基数异常')
    vhh = vhh[~cdr_mask]
    # 删除 CDR 后 sentinel 与后邻 N 原子的键被移除，需补回（键接语义见
    # expandable_segment._install_sentinel_bonds 与旧模板 sentinel 双侧键接）
    sentinel_idx = int(np.flatnonzero(vhh.res_id == lo)[0])
    after = np.unique(np.asarray(vhh.res_id)[np.asarray(vhh.res_id) > lo])
    if len(after):
        next_idx = int(np.flatnonzero(vhh.res_id == after[0])[0])
        if str(vhh.atom_name[next_idx]) != 'N':
            raise ValueError(f'后邻残基首原子应为 N，实际 {vhh.atom_name[next_idx]}')
        vhh.bonds.add_bond(sentinel_idx, next_idx, BondType.SINGLE)
    return vhh


def build_annotated_frame(vhh, cdr_bounds):
    """折叠 CDR -> 重编号 -> 条件构造，产出与旧模板 H 链逐字段一致的框架。

    条件构造对照旧模板 H 链黄金标准逐项断言：
    C_SEQ = 框架残基名（sentinel 自动 <M>）；C_IDX 全 True；
    C_CATH = 2.60.40.x；C_CRDGRP = 主干 N/CA/C/O 为 1、侧链与 sentinel 为 -1
    （convert_to_internal_coords + materialize_internal_coords 填充 C_INTCRD）；
    C_CRD 全为 generate（框架不固定全局位姿，与旧模板一致）。
    返回 (frame, segments)。
    """
    # 折叠 CDR：CDR3 -> CDR2 -> CDR1（C 端到 N 端，保证前部索引不受后部折叠影响）
    for (lo, hi) in reversed(cdr_bounds):
        vhh = _fold_cdr(vhh, lo, hi)
    # 移除库内部注解：旧模板不存在 _expseg_uid，否则组合阶段 Annotation mismatch
    remove_annotations(vhh, '_expseg_uid')
    if '_expseg_uid' in vhh.get_annotation_categories():
        raise AssertionError('_expseg_uid 注解移除失败')
    # 重编号 res_id / auth_seq_id 连续 1-based；链名统一为 H
    starts = get_residue_starts(vhh)
    for number, start in enumerate(starts, start=1):
        sid = int(vhh.res_id[start])
        mask = vhh.res_id == sid
        vhh.res_id[mask] = number
        vhh.auth_seq_id[mask] = number
    vhh.chain_id[:] = 'H'
    # 条件构造（技能 python-authoring.md：value-valued 条件经专用 helper/API 设置）
    segments = _segment_ranges(vhh)
    if len(segments) != 3:
        raise AssertionError(f'折叠后应有 3 个 sentinel，实际 {len(segments)}')
    sentinel_mask = np.zeros(len(vhh), dtype=bool)
    for item in segments:
        sentinel_mask |= vhh.res_id == item['sentinel_res_id']
    C_SEQ.set_annotation_from_ground_truth(vhh, ~sentinel_mask)
    C_IDX.set_annotation(vhh, np.ones(len(vhh), dtype=bool))
    C_HOT.set_annotation(vhh, np.zeros(len(vhh), dtype=bool))
    set_cath_condition(vhh, np.arange(len(vhh)), '2.60.40')
    C_CRD.set_annotation(vhh, C_CRD.default_annotation(vhh))
    # 技能 annotators-and-selections.md：主干选择要求有限坐标（sentinel 坐标为
    # nan，已由 ~sentinel_mask 排除；有限性过滤防御非标准样例的缺失原子）
    finite_coord = np.isfinite(vhh.coord).all(axis=1)
    backbone_mask = np.isin(vhh.atom_name, BACKBONE_ATOMS) & ~sentinel_mask & finite_coord
    convert_to_internal_coords(vhh, backbone_mask)
    materialize_internal_coords(vhh)
    # 断言：sentinel 值域（comp 名 n-n、seq <M>、CoordinateGroup -1、C_CATH 2.60.40.x）
    assert sentinel_mask.sum() == 3
    assert (C_CRDGRP.annotation(vhh, default='generate')[backbone_mask] == 1).all()
    assert (C_CRDGRP.annotation(vhh, default='generate')[~backbone_mask] == -1).all()
    assert (vhh.res_name[sentinel_mask] != '<M>').all()
    assert np.all(np.char.find(vhh.res_name[sentinel_mask].astype(str), '-') >= 0)
    # 组合前重建 id/entity/iid 注解并同步 index group（与组合管线同源，保证
    # 单帧 validate 与组合后 validate 语义一致）
    vhh = add_id_and_entity_annotations(vhh, overwrite=True)
    vhh = add_iid_annotations(vhh, overwrite=True)
    vhh.set_annotation('label_entity_id', (vhh.chain_entity + 1).astype(np.int32))
    sync_index_groups(vhh, preserve_manual_edits=True)
    _validate(vhh)
    return vhh, segments


# ---------------------------------------------------------------------------
# M6 组合与导出
# ---------------------------------------------------------------------------

def run_check_annotated_cif(path):
    """调用技能推荐的 check_annotated_cif.sh（pipeline validation + chemistry
    checks）。返回 {'returncode': int, 'errors': int, 'warnings': int, 'notes': int,
    'output': 摘要文本}；调用失败抛 RuntimeError。"""
    if not CHECK_CIF_SCRIPT.is_file():
        raise RuntimeError(f'check_annotated_cif.sh 不存在：{CHECK_CIF_SCRIPT}')
    env = dict(os.environ)
    env['RFPROTEINA_PYTHON'] = sys.executable
    try:
        completed = subprocess.run(
            [str(CHECK_CIF_SCRIPT), str(path), '--quiet'],
            capture_output=True, text=True, timeout=900, env=env)
    except subprocess.TimeoutExpired as exc:
        raise RuntimeError(f'check_annotated_cif.sh 超时（900s）：{path}') from exc
    output = (completed.stdout or '') + '\n' + (completed.stderr or '')
    errors = warnings = notes = None
    for line in output.splitlines():
        match = re.search(r'(\d+)\s+error\(s\),\s*(\d+)\s+warning\(s\),\s*(\d+)\s+note\(s\)', line)
        if match:
            errors, warnings, notes = (int(g) for g in match.groups())
    result = {'returncode': completed.returncode,
              'errors': errors if errors is not None else completed.returncode,
              'warnings': warnings, 'notes': notes, 'output': output.strip()[-800:]}
    return result


def _regression_compare(framework, group, new_path):
    """与旧实现输出做结构级等价回归对比（允许文件级 _entry.date/time 差异）。

    旧输出命名不一致：多数为 CD3__VHH_<框架>__<组>.cif，h-NbBCII10 无 VHH_ 前缀。
    返回 {'status': 'equivalent'|'differs'|'absent', 'old_file': str|None,
    'detail': str}；差异不阻断生成（输出已通过全部内部校验），仅记录告警。
    """
    if OLD_OUTPUTS_ROOT is None or not Path(OLD_OUTPUTS_ROOT).is_dir():
        return {'status': 'absent', 'old_file': None,
                'detail': '未配置旧实现输出目录，跳过回归对比'}
    for name in (f'CD3__{framework}__{group}.cif',
                 f'CD3__VHH_{framework}__{group}.cif'):
        old_path = OLD_OUTPUTS_ROOT / name
        if old_path.is_file():
            break
    else:
        return {'status': 'absent', 'old_file': None,
                'detail': '旧实现输出不存在，跳过回归对比'}
    try:
        old, _ = load_retry(old_path, ANNOTATED_CIF)
        new, _ = load_retry(new_path, ANNOTATED_CIF)
        _compare_structures(old, new)
        return {'status': 'equivalent', 'old_file': str(old_path),
                'detail': '原子身份/坐标/条件注解/键图一致（仅文件级时间戳除外）'}
    except Exception as exc:
        return {'status': 'differs', 'old_file': str(old_path),
                'detail': f'{type(exc).__name__}: {exc}'}


def combine_and_export(target, frame, framework, group, hotspot_details, spec,
                       out_dir, source_meta, sidecar_extra, overwrite=False):
    """按技能 combining 流程将抗原与框架合并导出为单个 annotated CIF。

    管线（照抄旧实现 main() 组合段 + 技能 check_annotated_cif.sh）：
    ensure_annotations 列并集 -> concatenate_atom_array_plus ->
    add_id_and_entity_annotations -> add_iid_annotations -> label_entity_id
    重建 -> sync_index_groups -> C_HOT -> 断言 -> _validate -> to_cif_file
    -> restore_author_numbering_and_precision ->
    validate_exported_entity_references -> reload 再校验 -> compare_structures
    -> check_annotated_cif.sh -> sha256。返回 (record, sidecar)。
    """
    name = f'CD3__{framework}__{group}'
    out_path = Path(out_dir) / f'{name}.cif'
    sidecar_path = Path(out_dir) / f'{name}.json'
    if out_path.exists() and not overwrite:
        raise FileExistsError(f'输出已存在且未指定 --overwrite：{out_path}')
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    arrays = [target.copy(), frame.copy()]
    # 技能 python-authoring.md：组合前验证链 ID 无碰撞（避免组合后链归属歧义）
    chain_collisions = set(np.asarray(target.chain_id)) & set(np.asarray(frame.chain_id))
    if chain_collisions:
        raise ValueError(f'组合输入存在链 ID 冲突：{sorted(chain_collisions)}')
    # 技能 python-authoring.md：concatenate 只保留各输入共有的注解列；
    # 先对所有输入补齐全部 condition/mask/expseg 列，防止条件注解消失。
    columns = {col for arr in arrays for col in arr.get_annotation_categories()
               if col.startswith(('condition_', 'mask_', 'annotation_expseg'))}
    for arr in arrays:
        ensure_annotations(arr, *sorted(columns))
    # 统一 lazy 注解物化状态：单侧物化的 lazy 标准注解（如框架 validate 时
    # 物化的 is_standard_aa/rna/dna）会导致 concatenate 的 Annotation mismatch；
    # 从物化侧删除，恢复两侧一致的未物化状态（与旧模板路径行为一致）。
    categories = [set(arr.get_annotation_categories()) for arr in arrays]
    common = set.intersection(*categories)
    for arr, cats in zip(arrays, categories):
        lazy_extras = sorted((cats - common) & set(ANNOTATOR_REGISTRY))
        if lazy_extras:
            remove_annotations(arr, *lazy_extras)
    aa = concatenate_atom_array_plus(arrays)
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)
    # 源 CIF 实体 ID 来自不同输入文件；用合并结构的新实体重建导出 ID
    aa.set_annotation('label_entity_id', (aa.chain_entity + 1).astype(np.int32))
    sync_index_groups(aa, preserve_manual_edits=True)
    hot = np.zeros(len(aa), dtype=bool)
    for patch in spec['groups'][group]:
        for item in hotspot_details[patch]:
            hot |= ((aa.chain_id == item['chain'])
                    & (_auth_numbers(aa) == item['auth_res_id'])
                    & (aa.atom_name == item['atom']))
    C_HOT.set_annotation(aa, hot)
    tgt = np.isin(aa.chain_id, FIXED_TARGET_CHAINS)
    h = aa.chain_id == 'H'
    assert C_CRD.mask(aa, default='generate')[tgt].all(), '目标链 C_CRD 未全固定'
    assert C_SEQ.mask(aa, default='generate')[tgt].all(), '目标链 C_SEQ 未全固定'
    assert not C_CRD.mask(aa, default='generate')[h].any(), '框架链不应固定全局坐标'
    # 模板路径 frame 初始不含 condition_index_1_residue（由上方 ensure_annotations
    # 补齐到合并用副本），比较须以补齐后的框架副本 arrays[1] 为准
    _compare_structures(arrays[1], aa[h], excluded_conditions=(C_IDXGRP.full_name,))
    _compare_values(target.coord, aa[tgt].coord, 'Target coordinates after combination')
    _validate(aa)
    aa.set_annotation('original_auth_seq_id', aa.auth_seq_id.copy())
    to_cif_file(aa, str(out_path), id=name, author='CD3 VHH design input preparation',
                save_standard_annotations=True, chain_disambiguation='chain_iid',
                extra_fields=['original_auth_seq_id'])
    _restore_author_numbering_and_precision(out_path, aa)
    _validate_exported_entity_references(out_path)
    reloaded, _ = load_retry(out_path, ANNOTATED_CIF)
    _validate(reloaded)
    _compare_structures(aa, reloaded)
    # 技能 validation.md：技能脚本验证（pipeline validation + chemistry checks）
    check_result = run_check_annotated_cif(out_path)
    if check_result['errors'] != 0 or check_result['returncode'] != 0:
        raise ValueError(f'check_annotated_cif.sh 未通过：{check_result["output"][-400:]}')
    # 回归对比（测试计划第 3 条）：与旧实现输出做结构级等价比对并记录到报告
    regression = _regression_compare(framework, group, out_path)
    if regression['status'] == 'differs':
        print(f'  警告：与旧实现输出回归对比差异：{regression["detail"]}', flush=True)
    resource_sha256 = sha256(out_path)
    segments = _segment_ranges(aa)
    record = {'name': name, 'file': out_path.name, 'sha256': resource_sha256,
              'framework': framework, 'group': group, 'status': 'generated',
              'hotspot_patches': spec['groups'][group],
              'source': source_meta, 'cdr_ranges': segments,
              'target_atoms_absolute_fixed': int(tgt.sum()),
              'framework_backbone_atoms_internal_fixed':
                  int(C_INTCRD.mask(aa, default='generate')[h].sum()),
              'framework_sequence_fixed_residues':
                  int(len(np.unique(aa.res_id[h & C_SEQ.mask(aa, default='generate')]))),
              'hotspot_atoms': int(hot.sum()),
              'pre_save_validation': 'passed',
              'post_reload_validation': 'passed',
              'exported_entity_sequence_references': 'passed',
              'atom_identity_bonds_charge_segments_conditions_roundtrip': 'passed',
              'check_annotated_cif': {'script': str(CHECK_CIF_SCRIPT),
                                      'returncode': check_result['returncode'],
                                      'errors': check_result['errors'],
                                      'warnings': check_result['warnings'],
                                      'notes': check_result['notes']},
              'regression_compare': regression,
              'condition_summary': summarize_conditions(aa)}
    sidecar = {'resource_filename': out_path.name,
               'resource_sha256': resource_sha256,
               'source': source_meta,
               'fixed_target_chains': list(FIXED_TARGET_CHAINS),
               'framework_ranges': [item for item in segments],
               'hotspot_atoms': int(hot.sum()),
               'parse_presets': {'antigen': 'DISTILLATION',
                                 'framework': source_meta.get('parse_preset', 'ANNOTATED_CIF')},
               'versions': {pkg: importlib.metadata.version(pkg)
                            for pkg in ['rfd4-proteina', 'atomworks', 'biotite', 'torch']},
               'pre_save_validation': 'passed',
               'post_reload_validation': 'passed',
               'exported_entity_sequence_references': 'passed',
               'atom_identity_bonds_charge_segments_conditions_roundtrip': 'passed',
               'check_annotated_cif': record['check_annotated_cif'],
               'regression_compare': regression}
    sidecar.update(sidecar_extra)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    sidecar_path.write_text(json.dumps(sidecar, indent=2, ensure_ascii=False))
    return record, sidecar


# ---------------------------------------------------------------------------
# M7 报告与摘要
# ---------------------------------------------------------------------------

def output_paths(out_root, framework, group):
    """返回 (输出目录, CIF 路径, sidecar JSON 路径)；目录/文件均镜像框架目录名。"""
    name = f'CD3__{framework}__{group}'
    out_dir = Path(out_root) / framework
    return out_dir, out_dir / f'{name}.cif', out_dir / f'{name}.json'


def completion_state(out_root, framework, group):
    """按 CIF+sidecar+sha256 判定单个框架在指定 group 下的完成状态。

    返回 (state, detail, sidecar)：
    - pending：CIF 与 sidecar 均不存在；
    - incomplete：只存在一侧、JSON 无法解析、resource_filename 不匹配或
      resource_sha256 != sha256(CIF)（半成品需重新生成覆盖）；
    - done：CIF+sidecar 齐全且全部校验通过（sidecar 为解析后的 dict）。
    """
    _, cif_path, sidecar_path = output_paths(out_root, framework, group)
    has_cif = cif_path.is_file()
    has_sidecar = sidecar_path.is_file()
    if not has_cif and not has_sidecar:
        return 'pending', '尚未生成', None
    if not has_cif:
        return 'incomplete', 'sidecar 存在但缺少 CIF', None
    if not has_sidecar:
        return 'incomplete', 'CIF 存在但缺少 sidecar JSON', None
    try:
        sidecar = json.loads(sidecar_path.read_text())
    except Exception as exc:
        return 'incomplete', f'sidecar JSON 无法解析：{exc}', None
    if not isinstance(sidecar, dict):
        return 'incomplete', 'sidecar JSON 顶层不是对象', None
    if sidecar.get('resource_filename') != cif_path.name:
        return 'incomplete', (
            f"sidecar resource_filename 不匹配：{sidecar.get('resource_filename')!r}"), None
    actual = sha256(cif_path)
    if sidecar.get('resource_sha256') != actual:
        return 'incomplete', 'CIF sha256 与 sidecar resource_sha256 不一致', None
    return 'done', '已完成（CIF+sidecar 齐全且 sha256 一致）', sidecar


def record_from_sidecar(framework, group, spec, sidecar, cif_path):
    """从 sidecar 重建已完成项的 validation_report record（不解析 CIF）。"""
    name = f'CD3__{framework}__{group}'
    return {
        'name': name,
        'file': cif_path.name,
        'sha256': sidecar.get('resource_sha256'),
        'framework': framework,
        'group': group,
        'status': 'already_done',
        'hotspot_patches': spec['groups'][group],
        'source': sidecar.get('source'),
        'cdr_ranges': sidecar.get('framework_ranges'),
        'hotspot_atoms': sidecar.get('hotspot_atoms'),
        'pre_save_validation': sidecar.get('pre_save_validation'),
        'post_reload_validation': sidecar.get('post_reload_validation'),
        'exported_entity_sequence_references':
            sidecar.get('exported_entity_sequence_references'),
        'atom_identity_bonds_charge_segments_conditions_roundtrip':
            sidecar.get('atom_identity_bonds_charge_segments_conditions_roundtrip'),
        'check_annotated_cif': sidecar.get('check_annotated_cif'),
        'regression_compare': sidecar.get('regression_compare'),
    }


def _write_json_atomic(path, payload):
    """原子写 JSON（先写 .tmp 再 os.replace），避免中断产生截断文件。"""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(payload, indent=2, ensure_ascii=False))
    os.replace(tmp, path)


def _read_existing_report(path):
    """读取已有 validation_report.json；不存在或损坏时返回空 dict。"""
    path = Path(path)
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text())
    except Exception:
        return {}
    return data if isinstance(data, dict) else {}


class Summary:
    """运行摘要：逐框架新生成/已完成跳过/失败跳过记录与原因。"""

    def __init__(self):
        self.selected = []
        self.passed = []
        self.already_done = []
        self.skipped = []  # {'framework', 'reason'}

    def record(self, framework, ok, reason=''):
        if ok:
            self.passed.append(framework)
        else:
            self.skipped.append({'framework': framework, 'reason': reason})

    def record_already_done(self, framework):
        self.already_done.append(framework)

    def to_dict(self):
        return {'selected': list(self.selected), 'passed': list(self.passed),
                'already_done': list(self.already_done),
                'skipped': list(self.skipped),
                'ok': len(self.skipped) == 0}


def write_group_report(out_dir, spec, antigen_meta, hotspot_details, records, summary,
                       frameworks_selected):
    """组级 validation_report.json（与已有报告按 record name 合并，丢弃过期 skipped）。"""
    out_dir = Path(out_dir)
    report_path = out_dir / 'validation_report.json'
    old = _read_existing_report(report_path)
    old_inputs = {}
    for record in old.get('inputs', []):
        if isinstance(record, dict) and record.get('name'):
            old_inputs[record['name']] = record
    merged = dict(old_inputs)
    for record in records:
        name = record['name']
        previous = old_inputs.get(name)
        if (record.get('status') == 'already_done' and previous is not None
                and previous.get('sha256') == record.get('sha256')):
            # 旧记录可能含派生统计字段，保留其全字段仅刷新状态
            merged[name] = dict(previous, status='already_done')
        else:
            merged[name] = record
    inputs = sorted(merged.values(), key=lambda r: str(r.get('framework') or r.get('name')))
    selected_set = set(frameworks_selected)
    kept_skipped = [
        item for item in old.get('skipped', [])
        if isinstance(item, dict) and item.get('framework') not in selected_set
    ]
    skipped = kept_skipped + list(summary.skipped)
    assembly = antigen_meta.get('assembly') if antigen_meta else None
    if assembly is None:
        assembly = old.get('source_assembly')
    report = {'spec': spec,
              'source_antigen': antigen_meta['path'],
              'source_antigen_sha256': antigen_meta['sha256'],
              'source_assembly': assembly,
              'source_vhh_directory': str(VHH_ROOT),
              'vhh_source_enforced': True,
              'frameworks_selected': frameworks_selected,
              'parse_presets': {'antigen': 'DISTILLATION', 'frameworks': 'ANNOTATED_CIF'},
              'versions': {pkg: importlib.metadata.version(pkg)
                           for pkg in ['rfd4-proteina', 'atomworks', 'biotite', 'torch']},
              'hotspot_details': hotspot_details if hotspot_details is not None
                  else old.get('hotspot_details', {}),
              'inputs': inputs,
              'skipped': skipped,
              'generation_performed': False,
              'pipeline_validation_scope':
                  'One fixed-seed length realization per input; no GPU generation.'}
    _write_json_atomic(report_path, report)


def write_root_summary(group_reports):
    """根级 prepare_summary.json + 控制台摘要。"""
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    _write_json_atomic(OUT_ROOT / 'prepare_summary.json', group_reports)
    print('\n=== 生成摘要 ===')
    total_pass = total_done = total_skip = 0
    for group, report in group_reports.items():
        n_done = len(report.get('already_done', []))
        total_pass += len(report['passed'])
        total_done += n_done
        total_skip += len(report['skipped'])
        print(f'{group}: 新生成 {len(report["passed"])}，已完成跳过 {n_done}，'
              f'失败/跳过 {len(report["skipped"])}，选择 {len(report["selected"])}')
        for item in report['skipped']:
            print(f'  SKIP {item["framework"]}: {item["reason"]}')
    print(f'共处理 {total_pass + total_done + total_skip} 项：新生成 {total_pass}，'
          f'已完成跳过 {total_done}，失败/跳过 {total_skip}')
    return total_skip == 0


# ---------------------------------------------------------------------------
# M8 main() 主流程
# ---------------------------------------------------------------------------

def _source_meta(path, reason, converted_from, preset):
    return {'path': str(path), 'sha256': sha256(path), 'selection_reason': reason,
            'converted_from': converted_from, 'parse_preset': preset}


def _load_frame(framework, fw_dir):
    """加载框架（旧模板路径或新样例路径），返回
    (frame, segments, meta) 或抛异常。frame 为构建好的 H 链框架。"""
    source_path, reason, converted_from = choose_structure_file(fw_dir, framework)
    if source_path is None:
        raise RuntimeError(reason)
    # parse preset 说明：技能表格将「未注解的干净结构」对应 DISTILLATION；此处
    # 新样例路径统一用 ANNOTATED_CIF 以与旧模板路径共用同一 preset——该 preset
    # 保留样例中可能已有的标准注解并注册 rfproteina 条件列，且新样例路径
    # 随后完全重建条件构造，残留注解不会泄漏到最终输出。
    source_meta = _source_meta(source_path, reason, converted_from, 'ANNOTATED_CIF')
    sample, assembly = load_retry(source_path, ANNOTATED_CIF)
    if len(sample) == 0:
        raise RuntimeError('结构解析为空')
    source_meta['assembly'] = assembly
    # 判定路径：存在含 sentinel 的 H 链 -> 旧模板路径；否则 -> 新样例路径
    has_template = False
    if 'H' in set(sample.chain_id):
        h_chain = sample[sample.chain_id == 'H']
        if any(col.startswith('annotation_expseg') for col in h_chain.get_annotation_categories()):
            mn = h_chain.get_annotation('annotation_expsegmin_1_residue')
            has_template = (mn >= 0).any()
    if has_template:
        # 旧模板路径：直接取 H 链（已折叠、已条件构造，与旧实现一致）
        frame = sample[sample.chain_id == 'H'].copy()
        if C_CRD.mask(frame, default='generate').any():
            raise RuntimeError('模板固定了 VHH 全局位姿，拒绝静默使用')
        segments = _segment_ranges(frame)
        if len(segments) != 3:
            raise RuntimeError(f'模板应有 3 个折叠 CDR sentinel，实际 {len(segments)}')
        _, framework_seq = _residue_sequence(frame[~frame.hetero])
        source_meta['path_kind'] = 'annotated_template'
        extra = {'framework_sequences': {'framework_sequence': framework_seq,
                                         'cdr_sequences': None},
                 'default_cdr_lengths': None, 'reference_alignment_ca_rmsd_A': None}
        return frame, segments, source_meta, extra
    # 新样例路径：VHH 链识别 -> 叠加 -> CDR 定位 -> 折叠 -> 条件构造
    vhh_chain = detect_vhh_chain(sample)
    if vhh_chain is None:
        raise RuntimeError('未找到 100~140 残基的 VHH 候选链')
    vhh = sample[sample.chain_id == vhh_chain].copy()
    _, sequence = _residue_sequence(vhh)
    cdrs, method = number_cdrs(sequence)
    cdr_sequences = [sequence[lo - 1:hi] for lo, hi in cdrs]
    cdr_lengths = [hi - lo + 1 for lo, hi in cdrs]
    # 姿态叠加（抗原只解析一次，由调用方传入）
    antigen = _GLOBAL_STATE['target']
    vhh, rmsd = place_vhh_onto_antigen(sample, vhh, antigen)
    frame, segments = build_annotated_frame(vhh, cdrs)
    _, framework_seq = _residue_sequence(frame[~frame.hetero])
    source_meta['path_kind'] = 'complex_sample'
    source_meta['vhh_chain'] = vhh_chain
    source_meta['cdr_numbering_method'] = method
    extra = {'framework_sequences': {'framework_sequence': framework_seq,
                                     'cdr_sequences': cdr_sequences},
             'default_cdr_lengths': cdr_lengths,
             'reference_alignment_ca_rmsd_A': rmsd}
    return frame, segments, source_meta, extra


_GLOBAL_STATE = {}  # 抗原 target/元数据与 hotspot_details 缓存（延迟解析）


def _ensure_target(antigen_path, spec):
    """延迟准备抗原 target（SASA 只算一次）；仅在有框架需要生成时调用。"""
    if 'target' not in _GLOBAL_STATE:
        target, assembly, hotspot_details = _prepare_target_old(antigen_path, spec)
        _GLOBAL_STATE['target'] = target
        _GLOBAL_STATE['antigen_meta'] = {
            'path': str(antigen_path), 'sha256': sha256(antigen_path), 'assembly': assembly}
        _GLOBAL_STATE['hotspot_details'] = hotspot_details
    return _GLOBAL_STATE['target']


def process_group(frameworks, group, spec, antigen_path, frame_cache, overwrite):
    """对一组框架增量生成指定 group（P12/P123）的输入。返回 (Summary, records)。

    先按 completion_state 判定每个框架状态：
    - done（且未 --overwrite）：记 already_done 并从 sidecar 重建 record，跳过生成；
    - incomplete：告警并重新生成覆盖；
    - pending（或 --overwrite）：正常生成。
    """
    summary = Summary()
    summary.selected = list(frameworks)
    out_root = OUT_ROOT / group
    records = []
    for i, framework in enumerate(frameworks, start=1):
        state, detail, sidecar = completion_state(out_root, framework, group)
        if state == 'done' and not overwrite:
            _, cif_path, _ = output_paths(out_root, framework, group)
            record = record_from_sidecar(framework, group, spec, sidecar, cif_path)
            records.append(record)
            summary.record_already_done(framework)
            print(f'[{i}/{len(frameworks)}] {framework} ({group})：已完成，跳过'
                  f'（{cif_path.name}）', flush=True)
            continue
        suffix = '（半成品，将重新生成覆盖）' if state == 'incomplete' and not overwrite else ''
        print(f'[{i}/{len(frameworks)}] 框架 {framework} ({group}){suffix}', flush=True)
        if state == 'incomplete' and not overwrite:
            print(f'  警告：{detail}；将重新生成覆盖', flush=True)
        try:
            target = _ensure_target(antigen_path, spec)
            hotspot_details = _GLOBAL_STATE['hotspot_details']
            if framework not in frame_cache:
                frame_cache[framework] = _load_frame(framework, VHH_ROOT / framework)
            frame, segments, source_meta, extra = frame_cache[framework]
            sidecar_extra = dict(extra)
            record, sidecar = combine_and_export(
                target, frame, framework, group, hotspot_details, spec,
                out_root / framework, source_meta, sidecar_extra,
                overwrite=overwrite or state == 'incomplete')
            records.append(record)
            summary.record(framework, True)
            print(f'  PASS {record["name"]}: 固定目标原子 {record["target_atoms_absolute_fixed"]},'
                  f' hotspot 原子 {record["hotspot_atoms"]}，'
                  f'check_annotated_cif errors={record["check_annotated_cif"]["errors"]}',
                  flush=True)
        except Exception as exc:
            summary.record(framework, False, f'{type(exc).__name__}: {exc}')
            print(f'  SKIP {framework}: {type(exc).__name__}: {exc}', flush=True)
    return summary, records


def main():
    global VHH_ROOT, OUT_ROOT, CHECK_CIF_SCRIPT, OLD_OUTPUTS_ROOT
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--vhh-root', type=Path, default=VHH_ROOT, help='VHH 框架根目录')
    parser.add_argument('--antigen', type=Path, default=ANTIGEN_PATH, help='CD3 抗原 CIF')
    parser.add_argument('--spec', type=Path, default=SPEC_PATH, help='design_spec.json 路径')
    parser.add_argument('--out-root', type=Path, default=OUT_ROOT, help='输出根目录')
    parser.add_argument('--check-script', type=Path, default=CHECK_CIF_SCRIPT,
                        help='check_annotated_cif.sh 路径')
    parser.add_argument('--regression-root', type=Path, default=None,
                        help='旧实现输出目录（可选，仅用于回归对比记录）')
    parser.add_argument('--p12', help='P12 框架选择（逗号分隔：all/pending/编号/目录名），缺省交互')
    parser.add_argument('--p123', help='P123 框架选择（逗号分隔：all/pending/编号/目录名），缺省交互')
    parser.add_argument('--overwrite', action='store_true',
                        help='覆盖已存在的输出（强制重做已完成项）')
    args = parser.parse_args()

    VHH_ROOT = Path(args.vhh_root).expanduser().resolve()
    OUT_ROOT = Path(args.out_root).expanduser().resolve()
    CHECK_CIF_SCRIPT = Path(args.check_script).expanduser().resolve()
    OLD_OUTPUTS_ROOT = (Path(args.regression_root).expanduser().resolve()
                        if args.regression_root is not None else None)
    antigen_path = Path(args.antigen).expanduser().resolve()
    spec_path = Path(args.spec).expanduser().resolve()

    spec = json.loads(spec_path.read_text())
    if not isinstance(spec, dict) or not all(
            key in spec for key in ('groups', 'target_bounds_auth', 'hotspot_atoms_auth')):
        raise ValueError(f'design_spec 缺少必要字段（groups/target_bounds_auth/'
                         f'hotspot_atoms_auth）：{spec_path}')
    frameworks = discover_frameworks(VHH_ROOT)
    names = list(frameworks)
    print(f'发现 {len(names)} 个框架目录：{", ".join(names)}', flush=True)
    # 抗原 target 延迟到确有待生成项时再解析（全部已完成则不解析、不算 SASA）

    frame_cache = {}  # 框架构建结果缓存：P12/P123 两个阶段共享
    group_reports = {}
    all_ok = True
    for group, cli_value in (('P12', args.p12), ('P123', args.p123)):
        print(f'\n===== 第 {["一", "二"][["P12", "P123"].index(group)]} 步：{group} =====')
        states = {name: completion_state(OUT_ROOT / group, name, group)[0] for name in names}
        pending_names = [name for name in names if states[name] != 'done']
        counts = {state: sum(1 for value in states.values() if value == state)
                  for state in ('done', 'pending', 'incomplete')}
        print(f'  {group} 完成状态：已完成 {counts["done"]}，待生成 {counts["pending"]}，'
              f'半成品 {counts["incomplete"]}', flush=True)
        selected = select_frameworks(names, group, cli_value, states=states,
                                     pending_names=pending_names)
        print(f'  {group} 选择：{", ".join(selected)}')
        summary, records = process_group(selected, group, spec, antigen_path, frame_cache,
                                         args.overwrite)
        antigen_meta = _GLOBAL_STATE.get('antigen_meta')
        if antigen_meta is None:
            antigen_meta = {'path': str(antigen_path), 'sha256': sha256(antigen_path),
                            'assembly': None}
        write_group_report(OUT_ROOT / group, spec, antigen_meta,
                           _GLOBAL_STATE.get('hotspot_details'), records, summary, selected)
        group_reports[group] = summary.to_dict()
        all_ok &= summary.to_dict()['ok']
    all_ok &= write_root_summary(group_reports)
    print('全部成功。' if all_ok else '存在跳过/失败项，请检查摘要。')
    raise SystemExit(0 if all_ok else 1)


if __name__ == '__main__':
    main()
