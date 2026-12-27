"""annotated CIF 读写与校验辅助函数（原从 CD3_VHH_8_inputs/prepare_inputs.py 复用，现已内联）。

模块提供 9 个纯结构/IO 辅助函数，供 prepare_inputs.py 调用：

    load / prepare_target / segment_ranges / validate / compare_structures /
    restore_author_numbering_and_precision / validate_exported_entity_references /
    auth_numbers / compare_values

本模块不读写全局状态、不读环境变量、不打印；失败统一抛 ValueError / RuntimeError。
"""
from __future__ import annotations

import re
from collections import defaultdict

import biotite.structure as bs
import gemmi
import numpy as np
from atomworks.io import parse
from atomworks.io.utils.annotator import ensure_annotations
from atomworks.io.utils.atom_array_plus import as_atom_array_plus
from atomworks.io.utils.io_utils import read_any
from atomworks.ml.conditions import C_CRD, C_IDX, C_SEQ

# 必须先导入 rfproteina.conditions 注册条件类，否则解析 annotated CIF 会静默丢弃条件列
import rfproteina.conditions  # noqa: F401
from rfproteina.conditions import C_CRDGRP, C_HOT
from rfproteina.conditions_reporting import (
    check_index_group_molecule_consistency,
    check_index_group_res_id_gaps,
    run_pipeline_validation,
)
from rfproteina.transforms.utils.conditioning_utils import set_absolute_coordinate_conditioning
from rfproteina.utils.parse_presets import DISTILLATION

# 条件/掩码注解类别前缀（compare_structures 仅比对这些类别）
_COMPARE_PREFIXES = ('condition_', 'mask_', 'annotation_expseg')
# 原子身份比较字段（AtomArray 内建属性）
_IDENTITY_FIELDS = ('chain_id', 'res_id', 'res_name', 'atom_name', 'hetero')
# 条件类别规范化：去掉 _1_atom / _1_residue / _1_token 后缀
_CONDITION_SUFFIX_RE = re.compile(r'_1_(?:atom|residue|token)$')


# ---------------------------------------------------------------------------
# 解析与抗原 target 准备
# ---------------------------------------------------------------------------

def load(path, preset):
    """解析结构文件，返回 (AtomArrayPlus, assembly_id)。

    使用 atomworks.io.parse + 指定 ParseConfig preset；优先取 ``assemblies``
    的首个装配体（黄金 sidecar 记录 ``assembly == "1"``），无装配体时回退
    ``asym_unit``；多模型堆叠取首个模型。
    """
    parsed = parse(str(path), config=preset)
    assemblies = parsed.get('assemblies') or {}
    if assemblies:
        assembly_id = next(iter(assemblies))
        value = assemblies[assembly_id]
    else:
        assembly_id = '1'
        value = parsed['asym_unit']
    if isinstance(value, (list, tuple)) or hasattr(value, 'stack_depth'):
        value = value[0]
    return as_atom_array_plus(value), str(assembly_id)


def prepare_target(antigen_path, spec):
    """载入 CD3 抗原并按 spec 构造全原子绝对坐标固定的 target 数组。

    处理步骤：
    1. 用 DISTILLATION preset 载入抗原 CIF；
    2. 按 spec['target_bounds_auth'] 以 auth_seq_id 截取每条链（缺链报错）；
       保留 auth_seq_id 原编号，每链 res_id 重排为连续 1..N（当前抗原
       CIF 已经是该编号，属恒等变换）；
    3. C_SEQ 全固定（ground truth 残基名）、C_IDX 全 True、C_HOT 全 False、
       set_absolute_coordinate_conditioning 全原子激活（C_CRD 写入坐标、
       C_CRDGRP 由默认推断落为 0=绝对坐标组）；
    4. 按 spec['hotspot_atoms_auth'] 计算 hotspot_details（含 biotite SASA）。

    返回 (target, assembly, hotspot_details)。
    """
    array, assembly = load(antigen_path, DISTILLATION)
    bounds = spec.get('target_bounds_auth')
    if not isinstance(bounds, dict) or not bounds:
        raise ValueError(f'design_spec 缺少 target_bounds_auth：{antigen_path}')
    keep = np.zeros(len(array), dtype=bool)
    auth_seq_id = np.asarray(array.auth_seq_id).astype(int)
    chain_ids = np.asarray(array.chain_id)
    for chain, interval in bounds.items():
        lo, hi = int(interval[0]), int(interval[1])
        chain_mask = chain_ids == chain
        if not chain_mask.any():
            raise ValueError(f'抗原缺少目标链 {chain}：{antigen_path}')
        keep |= chain_mask & (auth_seq_id >= lo) & (auth_seq_id <= hi)
    target = array[keep].copy()
    if len(target) == 0:
        raise ValueError(f'按 target_bounds_auth 截取后抗原为空：{antigen_path}')
    # 每链 res_id 重排为连续 1..N（auth_seq_id 保持作者原始编号）
    for chain, interval in bounds.items():
        mask = np.asarray(target.chain_id) == chain
        if not mask.any():
            raise ValueError(
                f'抗原链 {chain} 在 auth 区间 {interval} 内无原子：{antigen_path}')
        sub = target[mask]
        starts = bs.get_residue_starts(sub, add_exclusive_stop=True)
        ids = np.empty(len(sub), dtype=target.res_id.dtype)
        for i in range(len(starts) - 1):
            ids[starts[i]:starts[i + 1]] = i + 1
        target.res_id[mask] = ids
    n = len(target)
    C_SEQ.set_annotation_from_ground_truth(target, np.ones(n, dtype=bool))
    C_IDX.set_annotation(target, np.ones(n, dtype=bool))
    C_HOT.set_annotation(target, np.zeros(n, dtype=bool))
    set_absolute_coordinate_conditioning(target, np.arange(n), True)

    hotspot_details = {}
    atom_sasa = None
    for patch, atoms in spec.get('hotspot_atoms_auth', {}).items():
        entries = []
        for chain, auth_res_id, res_name, atom_name in atoms:
            auth_res_id = int(auth_res_id)
            mask = ((np.asarray(target.chain_id) == chain)
                    & (np.asarray(target.auth_seq_id).astype(int) == auth_res_id)
                    & (np.asarray(target.res_name).astype(str) == res_name)
                    & (np.asarray(target.atom_name).astype(str) == atom_name))
            hits = np.flatnonzero(mask)
            if len(hits) != 1:
                raise ValueError(
                    f'hotspot {patch} 原子 {chain}:{auth_res_id} {res_name} {atom_name} '
                    f'在 antigen target 中匹配到 {len(hits)} 个原子（应恰好 1 个）：{antigen_path}')
            idx = int(hits[0])
            if atom_sasa is None:
                atom_sasa = np.asarray(bs.sasa(target), dtype=np.float64)
            entries.append({
                'chain': chain,
                'auth_res_id': auth_res_id,
                'model_res_id': int(target.res_id[idx]),
                'residue': res_name,
                'atom': atom_name,
                'atom_sasa_A2': float(atom_sasa[idx]),
                'coord_A': [float(v) for v in target.coord[idx]],
            })
        hotspot_details[patch] = entries
    return target, assembly, hotspot_details


# ---------------------------------------------------------------------------
# 片段/条件查询与校验
# ---------------------------------------------------------------------------

def segment_ranges(aa):
    """返回 expandable segment sentinel 列表（按 sentinel_res_id 升序）。

    每项为 {'sentinel_res_id': int, 'min': int, 'max': int}，对应黄金
    sidecar ``framework_ranges`` 格式。
    """
    ensure_annotations(aa, 'annotation_expsegmin_1_residue', 'annotation_expsegmax_1_residue')
    mins = np.asarray(aa.get_annotation('annotation_expsegmin_1_residue'))
    maxs = np.asarray(aa.get_annotation('annotation_expsegmax_1_residue'))
    result = []
    for start in bs.get_residue_starts(aa):
        mn = int(mins[start])
        if mn < 0:
            continue
        result.append({
            'sentinel_res_id': int(aa.res_id[start]),
            'min': mn,
            'max': int(maxs[start]),
        })
    result.sort(key=lambda item: item['sentinel_res_id'])
    return result


def auth_numbers(aa):
    """返回逐原子作者残基编号（int 数组）：优先 original_auth_seq_id，否则 auth_seq_id。"""
    categories = aa.get_annotation_categories()
    if 'original_auth_seq_id' in categories:
        values = aa.get_annotation('original_auth_seq_id')
    else:
        values = aa.auth_seq_id
    return np.asarray(values).astype(int)


def validate(aa):
    """执行技能 validation.md 的三项输入校验，任何 violation 抛 ValueError。"""
    checks = (
        run_pipeline_validation,
        check_index_group_res_id_gaps,
        check_index_group_molecule_consistency,
    )
    violations = [message for check in checks for message in check(aa)]
    if violations:
        raise ValueError('Annotated CIF validation failed:\n' + '\n'.join(violations))


def compare_values(a, b, label):
    """比较两个数值数组（NaN 视为相等），不一致抛 ValueError。"""
    a = np.asarray(a)
    b = np.asarray(b)
    if a.shape != b.shape:
        raise ValueError(f'{label} 形状不一致：{a.shape} != {b.shape}')
    if not np.allclose(a, b, rtol=0, atol=1e-5, equal_nan=True):
        if a.size:
            diff = np.nanmax(np.abs(a.astype(np.float64) - b.astype(np.float64)))
        else:
            diff = 0.0
        raise ValueError(f'{label} 数值不一致：最大绝对差 {diff}')


# ---------------------------------------------------------------------------
# 结构级比较
# ---------------------------------------------------------------------------

def _elementwise_equal(a, b):
    """逐元素相等掩码（支持 NaN 相等与字符串化比较）。"""
    a = np.asarray(a)
    b = np.asarray(b)
    if a.dtype.kind in 'fc' or b.dtype.kind in 'fc':
        a = a.astype(np.float64, copy=False)
        b = b.astype(np.float64, copy=False)
        return (a == b) | (np.isnan(a) & np.isnan(b))
    if a.dtype.kind in 'USO' or b.dtype.kind in 'USO':
        return a.astype(str) == b.astype(str)
    return a == b


def _condition_base(category):
    return _CONDITION_SUFFIX_RE.sub('', str(category))


def _is_excluded(category, excluded_conditions):
    base = _condition_base(category)
    for item in excluded_conditions:
        item = str(item)
        if category == item or base == _condition_base(item) or category.startswith(item):
            return True
    return False


def _bond_pairs(aa):
    """把 BondList 转为无向索引对集合；无 bonds 信息时返回 None。"""
    bonds = getattr(aa, 'bonds', None)
    if bonds is None:
        return None
    try:
        array = np.asarray(bonds.as_array())
    except Exception:
        return None
    if array.size == 0:
        return set()
    first = np.minimum(array[:, 0].astype(int), array[:, 1].astype(int))
    second = np.maximum(array[:, 0].astype(int), array[:, 1].astype(int))
    return set(zip(first.tolist(), second.tolist()))


def compare_structures(expected, actual, excluded_conditions=()):
    """比较两个 AtomArray 的原子身份、坐标、键图与条件/掩码注解。

    仅比对 identity（chain_id/res_id/res_name/atom_name/hetero，以及两侧都
    存在时的 chain_iid）、坐标（NaN 视为相等，atol=1e-5）、键图无向索引对，
    以及以 condition_/mask_/annotation_expseg 开头的注解列（排除
    excluded_conditions 指定的类别，如 C_IDXGRP.full_name）。差异抛 ValueError。
    """
    n_exp, n_act = len(expected), len(actual)
    if n_exp != n_act:
        raise ValueError(f'结构长度不一致：expected={n_exp} actual={n_act}')

    details = []
    for field in _IDENTITY_FIELDS:
        a = np.asarray(getattr(expected, field))
        b = np.asarray(getattr(actual, field))
        eq = _elementwise_equal(a, b)
        if not eq.all():
            count = int((~eq).sum())
            idx = int(np.flatnonzero(~eq)[0])
            details.append(f'{field} 不一致（{count} 个原子，首个 idx={idx}: {a[idx]!r} != {b[idx]!r}）')
    cats_exp = set(expected.get_annotation_categories())
    cats_act = set(actual.get_annotation_categories())
    if 'chain_iid' in cats_exp and 'chain_iid' in cats_act:
        a = np.asarray(expected.get_annotation('chain_iid'))
        b = np.asarray(actual.get_annotation('chain_iid'))
        eq = _elementwise_equal(a, b)
        if not eq.all():
            count = int((~eq).sum())
            idx = int(np.flatnonzero(~eq)[0])
            details.append(f'chain_iid 不一致（{count} 个原子，首个 idx={idx}: {a[idx]!r} != {b[idx]!r}）')
    if details:
        raise ValueError('结构原子身份不一致：' + '；'.join(details))

    exp_coord = np.asarray(expected.coord, dtype=np.float64)
    act_coord = np.asarray(actual.coord, dtype=np.float64)
    if not np.allclose(exp_coord, act_coord, rtol=0, atol=1e-5, equal_nan=True):
        bad = ~(np.all(np.abs(exp_coord - act_coord) <= 1e-5, axis=1)
                | (np.isnan(exp_coord).all(axis=1) & np.isnan(act_coord).all(axis=1)))
        idx = int(np.flatnonzero(bad)[0]) if bad.any() else -1
        raise ValueError(f'结构坐标不一致：{int(bad.sum())} 个原子超出容差，首个 idx={idx}')

    exp_bonds = _bond_pairs(expected)
    act_bonds = _bond_pairs(actual)
    if exp_bonds is not None and act_bonds is not None and exp_bonds != act_bonds:
        raise ValueError(
            f'键图不一致：expected {len(exp_bonds)} 键，actual {len(act_bonds)} 键，'
            f'对称差 {len(exp_bonds ^ act_bonds)} 键')

    for category in sorted(c for c in (cats_exp | cats_act) if c.startswith(_COMPARE_PREFIXES)):
        if _is_excluded(category, excluded_conditions):
            continue
        if category not in cats_exp or category not in cats_act:
            raise ValueError(
                f'条件/掩码注解缺失：{category}（expected={category in cats_exp}, '
                f'actual={category in cats_act}）')
        a = np.asarray(expected.get_annotation(category))
        b = np.asarray(actual.get_annotation(category))
        if a.shape != b.shape:
            raise ValueError(f'条件/掩码注解形状不一致：{category} {a.shape} != {b.shape}')
        eq = _elementwise_equal(a, b)
        if not eq.all():
            bad_mask = ~eq
            count = int(bad_mask.sum())
            if bad_mask.ndim > 1:
                idx = int(np.flatnonzero(bad_mask.any(axis=1))[0])
                col = int(np.flatnonzero(bad_mask[idx])[0])
                detail = f'{a[idx, col]!r} != {b[idx, col]!r}（列 {col}）'
            else:
                idx = int(np.flatnonzero(bad_mask)[0])
                detail = f'{a[idx]!r} != {b[idx]!r}'
            raise ValueError(
                f'条件/掩码注解不一致：{category}（{count} 个元素，首个 idx={idx}: '
                f'{detail}）')


# ---------------------------------------------------------------------------
# 导出后处理与实体引用校验
# ---------------------------------------------------------------------------

def _fmt_float32(value):
    """按 float32 全精度格式化坐标（与黄金 CIF repr(float(np.float32(v))) 一致）。"""
    v = float(np.float32(value))
    return 'nan' if np.isnan(v) else repr(v)


def _fmt_float64(value):
    """按 float64 全精度格式化 B_iso_or_equiv / occupancy / nan。"""
    v = float(value)
    return 'nan' if np.isnan(v) else repr(v)


def restore_author_numbering_and_precision(out_path, aa):
    """回填作者残基编号与全精度浮点格式（to_cif_file 后处理）。

    to_cif_file 把 auth_seq_id 写成 label 编号、坐标先 round(,3)，B/occupancy
    写成 .3f。此函数用 gemmi 原地重写 _atom_site 列（保持文件其他内容与格式
    不变）：
    - auth_seq_id <- aa.auth_seq_id（原始作者编号）；
    - Cartn_x/y/z <- repr(float(np.float32(coord)))；
    - B_iso_or_equiv / occupancy <- repr(float(value))；
    - 通过 atom_array_index 列把 CIF 行映射回 aa 原子（sentinel 含在内）。
    - 若当前 to_cif_file 未写 _struct_asym 类别，则按 label_asym_id 首次出现顺序
      补充（旧环境输出含 D/E/H -> 1/2/3，gemmi 生成格式与旧输出一致）。

    已实测 gemmi 读写黄金 CIF 字节级无损（未修改单元原样保留）。
    """
    out_path = str(out_path)
    doc = gemmi.cif.read_file(out_path)
    block = doc.sole_block()
    loop = block.find_loop('_atom_site.group_PDB').get_loop()
    tags = [tag.split('.')[1] for tag in loop.tags]
    col = {tag: i for i, tag in enumerate(tags)}
    required = ('atom_array_index', 'auth_seq_id', 'Cartn_x', 'Cartn_y', 'Cartn_z',
                'B_iso_or_equiv', 'occupancy')
    missing = [name for name in required if name not in col]
    if missing:
        raise ValueError(f'导出 CIF 缺少列 {missing}：{out_path}')
    n_rows = loop.length()
    n_atoms = len(aa)
    if n_rows != n_atoms:
        raise ValueError(f'导出 CIF 原子行数 {n_rows} 与 AtomArray 长度 {n_atoms} 不一致：{out_path}')
    seen = np.zeros(n_atoms, dtype=bool)
    auth_seq_id = np.asarray(aa.auth_seq_id)
    b_factor = np.asarray(aa.b_factor)
    occupancy = np.asarray(aa.occupancy)
    coord = np.asarray(aa.coord)
    for row in range(n_rows):
        text = loop[row, col['atom_array_index']]
        try:
            idx = int(text)
        except ValueError as exc:
            raise ValueError(f'atom_array_index 非法（row={row}）：{out_path}') from exc
        if not 0 <= idx < n_atoms:
            raise ValueError(f'atom_array_index 越界（row={row}, idx={idx}）：{out_path}')
        if seen[idx]:
            raise ValueError(f'atom_array_index 重复（idx={idx}）：{out_path}')
        seen[idx] = True
        loop[row, col['auth_seq_id']] = str(int(auth_seq_id[idx]))
        loop[row, col['Cartn_x']] = _fmt_float32(coord[idx, 0])
        loop[row, col['Cartn_y']] = _fmt_float32(coord[idx, 1])
        loop[row, col['Cartn_z']] = _fmt_float32(coord[idx, 2])
        loop[row, col['B_iso_or_equiv']] = _fmt_float64(b_factor[idx])
        loop[row, col['occupancy']] = _fmt_float64(occupancy[idx])
    if not seen.all():
        raise ValueError(
            f'atom_array_index 未覆盖全部原子：缺少 {int((~seen).sum())} 个：{out_path}')
    if not block.find_loop('_struct_asym.id'):
        asym_ids, entity_ids, seen_asym = [], [], set()
        for row in range(n_rows):
            asym = loop[row, col['label_asym_id']]
            if asym in seen_asym:
                continue
            seen_asym.add(asym)
            asym_ids.append(asym)
            entity_ids.append(loop[row, col['label_entity_id']])
        block.set_mmcif_category('_struct_asym.', {'id': asym_ids, 'entity_id': entity_ids})
    doc.write_file(out_path)


def validate_exported_entity_references(out_path):
    """校验导出 CIF 的聚合物残基引用与 _entity_poly_seq 一致。

    参照技能 check_annotated_cif.py::check_entity_sequences：只读 CIF 原始
    块（避免解析阶段丢弃元数据），跳过非聚合物 entity（non-polymer/water/
    branched）与无 label_seq_id 的原子；不一致抛 ValueError。
    """
    block = read_any(out_path).block
    if 'atom_site' not in block:
        return
    if 'entity_poly_seq' not in block:
        if 'entity_poly' in block:
            raise ValueError(f'导出 CIF 缺少 _entity_poly_seq，无法校验聚合物序列引用：{out_path}')
        return
    nonpolymers = set()
    if 'entity' in block:
        entities = block['entity']
        nonpolymers = {
            entity
            for entity, kind in zip(
                entities['id'].as_array(str), entities['type'].as_array(str))
            if kind in ('non-polymer', 'water', 'branched')
        }
    sequences = defaultdict(set)
    table = block['entity_poly_seq']
    for entity, number, component in zip(
            *(table[key].as_array(str) for key in ('entity_id', 'num', 'mon_id'))):
        sequences[entity, number].add(component)
    atoms = block['atom_site']
    fields = ('label_asym_id', 'label_entity_id', 'label_seq_id', 'label_comp_id')
    residues = set(zip(*(atoms[key].as_array(str) for key in fields)))
    mismatches = []
    for chain, entity, number, component in sorted(residues):
        if entity in nonpolymers or number in ('.', '?', ''):
            continue
        expected = sequences.get((entity, number))
        if not expected or component not in expected:
            mismatches.append(
                f'{chain}/{component}{number} references entity {entity}: '
                f'{",".join(sorted(expected)) if expected else "sequence position absent"}')
    if mismatches:
        shown = '; '.join(mismatches[:8])
        suffix = '' if len(mismatches) <= 8 else f' ...（共 {len(mismatches)} 处）'
        raise ValueError(
            f'导出 CIF 有 {len(mismatches)} 个残基与 _entity_poly_seq 不一致：{shown}{suffix}'
            f'：{out_path}')
