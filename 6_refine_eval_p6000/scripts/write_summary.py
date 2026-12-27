#!/usr/bin/env python3
"""步骤 11：只读三张表 + ``parents.tsv`` + plan，生成每个 arm 的 ``reports/summary.md``。

动态臂：默认遍历自动发现的全部 arm，可用 ``--mode/--framework/--arm`` 过滤。
父本过滤：按 ``compare_summary.json`` 记录的 ``parent_filter`` 还原本次父本集并标注；
若当前环境又传了不一致的 ``CD3_REFINE_PARENTS``，直接报错。

结构：
  1. 结论抬头：子代数 / 保留数 / 保留率（双分母）
  2. 三档敏感性：steps、median d_ipae/d_rmsd/d_ptm、pass 率、保留率
  3. 逐父本表：每父本子代数、保留数、命中最多的判据
  4. 最优子代 Top-5
  5. 新增交互汇总：hbond/saltbridge/pistack 的总增量与命中条数
  6. 口径与限制：单序列无 MSA、单簇、fallback、pass_flip 说明
  7. provenance：plan/parents/farm/metrics 的 sha256 与 GPU 小时
  8. 复现命令（含当前 arm 的 --mode/--framework/--arm）

"零 keeper 也是有效结论"：本脚本不因 keep_count==0 而失败，照实写 0 并给出双分母解释。

用法：
    python3 scripts/write_summary.py
    python3 scripts/write_summary.py --scope smoke
    python3 scripts/write_summary.py --mode P123 --framework h-NbBCII10 --arm seed_45_rep4
"""

from __future__ import annotations

import argparse
import shlex
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import refine_paths as rp


def _read_elapsed_hours(log_root: Path, patterns: list[str],
                        allowed: set[str] | None = None) -> float:
    """从 ``_logs`` 的 run_status TSV 累加 elapsed_seconds → GPU-hours（每进程 1 卡）。"""
    total = 0.0
    seen: set[Path] = set()
    for pattern in patterns:
        for path in sorted(log_root.glob(pattern)):
            if path in seen:
                continue
            if allowed is not None and path.name not in allowed:
                continue
            seen.add(path)
            for row in rp.read_tsv(path, delimiter="\t"):
                total += rp.as_float(row.get("elapsed_seconds"), 0.0)
    return round(total / 3600.0, 3)


def _fmt(value, digits: int = 3) -> str:
    if value is None or value == "":
        return "—"
    try:
        return f"{float(value):.{digits}f}"
    except (TypeError, ValueError):
        return str(value)


def _eval_njobs(plan: dict, log_root: Path) -> int:
    state = log_root / "eval_gen_njobs.txt"
    if state.is_file():
        text = state.read_text(encoding="utf-8", errors="ignore").strip()
        if text.isdigit() and int(text) > 0:
            return int(text)
    return int(plan["evaluate"].get("gen_njobs", 1))


def process(plan: dict, scope: str) -> None:
    pp = rp.paths(plan, scope)
    report = pp["REPORT"]

    summary = rp.read_json(report / "compare_summary.json")
    rows = rp.read_tsv(report / "offspring_vs_parent.csv", delimiter=",")
    keepers_path = report / "refined_keepers.tsv"
    keepers = rp.read_tsv(keepers_path, delimiter="\t") if keepers_path.is_file() else []
    all_parents = rp.read_tsv(pp["PARENTS_TSV"], delimiter="\t")
    if "parent_filter" in summary or rp.parent_filter_active():
        parents = rp.summary_parent_rows(plan, summary, scope)
    elif scope == "smoke":
        parents = [rp.smoke_parent_row(plan)]
    else:
        parents = all_parents
    sel_json_path = report / "parent_selection.json"
    if not sel_json_path.is_file():
        alt = rp.paths(plan, "prod")["REPORT"] / "parent_selection.json"
        if alt.is_file():
            sel_json_path = alt
    sel_json = rp.read_json(sel_json_path) if sel_json_path.is_file() else {}

    if len(rows) != int(summary["n_children"]):
        rp.die(f"offspring_vs_parent.csv 行数 {len(rows)} != compare_summary.n_children {summary['n_children']}")
    if len(keepers) != int(summary["keep_count"]):
        rp.die(f"refined_keepers.tsv 行数 {len(keepers)} != keep_count {summary['keep_count']}")

    rule_ids = summary["criteria_ids"]
    n_total = len(rows)
    n_keep = len(keepers)
    n_drop = n_total - n_keep
    n_parents = int(summary.get("n_parents", len(parents)))
    recorded_filter = summary.get("parent_filter") if isinstance(summary.get("parent_filter"), dict) else {}
    filter_tokens = list(recorded_filter.get("tokens") or [])
    parent_pool_size = int(recorded_filter.get("n_parents_in_pool", len(all_parents)))
    is_filtered = (scope == "prod"
                   and (bool(filter_tokens) or len(parents) != parent_pool_size))

    if scope == "prod":
        gen_allowed = {f"{r['design_id']}__{f['tag']}.tsv"
                       for r in parents for f in rp.fractions(plan)}
        eval_allowed = {f"run_status_job{i}.tsv"
                        for i in range(_eval_njobs(plan, pp["LOG_ROOT"]))}
    else:
        gen_allowed = set()
        eval_allowed = set()
    gen_hours = _read_elapsed_hours(pp["LOG_ROOT"], ["run_status/*.tsv"], gen_allowed)
    eval_hours = _read_elapsed_hours(pp["LOG_ROOT"], ["run_status_job*.tsv"], eval_allowed)
    total_hours = round(gen_hours + eval_hours, 3)

    def interaction_delta(column: str) -> tuple[float, int, int]:
        total, n_pos, n_neg = 0.0, 0, 0
        for row in rows:
            d = rp.as_float(row.get(column))
            if d != d:
                continue
            total += d
            n_pos += 1 if d > 0 else 0
            n_neg += 1 if d < 0 else 0
        return total, n_pos, n_neg

    lines: list[str] = []
    add = lines.append

    add("# 阶段 6（p6000）：Partial Diffusion 局部微调与重打分 — 结果摘要")
    add("")
    add(f"- **arm**：`{plan['arm_key']}`（mode=`{plan['mode']}`，framework=`{plan['framework']}`，"
        f"arm=`{plan['arm']}`）")
    add(f"- 数据源：`{rp.relative(plan.get('_plan_path') or rp.plan_path_of())}`"
        f"（{plan['version']}，{plan['status']}） · 判据集 `{plan['keep_criteria']['id']}` · scope=`{scope}`")
    if is_filtered:
        shown = ", ".join(f"`{r['parent_id']}`" for r in parents)
        add(f"- **父本过滤**：`--parents {','.join(filter_tokens) or '（见 parent_ids）'}` → "
            f"本次仅处理 {len(parents)}/{parent_pool_size} 个父本（{shown}）；"
            "未选父本未参与本次生成/评估/汇总；`parent_selection.json` 与 `parents.tsv` 仍是完整父本池。")
    add("")
    add("## 1. 结论")
    add("")
    if scope == "prod":
        add(f"- 子代总数：**{n_total}**（{n_parents} 父本 × {len(rp.fractions(plan))} 档 × "
            f"{plan['sweep']['replicates']} 复制品）")
    else:
        add(f"- 冒烟子代总数：**{n_total}**（1 父本 × 1 档 × {plan['smoke']['replicates']} 复制品）")
    add(f"- 保留数：**{n_keep}**；丢弃数：**{n_drop}**")
    add(f"- 保留率（全分母）：**{n_keep}/{n_total} = {summary['keep_rate']:.2%}**")
    add(f"- 保留率（判定分母 = keep+drop）：**{n_keep}/{n_keep + n_drop} = "
        f"{summary['keep_rate_of_decided']:.2%}**")
    if n_keep == 0:
        add("")
        add(f"**零 keeper 是有效结论**：{len(rule_ids)} 条 OR 判据下没有任何子代优于其父本，"
            "说明在该 partial-diffusion 幅度与单序列 AF3 协议下，本批父本已处于局部最优附近；"
            "这不等于管线失败（生成/评估/对比计数全部自洽）。")
    add("")
    add(f"### 判据命中分布（{len(rule_ids)} 条 OR）")
    add("")
    add("| 判据 | 命中子代数 | 占子代 |")
    add("|---|---:|---:|")
    for rid in rule_ids:
        c = int(summary["criteria"][rid])
        add(f"| `{rid}` | {c} | {c / max(1, n_total):.2%} |")
    add("")
    structural = bool(summary.get("pass_flip_structurally_impossible"))
    if structural:
        add(f"注：`pass_flip` 的结构性恒假标志为 `true`（本次 {n_parents} 个父本 "
            f"`antibody.pass` 全为 1，子代不可能「由 0 翻 1」）。")
    else:
        add(f"注：存在 `antibody.pass=0` 的父本，`pass_flip` 可实际触发；"
            f"结构性恒假标志为 `false`。")
    add("")

    add("## 2. 三档敏感性")
    add("")
    add("| 档位 | fraction | 回退步数 | 子代数 | 节点保留 | 保留率 | median d_ipae | median d_rmsd | median d_ptm | pass 率 |")
    add("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for tag, stat in summary["by_fraction"].items():
        subset = [r for r in rows if r["ftag"] == tag]
        pass_rate = (sum(1 for r in subset if rp.as_float(r["off_antibody_pass"]) == 1)
                     / max(1, len(subset)))
        add(f"| `{tag}` | {stat['fraction']} | {stat['steps']}/{plan['sweep']['nsteps']} | "
            f"{stat['n']} | {stat['keep']} | {stat['keep_rate']:.2%} | "
            f"{_fmt(stat['median_d_ipae'], 4)} | {_fmt(stat['median_d_rmsd'], 4)} | "
            f"{_fmt(stat['median_d_ptm'], 4)} | {pass_rate:.2%} |")
    add("")
    add("d_* 统一为「子代 − 父本」：ipae/rmsd 越负越好，ptm 越正越好。")
    add("")

    add("## 3. 逐父本")
    add("")
    add("| parent_id | design_id | 父本 ipae | 父本 rmsd | 父本 ptm | 子代数 | 保留 | 命中最多的判据 |")
    add("|---|---|---:|---:|---:|---:|---:|---|")
    by_parent = summary.get("by_parent", {})
    for row in parents:
        stat = by_parent.get(row["parent_id"])
        if not stat:
            continue
        crit = sorted(stat["criteria"].items(), key=lambda kv: -kv[1])
        top = ", ".join(f"{k}={v}" for k, v in crit[:3] if v > 0) or "—"
        add(f"| `{row['parent_id']}` | `{row['design_id']}` | {row['base_min_ipae_coi']} | "
            f"{row['base_rmsd']} | {row['base_ptm_coi']} | {stat['n']} | {stat['keep']} | {top} |")
    add("")

    add("## 4. 最优子代 Top-5")
    add("")
    if keepers:
        add("| rank | child_example_id | parent_id | 档位 | n_reasons | keep_reasons | d_ipae | d_rmsd | d_ptm |")
        add("|---:|---|---|---|---:|---|---:|---:|---:|")
        for k in keepers[:5]:
            add(f"| {k['rank']} | `{k['child_example_id']}` | `{k['parent_id']}` | `{k['ftag']}` | "
                f"{k['n_reasons']} | `{k['keep_reasons']}` | {_fmt(k['d_ipae'], 4)} | "
                f"{_fmt(k['d_rmsd'], 4)} | {_fmt(k['d_ptm'], 4)} |")
    else:
        add("无 keeper（`refined_keepers.tsv` 只有表头）。")
    add("")

    add("## 5. 新增交互汇总（三类计数总增量）")
    add("")
    add("| 交互 | 总增量 Σd | 上升条数 | 下降条数 | 命中该判据的子代数 |")
    add("|---|---:|---:|---:|---:|")
    for column, rid in (("d_hbond", "hbond"), ("d_saltbridge", "saltbridge"),
                        ("d_pistack", "pistack")):
        total, n_pos, n_neg = interaction_delta(column)
        add(f"| `{rid}` | {total:+.3f} | {n_pos} | {n_neg} | {summary['criteria'][rid]} |")
    add("")

    add("## 6. 口径与限制")
    add("")
    tier_line = (f"- 父本池选择 tier = `{sel_json.get('selection_tier')}`"
                 f"（require_pass={sel_json.get('tier_counts', {}).get('required_passers')}，"
                 f"prefer∩require={sel_json.get('tier_counts', {}).get('preferred_passers')}，"
                 f"k={sel_json.get('k')}（{sel_json.get('k_mode')}），"
                 f"父本池选出={sel_json.get('tier_counts', {}).get('selected')}，"
                 f"fallback_reason=`{sel_json.get('fallback_reason') or 'n/a'}`）")
    add(tier_line if sel_json else "- 父本选择 tier = 未记录（缺 parent_selection.json）")
    if is_filtered:
        add(f"- 本次运行按 `--parents` 仅处理 {len(parents)}/{parent_pool_size} 个父本；"
            "上方 tier 的“父本池选出”是规则在全量父本上的结果，不是本次子集大小。")
    if structural:
        add(f"- `pass_flip` 在本次数据上结构性恒假（{n_parents} 个父本 `antibody.pass` 全为 1），不是漏算。")
    add("- 重打分与阶段5（p6000）逐字同协议：9 个 metrics_tags、`metrics/inline_metrics=all_inline_metrics`"
        "（p6000 未安装 CDR torsion 参考数据）、`msa_dir` 省略（p6000 RFD4 evaluate.yaml 无该键）、"
        "`~metrics/pre_oracle_filters`、`delete_failing_pre_oracle=false`、`compress_outputs=false`、"
        "`metrics/refolding_oracles=af3`（af3_ppi + af3_apo）。")
    add("- 本阶段不做 FoldSeek 聚类，也不产出 `foldseek_cluster_id`；"
        "家族级结论需回到阶段5或另行聚类。")
    add("- partial diffusion 幅度由 `partial_trajectory_fraction_steps` 控制，"
        f"nsteps={plan['sweep']['nsteps']}，三档分别回退 "
        + " / ".join(str(round(float(f['value']) * int(plan['sweep']['nsteps'])))
                     for f in rp.fractions(plan))
        + " 步；`sampling_transforms=null` 以避免 P1/P2/P3 硬编码热点覆盖父本编号。")
    add("- 子代指标若缺失（AF3 单设计失败），对应判据按 false 计，`n_missing_metrics` 列记录缺失项数。")
    add("- 每个 arm 独立生成、独立评估、独立对比；不同 arm 的父本/子代不合并。")
    add("")

    add("## 7. Provenance")
    add("")
    add("| 项 | 值 |")
    add("|---|---|")
    plan_file = plan.get("_plan_path") or rp.plan_path_of()
    add(f"| plan | `{rp.relative(plan_file)}` sha256=`{rp.sha256_of(plan_file)[:16]}…` |")
    for label, key in (("parents.tsv", "parents_tsv"), ("eval farm _manifest.tsv", "manifest"),
                       ("per_example_metrics.csv", "metrics_csv")):
        info = summary["inputs"].get(key)
        if info:
            add(f"| {label} | `{rp.relative(info['path'])}` sha256=`{info['sha256'][:16]}…` |")
    add(f"| 子代数 | {n_total} |")
    add(f"| 生成 GPU 小时 | {gen_hours} |")
    add(f"| 评估 GPU 小时 | {eval_hours} |")
    add(f"| 合计 GPU 小时 | {total_hours}（上限 {plan['budget']['total_gpu_hours_cap']}，"
        f"告警线 {plan['budget']['alarm_at']}） |")
    add("")

    add("## 8. 复现命令")
    add("")
    sel = (f"--mode {plan['mode']} --framework {plan['framework']} --arm {plan['arm']}")
    add("```bash")
    add(f"cd {rp.REFINE_ROOT}")
    add("source scripts/env_refine.sh")
    if is_filtered and filter_tokens:
        add(f"export CD3_REFINE_PARENTS={shlex.quote(','.join(filter_tokens))}")
    add(f"python3 scripts/refine_paths.py --check {sel}")
    add(f"python3 scripts/select_parents.py --check {sel}")
    add(f"python scripts/check_parents.py {sel}")
    add(f"python3 scripts/build_refine_inputs.py --check {sel}")
    add(f"bash scripts/run_refine.sh check {sel}")
    add(f"bash scripts/run_refine.sh smoke {sel}")
    add(f"bash scripts/run_refine.sh generate {sel}")
    add(f"bash scripts/run_refine.sh collect {sel}")
    add(f"bash scripts/run_refine.sh eval {sel}")
    add(f"bash scripts/run_refine.sh aggregate {sel}")
    add(f"bash scripts/run_refine.sh compare {sel}")
    add(f"bash scripts/run_refine.sh report {sel}")
    add("```")
    add("")

    out = report / "summary.md"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"OK {plan['arm_key']} {rp.relative(out)}"
          f"（{n_total} 子代 / keep={n_keep} / drop={n_drop}）")
    if total_hours > float(plan["budget"]["total_gpu_hours_cap"]):
        print(f"WARN: {plan['arm_key']} 合计 GPU 小时 {total_hours} 超过上限 "
              f"{plan['budget']['total_gpu_hours_cap']}", file=sys.stderr)
    elif total_hours > float(plan["budget"]["alarm_at"]):
        print(f"WARN: {plan['arm_key']} 合计 GPU 小时 {total_hours} 超过告警线 "
              f"{plan['budget']['alarm_at']}", file=sys.stderr)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=rp.DEFAULT_PLAN)
    parser.add_argument("--mode", default=None)
    parser.add_argument("--framework", default=None)
    parser.add_argument("--arm", default=None)
    parser.add_argument("--scope", choices=("prod", "smoke"), default="prod")
    args = parser.parse_args()

    for plan in rp.iter_selected(args.plan, args.mode, args.framework, args.arm):
        process(plan, args.scope)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
