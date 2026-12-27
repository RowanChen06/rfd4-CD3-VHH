#!/usr/bin/env python3
"""阶段 5（p6000）路径解析：把 eval_plan_p6000 的 mode/arm/framework/seed 映射到磁盘布局。

唯一事实源是 ``config/eval_plan_p6000.json``。本模块不硬编码生成任务目录，
而是按 ``<scale_root>/<group>/<framework>/<source.task>`` 派生，并与实际
``inference_samples/<example_id>/<example_id>_generated.cif`` 交叉校验。

层级（v2，按用户要求保留候选子文件夹）：

* **mode**：P12 / P123（对应生成阶段两个模式）。
* **arm**：一个候选组（candidate_dir）。P12 为 ``seed_44_rep0``；P123 为
  ``seed_43_rep0`` 与 ``seed_45_rep4``。每个 arm 独立成为评估单元，落在
  ``inputs|evaluation|clusters|reports/<mode>/<framework>/<arm>/``，**不合并**。
* 每个 mode 的 ``expected_designs`` 是各 arm 之和；每个 arm 内 ``sources`` 是
  5 个 seed 任务 × 200 reps。

``load_plan(path, mode=m, arm=a)`` 返回把 mode+arm 字段提升到顶层的活动 plan，
旧脚本用到的 ``plan["group"]`` / ``plan["framework"]`` / ``plan["sources"]`` /
``plan["expected_designs"]`` 语义保持不变；路径函数自动包含 arm 子目录。

常用入口：
    python scripts/eval_paths.py --check                      # 校验全部 mode×arm
    python scripts/eval_paths.py --mode P123 --check          # 校验该 mode 的全部 arm
    python scripts/eval_paths.py --mode P12 --arm seed_44_rep0 --check
    python scripts/eval_paths.py --list-arms                  # mode<TAB>arm
    python scripts/eval_paths.py --mode P12 --arm seed_44_rep0 --json
    eval "$(python scripts/eval_paths.py --mode P12 --arm seed_44_rep0 --shell)"
"""

from __future__ import annotations

import argparse
import csv
import json
import shlex
import sys
from pathlib import Path

EVAL_ROOT = Path(__file__).resolve().parents[1]
PROJECT_ROOT = EVAL_ROOT.parent
DEFAULT_PLAN = EVAL_ROOT / "config" / "eval_plan_p6000.json"

_TSV_CACHE: dict[Path, list[dict[str, str]]] = {}


def die(msg: str) -> "NoReturn":
    print(f"ERROR: {msg}", file=sys.stderr)
    raise SystemExit(1)


def _raw_plan(path: Path | str | None = None) -> dict:
    plan_path = Path(path) if path else DEFAULT_PLAN
    if not plan_path.is_file():
        die(f"缺少配置：{plan_path}")
    try:
        return json.loads(plan_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        die(f"{plan_path} JSON 解析失败：{exc}")


def mode_names(plan: dict) -> list[str]:
    order = plan.get("modes_order") or list((plan.get("modes") or {}).keys())
    return [str(m) for m in order]


def arm_names(raw: dict, mode: str) -> list[str]:
    m = (raw.get("modes") or {}).get(mode)
    if not m:
        die(f"未知 mode={mode}；可选：{mode_names(raw)}")
    arms = m.get("arms") or []
    if arms:
        return [str(a.get("arm") or a.get("candidate_dir") or a.get("candidate_slug")) for a in arms]
    # 兼容旧单层结构
    return [""]


def list_arms(raw: dict) -> list[tuple[str, str]]:
    out: list[tuple[str, str]] = []
    for m in mode_names(raw):
        for a in arm_names(raw, m):
            out.append((m, a))
    return out


def _select_arm(mode_cfg: dict, mode: str, arm: str | None) -> dict | None:
    arms = mode_cfg.get("arms") or []
    if not arms:
        return None
    if arm is None:
        if len(arms) == 1:
            return arms[0]
        die(f"mode={mode} 有多个 arm（{arm_names({'modes': {mode: mode_cfg}}, mode)}）；请用 --arm 指定")
    for a in arms:
        name = str(a.get("arm") or a.get("candidate_dir") or a.get("candidate_slug"))
        if name == arm:
            return a
    die(f"未知 arm={arm}（mode={mode}）；可选：{arm_names({'modes': {mode: mode_cfg}}, mode)}")


def load_plan(path: Path | str | None = None, mode: str | None = None,
              arm: str | None = None) -> dict:
    """读取 plan；给定 mode(+arm) 时把该 mode/arm 字段提升到顶层形成活动 plan。"""
    plan = _raw_plan(path)
    if not plan.get("modes"):
        required = ("group", "framework", "sources", "expected_designs")
        missing = [k for k in required if k not in plan]
        if missing:
            die(f"{path or DEFAULT_PLAN} 缺少字段：{missing}")
        return plan
    if mode is None:
        names = mode_names(plan)
        if len(names) == 1 and len(arm_names(plan, names[0])) == 1:
            mode = names[0]
            arm = arm or arm_names(plan, mode)[0] or None
        else:
            if arm is not None:
                die("指定了 --arm 但未指定 --mode")
            return plan
    if mode not in plan["modes"]:
        die(f"未知 mode={mode}；可选：{mode_names(plan)}")
    m = plan["modes"][mode]
    a = _select_arm(m, mode, arm)
    active = {**plan, **m, "mode": mode, "group": m.get("group", mode)}
    if a is not None:
        aname = str(a.get("arm") or a.get("candidate_dir") or a.get("candidate_slug"))
        active = {**active, **a,
                  "arm": aname,
                  "candidate_dir": aname,
                  "candidate_slug": aname,
                  "sources": a.get("sources") or [],
                  "expected_designs": a.get("expected_designs", m.get("expected_designs"))}
    return active


def _resolve(base: Path, value: str | Path) -> Path:
    p = Path(value)
    return p if p.is_absolute() else (base / p)


def _paths(plan: dict) -> dict:
    return plan.get("paths", {})


def arm_root_rel(plan: dict) -> Path:
    """``<group>/<framework>[/<arm>]``；arm 存在时必须包含，避免不同候选合并。"""
    parts = [str(plan["group"]), str(plan["framework"])]
    if plan.get("arm"):
        parts.append(str(plan["arm"]))
    return Path(*parts)


def source_task(source: dict) -> str:
    if source.get("task"):
        return str(source["task"])
    seed = source.get("seed")
    if seed is None:
        die(f"source={source.get('batch')} 缺少 task/seed")
    number = int(str(source["batch"]).lstrip("b").replace("seed_", ""))
    return f"batch{number:02d}_seed{int(seed)}"


def scale_root(plan: dict) -> Path:
    scale = plan.get("scale", {})
    if scale.get("root"):
        return _resolve(PROJECT_ROOT, scale["root"])
    die("plan 缺少 scale.root，无法定位 4_expend_generate_p6000")


def batch_dir(plan: dict, source: dict) -> Path:
    return scale_root(plan) / plan["group"] / plan["framework"] / source_task(source)


def source_example_id(plan: dict, rep: int) -> str:
    return f"CD3__{plan['framework']}__{plan['group']}_rep{rep}"


def source_cif_path(plan: dict, source: dict, rep: int) -> Path:
    eid = source_example_id(plan, rep)
    return batch_dir(plan, source) / "inference_samples" / eid / f"{eid}_generated.cif"


def farm(plan: dict) -> Path:
    p = _paths(plan)
    if p.get("farm"):
        return _resolve(EVAL_ROOT, p["farm"])
    return _resolve(EVAL_ROOT, p.get("inputs_root", "inputs")) / arm_root_rel(plan)


def farm_manifest(plan: dict) -> Path:
    p = _paths(plan)
    if p.get("farm_manifest"):
        return _resolve(EVAL_ROOT, p["farm_manifest"])
    return farm(plan) / "_manifest.tsv"


def out_dir(plan: dict) -> Path:
    p = _paths(plan)
    if p.get("out_dir"):
        return _resolve(EVAL_ROOT, p["out_dir"])
    return _resolve(EVAL_ROOT, p.get("evaluation_root", "evaluation")) / arm_root_rel(plan)


def metrics_dir(plan: dict) -> Path:
    p = _paths(plan)
    if p.get("metrics_dir"):
        return _resolve(EVAL_ROOT, p["metrics_dir"])
    return out_dir(plan) / "evaluation_metrics"


def samples_dir(plan: dict) -> Path:
    p = _paths(plan)
    if p.get("samples_dir"):
        return _resolve(EVAL_ROOT, p["samples_dir"])
    return out_dir(plan) / "evaluation_samples"


def cluster_root(plan: dict) -> Path:
    p = _paths(plan)
    return _resolve(EVAL_ROOT, p.get("cluster_root", "clusters")) / arm_root_rel(plan)


def report_root(plan: dict) -> Path:
    p = _paths(plan)
    if p.get("report_root"):
        return _resolve(EVAL_ROOT, p["report_root"])
    return _resolve(EVAL_ROOT, p.get("reports_root", "reports")) / arm_root_rel(plan)


def mode_report_root(plan: dict) -> Path:
    return _resolve(EVAL_ROOT, _paths(plan).get("mode_reports", "reports/modes"))


def mode_chain_pool(plan: dict) -> Path:
    return mode_report_root(plan) / "mode_chains" / "pool"


def framework_report_root(plan: dict) -> Path:
    """兼容旧脚本命名：跨框架/跨 mode 报告根。"""
    if _paths(plan).get("mode_reports"):
        return mode_report_root(plan)
    if _paths(plan).get("framework_reports"):
        return _resolve(EVAL_ROOT, _paths(plan)["framework_reports"])
    return report_root(plan)


def chain_pool(plan: dict) -> Path:
    return mode_chain_pool(plan)


def smoke_in(plan: dict) -> Path:
    p = _paths(plan)
    return _resolve(EVAL_ROOT, p.get("smoke_inputs_root", "inputs_smoke")) / arm_root_rel(plan)


def smoke_out(plan: dict) -> Path:
    p = _paths(plan)
    return _resolve(EVAL_ROOT, p.get("smoke_root", "smoke")) / arm_root_rel(plan)


def log_root(plan: dict) -> Path:
    return _resolve(EVAL_ROOT, _paths(plan).get("log_root", "_logs"))


def relative(path: Path | str) -> str:
    p = Path(path)
    try:
        return str(p.resolve().relative_to(EVAL_ROOT))
    except ValueError:
        return str(p)


def resolved(plan: dict, plan_path: Path | str | None = None, mode: str | None = None) -> dict[str, str]:
    path = (Path(plan_path) if plan_path else DEFAULT_PLAN).resolve()
    return {
        "EVAL_ROOT": str(EVAL_ROOT),
        "PROJECT_ROOT": str(PROJECT_ROOT),
        "PLAN": str(path),
        "MODE": str(plan.get("mode", plan.get("group", ""))),
        "ARM": str(plan.get("arm", "")),
        "MODES_ORDER": ",".join(mode_names(_raw_plan(path))) if path.is_file() else "",
        "GROUP": str(plan["group"]),
        "FRAMEWORK": str(plan["framework"]),
        "SCALE_ROOT": str(scale_root(plan)),
        "FARM": str(farm(plan)),
        "FARM_MANIFEST": str(farm_manifest(plan)),
        "OUT": str(out_dir(plan)),
        "METRICS_DIR": str(metrics_dir(plan)),
        "SAMPLES_DIR": str(samples_dir(plan)),
        "CLUSTER_ROOT": str(cluster_root(plan)),
        "REPORT_ROOT": str(report_root(plan)),
        "MODE_REPORT_ROOT": str(mode_report_root(plan)),
        "FRAMEWORK_REPORT_ROOT": str(framework_report_root(plan)),
        "CHAIN_POOL": str(chain_pool(plan)),
        "SMOKE_IN": str(smoke_in(plan)),
        "SMOKE_OUT": str(smoke_out(plan)),
        "LOG_ROOT": str(log_root(plan)),
    }


def read_tsv(path: Path) -> list[dict[str, str]]:
    path = Path(path)
    if path in _TSV_CACHE:
        return _TSV_CACHE[path]
    if not path.is_file():
        die(f"缺少 TSV：{path}")
    with path.open(newline="", encoding="utf-8") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            die(f"{path} 为空")
        rows = [dict(row) for row in reader]
    _TSV_CACHE[path] = rows
    return rows


def check_one(plan: dict) -> tuple[list[Path], int]:
    """校验一个活动 arm 的所有 source 任务与生成 CIF。"""
    framework = plan["framework"]
    group = plan["group"]
    arm = plan.get("arm", "")
    expected_total = int(plan["expected_designs"])
    dirs: list[Path] = []
    total = 0
    for source in plan["sources"]:
        batch = str(source["batch"])
        bdir = batch_dir(plan, source)
        if not bdir.is_dir():
            die(f"source={batch} 任务目录不存在：{bdir}")
        isdir = bdir / "inference_samples"
        if not isdir.is_dir():
            die(f"source={batch} 缺少 inference_samples：{isdir}")
        start = int(source.get("rep_start", 0))
        end = int(source.get("rep_end", -1))
        if end < start:
            die(f"source={batch} rep 区间非法：{start}..{end}")
        n_expected = end - start + 1
        missing: list[str] = []
        for rep in range(start, end + 1):
            cif = source_cif_path(plan, source, rep)
            if not cif.is_file():
                missing.append(cif.name)
        if missing:
            die(f"source={batch} 缺 {len(missing)} 个生成 CIF（例：{missing[:3]}），目录 {isdir}")
        actual = sorted(p.name for p in isdir.glob("*/*_generated.cif"))
        if len(actual) != n_expected:
            die(f"source={batch} 生成 CIF 计数 {len(actual)} != {n_expected}（{isdir}）")
        run_info = bdir / "run_info.txt"
        if run_info.is_file():
            info = {}
            for line in run_info.read_text(encoding="utf-8", errors="replace").splitlines():
                if "=" in line:
                    k, v = line.split("=", 1)
                    info[k.strip()] = v.strip()
            if info.get("seed") and str(info["seed"]) != str(source.get("seed")):
                die(f"source={batch} run_info seed={info['seed']} != plan seed={source.get('seed')}")
            if info.get("framework") and info["framework"] != framework:
                die(f"source={batch} run_info framework={info['framework']} != plan {framework}")
            if info.get("group") and info["group"] != group:
                die(f"source={batch} run_info group={info['group']} != plan {group}")
        dirs.append(bdir)
        total += n_expected
        print(f"  OK {batch} {framework}/{source_task(source)} reps={start}..{end} n={n_expected}")
    if total != expected_total:
        die(f"mode={group} arm={arm} 源任务总行数 {total} != expected_designs {expected_total}")
    return dirs, total


# --------------------------------------------------------------------------- #
# shell / json 视图
# --------------------------------------------------------------------------- #
def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plan", type=Path, default=DEFAULT_PLAN)
    parser.add_argument("--mode", default=None, help="P12 / P123")
    parser.add_argument("--arm", default=None, help="候选 arm，如 seed_44_rep0 / seed_43_rep0 / seed_45_rep4")
    parser.add_argument("--check", action="store_true", help="校验任务目录/生成 CIF")
    parser.add_argument("--modes", action="store_true", help="每行打印一个 mode 名")
    parser.add_argument("--list-arms", action="store_true", help="每行打印 mode<TAB>arm")
    parser.add_argument("--json", action="store_true", help="打印 JSON 路径视图")
    parser.add_argument("--shell", action="store_true", help="打印可 eval 的 shell 变量")
    args = parser.parse_args()

    raw = _raw_plan(args.plan)
    if args.modes:
        for m in mode_names(raw):
            print(m)
        return 0
    if args.list_arms:
        for m, a in list_arms(raw):
            if args.mode and m != args.mode:
                continue
            print(f"{m}\t{a}")
        return 0

    if args.check:
        if not raw.get("modes"):
            plan = load_plan(args.plan, mode=None)
            _, n = check_one(plan)
            print(f"CHECK OK designs={n}")
            return 0
        pairs: list[tuple[str, str]] = []
        for m in ([args.mode] if args.mode else mode_names(raw)):
            arms = arm_names(raw, m)
            if args.arm:
                if args.arm not in arms:
                    die(f"未知 arm={args.arm}（mode={m}）；可选：{arms}")
                arms = [args.arm]
            pairs += [(m, a) for a in arms]
        total = 0
        for m, a in pairs:
            plan = load_plan(args.plan, mode=m, arm=(a or None))
            print(f"[check] mode={m} arm={a or '-'} scale_root={scale_root(plan)}")
            _, n = check_one(plan)
            total += n
            print(f"  OK mode={m} arm={a or '-'} designs={n}")
        print(f"CHECK OK arms={len(pairs)} designs={total}")
        return 0

    if args.json or args.shell:
        if raw.get("modes") and args.mode is None:
            die("该命令需要 --mode（以及 multi-arm mode 的 --arm）")
        plan = load_plan(args.plan, mode=args.mode, arm=args.arm)
        if raw.get("modes") and plan.get("arm") is None and (plan.get("arms") or []):
            die("该 mode 有多个 arm，需要 --arm（--list-arms 查看）")
        if args.json:
            payload = {"paths": resolved(plan, args.plan, args.mode),
                       "mode_order": mode_names(raw),
                       "arms": {f"{m}/{a}": str(batch_dir(load_plan(args.plan, mode=m, arm=(a or None)), s))
                                for m, a in list_arms(raw)
                                for s in (load_plan(args.plan, mode=m, arm=(a or None))["sources"][:1])}}
            print(json.dumps(payload, ensure_ascii=False, indent=2))
            return 0
        values = resolved(plan, args.plan, args.mode)
        values.update({
            "TAGS": plan["metrics_tags"],
            "NJOBS": str(plan["gen_njobs"]),
            "EXPECTED": str(plan["expected_designs"]),
            "N_SOURCES": str(len(plan["sources"])),
            "GPUS_CSV": ",".join(str(g) for g in plan["gpus"]),
            "STAGGER": str(plan.get("eval_stagger_seconds", 45)),
            "FS_EXEC": plan["foldseek"]["exec"],
            "FS_THREADS": str(plan["foldseek"]["threads"]),
            "FS_TM_PRIMARY": str(plan["foldseek"]["primary_tm_threshold"]),
            "FS_TM_LABEL": f"{int(round(float(plan['foldseek']['primary_tm_threshold']) * 100))}",
            "FS_TM_SENS": ",".join(str(x) for x in
                                   [*plan["foldseek"]["sensitivity_tm_thresholds"],
                                    *plan["foldseek"].get("exploratory_tm_thresholds", [])]),
        })
        for key, value in values.items():
            print(f"{key}={shlex.quote(str(value))}")
        print("OVERRIDES=(" + " ".join(shlex.quote(o) for o in plan["shared_overrides"]) + ")")
        print("FLAGS=(" + " ".join(shlex.quote(f"{k}={v}") for k, v in plan["shared_flags"].items()) + ")")
        return 0

    parser.print_help()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
