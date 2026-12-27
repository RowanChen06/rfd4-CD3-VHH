#!/usr/bin/env python3
"""CD3-VHH campaign ledger 共享定义。

本模块只做三件事：
1. 固化 campaign 的路径、分组、ID 命名与判据 ID（单一事实来源）；
2. 载入官方 rfd4-proteina-campaign 的 *campaign_ledger.py*（不复制、不改写）；
3. 提供 pilot 产物（run_info.txt / run_status.tsv / per_example_metrics.csv /
   hotspot_sampling.jsonl）的只读解析工具，以及账本的少量附加表。

附加表（additive，与官方 schema v1 兼容）：
    campaign_documents  项目级文档（design spec、launcher、官方判据 YAML 等）
    run_artifacts       每次运行的原始交付物（run_info、metrics CSV 等）
    input_attributes    输入级属性（框架、组别、热点、CDR 长度等）

官方表保持只读语义：本模块不会 UPDATE/DELETE 官方表，也不修改事件文件。
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import re
import sqlite3
import sys
from pathlib import Path
from types import ModuleType
from typing import Any

# --- 1. 路径常量 -------------------------------------------------------------
LEDGER_ROOT = Path(os.environ.get("CD3_CAMPAIGN_ROOT", "/home/usr001/CD3-VHH/0_campaign_ledger")).resolve()
PROJECT_ROOT = Path(os.environ.get("CD3_PROJECT_ROOT", "/home/usr001/CD3-VHH")).resolve()
RFD4_PROJECT_ROOT = Path(
    os.environ.get("RFD4_PROJECT_ROOT", "/home/usr001/tools/rfd4proteina003/src/RFD4-Proteina-main")
).resolve()
SKILL_SCRIPTS = Path(
    os.environ.get(
        "CAMPAIGN_LEDGER_TOOL",
        str(RFD4_PROJECT_ROOT / "skills" / "rfd4-proteina-campaign" / "scripts"),
    )
).resolve()

DATABASE = LEDGER_ROOT / "campaign.sqlite"
CONFIG_DIR = LEDGER_ROOT / "config"
REPORT_DIR = LEDGER_ROOT / "reports"
EXPORTS_DIR = LEDGER_ROOT / "exports"
RUNS_DIR = LEDGER_ROOT / "runs"
REGISTRY_PATH = CONFIG_DIR / "registry.json"
CAMPAIGN_DEFINITION_PATH = CONFIG_DIR / "campaign.json"

INPUT_ROOT = PROJECT_ROOT / "2_annotated-cif" / "inputs"
PILOT_ROOT = PROJECT_ROOT / "3_small_generate_eval"

# --- 2. 分组与 ID 约定 -------------------------------------------------------
# 7 个 VHH 框架 x 2 组热点策略 = 14 个 pilot 输入，与 run_small_generate_eval.sh 一致。
FRAMEWORKS = (
    "60E11",
    "ADI-98218",
    "ADI-98226",
    "caplacizumab",
    "h-NbBCII10",
    "ozoralizumab",
    "vobarilizumab",
)
GROUPS = ("P12", "P123")

PHASE_PILOT = "pilot"
PHASE_SCALE = "scale"
PHASE_REFINE = "refine"

# 主闸门 = 官方 antibody 判据（项目流程文档 §6）；副闸门 = 官方 ppi 判据（更严）。
PRIMARY_CRITERIA_ID = "cd3vhh-antibody-v1"
SECONDARY_CRITERIA_ID = "cd3vhh-ppi-v1"

# 判据来源（官方 v0.0.3 配置，注册为 document 以便审计）
OFFICIAL_CRITERIA_YAML = RFD4_PROJECT_ROOT / "configs" / "metrics" / "pass_criteria" / "all_pass_criteria.yaml"

# per_example_metrics.csv 中属于“身份/路径/生成配置”而非观测指标的列。
IDENTITY_COLUMNS = frozenset(
    {
        "example_id",
        "designed_structure_path",
        "task",
        "dataset_name",
        "chain_of_interest",
        "ckpt_path",
        "ckpt_name",
        "seed",
        "input_cif_path",
        "output_base_dir",
        "metrics_tags",
        "oracle_ppi.refolded_structure_path",
        "oracle_ppi.confidence_json_path",
        "oracle_apo.apo.refolded_structure_path",
        "oracle_apo.apo.confidence_json_path",
    }
)
# 生成参数已完整落在 resolved config 快照中，不作为 metric 重复登记。
CONFIG_COLUMN_PREFIXES = ("generation.",)

ORACLE_COLUMN_PREFIXES = ("oracle_ppi.", "oracle_apo.")
REFOLD_PPI_METRICS = frozenset(
    {
        "refolded_backbone_rmsd.rmsd",
        "refolded_target_aligned_binder_rmsd.rmsd",
        "refolded_target_backbone_aligned_binder_rmsd.rmsd",
    }
)
REFOLD_APO_METRICS = frozenset({"refolded_apo_holo_rmsd.apo.rmsd"})
NATIVE_PASS_METRICS = frozenset(
    {"ppi.pass", "ppi.all_metrics_present", "antibody.pass", "antibody.all_metrics_present"}
)

ROLE_ON_TARGET = "on-target"
ROLE_APO = "apo"

EXTENSION_SCHEMA = """
CREATE TABLE IF NOT EXISTS campaign_documents (
    id TEXT PRIMARY KEY,
    campaign_id TEXT NOT NULL REFERENCES campaigns(id),
    name TEXT NOT NULL,
    kind TEXT NOT NULL,
    artifact_id TEXT NOT NULL REFERENCES artifacts(id),
    note TEXT NOT NULL DEFAULT '',
    created_at TEXT NOT NULL,
    UNIQUE(campaign_id, name)
);

CREATE TABLE IF NOT EXISTS run_artifacts (
    run_id TEXT NOT NULL REFERENCES runs(id),
    name TEXT NOT NULL,
    kind TEXT NOT NULL,
    artifact_id TEXT NOT NULL REFERENCES artifacts(id),
    created_at TEXT NOT NULL,
    PRIMARY KEY(run_id, name)
);

CREATE TABLE IF NOT EXISTS input_attributes (
    input_id TEXT NOT NULL REFERENCES inputs(id),
    key TEXT NOT NULL,
    value TEXT NOT NULL,
    PRIMARY KEY(input_id, key)
);
"""


class LedgerError(RuntimeError):
    """账本操作的可读错误。"""


# --- 3. 载入官方账本模块 -----------------------------------------------------
def load_ledger_module() -> ModuleType:
    """按路径载入官方 campaign_ledger.py，不复制其代码。"""
    if sys.version_info < (3, 11):
        raise LedgerError(
            f"官方账本要求 Python >= 3.11（datetime.UTC）；当前 {sys.version.split()[0]}。"
            "请先 source /home/usr001/CD3-VHH/1_environment/env.sh 使用 venv python。"
        )
    tool = SKILL_SCRIPTS / "campaign_ledger.py"
    if not tool.is_file():
        raise LedgerError(f"找不到官方账本工具: {tool}")
    spec = importlib.util.spec_from_file_location("campaign_ledger", tool)
    if spec is None or spec.loader is None:  # pragma: no cover - 环境异常
        raise LedgerError(f"无法载入官方账本工具: {tool}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def ensure_extensions(connection: sqlite3.Connection) -> None:
    """创建（若缺失）本 campaign 的附加表，不触碰官方表。"""
    connection.executescript(EXTENSION_SCHEMA)
    connection.commit()


def connect_ledger(ledger: ModuleType) -> sqlite3.Connection:
    """打开账本并确保附加表存在。"""
    if not DATABASE.is_file():
        raise LedgerError(f"账本尚未初始化: {DATABASE}（先运行 campaign_init.py）")
    connection = ledger.connect(DATABASE)
    ensure_extensions(connection)
    return connection


# --- 4. ID 约定 ---------------------------------------------------------------
def _token(value: str) -> str:
    """把框架名压成可读、可排序的 ID 片段。"""
    return re.sub(r"[^A-Za-z0-9]+", "-", value).strip("-")


def arm_key(group: str, framework: str) -> str:
    """返回 arm（输入/配置/运行）的稳定短键，例如 P12/60E11。"""
    return f"{group}/{framework}"


def input_id(group: str, framework: str) -> str:
    return f"input_{group}_{_token(framework)}"


def config_id(group: str, framework: str) -> str:
    return f"config_{group}_{_token(framework)}"


def run_id(group: str, framework: str, phase: str = PHASE_PILOT) -> str:
    return f"run_{phase}_{group}_{_token(framework)}"


def design_id(group: str, framework: str, replicate: int = 1) -> str:
    return f"design_{group}_{_token(framework)}_rep{replicate:02d}"


def evaluation_id(group: str, framework: str, role: str) -> str:
    suffix = "af3ppi" if role == ROLE_ON_TARGET else "af3apo"
    return f"eval_{group}_{_token(framework)}_{suffix}"


def prediction_id(group: str, framework: str, role: str, sample: int = 1) -> str:
    suffix = "af3ppi" if role == ROLE_ON_TARGET else "af3apo"
    return f"pred_{group}_{_token(framework)}_{suffix}_{sample:02d}"


def all_arms() -> list[tuple[str, str]]:
    """返回 14 个 (group, framework)，顺序固定为 P12 全部后 P123 全部。"""
    return [(group, framework) for group in GROUPS for framework in FRAMEWORKS]


# --- 5. pilot 产物路径与解析 --------------------------------------------------
def arm_paths(group: str, framework: str) -> dict[str, Path]:
    """返回单个 arm 的输入与输出路径。"""
    stem = f"CD3__{framework}__{group}"
    run_dir = PILOT_ROOT / group / framework
    sample_dir = run_dir / "inference_samples" / stem
    return {
        "input_cif": INPUT_ROOT / group / framework / f"{stem}.cif",
        "input_sidecar": INPUT_ROOT / group / framework / f"{stem}.json",
        "run_dir": run_dir,
        "sample_dir": sample_dir,
        "generated_cif": sample_dir / f"{stem}_generated.cif",
        "metrics_csv": run_dir / "inference_metrics" / "per_example_metrics.csv",
        "aggregated_csv": run_dir / "inference_metrics" / "aggregated_metrics.csv",
        "run_info": run_dir / "run_info.txt",
        "run_status": run_dir / "run_status.tsv",
        "hotspot_sampling": run_dir / "hotspot_sampling.jsonl",
        "generate_log": run_dir / "generate.log",
        "resolved_config": PILOT_ROOT / "_logs" / "config" / f"{group}_{framework}.yaml",
    }


def read_run_info(path: Path) -> dict[str, str]:
    """解析 run_info.txt 的 key=value 行。"""
    info: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or "=" not in line:
            continue
        key, value = line.split("=", 1)
        info[key.strip()] = value.strip()
    return info


def read_status(path: Path) -> dict[str, str]:
    """解析 run_status.tsv 的“键<TAB>值”行。"""
    status: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        parts = re.split(r"\s{2,}|\t", line.strip(), maxsplit=1)
        if len(parts) == 2:
            status[parts[0].strip()] = parts[1].strip()
        else:
            tokens = line.split()
            if len(tokens) >= 2:
                status[tokens[0]] = " ".join(tokens[1:])
    return status


def command_overrides(command: str) -> list[str]:
    """把 rfd4-generate 命令行拆成 argv 覆盖项（保留顺序与原始转义）。"""
    import shlex

    tokens = shlex.split(command)
    return [token for token in tokens[1:] if token]


def read_metrics_row(path: Path) -> dict[str, str]:
    """读取 per_metrics CSV 的唯一一行（num_replicates=1）。"""
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 1:
        raise LedgerError(f"期望 1 行 per_example_metrics，实际 {len(rows)} 行: {path}")
    return rows[0]


def read_hotspot_sampling(path: Path) -> dict[str, Any] | None:
    """读取 P12 的 P3 抽样记录（单行 JSONL）。"""
    if not path.is_file():
        return None
    records = [json.loads(line) for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
    return records[0] if records else None


def is_metric_column(column: str) -> bool:
    """判断 CSV 列是否为观测指标（而非身份列或生成配置）。"""
    if column in IDENTITY_COLUMNS:
        return False
    return not column.startswith(CONFIG_COLUMN_PREFIXES)


def metric_value(raw: str) -> dict[str, Any]:
    """把 CSV 文本单元格转成带状态的值；空值=missing，非数字=text。"""
    text = (raw or "").strip()
    if text == "" or text.lower() in {"nan", "none", "null"}:
        return {"status": "missing", "value": None}
    try:
        return {"status": "computed", "value": float(text)}
    except ValueError:
        return {"status": "computed_text", "value": text}


def write_jsonl(path: Path, payloads: list[dict[str, Any]], immutable: bool = True) -> str:
    """写出不可变 JSONL；内容相同则保持原文件，内容不同则拒绝覆盖。"""
    body = "".join(json.dumps(payload, sort_keys=True) + "\n" for payload in payloads)
    if path.is_file():
        if path.read_text(encoding="utf-8") == body:
            return "unchanged"
        if immutable:
            raise LedgerError(
                f"事件文件已存在且内容不同，拒绝覆盖: {path}\n"
                "官方契约：已导入事件不可编辑；如需修正请追加新 event_id 或新建 run。"
            )
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")
    return "written"


def load_registry(required: bool = True) -> dict[str, Any]:
    """读取初始化阶段产出的 ID 映射。"""
    if not REGISTRY_PATH.is_file():
        if required:
            raise LedgerError(f"缺少 registry: {REGISTRY_PATH}（先运行 campaign_init.py）")
        return {}
    return json.loads(REGISTRY_PATH.read_text(encoding="utf-8"))


def write_json(path: Path, payload: Any) -> None:
    """原子写 JSON（同目录临时文件 + replace）。"""
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, ensure_ascii=False, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(temporary, path)


def eprint(message: str) -> None:
    print(message, file=sys.stderr)
