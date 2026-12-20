import csv, os, collections
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager

for name in ("Microsoft YaHei", "SimHei", "DengXian"):
    try:
        font_manager.findfont(name, fallback_to_default=False)
        plt.rcParams["font.sans-serif"] = [name]
        break
    except Exception:
        continue
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 200
plt.rcParams["savefig.dpi"] = 200
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False

OUT = r"D:\OO\H200\CD3-VHH\_report_work\fig"
os.makedirs(OUT, exist_ok=True)
W = r"D:\OO\H200\CD3-VHH\5_evaluation_aggregation\reports\P12\ADI-98218\per_design_wide.csv"
rows = list(csv.DictReader(open(W, newline="", encoding="utf-8")))
def f(r, k):
    try: return float(r[k])
    except Exception: return float("nan")
ipae = np.array([f(r, "oracle_ppi.min_ipae_coi") for r in rows])
rmsd = np.array([f(r, "refolded_target_aligned_binder_rmsd.rmsd") for r in rows])
pas = np.array([r["antibody.pass"] == "1.0" for r in rows])
C_BLUE, C_RED, C_GRAY = "#2b6cb0", "#c53030", "#a0aec0"

# --- Fig 1: funnel
fig, ax = plt.subplots(figsize=(7.6, 3.6))
labels = ["阶段3 pilot\n7框架×2表位×5种子", "阶段4+5 扩产\n5批×100 设计", "阶段6 精修\n12父本×3档×12"]
total = [70, 500, 432]
ok = [1, 12, 288]
y = np.arange(len(labels))[::-1]
ax.barh(y, total, color="#e2e8f0", height=0.55, label="投料 / 产出数")
ax.barh(y, ok, color=C_BLUE, height=0.55, label="通过 / keep 数")
for yi, t, o in zip(y, total, ok):
    ax.text(t + 8, yi, f"{o} / {t}  ({o/t*100:.1f}%)", va="center", fontsize=9, color="#2d3748")
ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=9)
ax.set_xlim(0, 610); ax.set_xlabel("设计数（log 尺度不适用，故线性显示）", fontsize=9)
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.set_title("筛选漏斗：投料量与通过量", fontsize=11, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1_funnel.png")); plt.close(fig)

# --- Fig 2: ipae distribution + scatter
fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8))
ax = axes[0]
ax.hist(np.clip(ipae, 0, 30), bins=np.arange(0, 31, 1), color=C_GRAY, edgecolor="white")
ax.axvline(2.0, color=C_RED, ls="--", lw=1.2)
ax.text(2.4, ax.get_ylim()[1]*0.86, "判据阈值 2.0", color=C_RED, fontsize=8)
ax.set_xlabel("min_ipae_coi（Å）", fontsize=9); ax.set_ylabel("设计数", fontsize=9)
ax.set_title("界面 PAE 呈双峰：要么对接上，要么完全没对上", fontsize=10, loc="left")
n_low = int((ipae <= 2).sum()); n_high = int((ipae > 15).sum())
ax.text(0.98, 0.6, f"≤2 Å: {n_low} 个\n>15 Å: {n_high} 个", transform=ax.transAxes, ha="right", fontsize=8.5)

ax = axes[1]
ax.scatter(ipae[~pas], rmsd[~pas], s=9, c=C_GRAY, alpha=0.6, label="未通过 (n=488)", edgecolors="none")
ax.scatter(ipae[pas], rmsd[pas], s=34, c=C_BLUE, label="通过 (n=12)", edgecolors="white", linewidths=0.6, zorder=3)
ax.axvline(2.0, color=C_RED, ls="--", lw=1.0); ax.axhline(2.0, color=C_RED, ls="--", lw=1.0)
ax.set_yscale("log"); ax.set_xlim(0, 28); ax.set_ylim(0.5, 80)
ax.set_xlabel("min_ipae_coi（Å）", fontsize=9)
ax.set_ylabel("重折叠后 RMSD（Å，log）", fontsize=9)
ax.set_title("两个指标弱相关（r=0.72）：PAE 对、构象也可能错", fontsize=10, loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper right")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig2_ipae.png")); plt.close(fig)

# --- Fig 3: pass vs fail metric distributions
fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.4))
specs = [("oracle_ppi.plddt_coi", "binder pLDDT（0-100）", None),
         ("contact_molecular_surface.contact_ms_binder", "界面接触面积 CMS（Å²）", None),
         ("interchain_interactions.hbond_atom_pair_count_coi", "界面氢键数（原子对）", None)]
for ax, (k, lab, _) in zip(axes, specs):
    v = np.array([f(r, k) for r in rows])
    data = [v[~pas], v[pas]]
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False,
                    medianprops=dict(color="#1a202c", lw=1.2))
    for patch, c in zip(bp["boxes"], ["#e2e8f0", "#bee3f8"]):
        patch.set_facecolor(c); patch.set_edgecolor("#4a5568")
    ax.set_xticks([1, 2]); ax.set_xticklabels(["未通过", "通过"], fontsize=9)
    ax.set_title(lab, fontsize=9)
axes[0].text(0.02, 0.02, "通过组 pLDDT 集中在 91.7–92.5；\n但个别失败设计 pLDDT 更高 → 不能当硬阈值",
             transform=axes[0].transAxes, fontsize=7.2, va="bottom", color=C_RED)
fig.suptitle("失败与通过：置信度、界面大小、氢键的分布差异", fontsize=10.5, x=0.01, ha="left")
fig.tight_layout(rect=[0, 0, 1, 0.94]); fig.savefig(os.path.join(OUT, "fig3_metrics.png")); plt.close(fig)

# --- Fig 4: stage 6 tiers
fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.4))
tiers = ["f015\n9/60 步", "f025\n15/60 步", "f035\n21/60 步"]
keep = [71.53, 65.28, 63.19]; same = [75.7, 20.1, 4.9]
ax = axes[0]
x = np.arange(3); w = 0.36
ax.bar(x - w/2, keep, w, color=C_BLUE, label="keep 率")
ax.bar(x + w/2, same, w, color="#f6ad55", label="序列与父本完全相同的比例")
for xi, a, b in zip(x, keep, same):
    ax.text(xi - w/2, a + 1.5, f"{a:.1f}%", ha="center", fontsize=8)
    ax.text(xi + w/2, b + 1.5, f"{b:.1f}%", ha="center", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(tiers, fontsize=9); ax.set_ylim(0, 90)
ax.set_ylabel("百分比（%）", fontsize=9); ax.legend(frameon=False, fontsize=8, loc="upper right")
ax.set_title("回退步数越多，序列改动越多，keep 率反而越低", fontsize=10, loc="left")

ax = axes[1]
d = {"f015": [], "f025": [], "f035": []}
for r in rows: pass
# stage6 d_ipae medians from summary
med = [0.0450, 0.0725, 0.0700]; rmsdmed = [0.1855, 0.1716, 0.2142]
ax.bar(x - w/2, med, w, color=C_RED, label="中位 Δmin_ipae（Å，正=变差）")
ax.bar(x + w/2, rmsdmed, w, color="#9f7aea", label="中位 ΔRMSD（Å，正=变差）")
for xi, a, b in zip(x, med, rmsdmed):
    ax.text(xi - w/2, a + 0.005, f"+{a:.3f}", ha="center", fontsize=7.5)
    ax.text(xi + w/2, b + 0.005, f"+{b:.3f}", ha="center", fontsize=7.5)
ax.set_xticks(x); ax.set_xticklabels(tiers, fontsize=9); ax.set_ylim(0, 0.27)
ax.set_ylabel("Δ 中位数", fontsize=9); ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax.set_title("但中位子代比父本略差：改进是少数，退化是多数", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig4_refine.png")); plt.close(fig)

# --- Fig 5: epitope footprint
res_all = list(range(8, 90))
pass_freq = {80: 12, 34: 12, 33: 12, 79: 12, 57: 12, 32: 12, 82: 12, 78: 12, 85: 12, 30: 12,
             81: 12, 87: 12, 9: 12, 31: 12, 86: 11, 11: 11, 29: 11, 56: 8}
fail_freq = {32: 30, 57: 30, 33: 29, 34: 28, 79: 28, 80: 24, 31: 23, 81: 19, 78: 17, 30: 14,
             56: 12, 29: 7, 58: 5, 85: 4, 82: 4, 87: 4, 9: 4, 47: 3, 11: 3, 43: 2}
fig, ax = plt.subplots(figsize=(9.2, 3.6))
x = np.arange(len(res_all)); w = 0.42
ax.bar(x - w/2, [pass_freq.get(k, 0)/12*100 for k in res_all], w, color=C_BLUE, label="通过设计（n=12）被接触的频率")
ax.bar(x + w/2, [fail_freq.get(k, 0)/30*100 for k in res_all], w, color=C_GRAY, label="随机失败设计（n=30）被接触的频率")
for lo, hi, name in [(9, 11, "N端 β 链"), (29, 34, "BC 环"), (56, 57, "热点 P1"), (78, 87, "P2 及延伸")]:
    xs = [res_all.index(k) for k in res_all if lo <= k <= hi]
    ax.axvspan(min(xs)-0.5, max(xs)+0.5, color="#fefcbf", alpha=0.45, zorder=0)
    ax.text((min(xs)+max(xs))/2, 104, name, ha="center", fontsize=7.5, color="#744210")
ax.set_xticks(x); ax.set_xticklabels([str(k) for k in res_all], fontsize=6)
ax.set_xlabel("CD3ε（E 链）残基编号", fontsize=9); ax.set_ylabel("被接触频率（%）", fontsize=9)
ax.set_ylim(0, 115); ax.legend(frameon=False, fontsize=8, loc="upper right")
ax.set_title("所有通过的 VHH 落在同一表位面：E29–34 / 56–57 / 78–87，完全不碰 CD3δ（D 链）", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig5_epitope.png")); plt.close(fig)
print("done", os.listdir(OUT))
