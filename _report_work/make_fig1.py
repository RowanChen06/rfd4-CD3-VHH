import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
for name in ("Microsoft YaHei", "SimHei", "DengXian"):
    try:
        font_manager.findfont(name, fallback_to_default=False)
        plt.rcParams["font.sans-serif"] = [name]; break
    except Exception:
        continue
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 200; plt.rcParams["savefig.dpi"] = 200
plt.rcParams["axes.spines.top"] = False; plt.rcParams["axes.spines.right"] = False
OUT = r"D:\OO\H200\CD3-VHH\_report_work\fig"
C_BLUE, C_GRAY = "#2b6cb0", "#e2e8f0"

labels = ["阶段3 首轮 pilot（账本）\n7框架×2表位×1种子",
          "阶段3 复跑（未入账）\n7框架×2表位×5种子",
          "阶段4+5 扩产与评估\n5批×100 设计",
          "阶段6 精修\n12父本×3档×12复制"]
total = [14, 70, 500, 432]
ok = [1, 1, 12, 288]
notes = ["通过 1（双判据）", "仅 ppi 判据 1 个", "通过 12（2.4%）", "keep 288（66.7%）"]

fig, ax = plt.subplots(figsize=(7.8, 3.9))
y = np.arange(len(labels))[::-1]
ax.barh(y, total, color=C_GRAY, height=0.55, label="投料 / 产出数")
ax.barh(y, ok, color=C_BLUE, height=0.55, label="通过 / keep 数")
for yi, t, o, n in zip(y, total, ok, notes):
    ax.text(t + 8, yi, f"{o} / {t}   {n}", va="center", fontsize=8.6, color="#2d3748")
ax.set_yticks(y); ax.set_yticklabels(labels, fontsize=8.4)
ax.set_xlim(0, 640); ax.set_xlabel("设计数", fontsize=9)
ax.legend(frameon=False, fontsize=8, loc="upper right", bbox_to_anchor=(1.0, 1.03), ncol=2)
ax.set_title("筛选漏斗：每一段都掉一个数量级", fontsize=11, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig1_funnel.png")); plt.close(fig)
print("ok")
