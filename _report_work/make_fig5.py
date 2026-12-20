import json, os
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
D = json.load(open(r"D:\OO\H200\CD3-VHH\_report_work\contact_counts.json"))
C_BLUE, C_GRAY, C_RED = "#2b6cb0", "#a0aec0", "#c53030"

fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.8))
ax = axes[0]
res = list(range(5, 92)); w = 0.42; x = np.arange(len(res))
pv = [D["pass"]["E"].get(str(k), 0)/12*100 for k in res]
fv = [D["fail"]["E"].get(str(k), 0)/30*100 for k in res]
ax.bar(x - w/2, pv, w, color=C_BLUE, label="通过设计（n=12）")
ax.bar(x + w/2, fv, w, color=C_GRAY, label="随机失败设计（n=30）")
for hx, lab in [(34, "P1\nE56"), (57, "P2\nE79"), (83, "P3\nE105")]:
    xi = res.index(hx)
    ax.axvline(xi, color=C_RED, ls=":", lw=1.0)
    ax.text(xi + 0.4, 108, lab, color=C_RED, fontsize=7.2, va="top")
ax.set_xticks(x[::5]); ax.set_xticklabels([str(k) for k in res[::5]], fontsize=7)
ax.set_xlabel("CD3ε 残基（模型编号；原始编号 +22）", fontsize=8.5)
ax.set_ylabel("被接触频率（%）", fontsize=8.5)
ax.set_ylim(0, 118); ax.legend(frameon=False, fontsize=7.5, loc="upper left")
ax.set_title("A｜靶点侧：通过者接触更集中、更深", fontsize=9.5, loc="left")

ax = axes[1]
hres = list(range(28, 116)); x = np.arange(len(hres))
pv = [D["pass"]["H"].get(str(k), 0)/12*100 for k in hres]
fv = [D["fail"]["H"].get(str(k), 0)/30*100 for k in hres]
ax.bar(x - w/2, pv, w, color=C_BLUE, label="通过设计（n=12）")
ax.bar(x + w/2, fv, w, color=C_GRAY, label="随机失败设计（n=30）")
for lo, hi, lab in [(26, 35, "CDR1"), (44, 47, "FR2\nhallmark"), (50, 61, "CDR2"), (96, 108, "CDR3")]:
    xs = [hres.index(k) for k in hres if lo <= k <= hi]
    ax.axvspan(min(xs)-0.5, max(xs)+0.5, color="#ebf8ff", alpha=0.6, zorder=0)
    ax.text((min(xs)+max(xs))/2, 106, lab, ha="center", fontsize=7, color="#2c5282")
ax.set_xticks(x[::5]); ax.set_xticklabels([str(k) for k in hres[::5]], fontsize=7)
ax.set_xlabel("VHH 残基编号", fontsize=8.5); ax.set_ylim(0, 118)
ax.set_title("B｜结合侧：通过者用同一套“爪形”位点", fontsize=9.5, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(OUT, "fig5_epitope.png")); plt.close(fig)
print("ok")
