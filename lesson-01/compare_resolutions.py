"""
compare_resolutions.py — 解像度を変えた複数の計算結果（mie_sphere_res*.npz）を重ねて、収束を確認する

使い方:
    python compare_resolutions.py            # カレントフォルダの mie_sphere_res*.npz をすべて読む
出力:
    convergence.png
"""
import glob
import re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

files = sorted(glob.glob("mie_sphere_res*.npz"), key=lambda f: int(re.findall(r"res(\d+)", f)[0]))
if not files:
    raise SystemExit("mie_sphere_res*.npz が見つかりません。先に meep_mie_sphere.py を実行してください。")

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
res_list, mean_err = [], []
for fn in files:
    d = np.load(fn)
    res = int(re.findall(r"res(\d+)", fn)[0])
    err = np.abs(d["qsca_meep"] - d["qsca_mie"]) / d["qsca_mie"]
    res_list.append(res)
    mean_err.append(err.mean() * 100)
    ax[0].plot(d["x"], d["qsca_meep"], ".-", ms=3, label=f"MEEP res={res}")
ax[0].plot(d["x"], d["qsca_mie"], "k-", lw=2, label="Mie (exact)")
ax[0].set_xlabel("size parameter x")
ax[0].set_ylabel("Q_sca")
ax[0].legend()
ax[0].grid(alpha=0.3)

ax[1].loglog(res_list, mean_err, "o-")
ax[1].set_xlabel("resolution (grid points per radius)")
ax[1].set_ylabel("mean relative error (%)")
ax[1].set_title("Convergence")
ax[1].grid(alpha=0.3, which="both")
if len(res_list) >= 2:
    slope = np.polyfit(np.log(res_list), np.log(mean_err), 1)[0]
    ax[1].text(0.05, 0.08, f"slope ≈ {slope:.2f}", transform=ax[1].transAxes)
    print(f"誤差の傾き（log-log）: {slope:.2f}")
for r_, e_ in zip(res_list, mean_err):
    print(f"res={r_:3d}: 平均相対誤差 {e_:.2f}%")
fig.tight_layout()
fig.savefig("convergence.png", dpi=150)
print("保存: convergence.png")
