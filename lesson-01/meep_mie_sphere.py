"""
meep_mie_sphere.py — 第6回 課題1: 自由空間の誘電体球の散乱を FDTD (MEEP) で計算し、Mie 厳密解と比較する

構成は MEEP 公式チュートリアル "Mie Scattering of a Lossless Dielectric Sphere" に沿っています。
Mie の基準値は同じフォルダの mie_reference.py（依存: numpy のみ）で計算します。

実行例:
    python meep_mie_sphere.py                    # 解像度 15（お試し・数分〜十数分）
    python meep_mie_sphere.py -res 25            # 解像度 25（精度確認用）
    mpirun -np 8 python meep_mie_sphere.py -res 25   # 並列版 MEEP の場合

出力:
    mie_sphere_res{res}.npz  … 周波数・サイズパラメータ・Qsca(MEEP)・Qsca(Mie)
    mie_sphere_res{res}.png  … 比較グラフ

■ 単位について（第5回の「x と m だけで決まる」がここで効きます）
  MEEP は長さの単位 a を自分で決めます。ここでは a = 球の半径 r（r = 1）。
  周波数 f は c/a 単位なので、真空中の波長は λ = 1/f（a 単位）。
  サイズパラメータ x = 2πr/λ = 2π f。
  例: x = 3 の結果は「r = 50 nm, λ = 105 nm」にも「r = 1 µm, λ = 2.09 µm」にもそのまま当てはまります。
"""
import argparse
import numpy as np
import meep as mp

from mie_reference import bhmie

p = argparse.ArgumentParser()
p.add_argument("-res", type=int, default=15, help="解像度（a あたりの格子数）")
p.add_argument("-n", type=float, default=2.0, help="球の屈折率（吸収なし）")
p.add_argument("-nfrq", type=int, default=50, help="計算する周波数点数")
args = p.parse_args()

# ---------------- パラメータ ----------------
r = 1.0                         # 球の半径（= 長さの単位 a）
n_sphere = args.n
wvl_min = 2 * np.pi * r / 10    # x = 10 に対応
wvl_max = 2 * np.pi * r / 2     # x = 2 に対応
frq_min, frq_max = 1 / wvl_max, 1 / wvl_min
frq_cen = 0.5 * (frq_min + frq_max)
dfrq = frq_max - frq_min
nfrq = args.nfrq

resolution = args.res
dpml = 0.5 * wvl_max            # PML の厚さ（最長波長の半分）
dair = 0.5 * wvl_max            # 球と PML の間の空気層
s = 2 * (dpml + dair + r)       # 立方体の計算領域の一辺
cell_size = mp.Vector3(s, s, s)
pml_layers = [mp.PML(thickness=dpml)]

# 光源: x の負側から +x 方向へ進む平面波（Ez 偏光）。
# 光源面が PML まで伸びているので is_integrated=True が必要。
sources = [mp.Source(mp.GaussianSource(frq_cen, fwidth=dfrq, is_integrated=True),
                     center=mp.Vector3(-0.5 * s + dpml),
                     size=mp.Vector3(0, s, s),
                     component=mp.Ez)]

# 対称性を使うと計算量が 1/4 になる（Ez 偏光・+x 進行なので y 面は偶、z 面は奇）
symmetries = [mp.Mirror(mp.Y), mp.Mirror(mp.Z, phase=-1)]


def flux_box(sim):
    """球を囲む 6 面のフラックスモニタ（一辺 2r の立方体）"""
    faces = []
    for c, sz in [(mp.Vector3(x=-r), mp.Vector3(0, 2 * r, 2 * r)),
                  (mp.Vector3(x=+r), mp.Vector3(0, 2 * r, 2 * r)),
                  (mp.Vector3(y=-r), mp.Vector3(2 * r, 0, 2 * r)),
                  (mp.Vector3(y=+r), mp.Vector3(2 * r, 0, 2 * r)),
                  (mp.Vector3(z=-r), mp.Vector3(2 * r, 2 * r, 0)),
                  (mp.Vector3(z=+r), mp.Vector3(2 * r, 2 * r, 0))]:
        faces.append(sim.add_flux(frq_cen, dfrq, nfrq, mp.FluxRegion(center=c, size=sz)))
    return faces


# ---------------- 1回目: 球なし（入射光だけ）----------------
sim = mp.Simulation(resolution=resolution, cell_size=cell_size, boundary_layers=pml_layers,
                    sources=sources, symmetries=symmetries)
box0 = flux_box(sim)
sim.run(until_after_sources=10)

freqs = np.array(mp.get_flux_freqs(box0[0]))
incident_data = [sim.get_flux_data(b) for b in box0]   # 入射場を記録（2回目で差し引く）
incident_flux = np.array(mp.get_fluxes(box0[0]))       # x1 面を通る入射パワー
sim.reset_meep()

# ---------------- 2回目: 球あり（散乱場だけを測る）----------------
geometry = [mp.Sphere(material=mp.Medium(index=n_sphere), center=mp.Vector3(), radius=r)]
sim = mp.Simulation(resolution=resolution, cell_size=cell_size, boundary_layers=pml_layers,
                    sources=sources, symmetries=symmetries, geometry=geometry)
box = flux_box(sim)
for b, d in zip(box, incident_data):
    sim.load_minus_flux_data(b, d)                     # 入射場を差し引く → モニタは散乱場のみ
sim.run(until_after_sources=100)

f = [np.array(mp.get_fluxes(b)) for b in box]
# 箱から外へ出ていく正味の散乱パワー（-x面と+x面などで向きの符号が逆）
scatt_power = -f[0] + f[1] - f[2] + f[3] - f[4] + f[5]

intensity = incident_flux / (2 * r) ** 2               # 入射光の強度（単位面積あたりのパワー）
sigma_sca = scatt_power / intensity                    # 散乱断面積
qsca_meep = sigma_sca / (np.pi * r ** 2)

x = 2 * np.pi * r * freqs
qsca_mie = np.array([bhmie(xi, n_sphere).qsca for xi in x])
rel_err = np.abs(qsca_meep - qsca_mie) / qsca_mie

if mp.am_master():
    print(f"\nresolution = {resolution}, n = {n_sphere}")
    print(f"相対誤差: 平均 {rel_err.mean() * 100:.2f}%, 最大 {rel_err.max() * 100:.2f}%")
    np.savez(f"mie_sphere_res{resolution}.npz", freqs=freqs, x=x,
             qsca_meep=qsca_meep, qsca_mie=qsca_mie)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 1, figsize=(7, 7), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
    ax[0].plot(x, qsca_mie, "k-", lw=2, label="Mie (exact)")
    ax[0].plot(x, qsca_meep, "o", ms=4, label=f"MEEP (res={resolution})")
    ax[0].set_ylabel("Q_sca")
    ax[0].legend()
    ax[0].set_title(f"Dielectric sphere n={n_sphere}: MEEP vs Mie")
    ax[1].plot(x, rel_err * 100, "r.-")
    ax[1].set_xlabel("size parameter x = 2πr/λ")
    ax[1].set_ylabel("error (%)")
    for a_ in ax:
        a_.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f"mie_sphere_res{resolution}.png", dpi=150)
    print(f"保存: mie_sphere_res{resolution}.png / .npz")
