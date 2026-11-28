"""
mie_reference.py — Mie 散乱の厳密解（Bohren & Huffman の BHMIE を numpy で移植）

依存: numpy のみ（PyMieScatt / miepython は不要）
第5回の教材ページ（ブラウザ版）と同じアルゴリズムです。

使い方:
    from mie_reference import bhmie
    r = bhmie(x=3.0, m=1.5)               # x: サイズパラメータ 2πa/λ, m: 相対屈折率（複素数可）
    r.qsca, r.qext, r.qabs, r.qback
    r = bhmie(3.0, 1.5, theta_deg=np.linspace(0, 180, 181))
    r.S1, r.S2                             # 散乱振幅（複素数の配列）

単体テスト:
    python mie_reference.py
"""
from dataclasses import dataclass
import numpy as np


@dataclass
class MieResult:
    qext: float
    qsca: float
    qabs: float
    qback: float
    g: float
    S1: np.ndarray | None = None
    S2: np.ndarray | None = None


def bhmie(x: float, m: complex, theta_deg=None) -> MieResult:
    m = complex(m)
    y = m * x
    xstop = x + 4.0 * x ** (1.0 / 3.0) + 2.0
    nstop = int(round(xstop))
    nmx = int(round(max(xstop, abs(y)))) + 15

    # 対数微分 D_n(mx) を下向き漸化式で計算（数値的に安定）
    D = np.zeros(nmx + 1, dtype=complex)
    for k in range(nmx, 1, -1):
        D[k - 1] = k / y - 1.0 / (D[k] + k / y)

    psi0, psi1 = np.cos(x), np.sin(x)
    chi0, chi1 = -np.sin(x), np.cos(x)
    xi1 = complex(psi1, -chi1)

    if theta_deg is not None:
        mu = np.cos(np.deg2rad(np.asarray(theta_deg, dtype=float)))
        S1 = np.zeros(mu.shape, dtype=complex)
        S2 = np.zeros(mu.shape, dtype=complex)
        pi0 = np.zeros(mu.shape)
        pi1 = np.ones(mu.shape)

    qsca = qext = 0.0
    sback = 0.0 + 0.0j
    g_sum = 0.0
    an_prev = bn_prev = 0.0 + 0.0j

    for n in range(1, nstop + 1):
        psi = (2 * n - 1) * psi1 / x - psi0
        chi = (2 * n - 1) * chi1 / x - chi0
        xi = complex(psi, -chi)

        ta = D[n] / m + n / x
        tb = D[n] * m + n / x
        an = (ta * psi - psi1) / (ta * xi - xi1)
        bn = (tb * psi - psi1) / (tb * xi - xi1)

        qsca += (2 * n + 1) * (abs(an) ** 2 + abs(bn) ** 2)
        qext += (2 * n + 1) * (an.real + bn.real)
        sback += (2 * n + 1) * (-1) ** n * (an - bn)
        # 非対称因子 g
        g_sum += (2 * n + 1) / (n * (n + 1)) * (an * np.conj(bn)).real
        if n > 1:
            g_sum += (n - 1) * (n + 1) / n * (an_prev * np.conj(an) + bn_prev * np.conj(bn)).real
        an_prev, bn_prev = an, bn

        if theta_deg is not None:
            fn = (2 * n + 1) / (n * (n + 1))
            p = pi1
            t = n * mu * p - (n + 1) * pi0
            S1 += fn * (an * p + bn * t)
            S2 += fn * (an * t + bn * p)
            pi1 = ((2 * n + 1) * mu * p - (n + 1) * pi0) / n
            pi0 = p

        psi0, psi1 = psi1, psi
        chi0, chi1 = chi1, chi
        xi1 = complex(psi1, -chi1)

    qsca *= 2.0 / x ** 2
    qext *= 2.0 / x ** 2
    qback = abs(sback) ** 2 / x ** 2
    g = 4.0 / (x ** 2 * qsca) * g_sum
    res = MieResult(qext=qext, qsca=qsca, qabs=qext - qsca, qback=qback, g=g)
    if theta_deg is not None:
        res.S1, res.S2 = S1, S2
    return res


def _self_test():
    ok = True

    def check(name, got, want, tol):
        nonlocal ok
        good = abs(got - want) <= tol
        ok &= good
        print(f"{'OK ' if good else 'NG '} {name:45s} got={got:.5f} want={want:.5f}")

    # 1) Bohren & Huffman の参照ケース
    r = bhmie(5.213, 1.55)
    check("BH reference Qsca (m=1.55, x=5.213)", r.qsca, 3.105, 2e-3)
    # 2) 非吸収なら Qext = Qsca
    check("lossless: Qext - Qsca", r.qext - r.qsca, 0.0, 1e-9)
    # 3) Rayleigh 極限
    x, m = 0.01, 1.5
    q_ray = 8 / 3 * x ** 4 * abs((m ** 2 - 1) / (m ** 2 + 2)) ** 2
    check("Rayleigh limit Qsca/Q_rayleigh", bhmie(x, m).qsca / q_ray, 1.0, 1e-3)
    # 4) 光学定理 Qext = 4/x^2 Re S(0) と角度積分（吸収体）
    x, m = 2.0, 5.6 + 3.0j
    th = np.linspace(0, 180, 4001)
    r = bhmie(x, m, th)
    check("optical theorem (m=5.6+3i, x=2)", 4 / x ** 2 * r.S1[0].real, r.qext, 1e-6)
    integ = np.trapezoid((abs(r.S1) ** 2 + abs(r.S2) ** 2) * np.sin(np.deg2rad(th)), np.deg2rad(th)) / x ** 2
    check("angular integral = Qsca", integ, r.qsca, 1e-4)
    # 5) ブラウザ版（第5回）と同じ値
    check("browser version: m=1.5, x=3 Qsca", bhmie(3.0, 1.5).qsca, 3.4181, 1e-4)
    print("\nALL PASSED" if ok else "\nSOME CHECKS FAILED")


if __name__ == "__main__":
    _self_test()
