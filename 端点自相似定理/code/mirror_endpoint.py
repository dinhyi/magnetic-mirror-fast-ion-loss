"""磁镜损失锥闭合处的能谱指数。仅作无能量扩散的模型检验。

在端点自相似定理目录执行 python code/mirror_endpoint.py
依赖 Python 3.10+、NumPy、SciPy。默认结果为data 目录下的 mirror_endpoint.csv。

中面动能 E 从 E0=2Φ 降至势垒能量 Φ，dE/dt = -g，g 和 ν 均为正常数。
俯仰角余弦为 μ，在半区 0 <= μ <= b(E) 上直接求解原始方程
    f_t = ν ∂μ[(1-μ²) ∂μ f],  f_μ(t,0)=0,  f(t,b)=0,
    b² = 1 - (1-Φ/E)/R,   a = g/(4RΦν).
取两半区对称，初始条件在正 μ 半区归一。输出通量 J 为每单位 νt
的损失概率，能谱为 νJ/g。常系数下二者的对数斜率相同。

这里不在方程里使用待检验的相似解。只在事后比较 Tricomi 函数的根
与逐十倍能量区间的通量斜率。极小能差用于检验数学极限，不能直接
当成有限能量扩散、有限飞行时间或有限探测分辨率下的物理预测。
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq
from scipy.special import hyperu


def predicted_exponent(a: float) -> float:
    """本次试算只考察 0<a<=1，此时第一根在 (0,1]。"""
    if not 0 < a <= 1:
        raise ValueError("This root bracket is for 0 < a <= 1 only.")
    if a == 1:
        return 1.0  # U(-1,1,z) = z-1
    return brentq(lambda gamma: hyperu(-gamma, 1.0, a), 0.0, 1.0)


def angular_operator(q: float, u: np.ndarray, a: float, mirror_ratio: float):
    """返回无量纲时间 q 下的三对角算子、单边通量系数和 b。

    s = ν(E-Φ)/g，q = -ln(s/s0)，r = 1-μ，Y = -ln(1-b)，
    u = 1+ln(r)/Y。u=0 为吸收边界，u=1 为镜像对称面。
    V = dY/dq。变换后仍保留完整的 1-μ² 系数，
    f_q = (2s/r-s) f_uu/Y² - [s+V(1-u)] f_u/Y。
    """
    relative_gap = np.exp(-q)  # (E-Φ)/Φ
    s = relative_gap / (4 * mirror_ratio * a)
    one_minus_b_squared = relative_gap / (mirror_ratio * (1 + relative_gap))
    b = np.sqrt(1 - one_minus_b_squared)
    # 避免在 b 接近 1 时直接相减
    boundary_r = one_minus_b_squared / (1 + b)
    width = -np.log(boundary_r)
    width_rate = (1 + b) / (2 * b * (1 + relative_gap))
    r = np.exp((u - 1) * width)
    n = len(u)
    second = (2 * s / r - s) * (n / width) ** 2
    first = -(s + width_rate * (1 - u)) * n / (2 * width)

    # scipy.linalg.solve_banded 格式。已消去 u=0 处为零的函数值。
    operator = np.zeros((3, n))
    operator[0, 1:] = second[:-1] + first[:-1]
    operator[1, :] = -2 * second
    operator[2, :-1] = second[1:] - first[1:]
    operator[2, -2] = 2 * second[-1]  # u=1 对称延拓
    flux_factor = (1 + b) * n / width
    return operator, flux_factor, b


def solve_flux(a: float, mirror_ratio: float, n: int, initial: str) -> np.ndarray:
    """用 n 个空间间隔和每十倍能差 n/3 个时间步解出九个端点通量。"""
    steps_per_decade = n // 3
    step = np.log(10) / steps_per_decade
    u = np.arange(1, n + 1) / n
    previous, _, b0 = angular_operator(0.0, u, a, mirror_ratio)
    if initial == "uniform":
        f = np.full_like(u, 1 / b0)
    elif initial == "parabolic":
        mu = 1 - (1 - b0) ** (1 - u)
        f = 1.5 * (1 - (mu / b0) ** 2) / b0
    else:
        raise ValueError(f"Unknown initial condition {initial}")

    flux = []
    for k in range(1, 9 * steps_per_decade + 1):
        operator, factor, _ = angular_operator(k * step, u, a, mirror_ratio)
        # 最初六步后向 Euler 抑制均匀初值在吸收边界处的不相容振荡。
        # 后续用 Crank–Nicolson，左右两侧算子分别在新旧时间取值。
        theta = 1.0 if k <= 6 else 0.5
        lhs = -step * theta * operator
        lhs[1, :] += 1
        explicit = (1 - theta) * step
        rhs = f + explicit * previous[1, :] * f
        rhs[:-1] += explicit * previous[0, 1:] * f[1:]
        rhs[1:] += explicit * previous[2, :-1] * f[:-1]
        f = solve_banded((1, 1), lhs, rhs)
        previous = operator
        if k % steps_per_decade == 0:
            # J = -(1-b²) f_μ(b) = (1+b) f_u(0)/Y，采用二阶单边差分。
            flux.append(factor * (2 * f[0] - 0.5 * f[1]))

    flux = np.asarray(flux)
    if not np.all(np.isfinite(flux) & (flux > 0)):
        raise ArithmeticError("Invalid flux encountered.")
    return flux


def convergence_rows():
    cases = [(4, "uniform", n) for n in (300, 600, 1200)]
    cases.append((15, "parabolic", 600))
    for a in (0.05, 0.25, 0.70, 1.0):
        for mirror_ratio, initial, n in cases:
            flux = solve_flux(a, mirror_ratio, n, initial)
            prediction = predicted_exponent(a)
            for k, slope in enumerate(-np.diff(np.log10(flux)), start=1):
                yield {
                    "a": a,
                    "R": mirror_ratio,
                    "initial": initial,
                    "N": n,
                    "steps_per_decade": n // 3,
                    "gap_over_Phi_start": 10.0 ** (-k),
                    "gap_over_Phi_end": 10.0 ** (-k - 1),
                    "flux_start": flux[k - 1],
                    "flux_end": flux[k],
                    "gamma_numerical": slope,
                    "gamma_predicted": prediction,
                    "absolute_error": abs(slope - prediction),
                }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=(Path(__file__).resolve().parents[1] / "data" / "mirror_endpoint.csv"))
    args = parser.parse_args()
    rows = list(convergence_rows())
    with args.out.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    print("a      R    N     gamma(U)   gamma(PDE)    gap/Phi 1e-5 to 1e-6")
    for row in rows:
        if row["gap_over_Phi_start"] == 1e-5:
            print(f"{row['a']:.2f}  {row['R']:2d}  {row['N']:4d}   "
                  f"{row['gamma_predicted']:.8f}  {row['gamma_numerical']:.8f}")
    print(f"{len(rows)} rows written to {args.out}")


if __name__ == "__main__":
    main()
