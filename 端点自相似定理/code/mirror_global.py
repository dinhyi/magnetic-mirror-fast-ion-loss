"""含能量扩散的方阱磁镜。直接在 (E, μ) 的完整俘获域内求稳态通量。

在端点自相似定理目录执行 python code/mirror_global.py
需要 Python 3.10+、NumPy 和 SciPy。同目录还需 mirror_endpoint.py，仅用于
事后计算预测指数。默认输出 data/mirror_global.csv。原表存在时用 --out 另存。

假定 dE/dt 漂移为 -g，能量扩散系数为 D（方差增长率为 2D），角扩散系数
为 ν，三者均为正常数。令 X=(E-Φ)g/D，r=1-μ，ε=D/(gΦ)，a=g/(4RΦν)。
对每单位 E、μ 的稳态密度求解

    f_XX + f_X + d ∂r[A(r) f_r] = 0,  d = ε/(4Ra),  A(r) = r(2-r).

0.5Φ 处移除，2Φ 处在俘获区维持密度 1。r=1 为对称面，r=0 取正则解。
当 E>=Φ 时存在吸收边界 r_b=1-sqrt(1-(1-Φ/E)/R)。其外向通量乘以
弧长元后，每单位 X 的谱为 J=[(r_b')²+d A(r_b)] f_r。归一为 J(X)/J(0)
后与每单位 E 的相对谱相同。没有给定近锥顶函数、相似解或匹配边界。

这是常系数、有限能区、给定高能端密度的验证。未计及真实碰撞系数、
有限飞行时间、空间剖面、热粒子再注入或仪器分辨率。
"""

import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import hyp1f1

from mirror_endpoint import predicted_exponent


def make_grid(a: float, mirror_ratio: float, epsilon: float, resolution: int):
    """正 X 的每一个能量节点都有一个对应的角网格节点恰落在边界上。"""
    scale = a / 8
    high = np.arcsinh(1 / (epsilon * scale))
    low = np.arcsinh(-0.5 / (epsilon * scale))
    m = int(np.ceil(resolution * high))
    x_positive = scale * np.sinh(np.linspace(0, high, m + 1))
    x_negative = scale * np.sinh(np.linspace(low, 0, m + 1))
    x = np.concatenate((x_negative[:-1], x_positive))

    gap = epsilon * x_positive
    one_minus_b_squared = gap / (mirror_ratio * (1 + gap))
    b = np.sqrt(1 - one_minus_b_squared)
    boundary_r = one_minus_b_squared / (1 + b)
    derivative = epsilon / (2 * mirror_ratio * b * (1 + gap) ** 2)

    # 继续覆盖到 μ=0。先缓慢加大间距，随后线性延拓。
    extra = 5 * resolution
    fraction = np.arange(1, extra + 1) / (4 * resolution * mirror_ratio)
    transition = 1 - (1 - boundary_r[-1]) * np.exp(-fraction)
    tail = np.linspace(transition[-1], 1, extra + 1)[1:]
    r = np.concatenate((boundary_r, transition, tail))
    return x, r, derivative, m


def solve_global(a: float, mirror_ratio: float, epsilon: float, resolution: int):
    x, r, drdx, m = make_grid(a, mirror_ratio, epsilon, resolution)
    nx, nr = len(x), len(r)
    d = epsilon / (4 * mirror_ratio * a)
    energy, angle = np.indices((nx, nr))
    # i=m 时 X=0。i>=m 时 j=i-m 即为损失边界，取零值并从未知量中消去。
    interior = (energy > 0) & (energy < nx - 1) & (angle > energy - m)
    i, j = np.where(interior)
    size = len(i)
    indices = np.full(interior.shape, -1, dtype=int)
    indices[i, j] = np.arange(size)
    rows, columns, coefficients = [], [], []
    rhs = np.zeros(size)

    def add(neighbor_i, neighbor_j, weights):
        """将非零矩阵元加入稀疏矩阵。高能端含角点取值 1，其余定值边界为 0。"""
        neighbor = indices[neighbor_i, neighbor_j]
        keep = (neighbor >= 0) & (weights != 0)
        rows.append(np.flatnonzero(keep))
        columns.append(neighbor[keep])
        coefficients.append(weights[keep])
        source = neighbor_i == nx - 1
        rhs[source] -= weights[source]

    # 能量方向用 Scharfetter–Gummel 指数拟合通量，兼顾远离端点的粗网格。
    left_step = x[i] - x[i - 1]
    right_step = x[i + 1] - x[i]
    inverse_width = 2 / (left_step + right_step)
    left = inverse_width / np.expm1(np.minimum(left_step, 600))
    right = -inverse_width / np.expm1(-right_step)
    add(i - 1, j, left)
    add(i + 1, j, right)

    # 角方向的非等距三点差分。对称面取镜像，r=0 处算子简化为 2d f_r。
    previous = np.maximum(j - 1, 0)
    following = np.minimum(j + 1, nr - 1)
    h_left = r[j] - r[previous]
    h_right = r[following] - r[j]
    h_left[j == 0] = h_right[j == 0]
    h_right[j == nr - 1] = h_left[j == nr - 1]
    diffusivity = r[j] * (2 - r[j])
    gradient = 2 - 2 * r[j]
    down = d * (2 * diffusivity - gradient * h_right) / (h_left * (h_left + h_right))
    up = d * (2 * diffusivity + gradient * h_left) / (h_right * (h_left + h_right))
    up_two = np.zeros_like(up)
    down[j == nr - 1] *= 2
    up[j == nr - 1] = 0
    down[j == 0] = 0
    up[j == 0] = 2 * d * r[2] / (r[1] * (r[2] - r[1]))
    up_two[j == 0] = -2 * d * r[1] / (r[2] * (r[2] - r[1]))
    add(i, previous, down)
    add(i, following, up)
    add(i, np.minimum(j + 2, nr - 1), up_two)
    add(i, j, -(left + right + down + up + up_two))

    matrix = coo_matrix(
        (np.concatenate(coefficients), (np.concatenate(rows), np.concatenate(columns))),
        shape=(size, size),
    ).tocsc()
    values = spsolve(matrix, rhs)
    residual = np.linalg.norm(matrix @ values - rhs, np.inf)
    if not np.isfinite(values).all() or values.min() < -1e-7 or values.max() > 1 + 1e-7:
        raise ArithmeticError("Invalid density or violation of the maximum principle.")
    f = np.zeros(indices.shape)
    f[i, j] = values

    # 法向通量必须同时计入能量扩散与俯仰角扩散。避开高能端注入角点。
    k = np.arange(m)
    first_step = r[k + 1] - r[k]
    second_step = r[k + 2] - r[k]
    first_term = f[m + k, k + 1] * second_step / first_step
    second_term = f[m + k, k + 2] * first_step / second_step
    derivative = (first_term - second_term) / (second_step - first_step)
    flux = (drdx[k] ** 2 + d * r[k] * (2 - r[k])) * derivative
    if not np.isfinite(flux).all() or np.any(flux <= 0):
        raise ArithmeticError("Invalid loss spectrum.")
    return x[m + k], flux, size, residual


def compare():
    samples = np.array([0.1, 0.5, 1.0, 2.0, 5.0, 10.0])
    mirror_ratio = 4
    cases = [(0.25, 1e-3, n) for n in (6, 12, 24)]
    cases += [(a, 1e-3, 12) for a in (0.05, 0.70, 1.0)]
    cases += [(0.25, epsilon, 12) for epsilon in (1e-2, 1e-4)]
    for a, epsilon, resolution in cases:
        x, flux, size, residual = solve_global(a, mirror_ratio, epsilon, resolution)
        ratios = np.interp(samples, x, flux) / flux[0]
        gamma = predicted_exponent(a)
        predicted = hyp1f1(-gamma, 1, -samples)
        differences = np.abs(ratios / predicted - 1)
        print(f"a={a:.2f}  epsilon={epsilon:g}  n={resolution:2d}  dof={size:6d}  "
              f"max relative discrepancy={differences.max():.5%}", flush=True)
        for sample, ratio, theory, error in zip(samples, ratios, predicted, differences):
            yield {
                "a": a,
                "R": mirror_ratio,
                "D_over_gPhi": epsilon,
                "resolution": resolution,
                "unknowns": size,
                "linear_residual_inf": residual,
                "X": sample,
                "gap_over_Phi": epsilon * sample,
                "flux_at_X0": flux[0],
                "relative_flux_numerical": ratio,
                "relative_flux_predicted": theory,
                "absolute_relative_discrepancy": error,
            }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=(Path(__file__).resolve().parents[1] / "data" / "mirror_global.csv"))
    args = parser.parse_args()
    if args.out.exists():
        parser.error("Output already exists. Please use --out with a new file name.")
    rows = list(compare())
    with args.out.open("x", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} rows written to {args.out}")


if __name__ == "__main__":
    main()
