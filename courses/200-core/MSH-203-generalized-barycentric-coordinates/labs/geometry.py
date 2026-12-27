"""二维严格凸四边形。数组的最后一维为平面坐标。"""

import numpy as np
from fealpy.backend import backend_manager as bm
from fealpy.mesh import QuadrangleMesh

bm.set_backend("numpy")

SQUARE = np.array([[0.0, 0], [1, 0], [1, 1], [0, 1]])
V = np.array([[0.0, 0], [2, 0], [3, 2], [0, 1]])
CASES = {
    "square": SQUARE,
    "parallel": np.array([[0.0, 0], [2, 0], [2.4, 1], [0.4, 1]]),
    "trapezoid": np.array([[0.0, 0], [2, 0], [3, 1], [0, 1]]),
    "general": V,
    **{
        f"thin{j}": np.array([[0.0, 0], [1, 0], [1, 10.0 ** (-j)], [0, 1]])
        for j in (2, 4, 6)
    },
}


def cross(a, b):
    return a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]


def edges(v):
    if v.shape != (4, 2) or not np.isfinite(v).all():
        raise ValueError("需要四个有限的二维顶点")
    e = bm.roll(v, -1, axis=0) - v
    c = cross(bm.roll(e, 1, axis=0), e) / 2
    if np.any(c <= 0):
        raise ValueError("顶点须逆时针且严格凸，不能重合或共线")
    return e, c


def reference(z):
    x, y = z.T
    L = np.stack([(1 - x) * (1 - y), x * (1 - y), x * y, (1 - x) * y], 1)
    G = np.stack(
        [np.stack([y - 1, 1 - y, y, -y], 1), np.stack([x - 1, -x, x, 1 - x], 1)], 2
    )
    return L, G


def fe_grid(v, n):
    """FEALPy 返回的点按 ξ 外循环、η 内循环排列。"""
    edges(v)
    m = QuadrangleMesh(v, np.array([[0, 1, 2, 3]], dtype=np.int64))
    t = np.linspace(0, 1, n)
    b = np.stack([1 - t, t], 1)
    bc = (b, b)
    order = [0, 2, 3, 1]
    return (
        m.bc_to_point(bc)[0],
        m.shape_function(bc)[:, order],
        m.grad_shape_function(bc, variables="x")[0][:, order, :],
    )


def q1(v, p, limit=30):
    """从参考中心开始，逐点作 Newton 迭代；失败不裁剪。"""
    edges(v)
    z = np.full(p.shape, 0.5)
    scale = np.linalg.norm(np.ptp(v, axis=0))
    counts = np.zeros(len(p), int)
    for k in range(limit + 1):
        L, H = reference(z)
        r = p - L @ v
        J = v.T @ H
        step = np.linalg.solve(J, r[..., None])[..., 0]
        active = (np.abs(step).max(1) > 2e-14) | (np.abs(r).max(1) > 2e-14 * scale)
        if not active.any():
            break
        if k == limit:
            raise RuntimeError(
                f"Newton 未收敛，点 {p[active][0]}，残差 {np.max(abs(r))}"
            )
        z[active] += step[active]
        counts[active] += 1
    if (
        not np.isfinite(z).all()
        or np.any((z < -1e-9) | (z > 1 + 1e-9))
        or np.any(np.linalg.det(J) <= 0)
    ):
        raise ValueError("逆映射越界或方向错误")
    return L, H @ np.linalg.inv(J), counts


def wach(v, p, log=False):
    """多项式权重用于闭单元。log=True 只供内部点独立核对。"""
    e, c = edges(v)
    d = bm.stack([-e[:, 1], e[:, 0]], axis=1) / 2
    A = bm.sum((p[:, None, :] - v) * d, axis=2)
    i = np.arange(4)
    if log:
        if np.any(A <= 0):
            raise ValueError("对数形式限于内部")
        w = c / (A[:, i - 1] * A)
        g = -d[None, :, :] / A[:, :, None]
        dw = w[:, :, None] * (g + bm.roll(g, 1, axis=1))
    else:
        j, k = (i + 1) % 4, (i + 2) % 4
        w = c * A[:, j] * A[:, k]
        dw = c[:, None] * (A[:, j, None] * d[k] + A[:, k, None] * d[j])
    W = bm.sum(w, axis=1, keepdims=True)
    L = w / W
    G = (dw - L[:, :, None] * bm.sum(dw, axis=1, keepdims=True)) / W[:, :, None]
    return L, G


def bubble(x, y, t):
    return np.array([1 - x - y + t, x - t, t, y - t])
