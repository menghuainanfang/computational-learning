"""从课程目录执行 python -m labs.run all。"""

import argparse, csv, json
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from fealpy.mesh import TriangleMesh
from .geometry import (
    V,
    SQUARE,
    CASES,
    fe_grid,
    edges,
    cross,
    q1,
    wach,
    bubble,
    reference,
)

BASE = Path(__file__).parent
OUT = BASE / "results"
OUT.mkdir(exist_ok=True)
(BASE.parent / "notes" / "figures").mkdir(exist_ok=True)


def table(name, rows):
    with (OUT / (name + ".csv")).open("w", newline="", encoding="utf8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def save(fig, name):
    fig.savefig(
        BASE.parent / "notes" / "figures" / (name + ".png"),
        dpi=155,
        bbox_inches="tight",
    )
    plt.close(fig)


def ex01():
    v = np.array([[0.0, 0], [2, 0.2], [0.4, 1.3]])
    m = TriangleMesh(v, np.array([[0, 1, 2]]))
    bc = np.array([[i, j, 40 - i - j] for i in range(41) for j in range(41 - i)]) / 40
    p = m.bc_to_point(bc)[0]
    r = v - p[:, None, :]
    a = cross(np.roll(r, -1, axis=1), np.roll(r, -2, axis=1)) / cross(
        v[1] - v[0], v[2] - v[0]
    )
    b = np.linalg.solve(
        np.vstack([v.T, np.ones(3)]), np.vstack([p.T, np.ones(len(p))])
    ).T
    fig, axes = plt.subplots(1, 3, figsize=(10, 3))
    for i, ax in enumerate(axes):
        ax.tricontourf(
            *p.T, a[:, i], levels=np.linspace(-1e-12, 1 + 1e-12, 13), cmap="viridis"
        )
        ax.set(aspect="equal", title=f"lambda {i+1}")
    save(fig, "triangle")
    return dict(
        points=len(p),
        area_solve=abs(a - b).max(),
        fe=abs(a - bc).max(),
        reconstruct=abs(a @ v - p).max(),
    )


def ex02():
    rows = []
    for t in np.linspace(0, 0.5, 5):
        L = bubble(0.5, 0.5, t)
        rows.append(dict(t=t, **{f"L{i+1}": x for i, x in enumerate(L)}, shift=L[2]))
    table("square", rows)
    return dict(center_gap=rows[-1]["shift"] - rows[0]["shift"])


def ex03():
    rows = []
    for name, v in CASES.items():
        n = 41
        p, f, h = fe_grid(v, n)
        a, b, k = q1(v, p)
        c, d = wach(v, p)
        i, j = np.indices((n, n)).reshape(2, -1)
        count = ((i == 0) | (i == n - 1)).astype(int) + ((j == 0) | (j == n - 1))
        size = np.linalg.norm(v[:, None] - v, axis=2).max()
        for method, L, G in [("Q1", a, b), ("W", c, d)]:
            err = np.stack(
                [
                    np.maximum(0, -L.min(1)),
                    abs(L.sum(1) - 1),
                    np.linalg.norm(L @ v - p, axis=1) / size,
                    np.linalg.norm(G.sum(1), axis=1) * size,
                    np.linalg.norm(v.T @ G - np.eye(2), axis=(1, 2)),
                ],
                1,
            )
            for group, label in enumerate(["inside", "edge", "vertex"]):
                mask = count == group
                z = err[mask]
                worst = p[mask][z.max(1).argmax()]
                rows.append(
                    dict(
                        case=name,
                        method=method,
                        region=label,
                        negative=z[:, 0].max(),
                        unity=z[:, 1].max(),
                        point=z[:, 2].max(),
                        zero=z[:, 3].max(),
                        identity=z[:, 4].max(),
                        worst_x=worst[0],
                        worst_y=worst[1],
                        gap=abs(a[mask] - c[mask]).max(),
                        iterations=k[mask].max(),
                        fe_L=abs(a[mask] - f[mask]).max(),
                        fe_G=abs(b[mask] - h[mask]).max(),
                        condition=np.linalg.cond(
                            v.T @ reference(f[mask] @ SQUARE)[1]
                        ).max(),
                    )
                )
        if name == "general":
            fig, axs = plt.subplots(3, 4, figsize=(12, 7), layout="constrained")
            for row, data, tag in zip(axs, [a, c, c - a], ["Q1", "W", "W - Q1"]):
                lim = np.max(abs(c - a))
                for m, ax in enumerate(row):
                    im = ax.tricontourf(
                        *p.T,
                        data[:, m],
                        levels=(
                            np.linspace(-lim, lim, 19)
                            if tag == "W - Q1"
                            else np.linspace(-1e-12, 1 + 1e-12, 19)
                        ),
                        cmap="RdBu_r" if tag == "W - Q1" else "viridis",
                    )
                    ax.set(aspect="equal", title=f"{tag} / {m+1}")
                fig.colorbar(im, ax=row.tolist(), shrink=0.75)
            save(fig, "comparison")
    table("coordinates", rows)
    return dict(
        max_regular=max(
            max(
                r[t]
                for t in [
                    "negative",
                    "unity",
                    "point",
                    "zero",
                    "identity",
                    "fe_L",
                    "fe_G",
                ]
            )
            for r in rows
            if not r["case"].startswith("thin")
        ),
        general_gap=max(r["gap"] for r in rows if r["case"] == "general"),
    )


def ex04():
    rows = []
    p = np.array([[1.25, 0.75], [0.7, 0.37], [1.8, 0.43]])
    e, _ = edges(V)
    radius = (cross(e, p[:, None] - V) / np.linalg.norm(e, axis=1)).min(1)
    fig, ax = plt.subplots(figsize=(7, 4))
    for tag, fn in [("Q1", q1), ("W", wach)]:
        g = fn(V, p)[1]
        prev = None
        errors = []
        for k in range(2, 25):
            h = radius[:, None] * 2.0 ** (-k)
            fd = np.stack(
                [
                    (fn(V, p + h * axis)[0] - fn(V, p - h * axis)[0]) / (2 * h)
                    for axis in np.eye(2)
                ],
                2,
            )
            err = abs(fd - g).max(axis=(1, 2))
            for i in range(len(p)):
                rows.append(
                    dict(
                        method=tag,
                        point=i,
                        x=p[i, 0],
                        y=p[i, 1],
                        k=k,
                        h=h[i, 0],
                        error=err[i],
                        order=(
                            np.log2(prev[i] / err[i])
                            if prev is not None and err[i] > 0
                            else ""
                        ),
                    )
                )
            prev = err
            errors.append(err.max())
        ax.semilogy(range(2, 25), errors, "o-", label=tag)
    ax.set(xlabel="k   (h = distance / 2^k)", ylabel="Maximum absolute error")
    ax.grid(alpha=0.2)
    ax.legend()
    save(fig, "difference")
    table("difference", rows)
    return {
        m: min(
            max(r["error"] for r in rows if r["method"] == m and r["k"] == k)
            for k in range(2, 25)
        )
        for m in ("Q1", "W")
    }


def target(path, t):
    v = V.copy()
    if path == "shift":
        return v + t * np.array([0.4, 0.3])
    if path == "affine":
        return (
            v @ np.array([[1 + 0.3 * t, 0.2 * t], [-0.1 * t, 1 - 0.2 * t]]).T + t * 0.1
        )
    v[2] += t * np.array([1.0, 0.0] if path == "move" else [-2.0, -2.0])
    return v


def ex05():
    rows = []
    failures = []
    display = {}
    dev = 0.0
    for n in (21, 41, 81):
        p, _, _ = fe_grid(V, n)
        for tag, fn in [("Q1", q1), ("W", wach)]:
            L, G = fn(V, p)[:2]
            if n == 21:
                display[tag] = np.round(
                    np.column_stack([p, L[:, 2], G[:, 2]]), 12
                ).tolist()
            for path in (
                ["shift", "affine", "move", "collapse"]
                if n == 21
                else ["move", "collapse"]
            ):
                for k in range(101):
                    t = k / 100
                    v = target(path, t)
                    try:
                        edges(v)
                    except ValueError:
                        failures.append(
                            dict(
                                path=path,
                                t=t,
                                vertex=v[2].tolist(),
                                reason="目标单元失去严格凸性",
                            )
                        )
                        break
                    J = v.T @ G
                    det = np.linalg.det(J)
                    sv = np.linalg.svd(J, compute_uv=False)
                    cond = np.divide(
                        sv[:, 0],
                        sv[:, 1],
                        out=np.full(len(p), np.inf),
                        where=sv[:, 1] > 0,
                    )
                    if path in ("move", "collapse"):
                        dev = max(dev, abs(det - (1 + G[:, 2] @ (v[2] - V[2]))).max())
                    else:
                        exact = (
                            p + t * np.array([0.4, 0.3])
                            if path == "shift"
                            else p
                            @ np.array(
                                [[1 + 0.3 * t, 0.2 * t], [-0.1 * t, 1 - 0.2 * t]]
                            ).T
                            + t * 0.1
                        )
                        assert abs(L @ v - exact).max() < 1e-10
                    idx = det.argmin()
                    rows.append(
                        dict(
                            n=n,
                            path=path,
                            method=tag,
                            t=t,
                            min_det=det[idx],
                            min_sigma=sv[:, 1].min(),
                            max_cond=cond.max(),
                            x=p[idx, 0],
                            y=p[idx, 1],
                            center_x=(L[len(p) // 2] @ v)[0],
                        )
                    )
    table("motion", rows)
    (OUT / "demo.html").write_text(
        (BASE / "demo.in")
        .read_text(encoding="utf8")
        .replace("DATA_HERE", json.dumps(display, separators=(",", ":"))),
        encoding="utf8",
    )
    return dict(first_invalid=failures[0], det_error=dev, frames=len(rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    tasks = {f"ex{i:02}": f for i, f in enumerate([ex01, ex02, ex03, ex04, ex05], 1)}
    ap.add_argument("task", choices=["all", *tasks], default="all", nargs="?")
    task = ap.parse_args().task
    result = {}
    for key, fn in tasks.items():
        if task in ("all", key):
            result[key] = fn()
            print(key, result[key], flush=True)
    if task == "all":
        (OUT / "summary.json").write_text(
            json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False),
            encoding="utf8",
        )
