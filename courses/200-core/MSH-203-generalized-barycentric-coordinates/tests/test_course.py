import numpy as np
import pytest
from labs.geometry import CASES, V, SQUARE, edges, fe_grid, q1, wach, bubble
from labs.run import target
from numpy.testing import assert_allclose as close


@pytest.mark.parametrize("name", list(CASES))
def test_fealpy_and_identities(name):
    v = CASES[name]
    p, f, h = fe_grid(v, 11)
    a, b, k = q1(v, p)
    c, d = wach(v, p)
    tol = 2e-8 if name.startswith("thin") else 1e-10
    close(a, f, atol=tol, rtol=0)
    close(b, h, atol=tol, rtol=0)
    for L, G in [(a, b), (c, d)]:
        assert L.min() > -1e-10
        close(L[[0, 110, 120, 10]], np.eye(4), atol=1e-10)
        close(L.sum(1), 1, atol=1e-10, rtol=0)
        close(L @ v, p, atol=1e-10, rtol=0)
        close(G.sum(1), 0, atol=tol)
        close(v.T @ G, np.broadcast_to(np.eye(2), (len(p), 2, 2)), atol=tol, rtol=0)
    mask = np.indices((11, 11)).reshape(2, -1)
    boundary = ((mask == 0) | (mask == 10)).any(0)
    close(a[boundary], c[boundary], atol=tol, rtol=0)
    if name != "general":
        close(a, c, atol=tol, rtol=0)
    else:
        assert abs(a - c).max() > 0.016
    for x, y in zip(wach(v, p[~boundary], True), (c, d)):
        close(x, y[~boundary], atol=tol, rtol=0)


def test_hand_values():
    p = V.mean(0, keepdims=True)
    L, G, _ = q1(V, p)
    close(G[0].T, np.array([[-1, 2, 1, -2], [-2, -3, 2, 3]]) / 7)
    W = wach(V, p)[0]
    close(W[0], np.array([72, 80, 75, 81]) / 308)
    close(np.linalg.norm((L - W) @ target("move", 1)), 1 / 154)
    for fn in (q1, wach):
        close(
            fn(CASES["trapezoid"], np.array([[1.0, 0.25]]))[0][0],
            np.array([15, 12, 4, 5]) / 36,
        )
    assert bubble(0.5, 0.5, 0.5)[2] - bubble(0.5, 0.5, 0)[2] == 0.5


@pytest.mark.parametrize("fn", [q1, wach])
def test_fd_and_motion(fn):
    p = np.array([[1.25, 0.75], [0.7, 0.37], [1.8, 0.43]])
    L, G = fn(V, p)[:2]
    for j, u in enumerate(np.eye(2) * 1e-5):
        fd = (fn(V, p + u)[0] - fn(V, p - u)[0]) / 2e-5
        close(fd, G[:, :, j], atol=1e-9, rtol=0)
    for t in (0, 0.42, 1):
        close(np.linalg.det(target("move", t).T @ G), 1 + t * G[:, 2, 0])
    e, _ = edges(V)
    mid = V + e / 2
    step = 1e-4 * e
    fd = (fn(V, mid + step)[0] - fn(V, mid - step)[0]) / 2e-4
    close(fd, np.einsum("ijk,ik->ij", fn(V, mid)[1], e), atol=1e-9)


def test_invalid():
    for v in [
        V[::-1],
        V[[0, 0, 2, 3]],
        target("collapse", 0.84),
        np.array([[0.0, 0], [1, 0], [2, 0], [0, 1]]),
    ]:
        with pytest.raises(ValueError):
            edges(v)
    with pytest.raises(ValueError):
        q1(SQUARE, np.array([[2.0, 0]]))
    with pytest.raises(RuntimeError):
        q1(V, V, 0)


def test_experiments():
    import csv, json
    from labs.run import OUT

    s = json.loads((OUT / "summary.json").read_text(encoding="utf8"))
    assert s["ex01"]["reconstruct"] < 1e-10 and s["ex02"]["center_gap"] == 0.5
    assert s["ex03"]["max_regular"] < 1e-10
    assert max(s["ex04"].values()) < 1e-9
    assert s["ex05"]["det_error"] < 1e-10
    assert s["ex05"]["first_invalid"]["t"] == 0.84
    with (OUT / "motion.csv").open(encoding="utf8") as f:
        rows = list(csv.DictReader(f))
    for n in ("21", "41", "81"):
        end = [
            float(r["center_x"])
            for r in rows
            if r["n"] == n and r["path"] == "move" and float(r["t"]) == 1
        ]
        close(end, [1.5, 115 / 77])
        assert all(float(r["min_det"]) > 0 for r in rows if r["n"] == n)
