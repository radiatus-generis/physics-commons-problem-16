"""Standalone generator for Track A (3D): N=998, V=1984, phi=0.372479601."""
import numpy as np
from cert_builder import (
    enumerate_contacts,
    solve_stress_certificate,
    check_rigidity_fast,
    compute_phi,
    save_packing,
)

G = [[2, 1, 1], [1, 2, 1], [1, 1, 2]]
D = 2


def is_pyrochlore(x: int, y: int, z: int) -> bool:
    return ((x % 2) + (y % 2) + (z % 2)) <= 1


def get_fundamental_domain(L):
    B = np.array(L, dtype=np.float64)
    Binv = np.linalg.inv(B)
    detL = abs(int(round(np.linalg.det(B))))
    pts = []
    seen = set()
    corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)]) @ np.array(L)
    lo = np.min(corners, axis=0) - 1
    hi = np.max(corners, axis=0) + 1
    for x in range(int(lo[0]), int(hi[0]) + 1):
        for y in range(int(lo[1]), int(hi[1]) + 1):
            for z in range(int(lo[2]), int(hi[2]) + 1):
                v = np.array([x, y, z])
                s = np.floor(v @ Binv + 1e-9).astype(int)
                r = tuple(int(w) for w in (v - s @ np.array(L)))
                if r not in seen:
                    seen.add(r)
                    pts.append(r)
    assert len(pts) == detL
    return pts


def main():
    M_int = [[1, 1, 0], [0, 2, 1], [2, 0, 123]]
    L = (2 * np.array(M_int)).tolist()
    all_pts = get_fundamental_domain(L)
    B = np.array(L, dtype=np.float64)
    Binv = np.linalg.inv(B)

    def red(p):
        v = np.array(p)
        s = np.floor(v @ Binv + 1e-9).astype(int)
        return tuple(int(w) for w in (v - s @ np.array(L)))

    ch1 = [red((1 + dx, 1, 1)) for dx in range(3)] + [red((3, 2, 1))]
    ch2 = [red((1, 1 + dy, 1)) for dy in range(5)] + [red((1, 5, 2))]
    extra = set(ch1 + ch2)
    pruned = {red((1, 4, 2)), red((2, 5, 2)), red((2, 2, 1))}

    C = [list(p) for p in all_pts if (is_pyrochlore(*p) or (p in extra)) and (p not in pruned)]
    ok, contacts = enumerate_contacts(G, L, C, D)
    assert ok, "Overlap detected"

    ok_rig, msg = check_rigidity_fast(G, L, C, contacts, check_bloch=True)
    assert ok_rig, f"Rigidity failed: {msg}"

    w_int = solve_stress_certificate(G, L, C, contacts, lp_only=False)
    assert w_int is not None, "Stress certificate failed"

    phi = compute_phi(G, L, len(C), D)
    print(f"Track A: N={len(C)}, M={len(contacts)}, phi={phi:.9f}")
    save_packing("submission/packing3d.json", 3, G, L, C, contacts, w_int)


if __name__ == "__main__":
    main()
