"""Standalone generator for Track B (2D): N=1900, M=3900, phi=0.689243758."""
from cert_builder import (
    enumerate_contacts,
    solve_stress_certificate,
    check_rigidity_fast,
    compute_phi,
    save_packing,
)

G = [[2, 1], [1, 2]]
D = 2


def main():
    k = 25
    L = [[2 * k, 0], [2, 2 * k]]
    diag = {(i, i) for i in range(1, 2 * k, 2)}

    C = []
    for x in range(2 * k):
        for y in range(2 * k):
            if (x % 2 == 1 and y % 2 == 1) and (x, y) not in diag:
                continue
            C.append([x, y])

    ok, contacts = enumerate_contacts(G, L, C, D)
    assert ok, "Overlap detected"

    ok_rig, msg = check_rigidity_fast(G, L, C, contacts, check_bloch=True)
    assert ok_rig, f"Rigidity failed: {msg}"

    w_int = solve_stress_certificate(G, L, C, contacts, lp_only=False)
    assert w_int is not None, "Stress certificate failed"

    phi = compute_phi(G, L, len(C), D)
    print(f"Track B: N={len(C)}, M={len(contacts)}, phi={phi:.9f}")
    save_packing("submission/packing2d.json", 2, G, L, C, contacts, w_int)


if __name__ == "__main__":
    main()
