#!/usr/bin/env python3
import json, math, subprocess
import numpy as np
from fractions import Fraction
from functools import reduce
from pathlib import Path
from scipy.optimize import linprog

WORK = Path.home() / "openphysics-submissions" / "p16-work"
SUB = WORK / "submission"
CHECK = WORK / "task_pkg" / "tasks" / "jammed-packing-lowdensity" / "tests" / "check.py"

def solve_stresses(dim, G, lattice, centers, contacts):
    N, M = len(centers), len(contacts)
    L = np.array(lattice, dtype=float)
    C = np.array(centers, dtype=float)
    u = np.array([C[j] + np.array(sh, dtype=float) @ L - C[i] for i, j, sh in contacts])
    rows = []
    for i in range(N - 1):
        for d in range(dim):
            r = np.zeros(M)
            for idx, (bi, bj, _) in enumerate(contacts):
                if bi == i: r[idx] += u[idx, d]
                if bj == i: r[idx] -= u[idx, d]
            rows.append(r)
    G_inv = np.linalg.inv(np.array(G, dtype=float))
    for a in range(dim):
        for b in range(a, dim):
            if a == 0 and b == 0: continue
            ratio = G_inv[a, b] / G_inv[0, 0]
            rows.append(u[:, a] * u[:, b] - ratio * u[:, 0] * u[:, 0])
    A_eq = np.array(rows)
    res = linprog(np.ones(M), A_eq=A_eq, b_eq=np.zeros(len(rows)), bounds=[(1.0, None)] * M, method="highs")
    if not res.success:
        return None
    fracs = [Fraction(float(v)).limit_denominator(10000) for v in res.x]
    lcm_d = reduce(math.lcm, [f.denominator for f in fracs], 1)
    w = [max(1, int(round(f.numerator * (lcm_d // f.denominator)))) for f in fracs]
    g = reduce(math.gcd, w)
    return [x // g for x in w]

def build_2d(K=6):
    # Triangular lattice with G=[[2,1],[1,2]], reinforced kagome (keep x<2 or y<2 full; remove odd-odd elsewhere)
    G = [[2, 1], [1, 2]]
    lattice = [[K, 0], [0, K]]
    centers, idx_map = [], {}
    for x in range(K):
        for y in range(K):
            if x >= 2 and y >= 2 and (x % 2 == 1) and (y % 2 == 1):
                continue
            idx_map[(x, y)] = len(centers)
            centers.append([x, y])
    contacts = []
    for (x, y), i in idx_map.items():
        for dx, dy in [(1, 0), (0, 1), (-1, 1)]:
            nx, ny = (x + dx) % K, (y + dy) % K
            if (nx, ny) in idx_map:
                contacts.append((i, idx_map[(nx, ny)], [(x + dx - nx) // K, (y + dy - ny) // K]))
    w = solve_stresses(2, G, lattice, centers, contacts)
    if not w: return None
    return {"dim": 2, "gram": G, "lattice": lattice, "centers": centers,
            "contacts": [[i, j, sh[0], sh[1], wi] for (i, j, sh), wi in zip(contacts, w)]}

def build_3d(K=3, L=3):
    # FCC in hexagonal/rhombohedral integer basis: a1=(1,0,0), a2=(0,1,0) in-plane (G_xy=[[2,1],[1,2]]),
    # stacked along z with shift (1/3, 1/3) -> scale in-plane by 3 so all coords are exact integers!
    # Basis: e1=(3,0,0), e2=(0,3,0), e3=(1,1,1) with Q(dx,dy,dz) = 2*(dx^2 + dx*dy + dy^2) + 6*dz^2
    # Wait: in standard Cartesian FCC (G=I_3), orthogonal cell a1=[L,-L,0], a2=[L,L,-2L], a3=[2*K,2*K,2*K]:
    G = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    a1, a2, a3 = [L, -L, 0], [L, L, -2 * L], [2 * K, 2 * K, 2 * K]
    lattice = [a1, a2, a3]
    # Generate all FCC integer sites (x+y+z even) inside the fundamental cell [0,1)^3 of lattice
    L_mat = np.array(lattice, dtype=float)
    L_inv = np.linalg.inv(L_mat)
    bound = 2 * L + 2 * K + 2
    centers = []
    for x in range(-bound, bound + 1):
        for y in range(-bound, bound + 1):
            for z in range(-bound, bound + 1):
                if (x + y + z) % 2 != 0: continue
                frac = np.array([x, y, z], dtype=float) @ L_inv
                if np.all(frac >= -1e-9) and np.all(frac < 1.0 - 1e-9):
                    layer = (x + y + z) // 2
                    # Tunneled crystal: keep layer 0 complete; in layers > 0 remove 1/3 of sites ((x - y) % 3 == 0)
                    if layer != 0 and ((x - y) % 3 == 0):
                        continue
                    centers.append([x, y, z])
    c_map = {tuple(c): idx for idx, c in enumerate(centers)}
    L_int = np.array(lattice, dtype=int)
    contacts = []
    for i, c in enumerate(centers):
        for dx, dy, dz in [(1,1,0),(1,-1,0),(1,0,1),(1,0,-1),(0,1,1),(0,1,-1)]:
            tgt = np.array([c[0]+dx, c[1]+dy, c[2]+dz], dtype=int)
            for n1 in (-1, 0, 1):
                for n2 in (-1, 0, 1):
                    for n3 in (-1, 0, 1):
                        cand = tuple(tgt - (n1*L_int[0] + n2*L_int[1] + n3*L_int[2]))
                        if cand in c_map:
                            contacts.append((i, c_map[cand], [n1, n2, n3]))
    w = solve_stresses(3, G, lattice, centers, contacts)
    if not w: return None
    return {"dim": 3, "gram": G, "lattice": lattice, "centers": centers,
            "contacts": [[i, j, sh[0], sh[1], sh[2], wi] for (i, j, sh), wi in zip(contacts, w)]}

def main():
    SUB.mkdir(parents=True, exist_ok=True)
    for K in [50]:
        p2 = build_2d(K)
        if p2:
            (SUB / "packing2d.json").write_text(json.dumps(p2, separators=(",", ":")))
            print(f"[2D K={K}] N={len(p2['centers'])} contacts={len(p2['contacts'])}", flush=True)
    for K in [26]:
        p3 = build_3d(K=K, L=3)
        if p3:
            (SUB / "packing3d.json").write_text(json.dumps(p3, separators=(",", ":")))
            print(f"[3D K={K}] N={len(p3['centers'])} contacts={len(p3['contacts'])}", flush=True)
    resp = subprocess.run(["python3", str(CHECK), str(SUB)], capture_output=True, text=True)
    print(f"[CHECK] {resp.stdout.strip()}", flush=True)

if __name__ == "__main__":
    main()
