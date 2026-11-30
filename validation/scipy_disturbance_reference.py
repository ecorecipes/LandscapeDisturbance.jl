#!/usr/bin/env python3
"""Independent Python (numpy / scipy) cross-validation reference generator for
LandscapeDisturbance.jl.

Independently verifies:
1. Barnes, Lehman & Mulla (2014) Priority-Flood depression filling.
2. O'Callaghan & Mark (1984) D8 & Tarboton (1997) D-infinity flow accumulation & TWI.
3. Horton-Strahler stream ordering & watershed delineation.
4. USDA NRCS SCS-CN storm runoff.
5. Green & Ampt (1911) / Mein & Larson (1973) ponding time & cumulative infiltration.
6. Johnson & Gutsell (1994) Weibull fire-return-interval MLE (uncensored & censored).
7. Verburg et al. (2002) CLUE-S iterative demand-constrained spatial LUCC allocation.
8. Ecological disturbance recovery metrics (resistance, recovery time, latitude, debt).

Writes provenance-stamped JSON to test/fixtures/validation/scipy_disturbance_reference.json.
"""

from collections import deque
import heapq
import json
import math
import os
import sys

import numpy as np
import scipy
from scipy import optimize, special, stats

OFFSETS_8 = [(0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1), (1, 0), (1, 1)]


# ==============================================================================
# 1. Priority-Flood depression filling (Barnes, Lehman & Mulla 2014)
# ==============================================================================
def priority_flood(dem: np.ndarray, epsilon: float = 0.0) -> np.ndarray:
    ny, nx = dem.shape
    z = dem.astype(float).copy()
    closed = np.zeros((ny, nx), dtype=bool)
    heap = []
    pit = deque()
    for r in range(ny):
        for c in range(nx):
            if r == 0 or r == ny - 1 or c == 0 or c == nx - 1:
                closed[r, c] = True
                heapq.heappush(heap, (z[r, c], r, c))
    while pit or heap:
        if pit:
            r, c = pit.popleft()
            zu = z[r, c]
        else:
            zu, r, c = heapq.heappop(heap)
        for dr, dc in OFFSETS_8:
            rv, cv = r + dr, c + dc
            if 0 <= rv < ny and 0 <= cv < nx and not closed[rv, cv]:
                closed[rv, cv] = True
                thresh = zu + epsilon if epsilon > 0.0 else zu
                if z[rv, cv] <= thresh:
                    z[rv, cv] = thresh
                    pit.append((rv, cv))
                else:
                    heapq.heappush(heap, (z[rv, cv], rv, cv))
    return z


# ==============================================================================
# 2. D8, Tarboton (1997) D-infinity, flow accumulation, TWI & Strahler order
# ==============================================================================
def d8_flow_and_acc(z: np.ndarray, dx: float, dy: float):
    ny, nx = z.shape
    target = np.full((ny, nx), -1, dtype=int)
    for r in range(ny):
        for c in range(nx):
            best_s = 0.0
            best_t = -1
            for dr, dc in OFFSETS_8:
                rv, cv = r + dr, c + dc
                if 0 <= rv < ny and 0 <= cv < nx:
                    drop = z[r, c] - z[rv, cv]
                    if drop > 0.0:
                        s = drop / math.hypot(dc * dx, dr * dy)
                        if s > best_s:
                            best_s = s
                            best_t = rv * nx + cv
            target[r, c] = best_t
    # Flat resolution via multi-source BFS
    vis = np.zeros((ny, nx), dtype=bool)
    q = deque()
    for r in range(ny):
        for c in range(nx):
            if target[r, c] != -1 or r == 0 or r == ny - 1 or c == 0 or c == nx - 1:
                vis[r, c] = True
                q.append((r, c))
    while q:
        r, c = q.popleft()
        zu = z[r, c]
        for dr, dc in OFFSETS_8:
            rv, cv = r + dr, c + dc
            if 0 <= rv < ny and 0 <= cv < nx and not vis[rv, cv] and z[rv, cv] == zu:
                vis[rv, cv] = True
                target[rv, cv] = r * nx + c
                q.append((rv, cv))
    # Topological accumulation
    N = ny * nx
    tflat = target.ravel()
    indeg = np.zeros(N, dtype=int)
    for u in range(N):
        if tflat[u] >= 0:
            indeg[tflat[u]] += 1
    acc = np.ones(N, dtype=float)
    q = deque([u for u in range(N) if indeg[u] == 0])
    while q:
        u = q.popleft()
        v = tflat[u]
        if v >= 0:
            acc[v] += acc[u]
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    return target, acc.reshape(ny, nx)


TARBOTON_FACETS = [
    (0, 1, -1, 1, True, 0.0, 1.0),
    (-1, 0, -1, 1, False, 1.0, -1.0),
    (-1, 0, -1, -1, False, 1.0, 1.0),
    (0, -1, -1, -1, True, 2.0, -1.0),
    (0, -1, 1, -1, True, 2.0, 1.0),
    (1, 0, 1, -1, False, 3.0, -1.0),
    (1, 0, 1, 1, False, 3.0, 1.0),
    (0, 1, 1, 1, True, 4.0, -1.0),
]


def dinf_flow_and_acc(z: np.ndarray, dx: float, dy: float):
    ny, nx = z.shape
    N = ny * nx
    d_diag = math.hypot(dx, dy)
    t1 = np.full(N, -1, dtype=int)
    t2 = np.full(N, -1, dtype=int)
    w1 = np.zeros(N, dtype=float)
    w2 = np.zeros(N, dtype=float)
    ang = np.full((ny, nx), np.nan, dtype=float)

    for r in range(ny):
        for c in range(nx):
            e0 = z[r, c]
            u = r * nx + c
            best_s = 0.0
            for dr1, dc1, dr2, dc2, d1x, ac, af in TARBOTON_FACETS:
                r1, c1 = r + dr1, c + dc1
                r2, c2 = r + dr2, c + dc2
                if not (0 <= r1 < ny and 0 <= c1 < nx and 0 <= r2 < ny and 0 <= c2 < nx):
                    continue
                d1 = dx if d1x else dy
                d2 = dy if d1x else dx
                amax = math.atan2(d2, d1)
                s1 = (e0 - z[r1, c1]) / d1
                s2 = (z[r1, c1] - z[r2, c2]) / d2
                sd = (e0 - z[r2, c2]) / d_diag
                if s1 > 0.0 and s2 > 0.0:
                    rf = math.atan2(s2, s1)
                    if rf >= amax:
                        rf = amax
                        sf = sd
                    else:
                        sf = math.hypot(s1, s2)
                else:
                    if s1 >= sd:
                        rf = 0.0
                        sf = s1
                    else:
                        rf = amax
                        sf = sd
                if sf > best_s:
                    best_s = sf
                    ang[r, c] = (ac * 0.5 * math.pi + af * rf) % (2.0 * math.pi)
                    if rf <= 0.0:
                        t1[u], t2[u], w1[u], w2[u] = r1 * nx + c1, -1, 1.0, 0.0
                    elif rf >= amax:
                        t1[u], t2[u], w1[u], w2[u] = r2 * nx + c2, -1, 1.0, 0.0
                    else:
                        p2 = rf / amax
                        t1[u], t2[u], w1[u], w2[u] = r1 * nx + c1, r2 * nx + c2, 1.0 - p2, p2
            if r == 0 or r == ny - 1 or c == 0 or c == nx - 1:
                for dr, dc in OFFSETS_8:
                    rv, cv = r + dr, c + dc
                    if 0 <= rv < ny and 0 <= cv < nx:
                        drop = e0 - z[rv, cv]
                        if drop > 0.0:
                            se = drop / math.hypot(dc * dx, dr * dy)
                            if se > best_s:
                                best_s = se
                                ang[r, c] = math.atan2(-dr * dy, dc * dx) % (2.0 * math.pi)
                                t1[u], t2[u], w1[u], w2[u] = rv * nx + cv, -1, 1.0, 0.0

    # Flat BFS resolution
    vis = np.zeros((ny, nx), dtype=bool)
    q = deque()
    for r in range(ny):
        for c in range(nx):
            u = r * nx + c
            if t1[u] != -1 or r == 0 or r == ny - 1 or c == 0 or c == nx - 1:
                vis[r, c] = True
                q.append((r, c))
    while q:
        r, c = q.popleft()
        zu = z[r, c]
        for dr, dc in OFFSETS_8:
            rv, cv = r + dr, c + dc
            if 0 <= rv < ny and 0 <= cv < nx and not vis[rv, cv] and z[rv, cv] == zu:
                vis[rv, cv] = True
                v = rv * nx + cv
                t1[v], t2[v], w1[v], w2[v] = r * nx + c, -1, 1.0, 0.0
                ang[rv, cv] = math.atan2(-(r - rv) * dy, (c - cv) * dx) % (2.0 * math.pi)
                q.append((rv, cv))

    indeg = np.zeros(N, dtype=int)
    for u in range(N):
        if t1[u] >= 0 and w1[u] > 0.0:
            indeg[t1[u]] += 1
        if t2[u] >= 0 and w2[u] > 0.0:
            indeg[t2[u]] += 1
    acc = np.ones(N, dtype=float)
    q = deque([u for u in range(N) if indeg[u] == 0])
    while q:
        u = q.popleft()
        if t1[u] >= 0 and w1[u] > 0.0:
            acc[t1[u]] += w1[u] * acc[u]
            indeg[t1[u]] -= 1
            if indeg[t1[u]] == 0:
                q.append(t1[u])
        if t2[u] >= 0 and w2[u] > 0.0:
            acc[t2[u]] += w2[u] * acc[u]
            indeg[t2[u]] -= 1
            if indeg[t2[u]] == 0:
                q.append(t2[u])
    return ang, acc.reshape(ny, nx)


def horn_slope(z: np.ndarray, dx: float, dy: float) -> np.ndarray:
    ny, nx = z.shape
    sl = np.zeros((ny, nx), dtype=float)
    for r in range(ny):
        rm = max(0, r - 1)
        rp = min(ny - 1, r + 1)
        for c in range(nx):
            cm = max(0, c - 1)
            cp = min(nx - 1, c + 1)
            gx = ((z[rm, cp] + 2 * z[r, cp] + z[rp, cp]) -
                  (z[rm, cm] + 2 * z[r, cm] + z[rp, cm])) / (8.0 * dx)
            gy = ((z[rm, cm] + 2 * z[rm, c] + z[rm, cp]) -
                  (z[rp, cm] + 2 * z[rp, c] + z[rp, cp])) / (8.0 * dy)
            sl[r, c] = math.atan(math.hypot(gx, gy))
    return sl


def strahler(target: np.ndarray, mask: np.ndarray) -> np.ndarray:
    ny, nx = target.shape
    N = ny * nx
    tflat = target.ravel()
    mflat = mask.ravel()
    indeg = np.zeros(N, dtype=int)
    for u in range(N):
        if mflat[u] and tflat[u] >= 0 and mflat[tflat[u]]:
            indeg[tflat[u]] += 1
    q = deque([u for u in range(N) if mflat[u] and indeg[u] == 0])
    max_in = np.zeros(N, dtype=int)
    cnt_max = np.zeros(N, dtype=int)
    order = np.zeros(N, dtype=int)
    while q:
        u = q.popleft()
        ord_u = 1 if max_in[u] == 0 else (max_in[u] + 1 if cnt_max[u] >= 2 else max_in[u])
        order[u] = ord_u
        v = tflat[u]
        if v >= 0 and mflat[v]:
            if ord_u > max_in[v]:
                max_in[v] = ord_u
                cnt_max[v] = 1
            elif ord_u == max_in[v]:
                cnt_max[v] += 1
            indeg[v] -= 1
            if indeg[v] == 0:
                q.append(v)
    return order.reshape(ny, nx)


# ==============================================================================
# Build DEMs and run hydrology benchmarks
# ==============================================================================
ny, nx = 10, 10
dx, dy = 30.0, 30.0
dem_pits = np.zeros((ny, nx), dtype=float)
for r in range(ny):
    for c in range(nx):
        # Sloping valley draining toward bottom-center (row 9, col 4..5)
        dem_pits[r, c] = 100.0 + 4.0 * (ny - 1 - r) + 3.2 * abs(c - 4.5) + 0.15 * (c - 4.5) ** 2
# Carve two interior depressions (a deep pit and a 2x2 sink)
dem_pits[3, 4] -= 12.0
dem_pits[5:7, 3:5] -= 9.5

filled_dem = priority_flood(dem_pits, epsilon=0.0)
filled_twice = priority_flood(filled_dem, epsilon=0.0)
assert np.allclose(filled_dem, filled_twice, atol=0.0)

d8_t, d8_acc = d8_flow_and_acc(filled_dem, dx, dy)
dinf_ang, dinf_acc = dinf_flow_and_acc(filled_dem, dx, dy)
sl_rad = horn_slope(filled_dem, dx, dy)
twi_dinf = np.log((dinf_acc * dx) / np.tan(np.maximum(sl_rad, 1e-4)))

# Synthetic bifurcating valley DEM (15x15) producing Strahler orders 1, 2, 3
sny, snx = 15, 15
dem_stream = np.zeros((sny, snx), dtype=float)
for r in range(sny):
    for c in range(snx):
        base = 200.0 + 3.0 * (sny - 1 - r)
        # Main channel along c=7, plus 4 tributary gullies joining symmetrically
        d_main = abs(c - 7)
        d_t1 = abs((c - 3) - 0.5 * max(0, r - 3)) if r <= 11 else 99.0
        d_t2 = abs((c - 11) + 0.5 * max(0, r - 3)) if r <= 11 else 99.0
        d_t3 = abs((c - 1) - 0.5 * max(0, r - 1)) if r <= 6 else 99.0
        d_t4 = abs((c - 13) + 0.5 * max(0, r - 1)) if r <= 6 else 99.0
        dem_stream[r, c] = base + 2.5 * min(d_main, 0.9 * d_t1 + 0.4, 0.9 * d_t2 + 0.4,
                                            0.95 * d_t3 + 0.8, 0.95 * d_t4 + 0.8) + 0.05 * c
dem_stream_filled = priority_flood(dem_stream, epsilon=0.0)
st_t, st_acc = d8_flow_and_acc(dem_stream_filled, dx, dy)
st_mask = st_acc >= 5.0
st_ord = strahler(st_t, st_mask)

# ==============================================================================
# 3. USDA SCS-CN runoff & Green-Ampt infiltration
# ==============================================================================
scs_cases = []
for cn in [55.0, 70.0, 82.0, 92.0, 98.0]:
    S = 25400.0 / cn - 254.0
    for lam in [0.2, 0.05]:
        for P in [0.0, 10.0, 25.0, 60.0, 120.0]:
            Ia = lam * S
            Q = 0.0 if P <= Ia else ((P - Ia) ** 2) / (P - Ia + S)
            scs_cases.append({"P": P, "CN": cn, "Ia_ratio": lam, "S": S, "Q": Q})

ga_cases = []
soils = [
    ("sandy_loam", 10.9, 110.1, 0.25, 35.0),
    ("silt_loam", 6.5, 166.8, 0.30, 25.0),
    ("clay_loam", 1.5, 208.8, 0.20, 12.0),
    ("low_rain_no_pond", 15.0, 110.0, 0.25, 10.0),
]
for name, K, psi, dth, rate in soils:
    for t in [0.1, 0.5, 1.0, 2.5]:
        if rate <= K:
            tp = None
            Fp = None
            F = rate * t
            f_rate = rate
            Q = 0.0
            ponded = False
        else:
            psi_dt = psi * dth
            Fp = K * psi_dt / (rate - K)
            tp = Fp / rate
            if t <= tp:
                F = rate * t
                f_rate = rate
                Q = 0.0
                ponded = (t == tp)
            else:
                rhs = K * (t - tp)
                func = lambda Fv: Fv - Fp - psi_dt * math.log((Fv + psi_dt) / (Fp + psi_dt)) - rhs
                hi = Fp + rhs + psi_dt * math.log(1.0 + rhs / (Fp + psi_dt)) + 500.0
                F = optimize.brentq(func, Fp + 1e-12, hi, xtol=1e-14, rtol=1e-14)
                f_rate = K * (1.0 + psi_dt / F)
                Q = max(0.0, rate * t - F)
                ponded = True
        ga_cases.append({
            "soil": name, "t": t, "K": K, "psi": psi, "delta_theta": dth,
            "rainfall_rate": rate, "ponding_time": tp, "ponding_infiltration": Fp,
            "cumulative_infiltration": F, "infiltration_rate": f_rate,
            "cumulative_runoff": Q, "ponded": ponded,
        })

# ==============================================================================
# 4. Weibull fire-return-interval MLE (uncensored & right-censored)
# ==============================================================================
fri_uncens = [12.0, 18.5, 24.0, 29.0, 31.5, 36.0, 42.0, 48.0, 55.0, 64.0, 72.0, 88.0]
c_sp, loc_sp, b_sp = stats.weibull_min.fit(fri_uncens, floc=0.0)
ll_uncens = float(np.sum(stats.weibull_min.logpdf(fri_uncens, c_sp, loc=0.0, scale=b_sp)))

fri_cens_t = [10.0, 16.0, 22.0, 28.0, 35.0, 41.0, 50.0, 58.0, 45.0, 60.0, 75.0, 90.0]
fri_cens_flag = [False, False, False, False, False, False, False, False, True, True, True, True]


def neg_ll_cens(params):
    c, b = math.exp(params[0]), math.exp(params[1])
    ll = 0.0
    for ti, ci in zip(fri_cens_t, fri_cens_flag):
        z = (ti / b) ** c
        if ci:
            ll -= z
        else:
            ll += math.log(c) - math.log(b) + (c - 1.0) * math.log(ti / b) - z
    return -ll


res_cens = optimize.minimize(neg_ll_cens, [math.log(2.0), math.log(50.0)],
                             method="BFGS", options={"gtol": 1e-13})
c_cens, b_cens = math.exp(res_cens.x[0]), math.exp(res_cens.x[1])
ll_cens = float(-res_cens.fun)

weibull_ref = {
    "uncensored": {
        "intervals": fri_uncens,
        "shape": float(c_sp),
        "scale": float(b_sp),
        "mean_interval": float(b_sp * special.gamma(1.0 + 1.0 / c_sp)),
        "median_interval": float(b_sp * (math.log(2.0) ** (1.0 / c_sp))),
        "loglik": ll_uncens,
        "survival_30": float(math.exp(-((30.0 / b_sp) ** c_sp))),
        "hazard_30": float((c_sp / b_sp) * ((30.0 / b_sp) ** (c_sp - 1.0))),
    },
    "censored": {
        "intervals": fri_cens_t,
        "censored": fri_cens_flag,
        "shape": float(c_cens),
        "scale": float(b_cens),
        "mean_interval": float(b_cens * special.gamma(1.0 + 1.0 / c_cens)),
        "median_interval": float(b_cens * (math.log(2.0) ** (1.0 / c_cens))),
        "loglik": ll_cens,
    },
}

# ==============================================================================
# 5. Verburg et al. (2002) CLUE-S reference benchmark
# ==============================================================================
cny, cnx = 12, 12
init_map = np.ones((cny, cnx), dtype=int)
init_map[:, 6:10] = 2
init_map[:, 10:12] = 3

# Smooth spatial suitability gradients (1=Forest, 2=Agriculture, 3=Urban)
suit = np.zeros((cny, cnx, 3), dtype=float)
for r in range(cny):
    for c in range(cnx):
        xf = c / (cnx - 1.0)
        yf = r / (cny - 1.0)
        suit[r, c, 0] = 0.85 * (1.0 - 0.7 * xf) + 0.1 * math.sin(0.6 * r + 0.3 * c)
        suit[r, c, 1] = 0.55 + 0.30 * math.sin(math.pi * xf) - 0.12 * yf + 0.05 * math.cos(0.7 * r)
        suit[r, c, 2] = 0.15 + 0.75 * xf + 0.08 * yf
demands = [54.0, 54.0, 36.0]  # 144 cells total
elas = [0.10, 0.05, 0.40]
allowed = np.array([[True, True, True],
                    [True, True, True],
                    [False, False, True]], dtype=bool)

# Independent Python CLUE-S solver
B = np.zeros((cny * cnx, 3), dtype=float)
for r in range(cny):
    for c in range(cnx):
        idx = r * cnx + c
        u0 = init_map[r, c] - 1
        for k in range(3):
            B[idx, k] = (suit[r, c, k] + (elas[k] if u0 == k else 0.0)) if allowed[u0, k] else -np.inf

delta = np.zeros(3, dtype=float)
lr = 0.5
prev_l1 = np.inf
best_err = np.inf
best_counts = None
best_alloc = None
for it in range(500):
    alloc = np.argmax(B + delta[None, :], axis=1)
    cnts = np.bincount(alloc, minlength=3)
    errs = np.abs(np.array(demands) - cnts)
    mx_e = float(np.max(errs))
    l1_e = float(np.sum(errs))
    if mx_e < best_err or (mx_e == best_err and l1_e < prev_l1):
        best_err = mx_e
        best_counts = cnts.copy()
        best_alloc = alloc.copy()
    if mx_e <= max(1e-2 * (cny * cnx), 1.0):
        break
    if l1_e >= prev_l1:
        lr = max(1e-4, lr * 0.85)
    prev_l1 = l1_e
    delta += lr * (np.array(demands) - cnts) / (cny * cnx)
    delta -= np.mean(delta)

clues_ref = {
    "initial_map": init_map.tolist(),
    "suitability_1": suit[:, :, 0].tolist(),
    "suitability_2": suit[:, :, 1].tolist(),
    "suitability_3": suit[:, :, 2].tolist(),
    "demand_areas": demands,
    "elasticity": elas,
    "transition_allowed": allowed.tolist(),
    "allocated_areas": best_counts.tolist(),
    "allocated_map": (best_alloc.reshape(cny, cnx) + 1).tolist(),
}

# ==============================================================================
# 6. Disturbance recovery metrics reference
# ==============================================================================
ts_rec = [100.0, 102.0, 98.0, 100.0, 40.0, 52.0, 68.0, 81.0, 90.0, 95.5, 98.0, 100.0]
d_idx = 5  # 1-based index -> 0-based index 4 (value 40.0)
y0 = float(np.mean(ts_rec[:4]))
y_min = float(min(ts_rec[4:]))
drop = y0 - y_min
thresh = y_min + 0.95 * drop
rec_i = next(i for i in range(5, len(ts_rec)) if ts_rec[i] >= thresh)
debt = float(sum(max(0.0, y0 - y) for y in ts_rec[4:]))

recovery_ref = {
    "time_series": ts_rec,
    "disturbance_idx": d_idx,
    "baseline": y0,
    "minimum_value": y_min,
    "resistance_drop": drop,
    "resistance_ratio": y_min / y0,
    "recovery_time": float(rec_i - 4),
    "recovery_rate": float((ts_rec[rec_i] - y_min) / (rec_i - 4)),
    "latitude": float((ts_rec[-1] - y_min) / drop),
    "recovery_debt": debt,
    "recovered": True,
}

payload = {
    "provenance": {
        "python_version": sys.version.split()[0],
        "numpy_version": np.__version__,
        "scipy_version": scipy.__version__,
    },
    "hydrology_pits": {
        "dem": dem_pits.tolist(),
        "dx": dx,
        "dy": dy,
        "filled_dem": filled_dem.tolist(),
        "d8_acc": d8_acc.tolist(),
        "dinf_acc": dinf_acc.tolist(),
        "dinf_angle": [[None if math.isnan(v) else float(v) for v in row] for row in dinf_ang],
        "twi_dinf": twi_dinf.tolist(),
    },
    "hydrology_streams": {
        "dem": dem_stream.tolist(),
        "dx": dx,
        "dy": dy,
        "threshold": 5.0,
        "d8_acc": st_acc.tolist(),
        "strahler": st_ord.tolist(),
    },
    "scs_cn": scs_cases,
    "green_ampt": ga_cases,
    "weibull_fri": weibull_ref,
    "clues_lucc": clues_ref,
    "recovery": recovery_ref,
}

out_dir = "test/fixtures/validation"
os.makedirs(out_dir, exist_ok=True)
out_path = os.path.join(out_dir, "scipy_disturbance_reference.json")
with open(out_path, "w", encoding="utf-8") as fh:
    json.dump(payload, fh, indent=2)
print(f"Wrote {out_path}")
