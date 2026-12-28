"""Coverage and latency models."""
from __future__ import annotations

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

from .config import (C_KM_S, FIBER_SPEED_FACTOR, ISL_MAX_RANGE_KM, ISL_MIN_GRAZING_KM, PLANE_RAAN_GAP_DEG,
                     RE_KM, SHELL_ALT_BIN_KM, SHELL_INC_BIN_DEG)
from .orbits import great_circle_km


# ------------------------------------------------------------------ geometry
def elevation_and_range(sat_ecef, obs_ecef, obs_up):
    """Elevation [deg] and slant range [km] of satellites seen from one observer.

    sat_ecef: (..., 3). Returns arrays of shape sat_ecef.shape[:-1].
    """
    d = sat_ecef - obs_ecef
    rng = np.linalg.norm(d, axis=-1)
    with np.errstate(invalid="ignore"):
        el = np.degrees(np.arcsin((d @ obs_up) / rng))
    return el, rng


def fiber_one_way_ms(a, b, kappa):
    return kappa * great_circle_km(a, b) / (C_KM_S * FIBER_SPEED_FACTOR) * 1e3


def fiber_route_ms(a, b, kappa, via=None):
    """One-way fiber delay a -> [via] -> b, each leg kappa x great circle."""
    if via is None:
        return fiber_one_way_ms(a, b, kappa)
    return fiber_one_way_ms(a, via, kappa) + fiber_one_way_ms(via, b, kappa)


def space_one_way_ms(path_km):
    return path_km / C_KM_S * 1e3


# ------------------------------------------------------------------ coverage
def coverage_stats(el, emin):
    """Number of visible satellites and best elevation per time step. el: (nsat, nt)."""
    with np.errstate(invalid="ignore"):
        vis = el >= emin
    n_vis = vis.sum(axis=0)
    best = np.where(vis, el, -np.inf).max(axis=0)
    best[~np.isfinite(best)] = np.nan
    return n_vis, best


# ------------------------------------------------------------------ bent-pipe
def bentpipe_space_km(el_u, rng_u, el_g, rng_g, emin_u, emin_g):
    """Shortest user->satellite->gateway path through a satellite seen by both.

    Returns path length per time step [km]; NaN where no common satellite exists.
    """
    with np.errstate(invalid="ignore"):
        ok = (el_u >= emin_u) & (el_g >= emin_g)
    total = np.where(ok, rng_u + rng_g, np.inf).min(axis=0)
    total[~np.isfinite(total)] = np.nan
    return total


# ------------------------------------------------------------------ ISL (+Grid)
def _orbital_elements(r, v):
    """Inclination, RAAN, argument of latitude [rad] and radius from TEME state."""
    h = np.cross(r, v)
    hn = np.linalg.norm(h, axis=1)
    inc = np.arccos(np.clip(h[:, 2] / hn, -1, 1))
    raan = np.mod(np.arctan2(h[:, 0], -h[:, 1]), 2 * np.pi)
    rn = np.linalg.norm(r, axis=1)
    x_node = r[:, 0] * np.cos(raan) + r[:, 1] * np.sin(raan)
    u = np.mod(np.arctan2(r[:, 2] / np.sin(inc), x_node), 2 * np.pi)
    return inc, raan, u, rn


def _split_planes(raan_sorted_deg, gap_deg):
    """Split circularly sorted RAAN values into planes at gaps > gap_deg."""
    n = len(raan_sorted_deg)
    if n == 0:
        return []
    diffs = np.diff(np.r_[raan_sorted_deg, raan_sorted_deg[0] + 360.0])
    cuts = np.flatnonzero(diffs > gap_deg)
    if len(cuts) == 0:
        return [np.arange(n)]
    start = (cuts[-1] + 1) % n
    order = np.r_[np.arange(start, n), np.arange(0, start)]
    groups, cur = [], [order[0]]
    for a, b in zip(order[:-1], order[1:]):
        if diffs[a] > gap_deg:
            groups.append(np.array(cur))
            cur = []
        cur.append(b)
    groups.append(np.array(cur))
    return groups


def plus_grid_edges(r_teme, v_teme, max_range_km=ISL_MAX_RANGE_KM,
                    min_grazing_km=ISL_MIN_GRAZING_KM, shell_key_static=None):
    """+Grid ISL topology rebuilt from the instantaneous orbital state.

    Satellites are grouped into shells (inclination/altitude bins) and planes
    (RAAN clusters). Each satellite links to its two in-plane neighbours and to
    the satellite with the closest argument of latitude in each adjacent plane.
    Links longer than max_range_km, or whose line of sight passes below
    min_grazing_km above the Earth's surface, are dropped.
    shell_key_static: optional per-satellite shell keys (e.g. from mean TLE
    elements, see shell_keys_from_elements); by default shells are keyed by the
    instantaneous inclination and orbital radius.
    Returns unique undirected edges (i, j, length_km) over valid satellites.
    """
    valid = np.flatnonzero(~np.isnan(r_teme).any(axis=1))
    r, v = r_teme[valid], v_teme[valid]
    inc, raan, u, rn = _orbital_elements(r, v)
    if shell_key_static is None:
        shell_key = (np.round(np.degrees(inc) / SHELL_INC_BIN_DEG).astype(int) * 100000
                     + np.round((rn - RE_KM) / SHELL_ALT_BIN_KM).astype(int))
    else:
        shell_key = np.asarray(shell_key_static)[valid]
    pairs = []
    for key in np.unique(shell_key):
        members = np.flatnonzero(shell_key == key)
        if len(members) < 3:
            continue
        order = members[np.argsort(raan[members])]
        planes = [order[g] for g in _split_planes(np.degrees(raan[order]), PLANE_RAAN_GAP_DEG)]
        planes = [p[np.argsort(u[p])] for p in planes]
        for pi, plane in enumerate(planes):
            if len(plane) >= 2:  # in-plane ring
                pairs.append(np.c_[plane, np.roll(plane, -1)])
            if len(planes) >= 2:  # adjacent plane, closest argument of latitude
                nxt = planes[(pi + 1) % len(planes)]
                du = np.abs(np.angle(np.exp(1j * (u[plane][:, None] - u[nxt][None, :]))))
                pairs.append(np.c_[plane, nxt[du.argmin(axis=1)]])
    if not pairs:
        return np.empty((0, 2), int), np.empty(0)
    p = np.vstack(pairs)
    p = p[p[:, 0] != p[:, 1]]
    p = np.unique(np.sort(p, axis=1), axis=0)
    a, b = r[p[:, 0]], r[p[:, 1]]
    d = b - a
    length = np.linalg.norm(d, axis=1)
    # Closest approach of the a-b segment to the Earth's centre (line-of-sight test).
    t = np.clip(-(a * d).sum(axis=1) / np.maximum((d * d).sum(axis=1), 1e-9), 0.0, 1.0)
    grazing = np.linalg.norm(a + t[:, None] * d, axis=1) - RE_KM
    keep = (length <= max_range_km) & (grazing >= min_grazing_km)
    return valid[p[keep]], length[keep]


def isl_space_km(edges, lengths, sat_ecef_t, cities, gw, emin_u, emin_g, return_paths=False):
    """Shortest user->...->gateway space path over ISLs at one time step.

    cities: list of (ecef, up); gw: (ecef, up). Directed graph
    gateway->sat, sat<->sat, sat->city so that paths cannot relay via users.
    Returns one path length per city [km] (NaN if unreachable).
    """
    nsat = sat_ecef_t.shape[0]
    gw_node, c0 = nsat, nsat + 1
    rows = [edges[:, 0], edges[:, 1]]
    cols = [edges[:, 1], edges[:, 0]]
    w = [lengths, lengths]
    el_g, rg = elevation_and_range(sat_ecef_t, *gw)
    with np.errstate(invalid="ignore"):
        s = np.flatnonzero(el_g >= emin_g)
    rows.append(np.full(len(s), gw_node)); cols.append(s); w.append(rg[s])
    for ci, (ce, cu) in enumerate(cities):
        el_u, ru = elevation_and_range(sat_ecef_t, ce, cu)
        with np.errstate(invalid="ignore"):
            s = np.flatnonzero(el_u >= emin_u)
        rows.append(s); cols.append(np.full(len(s), c0 + ci)); w.append(ru[s])
    n = nsat + 1 + len(cities)
    g = csr_matrix((np.concatenate(w), (np.concatenate(rows), np.concatenate(cols))),
                   shape=(n, n))
    if not return_paths:
        dist = dijkstra(g, directed=True, indices=gw_node)
    else:
        dist, pred = dijkstra(g, directed=True, indices=gw_node, return_predecessors=True)
    out = dist[c0:c0 + len(cities)]
    out[~np.isfinite(out)] = np.nan
    if not return_paths:
        return out
    # Satellite indices along each path, from the city's first satellite to the gateway's.
    paths = []
    for ci in range(len(cities)):
        node, sats = pred[c0 + ci], []
        while node >= 0 and node != gw_node:
            sats.append(int(node))
            node = pred[node]
        paths.append(sats)
    return out, paths


def shell_keys_from_elements(inc_deg, mean_alt_km):
    """Static shell keys from mean (TLE) inclination and mean altitude, used for the
    shell-keying sensitivity check (run_study.py --shell-key mean)."""
    return (np.round(np.asarray(inc_deg) / SHELL_INC_BIN_DEG).astype(int) * 100000
            + np.round(np.asarray(mean_alt_km) / SHELL_ALT_BIN_KM).astype(int))
