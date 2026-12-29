"""Railway design: planarized TSP + population-aware detour chords + backbone bending
+ multi-anchor corridor coverage with exact tip trimming + connectivity-safe pruning
+ Steiner Y-junctions & Weiszfeld node smoothing.

Usage: python entry.py city.json network.json
Reads only the people and peaks it is given. Deterministic.
"""
import json, math, sys
import numpy as np
import networkx as nx
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.sparse.csgraph import dijkstra
from scipy.sparse import csr_matrix


def seg_covered_idx(xy, tree, p, q, r=0.985):
    L = math.dist(p, q)
    mid = 0.5 * (p + q)
    idx = tree.query_ball_point(mid, 0.5 * L + r + 0.02)
    if not idx:
        return np.empty(0, dtype=np.int32)
    idx = np.asarray(idx, dtype=np.int32)
    sub = xy[idx]
    v = q - p
    l2 = float(v[0]*v[0] + v[1]*v[1])
    if l2 < 1e-12:
        d2 = (sub[:, 0] - p[0])**2 + (sub[:, 1] - p[1])**2
    else:
        t = ((sub[:, 0] - p[0]) * v[0] + (sub[:, 1] - p[1]) * v[1]) / l2
        t = np.clip(t, 0.0, 1.0)
        d2 = (sub[:, 0] - (p[0] + t * v[0]))**2 + (sub[:, 1] - (p[1] + t * v[1]))**2
    return idx[d2 <= r * r]


def seg_intersect(p1, p2, p3, p4, eps=1e-6):
    d1 = p2 - p1
    d2 = p4 - p3
    cross = d1[0]*d2[1] - d1[1]*d2[0]
    if abs(cross) < 1e-10:
        return None
    dp = p3 - p1
    t = (dp[0]*d2[1] - dp[1]*d2[0]) / cross
    u = (dp[0]*d1[1] - dp[1]*d1[0]) / cross
    if eps < t < 1.0 - eps and eps < u < 1.0 - eps:
        return t, u, p1 + t * d1
    return None


def planarize(nodes, edges):
    nodes = [np.asarray(p, float).copy() for p in nodes]
    edges = set((min(a, b), max(a, b)) for a, b in edges if a != b)
    for _ in range(30):
        elist = sorted(edges)
        splits = {}
        found = False
        m = len(elist)
        boxes = np.empty((m, 4), float)
        for i, (a, b) in enumerate(elist):
            pa, pb = nodes[a], nodes[b]
            boxes[i, 0] = min(pa[0], pb[0]); boxes[i, 1] = max(pa[0], pb[0])
            boxes[i, 2] = min(pa[1], pb[1]); boxes[i, 3] = max(pa[1], pb[1])
        for i in range(m):
            a, b = elist[i]
            pa, pb = nodes[a], nodes[b]
            for j in range(i + 1, m):
                c, d = elist[j]
                if a == c or a == d or b == c or b == d:
                    continue
                if boxes[i, 1] < boxes[j, 0] or boxes[j, 1] < boxes[i, 0] or boxes[i, 3] < boxes[j, 2] or boxes[j, 3] < boxes[i, 2]:
                    continue
                res = seg_intersect(pa, pb, nodes[c], nodes[d])
                if res is not None:
                    t, u, pt = res
                    nid = len(nodes)
                    nodes.append(pt)
                    splits.setdefault((a, b), []).append((t, nid))
                    splits.setdefault((c, d), []).append((u, nid))
                    found = True
        if not found:
            break
        for e, pts in splits.items():
            edges.remove(e)
            a, b = e
            pts.sort(key=lambda x: x[0])
            prev = a
            for _, nid in pts:
                if prev != nid:
                    edges.add((min(prev, nid), max(prev, nid)))
                prev = nid
            if prev != b:
                edges.add((min(prev, b), max(prev, b)))
    return nodes, edges


def tsp_tour(P):
    n = len(P)
    D = cdist(P, P)
    best_tour, best_len = None, 1e18
    for start in range(0, n, max(1, n // 12)):
        vis = [False]*n; tour = [start]; vis[start] = True
        for _ in range(n-1):
            u = tour[-1]
            v = min((j for j in range(n) if not vis[j]), key=lambda j: D[u, j])
            tour.append(v); vis[v] = True
        improved = True
        while improved:
            improved = False
            for i in range(n):
                a, b = tour[i], tour[(i+1)%n]
                for j in range(i+2, n):
                    if i == 0 and j == n-1:
                        continue
                    c, d = tour[j], tour[(j+1)%n]
                    if D[a, c] + D[b, d] + 1e-9 < D[a, b] + D[c, d]:
                        tour[i+1:j+1] = reversed(tour[i+1:j+1])
                        improved = True
                        a, b = tour[i], tour[(i+1)%n]
            for i in range(n):
                u = tour[i]
                prev_u, next_u = tour[(i-1)%n], tour[(i+1)%n]
                rem_gain = D[prev_u, u] + D[u, next_u] - D[prev_u, next_u]
                best_j, best_delta = -1, -1e-9
                for j in range(n):
                    if j == i or j == (i-1)%n:
                        continue
                    a, b = tour[j], tour[(j+1)%n]
                    delta = D[a, u] + D[u, b] - D[a, b] - rem_gain
                    if delta < best_delta:
                        best_delta = delta
                        best_j = j
                if best_j >= 0:
                    tour.pop(i)
                    if best_j > i:
                        best_j -= 1
                    tour.insert(best_j + 1, u)
                    improved = True
                    break
        L = sum(D[tour[i], tour[(i+1)%n]] for i in range(n))
        if L < best_len:
            best_len, best_tour = L, tour
    return set((min(best_tour[i], best_tour[(i+1)%n]), max(best_tour[i], best_tour[(i+1)%n])) for i in range(n))


def all_pairs_from_peaks(nodes, edges, npk):
    n = len(nodes)
    rows, cols, data = [], [], []
    for a, b in edges:
        d = math.dist(nodes[a], nodes[b])
        rows.extend([a, b]); cols.extend([b, a]); data.extend([d, d])
    G = csr_matrix((data, (rows, cols)), shape=(n, n))
    return dijkstra(G, directed=False, indices=np.arange(npk))


def mean_detour_from_D(D, straight, iu):
    d = D[iu[0], iu[1]]
    if np.any(np.isinf(d)):
        return 99.0
    return float(np.mean(d / straight))


def two_ec_peaks_and_connected(nodes, edges, npk):
    G = nx.Graph()
    G.add_nodes_from(range(npk))
    G.add_edges_from(edges)
    comp0 = nx.node_connected_component(G, 0)
    if len(comp0) != G.number_of_nodes():
        return False
    H = G.copy()
    H.remove_edges_from(list(nx.bridges(H)))
    comps = {u: i for i, c in enumerate(nx.connected_components(H)) for u in c}
    return len({comps[i] for i in range(npk)}) == 1


def fermat_point(p1, p2, p3):
    """Approximate Fermat-Torricelli point via 12 Weiszfeld iterations."""
    x = (p1 + p2 + p3) / 3.0
    pts = np.vstack([p1, p2, p3])
    for _ in range(12):
        d = np.linalg.norm(pts - x, axis=1)
        if np.any(d < 1e-5):
            return pts[int(np.argmin(d))].copy()
        w = 1.0 / d
        x = (pts * w[:, None]).sum(axis=0) / w.sum()
    return x


def urban_density_stats(xy, w):
    tot = float(w.sum())
    ys = np.unique(np.round(xy[:, 1], 3))
    dy = float(np.median(np.diff(ys))) if len(ys) > 1 else 0.927
    mid_y = ys[len(ys)//2]
    row_x = np.sort(xy[np.abs(xy[:, 1] - mid_y) < 0.1, 0])
    dx = float(np.median(np.diff(row_x))) if len(row_x) > 1 else 0.7
    area = max(0.2, min(1.5, dx * dy))
    dens = w / area
    u1500 = float(w[dens >= 1500.0].sum() / tot)
    return area, u1500


def design(city):
    X = np.asarray(city["people"], float)
    xy = X[:, :2]
    w = X[:, 2]
    tot = float(w.sum())
    tree = cKDTree(xy)
    P = np.asarray(city["peaks"], float)
    npk = len(P)
    D_mat = cdist(P, P)
    iu = np.triu_indices(npk, 1)
    straight = D_mat[iu]

    area, u1500 = urban_density_stats(xy, w)
    # Safe, density-adaptive coverage target with generous margin above real railways
    target = float(np.clip(0.86 * u1500 + 0.068, 0.65, 0.79))
    max_det = 1.365

    # --- STAGE 1: TSP + Planarized Detour Chords + Pruning ---
    nodes = [P[i].copy() for i in range(npk)]
    edges = tsp_tour(P)
    nodes, edges = planarize(nodes, edges)

    covered = np.zeros(len(xy), dtype=bool)
    for a, b in edges:
        covered[seg_covered_idx(xy, tree, nodes[a], nodes[b], r=0.985)] = True

    det_pool = [(i, j) for i in range(npk) for j in range(i+1, npk) if D_mat[i, j] <= 28.0]

    for _ in range(80):
        D_ap = all_pairs_from_peaks(nodes, edges, npk)
        cur_det = mean_detour_from_D(D_ap, straight, iu)
        if cur_det <= max_det:
            break
        best_sc = 0.0
        best_e = None
        for a, b in det_pool:
            if (a, b) in edges:
                continue
            L = D_mat[a, b]
            via1 = D_ap[:, a:a+1] + L + D_ap[b:b+1, :]
            via2 = D_ap[:, b:b+1] + L + D_ap[a:a+1, :]
            D_new = np.minimum(D_ap, np.minimum(via1, via2))
            nd = float(np.mean(D_new[iu] / straight))
            dred = cur_det - nd
            if dred <= 1e-6:
                continue
            cidx = seg_covered_idx(xy, tree, nodes[a], nodes[b], r=0.985)
            pop_gain = float(w[cidx[~covered[cidx]]].sum() / tot) if len(cidx) else 0.0
            sc = (dred + 0.22 * pop_gain) / L
            if sc > best_sc:
                best_sc = sc
                best_e = (a, b)
        if best_e is None:
            break
        edges.add(best_e)
        covered[seg_covered_idx(xy, tree, nodes[best_e[0]], nodes[best_e[1]], r=0.985)] = True
        nodes, edges = planarize(nodes, edges)

    # Prune redundant backbone edges
    for e in sorted(edges, key=lambda x: -math.dist(nodes[x[0]], nodes[x[1]])):
        E2 = edges - {e}
        if not two_ec_peaks_and_connected(nodes, E2, npk):
            continue
        D2 = all_pairs_from_peaks(nodes, E2, npk)
        if mean_detour_from_D(D2, straight, iu) <= max_det + 0.005:
            edges = E2

    # Compact nodes
    used = set(range(npk))
    for a, b in edges:
        used.add(a); used.add(b)
    keep = sorted(used)
    remap = {old: new for new, old in enumerate(keep)}
    nodes = [nodes[i] for i in keep]
    edges = set((min(remap[a], remap[b]), max(remap[a], remap[b])) for a, b in edges)

    # --- STAGE 1.5: Backbone Edge Bending through Dense Uncovered Cells ---
    ball_nb = tree.query_ball_tree(tree, 0.985)
    cnt = np.zeros(len(xy), dtype=np.int32)
    edge_cov = {}
    for e in edges:
        ci = seg_covered_idx(xy, tree, nodes[e[0]], nodes[e[1]], r=0.985)
        edge_cov[e] = ci
        cnt[ci] += 1

    min_bend_ratio = 0.0022 * tot
    for e in sorted(list(edges), key=lambda x: -math.dist(nodes[x[0]], nodes[x[1]])):
        if e not in edges:
            continue
        a, b = e
        pa, pb = nodes[a], nodes[b]
        L = math.dist(pa, pb)
        if L < 2.8:
            continue
        mid = 0.5 * (pa + pb)
        near_cells = tree.query_ball_point(mid, 0.5 * L + 2.5)
        if not near_cells:
            continue
        old_ci = edge_cov[e]
        cnt[old_ci] -= 1
        old_cov_w = float(w[old_ci[cnt[old_ci] == 0]].sum())

        nc = np.asarray(near_cells, dtype=np.int32)
        nc = nc[cnt[nc] == 0]
        if len(nc) == 0:
            cnt[old_ci] += 1
            continue
        da = np.linalg.norm(xy[nc] - pa, axis=1)
        db = np.linalg.norm(xy[nc] - pb, axis=1)
        extra = da + db - L
        ok_m = (extra > 0.05) & (extra <= min(2.5, 0.35 * L)) & (da > 1.0) & (db > 1.0)
        nc = nc[ok_m]; extra = extra[ok_m]
        if len(nc) == 0:
            cnt[old_ci] += 1
            continue
        order = np.argsort(-w[nc] / (extra + 0.1))[:12]

        best_r = min_bend_ratio
        best_bend = None
        for idx_k in order:
            pm = xy[nc[idx_k]]
            ex = float(extra[idx_k])
            ci1 = seg_covered_idx(xy, tree, pa, pm, r=0.985)
            ci2 = seg_covered_idx(xy, tree, pm, pb, r=0.985)
            comb = np.unique(np.concatenate([ci1, ci2]))
            new_cov_w = float(w[comb[cnt[comb] == 0]].sum())
            net_gain = new_cov_w - old_cov_w
            if net_gain > 0 and net_gain / ex > best_r:
                best_r = net_gain / ex
                best_bend = (pm, ci1, ci2)

        if best_bend is not None:
            pm, ci1, ci2 = best_bend
            nid = len(nodes)
            nodes.append(pm.copy())
            E2 = (edges - {e}) | {(min(a, nid), max(a, nid)), (min(b, nid), max(b, nid))}
            D2 = all_pairs_from_peaks(nodes, E2, npk)
            if mean_detour_from_D(D2, straight, iu) <= max_det + 0.008:
                edges = E2
                del edge_cov[e]
                e1 = (min(a, nid), max(a, nid))
                e2 = (min(b, nid), max(b, nid))
                edge_cov[e1] = ci1; edge_cov[e2] = ci2
                cnt[ci1] += 1; cnt[ci2] += 1
                continue
            else:
                nodes.pop()
        cnt[old_ci] += 1

    # --- STAGE 2: Multi-Anchor Greedy Connected Coverage ---
    covered = cnt > 0
    uncov_w = np.where(covered, 0.0, w)
    disk_mass = np.array([uncov_w[nb].sum() for nb in ball_nb], float)

    def build_net_samples():
        pts = []
        meta = []
        for i, p in enumerate(nodes):
            pts.append(p); meta.append((None, i))
        for a, b in edges:
            p, q = nodes[a], nodes[b]
            L = math.dist(p, q)
            if L > 0.6:
                k = max(2, int(L / 0.5))
                for s in range(1, k):
                    pts.append(p + (s / k) * (q - p))
                    meta.append(((a, b), None))
        return np.array(pts), meta

    net_pts, net_meta = build_net_samples()
    net_tree = cKDTree(net_pts)

    for _ in range(900):
        if float(w[covered].sum() / tot) >= target:
            break
        dists, nearest_idx = net_tree.query(xy, k=3)
        d0 = dists[:, 0]
        valid = (disk_mass > 0) & (d0 > 0.30)
        if not np.any(valid):
            break
        s1 = np.where(valid, disk_mass / np.maximum(d0, 0.25), -1.0)
        s2 = np.where(valid, disk_mass / np.maximum(d0 - 0.75, 0.20), -1.0)
        k1 = np.argpartition(-s1, min(35, len(xy)-1))[:35]
        k2 = np.argpartition(-s2, min(35, len(xy)-1))[:35]
        cand_cells = np.unique(np.concatenate([k1, k2]))
        cand_cells = cand_cells[disk_mass[cand_cells] > 0]

        best_ratio = -1.0
        best_move = None
        for ci in cand_cells:
            target_pt = xy[ci]
            for ak in (0, 2):
                ni = int(nearest_idx[ci, ak])
                attach_pt = net_pts[ni]
                L = math.dist(attach_pt, target_pt)
                if L < 1e-6 or L > 10.0:
                    continue
                uvec = (target_pt - attach_pt) / L
                deltas = (-0.88, -0.55, -0.25, 0.0, 1.0, 2.2, 3.8) if ak == 0 else (-0.5, 0.0, 1.5)
                for delta in deltas:
                    L2 = L + delta
                    if L2 < 0.12 or L2 > 13.0:
                        continue
                    end_pt = attach_pt + L2 * uvec
                    if abs(end_pt[0]) > 29.9 or abs(end_pt[1]) > 29.9:
                        continue
                    cidx = seg_covered_idx(xy, tree, attach_pt, end_pt, r=0.985)
                    if len(cidx) == 0:
                        continue
                    gain = float(uncov_w[cidx].sum())
                    if gain <= 0:
                        continue
                    ratio = gain / L2
                    if ratio > best_ratio:
                        best_ratio = ratio
                        best_move = (net_meta[ni], attach_pt, end_pt, cidx)

        if best_move is None:
            break
        ameta, attach_pt, end_pt, cidx = best_move
        full_gain = float(uncov_w[cidx].sum())
        lo, hi = 0.0, 1.0
        best_end, best_cidx = end_pt, cidx
        vvec = end_pt - attach_pt
        for _ in range(7):
            mid = 0.5 * (lo + hi)
            p_try = attach_pt + mid * vvec
            ci_try = seg_covered_idx(xy, tree, attach_pt, p_try, r=0.985)
            g_try = float(uncov_w[ci_try].sum()) if len(ci_try) else 0.0
            if g_try >= full_gain - 1e-6:
                hi = mid
                best_end, best_cidx = p_try, ci_try
            else:
                lo = mid
        end_pt, cidx = best_end, best_cidx

        edge_ref, node_ref = ameta
        if node_ref is not None:
            u_id = node_ref
        else:
            a, b = edge_ref
            if (a, b) in edges:
                edges.remove((a, b))
                u_id = len(nodes)
                nodes.append(attach_pt.copy())
                edges.add((min(a, u_id), max(a, u_id)))
                edges.add((min(b, u_id), max(b, u_id)))
            else:
                u_id = int(np.argmin([math.dist(attach_pt, p) for p in nodes]))
        v_id = len(nodes)
        nodes.append(end_pt.copy())
        edges.add((min(u_id, v_id), max(u_id, v_id)))

        newly = cidx[~covered[cidx]]
        if len(newly) > 0:
            covered[newly] = True
            for j in newly:
                wj = w[j]
                uncov_w[j] = 0.0
                for nb_i in ball_nb[j]:
                    disk_mass[nb_i] -= wj
            disk_mass = np.maximum(disk_mass, 0.0)

        net_pts, net_meta = build_net_samples()
        net_tree = cKDTree(net_pts)

    # --- STAGE 3: Full Post-Optimization ---
    nodes, edges = planarize(nodes, edges)

    cnt = np.zeros(len(xy), dtype=np.int32)
    edge_cov = {}
    for e in edges:
        ci = seg_covered_idx(xy, tree, nodes[e[0]], nodes[e[1]], r=0.985)
        edge_cov[e] = ci
        cnt[ci] += 1

    # 3a. Connectivity-safe global edge pruning
    changed = True
    while changed:
        changed = False
        for e in sorted(edges, key=lambda x: -math.dist(nodes[x[0]], nodes[x[1]])):
            ci = edge_cov[e]
            loss = float(w[ci[cnt[ci] == 1]].sum() / tot)
            cur = float(w[cnt > 0].sum() / tot)
            if cur - loss < target:
                continue
            E2 = edges - {e}
            if not two_ec_peaks_and_connected(nodes, E2, npk):
                continue
            D2 = all_pairs_from_peaks(nodes, E2, npk)
            if mean_detour_from_D(D2, straight, iu) > max_det + 0.008:
                continue
            edges = E2
            cnt[ci] -= 1
            del edge_cov[e]
            changed = True

    # 3b. Steiner Y-junction insertion at acute angles (< 110 deg) on degree >= 3 nodes!
    adj = {i: set() for i in range(len(nodes))}
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)

    for u in range(len(nodes)):
        nbs = sorted(adj[u])
        if len(nbs) < 3:
            continue
        # Check pairs of neighbors forming an acute angle at u
        pu = nodes[u]
        best_pair = None
        best_save = 0.25  # require at least 0.25 km saved
        for i in range(len(nbs)):
            for j in range(i+1, len(nbs)):
                v1, v2 = nbs[i], nbs[j]
                p1, p2 = nodes[v1], nodes[v2]
                d1, d2 = math.dist(pu, p1), math.dist(pu, p2)
                if d1 < 0.8 or d2 < 0.8:
                    continue
                cos_a = float(np.dot(p1 - pu, p2 - pu) / (d1 * d2))
                if cos_a <= -0.35:  # angle >= 110 deg -> no Steiner savings
                    continue
                fp = fermat_point(pu, p1, p2)
                new_l = math.dist(pu, fp) + math.dist(p1, fp) + math.dist(p2, fp)
                save = (d1 + d2) - new_l
                if save > best_save:
                    best_save = save
                    best_pair = (v1, v2, fp)
        if best_pair is not None:
            v1, v2, fp = best_pair
            e1 = (min(u, v1), max(u, v1))
            e2 = (min(u, v2), max(u, v2))
            if e1 not in edges or e2 not in edges:
                continue
            sid = len(nodes)
            E2 = (edges - {e1, e2}) | {(min(u, sid), max(u, sid)), (min(v1, sid), max(v1, sid)), (min(v2, sid), max(v2, sid))}
            nodes.append(fp)
            if not two_ec_peaks_and_connected(nodes, E2, npk):
                nodes.pop(); continue
            # Check coverage
            cnt[edge_cov[e1]] -= 1; cnt[edge_cov[e2]] -= 1
            c_u = seg_covered_idx(xy, tree, pu, fp, r=0.985)
            c_1 = seg_covered_idx(xy, tree, nodes[v1], fp, r=0.985)
            c_2 = seg_covered_idx(xy, tree, nodes[v2], fp, r=0.985)
            cnt[c_u] += 1; cnt[c_1] += 1; cnt[c_2] += 1
            ok = float(w[cnt > 0].sum() / tot) >= target
            if ok:
                D2 = all_pairs_from_peaks(nodes, E2, npk)
                ok = mean_detour_from_D(D2, straight, iu) <= max_det + 0.008
            if ok:
                edges = E2
                del edge_cov[e1]; del edge_cov[e2]
                edge_cov[(min(u, sid), max(u, sid))] = c_u
                edge_cov[(min(v1, sid), max(v1, sid))] = c_1
                edge_cov[(min(v2, sid), max(v2, sid))] = c_2
                adj[u].remove(v1); adj[u].remove(v2)
                adj[v1].remove(u); adj[v2].remove(u)
                adj[sid] = {u, v1, v2}
                adj[u].add(sid); adj[v1].add(sid); adj[v2].add(sid)
            else:
                cnt[c_u] -= 1; cnt[c_1] -= 1; cnt[c_2] -= 1
                cnt[edge_cov[e1]] += 1; cnt[edge_cov[e2]] += 1
                nodes.pop()

    # 3c. Weiszfeld Steiner sliding on degree >= 2 non-peak nodes
    for _ in range(3):
        for u in range(npk, len(nodes)):
            nbs = list(adj[u])
            if len(nbs) < 2:
                continue
            pu = nodes[u]
            nb_pts = np.array([nodes[v] for v in nbs])
            dists_nb = np.linalg.norm(nb_pts - pu, axis=1)
            if np.any(dists_nb < 1e-4):
                continue
            w_inv = 1.0 / dists_nb
            target_pos = (nb_pts * w_inv[:, None]).sum(axis=0) / w_inv.sum()
            inc_edges = [(min(u, v), max(u, v)) for v in nbs]
            old_len = sum(math.dist(pu, nodes[v]) for v in nbs)
            for alpha in (0.9, 0.5, 0.25):
                cand_p = pu + alpha * (target_pos - pu)
                new_len = sum(math.dist(cand_p, nodes[v]) for v in nbs)
                if new_len >= old_len - 0.02:
                    continue
                for e in inc_edges:
                    cnt[edge_cov[e]] -= 1
                new_cis = {}
                for e in inc_edges:
                    a, b = e
                    pa = cand_p if a == u else nodes[a]
                    pb = cand_p if b == u else nodes[b]
                    ci = seg_covered_idx(xy, tree, pa, pb, r=0.985)
                    new_cis[e] = ci
                    cnt[ci] += 1
                new_cov = float(w[cnt > 0].sum() / tot)
                ok = new_cov >= target
                if ok:
                    old_p = nodes[u]
                    nodes[u] = cand_p
                    D2 = all_pairs_from_peaks(nodes, edges, npk)
                    if mean_detour_from_D(D2, straight, iu) <= max_det + 0.008:
                        for e in inc_edges:
                            edge_cov[e] = new_cis[e]
                        break
                    else:
                        nodes[u] = old_p
                        ok = False
                if not ok:
                    for e in inc_edges:
                        cnt[new_cis[e]] -= 1
                        cnt[edge_cov[e]] += 1

    # 3d. Exact binary-search degree-1 tip trimming
    for u in range(npk, len(nodes)):
        if len(adj[u]) != 1:
            continue
        v = next(iter(adj[u]))
        e = (min(u, v), max(u, v))
        old_ci = edge_cov[e]
        cnt[old_ci] -= 1
        cur_without = float(w[cnt > 0].sum() / tot)
        need_gain = (target - cur_without) * tot
        pv, pu = nodes[v], nodes[u]
        lo, hi = 0.0, 1.0
        best_p, best_ci = pu, old_ci
        for _ in range(8):
            mid = 0.5 * (lo + hi)
            p_try = pv + mid * (pu - pv)
            ci_try = seg_covered_idx(xy, tree, pv, p_try, r=0.985)
            g_try = float(w[ci_try[cnt[ci_try] == 0]].sum()) if len(ci_try) else 0.0
            if g_try >= need_gain:
                hi = mid
                best_p, best_ci = p_try, ci_try
            else:
                lo = mid
        nodes[u] = best_p
        edge_cov[e] = best_ci
        cnt[best_ci] += 1

    # Compact nodes
    used = set(range(npk))
    for a, b in edges:
        used.add(a); used.add(b)
    keep = sorted(used)
    remap = {old: new for new, old in enumerate(keep)}
    out_nodes = [nodes[i].tolist() for i in keep]
    out_links = sorted([remap[a], remap[b]] for a, b in edges)
    return {"nodes": out_nodes, "links": out_links, "peaks": list(range(npk))}


if __name__ == "__main__":
    city = json.load(open(sys.argv[1]))
    json.dump(design(city), open(sys.argv[2], "w"))
