from collections import Counter, defaultdict
import numpy as np
from scipy.signal import find_peaks, peak_widths
from sklearn.cluster import dbscan
from scipy.spatial.distance import euclidean

def parse_peakachu(fil, thre, res):

    D = defaultdict(dict)
    score_pool = defaultdict(dict)
    with open(fil, 'r') as source:
        for line in source:
            p = line.rstrip().split()
            c1, s1, s2, prob, v = p[0], int(p[1]), int(p[4]), float(p[6]), float(p[7])
            if prob >= thre:
                D[c1][(s1//res, s2//res)] = v
                score_pool[c1][(s1//res, s2//res)] = [prob, v]
    
    results = {}
    for c in D:
        tmp = local_clustering(D[c], min_count=3, r=2)
        intermediate = []
        for i in tmp:
            if i[0] in D[c]:
                intermediate.append([D[c][i[0]], i[0]])
        intermediate.sort(reverse=True)
        if len(intermediate) > 1:
            results[c] = second_run(intermediate)
        else:
            results[c] = []
            
    
    return results, score_pool

def second_run(sort_list):

    pos = np.r_[[i[1] for i in sort_list]]
    final_list = []
    _, labels = dbscan(pos, eps=3, min_samples=2)
    by_label = defaultdict(list)
    for idx, lbl in enumerate(labels):
        if lbl != -1:
            by_label[lbl].append((int(pos[idx, 0]), int(pos[idx, 1])))
    visited = set()
    for i, p in enumerate(sort_list):
        if p[1] in visited:
            continue
        c = labels[i]
        if c == -1:
            visited.add(p[1])
            final_list.append(p[1])
        else:
            final_list.append(p[1])
            visited.update(by_label[c])
    
    return final_list

def find_anchors(pos, min_count=3, min_dis=2, wlen=4):

    count = Counter(pos)
    refidx = range(min(count), max(count)+1)
    signal = np.r_[[count[i] for i in refidx]]
    summits = find_peaks(signal, height=min_count, distance=min_dis)[0]
    if summits.size == 0:
        return set()
    widths = peak_widths(signal, summits, rel_height=1, wlen=wlen)
    left_ips = np.round(widths[2]).astype(int)
    right_ips = np.round(widths[3]).astype(int)
    sorted_order = sorted(range(summits.size), key=lambda k: (signal[summits[k]], summits[k]), reverse=True)
    
    peaks = set()
    records = {}
    for k in sorted_order:
        i = int(summits[k])
        lb = refidx[int(left_ips[k])]
        rb = refidx[int(right_ips[k])]
        if not len(peaks):
            peaks.add((refidx[i], lb, rb))
            for b in range(lb, rb+1):
                records[b] = (refidx[i], lb, rb)
        else:
            for b in range(lb, rb+1):
                if b in records:
                    # merge anchors
                    m_lb = min(lb, records[b][1])
                    m_rb = max(rb, records[b][2])
                    summit = records[b][0] # always the highest summit
                    peaks.remove(records[b])
                    break
            else: # loop terminates normally
                m_lb, m_rb, summit = lb, rb, refidx[i]
            peaks.add((summit, m_lb, m_rb))
            for b in range(m_lb, m_rb+1):
                records[b] = (summit, m_lb, m_rb)
    
    return peaks

def _cluster_core(sort_list, r, visited, final_list):

    pos = np.r_[[i[1] for i in sort_list]]
    if len(pos) >= 2:
        _, labels = dbscan(pos, eps=r, min_samples=2)
        by_label = defaultdict(list)
        for idx, lbl in enumerate(labels):
            if lbl != -1:
                by_label[lbl].append(idx)
        pool = set()
        for i, p in enumerate(sort_list):
            if p[1] in pool:
                continue
            c = labels[i]
            if c == -1:
                continue
            sub = pos[by_label[c]]
            cen = p[1]
            rad = r
            Local = [p[1]]
            ini = -1
            while len(sub):
                if pool:
                    keep = np.fromiter(((int(q[0]), int(q[1])) not in pool for q in sub), dtype=bool, count=len(sub))
                    sub = sub[keep]
                    if len(sub) == 0:
                        break
                dists = np.hypot(sub[:, 0] - cen[0], sub[:, 1] - cen[1])
                inside = dists <= rad
                out_arr = sub[~inside]
                if inside.any():
                    for q in sub[inside]:
                        Local.append((int(q[0]), int(q[1])))
                if len(out_arr) == ini:
                    break
                ini = len(out_arr)
                tmp = np.asarray(Local)
                # assign centroid to a certain pixel
                cen = tuple(tmp.mean(axis=0).round().astype(int))
                ldists = np.hypot(tmp[:, 0] - cen[0], tmp[:, 1] - cen[1])
                rad = np.int64(np.round(ldists.max())) + r
                sub = out_arr
            for q in Local:
                pool.add(q)
            final_list.append((p[1], cen, rad))
        
        visited.update(pool)

def local_clustering(Donuts, min_count=3, r=2):

    final_list = []
    x = np.r_[[i[0] for i in Donuts]]
    y = np.r_[[i[1] for i in Donuts]]
    if x.size == 0:
        return final_list

    x_anchors = find_anchors(x, min_count=min_count, min_dis=r)
    y_anchors = find_anchors(y, min_count=min_count, min_dis=r)
    visited = set()

    # Map bin -> covering anchors to avoid O(|x_anchors| * |y_anchors| * width^2) empty scans
    x_list = list(x_anchors)
    y_list = list(y_anchors)
    x_bin_to_a = defaultdict(list)
    for xi_id, x_a in enumerate(x_list):
        for b in range(x_a[1], x_a[2] + 1):
            x_bin_to_a[b].append(xi_id)
    y_bin_to_a = defaultdict(list)
    for yi_id, y_a in enumerate(y_list):
        for b in range(y_a[1], y_a[2] + 1):
            y_bin_to_a[b].append(yi_id)

    pair_buckets = defaultdict(list)
    for i, j in zip(x, y):
        ii, jj = int(i), int(j)
        xas = x_bin_to_a.get(ii)
        if not xas:
            continue
        yas = y_bin_to_a.get(jj)
        if not yas:
            continue
        val = Donuts[(ii, jj)]
        for xi_id in xas:
            for yi_id in yas:
                pair_buckets[(xi_id, yi_id)].append((val, (ii, jj)))

    for key in sorted(pair_buckets):
        sort_list = pair_buckets[key]
        sort_list.sort(reverse=True)
        _cluster_core(sort_list, r, visited, final_list)
    
    sort_list = [] # out of anchor
    for i, j in zip(x, y):
        if (i,j) in visited:
            continue
        sort_list.append((Donuts[(i,j)], (i,j)))
    sort_list.sort(reverse=True)
    _cluster_core(sort_list, r, visited, final_list)

    x_summits = set([i[0] for i in x_anchors])
    y_summits = set([i[0] for i in y_anchors])
    for i, j in zip(x, y):
        if (i,j) in visited:
            continue
        
        if (i in x_summits) or (j in y_summits):
            final_list.append(((i,j), (i,j), 0))
    
    return final_list