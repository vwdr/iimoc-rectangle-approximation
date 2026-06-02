import sys
import time
import heapq
import random

W = 2000
SHIFT = 1000
FULL = (1 << W) - 1
START_TIME = time.time()
TIME_LIMIT = 4.75
END_TIME = START_TIME + TIME_LIMIT

target_rows = [0] * W
target_area = 0
ORIGINAL_RECTS = []
EXACT_COVER = []
HORIZONTAL_COVER = []
AREA_CACHE = {}


def rect_area(r):
    return max(0, r[2] - r[0]) * max(0, r[3] - r[1])


def norm_rect(r):
    x1, y1, x2, y2 = r
    x1 = max(0, min(W - 1, x1))
    y1 = max(0, min(W - 1, y1))
    x2 = max(1, min(W, x2))
    y2 = max(1, min(W, y2))
    if x1 >= x2:
        if x1 == W - 1:
            x1 -= 1
        x2 = x1 + 1
    if y1 >= y2:
        if y1 == W - 1:
            y1 -= 1
        y2 = y1 + 1
    return (x1, y1, x2, y2)


def build_target_rows(rects):
    rows = [0] * W
    for x1, y1, x2, y2 in rects:
        x1 += SHIFT
        y1 += SHIFT
        x2 += SHIFT
        y2 += SHIFT
        mask = ((1 << (x2 - x1)) - 1) << x1
        for y in range(y1, y2):
            rows[y] |= mask
    return rows


def area_in_target(rect):
    r = norm_rect(rect)
    v = AREA_CACHE.get(r)
    if v is not None:
        return v
    x1, y1, x2, y2 = r
    mask = ((1 << (x2 - x1)) - 1) << x1
    s = 0
    rows = target_rows
    for y in range(y1, y2):
        s += (rows[y] & mask).bit_count()
    if len(AREA_CACHE) < 250000:
        AREA_CACHE[r] = s
    return s


def row_intervals(bits):
    res = []
    while bits:
        lsb = bits & -bits
        x1 = lsb.bit_length() - 1
        shifted = bits >> x1
        zeros = (~shifted) & ((1 << (W - x1)) - 1)
        if zeros:
            ln = (zeros & -zeros).bit_length() - 1
        else:
            ln = W - x1
        x2 = x1 + ln
        res.append((x1, x2))
        bits &= ~(((1 << ln) - 1) << x1)
    return res


def extract_exact_cover(rows):
    rects = []
    active = {}
    for y, bits in enumerate(rows):
        cur = row_intervals(bits)
        curset = set(cur)
        for iv, sy in list(active.items()):
            if iv not in curset:
                rects.append((iv[0], sy, iv[1], y))
                del active[iv]
        for iv in cur:
            if iv not in active:
                active[iv] = y
    for iv, sy in active.items():
        rects.append((iv[0], sy, iv[1], W))
    return rects


def target_component_bboxes(rows):
    parent = []
    boxes = []

    def new_comp(r):
        parent.append(len(parent))
        boxes.append(r)
        return len(parent) - 1

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def unite(a, b):
        a, b = find(a), find(b)
        if a == b:
            return a
        parent[b] = a
        boxes[a] = bbox2(boxes[a], boxes[b])
        return a

    prev = []
    for y, bits in enumerate(rows):
        cur = []
        p = 0
        for x1, x2 in row_intervals(bits):
            cid = new_comp((x1, y, x2, y + 1))
            while p < len(prev) and prev[p][1] <= x1:
                p += 1
            q = p
            while q < len(prev) and prev[q][0] < x2:
                if prev[q][1] > x1:
                    cid = unite(cid, prev[q][2])
                q += 1
            root = find(cid)
            boxes[root] = bbox2(boxes[root], (x1, y, x2, y + 1))
            cur.append((x1, x2, root))
        prev = cur
    out = []
    seen = set()
    for i in range(len(parent)):
        r = find(i)
        if r not in seen:
            seen.add(r)
            out.append(norm_rect(boxes[r]))
    out.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    return out


def build_target_cols(rows):
    cols = [0] * W
    ybit = 1
    for bits in rows:
        b = bits
        while b:
            lsb = b & -b
            x1 = lsb.bit_length() - 1
            shifted = b >> x1
            zeros = (~shifted) & ((1 << (W - x1)) - 1)
            if zeros:
                ln = (zeros & -zeros).bit_length() - 1
            else:
                ln = W - x1
            for x in range(x1, x1 + ln):
                cols[x] |= ybit
            b &= ~(((1 << ln) - 1) << x1)
        ybit <<= 1
    return cols


def extract_horizontal_cover(rows):
    # Same canonical decomposition, but with x/y transposed. Some organic
    # unions decompose far better into horizontal spans than vertical spans.
    cols = build_target_cols(rows)
    tr = extract_exact_cover(cols)
    return [(x1, y1, x2, y2) for y1, x1, y2, x2 in tr]


def solution_rows(rects):
    rows = [0] * W
    for r in rects:
        x1, y1, x2, y2 = norm_rect(r)
        mask = ((1 << (x2 - x1)) - 1) << x1
        for y in range(y1, y2):
            rows[y] |= mask
    return rows


def evaluate_solution(rects):
    rows = solution_rows(rects)
    b_area = 0
    inter = 0
    for a, b in zip(target_rows, rows):
        b_area += b.bit_count()
        inter += (a & b).bit_count()
    sd = target_area + b_area - 2 * inter
    return sd, b_area, inter


def bbox2(a, b):
    return (min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3]))


def inter2(a, b):
    x1 = max(a[0], b[0])
    y1 = max(a[1], b[1])
    x2 = min(a[2], b[2])
    y2 = min(a[3], b[3])
    if x1 >= x2 or y1 >= y2:
        return None
    return (x1, y1, x2, y2)


def gap2(a, b):
    dx = max(0, max(a[0], b[0]) - min(a[2], b[2]))
    dy = max(0, max(a[1], b[1]) - min(a[3], b[3]))
    return dx + dy


def cluster_bboxes(rects, near=6):
    n = len(rects)
    if n == 0:
        return []
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def unite(a, b):
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for i in range(n):
        ai = rects[i]
        for j in range(i + 1, n):
            if gap2(ai, rects[j]) <= near:
                unite(i, j)
    boxes = {}
    for i, r in enumerate(rects):
        a = find(i)
        if a in boxes:
            boxes[a] = bbox2(boxes[a], r)
        else:
            boxes[a] = r
    out = list(boxes.values())
    out.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    return out


def prune_contained(rects):
    order = sorted(range(len(rects)), key=lambda i: rect_area(rects[i]), reverse=True)
    kept = []
    for idx in order:
        x1, y1, x2, y2 = rects[idx]
        contained = False
        for j in kept:
            a, b, c, d = rects[j]
            if a <= x1 and y1 >= b and x2 <= c and y2 <= d:
                contained = True
                break
        if not contained:
            kept.append(idx)
    out = [rects[i] for i in kept]
    out.sort(key=lambda r: (r[0], r[1], r[2], r[3]))
    return out


def prune_union_redundant(rects):
    if len(rects) <= 1:
        return rects[:]
    events = [[] for _ in range(W + 1)]
    for i, (x1, y1, x2, y2) in enumerate(rects):
        events[y1].append((i, 1))
        events[y2].append((i, -1))
    active = set()
    unique_rows = [0] * W
    for y in range(W):
        for i, typ in events[y]:
            if typ == 1:
                active.add(i)
            else:
                active.discard(i)
        if not active:
            continue
        diff = [0] * (W + 1)
        for i in active:
            x1, yy1, x2, yy2 = rects[i]
            diff[x1] += 1
            diff[x2] -= 1
        c = 0
        bits = 0
        start = -1
        for x in range(W):
            c += diff[x]
            if c == 1:
                if start < 0:
                    start = x
            elif start >= 0:
                bits |= ((1 << (x - start)) - 1) << start
                start = -1
        if start >= 0:
            bits |= ((1 << (W - start)) - 1) << start
        unique_rows[y] = bits

    kept = []
    for r in rects:
        x1, y1, x2, y2 = r
        mask = ((1 << (x2 - x1)) - 1) << x1
        useful = False
        for y in range(y1, y2):
            if unique_rows[y] & mask:
                useful = True
                break
        if useful:
            kept.append(r)
    return kept if kept else rects[:1]


def safe_prune_redundant(rects, deadline):
    # Remove only rectangles whose deletion is proved to preserve the union.
    # The cheap unique-cell sweep supplies candidates; each accepted deletion is
    # checked by rebuilding the exact row-bitset union of the remaining active
    # rectangles.
    if len(rects) <= 1 or time.time() > deadline - 0.05:
        return rects[:]
    rough = set(prune_union_redundant(rects))
    candidates = [i for i, r in enumerate(rects) if r not in rough]
    candidates.sort(key=lambda i: rect_area(rects[i]))
    active = [True] * len(rects)

    def exact_without(skip):
        rows = [0] * W
        for i, r in enumerate(rects):
            if not active[i] or i == skip:
                continue
            x1, y1, x2, y2 = r
            mask = ((1 << (x2 - x1)) - 1) << x1
            for y in range(y1, y2):
                rows[y] |= mask
        return rows == target_rows

    checked = 0
    for i in candidates:
        if time.time() > deadline - 0.05 or checked >= 80:
            break
        checked += 1
        if active[i] and exact_without(i):
            active[i] = False
    out = [r for i, r in enumerate(rects) if active[i]]
    return out if out else rects[:1]


def merge_priority(a, b):
    bb = bbox2(a, b)
    fp_bb = rect_area(bb) - area_in_target(bb)
    ia = inter2(a, b)
    if ia is None:
        fp_old = (rect_area(a) - area_in_target(a)) + (rect_area(b) - area_in_target(b))
    else:
        # Existing rectangles can overlap after earlier merges. Charge only the
        # extra false-positive cells introduced by replacing their union with
        # the bounding box, not the total false-positive area of the new box.
        fp_old = (rect_area(a) + rect_area(b) - rect_area(ia)
                  - (area_in_target(a) + area_in_target(b) - area_in_target(ia)))
    added = max(0, fp_bb - fp_old)
    gap = gap2(a, b)
    inflation = max(0, rect_area(bb) - rect_area(a) - rect_area(b))
    # False-positive area is the true first-order score loss. The remaining
    # terms make ties deterministic and keep merges spatially local.
    return added * 100000 + gap * 200 + inflation, added, gap


def drop_priority(r):
    at = area_in_target(r)
    fp = rect_area(r) - at
    # Dropping a mostly false-positive rectangle can be attractive late in the
    # merge process, but missing target cells is still expensive.
    return max(0, at - fp) * 100000 + at, at


def compress_to_k(rects, K):
    if len(rects) <= K:
        return rects[:]

    n0 = len(rects)
    active = {}
    ver = {}
    buckets = {}
    heap = []
    next_id = 0
    bucket_size = 80
    random.seed(1234567)

    def center_bucket(r):
        return (((r[0] + r[2]) // 2) // bucket_size,
                ((r[1] + r[3]) // 2) // bucket_size)

    def add_bucket(i, r):
        buckets.setdefault(center_bucket(r), []).append(i)

    def neighbor_ids(r, limit=18):
        bx, by = center_bucket(r)
        found = []
        seen = set()
        for rad in range(0, 5):
            for dx in range(-rad, rad + 1):
                for dy in range(-rad, rad + 1):
                    if max(abs(dx), abs(dy)) != rad:
                        continue
                    for j in buckets.get((bx + dx, by + dy), ()):
                        if j in active and j not in seen:
                            found.append(j)
                            seen.add(j)
                            if len(found) >= limit:
                                return found
        return found

    def push_merge(i, j):
        if i == j or i not in active or j not in active:
            return
        if i > j:
            i, j = j, i
        p, added, gap = merge_priority(active[i], active[j])
        heapq.heappush(heap, (p, 0, added, gap, i, j, ver[i], ver[j]))

    def push_drop(i):
        if i not in active:
            return
        p, at = drop_priority(active[i])
        heapq.heappush(heap, (p, 1, at, 0, i, -1, ver[i], -1))

    for r in rects:
        r = norm_rect(r)
        active[next_id] = r
        ver[next_id] = 0
        add_bucket(next_id, r)
        next_id += 1

    ids = list(active.keys())
    if len(ids) <= 220:
        for pos, i in enumerate(ids):
            for j in ids[pos + 1:]:
                push_merge(i, j)
            push_drop(i)
            if time.time() > END_TIME - 1.0 and len(active) > max(K, 2):
                break
    else:
        for i in ids:
            for j in neighbor_ids(active[i], 16):
                if j != i:
                    push_merge(i, j)
            push_drop(i)
            if time.time() > END_TIME - 1.0 and len(active) > max(K, 2):
                break
        if time.time() < END_TIME - 1.0:
            for keyfn in (
                lambda i: (active[i][0], active[i][1]),
                lambda i: (active[i][2], active[i][3]),
                lambda i: (active[i][1], active[i][0]),
                lambda i: (active[i][3], active[i][2]),
            ):
                order = sorted(ids, key=keyfn)
                for pos, i in enumerate(order):
                    for j in order[pos + 1:pos + 5]:
                        push_merge(i, j)
                    if time.time() > END_TIME - 1.0:
                        break

    def fallback_step():
        ids2 = list(active.keys())
        if len(ids2) <= K:
            return
        ids2.sort(key=lambda i: (active[i][0] + active[i][2], active[i][1] + active[i][3]))
        best = None
        for a, b in zip(ids2, ids2[1:]):
            p, added, gap = merge_priority(active[a], active[b])
            val = (p, a, b)
            if best is None or val < best:
                best = val
        if best is None:
            _, i = min((drop_priority(active[i])[0], i) for i in ids2)
            del active[i]
            return
        _, i, j = best
        active[i] = norm_rect(bbox2(active[i], active[j]))
        ver[i] += 1
        del active[j]
        add_bucket(i, active[i])
        for q in neighbor_ids(active[i], 20):
            if q != i:
                push_merge(i, q)
        push_drop(i)

    while len(active) > K:
        if time.time() > END_TIME - 0.65:
            # Finish deterministically even if the candidate heap is stale or
            # sparse. This path is score-aware enough for emergency cleanup.
            while len(active) > K:
                fallback_step()
                if time.time() > END_TIME - 0.25:
                    break
            break
        if not heap:
            fallback_step()
            continue
        item = heapq.heappop(heap)
        _, kind, _, _, i, j, vi, vj = item
        if i not in active or ver.get(i) != vi:
            continue
        if kind == 1:
            del active[i]
            continue
        if j not in active or ver.get(j) != vj:
            continue
        nr = norm_rect(bbox2(active[i], active[j]))
        del active[j]
        active[i] = nr
        ver[i] += 1
        add_bucket(i, nr)
        for q in neighbor_ids(nr, 20):
            if q != i:
                push_merge(i, q)
        push_drop(i)

    out = list(active.values())
    while len(out) > K:
        # Last-resort exact-ish trim: discard the rectangle whose removal loses
        # the least target area according to the target row bitsets.
        idx = min(range(len(out)), key=lambda t: (area_in_target(out[t]), rect_area(out[t])))
        out.pop(idx)
    return out


def target_bbox_inside(r):
    x1, y1, x2, y2 = norm_rect(r)
    mask = ((1 << (x2 - x1)) - 1) << x1
    bx1, bx2, by1, by2 = W, -1, W, -1
    for y in range(y1, y2):
        bits = target_rows[y] & mask
        if bits:
            lo = (bits & -bits).bit_length() - 1
            hi = bits.bit_length()
            if lo < bx1:
                bx1 = lo
            if hi > bx2:
                bx2 = hi
            if y < by1:
                by1 = y
            by2 = y + 1
    if bx2 < 0:
        return None
    return norm_rect((bx1, by1, bx2, by2))


def uncovered_rects(rects, limit=12):
    brows = solution_rows(rects)
    miss = [a & ~b for a, b in zip(target_rows, brows)]
    pieces = extract_exact_cover(miss)
    if time.time() < END_TIME - 0.25:
        pieces += extract_horizontal_cover(miss)
    seen = set()
    uniq = []
    for r in pieces:
        r = norm_rect(r)
        if r not in seen:
            seen.add(r)
            uniq.append(r)
    pieces = uniq
    pieces.sort(key=rect_area, reverse=True)
    return pieces[:limit]


def split_candidates_for_rect(r):
    x1, y1, x2, y2 = norm_rect(r)
    if x2 - x1 < 3 and y2 - y1 < 3:
        return []
    cuts_x = {x1 + (x2 - x1) // 2}
    cuts_y = {y1 + (y2 - y1) // 2}
    # Look for a strong empty vertical or horizontal separator inside the box.
    best_x = None
    best_x_empty = -1
    step_x = max(1, (x2 - x1) // 12)
    for cx in range(x1 + 1, x2, step_x):
        mask = 1 << cx
        empty = 0
        for y in range(y1, y2):
            if not (target_rows[y] & mask):
                empty += 1
        if empty > best_x_empty:
            best_x_empty = empty
            best_x = cx
    if best_x is not None:
        cuts_x.add(best_x)
    best_y = None
    best_y_empty = -1
    for cy in range(y1 + 1, y2, max(1, (y2 - y1) // 12)):
        bits = target_rows[cy] & (((1 << (x2 - x1)) - 1) << x1)
        empty = (x2 - x1) - bits.bit_count()
        if empty > best_y_empty:
            best_y_empty = empty
            best_y = cy
    if best_y is not None:
        cuts_y.add(best_y)

    out = []
    seen = set()
    for cx in cuts_x:
        if x1 < cx < x2:
            a = target_bbox_inside((x1, y1, cx, y2))
            b = target_bbox_inside((cx, y1, x2, y2))
            if a and b and a != b:
                key = tuple(sorted((a, b)))
                if key not in seen:
                    seen.add(key)
                    out.append((a, b))
    for cy in cuts_y:
        if y1 < cy < y2:
            a = target_bbox_inside((x1, y1, x2, cy))
            b = target_bbox_inside((x1, cy, x2, y2))
            if a and b and a != b:
                key = tuple(sorted((a, b)))
                if key not in seen:
                    seen.add(key)
                    out.append((a, b))
    out.sort(key=lambda ab: (rect_area(ab[0]) + rect_area(ab[1]) - area_in_target(ab[0]) - area_in_target(ab[1])))
    return out[:4]


def greedy_original_cover(K, deadline):
    if not ORIGINAL_RECTS:
        return []
    covered = [0] * W
    used = [False] * len(ORIGINAL_RECTS)
    ans = []
    # This start has no false positives because every chosen original rectangle
    # lies inside A. It is especially useful when many input rectangles overlap.
    while len(ans) < K and time.time() < deadline - 0.05:
        best_gain = 0
        best_i = -1
        best_mask = None
        for i, r in enumerate(ORIGINAL_RECTS):
            if used[i]:
                continue
            x1, y1, x2, y2 = r
            mask = ((1 << (x2 - x1)) - 1) << x1
            gain = 0
            rows = target_rows
            cov = covered
            for y in range(y1, y2):
                gain += (rows[y] & mask & ~cov[y]).bit_count()
            if gain > best_gain:
                best_gain = gain
                best_i = i
                best_mask = mask
        if best_i < 0:
            break
        used[best_i] = True
        r = ORIGINAL_RECTS[best_i]
        ans.append(r)
        x1, y1, x2, y2 = r
        mask = best_mask if best_mask is not None else ((1 << (x2 - x1)) - 1) << x1
        for y in range(y1, y2):
            covered[y] |= target_rows[y] & mask
    while ans and len(ans) < K:
        ans.append(ans[0])
    return ans


def top_cover_candidate(K):
    pieces = []
    pieces.extend(EXACT_COVER)
    pieces.extend(HORIZONTAL_COVER)
    seen = set()
    uniq = []
    for r in pieces:
        r = norm_rect(r)
        if r not in seen:
            seen.add(r)
            uniq.append(r)
    if not uniq:
        return []
    uniq.sort(key=rect_area, reverse=True)
    ans = uniq[:K]
    while len(ans) < K:
        ans.append(ans[0])
    return ans


def component_bbox_candidate(K):
    comps = target_component_bboxes(target_rows)
    if not comps:
        return []
    comps.sort(key=area_in_target, reverse=True)
    ans = comps[:K]
    while len(ans) < K:
        ans.append(ans[0])
    return ans


def top_original_candidate(K):
    if not ORIGINAL_RECTS:
        return []
    ans = sorted(ORIGINAL_RECTS, key=rect_area, reverse=True)[:K]
    while len(ans) < K:
        ans.append(ans[0])
    return ans


def rect_fp(r):
    return rect_area(r) - area_in_target(r)


def best_rect_split(r):
    x1, y1, x2, y2 = r
    base = rect_fp(r)
    best = None
    cuts = []
    if x2 - x1 >= 4:
        for q in (2, 3, 4, 5, 6):
            c = x1 + (x2 - x1) * q // 8
            if x1 < c < x2:
                cuts.append((0, c))
        step = max(1, (x2 - x1) // 28)
        col_cache = []
        for cx in range(x1 + 1, x2, step):
            occ = 0
            bit = 1 << cx
            for y in range(y1, y2):
                if target_rows[y] & bit:
                    occ += 1
            col_cache.append((occ, cx))
        col_cache.sort()
        for _, cx in col_cache[:4]:
            cuts.append((0, cx))
    if y2 - y1 >= 4:
        for q in (2, 3, 4, 5, 6):
            c = y1 + (y2 - y1) * q // 8
            if y1 < c < y2:
                cuts.append((1, c))
        step = max(1, (y2 - y1) // 28)
        row_mask = ((1 << (x2 - x1)) - 1) << x1
        row_cache = []
        for cy in range(y1 + 1, y2, step):
            row_cache.append(((target_rows[cy] & row_mask).bit_count(), cy))
        row_cache.sort()
        for _, cy in row_cache[:4]:
            cuts.append((1, cy))
    seen = set()
    bounded = []
    for c in cuts:
        if c not in seen:
            seen.add(c)
            bounded.append(c)
            if len(bounded) >= 18:
                break
    for axis, c in bounded:
        if axis == 0:
            a = target_bbox_inside((x1, y1, c, y2))
            b = target_bbox_inside((c, y1, x2, y2))
        else:
            a = target_bbox_inside((x1, y1, x2, c))
            b = target_bbox_inside((x1, c, x2, y2))
        if not a or not b:
            continue
        gain = base - rect_fp(a) - rect_fp(b)
        if gain > 0 and (best is None or gain > best[0]):
            best = (gain, a, b)
    return best


def guillotine_candidate(K, deadline):
    root = target_bbox_inside((0, 0, W, W))
    if root is None:
        return []
    boxes = [root]
    heap = []

    def best_split(idx):
        return best_rect_split(boxes[idx])

    sp = best_split(0)
    if sp:
        heapq.heappush(heap, (-sp[0], 0, sp[1], sp[2]))
    while len(boxes) < K and heap and time.time() < deadline - 0.05:
        neg_gain, idx, a, b = heapq.heappop(heap)
        if idx >= len(boxes):
            continue
        boxes[idx] = a
        boxes.append(b)
        sp = best_split(idx)
        if sp:
            heapq.heappush(heap, (-sp[0], idx, sp[1], sp[2]))
        ni = len(boxes) - 1
        sp = best_split(ni)
        if sp:
            heapq.heappush(heap, (-sp[0], ni, sp[1], sp[2]))
    while len(boxes) < K:
        boxes.append(boxes[0])
    return boxes[:K]


def guillotine_density_candidate(K, deadline):
    root = target_bbox_inside((0, 0, W, W))
    if root is None:
        return []
    boxes = [root]
    heap = []

    def split_score(r):
        sp = best_rect_split(r)
        if not sp:
            return None
        gain, a, b = sp
        cover = area_in_target(a) + area_in_target(b)
        fp = rect_fp(a) + rect_fp(b)
        # Prefer dense children when false-positive gains tie. This creates
        # different candidates from the pure FP guillotine but stays bounded.
        score = gain * 100000 + cover - fp * 3
        return score, a, b

    sp = split_score(root)
    if sp:
        heapq.heappush(heap, (-sp[0], 0, sp[1], sp[2]))
    while len(boxes) < K and heap and time.time() < deadline - 0.05:
        neg_score, idx, a, b = heapq.heappop(heap)
        if idx >= len(boxes):
            continue
        boxes[idx] = a
        boxes.append(b)
        for ii in (idx, len(boxes) - 1):
            sp = split_score(boxes[ii])
            if sp:
                heapq.heappush(heap, (-sp[0], ii, sp[1], sp[2]))
    while len(boxes) < K:
        boxes.append(boxes[0])
    return boxes[:K]


def component_guillotine_candidate(K, deadline):
    comps = target_component_bboxes(target_rows)
    if not comps:
        return []
    comps.sort(key=area_in_target, reverse=True)
    if len(comps) > K:
        ans = comps[:K]
        while len(ans) < K:
            ans.append(ans[0])
        return ans
    boxes = comps[:]
    heap = []
    for i, r in enumerate(boxes):
        sp = best_rect_split(r)
        if sp:
            heapq.heappush(heap, (-sp[0], i, sp[1], sp[2]))
    while len(boxes) < K and heap and time.time() < deadline - 0.05:
        neg_gain, idx, a, b = heapq.heappop(heap)
        if idx >= len(boxes):
            continue
        boxes[idx] = a
        boxes.append(b)
        for ii in (idx, len(boxes) - 1):
            sp = best_rect_split(boxes[ii])
            if sp:
                heapq.heappush(heap, (-sp[0], ii, sp[1], sp[2]))
    while len(boxes) < K:
        boxes.append(boxes[0])
    return boxes[:K]


def strip_candidate(K, vertical=True):
    root = target_bbox_inside((0, 0, W, W))
    if root is None:
        return []
    x1, y1, x2, y2 = root
    ans = []
    if vertical:
        span = x2 - x1
        for i in range(K):
            a = x1 + span * i // K
            b = x1 + span * (i + 1) // K
            r = target_bbox_inside((a, y1, b, y2))
            if r:
                ans.append(r)
    else:
        span = y2 - y1
        for i in range(K):
            a = y1 + span * i // K
            b = y1 + span * (i + 1) // K
            r = target_bbox_inside((x1, a, x2, b))
            if r:
                ans.append(r)
    while ans and len(ans) < K:
        ans.append(ans[0])
    return ans[:K]


def kmeans_candidate(K, deadline):
    if K <= 0 or time.time() > deadline - 0.05:
        return []
    units = EXACT_COVER
    if not units or len(units) <= K:
        ans = units[:]
        while ans and len(ans) < K:
            ans.append(ans[0])
        return ans[:K]
    if len(units) > 2600:
        units = sorted(units, key=rect_area, reverse=True)[:2600]
    m = len(units)
    weights = [max(1, rect_area(r)) for r in units]
    pts = [((r[0] + r[2]) * 0.5, (r[1] + r[3]) * 0.5) for r in units]

    first = max(range(m), key=lambda i: weights[i])
    centers = [pts[first]]
    min_d = [10**18] * m
    limit_k = min(K, m)
    while len(centers) < limit_k and time.time() < deadline - 0.08:
        cx, cy = centers[-1]
        for i, (px, py) in enumerate(pts):
            d = (px - cx) * (px - cx) + (py - cy) * (py - cy)
            if d < min_d[i]:
                min_d[i] = d
        nxt = max(range(m), key=lambda i: min_d[i] * weights[i])
        if min_d[nxt] <= 0:
            break
        centers.append(pts[nxt])

    assign = [0] * m
    for _ in range(3):
        if time.time() > deadline - 0.08:
            break
        sums = [[0.0, 0.0, 0.0] for _ in centers]
        for i, (px, py) in enumerate(pts):
            best = 0
            bestd = 10**30
            for c, (cx, cy) in enumerate(centers):
                d = (px - cx) * (px - cx) + (py - cy) * (py - cy)
                if d < bestd:
                    bestd = d
                    best = c
            assign[i] = best
            w = weights[i]
            sums[best][0] += px * w
            sums[best][1] += py * w
            sums[best][2] += w
        for c, s in enumerate(sums):
            if s[2] > 0:
                centers[c] = (s[0] / s[2], s[1] / s[2])

    boxes = [None] * len(centers)
    for i, r in enumerate(units):
        c = assign[i]
        boxes[c] = r if boxes[c] is None else bbox2(boxes[c], r)
    ans = [b for b in boxes if b is not None]
    ans.sort(key=area_in_target, reverse=True)
    while ans and len(ans) < K:
        ans.append(ans[0])
    return ans[:K]


def component_budget_solution(K, deadline):
    comps = target_component_bboxes(target_rows)
    if len(comps) <= 1 or len(comps) > K or time.time() > deadline - 0.2:
        return []
    groups = [[] for _ in comps]
    comp_order = sorted(range(len(comps)), key=lambda i: rect_area(comps[i]))
    for r in EXACT_COVER:
        cx = (r[0] + r[2]) // 2
        cy = (r[1] + r[3]) // 2
        chosen = -1
        for i in comp_order:
            b = comps[i]
            if b[0] <= cx < b[2] and b[1] <= cy < b[3]:
                chosen = i
                break
        if chosen < 0:
            chosen = min(range(len(comps)), key=lambda i: gap2(r, comps[i]))
        groups[chosen].append(r)

    active = [i for i, g in enumerate(groups) if g]
    if not active or len(active) > K:
        return []
    alloc = {i: 1 for i in active}
    areas = {i: sum(rect_area(r) for r in groups[i]) for i in active}
    rem = K - len(active)
    while rem > 0:
        best = -1
        bestv = -1
        for i in active:
            if alloc[i] < len(groups[i]):
                v = areas[i] / (alloc[i] + 1)
                if v > bestv:
                    bestv = v
                    best = i
        if best < 0:
            break
        alloc[best] += 1
        rem -= 1

    out = []
    global END_TIME
    for i in active:
        if time.time() > deadline - 0.08:
            break
        g = groups[i]
        a = min(alloc[i], len(g))
        if len(g) <= a:
            part = g[:]
        elif a == 1:
            part = [target_bbox_inside(comps[i]) or comps[i]]
        else:
            old_end = END_TIME
            END_TIME = min(deadline, time.time() + max(0.08, (deadline - time.time()) / max(1, len(active))))
            part = compress_to_k(g, a)
            END_TIME = old_end
        out.extend(part[:a])
    if not out:
        return []
    while len(out) < K:
        out.append(out[0])
    if len(out) > K:
        old_end = END_TIME
        END_TIME = deadline
        out = compress_to_k(out, K)
        END_TIME = old_end
    return out[:K]


def local_improve(rects, K, time_limit):
    global END_TIME
    END_TIME = min(END_TIME, START_TIME + time_limit)
    rects = [norm_rect(r) for r in rects[:K]]
    if not rects:
        rects = [ORIGINAL_RECTS[0] if ORIGINAL_RECTS else (0, 0, 1, 1)]
    while len(rects) < K:
        rects.append(rects[0])

    best_sd = evaluate_solution(rects)[0]

    def try_replace(idx, nr):
        nonlocal best_sd, rects
        if time.time() > END_TIME - 0.08:
            return False
        nr = norm_rect(nr)
        old = rects[idx]
        if nr == old:
            return False
        rects[idx] = nr
        sd = evaluate_solution(rects)[0]
        if sd < best_sd:
            best_sd = sd
            return True
        rects[idx] = old
        return False

    # Work first on rectangles with large false-positive margins.
    order = list(range(len(rects)))
    order.sort(key=lambda i: (rect_area(rects[i]) - area_in_target(rects[i]), rect_area(rects[i])), reverse=True)
    order = order[:min(len(order), 70)]

    for i in order:
        if time.time() > END_TIME - 0.12:
            break
        shrunk = target_bbox_inside(rects[i])
        if shrunk is not None:
            try_replace(i, shrunk)

    deltas = (-2, -1, 1, 2)
    improved = True
    passes = 0
    while improved and passes < 2 and time.time() < END_TIME - 0.12:
        improved = False
        passes += 1
        for i in order:
            if time.time() > END_TIME - 0.12:
                break
            x1, y1, x2, y2 = rects[i]
            trials = []
            for d in deltas:
                trials.append((x1 + d, y1, x2, y2))
                trials.append((x1, y1, x2 + d, y2))
                trials.append((x1, y1 + d, x2, y2))
                trials.append((x1, y1, x2, y2 + d))
            for nr in trials:
                if try_replace(i, nr):
                    improved = True
                    x1, y1, x2, y2 = rects[i]

    # Exact drop move: duplicate an existing useful rectangle to remove a
    # harmful output rectangle without changing the required output count.
    if time.time() < END_TIME - 0.25 and len(rects) >= 2:
        keep = sorted(range(len(rects)), key=lambda i: (area_in_target(rects[i]), rect_area(rects[i])), reverse=True)[:4]
        bad = sorted(range(len(rects)), key=lambda i: (rect_area(rects[i]) - area_in_target(rects[i]), -area_in_target(rects[i])), reverse=True)[:35]
        for i in bad:
            if time.time() > END_TIME - 0.10:
                break
            for j in keep:
                if i != j and try_replace(i, rects[j]):
                    break

    # Replace bad rectangles by currently missed target chunks or original
    # generator rectangles if doing so improves the exact symmetric difference.
    if time.time() < END_TIME - 0.25:
        bad = list(range(len(rects)))
        bad.sort(key=lambda i: (rect_area(rects[i]) - area_in_target(rects[i]), -area_in_target(rects[i])), reverse=True)
        candidates = uncovered_rects(rects, 10)
        candidates += sorted(EXACT_COVER, key=rect_area, reverse=True)[:20]
        candidates += sorted(HORIZONTAL_COVER, key=rect_area, reverse=True)[:20]
        if ORIGINAL_RECTS:
            candidates += sorted(ORIGINAL_RECTS, key=rect_area, reverse=True)[:30]
        seen = set()
        cand2 = []
        for c in candidates:
            c = norm_rect(c)
            if c not in seen:
                seen.add(c)
                cand2.append(c)
        for i in bad[:25]:
            for c in cand2:
                if time.time() > END_TIME - 0.08:
                    break
                try_replace(i, c)

    # Two-slot replacement: some bad approximations need two target pieces at
    # once. Single replacement can reject both individually because each misses
    # coverage that the other would restore. Keep the trial set tiny and accept
    # only exact score improvements.
    if time.time() < END_TIME - 0.25 and K >= 2:
        miss = uncovered_rects(rects, 8)
        pool = miss[:]
        pool += sorted(EXACT_COVER, key=rect_area, reverse=True)[:8]
        pool += sorted(HORIZONTAL_COVER, key=rect_area, reverse=True)[:8]
        if ORIGINAL_RECTS:
            pool += sorted(ORIGINAL_RECTS, key=rect_area, reverse=True)[:10]
        seen = set()
        cand = []
        for c in pool:
            c = norm_rect(c)
            if c not in seen:
                seen.add(c)
                cand.append(c)
                if len(cand) >= 14:
                    break
        bad2 = sorted(range(len(rects)), key=lambda i: (rect_area(rects[i]) - area_in_target(rects[i]), -area_in_target(rects[i])), reverse=True)[:12]
        slot_pairs = []
        for a in range(len(bad2)):
            for b in range(a + 1, len(bad2)):
                slot_pairs.append((bad2[a], bad2[b]))
        for i, j in slot_pairs[:24]:
            if time.time() > END_TIME - 0.10:
                break
            old_i, old_j = rects[i], rects[j]
            improved_pair = False
            for a in range(min(len(cand), 10)):
                if time.time() > END_TIME - 0.08:
                    break
                for b in range(a + 1, min(len(cand), 10)):
                    rects[i], rects[j] = cand[a], cand[b]
                    sd = evaluate_solution(rects)[0]
                    if sd < best_sd:
                        best_sd = sd
                        old_i, old_j = rects[i], rects[j]
                        improved_pair = True
                        break
                    rects[i], rects[j] = old_i, old_j
                if improved_pair:
                    break

    # Expand one existing rectangle toward a missed target piece when the exact
    # symmetric-difference evaluator says the added coverage is worth the extra
    # false positive area.
    if time.time() < END_TIME - 0.25:
        miss = uncovered_rects(rects, 8)
        if miss:
            ridx = sorted(range(len(rects)), key=lambda i: (area_in_target(rects[i]), -rect_area(rects[i])), reverse=True)[:45]
            pairs = []
            for i in ridx:
                for m in miss:
                    p, added, gap = merge_priority(rects[i], m)
                    pairs.append((p, i, m))
            pairs.sort()
            for _, i, m in pairs[:60]:
                if time.time() > END_TIME - 0.08:
                    break
                try_replace(i, bbox2(rects[i], m))

    # Merge-add move: sometimes every current rectangle is useful, but two can
    # be merged cheaply to free one slot for a large missed target island.
    if time.time() < END_TIME - 0.25 and K >= 2:
        miss = uncovered_rects(rects, 8)
        if miss:
            pairs = []
            m = len(rects)
            if m <= 90:
                for i in range(m):
                    for j in range(i + 1, m):
                        p, added, gap = merge_priority(rects[i], rects[j])
                        pairs.append((p, i, j))
            else:
                order2 = sorted(range(m), key=lambda i: (rects[i][0] + rects[i][2], rects[i][1] + rects[i][3]))
                for pos, i in enumerate(order2):
                    for j in order2[pos + 1:pos + 9]:
                        p, added, gap = merge_priority(rects[i], rects[j])
                        pairs.append((p, i, j))
            pairs.sort()
            for _, i, j in pairs[:35]:
                if time.time() > END_TIME - 0.10:
                    break
                if i >= len(rects) or j >= len(rects):
                    continue
                old_i, old_j = rects[i], rects[j]
                merged = norm_rect(bbox2(old_i, old_j))
                for c in miss:
                    if time.time() > END_TIME - 0.08:
                        break
                    rects[i], rects[j] = merged, norm_rect(c)
                    sd = evaluate_solution(rects)[0]
                    if sd < best_sd:
                        best_sd = sd
                        old_i, old_j = rects[i], rects[j]
                        break
                    rects[i], rects[j] = old_i, old_j

    # Split-drop move: replace one over-large merged box by two tighter boxes,
    # using the slot of a low-value rectangle. This repairs common L-shapes and
    # loosely connected pairs that a single bounding box approximates poorly.
    if time.time() < END_TIME - 0.25 and K >= 2:
        fp_order = list(range(len(rects)))
        fp_order.sort(key=lambda i: (rect_area(rects[i]) - area_in_target(rects[i]), rect_area(rects[i])), reverse=True)
        drop_order = list(range(len(rects)))
        drop_order.sort(key=lambda i: (area_in_target(rects[i]), rect_area(rects[i]) - area_in_target(rects[i])))
        for i in fp_order[:18]:
            if time.time() > END_TIME - 0.10:
                break
            splits = split_candidates_for_rect(rects[i])
            if not splits:
                continue
            old_i = rects[i]
            for j in drop_order[:18]:
                if i == j or time.time() > END_TIME - 0.08:
                    break
                old_j = rects[j]
                for a, b in splits:
                    rects[i], rects[j] = a, b
                    sd = evaluate_solution(rects)[0]
                    if sd < best_sd:
                        best_sd = sd
                        old_i, old_j = rects[i], rects[j]
                        break
                    rects[i], rects[j] = old_i, old_j

    return rects[:K]


def print_solution(rects):
    if not rects:
        rects = [ORIGINAL_RECTS[0] if ORIGINAL_RECTS else (0, 0, 1, 1)]
    rects = [norm_rect(r) for r in rects]
    # The caller should already have exactly K, but keep this function safe.
    K = PRINT_K
    while len(rects) < K:
        rects.append(rects[0])
    rects = rects[:K]
    out = []
    for x1, y1, x2, y2 in rects:
        x1, y1, x2, y2 = norm_rect((x1, y1, x2, y2))
        out.append(f"{x1 - SHIFT} {y1 - SHIFT} {x2 - SHIFT} {y2 - SHIFT}")
    sys.stdout.write("\n".join(out))


def main():
    global target_rows, target_area, ORIGINAL_RECTS, EXACT_COVER, HORIZONTAL_COVER, PRINT_K, END_TIME
    data = list(map(int, sys.stdin.buffer.read().split()))
    if not data:
        return
    N, K = data[0], data[1]
    PRINT_K = K
    rects_in = []
    p = 2
    for _ in range(N):
        x1, y1, x2, y2 = data[p], data[p + 1], data[p + 2], data[p + 3]
        p += 4
        rects_in.append((x1, y1, x2, y2))
    ORIGINAL_RECTS = [norm_rect((x1 + SHIFT, y1 + SHIFT, x2 + SHIFT, y2 + SHIFT)) for x1, y1, x2, y2 in rects_in]
    ORIGINAL_RECTS = prune_contained(ORIGINAL_RECTS)
    if len(ORIGINAL_RECTS) <= K:
        ans = ORIGINAL_RECTS[:]
        while len(ans) < K:
            ans.append(ans[0])
        print_solution(ans)
        return

    target_rows = build_target_rows(rects_in)
    target_area = sum(r.bit_count() for r in target_rows)
    if len(ORIGINAL_RECTS) > K and len(ORIGINAL_RECTS) <= 1000 and time.time() < END_TIME - 1.2:
        ORIGINAL_RECTS = safe_prune_redundant(ORIGINAL_RECTS, min(END_TIME - 1.0, time.time() + 0.45))
        if len(ORIGINAL_RECTS) <= K:
            ans = ORIGINAL_RECTS[:]
            while len(ans) < K:
                ans.append(ans[0])
            print_solution(ans)
            return
    EXACT_COVER = extract_exact_cover(target_rows)
    if len(EXACT_COVER) > K:
        HORIZONTAL_COVER = extract_horizontal_cover(target_rows)
        if len(HORIZONTAL_COVER) < len(EXACT_COVER):
            EXACT_COVER, HORIZONTAL_COVER = HORIZONTAL_COVER, EXACT_COVER
    else:
        HORIZONTAL_COVER = []

    if len(EXACT_COVER) <= K:
        ans = EXACT_COVER[:]
        while len(ans) < K:
            ans.append(ans[0])
    else:
        starts = [EXACT_COVER]
        if HORIZONTAL_COVER and HORIZONTAL_COVER != EXACT_COVER:
            starts.append(HORIZONTAL_COVER)
        # The input rectangles are an exact union representation and often
        # reflect the hidden clustered generator. Try them as a separate start
        # instead of mixing overlapping and disjoint cost models.
        if ORIGINAL_RECTS and len(ORIGINAL_RECTS) > K:
            starts.append(ORIGINAL_RECTS)

        hard_deadline = START_TIME + TIME_LIMIT
        reserve = 1.15
        candidates = []
        whole = target_bbox_inside((0, 0, W, W))
        if whole is not None:
            bb_ans = [whole]
            while len(bb_ans) < K:
                bb_ans.append(whole)
            candidates.append(bb_ans)
        top_ans = top_cover_candidate(K)
        if len(top_ans) == K:
            candidates.append(top_ans)
        top_orig_ans = top_original_candidate(K)
        if len(top_orig_ans) == K:
            candidates.append(top_orig_ans)
        if hard_deadline - time.time() > 1.8:
            comp_box_ans = component_bbox_candidate(K)
            if len(comp_box_ans) == K:
                candidates.append(comp_box_ans)
        if hard_deadline - time.time() > 1.6:
            gui_ans = guillotine_candidate(K, min(hard_deadline - reserve, time.time() + 0.45))
            if len(gui_ans) == K:
                candidates.append(gui_ans)
            gui_dense = guillotine_density_candidate(K, min(hard_deadline - reserve, time.time() + 0.25))
            if len(gui_dense) == K:
                candidates.append(gui_dense)
        if K <= 150 and len(ORIGINAL_RECTS) > K and hard_deadline - time.time() > 2.0:
            g_limit = min(len(ORIGINAL_RECTS), max(K + 1, min(3 * K, 220)))
            g = greedy_original_cover(g_limit, time.time() + 0.35)
            if len(g) > K:
                END_TIME = min(hard_deadline - reserve, time.time() + 0.45)
                g = compress_to_k(g, K)
            while g and len(g) < K:
                g.append(g[0])
            if len(g) == K:
                candidates.append(g)
        comps = cluster_bboxes(ORIGINAL_RECTS)
        if 0 < len(comps) <= K:
            cc = comps[:]
            while len(cc) < K:
                cc.append(cc[0])
            candidates.append(cc)
        uniq_starts = []
        seen_starts = set()
        for st in sorted(starts, key=len):
            key = tuple(st)
            if key not in seen_starts:
                seen_starts.add(key)
                uniq_starts.append(st)
        starts = uniq_starts[:3]
        for idx, st in enumerate(starts):
            rem = hard_deadline - time.time()
            left = len(starts) - idx
            if rem <= 0.2:
                break
            budget = max(0.35, min(1.25, (rem - reserve) / max(1, left)))
            END_TIME = min(hard_deadline, time.time() + budget)
            cand = compress_to_k(st, K)
            while len(cand) < K:
                cand.append(cand[0] if cand else (ORIGINAL_RECTS[0] if ORIGINAL_RECTS else (0, 0, 1, 1)))
            if len(cand) > K:
                cand = cand[:K]
            candidates.append(cand)
        if not candidates:
            candidates = [compress_to_k(EXACT_COVER, K)]
        ranked = sorted(candidates, key=lambda c: evaluate_solution(c)[0])
        best_ans = ranked[0]
        best_sd = evaluate_solution(best_ans)[0]
        improve_count = 1
        if len(ranked) > 1 and hard_deadline - time.time() > 1.25:
            improve_count = min(3, len(ranked))
        for cand in ranked[:improve_count]:
            rem = hard_deadline - time.time()
            if rem <= 0.18:
                break
            END_TIME = min(hard_deadline, time.time() + max(0.25, (rem - 0.08) / max(1, improve_count)))
            improved = local_improve(cand[:], K, TIME_LIMIT)
            sd = evaluate_solution(improved)[0]
            if sd < best_sd:
                best_sd = sd
                best_ans = improved
        END_TIME = hard_deadline
        ans = best_ans

    print_solution(ans)


PRINT_K = 1

if __name__ == "__main__":
    main()
