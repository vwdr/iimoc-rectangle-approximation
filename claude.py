import sys
import time
import heapq
from array import array

START = time.time()
TIME_LIMIT = 4.0  # judge limit 5s; leave margin for slower hardware / GC

try:
    (0).bit_count

    def popcount(x):
        return x.bit_count()
except AttributeError:
    def popcount(x):
        return bin(x).count('1')


def approximate(N, K, rects):
    if K >= N:
        res = list(rects)
        while len(res) < K:
            res.append(rects[0])
        return res[:K]

    # ---- hybrid grid: X unit over coord span, Y compressed ----
    minx = min(r[0] for r in rects)
    maxx = max(r[2] for r in rects)
    Wc = maxx - minx  # number of unit X columns
    yset = set()
    for r in rects:
        yset.add(r[1]); yset.add(r[3])
    ys = sorted(yset)
    yidx = {v: i for i, v in enumerate(ys)}
    ny = len(ys) - 1
    if Wc <= 0 or ny <= 0:
        res = list(rects)
        while len(res) < K:
            res.append(rects[0])
        return res[:K]
    hy = [ys[j + 1] - ys[j] for j in range(ny)]

    cboxes = []
    for (x1, y1, x2, y2) in rects:
        cboxes.append((x1 - minx, x2 - minx, yidx[y1], yidx[y2]))

    # U row bitmasks (target coverage)
    U = [0] * ny
    for (a, b, j0, j1) in cboxes:
        m = ((1 << (b - a)) - 1) << a
        for j in range(j0, j1):
            U[j] |= m
    areaU = 0
    for j in range(ny):
        areaU += hy[j] * popcount(U[j])
    if areaU == 0:
        res = list(rects)
        while len(res) < K:
            res.append(rects[0])
        return res[:K]

    # ---- greedy agglomerative merge; V = union of current boxes (monotone) ----
    V = U[:]  # union of all input boxes == U
    active = {}
    for idx, b in enumerate(cboxes):
        active[idx] = b
    next_id = N
    nactive = N

    def merge_cost(b1, b2):
        a = b1[0] if b1[0] < b2[0] else b2[0]
        b = b1[1] if b1[1] > b2[1] else b2[1]
        j0 = b1[2] if b1[2] < b2[2] else b2[2]
        j1 = b1[3] if b1[3] > b2[3] else b2[3]
        colmask = ((1 << (b - a)) - 1) << a
        cost = 0
        for j in range(j0, j1):
            rem = colmask & ~V[j]
            if rem:
                cost += hy[j] * popcount(rem)
        return cost, (a, b, j0, j1)

    def touch(p, q):
        return (p[0] <= q[1] and q[0] <= p[1] and p[2] <= q[3] and q[2] <= p[3])

    CAP = 28
    heap = []
    # initial overlapping/touching candidate pairs via x-sweep (capped per box)
    order = sorted(active.keys(), key=lambda k: active[k][0])
    M = len(order)
    for a in range(M):
        ba = active[order[a]]
        a1 = ba[1]; a2 = ba[2]; a3 = ba[3]
        cnt = 0
        for b in range(a + 1, M):
            bj = active[order[b]]
            if bj[0] > a1:
                break
            if a2 <= bj[3] and bj[2] <= a3:
                cst, _ = merge_cost(ba, bj)
                heapq.heappush(heap, (cst, order[a], order[b]))
                cnt += 1
                if cnt >= CAP:
                    break

    def push_merges(idx):
        b = active[idx]
        cnt = 0
        for jid, bj in active.items():
            if jid != idx and touch(b, bj):
                cst, _ = merge_cost(b, bj)
                heapq.heappush(heap, (cst, idx, jid))
                cnt += 1
                if cnt >= CAP:
                    break

    merge_deadline = START + TIME_LIMIT * 0.5
    pop_ctr = 0
    while nactive > K and heap:
        pop_ctr += 1
        if (pop_ctr & 1023) == 0 and time.time() > merge_deadline:
            break
        cst, ia, ib = heapq.heappop(heap)
        if ia not in active or ib not in active:
            continue
        cur, box = merge_cost(active[ia], active[ib])
        if cur > cst:
            heapq.heappush(heap, (cur, ia, ib))
            continue
        a, b, j0, j1 = box
        colmask = ((1 << (b - a)) - 1) << a
        for j in range(j0, j1):
            V[j] |= colmask
        del active[ia]
        del active[ib]
        active[next_id] = box
        nid = next_id
        next_id += 1
        nactive -= 1
        if nactive > K:
            push_merges(nid)

    boxes = list(active.values())
    del V

    # fast safety-net reduction
    while len(boxes) > K:
        boxes.sort(key=lambda b: (b[0] >> 3, b[2], b[0]))
        need = len(boxes) - K
        pairs = need if need < len(boxes) // 2 else len(boxes) // 2
        merged = []
        for t in range(pairs):
            p = boxes[2 * t]; q = boxes[2 * t + 1]
            merged.append((p[0] if p[0] < q[0] else q[0], p[1] if p[1] > q[1] else q[1],
                           p[2] if p[2] < q[2] else q[2], p[3] if p[3] > q[3] else q[3]))
        merged.extend(boxes[2 * pairs:])
        boxes = merged

    optimize(boxes, K, Wc, ny, hy, U, areaU)

    out = []
    for (a, b, j0, j1) in boxes:
        out.append((a + minx, ys[j0], b + minx, ys[j1]))
    while len(out) < K:
        out.append(out[0] if out else rects[0])
    return out[:K]


def edge_opt(box, count, U, hy, Wc, ny):
    """Grow/shrink each edge of box (kept in `count`) while it reduces symmetric
    difference. count is list[ny] of array('i') over Wc unit X-cells."""
    a, b, j0, j1 = box
    sd_delta = 0
    changed = True
    while changed:
        changed = False
        # LEFT grow (X column a-1)
        while a > 0:
            x = a - 1
            g = 0
            for j in range(j0, j1):
                if count[j][x] == 0:
                    g += hy[j] if (U[j] >> x) & 1 else -hy[j]
            if g > 0:
                for j in range(j0, j1):
                    count[j][x] += 1
                a -= 1; sd_delta -= g; changed = True
            else:
                break
        # LEFT shrink (X column a)
        while b - a > 1:
            x = a
            loss = 0
            for j in range(j0, j1):
                if count[j][x] == 1:
                    loss += hy[j] if (U[j] >> x) & 1 else -hy[j]
            if loss < 0:
                for j in range(j0, j1):
                    count[j][x] -= 1
                a += 1; sd_delta += loss; changed = True
            else:
                break
        # RIGHT grow (X column b)
        while b < Wc:
            x = b
            g = 0
            for j in range(j0, j1):
                if count[j][x] == 0:
                    g += hy[j] if (U[j] >> x) & 1 else -hy[j]
            if g > 0:
                for j in range(j0, j1):
                    count[j][x] += 1
                b += 1; sd_delta -= g; changed = True
            else:
                break
        # RIGHT shrink (X column b-1)
        while b - a > 1:
            x = b - 1
            loss = 0
            for j in range(j0, j1):
                if count[j][x] == 1:
                    loss += hy[j] if (U[j] >> x) & 1 else -hy[j]
            if loss < 0:
                for j in range(j0, j1):
                    count[j][x] -= 1
                b -= 1; sd_delta += loss; changed = True
            else:
                break
        # BOTTOM grow (row j0-1)
        while j0 > 0:
            jj = j0 - 1
            cj = count[jj]; Uj = U[jj]; h = hy[jj]
            g = 0
            for x in range(a, b):
                if cj[x] == 0:
                    g += h if (Uj >> x) & 1 else -h
            if g > 0:
                for x in range(a, b):
                    cj[x] += 1
                j0 -= 1; sd_delta -= g; changed = True
            else:
                break
        # BOTTOM shrink (row j0)
        while j1 - j0 > 1:
            jj = j0
            cj = count[jj]; Uj = U[jj]; h = hy[jj]
            loss = 0
            for x in range(a, b):
                if cj[x] == 1:
                    loss += h if (Uj >> x) & 1 else -h
            if loss < 0:
                for x in range(a, b):
                    cj[x] -= 1
                j0 += 1; sd_delta += loss; changed = True
            else:
                break
        # TOP grow (row j1)
        while j1 < ny:
            jj = j1
            cj = count[jj]; Uj = U[jj]; h = hy[jj]
            g = 0
            for x in range(a, b):
                if cj[x] == 0:
                    g += h if (Uj >> x) & 1 else -h
            if g > 0:
                for x in range(a, b):
                    cj[x] += 1
                j1 += 1; sd_delta -= g; changed = True
            else:
                break
        # TOP shrink (row j1-1)
        while j1 - j0 > 1:
            jj = j1 - 1
            cj = count[jj]; Uj = U[jj]; h = hy[jj]
            loss = 0
            for x in range(a, b):
                if cj[x] == 1:
                    loss += h if (Uj >> x) & 1 else -h
            if loss < 0:
                for x in range(a, b):
                    cj[x] -= 1
                j1 -= 1; sd_delta += loss; changed = True
            else:
                break
    return (a, b, j0, j1), sd_delta


def maxsum_place(box, count, U, hy, Wc, ny, cap_rows=44, cap_w=90):
    """Re-place `box` (already removed from count) as the max symdiff-reduction
    rectangle within a bounded window around it. Returns new box (monotonic)."""
    a, b, j0, j1 = box
    if (j1 - j0) > cap_rows or (b - a) > cap_w:
        return None
    mj = (cap_rows - (j1 - j0)) // 2
    mx = (cap_w - (b - a)) // 2
    wj0 = j0 - mj if j0 - mj > 0 else 0
    wj1 = j1 + mj if j1 + mj < ny else ny
    wa = a - mx if a - mx > 0 else 0
    wb = b + mx if b + mx < Wc else Wc
    rows = wj1 - wj0
    width = wb - wa
    # per-row weight arrays over [wa,wb): 0 if covered by others else +/-hy
    Wt = []
    for r in range(rows):
        j = wj0 + r
        cj = count[j]; Uj = U[j]; h = hy[j]
        row = [0] * width
        x = wa
        xi = 0
        while xi < width:
            if cj[x] == 0:
                row[xi] = h if (Uj >> x) & 1 else -h
            x += 1; xi += 1
        Wt.append(row)
    best = None
    brect = (a, b, j0, j1)
    for top in range(rows):
        col = [0] * width
        for bot in range(top, rows):
            wr = Wt[bot]
            for xi in range(width):
                col[xi] += wr[xi]
            cur = 0; cs = 0; b1 = None; bs = 0; be = 0
            for xi in range(width):
                if cur <= 0:
                    cur = col[xi]; cs = xi
                else:
                    cur += col[xi]
                if b1 is None or cur > b1:
                    b1 = cur; bs = cs; be = xi
            if best is None or b1 > best:
                best = b1
                brect = (wa + bs, wa + be + 1, wj0 + top, wj0 + bot + 1)
    return brect


def maxsum_window(count, U, hy, wa, wb, wj0, wj1, cap_rows=46, cap_w=92):
    """Best symdiff-reduction rectangle within window [wa,wb)x[wj0,wj1) (clamped
    to caps, centered). Returns rect or None."""
    if wb - wa > cap_w:
        mid = (wa + wb) // 2
        wa = mid - cap_w // 2
        wb = wa + cap_w
    if wj1 - wj0 > cap_rows:
        mid = (wj0 + wj1) // 2
        wj0 = mid - cap_rows // 2
        wj1 = wj0 + cap_rows
    rows = wj1 - wj0
    width = wb - wa
    if rows <= 0 or width <= 0:
        return None
    Wt = []
    for r in range(rows):
        j = wj0 + r
        cj = count[j]; Uj = U[j]; h = hy[j]
        row = [0] * width
        for xi in range(width):
            x = wa + xi
            if cj[x] == 0:
                row[xi] = h if (Uj >> x) & 1 else -h
        Wt.append(row)
    best = None; brect = None
    for top in range(rows):
        col = [0] * width
        for bot in range(top, rows):
            wr = Wt[bot]
            for xi in range(width):
                col[xi] += wr[xi]
            cur = 0; cs = 0; b1 = None; bs = 0; be = 0
            for xi in range(width):
                if cur <= 0:
                    cur = col[xi]; cs = xi
                else:
                    cur += col[xi]
                if b1 is None or cur > b1:
                    b1 = cur; bs = cs; be = xi
            if best is None or b1 > best:
                best = b1
                brect = (wa + bs, wa + be + 1, wj0 + top, wj0 + bot + 1)
    return brect


def add_box(box, count):
    a, b, j0, j1 = box
    for j in range(j0, j1):
        cj = count[j]
        for x in range(a, b):
            cj[x] += 1


def del_box(box, count):
    a, b, j0, j1 = box
    for j in range(j0, j1):
        cj = count[j]
        for x in range(a, b):
            cj[x] -= 1


def maxsum_pass(boxes, count, U, hy, Wc, ny, deadline):
    changed = False
    for k in range(len(boxes)):
        if time.time() > deadline:
            return changed
        a, b, j0, j1 = boxes[k]
        for j in range(j0, j1):
            cj = count[j]
            for x in range(a, b):
                cj[x] -= 1
        nb = maxsum_place((a, b, j0, j1), count, U, hy, Wc, ny)
        if nb is None:
            nb = (a, b, j0, j1)
        na, nb2, nj0, nj1 = nb
        for j in range(nj0, nj1):
            cj = count[j]
            for x in range(na, nb2):
                cj[x] += 1
        if nb != (a, b, j0, j1):
            boxes[k] = nb
            changed = True
    return changed


def optimize(boxes, K, Wc, ny, hy, U, areaU):
    if not boxes:
        return
    deadline = START + TIME_LIMIT
    # build count grid (list[ny] of array('i', Wc)) via per-row difference arrays
    count = [array('i', bytes(4 * Wc)) for _ in range(ny)]
    rdiff = [array('i', bytes(4 * (Wc + 1))) for _ in range(ny)]
    for (a, b, j0, j1) in boxes:
        for j in range(j0, j1):
            d = rdiff[j]
            d[a] += 1
            d[b] -= 1
    for j in range(ny):
        d = rdiff[j]; cj = count[j]
        acc = 0
        for x in range(Wc):
            acc += d[x]
            cj[x] = acc
    del rdiff

    # initial symmetric difference (via V from boxes)
    Vm = [0] * ny
    for (a, b, j0, j1) in boxes:
        colmask = ((1 << (b - a)) - 1) << a
        for j in range(j0, j1):
            Vm[j] |= colmask
    cur_sd = 0
    for j in range(ny):
        cur_sd += hy[j] * popcount(U[j] ^ Vm[j])
    del Vm

    nb = len(boxes)

    def descend():
        for _ in range(40):
            if time.time() > deadline:
                return
            ch = False
            for k in range(nb):
                if time.time() > deadline:
                    return
                box, d = edge_opt(boxes[k], count, U, hy, Wc, ny)
                if d != 0:
                    boxes[k] = box
                    ch = True
            if not ch:
                return

    descend()
    # interleave monotonic max-sum re-placement with edge-descent, time-bounded so
    # the ILS still gets a fair share of the budget (esp. for large grids).
    now = time.time()
    ms_deadline = now + 0.35 * (deadline - now)
    for _ in range(8):
        if time.time() > ms_deadline:
            break
        ch = maxsum_pass(boxes, count, U, hy, Wc, ny, ms_deadline)
        descend()
        if not ch:
            break
    cur_sd = compute_sd(boxes, U, hy, ny)
    if cur_sd <= 0:
        return

    import random
    rng = random.Random(2027)

    def usefulness(box):
        a, b, j0, j1 = box
        s = 0
        for j in range(j0, j1):
            cj = count[j]; Uj = U[j]; h = hy[j]
            for x in range(a, b):
                if cj[x] == 1:
                    s += h if (Uj >> x) & 1 else -h
        return s

    def touch(p, q):
        return (p[0] <= q[1] and q[0] <= p[1] and p[2] <= q[3] and q[2] <= p[3])

    def least_useful(sample):
        k1 = rng.randrange(nb); bestc = usefulness(boxes[k1])
        for _ in range(sample - 1):
            k = rng.randrange(nb)
            s = usefulness(boxes[k])
            if s < bestc:
                bestc = s; k1 = k
        return k1

    since_descend = 0
    while time.time() < deadline and cur_sd > 0:
        # ---- move A: relocate a useless box onto an uncovered-U region ----
        if rng.random() < 0.5:
            kk = least_useful(min(nb, 18))
            ob = boxes[kk]
            del_box(ob, count)
            seed = None
            for _ in range(70):
                jj = rng.randrange(ny)
                uj = U[jj]
                if uj == 0:
                    continue
                xx = rng.randrange(Wc)
                if ((uj >> xx) & 1) and count[jj][xx] == 0:
                    seed = (jj, xx); break
            if seed is None:
                add_box(ob, count)
            else:
                jj, xx = seed
                count[jj][xx] += 1
                newbox, _ = edge_opt((xx, xx + 1, jj, jj + 1), count, U, hy, Wc, ny)
                boxes[kk] = newbox
                sd = compute_sd(boxes, U, hy, ny)
                if sd < cur_sd:
                    cur_sd = sd
                    since_descend += 1
                    if since_descend >= 6:
                        since_descend = 0
                        descend()
                        cur_sd = compute_sd(boxes, U, hy, ny)
                else:
                    del_box(newbox, count)
                    add_box(ob, count)
                    boxes[kk] = ob
            continue
        # ---- move B: repartition two adjacent boxes ----
        k1 = least_useful(min(nb, 18))
        b1 = boxes[k1]
        # find an adjacent partner box to repartition with
        k2 = -1
        for _ in range(40):
            k = rng.randrange(nb)
            if k != k1 and touch(b1, boxes[k]):
                k2 = k; break
        if k2 < 0:
            for k in range(nb):
                if k != k1 and touch(b1, boxes[k]):
                    k2 = k; break
        if k2 < 0:
            k2 = (k1 + 1) % nb
        b2 = boxes[k2]
        del_box(b1, count)
        del_box(b2, count)
        wa = min(b1[0], b2[0]); wb = max(b1[1], b2[1])
        wj0 = min(b1[2], b2[2]); wj1 = max(b1[3], b2[3])
        r1 = maxsum_window(count, U, hy, wa, wb, wj0, wj1)
        if r1 is None:
            r1 = b1
        add_box(r1, count)
        r2 = maxsum_window(count, U, hy, wa, wb, wj0, wj1)
        if r2 is None:
            r2 = b2
        add_box(r2, count)
        boxes[k1] = r1
        boxes[k2] = r2
        sd = compute_sd(boxes, U, hy, ny)
        if sd < cur_sd:
            cur_sd = sd
            since_descend += 1
            if since_descend >= 6:
                since_descend = 0
                descend()
                cur_sd = compute_sd(boxes, U, hy, ny)
        else:
            # revert (only the two boxes were touched)
            del_box(r1, count)
            del_box(r2, count)
            add_box(b1, count)
            add_box(b2, count)
            boxes[k1] = b1
            boxes[k2] = b2


def compute_sd(boxes, U, hy, ny):
    Vm = [0] * ny
    for (a, b, j0, j1) in boxes:
        colmask = ((1 << (b - a)) - 1) << a
        for j in range(j0, j1):
            Vm[j] |= colmask
    sd = 0
    for j in range(ny):
        sd += hy[j] * popcount(U[j] ^ Vm[j])
    return sd


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    N = int(data[0]); K = int(data[1])
    rects = []
    p = 2
    for _ in range(N):
        rects.append((int(data[p]), int(data[p + 1]), int(data[p + 2]), int(data[p + 3])))
        p += 4
    res = approximate(N, K, rects)
    out = []
    ap = out.append
    for r in res:
        ap("%d %d %d %d" % r)
    sys.stdout.write("\n".join(out))
    sys.stdout.write("\n")


if __name__ == "__main__":
    main()
