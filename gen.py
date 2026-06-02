import random
import numpy as np


def gen_case(seed, N=None, lo=-1000, hi=1000):
    rng = random.Random(seed)
    if N is None:
        N = rng.randint(1, 1000)
    rects = []

    def fresh():
        w = rng.randint(1, 50)
        h = rng.randint(1, 50)
        x1 = rng.randint(lo, hi - 1)
        y1 = rng.randint(lo, hi - 1)
        x2 = min(hi, x1 + w)
        y2 = min(hi, y1 + h)
        if x2 <= x1:
            x2 = x1 + 1
        if y2 <= y1:
            y2 = y1 + 1
        return [x1, y1, x2, y2]

    for i in range(N):
        if i == 0 or rng.random() < 0.30:
            rects.append(fresh())
        else:
            base = rects[rng.randrange(len(rects))]
            bx1, by1, bx2, by2 = base
            w = bx2 - bx1
            h = by2 - by1
            cx = (bx1 + bx2) / 2.0 + rng.gauss(0, 0.5 * w)
            cy = (by1 + by2) / 2.0 + rng.gauss(0, 0.5 * h)
            nw = max(1, int(round(w * np.exp(rng.gauss(0, 0.4)))))
            nh = max(1, int(round(h * np.exp(rng.gauss(0, 0.4)))))
            x1 = int(round(cx - nw / 2.0))
            y1 = int(round(cy - nh / 2.0))
            x1 = max(lo, min(hi - 1, x1))
            y1 = max(lo, min(hi - 1, y1))
            x2 = min(hi, x1 + nw)
            y2 = min(hi, y1 + nh)
            if x2 <= x1:
                x2 = x1 + 1
            if y2 <= y1:
                y2 = y1 + 1
            rects.append([x1, y1, x2, y2])

    rng.shuffle(rects)

    # clusters by interior intersection (transitive)
    parent = list(range(N))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def inter(a, b):
        return (a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3])

    for a in range(N):
        for b in range(a + 1, N):
            if inter(rects[a], rects[b]):
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
    C = len(set(find(a) for a in range(N)))
    K = rng.randint(C, N)
    return N, K, [tuple(r) for r in rects]


if __name__ == "__main__":
    import sys
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    N, K, rects = gen_case(seed)
    print(N, K)
    for r in rects:
        print(*r)
