import sys
import numpy as np


def parse_rects(lines):
    out = []
    for ln in lines:
        ln = ln.strip()
        if not ln:
            continue
        a, b, c, d = map(int, ln.split())
        out.append((a, b, c, d))
    return out


def symdiff_score(input_rects, output_rects):
    A = input_rects
    B = output_rects
    xs = sorted(set([r[0] for r in A + B] + [r[2] for r in A + B]))
    ys = sorted(set([r[1] for r in A + B] + [r[3] for r in A + B]))
    xi = {v: i for i, v in enumerate(xs)}
    yi = {v: i for i, v in enumerate(ys)}
    nx = len(xs) - 1
    ny = len(ys) - 1
    wx = np.diff(np.array(xs, dtype=np.float64))
    hy = np.diff(np.array(ys, dtype=np.float64))
    cell = np.multiply.outer(wx, hy)

    def mask(R):
        d = np.zeros((nx + 1, ny + 1), dtype=np.int64)
        for (x1, y1, x2, y2) in R:
            i0 = xi[x1]; i1 = xi[x2]; j0 = yi[y1]; j1 = yi[y2]
            d[i0, j0] += 1; d[i1, j0] -= 1; d[i0, j1] -= 1; d[i1, j1] += 1
        c = np.cumsum(np.cumsum(d, axis=0), axis=1)[:nx, :ny]
        return c > 0

    U = mask(A)
    V = mask(B)
    areaU = float(cell[U].sum())
    sd = float(cell[U ^ V].sum())
    score = 1.0 - sd / areaU if areaU > 0 else 1.0
    return score, sd, areaU


if __name__ == "__main__":
    inp = open(sys.argv[1]).read().split("\n")
    n, k = map(int, inp[0].split())
    A = parse_rects(inp[1:1 + n])
    B = parse_rects(open(sys.argv[2]).read().split("\n"))
    assert len(B) == k, f"expected {k} output rects, got {len(B)}"
    s, sd, au = symdiff_score(A, B)
    print(f"K={k} outrects={len(B)} areaU={au} symdiff={sd} score={s:.6f}")
