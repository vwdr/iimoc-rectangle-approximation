import time
import importlib
import numpy as np
from gen import gen_case
import claude
from score import symdiff_score


def run(seed):
    N, K, rects = gen_case(seed)
    t0 = time.time()
    claude.START = time.time()
    out = claude.approximate(N, K, rects)
    dt = time.time() - t0
    assert len(out) == K, (len(out), K)
    s, sd, au = symdiff_score(list(rects), list(out))
    return s, dt, N, K


if __name__ == "__main__":
    import sys
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 60
    total = 0.0
    worst = []
    maxt = 0.0
    for seed in range(1, n + 1):
        s, dt, N, K = run(seed)
        total += s
        maxt = max(maxt, dt)
        worst.append((s, seed, N, K, dt))
    worst.sort()
    print(f"tests={n} avg_score={total/n:.6f} sum={total:.4f} max_time={maxt:.2f}s")
    print("worst cases (score, seed, N, K, time):")
    for w in worst[:12]:
        print(f"  score={w[0]:.5f} seed={w[1]} N={w[2]} K={w[3]} t={w[4]:.2f}")
