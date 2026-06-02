import subprocess, time, sys
from gen import gen_case
from score import symdiff_score
import claude
tot_old=tot_new=0.0
old_fail=0
for s in range(1,61):
    N,K,rects=gen_case(s)
    inp=f"{N} {K}\n"+"\n".join(f"{a} {b} {c} {d}" for a,b,c,d in rects)+"\n"
    try:
        r=subprocess.run([sys.executable,"solution.py"],input=inp.encode(),capture_output=True,timeout=15)
        out=[tuple(map(int,l.split())) for l in r.stdout.decode().split("\n") if l.strip()]
        so=symdiff_score(rects,out)[0] if len(out)==K else 0.0
        if len(out)!=K: old_fail+=1
    except Exception:
        so=0.0; old_fail+=1
    claude.START=time.time()
    sn=symdiff_score(rects,claude.approximate(N,K,rects))[0]
    tot_old+=so; tot_new+=sn
print(f"OLD sum={tot_old:.4f} avg={tot_old/60:.5f} fails={old_fail}")
print(f"NEW sum={tot_new:.4f} avg={tot_new/60:.5f}")
print(f"NEW - OLD = {tot_new-tot_old:+.4f}")
