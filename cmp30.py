import subprocess, time
from gen import gen_case
from score import symdiff_score
import claude as PY
tc=tp=0.0; mx=0; nc=0; cwins=0
for s in range(1,31):
    N,K,rects=gen_case(s)
    inp=f"{N} {K}\n"+"\n".join(f"{a} {b} {c} {d}" for a,b,c,d in rects)+"\n"
    t0=time.time(); r=subprocess.run(["./claude_cpp"],input=inp.encode(),capture_output=True); dt=time.time()-t0; mx=max(mx,dt)
    oc=[tuple(map(int,l.split())) for l in r.stdout.decode().split("\n") if l.strip()]
    sc=symdiff_score(rects,oc)[0] if len(oc)==K else 0.0
    PY.START=time.time(); op=PY.approximate(N,K,rects); sp=symdiff_score(rects,op)[0]
    tc+=sc; tp+=sp; nc+=1
    if sc>sp+1e-6: cwins+=1
print(f"seeds 1-30  PYTHON avg={tp/nc:.5f}  C++ avg={tc/nc:.5f}  diff={(tc-tp)/nc:+.5f}  cppwins={cwins}/30  maxt={mx:.2f}s")
