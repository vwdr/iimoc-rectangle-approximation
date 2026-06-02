import subprocess, time, sys
from gen import gen_case
from score import symdiff_score
seeds = list(range(1, 21))
tot_c=tot_p=0.0; mxc=mxp=0.0; rows=[]
import claude as PY
for s in seeds:
    N,K,rects=gen_case(s)
    inp=f"{N} {K}\n"+"\n".join(f"{a} {b} {c} {d}" for a,b,c,d in rects)+"\n"
    # C++
    t0=time.time()
    r=subprocess.run(["./claude_cpp"],input=inp.encode(),capture_output=True,timeout=12)
    tc=time.time()-t0; mxc=max(mxc,tc)
    outc=[tuple(map(int,l.split())) for l in r.stdout.decode().split("\n") if l.strip()]
    sc=symdiff_score(rects,outc)[0] if len(outc)==K else 0.0
    # Python
    PY.START=time.time(); t0=time.time()
    outp=PY.approximate(N,K,rects); tp=time.time()-t0; mxp=max(mxp,tp)
    sp=symdiff_score(rects,outp)[0]
    tot_c+=sc; tot_p+=sp; rows.append((s,N,K,sp,sc,tc))
print("seed   N    K    PY      C++")
for s,N,K,sp,sc,tc in rows:
    fl=" +" if sc>sp+1e-6 else (" -" if sp>sc+1e-6 else "")
    print(f"{s:>3} {N:>4} {K:>4}  {sp:.4f}  {sc:.4f}{fl}  (cpp {tc:.2f}s)")
print(f"\nPY avg={tot_p/len(seeds):.5f}  C++ avg={tot_c/len(seeds):.5f}  diff={(tot_c-tot_p)/len(seeds):+.5f}")
print(f"max cpp time={mxc:.2f}s")
