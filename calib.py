import subprocess, time, sys
from gen import gen_case
from score import symdiff_score
seeds=list(range(1,16))
tot_old=tot_new=0.0; n=0
import claude
for s in seeds:
    N,K,rects=gen_case(s)
    inp=f"{N} {K}\n"+"\n".join(f"{a} {b} {c} {d}" for a,b,c,d in rects)+"\n"
    # old
    t0=time.time()
    try:
        r=subprocess.run([sys.executable,"solution.py"],input=inp.encode(),capture_output=True,timeout=12)
        out=[tuple(map(int,l.split())) for l in r.stdout.decode().split("\n") if l.strip()]
        if len(out)!=K:
            so=0.0
        else:
            so,_,_=symdiff_score(rects,out)
    except Exception as e:
        so=float('nan')
    told=time.time()-t0
    # new
    claude.START=time.time()
    out2=claude.approximate(N,K,rects)
    sn,_,_=symdiff_score(rects,out2)
    tot_old+=so; tot_new+=sn; n+=1
    print(f"seed={s} N={N} K={K} OLD={so:.4f}({told:.1f}s) NEW={sn:.4f}")
print(f"\nAVG OLD={tot_old/n:.5f}  NEW={tot_new/n:.5f}")
