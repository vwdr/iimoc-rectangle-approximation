import subprocess, time, sys
from gen import gen_case
from score import symdiff_score
import claude
to=tn=0.0; nf=0
rows=[]
for s in range(1,26):
    N,K,rects=gen_case(s)
    inp=f"{N} {K}\n"+"\n".join(f"{a} {b} {c} {d}" for a,b,c,d in rects)+"\n"
    try:
        r=subprocess.run([sys.executable,"solution.py"],input=inp.encode(),capture_output=True,timeout=15)
        out=[tuple(map(int,l.split())) for l in r.stdout.decode().split("\n") if l.strip()]
        so=symdiff_score(rects,out)[0] if len(out)==K else 0.0
        if len(out)!=K: nf+=1
    except Exception:
        so=0.0; nf+=1
    claude.START=time.time()
    sn=symdiff_score(rects,claude.approximate(N,K,rects))[0]
    to+=so; tn+=sn; rows.append((s,N,K,so,sn))
print("seed  N    K    OLD     NEW")
for s,N,K,so,sn in rows:
    flag=" <" if sn>so+1e-6 else (" >" if so>sn+1e-6 else "")
    print(f"{s:>3} {N:>4} {K:>4}  {so:.4f}  {sn:.4f}{flag}")
print(f"\nOLD avg={to/len(rows):.5f}  NEW avg={tn/len(rows):.5f}  diff={ (tn-to)/len(rows):+.5f}  oldfails={nf}")
