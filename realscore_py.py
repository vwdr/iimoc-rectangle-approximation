import subprocess, sys, time
import numpy as np
def parse(path):
    L=open(path).read().split('\n');n,k=map(int,L[0].split());R=[tuple(map(int,L[1+i].split())) for i in range(n)];return n,k,R
def score(A,B):
    xs=sorted(set([r[0] for r in A+B]+[r[2] for r in A+B]));ys=sorted(set([r[1] for r in A+B]+[r[3] for r in A+B]))
    xi={v:i for i,v in enumerate(xs)};yi={v:i for i,v in enumerate(ys)};nx=len(xs)-1;ny=len(ys)-1
    wx=np.diff(np.array(xs,dtype=np.int64));hy=np.diff(np.array(ys,dtype=np.int64));cell=np.multiply.outer(wx,hy)
    def m(R):
        d=np.zeros((nx+1,ny+1),dtype=np.int64)
        for x1,y1,x2,y2 in R:d[xi[x1],yi[y1]]+=1;d[xi[x2],yi[y1]]-=1;d[xi[x1],yi[y2]]-=1;d[xi[x2],yi[y2]]+=1
        return np.cumsum(np.cumsum(d,0),1)[:nx,:ny]>0
    U=m(A);V=m(B);return 1-float(cell[U^V].sum())/float(cell[U].sum())
cmd=sys.argv[1:]
tot=0;mx=0;fails=0
for cid in range(1,61):
    n,k,R=parse(f'pkg/cases/{cid}.in')
    t0=time.time()
    try:
        r=subprocess.run(cmd,stdin=open(f'pkg/cases/{cid}.in'),capture_output=True,timeout=30)
        o=[tuple(map(int,l.split())) for l in r.stdout.decode().split('\n') if l.strip()]
        s=score(R,o) if len(o)==k else 0.0
        if len(o)!=k: fails+=1
    except Exception:
        s=0.0;fails+=1
    dt=time.time()-t0;mx=max(mx,dt);tot+=s
print(f'TOTAL={tot:.4f} maxtime={mx:.2f}s fails={fails}')
