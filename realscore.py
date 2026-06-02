import subprocess, sys, time, glob, os
import numpy as np
def parse(path):
    L=open(path).read().split('\n')
    n,k=map(int,L[0].split())
    R=[tuple(map(int,L[1+i].split())) for i in range(n)]
    return n,k,R
def score(inrects, out):
    A=inrects; B=out
    xs=sorted(set([r[0] for r in A+B]+[r[2] for r in A+B]))
    ys=sorted(set([r[1] for r in A+B]+[r[3] for r in A+B]))
    xi={v:i for i,v in enumerate(xs)};yi={v:i for i,v in enumerate(ys)}
    nx=len(xs)-1;ny=len(ys)-1
    wx=np.diff(np.array(xs,dtype=np.int64));hy=np.diff(np.array(ys,dtype=np.int64))
    cell=np.multiply.outer(wx,hy)
    def mask(R):
        d=np.zeros((nx+1,ny+1),dtype=np.int64)
        for x1,y1,x2,y2 in R:
            d[xi[x1],yi[y1]]+=1;d[xi[x2],yi[y1]]-=1;d[xi[x1],yi[y2]]-=1;d[xi[x2],yi[y2]]+=1
        return np.cumsum(np.cumsum(d,0),1)[:nx,:ny]>0
    U=mask(A);V=mask(B)
    aU=float(cell[U].sum()); sd=float(cell[U^V].sum())
    return 1.0-sd/aU if aU>0 else 1.0
binary=sys.argv[1] if len(sys.argv)>1 else './claude_cpp'
cids=range(1,61)
tot=0.0; mx=0; worst=[]
for cid in cids:
    n,k,R=parse(f'pkg/cases/{cid}.in')
    t0=time.time()
    r=subprocess.run([binary],stdin=open(f'pkg/cases/{cid}.in'),capture_output=True,timeout=20)
    dt=time.time()-t0; mx=max(mx,dt)
    out=[tuple(map(int,l.split())) for l in r.stdout.decode().split('\n') if l.strip()]
    sc=score(R,out) if len(out)==k else 0.0
    tot+=sc; worst.append((sc,cid,n,k,dt))
worst.sort()
print(f'TOTAL={tot:.5f}  (target 58.67) maxtime={mx:.2f}s')
print('worst 12:')
for w in worst[:12]: print(f'  c{w[1]} score={w[0]:.4f} N={w[2]} K={w[3]} t={w[4]:.2f}')
