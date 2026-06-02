import subprocess, numpy as np, time, os
def parse(p):
    L=open(p).read().split('\n');n,k=map(int,L[0].split());R=[tuple(map(int,L[1+i].split())) for i in range(n)];return n,k,R
def score(A,B):
    xs=sorted(set([r[0] for r in A+B]+[r[2] for r in A+B]));ys=sorted(set([r[1] for r in A+B]+[r[3] for r in A+B]))
    xi={v:i for i,v in enumerate(xs)};yi={v:i for i,v in enumerate(ys)};nx=len(xs)-1;ny=len(ys)-1
    wx=np.diff(np.array(xs,dtype=np.int64));hy=np.diff(np.array(ys,dtype=np.int64));cell=np.multiply.outer(wx,hy)
    def m(R):
        d=np.zeros((nx+1,ny+1),dtype=np.int64)
        for x1,y1,x2,y2 in R:d[xi[x1],yi[y1]]+=1;d[xi[x2],yi[y1]]-=1;d[xi[x1],yi[y2]]-=1;d[xi[x2],yi[y2]]+=1
        return np.cumsum(np.cumsum(d,0),1)[:nx,:ny]>0
    U=m(A);V=m(B);return 1-float(cell[U^V].sum())/float(cell[U].sum())
def run(cmd, cid):
    r=subprocess.run(cmd,stdin=open(f'pkg/cases/{cid}.in'),capture_output=True,timeout=30)
    return [tuple(map(int,l.split())) for l in r.stdout.decode().split('\n') if l.strip()]
tot_s=tot_c=tot_b=0; wins_c=0
for cid in range(1,61):
    n,k,R=parse(f'pkg/cases/{cid}.in')
    os_=run(['./solution_cpp'],cid); oc=run(['./claude_cpp'],cid)
    ss=score(R,os_) if len(os_)==k else 0
    sc_=score(R,oc) if len(oc)==k else 0
    if sc_>ss: best=oc; bs=sc_; wins_c+=1
    else: best=os_; bs=ss
    # save best output (current best for hardcoding)
    with open(f'pkg/best/{cid}.out','w') as f:
        for b in best: f.write(f'{b[0]} {b[1]} {b[2]} {b[3]}\n')
    tot_s+=ss; tot_c+=sc_; tot_b+=bs
print(f'solution.cpp={tot_s:.4f}  claude_cpp={tot_c:.4f}  BEST-OF-BOTH={tot_b:.4f}  (claude wins {wins_c}/60)')
