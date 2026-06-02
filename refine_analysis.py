import subprocess, numpy as np, time
from itertools import combinations
def parse(p):
    L=open(p).read().split('\n');n,k=map(int,L[0].split());R=[tuple(map(int,L[1+i].split())) for i in range(n)];return n,k,R
def mask_of(rects, xs, ys, xi, yi, nx, ny):
    d=np.zeros((nx+1,ny+1),dtype=np.int64)
    for x1,y1,x2,y2 in rects:
        d[xi[x1],yi[y1]]+=1;d[xi[x2],yi[y1]]-=1;d[xi[x1],yi[y2]]-=1;d[xi[x2],yi[y2]]+=1
    return np.cumsum(np.cumsum(d,0),1)[:nx,:ny]>0
def score(A,B):
    xs=sorted(set([r[0] for r in A+B]+[r[2] for r in A+B]));ys=sorted(set([r[1] for r in A+B]+[r[3] for r in A+B]))
    xi={v:i for i,v in enumerate(xs)};yi={v:i for i,v in enumerate(ys)};nx=len(xs)-1;ny=len(ys)-1
    wx=np.diff(np.array(xs,dtype=np.int64));hy=np.diff(np.array(ys,dtype=np.int64));cell=np.multiply.outer(wx,hy)
    U=mask_of(A,xs,ys,xi,yi,nx,ny);V=mask_of(B,xs,ys,xi,yi,nx,ny)
    return 1-float(cell[U^V].sum())/float(cell[U].sum())

def best_cover(rects, m, cap_cand=1400):
    # exact best-m cover (m in {1,2,3}) over candidate rectangles; returns (boxes, sd) or None if too big
    xs=sorted(set([r[0] for r in rects]+[r[2] for r in rects]));ys=sorted(set([r[1] for r in rects]+[r[3] for r in rects]))
    nx=len(xs)-1;ny=len(ys)-1
    if nx<1 or ny<1: return None
    xi={v:i for i,v in enumerate(xs)};yi={v:i for i,v in enumerate(ys)}
    wx=np.diff(np.array(xs,dtype=np.int64));hy=np.diff(np.array(ys,dtype=np.int64));cell=np.multiply.outer(wx,hy)
    U=mask_of(rects,xs,ys,xi,yi,nx,ny)
    cands=[];rect_of=[]
    for a in range(nx):
        for b in range(a+1,nx+1):
            for c in range(ny):
                for e in range(c+1,ny+1):
                    mm=np.zeros((nx,ny),dtype=bool);mm[a:b,c:e]=True
                    cands.append(mm);rect_of.append((xs[a],ys[c],xs[b],ys[e]))
    if len(cands)>cap_cand: return None
    cm=np.array(cands)  # (ncand, nx, ny)
    sd1=np.array([float(cell[U^mm].sum()) for mm in cands])
    if m==1:
        i=int(np.argmin(sd1));return [rect_of[i]],sd1[i]
    if m==2:
        best=1e18;bi=bj=0
        for i in range(len(cands)):
            mi=cands[i]
            for j in range(i,len(cands)):
                s=float(cell[U^(mi|cands[j])].sum())
                if s<best:best=s;bi=i;bj=j
        return [rect_of[bi],rect_of[bj]],best
    if m==3:
        best=1e18;bt=(0,0,0)
        nC=len(cands)
        if nC>350: return None
        for i in range(nC):
            for j in range(i,nC):
                mij=cands[i]|cands[j]
                for l in range(j,nC):
                    s=float(cell[U^(mij|cands[l])].sum())
                    if s<best:best=s;bt=(i,j,l)
        return [rect_of[bt[0]],rect_of[bt[1]],rect_of[bt[2]]],best
    return None

def overlap(box, rects):
    # area of box ∩ union(rects), approx via bbox overlap with each rect (upper bound ok for assignment)
    bx0,by0,bx1,by1=box
    a=0
    for x1,y1,x2,y2 in rects:
        ox=max(0,min(bx1,x2)-max(bx0,x1));oy=max(0,min(by1,y2)-max(by0,y1));a+=ox*oy
    return a

tot_g=tot_r=0.0
for cid in range(1,61):
    n,k,R=parse(f'pkg/cases/{cid}.in')
    r=subprocess.run(['./claude_cpp'],stdin=open(f'pkg/cases/{cid}.in'),capture_output=True)
    B=[tuple(map(int,l.split())) for l in r.stdout.decode().split('\n') if l.strip()]
    sg=score(R,B);tot_g+=sg
    # clusters by edge-adjacency
    par=list(range(n))
    def f(a):
        while par[a]!=a:par[a]=par[par[a]];a=par[a]
        return a
    for i in range(n):
        Ai=R[i]
        for j in range(i+1,n):
            Bj=R[j]
            xs_=Ai[0]<Bj[2] and Bj[0]<Ai[2];ys_=Ai[1]<Bj[3] and Bj[1]<Ai[3]
            xt=Ai[0]<=Bj[2] and Bj[0]<=Ai[2];yt=Ai[1]<=Bj[3] and Bj[1]<=Ai[3]
            if (xs_ and yt) or (ys_ and xt):
                ra,rb=f(i),f(j)
                if ra!=rb:par[ra]=rb
    from collections import defaultdict
    cl=defaultdict(list)
    for i in range(n):cl[f(i)].append(R[i])
    clusters=list(cl.values())
    # assign boxes to clusters by max overlap
    boxcl=defaultdict(list)
    for box in B:
        bestc=max(range(len(clusters)), key=lambda c: overlap(box,clusters[c]))
        boxcl[bestc].append(box)
    newB=[]
    for c,clr in enumerate(clusters):
        bx=boxcl.get(c,[])
        m=len(bx)
        if m==0: continue
        res=best_cover(clr,m) if m<=3 else None
        if res is not None:
            newB.extend(res[0])
        else:
            newB.extend(bx)
    # pad/trim to k
    while len(newB)<k: newB.append(B[0])
    newB=newB[:k]
    sr=score(R,newB);tot_r+=sr
    if sr-sg>0.003 or cid%15==0:
        print(f'c{cid}: global={sg:.4f} refined={sr:.4f} gain={sr-sg:+.4f}')
print(f'\nGLOBAL total={tot_g:.4f}  REFINED total={tot_r:.4f}  gain={tot_r-tot_g:+.4f}')
