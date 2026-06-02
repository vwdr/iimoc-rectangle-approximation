import numpy as np, sys, time
from ortools.sat.python import cp_model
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

def cpsat_cover(rects, m, tl, hint=None):
    xs=sorted(set([r[0] for r in rects]+[r[2] for r in rects]));ys=sorted(set([r[1] for r in rects]+[r[3] for r in rects]))
    nx=len(xs)-1;ny=len(ys)-1
    xi={v:i for i,v in enumerate(xs)};yi={v:i for i,v in enumerate(ys)}
    wx=[xs[i+1]-xs[i] for i in range(nx)];hy=[ys[j+1]-ys[j] for j in range(ny)]
    U=np.zeros((nx,ny),dtype=bool)
    for x1,y1,x2,y2 in rects:
        for i in range(xi[x1],xi[x2]):
            for j in range(yi[y1],yi[y2]): U[i][j]=True
    md=cp_model.CpModel()
    a=[md.NewIntVar(0,nx-1,f'a{r}') for r in range(m)]
    b=[md.NewIntVar(1,nx,f'b{r}') for r in range(m)]
    c=[md.NewIntVar(0,ny-1,f'c{r}') for r in range(m)]
    d=[md.NewIntVar(1,ny,f'd{r}') for r in range(m)]
    for r in range(m): md.Add(a[r]<b[r]); md.Add(c[r]<d[r])
    for r in range(m-1): md.Add(a[r]<=a[r+1])  # symmetry break
    xin=[[md.NewBoolVar(f'xi{r}_{i}') for i in range(nx)] for r in range(m)]
    yin=[[md.NewBoolVar(f'yi{r}_{j}') for j in range(ny)] for r in range(m)]
    for r in range(m):
        for i in range(nx):
            md.Add(a[r]<=i).OnlyEnforceIf(xin[r][i]); md.Add(b[r]>=i+1).OnlyEnforceIf(xin[r][i])
            le=md.NewBoolVar('');gt=md.NewBoolVar('')
            md.Add(a[r]>i).OnlyEnforceIf(le);md.Add(b[r]<=i).OnlyEnforceIf(gt)
            md.AddBoolOr([le,gt]).OnlyEnforceIf(xin[r][i].Not())
        for j in range(ny):
            md.Add(c[r]<=j).OnlyEnforceIf(yin[r][j]); md.Add(d[r]>=j+1).OnlyEnforceIf(yin[r][j])
            le=md.NewBoolVar('');gt=md.NewBoolVar('')
            md.Add(c[r]>j).OnlyEnforceIf(le);md.Add(d[r]<=j).OnlyEnforceIf(gt)
            md.AddBoolOr([le,gt]).OnlyEnforceIf(yin[r][j].Not())
    obj=[]
    for i in range(nx):
        for j in range(ny):
            cov=md.NewBoolVar(f'cov{i}_{j}')
            ins=[]
            for r in range(m):
                t=md.NewBoolVar('')
                md.AddBoolAnd([xin[r][i],yin[r][j]]).OnlyEnforceIf(t)
                md.AddBoolOr([xin[r][i].Not(),yin[r][j].Not()]).OnlyEnforceIf(t.Not())
                ins.append(t)
            md.AddMaxEquality(cov,ins)
            ar=wx[i]*hy[j]
            if U[i][j]: obj.append(ar*(1-cov))
            else: obj.append(ar*cov)
    md.Minimize(sum(obj))
    sol=cp_model.CpSolver(); sol.parameters.max_time_in_seconds=tl; sol.parameters.num_search_workers=4
    st=sol.Solve(md)
    if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        out=[]
        for r in range(m):
            out.append((xs[sol.Value(a[r])],ys[sol.Value(c[r])],xs[sol.Value(b[r])],ys[sol.Value(d[r])]))
        return out, sol.ObjectiveValue(), (st==cp_model.OPTIMAL)
    return None,None,False

if __name__=='__main__':
    cid=int(sys.argv[1]); tl=float(sys.argv[2]) if len(sys.argv)>2 else 20
    n,k,R=parse(f'pkg/cases/{cid}.in')
    best=[tuple(map(int,l.split())) for l in open(f'pkg/best/{cid}.out').read().split('\n') if l.strip()]
    print(f'c{cid} current best score={score(R,best):.4f}')
    # decompose (edge-adjacency)
    par=list(range(n))
    def f(x):
        while par[x]!=x:par[x]=par[par[x]];x=par[x]
        return x
    for i in range(n):
        A=R[i]
        for j in range(i+1,n):
            B=R[j]
            xs_=A[0]<B[2] and B[0]<A[2];ys_=A[1]<B[3] and B[1]<A[3]
            xt=A[0]<=B[2] and B[0]<=A[2];yt=A[1]<=B[3] and B[1]<=A[3]
            if (xs_ and yt) or (ys_ and xt):
                ra,rb=f(i),f(j)
                if ra!=rb:par[ra]=rb
    from collections import defaultdict
    cl=defaultdict(list)
    for i in range(n):cl[f(i)].append(R[i])
    clusters=list(cl.values())
    # assign best boxes to clusters
    def ov(box,rs):
        s=0
        for x1,y1,x2,y2 in rs:
            ox=max(0,min(box[2],x2)-max(box[0],x1));oy=max(0,min(box[3],y2)-max(box[1],y1));s+=ox*oy
        return s
    boxcl=defaultdict(list)
    for box in best:
        bc=max(range(len(clusters)),key=lambda c:ov(box,clusters[c]));boxcl[bc].append(box)
    def clu_area(rs):
        xs=sorted(set([r[0] for r in rs]+[r[2] for r in rs]));ys=sorted(set([r[1] for r in rs]+[r[3] for r in rs]))
        xi={v:i for i,v in enumerate(xs)};yi={v:i for i,v in enumerate(ys)};nx=len(xs)-1;ny=len(ys)-1
        wx=np.diff(np.array(xs,dtype=np.int64));hy=np.diff(np.array(ys,dtype=np.int64));cell=np.multiply.outer(wx,hy)
        d=np.zeros((nx+1,ny+1),dtype=np.int64)
        for x1,y1,x2,y2 in rs:d[xi[x1],yi[y1]]+=1;d[xi[x2],yi[y1]]-=1;d[xi[x1],yi[y2]]-=1;d[xi[x2],yi[y2]]+=1
        U=np.cumsum(np.cumsum(d,0),1)[:nx,:ny]>0;return float(cell[U].sum())
    def clu_sd(rs,bx):
        return (1-score(rs,bx))*clu_area(rs) if bx else clu_area(rs)
    # box index -> cluster
    cur_boxes=list(best); 
    # map each best box to its cluster (by max overlap) and indices
    boxidx_cl=[max(range(len(clusters)),key=lambda c:ov(box,clusters[c])) for box in best]
    cl_to_idx={}
    for i,c in enumerate(boxidx_cl): cl_to_idx.setdefault(c,[]).append(i)
    solved=0
    t0=time.time()
    base=score(R,cur_boxes)
    order=sorted(cl_to_idx.keys(),key=lambda c:-len(cl_to_idx[c]))
    for c in order:
        if time.time()-t0>tl: break
        rs=clusters[c];idxs=cl_to_idx[c];m=len(idxs)
        cxs=len(set([r[0] for r in rs]+[r[2] for r in rs]));cys=len(set([r[1] for r in rs]+[r[3] for r in rs]))
        cells=(cxs-1)*(cys-1)
        if m<2 or m>22 or cells>2000: continue
        res,obj,opt=cpsat_cover(rs,m,min(140,tl))
        if res is None or len(res)!=m: continue
        old_b=[cur_boxes[i] for i in idxs]
        for t,i in enumerate(idxs): cur_boxes[i]=res[t]
        ns=score(R,cur_boxes)
        if ns>base+1e-9: base=ns; solved+=1
        else:
            for t,i in enumerate(idxs): cur_boxes[i]=old_b[t]
    newB=cur_boxes
    ns=score(R,newB); 
    if ns>score(R,best)+1e-9:
        open(f'pkg/best/{cid}.out','w').write('\n'.join(f'{b[0]} {b[1]} {b[2]} {b[3]}' for b in newB)+'\n')
    print(f'c{cid} CP-SAT: {solved} improved, {score(R,best):.4f}->{ns:.4f}  t={time.time()-t0:.1f}s')
