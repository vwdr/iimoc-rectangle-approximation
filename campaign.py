import subprocess, numpy as np, os, sys
from concurrent.futures import ProcessPoolExecutor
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
def job(a):
    cid,seed,tlim=a
    try:
        r=subprocess.run(['./claude_cfg',str(tlim),str(seed)],stdin=open(f'pkg/cases/{cid}.in'),capture_output=True,timeout=tlim+15)
        n,k,R=parse(f'pkg/cases/{cid}.in')
        out=[tuple(map(int,l.split())) for l in r.stdout.decode().split('\n') if l.strip()]
        if len(out)!=k: return (cid,-1,'')
        return (cid, score(R,out), r.stdout.decode())
    except Exception:
        return (cid,-1,'')
def best_score(cid):
    n,k,R=parse(f'pkg/cases/{cid}.in')
    o=[tuple(map(int,l.split())) for l in open(f'pkg/best/{cid}.out').read().split('\n') if l.strip()]
    return score(R,o)
if __name__=='__main__':
    tlim=float(sys.argv[1]) if len(sys.argv)>1 else 12
    seeds=[int(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else list(range(1,9))
    cids=range(1,61)
    cur={cid:best_score(cid) for cid in cids}
    jobs=[(cid,s,tlim) for cid in cids for s in seeds]
    workers=max(1,(os.cpu_count() or 4))
    improved=0; gain=0.0
    with ProcessPoolExecutor(max_workers=workers) as ex:
        for cid,sc,txt in ex.map(job,jobs):
            if sc>cur[cid]+1e-12:
                gain+=sc-cur[cid]; cur[cid]=sc; improved+=1
                open(f'pkg/best/{cid}.out','w').write('\n'.join(l for l in txt.split('\n') if l.strip())+'\n')
    print(f'round done: improved {improved} updates, gain +{gain:.4f}, TOTAL={sum(cur.values()):.4f}')
