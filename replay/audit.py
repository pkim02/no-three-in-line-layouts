"""Independent replay of integer cover hints. No optimizers or matrix code from the search.
Coordinate widths, endpoints and divisibility are recomputed from scratch."""
from math import isqrt,gcd,prod
from itertools import product
from functools import cache,lru_cache
import sys, subprocess, time
import numpy as np
from pathlib import Path
if not __debug__:
    raise SystemExit("Run with assertions enabled")
DEN=12000
F=Path(__file__).parent
def menus(t0=74):
    primes=(2,3,5,7)
    opts=[]
    for p in primes:
        r=1
        while 4*t0*isqrt(2*p**r)>=(t0-1)*p**r:r+=1
        menu=[]
        for w in range(2*r-1):
            for j in range(w+1):
                if all(2*t0*(isqrt(2*p**min(j,k))*p**(w-k)+isqrt(2*p**min(w-j,w+1-k))*p**(k-1)) >= (t0-1)*p**w for k in range(1,w+1)):
                    menu.append((w,j))
        opts.append(menu)
    for z in product(*opts):
        if prod(1+w for w,j in z)*4<t0+3:continue
        H=prod(p**w for p,(w,j)in zip(primes,z))
        s=prod(p**j for p,(w,j)in zip(primes,z))
        if s*s>H:continue
        D=sorted(prod(p**i for p,i in zip(primes,k)) for k in product(*(range(w+1)for w,j in z)))
        yield H,s,np.array(D,dtype=np.int64)
def ledger(fn):
    m={}
    with open(fn)as f:
        while (row:=f.readline()):
            H,s,n=map(int,row.split())
            if (H,s) in m:raise ValueError
            a=[]
            for _ in range(n):
                t=list(map(int,next(f).split()))
                assert len(t)%2==0
                a.append(list(zip(t[::2],t[1::2])))
            m[H,s]=a
    return m
@cache
def norm(q):
    if q>100:return isqrt(2*q)
    # Direct enumeration of all vectors in each integral Hermite class.
    r=isqrt(2*q);m=0
    for c in range(1,q+1):
        if q%c:continue
        a=q//c
        for b in range(a):
            length=min(x+abs(y) for x in range(r+1)for y in range(-r,r+1)
                       if (x or y)and y%c==0 and (x-y//c*b)%a==0)
            m=max(m,length)
    assert 0<m<=r
    return m
def budgets(d,s,T):
    q=np.gcd(s,d);k=d//q;h=T[:,None]//k
    ms=np.array(list(map(norm,q.tolist())))
    return np.where(h==0,1,np.where(h*h<q,2,2+2*((h*ms)//q)))
@cache
def allangles(tmax):
    return np.array([(a,b)for a in range(1,tmax+1)for b in range(a+1)if gcd(a,b)==1],dtype=np.int64).T
LIMIT=160
@cache
def lengths(q):
    x,y=allangles(LIMIT)
    s=np.full(len(x),999,dtype=np.int32)
    loss=np.zeros_like(s)
    radius=np.zeros_like(s)
    for r in range(1,isqrt(2*q)+1):
        active=np.flatnonzero(s>r)
        if not len(active):break
        for i in range(0,r+1):
            j=r-i
            a,b=x[active],y[active]
            hit=active[((a*i+b*j)%q==0)|((a*i-b*j)%q==0)]
            hit=hit[loss[hit]<=i*j]
            s[hit]=r;loss[hit]=i*j;radius[hit]=max(i,j)
    assert s.max()<=isqrt(2*q)
    return s,loss,radius
@lru_cache(2000)
def angular(q,h):
    if not h:return 1
    if h*h<q:return 2
    L,f,u=lengths(q)
    W=L*h
    # Either interval starts at a lattice line, so it suffices to
    # evaluate the two phases in which its left end is occupied.
    best=np.zeros_like(W)
    for z in [np.zeros_like(f),f]:
        N=(W-z)//q+z//q+1
        M=(W-f-z)//q+(z-f)//q+1
        best=np.maximum(best,N+np.where(h>=u,np.maximum(0,M),0))
    return best.astype(np.int16)
def arms(t,d,s):
    allx,ally=allangles(LIMIT)
    m=np.searchsorted(allx,t,side='right')
    x,y=allx[:m,None],ally[:m,None]
    q=np.gcd(d,s);k=d//q
    W=t*(x+y)
    first=W>d
    repeat=k*x<=t
    counts=first.astype(np.int16)
    counts+=first&(repeat|(W>=2*d))
    counts+=repeat&(W-2*d>=k*x*y)
    counts+=repeat&(W-2*d>=2*k*x*y)
    mask=counts.sum(axis=1)>=t+3
    vals=np.empty((int(mask.sum()),len(d)),dtype=np.int16)
    for i,(r,h) in enumerate(zip(q.tolist(),(t//k).tolist())):
        val=angular(r,h)
        vals[:,i]=val if isinstance(val,int)else val[:m][mask]
    return np.column_stack((x[mask],y[mask])),np.stack((counts[mask],vals),axis=1)
@cache
def literal(t,H,s,ax,bx):
    args=[F/'literal',t,H,s,ax,bx]
    out=subprocess.check_output(list(map(str,args)),text=True)
    return np.array(list(map(int,out.split()[1:])),dtype=np.int64).reshape(2,-1)
class Frame:
    def __init__(self,H,s,d,hints):
        self.H=H;self.s=s;self.d=d
        n=len(d)
        x=d[None,:]%d[:,None]==0
        cover=np.zeros((len(hints),2*n),dtype=np.int64)
        for i,row in enumerate(hints):
            for j,w in row:
                assert 0<=j<2*n and 0<=w<=DEN
                cover[i,j]=w
        uses=cover@np.vstack((x,x.T))
        miss=np.maximum(0,DEN-uses)
        self.bank=np.ascontiguousarray(np.hstack((miss,cover)))
        self.people=np.flatnonzero((self.bank>0).any(axis=0))
        self.small=self.bank[:,self.people]
    def clear(self,R,t):
        # Each witness row is an integer weighted cover of every magnitude.
        # Return a mask indicating unresolved rows.
        n=len(self.d)
        if len(R)==0:return np.zeros(0,dtype=bool)
        goal=(np.asarray(t,dtype=np.int64)+3)*DEN
        return (R[:,self.people]@self.small.T).min(axis=1)>=goal
    def check_base(self,t0,high):
        stop=min(high,len(self.d)*4-3)
        times=np.arange(t0,stop+1,dtype=np.int64)
        if not len(times):return times
        L=budgets(self.d,self.s,times)
        R=budgets(self.H//self.d,self.H//self.s,times)
        U=np.minimum(L,R)
        test=self.clear(np.hstack((np.minimum(U,4),L,R)),times)
        if not test.any():return times[test]
        bad=self.clear(np.hstack((np.minimum(U,2),L,R))[test],times[test])
        assert self.H%2==0 and not bad.any(),(self.H,self.s,times[test][bad])
        return times[test]
    def rows(self,X,Y,t):
        # One side may be broadcast.
        r=np.minimum(X[...,0,:],Y[...,0,:])
        x,y=np.broadcast_arrays(X[...,1,:],Y[...,1,:])
        cost=np.concatenate([np.minimum(np.minimum(r,x),y),x,y],axis=-1)
        return self.clear(cost.reshape(-1,3*len(self.d)),t).reshape(r.shape[:-1])
    def check_angle(self,t):
        H=self.H;s=self.s
        assert t<=LIMIT
        xv,X=arms(t,self.d,s)
        yv,Y=arms(t,H//self.d,H//s)
        if not len(X)or not len(Y):return
        if not self.rows(X.max(axis=0),Y.max(axis=0),t):return
        while len(X) and len(Y):
            k=len(X)+len(Y)
            good=self.rows(X,Y.max(axis=0),t)
            xv,X=xv[good],X[good]
            if not len(X):return
            good=self.rows(X.max(axis=0),Y,t)
            yv,Y=yv[good],Y[good]
            if k==len(X)+len(Y):break
        if not len(X)or not len(Y):return
        for lo in range(0,len(X),max(1,20000//len(Y))):
            seg=X[lo:lo+max(1,20000//len(Y))]
            idx=self.rows(seg[:,None,:,:],Y[None,:,:,:],t)
            for i,j in zip(*np.nonzero(idx)):
                u=tuple(map(int,xv[i+lo]));v=tuple(map(int,yv[j]))
                xx=np.minimum(seg[i],literal(t,H,s,*u))
                if not self.rows(xx,Y[j],t):continue
                yy=np.minimum(Y[j],literal(t,H,H//s,*v)[:,::-1])
                assert not self.rows(xx,yy,t),(t,H,s,u,v)
def run(t0=74,high=9999):
    t1=time.monotonic()
    weights=ledger(Path(sys.argv[1]) if len(sys.argv)>1 else F/'weights.txt')
    print('hints',len(weights),sum(map(len,weights.values())),flush=True)
    total=0;hit=0;largest=0;cases=[]
    for H,s,D in menus(t0):
        p=Frame(H,s,D,weights[H,s])
        times=p.check_base(t0,high)
        total+=1;hit+=len(times);largest=max(largest,len(D)*4-3)
        if len(times):cases.append((H,s,D,times))
    print('base',total,hit,largest,len(cases),time.monotonic()-t1,flush=True)
    assert total == 1518 and largest == 957
    global LIMIT
    LIMIT=max(max(v[3])for v in cases)
    n=0
    for H,s,D,times in cases:
        p=Frame(H,s,D,weights[H,s])
        for t in times:
            p.check_angle(int(t));n+=1
            if n%100==0:print('angles',n,hit,'s',round(time.monotonic()-t1,3),'support',literal.cache_info(),flush=True)
    print('VERIFIED',total,hit,n,largest,time.monotonic()-t1,literal.cache_info(),flush=True)
if __name__=='__main__':run()

