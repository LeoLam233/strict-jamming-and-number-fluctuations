#!/usr/bin/env python3
"""Direct exact checks of the two stress certificates.

No optimization, rank computation, interval inverse or third-party packages.
The two real algebraic fields use ascending powers of sqrt(10) and lambda,
where 2*lambda**4+2*lambda**2-1=0, lambda>0.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
import json
HERE=Path(__file__).resolve().parent

class Field:
    def __init__(self, relation, lo, hi):
        self.relation=tuple(map(F,relation)) # x^d = sum relation[i]*x^i
        self.d=len(relation);self.lo=lo;self.hi=hi
        self.zero=self.constant(0)
    def constant(self,x):return (F(x),)+(F(0),)*(self.d-1)
    def add(self,a,b):return tuple(x+y for x,y in zip(a,b))
    def neg(self,a):return tuple(-x for x in a)
    def mul(self,a,b):
        c=[F(0)]*(2*self.d-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                if x and y:c[i+j]+=x*y
        for j in range(len(c)-1,self.d-1,-1):
            for i,t in enumerate(self.relation):
                if t:c[j-self.d+i]+=c[j]*t
        return tuple(c[:self.d])
    def lower(self,a):return sum(x*(self.lo if x>=0 else self.hi)**i for i,x in enumerate(a))
    def read(self,data):
        den=data['denominator'];assert isinstance(den,int) and den>0
        out=[tuple(F(x,den) for x in row) for row in data['numerators']]
        assert all(len(row)==self.d for row in out)
        return out

Q=10**30
s=isqrt(10*Q*Q);assert s*s<10*Q*Q<(s+1)**2
N=Field([10,0],F(s,Q),F(s+1,Q))
def lambda_floor(Q):
    lo,hi=0,Q
    def below(n):return (2*n*n+Q*Q)**2<3*Q**4
    assert below(lo) and not below(hi)
    while hi-lo>1:
        m=(lo+hi)//2
        if below(m):lo=m
        else:hi=m
    return lo
s=lambda_floor(Q);M=Field([F(1,2),0,-1,0],F(s,Q),F(s+1,Q))
MOM=((0,0),(1,1),(2,2),(0,1),(0,2),(1,2))

def sums(K,ns,edges,weights,target):
    """edges: (source,target,scaled_contact_vector); check every equation."""
    assert len(edges)==len(weights)
    forces=[[K.zero]*3 for _ in range(ns)];moment=[K.zero]*6
    for (i,j,r),w in zip(edges,weights):
        for k,v in enumerate(r):
            a=K.mul(w,v);forces[i][k]=K.add(forces[i][k],a);forces[j][k]=K.add(forces[j][k],K.neg(a))
        for k,(a,b) in enumerate(MOM):
            moment[k]=K.add(moment[k],K.mul(w,K.mul(r[a],r[b])))
    assert all(v==K.zero for row in forces for v in row)
    assert moment==target,(moment,target)
    lower=min(K.lower(w) for w in weights);assert lower>0
    return lower

def verify_native():
    raw=[(i,x,z,t) for i,x,z,t in product(range(7),range(2),range(2),range(2)) if (i,x,z,t)!=(6,0,0,0)]
    ix={x:i for i,x in enumerate(raw)};edges=[]
    def edge(i,j,x,y,z,wide=False):
        def norm(v):return (v[0]%7,v[1]%2,v[2]%2,v[3])
        i,j=norm(i),norm(j)
        if i not in ix or j not in ix:return
        x,y,z=F(x),F(y),F(z)
        assert 3*x*x+(F(5,8) if wide else y*y)+F(2,3)*z*z==1
        r=(N.constant(x),(F(0),F(1,4)) if wide else N.constant(y),N.constant(z))
        edges.append((ix[i],ix[j],r))
    for i,x,z in product(range(7),range(2),range(2)):
        for dz in (0,-1):edge((i,x,z,0),(i,x,z+dz,1),F(1,3),0,1+2*dz)
        if i<6:
            for t in (0,1):
                for dx in (0,-1):edge((i,x,z,t),(i+1,x+dx,z,t),F(1,2)+dx,F(1,2),0)
            for dz in (0,-1):edge((i,x,z,0),(i+1,x-1,z+dz,1),F(-1,6),F(1,2),1+2*dz)
            for dz in (0,1):edge((i,x,z,1),(i+1,x,z+dz,0),F(1,6),F(1,2),-1+2*dz)
        else:
            for t in (0,1):edge((i,x,z,t),(i+1,x,z,t),0,0,F(3,4),True)
            edge((i,x,z,0),(i+1,x,z-1,1),F(1,3),0,F(-1,4),True)
            edge((i,x,z,1),(i+1,x,z,0),F(-1,3),0,F(-1,4),True)
        if i<5:
            for t in (0,1):edge((i,x,z,t),(i+2,x-1,z,t),0,1,0)
    weights=N.read(json.loads((HERE/'native_stress_exact.json').read_text()))
    assert len(raw)==55 and len(edges)==295
    lower=sums(N,len(raw),edges,weights,[N.constant(x) for x in (F(1,3),1,F(3,2),0,0,0)])
    assert lower>F(47,10000)
    print('PASS native: 55 sites, 295 weights, all force and moment equations exact; min w > 0.0047')

# The mixed crystal uses integer coordinates (x0,x3,y0,y3,z0,zlambda)/4
# with scaled height z'=z/sqrt(2); lambda^2=(sqrt(3)-1)/2.
def mixed_geometry_exhaustive(m):
    base=[(4*i,0,-4*j,0) for i,j in product(range(3),repeat=2)]
    apex=[(4*i+2,0,-4*j-2,0) for i,j in product(range(2),repeat=2)]+[(9,1,-7,-1)]
    P=[];names=[]
    for k in range(m+1):
        for j,p in enumerate(base):P.append((*p,4*k,0));names.append((k,j,'V'))
        if k<m:
            for j,p in enumerate(apex):P.append((*p,4*k+2,0));names.append((k,j,'A'))
    L=[(8,2,2,0,0,0),(2,0,-8,-2,0,0),(2,0,4,-2,4*m,4)]
    D=2**30;r3=isqrt(3*D*D);rl=lambda_floor(D)
    edges=[];tests=0
    # Each undirected edge is visited once; self-images of index zero are skipped.
    for i,p in enumerate(P):
        for j in range(i,len(P)):
            q=P[j]
            for shift in product(range(-1,2),repeat=3):
                if i==j and shift<=(0,0,0):continue
                tests+=1
                x,b,y,d,z,f=(q[k]-p[k]+sum(shift[l]*L[l][k] for l in range(3)) for k in range(6))
                A=x*x+3*b*b+y*y+3*d*d+2*z*z-f*f-16;B=2*(x*b+y*d)+f*f;C=4*z*f
                if A or B or C:
                    # lower bound for a strictly positive squared-distance excess
                    assert A*D+B*r3+C*rl>abs(B)+abs(C),(m,i,j,shift,A,B,C)
                    continue
                # Convert from sqrt(3),lambda to powers of lambda using sqrt(3)=1+2lambda^2.
                r=((F(x+b,4),F(0),F(b,2),F(0)),(F(y+d,4),F(0),F(d,2),F(0)),(F(z,4),F(f,4),F(0),F(0)))
                edges.append((i,j,shift,r))
    assert [(i,j,*s) for i,j,s,r in edges]==sorted((i,j,*s) for i,j,s,r in edges)
    return P,names,edges,tests

def mixed_geometry(m):
    """Generate exactly the contacts proved by the planar tiling and thin-gap lemma."""
    base=[(4*i,0,-4*j,0) for i,j in product(range(3),repeat=2)]
    square_cells=[(i,j) for i,j in product(range(2),repeat=2)]+[(2,2)]
    apex=[(4*i+2,0,-4*j-2,0) for i,j in square_cells[:-1]]+[(9,1,-7,-1)]
    P=[];names=[];vid={};qid={}
    for k in range(m+1):
        for i,j in product(range(3),repeat=2):
            vid[k,i,j]=len(P);P.append((*base[3*i+j],4*k,0));names.append((k,3*i+j,'V'))
        if k<m:
            for u,(i,j) in enumerate(square_cells):
                qid[k,i,j]=len(P);P.append((*apex[u],4*k+2,0));names.append((k,u,'A'))
    periods=[(8,2,2,0,0,0),(2,0,-8,-2,0,0),(2,0,4,-2,4*m,4)]
    def site(table,k,i,j,normal=0):
        x,i0=divmod(i,3);y,j0=divmod(j,3)
        return table[k,i0,j0],(x,y,normal)
    def V(k,i,j,normal=0):return site(vid,k,i,j,normal)
    def A(k,i,j):return site(qid,k,i,j)
    keys=set()
    def edge(a,b):
        i,u=a;j,v=b;s=tuple(y-x for x,y in zip(u,v))
        if i>j or (i==j and s<(0,0,0)):i,j,s=j,i,tuple(-x for x in s)
        assert i!=j or s!=(0,0,0)
        key=(i,j,s);assert key not in keys;keys.add(key)
    for k in range(m+1):
        for i,j in product(range(3),repeat=2):
            edge(V(k,i,j),V(k,i+1,j))
            edge(V(k,i,j),V(k,i,j+1))
            # E,W rhombus: short difference diagonal; U,-F: short sum diagonal.
            if i!=2 and j==2:edge(V(k,i+1,j),V(k,i,j+1))
            if i==2 and j!=2:edge(V(k,i,j),V(k,i+1,j+1))
    for k in range(m):
        for i,j in square_cells:
            for h in (k,k+1):
                for a,b in product(range(2),repeat=2):edge(A(k,i,j),V(h,i+a,j+b))
            if (i+1,j) in square_cells:edge(A(k,i,j),A(k,i+1,j))
            if (i,j+1) in square_cells:edge(A(k,i,j),A(k,i,j+1))
    for i,j in product(range(3),repeat=2):
        edge(V(m,i,j),V(0,i,j,1));edge(V(m,i,j),V(0,i-1,j,1))
    edges=[]
    for i,j,s in sorted(keys):
        x,b,y,d,z,f=(P[j][k]-P[i][k]+sum(s[l]*periods[l][k] for l in range(3)) for k in range(6))
        # An independent exact unit-length check for every generated edge.
        assert x*x+3*b*b+y*y+3*d*d+2*z*z-f*f==16 and 2*(x*b+y*d)+f*f==0 and 4*z*f==0
        r=((F(x+b,4),F(0),F(b,2),F(0)),(F(y+d,4),F(0),F(d,2),F(0)),(F(z,4),F(f,4),F(0),F(0)))
        edges.append((i,j,s,r))
    return P,names,edges,len(edges)

def verify_mixed():
    data=json.loads((HERE/'mixed_stress_exact.json').read_text());crosses=[]
    for m,ns,ne in [(3,51,238),(4,65,304)]:
        P,names,edges,tests=mixed_geometry(m)
        if '--exhaustive' in __import__('sys').argv:
            PP,nn,ee,nt=mixed_geometry_exhaustive(m)
            assert (P,names,edges)==(PP,nn,ee)
            print('PASS analytic contact list matches all %d exhaustive distance tests for m=%d'%(nt,m))
        weights=M.read(data[str(m)]);assert len(P)==ns and len(edges)==ne
        # a=5+2sqrt(3)=7+4lambda^2; a(m+lambda)=7m+7lambda+4m lambda^2+4lambda^3.
        v=tuple(map(F,(7*m,7,4*m,4)));target=[v,v,tuple(x/2 for x in v),M.zero,M.zero,M.zero]
        lower=sums(M,ns,[(i,j,r) for i,j,s,r in edges],weights,target)
        assert lower>F(248,1000)
        cross={}
        for (i,j,s,r),w in zip(edges,weights):
            if s[2]==0:continue
            if s[2]<0:i,j=j,i;s=tuple(-x for x in s)
            assert s[2]==1 and names[i][0]==m and names[j][0]==0 and names[i][2]==names[j][2]=='V'
            key=(names[i][1],names[j][1],s[0],s[1]);assert key not in cross;cross[key]=w
        assert len(cross)==18;crosses.append(cross)
        print('PASS mixed m=%d: %d sites, %d weights, %d unit-length checks, exact force and moment; min y > 0.248'%(m,ns,ne,tests))
    assert crosses[0]==crosses[1]
    print('PASS equality of all 18 corresponding thin-interface weights')

if __name__=='__main__':
    verify_native();verify_mixed();print('All direct stress certificates verified.')
