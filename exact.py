# 정확한 수(수체) 좌표로 확인: 대칭마다 내적이 정확히 같은지, '한 평면'이라고 본 꼭짓점이 정확히 한 평면인지, 아니라고 본 것은 뚜렷이 떨어져 있는지
import itertools,sys
from fractions import Fraction as Fr
import numpy as np
import quo
class N:
    M=None;X=0.
    def __init__(s,c):
        c=[Fr(x) for x in c];d=len(N.M)-1;c+= [Fr(0)]*(d-len(c))
        while len(c)>d:
            t=c.pop()
            if t:
                for i in range(d):c[len(c)-d+i]-=t*N.M[i]
        s.c=tuple(c)
    def __add__(s,o):return N([a+b for a,b in zip(s.c,w(o).c)])
    __radd__=__add__
    def __neg__(s):return N([-a for a in s.c])
    def __sub__(s,o):return s+(-w(o))
    def __rsub__(s,o):return w(o)-s
    def __mul__(s,o):
        o=w(o);r=[Fr(0)]*(2*len(s.c)-1)
        for i,a in enumerate(s.c):
            if a:
                for j,b in enumerate(o.c):r[i+j]+=a*b
        return N(r)
    __rmul__=__mul__
    def f(s):return float(sum(float(a)*N.X**i for i,a in enumerate(s.c)))
    def zero(s):return not any(s.c)
w=lambda x:x if isinstance(x,N) else N([x])
def field(m,x):N.M=[Fr(a) for a in m];N.X=x
def gen(ts,kind='even'):
    o={}
    for t in ts:
        t=tuple(map(w,t))
        for q in(set(itertools.permutations(range(3))) if kind=='all' else((0,1,2),(1,2,0),(2,0,1))):
            for s in itertools.product((1,-1),repeat=3):
                p=tuple(a*t[i] for a,i in zip(s,q));o[tuple(x.c for x in p)]=p
    return list(o.values())
def solid(n):
    if n in('trcube','rhcubo','trcubo'):
        field([-2,0,1],2**.5);r=N([0,1])
        return gen({'trcube':[(r-1,1,1)],'rhcubo':[(1,1,1+r)],'trcubo':[(1,1+r,1+2*r)]}[n],'all')
    if n in('trtet','cubo','troct','tetra','cube','octa'):
        field([-2,0,1],2**.5)
        if n=='trtet':return[p for p in gen([(1,1,3)],'all') if p[0].f()*p[1].f()*p[2].f()>0]
        return gen({'cubo':[(1,1,0)],'troct':[(0,1,2)],'cube':[(1,1,1)],'octa':[(1,0,0)]}[n],'all')
    if n=='snubcube':
        field([-1,-1,-1,1],1.8392867552141612);t=N([0,1]);u=t*t-t-1;o=[] # 1/t = t²-t-1
        for q,par in[((0,1,2),0),((1,2,0),0),((2,0,1),0),((0,2,1),1),((2,1,0),1),((1,0,2),1)]:
            b=(w(1),u,t)
            for s in itertools.product((1,-1),repeat=3):
                if sum(x<0 for x in s)%2==par:o.append(tuple(a*b[i] for a,i in zip(s,q)))
        return o
    if n=='snubdod':
        # xi^3+2xi^2=phi^2, (phi^2)^2-3phi^2+1=0
        field([1,0,-6,-3,4,4,1],0.9431512592438817);x=N([0,1]);y=x*x*x+2*x*x;p=y-1;assert(p*p-p-1).zero()
        h=Fr(1,2);ip=p-1
        M1=[[h*ip,-h*p,w(h)],[h*p,w(h),-h*ip],[w(-h),h*ip,h*p]] # 아래에서 회전인지 확인
        M1=[[N([h])*a for a in r] for r in[[ip,-p,w(1)],[p,w(1),-ip],[w(-1)*ip*0+ -1,ip*1,p]]]
        M2=[[w(0),w(0),w(1)],[w(1),w(0),w(0)],[w(0),w(1),w(0)]]
        mul=lambda A,v:tuple(A[i][0]*v[0]+A[i][1]*v[1]+A[i][2]*v[2] for i in range(3))
        best=None
        for sg in itertools.product((1,-1),repeat=4):
            A=[[h*ip,h*sg[0]*p,w(h*sg[1])],[h*p,w(h*1),h*sg[2]*ip],[w(h*sg[3]),h*ip,h*p]]
            T=lambda i,j:sum((A[k][i]*A[k][j] for k in range(3)),w(0))-(1 if i==j else 0)
            if all(T(i,j).zero() for i in range(3) for j in range(3)):
                e=mul(A,(w(0),w(1),p))
                if (e[0]).zero() and (e[1]-1).zero():best=A;break
        assert best
        s=(p*p-p*p*x,-(p*p*p)+p*x+2*p*x*x,x);o={};st=[s]
        while st:
            v=st.pop();k=tuple(a.c for a in v)
            if k in o:continue
            o[k]=v;st+=[mul(best,v),mul(M2,v)]
            assert len(o)<=60
        return list(o.values())
    field([-1,-1,1],quo.ph);p=N([0,1]);i=p-1;h=Fr(1,2)
    g={'dodeca':[(1,1,1),(0,i,p)],'icosa':[(0,1,p)],'icosidod':[(0,0,p),(h,h*p,h*p*p)],'trdod':[(0,i,2+p),(i,p,2*p),(p,2,p+1)],'trico':[(0,1,3*p),(1,2+p,2*p),(p,2,p*p*p)],
    'rhicosidod':[(1,1,p*p*p),(p*p,p,2*p),(2+p,0,p*p)],'tricosidod':[(i,i,3+p),(2*i,p,1+2*p),(i,p*p,3*p-1),(2*p-1,2,2+p),(p,3,2*p)]}
    return gen(g[n])
def det3(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
def run(n):
    X=solid(n);V=np.array([[x.f() for x in p] for p in X]);quo.A[n]=lambda:V;_,E,F,G=quo.load(n);n0=len(X)
    ids={};T=np.array([[ids.setdefault((a[0]*b[0]+a[1]*b[1]+a[2]*b[2]).c,len(ids)) for b in X] for a in X])
    sym=all((T[np.ix_(g,g)]==T).all() for g,_ in G)
    vals=sorted(float(sum(float(a)*N.X**i for i,a in enumerate(k))) for k in ids);gap=min(b-a for a,b in zip(vals,vals[1:]))
    def planes(E,N0):
        inc=[[] for _ in range(N0)]
        for a,b in E:inc[a].append(b);inc[b].append(a)
        return{(v,a,b) for v in range(N0) for a,b in itertools.combinations(inc[v],2)}
    res=[]
    # 본래 입체
    seen={};mn=9;L=np.abs(V).max()
    for v,a,b in planes(E,n0):
        m=np.cross(V[a]-V[v],V[b]-V[v]);m/=np.linalg.norm(m);d=abs((V-V[v])@m)/L;on=frozenset(np.nonzero(d<1e-6)[0].tolist())
        if on in seen:continue
        seen[on]=1;mn=min(mn,min([x for x in d if x>=1e-6] or [9]))
        q=sub(X[a],X[v]),sub(X[b],X[v]);assert all(det3(q[0],q[1],sub(X[t],X[v])).zero() for t in on)
    faces_ok=all(f in seen for f in F);res.append((len(seen),mn))
    # 쌍대: 면의 평면식 (n,d)를 동차좌표로
    H=[]
    for f in F:
        a,b,c=sorted(f)[:3];u=sub(X[b],X[a]);z=sub(X[c],X[a]);m=(u[1]*z[2]-u[2]*z[1],u[2]*z[0]-u[0]*z[2],u[0]*z[1]-u[1]*z[0]);H.append((*m,m[0]*X[a][0]+m[1]*X[a][1]+m[2]*X[a][2]))
    D=np.array([[x.f()/h[3].f() for x in h[:3]] for h in H]);fe=[(i,j) for i,j in itertools.combinations(range(len(F)),2) if len(F[i]&F[j])==2];assert len(fe)==len(E)
    seen={};mn=9;L=np.abs(D).max()
    def det4(r):return sum(((-1)**j*r[0][j]*det3(*[[x for k,x in enumerate(q) if k!=j] for q in r[1:]]) for j in range(4)),w(0))
    for v,a,b in planes(fe,len(F)):
        m=np.cross(D[a]-D[v],D[b]-D[v]);m/=np.linalg.norm(m);d=abs((D-D[v])@m)/L;on=frozenset(np.nonzero(d<1e-6)[0].tolist())
        if on in seen:continue
        seen[on]=1;mn=min(mn,min([x for x in d if x>=1e-6] or [9]))
        assert all(det4((H[t],H[v],H[a],H[b])).zero() for t in on if t not in(v,a,b))
    res.append((len(seen),mn))
    print(n,'꼭짓점',n0,'대칭',len(G),'정확히 대칭',sym,'내적 간격 %.3g'%gap,'면 포함',faces_ok,'| 평면 %d 최소거리 %.3g | 쌍대 평면 %d 최소거리 %.3g'%(*res[0],*res[1]),flush=True)
for n in sys.argv[1:]:run(n)
