# 아무 볼록 입체 -> 대칭 종류마다 몫 그래프(모서리에 돌림값)를 만들어 파일로. 평면에 놓이는 이어진 묶음도 따로 셈
import itertools,sys,random
import numpy as np
from math import gcd
from scipy.spatial import ConvexHull
ph=(1+5**.5)/2;T=1e-7
def perms(t,kind):
    return set(itertools.permutations(t)) if kind=='all' else {(t[0],t[1],t[2]),(t[1],t[2],t[0]),(t[2],t[0],t[1])}
def gen(ts,kind='even'):
    out=[]
    for t in ts:
        for q in perms(t,kind):
            for s in itertools.product((1,-1),repeat=3):
                p=tuple(a*b+0.0 for a,b in zip(q,s))
                if not any(max(abs(a-b) for a,b in zip(p,r))<T for r in out):out.append(p)
    return np.array(out)
def snubcube():
    t=1.8392867552141612;o=[]
    for q,par in[((0,1,2),0),((1,2,0),0),((2,0,1),0),((0,2,1),1),((2,1,0),1),((1,0,2),1)]:
        b=(1,1/t,t);p=[b[i] for i in q]
        for s in itertools.product((1,-1),repeat=3):
            if (sum(x<0 for x in s)%2)==par:o.append([a*c for a,c in zip(p,s)])
    return np.array(o)
def ico_rot():
    V=gen([(0,1,ph)]);G=[];R=[]
    B=V[[0]+[next(i for i in range(12) if abs(V[i]@V[0]-ph)<T)]];B=np.vstack([B,np.cross(B[0],B[1])])
    for i in range(12):
        for j in range(12):
            if abs(V[i]@V[j]-ph)<T:
                C=np.vstack([V[i],V[j],np.cross(V[i],V[j])]);R.append(np.linalg.solve(B,C))
    return R
def snubdod():
    R=ico_rot();assert len(R)==60
    # 씨앗점: 가까운 이웃 5개 거리가 같아지는 점을 찾음
    from scipy.optimize import fsolve
    ax5=np.array([0,1,ph])/np.hypot(1,ph);M=np.array(R)
    five=[r for r in R if abs(np.trace(r)-(1+2*np.cos(2*np.pi/5)))<T and np.allclose(r@ax5,ax5)]
    three=[r for r in R if abs(np.trace(r))<T];two=[r for r in R if abs(np.trace(r)+1)<T]
    best=None;rnd=np.random.default_rng(1)
    for _ in range(4000):
        x=rnd.normal(size=3);x/=np.linalg.norm(x)
        if x@ax5<0.9:continue
        d5=np.linalg.norm(x-five[0]@x)
        t3=min(three,key=lambda r:np.linalg.norm(x-r@x));t2=min(two,key=lambda r:np.linalg.norm(x-r@x))
        f=lambda y:[np.linalg.norm(y-five[0]@y)-np.linalg.norm(y-t3@y),np.linalg.norm(y-five[0]@y)-np.linalg.norm(y-t2@y),y@y-1]
        y,_,ok,_=fsolve(f,x,full_output=True,xtol=1e-14)
        if ok!=1:continue
        P=M@y;d=np.sort(np.linalg.norm(P-y,axis=1))
        if d[1]>.1 and d[5]-d[1]<1e-9 and d[6]-d[5]>.01:return P
    raise SystemExit('snubdod')
r2=2**.5
A={'tetra':lambda:np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)],float),'cube':lambda:gen([(1,1,1)]),'octa':lambda:gen([(1,0,0)]),
'dodeca':lambda:gen([(1,1,1),(0,1/ph,ph)]),'icosa':lambda:gen([(0,1,ph)]),
'trtet':lambda:np.array([p for p in gen([(1,1,3)],'all') if p[0]*p[1]*p[2]>0]),
'cubo':lambda:gen([(1,1,0)],'all'),'trcube':lambda:gen([(r2-1,1,1)],'all'),'troct':lambda:gen([(0,1,2)],'all'),
'rhcubo':lambda:gen([(1,1,1+r2)],'all'),'trcubo':lambda:gen([(1,1+r2,1+2*r2)],'all'),'snubcube':snubcube,
'icosidod':lambda:gen([(0,0,ph),(.5,ph/2,ph*ph/2)]),'trdod':lambda:gen([(0,1/ph,2+ph),(1/ph,ph,2*ph),(ph,2,ph+1)]),
'trico':lambda:gen([(0,1,3*ph),(1,2+ph,2*ph),(ph,2,ph**3)]),'rhicosidod':lambda:gen([(1,1,ph**3),(ph*ph,ph,2*ph),(2+ph,0,ph*ph)]),
'tricosidod':lambda:gen([(1/ph,1/ph,3+ph),(2/ph,ph,1+2*ph),(1/ph,ph*ph,3*ph-1),(2*ph-1,2,2+ph),(ph,3,2*ph)]),'snubdod':snubdod}
def prism(n):
    k=int(n[1:]);r=lambda a,z:(np.cos(a),np.sin(a),z)
    if n[0]=='P':h=np.sin(np.pi/k);h*=1 if k!=4 else 1.3;return np.array([r(2*np.pi*i/k,z) for z in(h,-h) for i in range(k)])
    h=((2*np.sin(np.pi/k))**2-(2*np.sin(np.pi/2/k))**2)**.5/2*(1 if k>3 else 1.3)
    return np.array([r(2*np.pi*i/k,h) for i in range(k)]+[r(2*np.pi*i/k+np.pi/k,-h) for i in range(k)])
def faces_of(V):
    H=ConvexHull(V);g={}
    for s,e in zip(H.simplices,H.equations):g.setdefault(tuple(np.round(e,5)+0.0),set()).update(s)
    return [frozenset(f) for f in{frozenset(i for i in range(len(V)) if abs(V[i]@np.array(k[:3])+k[3])<1e-4) for k in g}]
def dual(V,F):
    o=[]
    for f in F:
        f=list(f);n=next(np.cross(V[b]-V[a],V[c]-V[a]) for a,b,c in itertools.combinations(f,3));o.append(n/(n@V[f[0]]))
    return np.array(o)
def load(n):
    d=n.startswith('d_');m=n[2:] if d else n
    V=A[m]() if m in A else prism(m);V=V-V.mean(0);F=faces_of(V)
    if d:V=dual(V,F);F=faces_of(V)
    N=len(V);cnt={}
    for f in F:
        for p in itertools.combinations(sorted(f),2):cnt[p]=cnt.get(p,0)+1
    E=sorted(p for p,c in cnt.items() if c==2);assert N-len(E)+len(F)==2,(n,N,len(E),len(F))
    # 대칭 행렬: 안 놓인 꼭짓점 셋의 상으로 정함
    O=V@V.T;b=next(c for c in itertools.combinations(range(N),3) if abs(np.linalg.det(V[list(c)]))>1e-3*np.abs(V).max()**3)
    B=V[list(b)];Bi=np.linalg.inv(B);G=[]
    c0=[i for i in range(N) if abs(O[i,i]-O[b[0],b[0]])<1e-6]
    for i in c0:
        for j in np.nonzero(abs(O[i]-O[b[0],b[1]])<1e-6)[0]:
            if abs(O[j,j]-O[b[1],b[1]])>1e-6:continue
            for k in np.nonzero((abs(O[i]-O[b[0],b[2]])<1e-6)&(abs(O[j]-O[b[1],b[2]])<1e-6))[0]:
                if abs(O[k,k]-O[b[2],b[2]])>1e-6:continue
                M=Bi@V[[i,j,k]];W=V@M;D=((W[:,None]-V[None])**2).sum(2);p=D.argmin(1)
                if D[np.arange(N),p].max()<1e-8 and len(set(p))==N:G.append((tuple(int(x) for x in p),1 if np.linalg.det(M)>0 else -1))
    return V,E,F,G
def order(p):
    q=p;k=1
    while any(i!=x for i,x in enumerate(q)):q=tuple(p[x] for x in q);k+=1
    return k
def classes(G):
    left={g[0]:g[1] for g in G};inv={g:tuple(int(x) for x in np.argsort(g)) for g in left};o=[]
    todo=dict(left)
    while todo:
        g=next(iter(todo));c={tuple(h[g[x]] for x in inv[h]) for h in left};o.append((g,left[g],len(c)))
        for x in c:todo.pop(x)
    return o
def quotient(N,E,g):
    k=order(g);pw=[tuple(range(N))]
    for _ in range(k-1):pw.append(tuple(g[x] for x in pw[-1]))
    rep={};
    for v in range(N):
        if v in rep:continue
        for a in range(k):rep.setdefault(pw[a][v],(v,a))
    ids={v:i for i,v in enumerate(sorted({r for r,_ in rep.values()}))}
    st=[gcd(k,*[a for a in range(1,k) if pw[a][v]==v]) if any(pw[a][v]==v for a in range(1,k)) else k for v in ids]
    seen=set();Q=[]
    for e in E:
        if e in seen:continue
        for a in range(k):seen.add(tuple(sorted((pw[a][e[0]],pw[a][e[1]]))))
        z=len({tuple(sorted((pw[a][e[0]],pw[a][e[1]]))) for a in range(k)});(u,a),(v,b)=rep[e[0]],rep[e[1]];Q.append((ids[u],ids[v],(b-a)%k,z))
    return k,len(ids),st,Q
def arrange(n,Q,tries=300):
    # 꼭짓점을 하나씩 들이며 앞선(경계) 꼭짓점 수가 작게. 비용 = 경계 크기의 지수합
    nb=[set() for _ in range(n)]
    for u,v,*_ in Q:
        if u!=v:nb[u].add(v);nb[v].add(u)
    best=None;R=random.Random(7)
    for t in range(tries):
        s=R.randrange(n);done=set();fr=set();o=[];cost=0
        cand={s}
        while len(o)<n:
            def sc(v):
                f=(fr|{v});f={x for x in f if any(y!=v and y not in done for y in nb[x])};return(len(f),-len(nb[v]&done),R.random())
            v=min(cand or set(range(n))-done,key=sc);o.append(v);done.add(v);fr.add(v);w=len(fr);fr={x for x in fr if nb[x]-done};cost+=5.0**w
            cand={y for x in fr for y in nb[x]}-done
        if best is None or cost<best[0]:best=(cost,o)
    return best
def planar(V,E,F,G):
    # 이어져 있고 한 평면에 놓이는 묶음을 모두 모아 대칭마다 고정되는 수를 셈
    N=len(V);idx={e:i for i,e in enumerate(E)};L=np.abs(V).max();inc=[[] for _ in range(N)]
    for i,(a,b) in enumerate(E):inc[a].append(i);inc[b].append(i)
    S={frozenset([i]) for i in range(len(E))};planes={}
    for v in range(N):
        for x,y in itertools.combinations(inc[v],2):
            a=sum(E[x])-v;b=sum(E[y])-v;n=np.cross(V[a]-V[v],V[b]-V[v]);n/=np.linalg.norm(n)
            on=frozenset(np.nonzero(abs((V-V[v])@n)<1e-6*L)[0].tolist());planes[on]=1
    for on in planes:
        ed=[i for i,(a,b) in enumerate(E) if a in on and b in on];es=set(ed)
        cur={frozenset([i]) for i in ed};allp=set(cur)
        while cur:
            nx=set()
            for s in cur:
                vs={x for i in s for x in E[i]}
                for v in vs:
                    for j in inc[v]:
                        if j in es and j not in s:nx.add(s|{j})
            cur=nx-allp;allp|=nx
        S|=allp
    return S,idx
def main(n):
    V,E,F,G=load(n);N=len(V);S,idx=planar(V,E,F,G);C=classes(G)
    with open('p_'+n+'.txt','w') as o:
        rows=[]
        for g,s,c in C:
            ep=[idx[tuple(sorted((g[a],g[b])))] for a,b in E];pf=sum(1 for t in S if all(ep[i] in t for i in t))
            k,m,st,Q=quotient(N,E,g);cost,od=arrange(m,Q);pos={v:i for i,v in enumerate(od)}
            rows.append((k,m,len(Q),cost));L=[];pc={}
            for t in S:
                if all(ep[i] in t for i in t):pc[len(t)]=pc.get(len(t),0)+1
            pv=[pc.get(i,0) for i in range(len(E)+1)]
            # 꼭짓점 순서대로: 뒤 꼭짓점이 들어올 때 앞과 잇는 모서리 처리
            for u,v,w,z in Q:
                a,b=pos[u],pos[v]
                if a>b:a,b,w=b,a,(-w)%k
                L.append((b,a,w,z))
            L.sort();o.write(f'{k} {m} {len(L)} {s} {c} {len(E)} '+' '.join(map(str,pv))+'\n'+' '.join(str(st[v]) for v in od)+'\n'+''.join(f'{a} {b} {w} {z}\n' for b,a,w,z in L))
    import math
    print(n,'V',N,'E',len(E),'면',len(F),'대칭',len(G),'회전',sum(s>0 for _,s in G),'종류',len(C),'평면묶음',len(S),'비용log5',max(round(math.log(r[3],5),1) for r in rows),[r[0] for r in rows],flush=True)
if __name__=='__main__':
    for n in sys.argv[1:]:main(n)
