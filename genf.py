# 두 번째 만들기: 소수 좌표(50자리)로 아무 입체나. 첫 번째(정확 계산)와 견줌
import itertools,sys
from mpmath import mp,mpf,cos,sin,pi,sqrt
mp.dps=40;T=mpf(10)**-20
def evenp(t):return[tuple(t[i] for i in p) for p in((0,1,2),(1,2,0),(2,0,1))]
def signs(t):return itertools.product(*[(x,-x) if x!=0 else (x,) for x in t])
def allof(ts,perm):
    o=[]
    for t in ts:
        for q in(set(itertools.permutations(t)) if perm=='all' else evenp(t)):o+=list(signs(q))
    u=[]
    for p in o:
        if not any(all(abs(a-b)<T for a,b in zip(p,r)) for r in u):u.append(p)
    return u
def solid(n):
    if n[0] in'PA' and n[1:].isdigit():
        k=int(n[1:]);r=lambda a,z:(cos(a),sin(a),z)
        if n[0]=='P':h=sin(pi/k);return[r(2*pi*i/k,z) for z in(h,-h) for i in range(k)]
        h=sqrt((2*sin(pi/k))**2-(2*sin(pi/(2*k)))**2)/2
        return[r(2*pi*i/k,h) for i in range(k)]+[r(2*pi*i/k+pi/k,-h) for i in range(k)]
    if n=='cubo':return allof([(mpf(1),mpf(1),mpf(0))],'all')
    if n=='trtet':return[p for p in allof([(mpf(1),mpf(1),mpf(3))],'all') if p[0]*p[1]*p[2]>0]
    if n=='rhdod':return allof([(mpf(1),mpf(1),mpf(1)),(mpf(2),mpf(0),mpf(0))],'all')
def det(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
sub=lambda p,r:tuple(x-y for x,y in zip(p,r))
sg=lambda x:0 if abs(x)<T else(1 if x>0 else -1)
def build(n):
    V=solid(n);N=len(V);planes=set();faces=set()
    for i,j,k in itertools.combinations(range(N),3):
        s=[sg(det(sub(V[j],V[i]),sub(V[k],V[i]),sub(V[t],V[i]))) for t in range(N)]
        on=frozenset(t for t in range(N) if s[t]==0);planes.add(on)
        if not(1 in s and -1 in s):faces.add(on)
    E=sorted(p for p in itertools.combinations(range(N),2) if sum(set(p)<=f for f in faces)==2);assert N-len(E)+len(faces)==2
    D=[[sum((a-b)**2 for a,b in zip(p,r)) for r in V] for p in V];O=[sum(a*a for a in p) for p in V]
    eq=lambda a,b:abs(a-b)<T
    base=next(c for c in itertools.combinations(range(N),3) if sg(det(*[V[i] for i in c])));S=[]
    for im in itertools.permutations(range(N),3):
        if any(not eq(O[base[a]],O[im[a]]) for a in range(3)) or any(not eq(D[base[a]][base[b]],D[im[a]][im[b]]) for a in range(3) for b in range(a)):continue
        p=[]
        for t in range(N):
            c=[u for u in range(N) if eq(O[t],O[u]) and all(eq(D[t][base[a]],D[u][im[a]]) for a in range(3))]
            if len(c)!=1:break
            p.append(c[0])
        else:
            if all(eq(D[i][j],D[p[i]][p[j]]) for i in range(N) for j in range(i)):S.append((p,sg(det(*[V[i] for i in base]))*sg(det(*[V[i] for i in im]))))
    idx={e:i for i,e in enumerate(E)}
    with open(n+'.txt','w') as o:
        o.write(f'{N} {len(E)} {len(S)} {len(planes)}\n');o.writelines(f'{a} {b}\n' for a,b in E)
        for p,s in S:o.write(f'{s} '+' '.join(str(idx[tuple(sorted((p[a],p[b])))]) for a,b in E)+'\n')
        for f in planes:o.write(str(sum(1<<i for i,(a,b) in enumerate(E) if a in f and b in f))+'\n')
    print(n,'꼭짓점',N,'모서리',len(E),'면',len(faces),'회전',sum(s>0 for _,s in S),'전체',len(S),'평면',len(planes))
for n in sys.argv[1:]:build(n)
