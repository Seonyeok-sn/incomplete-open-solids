# 입체 골격 자료 만들기: 꼭짓점, 모서리, 대칭(모서리 순열), 한 평면에 놓이는 모서리 묶음. 좌표는 a+b√3 정확 계산
import itertools,sys
from fractions import Fraction as Fr
class Q:
    __slots__='a','b'
    def __init__(s,a,b=0):s.a=Fr(a);s.b=Fr(b)
    def __add__(s,o):return Q(s.a+o.a,s.b+o.b)
    def __sub__(s,o):return Q(s.a-o.a,s.b-o.b)
    def __mul__(s,o):return Q(s.a*o.a+3*s.b*o.b,s.a*o.b+s.b*o.a)
    def zero(s):return s.a==0 and s.b==0
    def sign(s):
        if s.zero():return 0
        v=float(s.a)+float(s.b)*3**.5;assert abs(v)>1e-9;return 1 if v>0 else -1
    def key(s):return(s.a,s.b)
def solid(n):
    q=Q
    if n=='tetra':return[(q(x),q(y),q(z)) for x,y,z in((1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1))]
    if n=='cube':return[tuple(map(q,p)) for p in itertools.product((1,-1),repeat=3)]
    if n=='octa':return[tuple(q(s if i==k else 0) for i in range(3)) for k in range(3) for s in(1,-1)]
    c=lambda k:[q(1),q(0,Fr(1,2)),q(Fr(1,2)),q(0),q(Fr(-1,2)),q(0,Fr(-1,2)),q(-1),q(0,Fr(-1,2)),q(Fr(-1,2)),q(0),q(Fr(1,2)),q(0,Fr(1,2))][k%12]
    if n=='anti6':return[(c(2*i),c(2*i-3),q(1)) for i in range(6)]+[(c(2*i+1),c(2*i-2),q(-1)) for i in range(6)]
    if n=='anti3':return[(c(4*i),c(4*i-3),q(1)) for i in range(3)]+[(c(4*i+2),c(4*i-1),q(-1)) for i in range(3)]
    if n=='prism6':return[(c(2*i),c(2*i-3),q(z)) for z in(1,-1) for i in range(6)]
    if n=='prism3':return[(c(4*i),c(4*i-3),q(z)) for z in(1,-1) for i in range(3)]
def det(a,b,c):return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def build(n):
    V=solid(n);N=len(V);sub=lambda p,r:tuple(x-y for x,y in zip(p,r))
    planes=set();faces=set()
    for i,j,k in itertools.combinations(range(N),3):
        s=[det(sub(V[j],V[i]),sub(V[k],V[i]),sub(V[t],V[i])).sign() for t in range(N)]
        on=frozenset(t for t in range(N) if s[t]==0);planes.add(on)
        if not(1 in s and -1 in s):faces.add(on)
    # 모서리 = 두 면이 함께 가진 꼭짓점 쌍
    E=sorted(p for p in itertools.combinations(range(N),2) if sum(set(p)<=f for f in faces)==2)
    assert N-len(E)+len(faces)==2
    # 대칭 = 원점을 고정하는 합동: 서로의 내적(거리)을 모두 지키는 꼭짓점 순열
    dot=lambda p,r:(p[0]*r[0]+p[1]*r[1]+p[2]*r[2]*(ZZ)).key()
    ZZ=Q(1);G=[[dot(p,r) for r in V] for p in V]
    nb={i:set() for i in range(N)}
    for a,b in E:nb[a].add(b);nb[b].add(a)
    base=next(c for c in itertools.combinations(range(N),3) if not det(*[V[i] for i in c]).zero()) if n not in() else None
    S=[]
    for im in itertools.permutations(range(N),3):
        if any(G[base[a]][base[b]]!=G[im[a]][im[b]] for a in range(3) for b in range(a,3)):continue
        p=[]
        for t in range(N):
            c=[u for u in range(N) if all(G[t][base[a]]==G[u][im[a]] for a in range(3)) and G[t][t]==G[u][u]]
            if len(c)!=1:break
            p.append(c[0])
        else:
            if all(G[i][j]==G[p[i]][p[j]] for i in range(N) for j in range(N)):S.append((p,det(*[V[i] for i in base]).sign()*det(*[V[i] for i in im]).sign()))
    idx={e:i for i,e in enumerate(E)}
    with open(n+'.txt','w') as o:
        o.write(f'{N} {len(E)} {len(S)} {len(planes)}\n');o.writelines(f'{a} {b}\n' for a,b in E)
        for p,s in S:o.write(f'{s} '+' '.join(str(idx[tuple(sorted((p[a],p[b])))]) for a,b in E)+'\n')
        for f in planes:o.write(str(sum(1<<i for i,(a,b) in enumerate(E) if a in f and b in f))+'\n')
    print(n,'꼭짓점',N,'모서리',len(E),'면',len(faces),sorted(map(len,faces)),'회전',sum(s>0 for _,s in S),'전체',len(S),'평면',len(planes))
for n in sys.argv[1:]:build(n)
