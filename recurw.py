# 각기둥, 엇각기둥: 이어진 모서리 집합 수(대칭 없이)의 점화식 찾기. 값은 dp로, 점화식은 유리수 베를레캄프-매시
import subprocess
from fractions import Fraction as Fr
import sympy as sp
def val(t,n):
    E=[(i,(i+1)%n) for i in range(n)]+[(n+i,n+(i+1)%n) for i in range(n)]+[(i,n+i) for i in range(n)]
    if t=='A':E+=[((i+1)%n,n+i) for i in range(n)]
    pos=lambda v:2*(v%n)+(v>=n);L=sorted((max(pos(a),pos(b)),min(pos(a),pos(b))) for a,b in E)
    s=f'1 {2*n} {len(L)} 1 1 0\n'+' '.join(['1']*(2*n))+'\n'+''.join(f'{a} {b} 0\n' for b,a in L)
    open(f'/tmp/r_{t}{n}','w').write(s);q=subprocess.run(['./dpw',f'/tmp/r_{t}{n}'],capture_output=True,text=True).stdout.split()
    return sum(int(q[4+i],16)<<(64*(5-i)) for i in range(6))
def bm(s):
    C=[Fr(1)];B=[Fr(1)];L=0;m=1;b=Fr(1)
    for n in range(len(s)):
        d=sum(C[i]*s[n-i] for i in range(min(len(C),L+1)))
        if d==0:m+=1;continue
        T=C[:];c=d/b;C=C+[Fr(0)]*(len(B)+m-len(C))
        for i,x in enumerate(B):C[i+m]-=c*x
        if 2*L<=n:L=n+1-L;B=T;b=d;m=1
        else:m+=1
    return L,C[:L+1]
x=sp.symbols('x')
for t,N in(('P',80),('A',80)):
    v=[val(t,n) for n in range(3,N)]
    L,C=bm(v);ok=len(v)>=54+L
    p=sp.Poly([sp.Rational(c.numerator,c.denominator) for c in C],x)
    print(t,v[:8],'차수',L,'값',len(v),'확정' if ok else '모자람');print('  특성식',sp.factor(p.as_expr()) if ok else '')
