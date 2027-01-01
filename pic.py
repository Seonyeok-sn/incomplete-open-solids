# 미완성 열린 입체 보기: 무작위로 자란 이어진 골격 (고르게 뽑은 표본은 아님)
import numpy as np,random,matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import quo
plt.rcParams['font.family']='Noto Sans CJK KR';random.seed(20270101)
S=[('cubo','육팔면체',(10,14,18)),('trico','깎은 정이십면체 (축구공)',(30,48,70)),('snubcube','다듬은 정육면체',(20,32,46)),('tricosidod','깎은 십이이십면체',(60,100,145))]
fig,ax=plt.subplots(4,4,figsize=(12,12.9),facecolor='#f6f4ef')
a,b=.42,.33;R=np.array([[1,0,0],[0,np.cos(b),-np.sin(b)],[0,np.sin(b),np.cos(b)]])@np.array([[np.cos(a),0,np.sin(a)],[0,1,0],[-np.sin(a),0,np.cos(a)]])
for r,(n,k,cs) in enumerate(S):
    V,E,F,G=quo.load(n);P=V@R.T;P/=np.linalg.norm(P,axis=1).max();z=P[:,2];P=P[:,:2]/(3.6-z)[:,None]*3.2
    inc={}
    for i,(u,v) in enumerate(E):inc.setdefault(u,[]).append(i);inc.setdefault(v,[]).append(i)
    for c,m in enumerate((None,)+cs):
        A=ax[r,c];A.set_aspect('equal');A.axis('off');A.set_xlim(-1.18,1.18);A.set_ylim(-1.18,1.18)
        if m is None:T=set(range(len(E)))
        else:
            T={random.randrange(len(E))}
            while len(T)<m:
                c0=[j for i in T for v in E[i] for j in inc[v] if j not in T];T.add(random.choice(c0))
        for i in sorted(T,key=lambda i:z[list(E[i])].sum()):
            u,v=E[i];d=(z[u]+z[v])/2;t=(d+1)/2;col=tuple(np.array([.80,.79,.76])*(1-t)+np.array([.10,.13,.20])*t)
            q=.16;A.plot(*zip(P[u]*(1-q)+P[v]*q,P[v]*(1-q)+P[u]*q),color='#f6f4ef',lw=(3.2+2.4*t)+2,solid_capstyle='butt');A.plot(*zip(P[u],P[v]),color=col if m else tuple(np.array([.86,.60,.45])*(1-t)+np.array([.78,.27,.12])*t),lw=1.6+2.6*t,solid_capstyle='round')
        A.text(0,-1.2,k if m is None else f'모서리 {m}개',ha='center',va='top',fontsize=10.5,color='#333')
fig.subplots_adjust(.02,.03,.98,.985,.02,.1);fig.savefig('preview.png',dpi=130)
