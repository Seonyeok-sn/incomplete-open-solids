import subprocess,sys,json
out={}
for n in sys.argv[1:]:
    r=subprocess.run(['./dpp',f'p_{n}.txt'],capture_output=True,text=True).stdout.strip().split('\n')
    R=F=C=D=None;nr=nf=0
    for l in r:
        q=l.split();s,c,E=q[1],int(q[2]),int(q[3]);v=[];pl=[]
        for t in q[4:]:
            a,b,d,p=t.split(':');v.append(int(a,16)<<128|int(b,16)<<64|int(d,16));pl.append(int(p))
        if R is None:R=[0]*(E+1);F=R[:];C=R[:];D=R[:]
        nf+=c
        for i in range(E+1):
            x=v[i]-pl[i]-(i==E);F[i]+=c*x;C[i]+=c*v[i]
            if s=='1':R[i]+=c*x;D[i]+=c*v[i]
        if s=='1':nr+=c
    assert all(x%nf==0 for x in F+C) and all(x%nr==0 for x in R+D)
    o=dict(rot=[x//nr for x in R],full=[x//nf for x in F],conn_full=[x//nf for x in C],conn_rot=[x//nr for x in D]);out[n]=o
    print(n,'회전',sum(o['rot']),'전체',sum(o['full']),'\n  이어짐(전체 대칭, 평면 포함) 1,'+','.join(map(str,o['conn_full'][1:])),flush=True)
json.dump(out,open('poly_'+'_'.join(sys.argv[1:])[:40]+'.json','w'))
