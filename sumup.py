import subprocess,sys,time
for n in sys.argv[1:]:
    t=time.time();r=subprocess.run(['./dp',f'q_{n}.txt'],capture_output=True,text=True).stdout.strip().split('\n')
    R=F=nr=nf=0;mx=0;tot=None
    for l in r:
        k,s,c,pf,h2,h1,h0,m,_=l.split();x=(int(h2,16)<<128|int(h1,16)<<64|int(h0,16));adm=x-1-int(pf);c=int(c);mx=max(mx,int(m))
        if tot is None:tot=(x,adm)
        nf+=c;F+=c*adm
        if s=='1':nr+=c;R+=c*adm
    print(n,'| 이어짐',tot[0],'허용',tot[1],'| 회전',R//nr,'나머지',R%nr,'| 전체',F//nf,'나머지',F%nf,'| 상태',mx,'초',round(time.time()-t,1),flush=True)
