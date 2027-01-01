// 경계 훑기: 대칭 g 로 그대로인 이어진 모서리 묶음의 수를 하나씩 세지 않고 계산
// 경계 꼭짓점마다 (조각 번호, 조각 안 돌림값, 조각이 스스로 만드는 돌림 묶음)을 들고 감. 값은 192비트 정수
#include <bits/stdc++.h>
using namespace std;typedef unsigned __int128 K;typedef uint64_t u64;
struct W{u64 a=0,b=0,c=0;void add(const W&o){unsigned __int128 t=(unsigned __int128)a+o.a;a=t;t=(t>>64)+b+o.b;b=t;c+=o.c+(u64)(t>>64);}};
struct Map{vector<K>k;vector<W>v;size_t n=0,m=0;void init(size_t c){size_t s=1024;while(s<c)s*=2;m=s-1;k.assign(s,0);v.assign(s,W());n=0;}
 static size_t h(K x){u64 a=(u64)x,b=x>>64;a^=b*0x9E3779B97F4A7C15ull;a^=a>>32;a*=0xD6E8FEB86659FD93ull;a^=a>>32;a*=0xD6E8FEB86659FD93ull;a^=a>>32;return a;}
 void put(K x,const W&w){if(n*10>m*7)grow();x++;size_t i=h(x)&m;while(k[i]&&k[i]!=x)i=(i+1)&m;if(!k[i]){k[i]=x;n++;v[i]=w;}else v[i].add(w);}
 void grow(){vector<K>ok;vector<W>ov;ok.swap(k);ov.swap(v);size_t s=(m+1)*2;m=s-1;k.assign(s,0);v.assign(s,W());for(size_t j=0;j<ok.size();j++)if(ok[j]){size_t i=h(ok[j])&m;while(k[i])i=(i+1)&m;k[i]=ok[j];v[i]=ov[j];}}};
int kk,vb,gb;vector<int>dv;int di[64];
struct S{int n;unsigned char l[34],p[34],d[34];};// d: 조각 번호마다
static inline K enc(S&s){int mp[40];memset(mp,0,sizeof mp);int c=0,sh[40];K r=0;int bits=4+vb+gb;for(int i=s.n-1;i>=0;i--){int q=0;if(s.l[i]){int L=s.l[i],D=s.d[L];if(!mp[L]){mp[L]=++c;if(c>15){puts("칸 모자람");exit(1);}sh[L]=s.p[i];}int pp=((s.p[i]-sh[L])%kk+kk)%kk%D;q=mp[L]|pp<<4|di[D]<<(4+vb);}r=r<<bits|q;}return r;}
static inline void dec(K k,int n,S&s){s.n=n;int bits=4+vb+gb,M=(1<<bits)-1;for(int i=0;i<n;i++){int q=(int)(k&M);k>>=bits;s.l[i]=q&15;s.p[i]=q>>4&((1<<vb)-1);if(s.l[i])s.d[s.l[i]]=dv[q>>(4+vb)];}}
static inline int G(int a,int b){return __gcd(a,b);}
int main(int c,char**a){ifstream f(a[1]);int k,n,m,sg,cs;int EE;size_t big=0;while(f>>k>>n>>m>>sg>>cs>>EE){vector<long long>pf(EE+1);for(auto&x:pf)f>>x;{auto t0=chrono::steady_clock::now();kk=k;dv.clear();for(int d=1;d<=k;d++)if(k%d==0){di[d]=dv.size();dv.push_back(d);}vb=0;while((1<<vb)<k)vb++;gb=0;while((1<<gb)<(int)dv.size())gb++;vector<int>st(n);for(int&x:st)f>>x;struct Ed{int a,b,w,z;};vector<Ed>e(m);vector<int>last(n,-1);for(int i=0;i<m;i++){f>>e[i].a>>e[i].b>>e[i].w>>e[i].z;last[e[i].a]=last[e[i].b]=i;}
  Map A,B;A.init(1024);W one;one.a=1;A.put(0,one);vector<int>fr;vector<W>ans(EE+1);size_t mx=0;const int CS=118;const K CM=((K)1<<CS)-1;
  for(int i=0;i<m;i++){for(int x:{e[i].a,e[i].b})if(find(fr.begin(),fr.end(),x)==fr.end())fr.push_back(x);int N=fr.size();if(N*(4+vb+gb)>118){printf("경계가 넓음 %d\n",N);return 1;}mx=max(mx,A.n);
   int ia=find(fr.begin(),fr.end(),e[i].a)-fr.begin(),ib=find(fr.begin(),fr.end(),e[i].b)-fr.begin();vector<int>rm,nf;for(int j=0;j<N;j++)if(last[fr[j]]==i)rm.push_back(j);else nf.push_back(fr[j]);bool gone[40]={};for(int j:rm)gone[j]=1;
   B.init(A.n*2);int w=e[i].w;
   auto fin=[&](S s,const W&v,int cn){for(int j:rm)if(s.l[j]){int L=s.l[j];bool same=false,oth=false;for(int q=0;q<s.n;q++)if(q!=j&&s.l[q]){if(s.l[q]==L)same=true;else oth=true;}if(!same){if(!oth&&s.d[L]==1)ans[cn].add(v);return;}s.l[j]=0;}
     S r;r.n=0;memcpy(r.d,s.d,sizeof s.d);for(int q=0;q<s.n;q++)if(!gone[q]){r.l[r.n]=s.l[q];r.p[r.n]=s.p[q];r.n++;}B.put(enc(r)|(K)cn<<CS,v);};
   for(size_t z=0;z<=A.m;z++)if(A.k[z]){S s;K kz=A.k[z]-1;int cn=kz>>CS;dec(kz&CM,N,s);/*새 칸은 위 비트 0*/fin(s,A.v[z],cn);
     auto touch=[&](int j,int v){if(!s.l[j]){bool u[40]={};for(int q=0;q<N;q++)u[s.l[q]]=1;int L=1;while(u[L])L++;s.l[j]=L;s.p[j]=0;s.d[L]=st[v];}};touch(ia,e[i].a);touch(ib,e[i].b);int x=s.l[ia],y=s.l[ib],de=((s.p[ia]+w-s.p[ib])%k+k)%k;
     if(x==y)s.d[x]=G(s.d[x],de);else{s.d[x]=G(s.d[x],s.d[y]);for(int q=0;q<N;q++)if(s.l[q]==y){s.l[q]=x;s.p[q]=(s.p[q]+de)%k;}}fin(s,A.v[z],cn+e[i].z);}
   swap(A,B);fr=nf;}
  // 전체 묶음 하나와 평면 묶음을 뺌은 모으기에서
  printf("%d %d %d %d",k,sg,cs,EE);for(int i=0;i<=EE;i++)printf(" %llx:%llx:%llx:%lld",(unsigned long long)ans[i].c,(unsigned long long)ans[i].b,(unsigned long long)ans[i].a,pf[i]);puts("");fflush(stdout);}}}
