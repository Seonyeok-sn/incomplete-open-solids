// 모서리 묶음마다 이어짐, 평면 아님을 보고, 궤도 수를 두 방법으로 셈: (1) 가장 작은 대표 (2) 번사이드 고정점 평균
#include <bits/stdc++.h>
using namespace std;typedef unsigned u;
int main(int c,char**v){ifstream f(v[1]);int N,E,S,P;f>>N>>E>>S>>P;vector<int>a(E),b(E);for(int i=0;i<E;i++)f>>a[i]>>b[i];vector<int>sg(S);vector<vector<int>>p(S,vector<int>(E));for(int i=0;i<S;i++){f>>sg[i];for(int&x:p[i])f>>x;}vector<u>pl(P);for(u&x:pl)f>>x;
 // 순열을 12비트씩 표로
 vector<array<vector<u>,2>>T(S);for(int s=0;s<S;s++)for(int h=0;h<2;h++){T[s][h].assign(4096,0);for(int m=0;m<4096;m++)for(int i=0;i<12;i++)if(m>>i&1&&i+12*h<E)T[s][h][m]|=1u<<p[s][i+12*h];}
 vector<u>inc(N);for(int i=0;i<E;i++){inc[a[i]]|=1u<<i;inc[b[i]]|=1u<<i;}
 long long ok=0,R=0,F=0,conn=0,chi=0;vector<long long>fx(S),byR(E+1),byF(E+1);u full=(E==32?~0u:(1u<<E)-1);
 for(u m=1;m<full;m++){u seen=m&-m,fr=seen;while(fr){int i=__builtin_ctz(fr);fr&=fr-1;u n=(inc[a[i]]|inc[b[i]])&m&~seen;seen|=n;fr|=n;}if(seen!=m)continue;conn++;bool flat=false;for(u x:pl)if(!(m&~x)){flat=true;break;}if(flat)continue;ok++;
  bool r=true,g=true;for(int s=0;s<S;s++){u q=T[s][0][m&4095]|T[s][1][m>>12];if(q==m)fx[s]++;if(q<m){g=false;if(sg[s]>0)r=false;}}
  if(r){R++;byR[__builtin_popcount(m)]++;}if(g){F++;byF[__builtin_popcount(m)]++;}}
 long long br=0,bf=0;int nr=0;for(int s=0;s<S;s++){bf+=fx[s];if(sg[s]>0){br+=fx[s];nr++;}}
 printf("이어진 %lld 허용 %lld | 대표로 셈: 회전 %lld 전체 %lld | 번사이드: 회전 %lld (나머지 %lld) 전체 %lld (나머지 %lld) | 거울상이 다른 쌍 %lld\n",conn,ok,R,F,br/nr,br%nr,bf/S,bf%S,R-F);
 printf(" 모서리 수별 회전:");for(int i=0;i<=E;i++)if(byR[i])printf(" %d:%lld",i,byR[i]);printf("\n 모서리 수별 전체:");for(int i=0;i<=E;i++)if(byF[i])printf(" %d:%lld",i,byF[i]);puts("");}
