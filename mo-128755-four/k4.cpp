// G[n] mod p for 4 windows, all n<=N, same walk as windows.py (_edges with k=4)
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int main(int c,char**v){int N=atoi(v[1]);u64 P=strtoull(v[2],0,10);
 // edges: context s in 0..3 (2 transition bits), fresh bit -> next context, offsets (parity prefix) times sign
 struct E{int t;int o[3];}; vector<E> ed[4];
 for(int s=0;s<4;s++)for(int f=0;f<2;f++){int bits=2*s+f,nx=bits&3,par=0,off[3];int idx=0;for(int sh=2;sh>=0;sh--){par^=(bits>>sh)&1;off[idx++]=par;}
   for(int sg=-1;sg<=1;sg+=2){E e;e.t=nx;for(int j=0;j<3;j++)e.o[j]=sg*off[j];ed[s].push_back(e);}}
 int R=N, W=2*R+1; size_t S=(size_t)W*W*W; auto id=[&](int a,int b,int cc){return ((size_t)(a+R)*W+(b+R))*W+(cc+R);};
 vector<vector<u64>> cur(4,vector<u64>(S,0)),nxt(4,vector<u64>(S,0));
 for(int s=0;s<4;s++)cur[s][id(0,0,0)]=1;
 printf("0 0\n");
 for(int n=1;n<=N;n++){int r=n-1; // current deltas within [-r,r]
  for(int s=0;s<4;s++){int lo=-n,hi=n;for(int a=lo;a<=hi;a++)for(int b=lo;b<=hi;b++){size_t base=id(a,b,lo);memset(&nxt[s][base],0,sizeof(u64)*(hi-lo+1));}}
  for(int s=0;s<4;s++)for(int a=-r;a<=r;a++)for(int b=-r;b<=r;b++)for(int cc=-r;cc<=r;cc++){u64 w=cur[s][id(a,b,cc)];if(!w)continue;
    for(auto&e:ed[s]){u64&x=nxt[e.t][id(a+e.o[0],b+e.o[1],cc+e.o[2])];x+=w;if(x>=P)x-=P;}}
  swap(cur,nxt); u64 G=0;
  for(int s=0;s<4;s++)for(int a=-n;a<=n;a++)for(int b=-n;b<=n;b++)for(int cc=-n;cc<=n;cc++){u64 w=cur[s][id(a,b,cc)];if(!w)continue;int m=min({0,a,b,cc});G=(G+(u64)((unsigned __int128)w*(u64)(-m)%P))%P;}
  printf("%d %llu\n",n,G);fflush(stdout);}
}
