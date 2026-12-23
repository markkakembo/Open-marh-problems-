// E X_k for k consecutive windows, all n <= N, in double precision. Same walk as scan_mean in windows.py.
// g++ -O3 -o kw kw.cpp && ./kw 5 40      (prints: n, E X_k, total probability)
#include <bits/stdc++.h>
using namespace std;
int main(int c,char**v){int k=atoi(v[1]),N=atoi(v[2]);int C=1<<(k-2),m=k-1;
 vector<vector<pair<int,vector<int>>>> ed(C);
 for(int s=0;s<C;s++)for(int f=0;f<2;f++){int bits=2*s+f,nx=bits&(C-1),par=0;vector<int>off;for(int sh=k-2;sh>=0;sh--){par^=(bits>>sh)&1;off.push_back(par);}
   for(int sg=-1;sg<=1;sg+=2){vector<int>o(m);for(int j=0;j<m;j++)o[j]=sg*off[j];ed[s].push_back({nx,o});}}
 int R=N,W=2*R+1; size_t S=1;for(int j=0;j<m;j++)S*=W; vector<size_t> st(m);{size_t q=1;for(int j=m-1;j>=0;j--){st[j]=q;q*=W;}}
 vector<double> cur(C*S,0),nxt(C*S,0); size_t org=0;for(int j=0;j<m;j++)org+=R*st[j];
 for(int s=0;s<C;s++)cur[s*S+org]=1.0/C;
 vector<int> d(m);
 for(int n=1;n<=N;n++){fill(nxt.begin(),nxt.end(),0.0);int r=n-1;
  for(int s=0;s<C;s++){ // iterate box [-r,r]^m
   fill(d.begin(),d.end(),-r);
   while(true){size_t id=org;for(int j=0;j<m;j++)id+=(long)d[j]*st[j];double w=cur[s*S+id];
    if(w!=0)for(auto&e:ed[s]){size_t id2=id;for(int j=0;j<m;j++)id2+=(long)e.second[j]*st[j];nxt[e.first*S+id2]+=w*0.25;}
    int j=m-1;while(j>=0&&d[j]==r){d[j]=-r;j--;} if(j<0)break; d[j]++;}}
  swap(cur,nxt); double corr=0,tot=0;
  for(int s=0;s<C;s++){fill(d.begin(),d.end(),-n);while(true){size_t id=org;int mn=0;for(int j=0;j<m;j++){id+=(long)d[j]*st[j];mn=min(mn,d[j]);}double w=cur[s*S+id];tot+=w;corr+=w*mn;
    int j=m-1;while(j>=0&&d[j]==n){d[j]=-n;j--;} if(j<0)break; d[j]++;}}
  printf("%d %.17g %.17g\n",n,n/2.0+corr,tot);fflush(stdout);}
}
