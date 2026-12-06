// For each cubic iso-class rep: enumerate s oriented distinct marked edges (s<=smax),
// test eligibility (marked comps = vertex-disjoint coherent paths of <=2 edges, contracted graph simple),
// and existence of a Hamilton cycle respecting the arcs. Weighted by N!/|Aut|.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
int N, M, E[40][2], adjv[16][3];
int fnext[16], fprev[16], used[16];
static int dfs(int u,int depth){
  if(depth==N){ // close to 0
    if(fnext[u]>=0) return fnext[u]==0;
    if(fprev[0]>=0) return fprev[0]==u;
    for(int i=0;i<3;i++) if(adjv[u][i]==0) return 1;
    return 0;
  }
  if(fnext[u]>=0){int v=fnext[u]; if(used[v]) return 0; used[v]=1; int r=dfs(v,depth+1); used[v]=0; return r;}
  for(int i=0;i<3;i++){int v=adjv[u][i]; if(used[v]) continue; if(fprev[v]>=0 && fprev[v]!=u) continue;
    used[v]=1; int r=dfs(v,depth+1); used[v]=0; if(r) return 1;}
  return 0;
}
int main(int argc,char**argv){
  int smax=atoi(argv[1]);
  u64 fact=1; 
  // input: N aut M then M pairs
  u64 elig[6][3]={{0}}, resp[6][3]={{0}}; int readN=0;
  long aut;
  while(scanf("%d %ld %d",&N,&aut,&M)==3){
    readN=N; fact=1; for(int i=2;i<=N;i++) fact*=i; u64 w=fact/aut;
    int deg[16]={0};
    for(int i=0;i<M;i++){scanf("%d %d",&E[i][0],&E[i][1]); int a=E[i][0],b=E[i][1]; adjv[a][deg[a]++]=b; adjv[b][deg[b]++]=a;}
    for(int s=0;s<=smax;s++){
      int idx[8]; for(int i=0;i<s;i++) idx[i]=i;
      while(1){
        for(int o=0;o<(1<<s);o++){
          int indeg[16]={0},outdeg[16]={0}; int ok=1;
          for(int v=0;v<N;v++){fnext[v]=-1;fprev[v]=-1;}
          int ismark[40]={0};
          for(int i=0;i<s;i++){int e=idx[i]; ismark[e]=1; int a=E[e][0],b=E[e][1]; if((o>>i)&1){int t=a;a=b;b=t;}
            if(fnext[a]>=0||fprev[b]>=0){ok=0;break;} fnext[a]=b; fprev[b]=a;}
          if(!ok) continue;
          // components: paths; length<=2 and no cycles
          int comp[16]; int nc=0, k=0;
          for(int v=0;v<N;v++) comp[v]=-1;
          for(int v=0;v<N;v++){ if(fprev[v]>=0) continue; // start of path (or isolated)
            int len=0,u=v; comp[u]=nc; while(fnext[u]>=0){u=fnext[u]; comp[u]=nc; len++; if(len>2) break;}
            if(len>2){ok=0;break;} if(len==2)k++; nc++; }
          if(!ok) continue;
          for(int v=0;v<N;v++) if(comp[v]<0){ok=0;break;} // directed cycle
          if(!ok) continue;
          // contracted simple
          static int seen[16][16]; memset(seen,0,sizeof(seen));
          for(int e=0;e<M&&ok;e++){ if(ismark[e]) continue; int ca=comp[E[e][0]],cb=comp[E[e][1]];
            if(ca==cb||seen[ca][cb]) ok=0; else seen[ca][cb]=seen[cb][ca]=1; }
          if(!ok) continue;
          elig[s][k]+=w;
          memset(used,0,sizeof(used)); used[0]=1;
          if(dfs(0,1)) resp[s][k]+=w;
        }
        int i=s-1; while(i>=0 && idx[i]==M-s+i) i--; if(i<0) break; idx[i]++; for(int j=i+1;j<s;j++) idx[j]=idx[j-1]+1;
      }
    }
  }
  u64 te=0,tr=0;
  for(int s=0;s<=smax;s++) for(int k=0;k<3;k++) if(elig[s][k]){ printf("N=%d s=%d k=%d eligible=%llu respecting=%llu\n",readN,s,k,elig[s][k],resp[s][k]); te+=elig[s][k]; tr+=resp[s][k]; }
  printf("N=%d TOTAL eligible=%llu respecting=%llu\n",readN,te,tr);
  return 0;
}
