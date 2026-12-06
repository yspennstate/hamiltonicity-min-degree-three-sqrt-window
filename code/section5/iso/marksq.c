// For each cubic iso-class rep: enumerate s oriented distinct marked edges (s<=smax),
// test eligibility (marked comps = vertex-disjoint coherent paths of <=2 edges, contracted graph simple),
// and existence of a Hamilton cycle respecting the arcs. Weighted by N!/|Aut|.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int QOUT=0;
int N, M, E[40][2], adjv[16][3];
static int cmpstr(const void*a,const void*b){return strcmp(*(char**)a,*(char**)b);}
static int cmpint(const void*a,const void*b){return *(int*)a-*(int*)b;}
static void qinv(int n,int A[16][16],int s,int k,unsigned long long w){
  int dg[16]={0},tr[16]={0}; for(int i=0;i<n;i++) for(int j=0;j<n;j++) dg[i]+=A[i][j];
  for(int i=0;i<n;i++) for(int j=0;j<n;j++) if(A[i][j]) for(int l=j+1;l<n;l++) if(A[i][l]&&A[j][l]) tr[i]++;
  static char buf[16][256]; char* ptr[16];
  for(int v=0;v<n;v++){ int nd[16],nt[16],c=0; for(int u=0;u<n;u++) if(A[v][u]){nd[c]=dg[u];nt[c]=tr[u];c++;}
    qsort(nd,c,sizeof(int),cmpint); qsort(nt,c,sizeof(int),cmpint);
    int dist[16]; for(int u=0;u<n;u++) dist[u]=-1; int q[16],h=0,t=0; q[t++]=v; dist[v]=0;
    while(h<t){int x=q[h++]; for(int u=0;u<n;u++) if(A[x][u]&&dist[u]<0){dist[u]=dist[x]+1;q[t++]=u;}}
    int lay[17]={0}; for(int u=0;u<n;u++) if(dist[u]>=0) lay[dist[u]]++;
    char*p=buf[v]; p+=sprintf(p,"%d,%d,[",dg[v],tr[v]); for(int i=0;i<c;i++) p+=sprintf(p,"%d.",nd[i]);
    p+=sprintf(p,"],["); for(int i=0;i<=n;i++) p+=sprintf(p,"%d.",lay[i]); p+=sprintf(p,"],["); for(int i=0;i<c;i++) p+=sprintf(p,"%d.",nt[i]); p+=sprintf(p,"]");
    ptr[v]=buf[v]; }
  qsort(ptr,n,sizeof(char*),cmpstr); printf("Q %d %d %d %llu ",N,s,k,w); for(int v=0;v<n;v++) printf("%s;",ptr[v]); printf("\n");
}

typedef unsigned long long u64;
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
  int smax=atoi(argv[1]); if(argc>2) QOUT=1;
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
          if(QOUT){ static int A[16][16]; memset(A,0,sizeof(A)); for(int e=0;e<M;e++){ if(ismark[e]) continue; int ca=comp[E[e][0]],cb=comp[E[e][1]]; A[ca][cb]=A[cb][ca]=1;} qinv(nc,A,s,k,w);}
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
