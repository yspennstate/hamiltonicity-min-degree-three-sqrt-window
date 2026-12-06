// Exact sampler of uniform G(n,m, min deg >= 3) via allocation + configuration model + rejection,
// then Hamiltonicity via Posa rotation-extension with restarts; exact backtracking fallback for small n.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static uint64_t S[2];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nxt(void){uint64_t s0=S[0],s1=S[1],r=s0+s1; s1^=s0; S[0]=rotl(s0,55)^s1^(s1<<14); S[1]=rotl(s1,36); return r;}
static double unif(void){return (nxt()>>11)*(1.0/9007199254740992.0);}
static long rnd(long k){return (long)(unif()*k);}
int n,s,M; int *deg,*off,*adj,*stub;
double accf[64];
int sample(void){ // returns 1 when a simple graph sampled
  // uniform weak composition: choose s of n+s-1 slots as stars
  int L=n+s-1; static int *mark=NULL; if(!mark) mark=malloc(sizeof(int)*(L+1));
  for(int i=0;i<L;i++) mark[i]=0;
  for(int c=0;c<s;){int p=rnd(L); if(!mark[p]){mark[p]=1;c++;}}
  int v=0; for(int i=0;i<n;i++) deg[i]=3;
  for(int i=0;i<L;i++){ if(mark[i]) deg[v]++; else v++; }
  double acc=1; for(int i=0;i<n;i++) acc*=accf[deg[i]-3];
  if(unif()>=acc) return -1;
  M=0; for(int i=0;i<n;i++){off[i]=M; for(int j=0;j<deg[i];j++) stub[M++]=i;}
  off[n]=M;
  for(int i=M-1;i>0;i--){int j=rnd(i+1); int t=stub[i];stub[i]=stub[j];stub[j]=t;}
  int *fill=calloc(n,sizeof(int));
  for(int i=0;i<M;i+=2){int a=stub[i],b=stub[i+1]; if(a==b){free(fill);return 0;}
    for(int k=0;k<fill[a];k++) if(adj[off[a]+k]==b){free(fill);return 0;}
    adj[off[a]+fill[a]++]=b; adj[off[b]+fill[b]++]=a;}
  free(fill); return 1;
}
// Posa rotation-extension
int *path,*pos,*inpath;
int posa(long budget){
  int len; int start=rnd(n);
  for(int i=0;i<n;i++){pos[i]=-1;}
  path[0]=start; pos[start]=0; len=1;
  long steps=0;
  while(steps++<budget){
    int end=path[len-1];
    // try extend
    int d=deg[end], r0=rnd(d), ext=-1;
    for(int k=0;k<d;k++){int u=adj[off[end]+(r0+k)%d]; if(pos[u]<0){ext=u;break;}}
    if(ext>=0){path[len]=ext;pos[ext]=len;len++; continue;}
    if(len==n){ // try close
      for(int k=0;k<d;k++) if(adj[off[end]+k]==path[0]) return 1;
    }
    // rotate: pick random neighbor u = path[j], j < len-2; reverse path[j+1..len-1]
    int u=adj[off[end]+rnd(d)]; int j=pos[u];
    if(j>=len-2) continue;
    for(int a=j+1,b=len-1;a<b;a++,b--){int t=path[a];path[a]=path[b];path[b]=t;pos[path[a]]=a;pos[path[b]]=b;}
  }
  return 0;
}
// exact backtracking (small n)
int *used; long nodes; long nodecap;
int bt(int u,int depth,int start){
  if(++nodes>nodecap) return -1;
  if(depth==n){for(int k=0;k<deg[u];k++) if(adj[off[u]+k]==start) return 1; return 0;}
  for(int k=0;k<deg[u];k++){int v=adj[off[u]+k]; if(used[v]) continue; used[v]=1; int r=bt(v,depth+1,start); used[v]=0; if(r) return r;}
  return 0;
}
int main(int argc,char**argv){
  n=atoi(argv[1]); s=atoi(argv[2]); int trials=atoi(argv[3]); S[0]=strtoull(argv[4],0,10)*0x9E3779B97F4A7C15ULL+1; S[1]=0xD1B54A32D192ED03ULL^S[0];
  for(int i=0;i<20;i++) nxt();
  double f=6; for(int j=0;j<64;j++){ double q=1; for(int t=4;t<=3+j;t++) q/=t; double p4=1; for(int t=0;t<j;t++) p4*=4; accf[j]=p4*q; }
  deg=malloc(sizeof(int)*n); off=malloc(sizeof(int)*(n+1)); adj=malloc(sizeof(int)*(3*n+s)); stub=malloc(sizeof(int)*(3*n+s));
  path=malloc(sizeof(int)*n); pos=malloc(sizeof(int)*n); used=calloc(n,sizeof(int));
  int got=0, ham=0, und=0, nonham=0, k5=0, maxdeg=3; long props=0, simp=0;
  while(got<trials){
    props++; int r=sample(); if(r<0) continue; if(r==0) continue;
    got++; for(int i=0;i<n;i++){ if(deg[i]==5) k5++; if(deg[i]>maxdeg) maxdeg=deg[i]; }
    int h=0; for(int rep=0;rep<20&&!h;rep++) h=posa(200L*n+100000);
    if(h){ham++; continue;}
    if(n<=60){ memset(used,0,sizeof(int)*n); used[0]=1; nodes=0; nodecap=2000000000L; int e=bt(0,1,0); if(e==1) ham++; else if(e==0) nonham++; else und++; }
    else und++;
  }
  printf("n=%d s=%d a=%.3f samples=%d hamiltonian=%d proved_nonham=%d undecided=%d mean_K5=%.4f maxdeg=%d proposals=%ld\n",n,s,s/__builtin_sqrt((double)n),got,ham,nonham,und,(double)k5/got,maxdeg,props);
  return 0;
}
