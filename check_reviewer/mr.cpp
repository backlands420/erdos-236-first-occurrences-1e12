// Direct f(n) by deterministic Miller-Rabin (bases = first 12 primes, valid for n < 3.3e24), over all k>=0 with 2^k<n.
// Usage: mr file_with_n_per_line  -> prints n f ; or: mr -r X Y minf  (brute force over odd n in [X,Y], print n with f>=minf)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
typedef uint64_t u64; typedef unsigned __int128 u128;
static u64 mulm(u64 a,u64 b,u64 m){ return (u128)a*b%m; }
static u64 powm(u64 a,u64 e,u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulm(r,a,m); a=mulm(a,a,m); e>>=1;} return r; }
static bool isprime(u64 n){ if(n<2) return false; static const u64 sp[12]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(u64 p:sp){ if(n%p==0) return n==p; } u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  for(u64 a:sp){ u64 x=powm(a,d,n); if(x==1||x==n-1) continue; bool ok=false; for(int r=1;r<s;r++){ x=mulm(x,x,n); if(x==n-1){ok=true;break;} } if(!ok) return false; } return true; }
static int f(u64 n){ int c=0; for(int k=0;k<64;k++){ u64 p=1ULL<<k; if(p>=n) break; if(isprime(n-p)) c++; } return c; }
int main(int argc,char**argv){
  if(!strcmp(argv[1],"-r")){ u64 X=strtoull(argv[2],0,10),Y=strtoull(argv[3],0,10); int mf=atoi(argv[4]); if(!(X&1))X++;
    for(u64 n=X;n<=Y;n+=2){ int v=f(n); if(v>=mf) printf("HIT n=%llu f=%d\n",(unsigned long long)n,v);} return 0; }
  FILE* fp=fopen(argv[1],"r"); unsigned long long n; while(fscanf(fp,"%llu%*[^\n]",&n)==1) printf("%llu %d\n",n,f(n)); return 0; }
