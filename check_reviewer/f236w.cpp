// Segmented f(n)=#{k>=1: n-2^k prime} for odd n<=N. Bit i <-> odd number 2i+1. Primes from primesieve.
// Usage: f236s N [S_log2=32]. Prints per-m counts (m>=12), first occurrence, HIT lines for f>=21.
#include <primesieve.hpp>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <thread>
typedef unsigned long long u64;
static void sieve_bits(u64* W, long long s0, u64 L){ // fill W (L bits, L%64==0) with odd primes at indices s0..s0+L-1
  memset(W,0,L/8);
  long long a=s0<0?0:s0; long long b=s0+(long long)L; if(b<=a) return;
  int T=4; std::vector<std::thread> th;
  u64 nw=(b-a+63)/64; 
  for(int t=0;t<T;t++){
    long long ia=a+(long long)(nw*t/T)*64, ib=a+(long long)(nw*(t+1)/T)*64; if(ib>b) ib=b; if(ia>=ib) continue;
    th.emplace_back([=](){
      u64 lo=2*(u64)ia+1, hi=2*(u64)ib-1; // odd numbers in [lo,hi]
      primesieve::iterator it(lo<3?3:lo, hi);
      for(u64 p=it.next_prime(); p<=hi; p=it.next_prime()){ u64 i=(p-1)/2 - (u64)s0; W[i>>6]|=1ULL<<(i&63); }
    });
  }
  for(auto&x:th) x.join();
}
static inline u64 get64(const u64* W, long long s0, u64 L, long long pos){ // 64 bits from global index pos, window [s0,s0+L)
  long long off=pos-s0; // may be negative only if s0<0 region => zeros handled by memset
  if(off<0||off+64>(long long)L){ // partial
    u64 x=0; for(int j=0;j<64;j++){ long long o=off+j; if(o>=0&&o<(long long)L&& (W[o>>6]>>(o&63)&1)) x|=1ULL<<j; } return x; }
  u64 q=off>>6, r=off&63; return r? (W[q]>>r)|(W[q+1]<<(64-r)) : W[q];
}
int main(int argc,char**argv){
  u64 NLO=strtoull(argv[1],0,10); u64 N=strtoull(argv[2],0,10); int SL=argc>3?atoi(argv[3]):32; u64 S=1ULL<<SL;
  u64 IMAX=(N-1)/2; // max index
  int K=1; while((1ULL<<(K+1))<=N) K++; // k up to K with 2^K <= N-? (k with 2^k < N)
  std::vector<u64> W1(2*S/64+2), W2(S/64+2);
  u64 hist[64]={0}, first[64]={0};
  u64 A0=((NLO-1)/2/S)*S; for(u64 A=A0; A<=IMAX; A+=S){
    sieve_bits(W1.data(), (long long)A-(long long)S, 2*S);
    std::vector<std::vector<u64>> C(6, std::vector<u64>(S/64,0));
    auto addk=[&](const u64* W,long long s0,u64 L,u64 sh){
      int T=4; std::vector<std::thread> th;
      for(int t=0;t<T;t++) th.emplace_back([&,t](){
        for(u64 w=S/64*t/T; w<S/64*(t+1)/T; w++){
          long long pos=(long long)(A+w*64)-(long long)sh; if(pos+63<0) continue;
          u64 x=get64(W,s0,L,pos);
          for(int j=0;j<6&&x;j++){ u64 tt=C[j][w]&x; C[j][w]^=x; x=tt; }
        }});
      for(auto&x:th) x.join();
    };
    for(int k=1;k<=K;k++){ u64 sh=1ULL<<(k-1);
      if(sh<=S) addk(W1.data(),(long long)A-(long long)S,2*S,sh);
      else { long long s0=(long long)A-(long long)sh; if(s0+(long long)S<=0) continue; sieve_bits(W2.data(),s0,S); addk(W2.data(),s0,S,sh); }
    }
    for(u64 w=0; w<S/64; w++){
      u64 cand=C[4][w]|C[5][w]|(C[3][w]&C[2][w]);
      while(cand){ int b=__builtin_ctzll(cand); cand&=cand-1; u64 i=A+w*64+b; u64 n=2*i+1; if(n>N||n<=3||n<NLO) continue;
        int v=0; for(int j=0;j<6;j++) v|=((C[j][w]>>b)&1)<<j; hist[v]++; if(!first[v]) first[v]=n; if(v>=21) printf("HIT n=%llu f=%d\n",n,v); }
    }
    fprintf(stderr,"block A=%llu done (n up to %llu)\n",A,2*(A+S)+1); fflush(stdout);
  }
  for(int m=12;m<64;m++) if(hist[m]) printf("m=%d count=%llu first=%llu\n",m,hist[m],first[m]);
  return 0;
}
