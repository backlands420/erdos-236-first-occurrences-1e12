// Independent checker for Erdos #236: f(n)=#{k>=0: n-2^k prime}, odd n in [X,Y].
// Own segmented Eratosthenes (no primesieve). Needed value ranges for every k are merged into intervals;
// one prime bitset per merged interval (index j <-> odd value 2j+1).
// Usage: rv X Y [T=4] [hitmin=20]
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
typedef uint64_t u64; typedef int64_t i64; typedef unsigned __int128 u128;
struct Iv { i64 a,b; u64* w; u64 nw; };
static std::vector<u64> basep; // odd primes
static void base_primes(u64 lim){ std::vector<char> c(lim+1,1); for(u64 i=2;i*i<=lim;i++) if(c[i]) for(u64 j=i*i;j<=lim;j+=i) c[j]=0;
  for(u64 i=3;i<=lim;i++) if(c[i]) basep.push_back(i); }
static u64 isqrt(u64 x){ u64 r=(u64)__builtin_sqrtl((long double)x); while(r*r>x) r--; while((r+1)*(r+1)<=x) r++; return r; }
static void sieve_iv(Iv& I, int T){
  const i64 CH=1<<22; // bits per chunk, multiple of 64
  i64 len=I.b-I.a; i64 nch=(len+CH-1)/CH; std::atomic<i64> nxt(0);
  auto work=[&](){ for(;;){ i64 c=nxt++; if(c>=nch) break;
      i64 j0=I.a+c*CH, j1=std::min(I.b,j0+CH); // indices [j0,j1)
      u64* W=I.w+(c*CH)/64; i64 nb=j1-j0; i64 nwd=(nb+63)/64;
      for(i64 q=0;q<nwd;q++) W[q]=~0ULL;
      if(nb%64) W[nwd-1]=(1ULL<<(nb%64))-1;
      u64 vlo=2*(u64)j0+1, vhi=2*(u64)j1-1; u64 r=isqrt(vhi);
      for(u64 p: basep){ if(p>r) break; u64 m=(vlo+p-1)/p*p; if(!(m&1)) m+=p; if(m<p*p) m=p*p; if(m>vhi) continue;
        u64 o=(m-1)/2-(u64)j0; u64 e=(u64)nb;
        for(;o<e;o+=p) W[o>>6]&=~(1ULL<<(o&63)); }
      if(j0==0) W[0]&=~1ULL; // value 1 is not prime
    }};
  std::vector<std::thread> th; for(int t=0;t<T;t++) th.emplace_back(work); for(auto&x:th) x.join();
}
static inline u64 fetch(const Iv& I, i64 pos){ // bits for indices pos..pos+63 (0 for negative indices)
  if(pos<0){ u64 x=0; for(int j=0;j<64;j++){ i64 g=pos+j; if(g>=0){ i64 o=g-I.a; if(o<0||g>=I.b){fprintf(stderr,"OOB\n");exit(3);} if(I.w[o>>6]>>(o&63)&1) x|=1ULL<<j; } } return x; }
  i64 o=pos-I.a; if(o<0||pos+64>I.b){ fprintf(stderr,"OOB2 pos=%lld a=%lld b=%lld\n",(long long)pos,(long long)I.a,(long long)I.b); exit(3);}
  u64 q=o>>6, s=o&63; u128 v=(u128)I.w[q] | ((u128)I.w[q+1]<<64); return (u64)(v>>s);
}
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10), Y=strtoull(argv[2],0,10); int T=argc>3?atoi(argv[3]):4; int hitmin=argc>4?atoi(argv[4]):20;
  if(X<5) X=5; if(!(X&1)) X++; if(!(Y&1)) Y--;
  i64 iX=(X-1)/2, iY=(Y-1)/2; i64 ub=iX&~63LL, ue=(iY|63)+1; // word-aligned n-index range [ub,ue)
  std::vector<int> ks; for(int k=1;k<64 && (1ULL<<k)<Y;k++) ks.push_back(k); // every k with 2^k < Y (n<=Y)
  // needed index ranges
  std::vector<std::pair<i64,i64>> need;
  for(int k: ks){ i64 sh=1LL<<(k-1); i64 a=ub-sh, b=ue-sh+1; if(b<=0) continue; if(a<0) a=0; need.push_back({a,b}); }
  std::sort(need.begin(),need.end()); std::vector<Iv> ivs;
  for(auto&p:need){ if(!ivs.empty() && p.first<=ivs.back().b) ivs.back().b=std::max(ivs.back().b,p.second); else ivs.push_back({p.first,p.second,nullptr,0}); }
  u64 maxv=0; u64 tot=0; for(auto&I:ivs){ maxv=std::max(maxv,(u64)(2*I.b+1)); tot+=I.b-I.a; }
  base_primes(isqrt(maxv)+10);
  fprintf(stderr,"intervals=%zu total bits=%llu (%.2f GB), ks=%zu (kmax=%d), base primes up to %llu\n",ivs.size(),(unsigned long long)tot,tot/8e9,ks.size(),ks.back(),(unsigned long long)basep.back());
  for(auto&I:ivs){ I.nw=(I.b-I.a+63)/64+2; I.w=(u64*)calloc(I.nw,8); if(!I.w){fprintf(stderr,"alloc fail\n");return 2;} sieve_iv(I,T);
    u64 c=0; for(u64 q=0;q<I.nw;q++) c+=__builtin_popcountll(I.w[q]);
    printf("IV [%lld,%lld) values [%llu,%llu] odd primes=%llu\n",(long long)I.a,(long long)I.b,(unsigned long long)(2*I.a+1),(unsigned long long)(2*I.b-1),(unsigned long long)c); fflush(stdout); }
  // per k interval
  std::vector<int> kiv(ks.size(),-1);
  for(size_t t=0;t<ks.size();t++){ i64 sh=1LL<<(ks[t]-1); i64 a=ub-sh; if(ue-sh+1<=0) continue; i64 aa=a<0?0:a;
    for(size_t v=0;v<ivs.size();v++) if(ivs[v].a<=aa && ue-sh+1<=ivs[v].b) kiv[t]=v; if(kiv[t]<0){fprintf(stderr,"no iv\n");return 4;} }
  // count
  i64 nwords=(ue-ub)/64; std::atomic<i64> nxt(0); const i64 CW=1<<16;
  std::vector<std::vector<u64>> H(T,std::vector<u64>(64,0)), F(T,std::vector<u64>(64,0));
  std::vector<std::vector<std::pair<u64,int>>> hits(T);
  auto work=[&](int t){ for(;;){ i64 c=nxt.fetch_add(CW); if(c>=nwords) break; i64 ce=std::min(nwords,c+CW);
      for(i64 wd=c;wd<ce;wd++){ i64 u=ub+wd*64; u64 P[6]={0,0,0,0,0,0};
        for(size_t q=0;q<ks.size();q++){ if(kiv[q]<0) continue; i64 sh=1LL<<(ks[q]-1); i64 pos=u-sh; if(pos+63<0) continue;
          u64 x=fetch(ivs[kiv[q]],pos);
          // add x to 6-plane counter (full adder chain)
          u64 c0=P[0]&x; P[0]^=x; u64 c1=P[1]&c0; P[1]^=c0; u64 c2=P[2]&c1; P[2]^=c1; u64 c3=P[3]&c2; P[3]^=c2; u64 c4=P[4]&c3; P[4]^=c3; u64 c5=P[5]&c4; P[5]^=c4;
          if(c5){fprintf(stderr,"overflow\n");exit(5);} }
        u64 ge12=P[5]|P[4]|(P[3]&P[2]);
        while(ge12){ int b=__builtin_ctzll(ge12); ge12&=ge12-1; i64 i=u+b; if(i<iX||i>iY) continue; u64 n=2*(u64)i+1;
          int v=0; for(int j=0;j<6;j++) v+=((P[j]>>b)&1)<<j; H[t][v]++; if(!F[t][v]||n<F[t][v]) F[t][v]=n; if(v>=hitmin) hits[t].push_back({n,v}); }
      } } };
  std::vector<std::thread> th; for(int t=0;t<T;t++) th.emplace_back(work,t); for(auto&x:th) x.join();
  std::vector<std::pair<u64,int>> all; for(auto&h:hits) all.insert(all.end(),h.begin(),h.end()); std::sort(all.begin(),all.end());
  for(auto&h:all) printf("HIT n=%llu f=%d\n",(unsigned long long)h.first,h.second);
  for(int m=12;m<64;m++){ u64 c=0,f=0; for(int t=0;t<T;t++){ c+=H[t][m]; if(F[t][m]&&(!f||F[t][m]<f)) f=F[t][m]; } if(c) printf("m=%d count=%llu first=%llu\n",m,(unsigned long long)c,(unsigned long long)f); }
  return 0;
}
