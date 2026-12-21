#include <spin/Code.h>
#include "rs8/Rs8.h"
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdint>
#include <cstring>
#include <immintrin.h>
#include <stdexcept>
#include <vector>
using namespace spin;
using namespace std;
using Clock=chrono::steady_clock;
extern "C" void spin_scatter_cached(const spin::detail::rs8::Block*,spin::detail::rs8::Block*,const std::array<uint64_t,9>*,const uint32_t*,size_t);
using B=detail::rs8::Block;
double ms(Clock::time_point a,Clock::time_point b){return chrono::duration<double,milli>(b-a).count();}
__attribute__((noinline)) void copyout(byte* d, const byte* s,size_t len){
    for(size_t j=0;j<len;j+=256){
        auto* dst=(__m512i*)(d+j); auto* src=(const __m512i*)(s+j);
        _mm512_stream_si512(dst,_mm512_load_si512(src));
        _mm512_stream_si512(dst+1,_mm512_load_si512(src+1));
        _mm512_stream_si512(dst+2,_mm512_load_si512(src+2));
        _mm512_stream_si512(dst+3,_mm512_load_si512(src+3));
    }
    _mm_sfence();
}
void check(bool b){if(!b)throw runtime_error("Mismatch");}
int main(int argc,char** argv){
  size_t k=stoull(argv[1]),in=k*16, out=in*2, planes=(1UL<<29)/in;
  Code c({k,Parameters::PacketRs8T64,1,2}); auto w=c.make_workspace();
  check(c.backend()==Backend::Avx512);
  Buffer inputs(planes*in),matrix(planes*out),plane(out),checkbuf(out);
  auto a=inputs.bytes(),m=matrix.bytes(),stage=plane.bytes();
  for(size_t i=0;i<a.size();i+=8){uint64_t x=(i+1)*0x9e3779b97f4a7c15ull;memcpy(a.data()+i,&x,8);}
  memset(m.data(),0,m.size());memset(stage.data(),0,stage.size());
  detail::rs8::Plan plan(k,1,2,detail::certified22::SetupPath::Direct512);
  detail::rs8::Plan id(k,1,2,detail::certified22::SetupPath::Direct512);
  for(size_t i=0;i<id.certified22Plan->routeBytes.size();i++) id.certified22Plan->routeBytes[i]=uint32_t(64*i);
  Buffer tmp(plan.scratchBlocks()*16);
  auto* scratch=(B*)tmp.bytes().data();
  auto run=[&](int mode,int r){
    double core=0,copy=0;
    auto start=Clock::now();
    for(size_t i=0;i<planes;i++){
      auto input=a.subspan(mode==0?0:i*in,in),dest=m.subspan(i*out,out);
      auto t=Clock::now();
      if(mode<3)c.forward_bytes(input,stage,w,OutputStores::Streaming);
      else if(mode<=4)c.forward_bytes(input,dest,w,mode==3?OutputStores::Streaming:OutputStores::Fresh);
      else if(mode==6){
        spin_scatter_cached((const B*)input.data(),scratch,id.adjoint.data(),id.scatterBytes.data(),id.groups);
        detail::certified22::forwardInnerFast(scratch,(B*)dest.data(),*id.certified22Plan,1,true,id.scratchBlocks());
      }
      else {
        detail::rs8::outerForwardFast((const B*)input.data(),scratch,plan,1);
        detail::certified22::forwardInnerFast(scratch,(B*)dest.data(),*plan.certified22Plan,1,true,plan.scratchBlocks());
      }
      auto b=Clock::now();
      if(mode==2)copyout(dest.data(),stage.data(),out);
      auto e=Clock::now();
      core+=ms(t,b);copy+=ms(b,e);
    }
    auto end=Clock::now();
    const char* names[]={"warm","inputs","copy","direct","fresh","split","routed"};
    printf("%zu %d %s %.6f %.6f %.6f\n",k,r,names[mode],core,copy,ms(start,end));fflush(stdout);
    if(r==0){
      for(size_t i=(mode<2?planes-1:0);i<planes;i++){
        auto src=a.subspan(mode==0?0:i*in,in);
        c.forward_bytes(src,checkbuf.bytes(),w,OutputStores::Streaming);
        check(!memcmp(checkbuf.bytes().data(),mode<2?stage.data():m.data()+out*i,out));
      }
    }
  };
  for(int r=0;r<=6;r++)for(int i=0;i<3;i++)run((r&1)?6-i:(i+4),r);
}
