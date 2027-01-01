using Produce=void(const B*,B*,const uint8_t*,const u64*,V*);
#include "decl.h"
template<int id> HD35_NOINLINE void feed(const P& p,const B* in,B* tmp){
    alignas(64) V local[PlanAsm<id>::bytes/64];
    PlanAsm<id>::fn(in,tmp,p.preparedBefore.data(),mats,local);
    for(int r=0;r<256;r++)_mm512_store_si512(tmp+r*p.stride+p.rows,_mm512_setzero_si512());
    _mm_sfence();
}
