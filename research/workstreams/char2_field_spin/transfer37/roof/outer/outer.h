// One call transforms four groups. Item indices and strides count 16-byte records.
using Prefix=void(const void*,void*,const u64*);
using Mix=void(const void*,void*,size_t,const uint8_t*,unsigned,const void*);
using Inner=void(const void*,void*,const uint16_t*,const void*,size_t,const void*);
template<int id> struct Kernel;
#define KERNEL(i,lo,hi,ma,mb,scan,T,D,W,P,R,F) \
    extern "C" Prefix lo,hi; extern "C" Mix ma,mb; extern "C" Inner scan; \
    template<>struct Kernel<i>{ \
        static constexpr auto a=&lo,b=&hi; static constexpr auto inner=&scan; \
        static constexpr auto left=&ma,right=&mb; \
        static constexpr int tile=T,pad=D,width=W,pitch=P,reverse=R,ahead=F; \
    };
#include "map.inc"
template<Prefix* fft,Mix* mix,int side,int width,int pitch>
HD35_NOINLINE static void group(const B* src,B* dst,size_t stride,const uint8_t* key,const void* hint){
    alignas(64) V x[width*pitch];
    #pragma GCC unroll 8
    for(int j=0;j<width;++j)fft(src+j*512,x+j*pitch,mats);
    mix(x,dst,stride*16,key+side*1152,side*32,hint);
}
template<Prefix* left,Prefix* right,Mix* ma,Mix* mb,int tile,int width,int pitch,int rev,int ahead>
HD35_NOINLINE static void outerAsm(const P& p,const B* input,B* tmp){
    for(size_t i=0;i<p.rows;i+=tile){
        for(size_t j=0;j<tile;j+=4*width){
            size_t g=i+j;
            const void* q=nullptr;
            if constexpr(ahead>0)q=input+128*((g+4*ahead)&(p.rows-1));
            if constexpr(ahead<0)q=p.preparedBefore.data()+((g-4*ahead)&(p.rows-1))*hd::beforeRegions<4>;
            group<left,ma,0,width,pitch>(input+128*g,tmp+g,p.stride,p.preparedBefore.data()+g*hd::beforeRegions<4>,q);
        }
        for(size_t j=0;j<tile;j+=4*width){
            size_t g=i+(rev?tile-4*width-j:j);
            group<right,mb,1,width,pitch>(input+128*g,tmp+128*p.stride+g,p.stride,p.preparedBefore.data()+g*hd::beforeRegions<4>,nullptr);
        }
    }
    for(int r=0;r<256;r++)_mm512_store_si512(tmp+r*p.stride+p.rows,_mm512_setzero_si512());
    _mm_sfence();
}
