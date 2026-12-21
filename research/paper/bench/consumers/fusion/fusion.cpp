// Isolated 2^20 stationary sender. Single-threaded timing harness, no transport.
#include "libOTe/Tools/Pprf/StationaryPprf.h"
#include <spin/PreparedEncoder.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <cstdlib>

using namespace osuCrypto;
using Clock=std::chrono::steady_clock;
constexpr size_t K=1<<20, trees=312, leaves=6720, pad=2*K-trees*leaves;
static_assert(pad==512 && leaves%64==0);
struct Job {
    block *seeds, *tile;
    std::array<block,trees> delta, msg;
    AES aes;
    size_t batch;
};
static Job* active;
extern "C" void __real_spin_reverse_banked(const void*,const u64*,size_t,void*,const u32*,u64);
extern "C" void bench_reverse_chunk(const void*,const u64*,size_t,void*,const u32*,void*,u64);
extern "C" void __wrap_spin_reverse_banked(const void* input,const u64* row,size_t n,void* scratch,const u32* route,u64 mask) {
    if (!active) { __real_spin_reverse_banked(input,row,n,scratch,route,mask);return; }
    if(n!=32768)std::abort();
    auto& job=*active;
    alignas(64) std::array<__m512i,6> state{};
    pprfVaes::YmmKey y(job.aes);
    pprfVaes::ZmmKey z(job.aes);
    size_t used=0;
    for (size_t end=trees;end;) {
        const auto start=end-std::min(end,job.batch);
        for (size_t j=end;j-- > start;) {
            const auto sum=pprf::stationaryTreeLeaves<false>(job.aes,y,z,job.seeds+j*leaves,job.tile+(j-start)*leaves,leaves);
            job.msg[j]=sum^job.delta[j];
        }
        size_t count=(end-start)*leaves;
        if(end==trees) {
            std::fill_n(job.tile+count,pad,ZeroBlock);
            count+=pad;
        }
        size_t left=count/64;
        while(left) {
            size_t region=63-used/512;
            size_t seg=std::min(left,512-used%512);
            bench_reverse_chunk(job.tile+(left-1)*64,row-used*9,seg,scratch,route-used*16,state.data(),(mask>>region)&1);
            left-=seg;
            used+=seg;
        }
        end=start;
    }
    if(used!=n)std::abort();
}
static void execute(spin::PreparedEncoder& enc, spin::PreparedEncoder::Workspace& work,Job& job,
                    block* out,size_t round,bool early) {
    const spin::CodeSeed seed{round*103+41,round*17+3};
    job.aes.setKey(mAesFixedKey.hashBlock(block(24152452152341234,213423421546325324)^block(round)));
    if (early) enc.setCodeSeed(seed);
    if(!job.batch){
        pprf::stationaryBlockLeafRefresh(job.aes,job.seeds,out,trees,leaves,
            [&](u64 j,block sum){job.msg[j]=sum^job.delta[j];},true);
        std::fill_n(out+trees*leaves,pad,ZeroBlock);
    }
    if(!early)enc.setCodeSeed(seed);
    active=job.batch ? &job : nullptr;
    enc.transpose_inplace<block>({out,2*K},work);
    active=nullptr;
}
int main(int argc,char** argv){
    if(argc!=4)return 2;
    const auto batch=std::strtoul(argv[1],nullptr,10);
    if(batch>trees)return 2;
    spin::PreparedEncoder enc({K,spin::Parameters::PacketRs8T64,5,6},{spin::SetupMode::BankedHeuristic});
    if(std::atoi(argv[2]))enc.setBankedScratchPolicy(spin::BankedScratchPolicy::Streaming);
    const bool early=std::atoi(argv[3]);
    auto w=enc.make_workspace();
    spin::Buffer seeds(K*32),tile((batch*leaves+pad)*16),out(K*32),ref(K*32);
    Job job{};
    job.seeds=reinterpret_cast<block*>(seeds.bytes().data());
    job.tile=reinterpret_cast<block*>(tile.bytes().data());
    PRNG prng(block(1234,4321));
    prng.get(job.seeds,trees*leaves);
    prng.get(job.delta.data(),trees);
    auto dst=reinterpret_cast<block*>(out.bytes().data()), expected=reinterpret_cast<block*>(ref.bytes().data());
    for(unsigned round=0;round<3;++round){
        job.batch=0;
        execute(enc,w,job,expected,round,false);
        auto sums=job.msg;
        job.batch=batch;
        execute(enc,w,job,dst,round,early);
        if(sums!=job.msg || std::memcmp(dst,expected,16*K)!=0)return 3;
    }
    for(unsigned round=3;round<59;++round){
        const auto start=Clock::now();
        execute(enc,w,job,dst,round,early);
        const auto stop=Clock::now();
        if(round>=8)std::printf("%.7f\n",std::chrono::duration<double,std::milli>(stop-start).count());
    }
    std::puts("verified");
}
