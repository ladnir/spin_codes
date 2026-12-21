#include "Relay.h"
#include "libOTe/Tools/Spin/SpinBinary.h"
#include "libOTe/Triple/SilentOtTriple/SilentOtTriple.h"
#include "macoro/thread_pool.h"
#include "macoro/when_all.h"
#include "macoro/sync_wait.h"
#include <sched.h>
#include <chrono>
#include <iostream>
using namespace osuCrypto;
using namespace osuCrypto::spin_ot;
using Clock=std::chrono::steady_clock;
namespace osuCrypto {
void compressRecver(span<block>,span<block>,span<block>,span<block>);
void compressSender(block,span<block>,span<block>,span<block>,span<block>);
}
#define require(v) do { if(!(v)) throw std::runtime_error("binary check "+std::to_string(__LINE__)); } while(false)
static void pin(int cpu) {
    cpu_set_t mask; CPU_ZERO(&mask); CPU_SET(cpu,&mask);
    require(sched_setaffinity(0,sizeof(mask),&mask)==0 && sched_getcpu()==cpu);
}
struct Shares {
    std::vector<block> a,b,c;
    Shares(u64 n,bool triple):a(n),b(triple?n:0),c(n){}
    BinaryOutput out(){return {a,b,c};}
};
template<bool S,bool T>
void reference(PRNG& rng) {
    const u64 n=127, k=n*(T?256:128);
    Shares got(n,T),want(n,T);
    std::vector<block> input(k);
    rng.get(input.data(),k);
    const block delta=rng.get();
    spin_ot::detail::BinaryHash<S,T> hash{got.out(),delta};
    for(u64 p=0;p<k;p+=3968) hash(p,{input.data()+p,std::min<u64>(k-p,3968)});
    if constexpr(S) compressSender(delta,input,want.c,want.a,want.b);
    else compressRecver(input,want.c,want.a,want.b);
    require(got.a==want.a && got.b==want.b && got.c==want.c);
}
template<bool T>
void run(SdNoiseDistribution noise,u64 k,u64 rounds,unsigned rtt,bool uneven) {
    using Tx=BinarySession<true,T>;
    using Rx=BinarySession<false,T>;
    const auto n=k/(T?2:1)-(uneven?17:0);
    Shares x(divCeil(n,128),T),y(divCeil(n,128),T);
    PRNG ps(block(5,17)),pr(block(93,411));
    macoro::thread_pool txPool,rxPool;
    auto wt=txPool.make_work(),wr=rxPool.make_work();
    pin(15);txPool.create_thread();
    pin(7);rxPool.create_thread();
    pin(4);link_test::Link relay(rtt);pin(15);
    std::cout<<"ping "<<relay.ping()<<std::endl;
    auto pair=relay.sockets();
    pair[0].setExecutor(txPool);
    pair[1].setExecutor(rxPool);
    std::unique_ptr<Tx> tx;
    std::unique_ptr<Rx> rx;
    auto send=[&]()->macoro::task<> {
        co_await txPool.schedule();
        if(!tx) tx=std::make_unique<Tx>(n,noise);
        co_await tx->expand(x.out(),ps,pair[0]);
        co_await pair[0].flush();
        require(sched_getcpu()==15);
    };
    auto receive=[&]()->macoro::task<> {
        co_await rxPool.schedule();
        if(!rx) rx=std::make_unique<Rx>(n,noise);
        co_await rx->expand(y.out(),pr,pair[1]);
        co_await pair[1].flush();
        require(sched_getcpu()==7);
    };
    for(u64 round=0;round<rounds;++round) {
        const auto before=pair[0].bytesSent()+pair[1].bytesSent();
        const auto begin=Clock::now();
        auto joined=macoro::sync_wait(macoro::when_all_ready(send(),receive()));
        const auto end=Clock::now();
        std::get<0>(joined).result();std::get<1>(joined).result();
        const auto bytes=pair[0].bytesSent()+pair[1].bytesSent()-before;
        for(u64 i=0;i<x.a.size();++i) {
            block expected;
            if constexpr(T) expected=(x.a[i]^y.a[i])&(x.b[i]^y.b[i]);
            else expected=x.a[i]&y.a[i];
            if(expected!=(x.c[i]^y.c[i])) throw std::runtime_error("share mismatch");
        }
        auto next=tx->baseCount(),other=rx->baseCount();
        require(noise==SdNoiseDistribution::Regular ? (next.mBaseOtCount && !next.mBaseVoleCount)
                                          : (!next.mBaseOtCount && next.mBaseVoleCount));
        require(next.mBaseOtCount==other.mBaseOtCount && next.mBaseVoleCount==other.mBaseVoleCount);
        std::cout<<"batch "<<round<<" "<<std::chrono::duration<double,std::milli>(end-begin).count()
                 <<" "<<bytes<<" "<<next.mBaseOtCount<<" "<<next.mBaseVoleCount<<std::endl;
    }
    std::cout<<"verified"<<std::endl;
}
int main(int argc,char** argv) {
    if(argc==1) {
        PRNG rng(block(445,51));
        for(int i=0;i<8;++i) {
            reference<true,true>(rng);reference<false,true>(rng);
            reference<true,false>(rng);reference<false,false>(rng);
        }
        static_assert(std::is_constructible_v<TripleSender,u64>);
        static_assert(!std::is_constructible_v<TripleSender,u64,SdNoiseDistribution,Schedule>);
        TripleSender session(262144,SdNoiseDistribution::Stationary);
        Shares shares(2048,true);
        auto sockets=cp::LocalAsyncSocket::makePair();
        for(auto invalid:{BinaryOutput{shares.a,{},shares.c},BinaryOutput{shares.a,shares.b,shares.a}}) {
            bool rejected=false;
            try { macoro::sync_wait(session.expand(invalid,rng,sockets[0])); }
            catch(const std::invalid_argument&) { rejected=true; }
            require(rejected && session.baseCount().mBaseOtCount);
        }
        std::cout<<"legacy reference matched"<<std::endl;
        return 0;
    }
    require(argc==7);
    const auto k=std::stoull(argv[1]);
    require(k%256==0);
    const std::string noise(argv[2]);
    require(noise=="regular" || noise=="stationary");
    auto mode=noise=="regular"?SdNoiseDistribution::Regular:SdNoiseDistribution::Stationary;
    (std::stoi(argv[3])?run<true>:run<false>)(mode,k,std::stoull(argv[4]),std::stoul(argv[5]),std::stoi(argv[6]));
}
