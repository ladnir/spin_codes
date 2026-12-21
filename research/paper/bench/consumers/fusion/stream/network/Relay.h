#pragma once
// Paired benchmark only. One event loop forwards a TCP byte stream in each
// direction. Deadlines follow arrival at the relay, not recv() calls.
#include <utility>
#include <boost/asio.hpp>
#include <thread>
#include <array>
#include <memory>
#include <coroutine>
#include "coproto/Socket/Socket.h"

namespace link_test {
namespace io = boost::asio;
using TCP = io::ip::tcp;
using Error = boost::system::error_code;
using Clock = std::chrono::steady_clock;
using namespace coproto;

class Direction {
    struct Segment {
        std::array<unsigned char,8192> data;
        std::size_t bytes;
        Clock::time_point ready;
    };
    static constexpr std::size_t capacity=128;
    std::unique_ptr<Segment[]> queue{new Segment[capacity]};
    std::size_t head=0,tail=0;
    TCP::socket& src;
    TCP::socket& dst;
    io::steady_timer timer;
    Clock::duration delay;
    void receive() {
        src.async_read_some(io::buffer(queue[tail%capacity].data),[this](Error ec,std::size_t n) {
            if(ec) return;
            auto& s=queue[tail%capacity];
            s.bytes=n;
            s.ready=Clock::now()+delay;
            const bool idle=head==tail;
            ++tail;
            if(idle) dispatch();
            if(tail-head<capacity) receive();
        });
    }
    void dispatch() {
        const auto due=queue[head%capacity].ready;
        if(due<=Clock::now()) return forward();
        timer.expires_at(due);
        timer.async_wait([this](Error ec){if(!ec) forward();});
    }
    void forward() {
        auto& s=queue[head%capacity];
        io::async_write(dst,io::buffer(s.data.data(),s.bytes),[this](Error ec,std::size_t) {
            if(ec) return;
            const bool full=tail-head==capacity;
            ++head;
            if(full) receive();
            if(head<tail) dispatch();
        });
    }
public:
    Direction(TCP::socket& a,TCP::socket& b,Clock::duration d)
      :src(a),dst(b),timer(a.get_executor()),delay(d) {}
    void start(){receive();}
};

// coproto completes a referenced send on local TCP write completion. Neither
// that event nor flush() waits for a remote ACK in this loopback experiment.
struct Endpoint {
    TCP::socket* sock;
    struct Operation {
        TCP::socket* s;
        span<u8> data;
        bool writing;
        std::pair<error_code,u64> result{};
        bool await_ready() const noexcept {return false;}
        void await_suspend(std::coroutine_handle<> h) {
            io::post(s->get_executor(),[this,h]{
                auto cb=[this,h](Error ec,std::size_t n){
                    if(ec) result.first=code::ioError;
                    result.second=n;
                    h.resume();
                };
                auto b=io::buffer(data.data(),data.size());
                if(writing) io::async_write(*s,b,cb);
                else io::async_read(*s,b,cb);
            });
        }
        auto await_resume() const noexcept {return result;}
    };
    Operation send(span<u8> d,macoro::stop_token={}) {return {sock,d,true};}
    Operation recv(span<u8> d,macoro::stop_token={}) {return {sock,d,false};}
    void close(){io::post(sock->get_executor(),[p=sock]{Error ec;p->close(ec);});}
};

class Link {
    io::io_context loop;
    TCP::socket tx{loop}, left{loop}, right{loop}, rx{loop};
    Direction out,back;
    std::thread worker;
public:
    explicit Link(unsigned rttUs)
      :out(left,right,std::chrono::nanoseconds(500ull*rttUs)),
       back(right,left,std::chrono::nanoseconds(500ull*rttUs)) {
        TCP::acceptor accept(loop,{io::ip::address_v4::loopback(),0});
        tx.connect(accept.local_endpoint()); accept.accept(left);
        rx.connect(accept.local_endpoint()); accept.accept(right);
        for(auto p:{&tx,&left,&right,&rx}) p->set_option(TCP::no_delay(true));
        out.start(); back.start();
        worker=std::thread([this]{loop.run();});
    }
    ~Link(){loop.stop();worker.join();}
    auto sockets(){
        return std::array<Socket,2>{makeSocket(Endpoint{&tx}),makeSocket(Endpoint{&rx})};
    }
    // Synchronous echo on the endpoint sockets, before handing them to coproto.
    double ping() {
        std::array<unsigned char,64> a{},b{};
        a[1]=61;
        const auto t=Clock::now();
        io::write(tx,io::buffer(a));io::read(rx,io::buffer(b));
        if(a!=b) throw std::runtime_error("forward probe failed");
        b[2]=27;
        io::write(rx,io::buffer(b));io::read(tx,io::buffer(a));
        if(a!=b) throw std::runtime_error("return probe failed");
        return std::chrono::duration<double,std::milli>(Clock::now()-t).count();
    }
};
}

