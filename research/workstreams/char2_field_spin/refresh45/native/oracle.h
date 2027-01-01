#pragma once
// Include after Rec. Dense reference only, outside the timed path.
#include <array>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <vector>

namespace refresh45_dense {
using Word = std::uint32_t;

struct Arithmetic {
    unsigned char product[256][256];
    unsigned char reciprocal[256]{};

    Arithmetic() {
        for (unsigned a=0; a<256; ++a) {
            for (unsigned b=0; b<256; ++b) {
                unsigned p=0;
                for (unsigned j=0; j<8; ++j)
                    if ((b>>j)&1) p^=a<<j;
                for (int j=14; j>=8; --j)
                    if ((p>>j)&1) p^=0x11bu<<(j-8);
                product[a][b]=static_cast<unsigned char>(p);
                if (p==1) reciprocal[a]=static_cast<unsigned char>(b);
            }
            if (a && !reciprocal[a]) throw std::logic_error("AES field inversion");
        }
        // The two Artin-Schreier polynomials require absolute trace one.
        Word t=0, v=0x20;
        for (int i=0; i<8; ++i) { t^=v; v=product[v][v]; }
        if (t!=1) throw std::logic_error("w trace");
        t=0; v=0x2000;
        for (int i=0; i<16; ++i) { t^=v; v=quad(v,v); }
        if (t!=1) throw std::logic_error("u trace");
    }

    Word quad(Word x, Word y) const {
        const Word a=x&255, b=x>>8, c=y&255, d=y>>8;
        const Word bd=product[b][d];
        return (product[a][c]^product[0x20][bd]) |
               (Word(product[a][d]^product[b][c]^bd)<<8);
    }
    Word field(Word x, Word y) const {
        const Word a=x&65535, b=x>>16, c=y&65535, d=y>>16;
        const Word bd=quad(b,d);
        return (quad(a,c)^quad(0x2000,bd)) | ((quad(a,d)^quad(b,c)^bd)<<16);
    }
    Word byte(Word a, Word x) const {
        return Word(product[a][x&255]) | (Word(product[a][(x>>8)&255])<<8) |
               (Word(product[a][(x>>16)&255])<<16) | (Word(product[a][x>>24])<<24);
    }
    Word lagrange(int n, int j, int at) const {
        Word numer=1, denom=1;
        for (int i=0; i<n; ++i) if (i!=j) {
            numer=product[numer][at^i];
            denom=product[denom][j^i];
        }
        return product[numer][reciprocal[denom]];
    }
    std::array<Word,128> evaluation(int x) const {
        std::array<Word,128> row{};
        row[0]=1;
        for (int bit=1; bit<128; bit*=2) {
            Word numer=1, denom=1;
            for (int a=0; a<bit; ++a) {
                numer=product[numer][x^a];
                denom=product[denom][bit^a];
            }
            const Word value=product[numer][reciprocal[denom]];
            for (int i=0; i<bit; ++i) row[i+bit]=product[row[i]][value];
        }
        return row;
    }
};

inline void check(int R, const Rec* in, const Rec* out, const Word* outer,
                  const std::uint16_t* route, const Word* d1, const Word* d2) {
    if (R<=0 || R>65536 || R%128) throw std::invalid_argument("oracle group count");
    static const Arithmetic f;
    Word roots[256]{};
    unsigned count[256]{};
    for (Word y=0; y<65536; ++y) {
        const Word x=f.quad(y,y)^y;
        if (x>=256) continue;
        if (!count[x]++) roots[x]=y;
        else if (y!=(roots[x]^1)) throw std::logic_error("outer root order");
    }
    Word A[4][2], H[64][64];
    for (int i=0; i<4; ++i)
        for (int j=0; j<2; ++j) A[i][j]=f.lagrange(2,j,i);
    for (int i=0; i<64; ++i)
        for (int j=0; j<64; ++j) H[i][j]=f.lagrange(64,j,64+i);

    std::vector<Rec> eval(2*R);
    std::vector<int> seen(R,-1);
    Rec state[64]{};
    for (int x=0; x<256; ++x) {
        if (count[x]!=2) throw std::logic_error("outer root count");
        const auto row=f.evaluation(x);
        for (int g=0; g<R; ++g) {
            Rec p[2]{};
            for (int side=0; side<2; ++side)
                for (int i=0; i<128; ++i)
                    for (int lane=0; lane<4; ++lane)
                        p[side].v[lane]^=f.byte(row[i],in[256*g+128*side+i].v[lane]);
            for (int side=0; side<2; ++side) {
                const Word key=outer[(2*x+side)*R+g];
                if (!key) throw std::logic_error("zero outer scalar");
                for (int lane=0; lane<4; ++lane) {
                    const Word y=roots[x]^Word(side);
                    eval[side*R+g].v[lane]=f.field(key,p[0].v[lane]^f.field(y,p[1].v[lane]));
                }
            }
        }
        for (int side=0; side<2; ++side) {
            const int region=2*x+side;
            for (int off=0; off<R; off+=128) {
                const int first=region*R+off;
                Rec feedback[64]{};
                for (int i=0; i<128; ++i) {
                    const int pos=first+i, g=route[pos];
                    if (g>=R || seen[g]==region) throw std::logic_error("route not a permutation");
                    seen[g]=region;
                    for (int lane=0; lane<4; ++lane) {
                        const Word X=eval[side*R+g].v[lane];
                        Word Y=X;
                        for (int j=0; j<2; ++j) {
                            const int k=2*(i/4)+j;
                            Y^=f.byte(A[i%4][j],state[k].v[lane]);
                            feedback[k].v[lane]^=f.byte(A[i%4][j],X);
                        }
                        if (out[pos].v[lane]!=Y)
                            throw std::runtime_error("oracle mismatch at record "+std::to_string(pos)+
                                " lane "+std::to_string(lane)+" expected "+std::to_string(Y)+
                                " got "+std::to_string(out[pos].v[lane]));
                    }
                }
                for (int i=0; i<64; ++i) {
                    if (!d1[first/2+i] || !d2[first/2+i])
                        throw std::logic_error("zero refresh scalar");
                    for (int lane=0; lane<4; ++lane)
                        feedback[i].v[lane]=f.field(d1[first/2+i],feedback[i].v[lane]^state[i].v[lane]);
                }
                for (int i=0; i<64; ++i) {
                    for (int lane=0; lane<4; ++lane) {
                        Word mixed=0;
                        for (int j=0; j<64; ++j) mixed^=f.byte(H[i][j],feedback[j].v[lane]);
                        state[i].v[lane]=f.field(d2[first/2+i],mixed);
                    }
                }
            }
        }
    }
}
} // namespace refresh45_dense

inline void oracle(int R, const Rec* in, const Rec* out, const std::uint32_t* outer,
                   const std::uint16_t* route, const std::uint32_t* d1, const std::uint32_t* d2) {
    refresh45_dense::check(R,in,out,outer,route,d1,d2);
}
