#pragma once
#include "packed16.h"
#include "oracle.h"
namespace raw {
using refresh45_dense::Word;
using refresh45_dense::Arithmetic;
// Multiplication by a subfield element acts independently on both halves
// of each oracle word. This reference does no FFTs or key packing.
inline void check(int R, const Rec* in, const Rec* out, const Word* outer,
                  const std::uint16_t* route, const Word* d1, const Word* d2) {
    if (R<=0 || R>65536 || R%W) throw std::invalid_argument("oracle group count");
    static const Arithmetic f;
    Word roots[256]{};
    unsigned count[256]{};
    for (Word y=0; y<65536; ++y) {
        const Word x=f.quad(y,y)^y;
        if (x>=256) continue;
        if (!count[x]++) roots[x]=y;
        else if (y!=(roots[x]^1)) throw std::logic_error("outer root order");
    }
    Word A[4][2], H[S][S];
    for (int i=0; i<4; ++i)
        for (int j=0; j<2; ++j) A[i][j]=f.lagrange(2,j,i);
    for (int i=0; i<S; ++i)
        for (int j=0; j<S; ++j) H[i][j]=f.lagrange(S,j,S+i);

    std::vector<Rec> eval(2*R);
    std::vector<int> seen(R,-1);
    Rec state[S]{};
    for (int x=0; x<256; ++x) {
        if (count[x]!=2) throw std::logic_error("outer root count");
        const auto row=f.evaluation(x);
        for (int g=0; g<R; ++g) {
            Rec p[2]{};
            for (int side=0; side<O/256; ++side)
                for (int i=0; i<128; ++i)
                    for (int lane=0; lane<4; ++lane)
                        p[side].v[lane]^=f.byte(row[i],in[O/2*g+128*side+i].v[lane]);
            for (int side=0; side<O/256; ++side) {
                const Word key=outer[((O/256)*x+side)*R+g];
                if (!key) throw std::logic_error("zero outer scalar");
                for (int lane=0; lane<4; ++lane) {
                    const Word y=O==512?(roots[x]^Word(side)):0;
                    eval[side*R+g].v[lane]=f.field(key,p[0].v[lane]^f.field(y,p[1].v[lane]));
                }
            }
        }
        for (int side=0; side<O/256; ++side) {
            const int region=(O/256)*x+side;
            for (int off=0; off<R; off+=W) {
                const int first=region*R+off;
                Rec feedback[S]{};
                for (int i=0; i<W; ++i) {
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
                for (int i=0; i<S; ++i) {
                    if (!d1[first/2+i] || !d2[first/2+i])
                        throw std::logic_error("zero refresh scalar");
                    for (int lane=0; lane<4; ++lane)
                        feedback[i].v[lane]=f.field(d1[first/2+i],feedback[i].v[lane]^state[i].v[lane]);
                }
                for (int i=0; i<S; ++i) {
                    for (int lane=0; lane<4; ++lane) {
                        Word mixed=0;
                        for (int j=0; j<S; ++j) mixed^=f.byte(H[i][j],feedback[j].v[lane]);
                        state[i].v[lane]=f.field(d2[first/2+i],mixed);
                    }
                }
            }
        }
    }
}
}
