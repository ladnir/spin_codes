#include "trial.inc"
#include "rotated.h"
using namespace raw;

// Isolate the effect of associativity. Count only scratch data and
// replay logical route order. One cache line contains four records.
struct Cache {
    int lines[64][8];
    long hits=0;
    Cache(){memset(lines,-1,sizeof lines);}
    void access(int id){
        int *a=lines[id%64];
        for(int j=0;j<8;j++){
            std::swap(a[j],id);
            if(id==a[0]){++hits;return;}
        }
    }
};
int main(){
    for(int seed:{113,271,577}){
        Fast f(4096,seed);
        Buf<uint16_t> idx(f.N);
        Rotated16 g(f.t,f.outer.p,f.d1.p,f.d2.p,f.route.p,f.a.p,f.b.p,idx.p);
        Cache old,now,full;
        for(int r=0;r<512;r++){
            int base=r/8*8192;
            int sets[64]{},visits[4096]{};
            for(int j=0;j<4096;j++){
                int i=4096*r+j,p=f.route.p[i];
                int col=p/4;
                int slot=(r+3*(col/128))%8;
                if(idx.p[i]!=col*64+8*slot+2*(p%4))return 1;
                ++sets[(8*col+slot)%64];
                if(++visits[p]!=1)return 2;
                old.access(base+8*col+r%8);
                now.access(base+8*col+slot);
                full.access(1024*r+col);
            }
            for(int n:sets)if(n!=64)return 3;
        }
        printf("%d %d %ld %ld %ld\n",seed,f.N,old.hits,now.hits,full.hits);
    }
}
