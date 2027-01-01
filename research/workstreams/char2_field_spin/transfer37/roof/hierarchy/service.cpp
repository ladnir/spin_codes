// Used through service.sh with the shared band.cpp prelude.
// At every size the destination is a fresh 32 MiB stream per stage.
template<auto fn,int lines>
void span(const char* name,char* s,char* d,size_t rounds,int g){
    measure(name,rounds*lines*64,Mi,g,11,[&]{
        for(size_t j=0;j<8192;j+=rounds)fn(s,d+j*4096,rounds);
    });
}
int main(){
    auto s=mem(132*Mi),d=mem(132*Mi),out=mem(36*Mi);
    for(int g:{0,1,2,5}){
        for(size_t rounds:{4,64,2048,8192}){
            span<outplain,41>("readO",s,d,rounds,g);
            span<inplain,74>("readI",s,out,rounds,g);
        }
        stream<outplain,inplain>("plain",s,d,out,g);
        stream<outburst,inburst>("burst",s,d,out,g);
        stream<outh4,inh4>("h4",s,d,out,g);
    }
    std::free(s);std::free(d);std::free(out);
}
