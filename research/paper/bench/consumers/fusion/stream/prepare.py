"""Make an isolated copy of the pinned benchmark sources. Run from epoch/."""
from pathlib import Path
import shutil

def edit(path, original, replacement):
    p = Path(path)
    text = p.read_text()
    assert text.count(original) == 1, (p, original)
    p.write_text(text.replace(original, replacement))

if __name__ == '__main__':
    for name in ['spin', 'low']:
        shutil.copytree('../'+name, name, symlinks=True)
    decl = '    void setBankedScratchPolicy(BankedScratchPolicy);'
    edit('spin/include/spin/PreparedEncoder.h', decl, decl+'''
    // Benchmark only. Both methods use the existing workspace and live plan.
    struct ReverseView {
        void* scratch;
        const std::uint64_t* rows;
        const std::uint32_t* routes;
        std::uint64_t mask;
        std::size_t epochs;
    };
    ReverseView reverseView(Workspace&) const;
    void finishReverse(void* output,Workspace&) const;''')
    with open('spin/src/PreparedEncoder.cpp','a') as out:
        out.write('''
namespace spin {
PreparedEncoder::ReverseView PreparedEncoder::reverseView(Workspace& w) const {
    if(!state_ || !state_->turbo || !w.scratch_ || w.scratch_->owner!=state_ ||
       w.scratch_->width!=Width::Bits128 || state_->turbo->kernel!=Backend::Avx512)
        throw std::invalid_argument("expected banked AVX-512 workspace");
    auto& plan=*state_->turbo->live.certified22Plan;
    if(!plan.bankedStores) throw std::invalid_argument("outside banked dispatch");
    return {w.scratch_->turbo->bytes().data(),plan.updates.data(),plan.routeBytes.data(),
            plan.cachedRegions,plan.n/64};
}
void PreparedEncoder::finishReverse(void* out,Workspace& w) const {
    auto v=reverseView(w);
    detail::rs8::outerFast(static_cast<const detail::rs8::Block*>(v.scratch),
        static_cast<detail::rs8::Block*>(out),state_->turbo->live);
}
}
''')
    h='low/libOTe/Tools/Spin/SpinCode.h'
    marker='    void transpose(span<block> x) {'
    edit(h,marker,'''    auto reverseView() { return encoder().reverseView(mBlocks); }
    void finishReverse(block* out) { encoder().finishReverse(out,mBlocks); }
'''+marker)
    # Request the streamed kernel's seed prefetch with ordinary cached stores.
    p='low/libOTe/Tools/Pprf/StationaryPprf.h'
    a='template<bool NT = false, bool ClearLow = false>'
    edit(p,a,a[:-1]+', bool Ahead = false>')
    edit(p,'if constexpr (NT) {\n                    constexpr u64 ahead', 'if constexpr (NT || Ahead) {\n                    constexpr u64 ahead')
    # Only the input pointer advances. Row and route pointers run backward.
    s=Path('../resident.S').read_text()
    assert s.count('sub rdi, 1024')==2
    Path('advance.S').write_text(s.replace('sub rdi, 1024','add rdi, 1024')
        .replace('bench_reverse_chunk','bench_reverse_forward_input'))

