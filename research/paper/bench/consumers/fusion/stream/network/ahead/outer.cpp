// Build against the isolated experimental copy of PreparedEncoder.cpp.
#include "PreparedEncoder.cpp"
namespace spin {
extern "C" void spin_transpose_outer_cached(const detail::rs8::Block*,
    detail::rs8::Block*,const std::array<std::uint8_t,9>*,std::size_t);
void PreparedEncoder::outputTile(ReverseView v,void* out,std::size_t first,std::size_t count) const {
    const auto& plan=state_->turbo->live;
    if((first|count)%128 || first>plan.k || count>plan.k-first)
        throw std::invalid_argument("partial outer group");
    const auto g=first/128;
    spin_transpose_outer_cached(static_cast<const detail::rs8::Block*>(v.scratch)+detail::rs8::groupStride*g,
        static_cast<detail::rs8::Block*>(out),plan.field.data()+8*g,count/128);
}
}
