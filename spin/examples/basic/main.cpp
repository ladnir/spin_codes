#include <spin/Code.h>
#include <algorithm>
#include <iostream>

int main() {
    spin::Code code({.message_size = 1u << 18, .route_seed = 17, .inner_seed = 41});
    auto work = code.make_workspace();
    spin::Buffer message(code.message_size() * 16);
    auto encoded = code.make_buffer();

    // Set one bit in the first 128-bit record. Both buffers start at zero.
    message.bytes()[0] = std::byte{1};
    code.forward_bytes(message.bytes(), encoded.bytes(), work);
    const auto weight = std::ranges::count(encoded.bytes(), std::byte{1});
    std::cout << weight << " of " << code.code_size() << " records have the bit set\n";

    // Transpose applies the matrix in the other direction. For this input
    // its first bit is the parity of the encoded column.
    code.transpose_inplace_bytes(encoded.bytes(), work);
    return encoded.bytes()[0] == static_cast<std::byte>(weight % 2) ? 0 : 1;
}
