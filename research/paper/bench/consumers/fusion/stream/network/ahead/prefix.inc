    // Consume contiguous prefix epochs. Move the final partial epoch to the
    // start of the reusable tile buffer only once, when switching schedules.
    OC_NOINLINE void commitPrefix(span<block> buf,size_t first,size_t end,
                                  bool last,size_t padding) {
        if(padding) std::fill_n(buf.data()+end,padding,ZeroBlock);
        const size_t begin=first/64;
        const size_t stop=(end+padding)/64;
        sink.consume(buf.data()+64*begin,stop-begin);
        if(last) {
            used=(end+padding)%64;
            if(used) std::memmove(buf.data(),buf.data()+stop*64,used*sizeof(block));
        }
    }
