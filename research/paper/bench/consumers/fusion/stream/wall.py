from prepare import edit
from pathlib import Path
p='low/frontend/SpinOtBench.cpp'
edit(p,'#include "Stream.h"', '#include "Stream.h"\n#include "macoro/thread_pool.h"')
a='    std::vector<std::array<double,4>> raw;'
edit(p,a,Path("wall.inc").read_text()+a)

