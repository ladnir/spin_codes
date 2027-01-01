"""A constructive ALU scheduling bound for one high-coset parity in prefix.S.

Issue at most two ZMM operations, at most one GF, per cycle. A GF issued at
t is available at t+3 and a XOR/TERN at t+1. All 16 data inputs start live,
all 16 outputs stay live through completion, and coefficients are free to
access. Count data registers at issue, releasing each operand at last use.
This model has no memory, broadcast, front-end, or loop costs.
"""
from collections import Counter
from dataclasses import dataclass
from math import ceil


@dataclass(frozen=True)
class Op:
    src: tuple
    coeff: int = 0

    @property
    def latency(self):
        return 3 if self.coeff else 1

    @property
    def name(self):
        if self.coeff:
            return f"GF({self.coeff})"
        return "XOR" if len(self.src) == 2 else "TERN"


def circuit():
    """SSA. A pending high consists of two terms until the child's low."""
    ops = {}
    values = [(i,) for i in range(16)]

    def emit(args, coeff=0):
        key = len(ops) + 16
        ops[key] = Op(args, coeff)
        return key

    for stride, coeffs in ((8, (83,)), (4, (200, 197)), (2, (82, 68, 53, 35)),
                           (1, (235, 237, 247, 241, 147, 149, 143, 137))):
        for node, coeff in enumerate(coeffs):
            for j in range(stride):
                i = node * 2 * stride + j
                high, = values[i + stride]
                product = emit((high,), coeff)
                low = emit(values[i] + (product,))
                values[i] = (low,)
                if j < stride // 2:
                    values[i + stride] = high, low
                else:
                    values[i + stride] = (emit((high, low)),)
    return ops, tuple(v for v, in values)


def schedule(ops, tie=None):
    # Critical height includes operation latency. Break ties by SSA number.
    children = {k: [] for k in ops}
    for k, op in ops.items():
        for v in op.src:
            if v in ops:
                children[v].append(k)
    height = {}
    for k in reversed(ops):
        height[k] = ops[k].latency + max((height[j] for j in children[k]), default=0)
    priority = sorted(ops, key=lambda k: (-height[k], tie[k] if tie else k))
    ready = dict.fromkeys(range(16), 0)
    slots = []
    while priority:
        t = len(slots)
        chosen = []
        gf = False
        for k in priority:
            if gf and ops[k].coeff:
                continue
            if all(ready.get(v, t+1) <= t for v in ops[k].src):
                chosen.append(k)
                gf |= bool(ops[k].coeff)
                if len(chosen) == 2:
                    break
        slots.append(chosen)
        for k in chosen:
            ready[k] = t + ops[k].latency
            priority.remove(k)
    return slots, max(height.values())


def verify(ops, outputs, slots, emit=None):
    """Independent replay, including a concrete destructive ternary allocation."""
    use = Counter(v for op in ops.values() for v in op.src)
    use.update(outputs)
    reg = {i: i for i in range(16)}
    ready = dict.fromkeys(reg, 0)
    peak = len(reg)
    lines = []
    for t, pair in enumerate(slots):
        assert len(pair) <= 2 and sum(bool(ops[k].coeff) for k in pair) <= 1
        rendered = []
        for k in pair:
            op = ops[k]
            assert k not in ready and all(ready[v] <= t for v in op.src)
            src = [reg[v] for v in op.src]
            for v in op.src:
                use[v] -= 1
                if not use[v]:
                    del reg[v]
            if len(src) == 3:
                # VPTERNLOGD 0x96 is symmetric. Make a dying input the destination.
                dst = next(r for r in src if r not in reg.values())
                src.remove(dst)
                src.insert(0, dst)
            else:
                dst = next(i for i in range(len(reg)+1) if i not in reg.values())
            reg[k] = dst
            ready[k] = t + op.latency
            if emit is not None:emit(t,op,dst,src)
            peak = max(peak, len(reg))
            assert len(reg) == len(set(reg.values()))
            rendered.append(f"z{dst}={op.name} " + ",".join(f"z{r}" for r in src))
        lines.append(f"{t:2} {len(reg):2}  " + "  ".join(f"{x:<23}" for x in rendered))
    assert set(reg) == set(outputs) and set(ready) == set(range(16)) | set(ops)
    return max(ready.values()), peak, lines, [reg[v] for v in outputs]


def main():
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    ops, outputs = circuit()
    slots, critical = schedule(ops)
    cycles, peak, lines, result = verify(ops, outputs, slots)
    gf = sum(bool(op.coeff) for op in ops.values())
    # No logical node has only input predecessors. During t=0,1,2 only
    # GF operations can issue, leaving at least three empty issue slots.
    assert all(op.coeff or any(v in ops for v in op.src) for op in ops.values())
    bound = max(critical, gf, ceil((len(ops) + 3) / 2))
    print(f"GF={gf} logic={len(ops)-gf} critical={critical} lower={bound} witness={cycles}")
    print(f"data_peak={peak} plus_7_pinned={peak+7} plus_all_15={peak+15}")
    print(" t  R  issue (R = live after cycle, z = ZMM index)")
    print("\n".join(lines))
    print("output registers in parity order", *result)


if __name__ == "__main__":
    main()
