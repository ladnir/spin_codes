#!/usr/bin/env python3
"""Check an x86-64 SPIN archive or benchmark built without AVX-512 (GNU objdump)."""
import argparse
import re
import subprocess


def check(binary):
    # Checking only ZMM register names would miss EVEX.128/256 instructions.
    disasm = subprocess.check_output(['objdump', '-d', '-w', binary], text=True)
    count = 0
    for line in disasm.splitlines():
        inst = re.match(r'\s*[0-9a-f]+:\s+([0-9a-f]{2})\s+', line)
        if not inst:
            continue
        if inst[1] == '62' or re.search(r'%(?:zmm\d+|k[0-7])\b|\(bad\)', line):
            raise SystemExit(f'{binary}: unexpected or undecodable instruction\n{line}')
        if 'vgf2p8' in line:
            if inst[1] != 'c4':
                raise SystemExit(f'{binary}: expected VEX GFNI\n{line}')
            if '%ymm' in line:
                count += 1
    if not count:
        raise SystemExit(f'{binary}: no 256-bit GFNI instructions found')
    print(f'{binary}: {count} VEX.256 GFNI instructions, no EVEX')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', nargs='+')
    for path in parser.parse_args().binary:
        check(path)
