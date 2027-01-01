"""Paired-column schedules with an adjustable key expansion window."""
from generate import mix, store, variants, bind
from pathlib import Path
def window(width,early,late):
    head=mix[:mix.index('    vbroadcasti32x4 zmm18, [rcx]')]
    tail=mix[mix.index('    lea r10, [rsi+rdx*4]'):]
    text=[]
    def pair(op,d,a,b):
        for i in (0,9):
            text.append(f'{op} zmm{d+i},zmm{a+i},zmm{b+i}')
    def load(j):
        op='vpbroadcastd' if j==8 else 'vbroadcasti32x4'
        for i in range(2):text.append(f'{op} zmm{18+i},[rcx+{36*i+4*j}]')
    if early:load(0)
    for i in range(4):text.append(f'vgf2p8mulb zmm{i},zmm{i+9},zmm27')
    for i in range(4):text.append(f'vpxord zmm{i},zmm{i},[rdi+{2048*i}]')
    if not early:load(0)
    for i in range(4):text.append(f'vpxord zmm{i+9},zmm{i+9},zmm{i}')
    pair('vpxord',4,0,2)
    pair('vpxord',5,1,3)
    pair('vpxord',6,4,5)
    if not late:
        pair('vpxord',7,0,1)
        pair('vpxord',8,2,3)
    def expand(j):
        if j in [4,8]:load(j)
        reg=20+2*(j%width)
        text.append(f'expand2 zmm{reg},zmm{reg+1},zmm18,zmm19,zmm{28+j%4}')
    for j in range(width):expand(j)
    for j,d in enumerate([6,5,4,7,1,0,8,3,2]):
        reg=20+2*(j%width)
        if late and j==1:pair('vpxord',7,0,1)
        if late and j==4:pair('vpxord',8,2,3)
        text.append(f'mul2 zmm{d},zmm{d+9},zmm{reg},zmm{reg+1}')
        if j+width<9:expand(j+width)
        if j==3:pair('vpxord',5,5,6)
        if j==5:pair('vpxord',4,4,6)
    return head+'\n'.join(text)+'\n'+tail

cases=[(i,e,l) for e,l in [(False,False),(True,True)] for i in range(1,5)]
for j,params in enumerate(cases,4):
    store(f'm{j}',window(*params).replace('mixAsm',f'm{j}'))
bind(variants[:24]+[(3,m,19) for m in range(12)])
Path('pressure_win.py').write_text(Path('pressure.py').read_text().replace("range(1,21 if Path('combine.in').exists() else 15)","[*range(1,15),19]").replace('range(1,4)','range(1,12)'))
