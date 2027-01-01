from hints import *
def train(level,dist,steps,stream):
    p,s=tweak(16,0,0,1)
    if stream:
        # All 16 lines of each parity in increasing order. Move GF products after reads.
        a=p.index('    readz 14')
        b=p.index(r'    .if \off',a)
        c=p.index('    readz 6',b)
        d=p.index(r'    .if \off',c)
        p=p[:a]+''.join(f'    readz {i}\n' for i in range(16))+p[b:c]+p[d:]
    if steps:
        p=p.replace('    mov eax,8',burst('rdi',128,dist,level,steps)+'    mov eax,8')
    return p,s
if __name__=='__main__':
    p,s=train(*map(int,sys.argv[1:]))
    Path('varp.S').write_text(p)
    Path('vars.S').write_text(s)
