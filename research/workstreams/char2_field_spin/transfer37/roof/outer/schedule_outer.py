"""Production strides, measured in extra 64-byte cache lines per scratch row."""
def configure(add,suite):
    if suite=='tune':
        add()
        add(pad=62)
        add(tile=4,pad=62)
        add('input1','nt',pad=62,ahead=2)
        for a in (2,1,3):add('input1','nt',tile=4,pad=62,ahead=a)
        add('input1','nt',pad=1,ahead=2)
        add(tile=4)
        for d in (1,2,6,10,14,18,22,30,38,46,54,66,94):
            add('input1','nt',tile=4,pad=d,ahead=2)
        for m in ('input0','input2','inputN','middle','late','pairs','combined'):
            add(m,'nt',tile=4,pad=62,ahead=2)
        for d in (1,22,62):
            add('wb',tile=4,pad=d)
            add('cache1','wb',tile=4,pad=d,ahead=2)
        add('input1','nt',tile=4,pad=62,ahead=2)
        return
    if suite=='lead':
        add()
        add(pad=62)
        for d in (1,2,6,10,14,18,22,26,30,34,38,42,46,50,54,58,62,66,78,94,126,130):
            add('input1','nt',pad=d,ahead=2)
        for t in (4,8,16,64):
            for a in (1,2,3):add('input1','nt',tile=t,pad=62,ahead=a)
        return
    if suite=='issue':
        add()
        for d in (22,62):
            for t in (4,8,16,32,64):add(tile=t,pad=d)
        for mode in ('early','natural','reverse','zigzag','rotate','early2','double','quad','earlyDouble'):
            add(mode,pad=62)
        for mode in ('input0','input1','half1','key0','key1'):
            for a in (1,2,4):
                add(mode,'nt',pad=62,ahead=-a if mode.startswith('key') else a)
        add(pad=62)
        return
    assert suite=='stride'
    for d in (1,2,4,6,8,10,12,14,16,18,22,24,28,30,32,34,36,40,48,56,60,62,64,66,68,72,80,96,126,128,130,192,256):
        add(pad=d)
    for d in (2,64,1):add(pad=d)

def variant(text,mode):
    if mode=='cache1':return variant(text,'input1').replace('vmovntdq','vmovdqa64')
    if mode=='inputN':return variant(text,'input1').replace('prefetcht1','prefetchnta')
    if mode in ('middle','late','pairs','combined'):
        base=variant(text,'input1')
        if mode=='combined':
            # First 1,024 B of the second coset's keys in this same block.
            return base.replace('    add r11,512','    prefetcht0 [rcx+1152]\n    add r11,512')
        hints=[l for l in base.splitlines(True) if l.startswith('    prefetcht1')]
        assert len(hints)==8
        base=base.replace(''.join(hints)+'    add r11,512\n','')
        pivots={'middle':['    mul2 zmm6,'],'late':['    vmovntdq [rsi],'],
                'pairs':['    vpbroadcastb zmm27','    vpxord zmm4,  zmm0','    mul2 zmm6,','    vmovntdq [rsi],']}[mode]
        step=8//len(pivots)
        for j,pivot in enumerate(pivots):
            s=''.join(hints[j*step:(j+1)*step])
            if j+1==len(pivots):s+='    add r11,512\n'
            assert base.count(pivot)==1
            base=base.replace(pivot,s+pivot)
        return base
    if mode.startswith(('input','half','key')):
        # Mixer 0 alone receives the next group's input or packed keys.
        # Exactly 16 iterations. Each key slice contains 36 lines.
        text=text.replace('    lea r9,','    mov r11,r9\n    lea r9,')
        step=128 if mode.startswith('key') else 512
        freq=128 if mode.startswith('half') else 64
        hints=''.join(f'    prefetcht{mode[-1]} [r11+{j}]\n' for j in range(0,step,freq))
        return text.replace('    vpbroadcastb zmm27',hints+f'    add r11,{step}\n    vpbroadcastb zmm27')
    start=text.index('    vpbroadcastb zmm27')
    end=text.index('    cmp rcx, r9')
    block=text[start:end]
    stores=[s for s in block.splitlines(True) if s.startswith('    vmovntdq')]
    assert len(stores)==8
    if mode in ('early','early2','earlyDouble'):
        lines=[]
        for l in block.splitlines(True):
            if l in stores:continue
            lines.append(l)
            if l.startswith('    vpternlogd'):
                reg=l.split()[1].rstrip(',')
                lines.append(next(s for s in stores if s.split()[-1]==reg))
        block=''.join(lines)
    elif mode in ('reverse','natural','zigzag','rotate'):
        order=dict(reverse=[7,6,5,4,3,2,1,0],natural=[2,6,3,7,0,4,1,5],
                   zigzag=[0,4,1,5,2,6,3,7],rotate=[4,5,6,7,0,1,2,3])[mode]
        block=block.replace(''.join(stores),''.join(stores[i] for i in order))
    if mode=='early2':
        # Move the first two completed outputs ahead of the last product pair.
        i=block.index('    lea r10,')
        j=block.index('    vpternlogd zmm0,')
        a=block[i:j]
        block=block.replace(a,'').replace('    mul2 zmm2,',a+'    mul2 zmm2,')
    reps={'quad':4,'double':2,'earlyDouble':2}.get(mode,1)
    return text[:start]+block*reps+text[end:]
