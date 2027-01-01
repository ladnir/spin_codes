from analyze import *
from pathlib import Path
from collections import defaultdict
for path in sys.argv[1:]:
    lines=Path(path+'/pages').read_text().splitlines()
    a=list(read(path+'/log'))
    sets=defaultdict(list)
    for i in range(len(lines)//3):
        tag,left,right=lines[3*i:3*i+3]
        mode=int(tag.split('mode')[1])
        assert tag.startswith(str(i)+' ') and left.split()[2:]==right.split()[2:]
        short={}
        for part in left.split()[2:]:
            k,v=part.split('=')
            h,n=map(int,v.split('/'))
            # A joint input/outer heap VMA includes a 2 MiB gap.
            if k in ('input','outer') and n in (26624,22528):
                if k=='input' and n-h>2048:short['input+outer']=n-h-2048
            elif h!=n:short[k]=n-h
        if mode:assert short==({} if mode==1 else {['scratch','input','producer'][mode-2]:4096})
        u=[x for x in a if x['i']==i]
        sets[mode].extend(u)
        print(i,u[0]['seed'],mode,short,fmt([x for x in u if x['g']==9],'ms'),fmt([x for x in u if x['g']==9],'ms',p),
              fmt([x for x in u if x['g']==0],'Pcy Scy Px Pz Sy Sz'))
    for mode,b in sorted(sets.items()):
        print('mode',mode,report([x for x in b if x['g']==9]),fmt([x for x in b if x['g']==0],'Pcy Scy Px Pz Sy Sz'))
