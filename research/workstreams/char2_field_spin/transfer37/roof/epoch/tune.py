"""Focused overlap and prefetch phase controls for the fastest wave shape."""
from front import front
from epoch import bind,emit

syms=['s17','s19']
def add(*args):
    name='spipe'+str(len(syms))
    syms.append(name)
    print(name,*args)
    front(name,*args)
best=(0,0,0,10)
add(best)
for t in (0,1,4,7,10,12,15,18):
    add((0,0,0,t),0,None,0,False)
for c in (1,2,4):
    for span in (32,64,96):
        add(best,c,None,span)
for c in (0,8,16):
    for hint in (0,10,32,64):
        add(best,c,hint,hint)
add(best,16,None,0)
add(best,16,None,96)
emit('spipe34',10,200,'chain')
bind(syms+['spipe34','s17'])
