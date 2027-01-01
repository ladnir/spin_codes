def plans(suite):
    if suite=='grid':
        return [()]+[(s,r) for s in (1,2,3,4) for r in (1,4,16,32,64,128,256,384,512) if (s,r)!=(1,1)]
    if suite=='route':
        return [(),(2,1)]+[(s,r,kind) for s in (1,2) for kind in ('t0','read')
                for r in (1,4,16,64,128,256,512)]+[(s,0) for s in (1,2)]+[(s,r,'t1',0,'back',1) for s in (1,2) for r in (128,256)]
    if suite=='phase':
        return [(),(2,1)]+[(s,r,'t1',pos) for s in (1,2)
                for r in (1,128,256,512) for pos in (8,16,160,-160)]+[(1,0),()]
    if suite=='weave':
        return [(),(2,1,'t1',16)]+[(1,r,'t1',16,st)
            for r in (1,128,256,512)
            for st in ('mix.2.4','mix.2.8','mix.2.12','mix.3.4','mix.3.8','mix.4.4','fan3','fan4')]+[(2,1,'t1',-160),()]
    if suite=='delivery':
        return [(),(2,1,'t1',16)]+[(s,r,'t1',16,st) for s in (1,2) for r in (1,256)
                for st in ('t0','t2','w','nta','promote4','promote8','pull8','pull4')]+[(2,1,'t1',-160),()]
    if suite=='shift':
        return [(),(2,1,'t1',16)]+[(s,r,'t1',16,'shift'+str(k)) for s in (1,2)
                for k in (16,48,80,112) for r in (1,32,128,256)]+[(2,1,'t1',-160),()]
    if suite=='pilot':
        return [(),(2,1,'t1',16)]+[(s,r,'t1',16,f'pilot.{far}.{n}') for s,far in ((1,2),(1,3),(2,3),(2,4))
            for n in (1,2,4,8) for r in (1,128*far)]+[(2,1,'t1',-160),()]
    if suite=='split':
        return [(),(2,1,'t1',16)]+[(s,r,'t1',-k) for s in (1,2)
                for r in (1,2,3,4) for k in (48,128,160,224)]+[(2,1,'t1',-160),()]
    if suite=='confirm':
        return [(),(2,1,'t1',-160),(2,1,'t1',16),(1,1,'t1',-160),(2,256,'t1',16),
                (3,384),(4,512),(2,2,'t1',-48),(),(2,1,'t1',-160)]
    raise ValueError(suite)
