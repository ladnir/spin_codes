def plans(suite):
    if suite=='scalar':
        return [()]+[(w,c,g,p) for w,c in [(4,4),(6,4),(6,6),(8,4),(8,8)]
                for g in (1,2,4) for p in ('normal','early')]+[(8,8,8),(8,4,8),(8,4,4,'late'),(8,8,4,'late'),()]
    if suite=='isolate':
        return [()]+[(4,4,4,'normal',96,m,0,s) for s in ('old','none','mask','vector') for m in ('setup','hint','scalar')]+[
            (w,w,4,'normal',96,'scalar',0,s) for w,s in ((6,'none'),(6,'mask'),(8,'mask'),(8,'vector'))]+[()]
    if suite=='width':
        return [()]+[(w,c,g,'normal',96,'scalar',0,s) for w,c,s in (
           (4,4,'none'),(6,6,'none'),(7,4,'none'),(7,7,'none'),(8,4,'early'),
           (8,8,'early'),(8,4,'fixed'),(8,7,'fixed')) for g in (1,2,4,w)]+[
           (4,4,4,'normal',96,'scalar',0,s) for s in ('mask','early')]+[()]
    if suite=='vector':
        return [()]+[(w,w,4,'normal',96,m,n,'early' if w==8 else 'none')
            for w in (4,8) for m in ('all','head','tail','middle','half') for n in (0,32,192)]+[
            (8,8,g,'normal',96,'all',96,'early') for g in (1,2,4,8)]+[()]
    if suite=='carry':
        return [()]+[(w,w,4,'normal',96,m,n,'early' if w==8 else 'none')
            for w in (4,8) for m in ('across2','across4','across6','across8') for n in (2,16,32,56)]+[
            (8,8,4,'normal',96,m,32,'early') for m in ('scalar','tail')]+[()]
    if suite=='pack':
        return [()]+[(w,w,4,'normal',96,'wide'+str(m),n,'early' if w==8 else 'none')
            for w in (4,8) for m in (1,2,4,8,12,15) for n in (0,32)]+[
            (8,8,8,'normal',96,'pair'+str(m),0,'early') for m in (1,2,4,8,3,6,12,14,15)]+[
            (8,8,8,'normal',96,'scalar',0,'early'),()]
    if suite=='timing':
        return [()]+[(8,8,g,'normal',lead,m,span,'early') for lead in (24,48,72,96,112,128,160)
             for g,m,span in ((4,'scalar',0),(8,'scalar',0),(4,'tail',32),(8,'pair1',0))]+[
             (7,7,1,'normal',lead,'scalar',0,'none') for lead in (24,48,72,112,128,160)]+[()]
    if suite=='confirm':
        return [(),(8,8,4,'normal',112,'scalar',0,'early'),(8,8,8,'normal',72,'pair1',0,'early'),
                (8,8,4,'normal',96,'tail',32,'early'),(8,8,4,'normal',96,'all',0,'early'),
                (8,8,4,'normal',96,'across8',32,'early'),(8,8,4,'normal',96,'wide15',0,'early'),
                (7,7,1,'normal',72,'scalar',0,'none'),(4,4,4,'normal',96,'scalar',0,'mask'),
                (4,4,4,'normal',96,'scalar',0,'early'),(),(8,8,4,'normal',96,'scalar',0,'early'),
                (8,8,4,'normal',96,'across4',32,'early')]
    raise ValueError(suite)
