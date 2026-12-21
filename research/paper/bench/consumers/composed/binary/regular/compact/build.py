"""Rebuild isolated variants from the regular streaming tree on Peach."""
from pathlib import Path
import concurrent.futures, shlex, shutil, subprocess, sys
root=Path.cwd()
reg=root.parent/'regularstream'
build=root.parent/'finalcomposed/adapter/out/build/linux/frontend'
cmds=[shlex.split(s) for s in (reg/'reg4.log').read_text().splitlines() if s.startswith('/usr/bin/c++ ')]
cc,=[c for c in cmds if str(reg/'Bench.cpp') in c]
ld,=[c for c in cmds if str(reg/'bench-cpp') in c]
def edit(src,old,new,count=1):
    assert src.count(old)==count,(old,src.count(old))
    return src.replace(old,new)
def profile(p,t,h,b):
    for marker in ['auto encSumIter = encSums.begin();','auto theirSumsIter = theirSums.begin();']:
        i=p.rindex(marker)
        p=p[:i]+'const auto internalStart=tile_probe::now();\n\t\t\t'+p[i:]
    for marker in ['assert(encSumIter == encSums.end());','assert(theirSumsIter == theirSums.end());']:
        p=edit(p,marker,marker+'''
            const auto leafStart=tile_probe::now();
            tile_probe::times.internal+=leafStart-internalStart;''')
    p=edit(p,'assert(nativeLeaf == mDomain);','tile_probe::times.leaf+=tile_probe::now()-leafStart;',2)
    t=edit(t,'auto* row=tile.data()', 'const auto maskStart=tile_probe::now();\n            auto* row=tile.data()')
    m='row[pprf::physicalLeafIndex(width,point)]|=OneBlock;'
    t=edit(t,m,m+'\n            tile_probe::times.choice+=tile_probe::now()-maskStart;')
    t=edit(t,'        const auto width=peer.mSizePer;', '''        auto& probe=tile_probe::times;
        probe.setup=tile_probe::now()-probe.total;
        probe.width=peer.mSizePer;
        probe.trees=peer.mNumPartitions;
        probe.padded=pprf::paddedDomain(peer.mSizePer);
        const auto width=peer.mSizePer;''')
    t=edit(t,'                if(first+8==peer.mNumPartitions) co_await','                const auto ioStart=tile_probe::now();\n                if(first+8==peer.mNumPartitions) co_await')
    t=edit(t,'                co_await socket.recv(frame);','                const auto ioStart=tile_probe::now();\n                co_await socket.recv(frame);')
    for marker in ['else co_await socket.send(std::move(frame));','co_await socket.recv(frame);']:
        t=edit(t,marker,marker+'\n                probe.io+=tile_probe::now()-ioStart;')
    for name,marker in [('push','stream.push(std::span<const block>(tile.data(),n));'),
                        ('finish','stream.finish(std::span<block>(tile.data(),16384),hash);')]:
        t=edit(t,marker,'const auto '+name+'Start=tile_probe::now();\n        '+marker+'\n        probe.'+name+'+=tile_probe::now()-'+name+'Start;')
    h=edit(h,'const pprfVaes::ZmmKey key','const auto hashStart=tile_probe::now();\n        const pprfVaes::ZmmKey key')
    m='store16((offset+i)/16+1,u16(factor>>16),u16(product>>16));\n        }'
    h=edit(h,m,m+'\n        tile_probe::times.hash+=tile_probe::now()-hashStart;')
    b=edit(b,'    auto send=[&]', '    tile_probe::Times txTimes,rxTimes;\n    auto send=[&]')
    for name,num in [('tx',0),('rx',1)]:
        b=edit(b,'        if(!'+name+')', '        tile_probe::times={};\n        tile_probe::times.total=tile_probe::now();\n        if(!'+name+')')
        m='co_await pair['+str(num)+'].flush();'
        b=edit(b,m,m+'\n        '+name+'Times=tile_probe::times;\n        '+name+'Times.total=tile_probe::now()-'+name+'Times.total;')
    m='        const auto bytes=pair[0].bytesSent()'
    b=edit(b,m,'''        std::cout<<"phase "<<round;
        txTimes.print(std::cout);
        rxTimes.print(std::cout);
        std::cout<<std::endl;
'''+m)
    return p,t,h,b
def packed(p,t):
    p,t=fuse(p,t,True)
    p=edit(p,'bool ClearLow = false, typename Iter','bool ClearLow = false, bool Tiled = false, typename Iter')
    p=edit(p,'hashPhysicalBlockLeaves<true>(parents','hashPhysicalBlockLeaves<true, false, Tile>(parents')
    p=edit(p,'hashPhysicalBlockLeaves<false, ClearLow && Tile>','hashPhysicalBlockLeaves<false, ClearLow && Tile, Tile>')
    p=edit(p,'const u64 mixed = fullLanes == 4 ? partialSize / 2 : parents.size();',
        '''// In the four-lane suffix, store exactly one vector per side.
				// Keep both vectors in the correction sum even there.
				const u64 mixed = Tiled && fullLanes == 4 ? partialSize / 2 : parents.size();''')
    p=edit(p,'bool ClearLow=false, bool Four=false','bool ClearLow = false, bool Four = false')
    p=edit(p,'\t\t\t\tconst __mmask8 mask = static_cast<__mmask8>((1u << (2 * (live - 4))) - 1);',
         '\t\t\t\t[[maybe_unused]] const __mmask8 mask = static_cast<__mmask8>((1u << (2 * (live - 4))) - 1);')
    # Tiled leaf storage must use the contiguous XOR specialization.
    t=edit(t,'        const u64 width=g.mDomain;', '''        static_assert(std::contiguous_iterator<decltype(tile.begin())>);
        const u64 width=g.mDomain;''')
    return p,t
def fuse(p,t,four):
    p=edit(p,'template<u64 NP>\n\t\tOC_FORCEINLINE void compactLeafStep(const ZmmKey',
           'template<u64 NP, bool ClearLow=false'+(', bool Four=false' if four else '')+'>\n\t\tOC_FORCEINLINE void compactLeafStep(const ZmmKey')
    p=edit(p,'template<bool CacheLeafKeys = false, typename Iter',
           'template<bool CacheLeafKeys = false, bool ClearLow = false, typename Iter')
    p=edit(p,'nativeLeaf = pprf::hashPhysicalBlockLeaves(parents, mDomain,',
           'nativeLeaf = pprf::hashPhysicalBlockLeaves<false, ClearLow && Tile>(parents, mDomain,')
    for side in ['left','right']:
        for suffix in ['', ' + 1']:
            expr=side+'[2 * q'+suffix+']'
            op='_mm512_storeu_si512(out, ' if not suffix else '_mm512_mask_storeu_epi64(out + 4, mask, '
            p=edit(p,op+expr+');',op+'leafOutput<ClearLow>('+expr+'));')
    for n in ['1','2']:
        p=edit(p,'pprfVaes::compactLeafStep<'+n+'>','pprfVaes::compactLeafStep<'+n+', ClearLow>')
    start=t.index('            // Full leaf stores')
    stop=t.index('            row[pprf::physicalLeafIndex',start)
    t=t[:start]+'            // Both leaf kernels clear bit zero on store. Keep raw sums intact.\n'+t[stop:]
    t=edit(t,'        const bool compact=width!=pprf::paddedDomain(width);\n','')
    if four:
        p=edit(p,'live = fullLanes + (firstParent + q < extraParents);',
               'live = Four ? 4 : fullLanes + (firstParent + q < extraParents);')
        start=p.index('const u64 live = Four')
        stop=p.index('OC_FORCEINLINE block fold4',start)
        p=p[:start]+p[start:stop].replace('_mm512_mask_storeu_epi64','if constexpr (!Four) _mm512_mask_storeu_epi64')+p[stop:]
        m='''for (; p + 2 <= parents.size(); p += 2)
					pprfVaes::compactLeafStep<2, ClearLow>(k0, k1, parents.data() + p, dest,
						p, fullLanes, partialSize / 2, sum0, sum1);'''
        p=edit(p,m,'''const u64 mixed = fullLanes == 4 ? partialSize / 2 : parents.size();
				for (; p < mixed && p + 2 <= parents.size(); p += 2)
					pprfVaes::compactLeafStep<2, ClearLow>(k0, k1, parents.data() + p, dest,
						p, fullLanes, partialSize / 2, sum0, sum1);
				for (; p + 2 <= parents.size(); p += 2)
					pprfVaes::compactLeafStep<2, ClearLow, true>(k0, k1, parents.data() + p, dest,
						p, fullLanes, partialSize / 2, sum0, sum1);''')
    return p,t
def build_one(name):
    folder=root/name
    inc=folder/'include'
    shutil.copytree(reg/'include/libOTe/Tools',inc/'libOTe/Tools',dirs_exist_ok=True)
    paths=[inc/'libOTe/Tools'/n for n in ['Pprf/RegularPprf.h','Spin/RegularTiles.h','Spin/SpinBinary.h']]
    p,t,h=[path.read_text() for path in paths]
    b=(reg/'Bench.cpp').read_text()
    if name.startswith('fuse') or name.startswith('four'):
        p,t=fuse(p,t,name.startswith('four'))
    if name.startswith('packed'):
        p,t=packed(p,t)
        b=edit(b,'#include "Reference.h"', '#include "Reference.h"\n#include "LeafCheck.h"')
        b=edit(b,'    if(argc==2) {','    if(argc==2) {\n        checkLeaves();')
        b=edit(b,'524288,786432,1048576,1048832,1310720,2097152',
               '524288,524544,786432,1048320,1048576,1048832,1049088,1179648,1310720,1572864,1835008,2096896,2097152')
    if name.endswith('probe'):
        p,t,h,b=profile(p,t,h,b)
    for path,text in zip(paths,(p,t,h)):
        path.write_text(text)
    (folder/'Bench.cpp').write_text(b)
    c=cc.copy()
    c[1:1]=['-I'+str(inc),'-I'+str(root),'-I'+str(reg)]
    if name.endswith('probe'): c[1:1]=['-include',str(root/'Probe.h')]
    c[c.index('-o')+1]=str(folder/'bench.o')
    c[c.index('-c')+1]=str(folder/'Bench.cpp')
    l=ld.copy()
    l[l.index(str(reg/'SpinOtBench.cpp.o'))]=str(folder/'bench.o')
    l[l.index('-o')+1]=str(folder/'bench')
    with (folder/'build.log').open('w') as log:
        for cmd in [c,l]:
            print(shlex.join(cmd),file=log,flush=True)
            subprocess.run(cmd,cwd=build,stdout=log,stderr=subprocess.STDOUT,check=True)
    print('built',name,flush=True)
if __name__=='__main__':
    variants=sys.argv[1:] or ['probe','fuse','packed','packed-probe']
    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(build_one,variants))

