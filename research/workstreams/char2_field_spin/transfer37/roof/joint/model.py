from pathlib import Path
import re,census as c
fs=dict(c.parse(Path('asm.txt').read_text()).values())
print('id instructions peak mean carries loads loadB hints stores_B first_hint first_data last_data write128 load128 loop_bytes')
for j,row in enumerate(Path('map.inc').read_text().splitlines()):
    fn=fs['joint'+str(j)]
    a,b=c.loops(fn)[0]
    body=fn[a:b]
    assert not any('rsp' in t.args or 'rbp' in t.args for t in fn)
    v=c.live(body,True)
    x=c.census(body)
    hints=[k for k,i in enumerate(body) if i.op.startswith('prefetch')]
    data=[k for k,i in enumerate(body) if '[rdi+' in i.args and not i.op.startswith('prefetch')]
    assert x['store_bytes']==1024 and len(data)==64
    def peak(f):
        return max(sum((f*2)[i:i+128]) for i in range(len(f)))
    writes=peak([bool(re.match(r'[xyz]mm',i.args)) for i in body])
    loads=peak(['[' in i.args and not i.op.startswith('prefetch') and i.op!='vmovntdq' for i in body])
    print(j,len(body),v['max_live'],v['mean_live'],len(v['live_in']),x['loads'],x['load_bytes'],
          len(hints),x['store_bytes'],min(hints,default=-1),min(data),max(data),writes,loads,fn[b].pc-fn[a].pc)
