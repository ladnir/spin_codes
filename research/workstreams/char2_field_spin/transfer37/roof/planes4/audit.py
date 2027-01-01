from pathlib import Path
import census as c
fs=dict(c.parse(Path('asm.txt').read_text()).values())
print('name instructions zmm_peak zmm_live_in loads load_bytes store_bytes hints gf_affine gf_mul xor ternary shuffle insert stack')
for name in ['p3_0','p3_32','direct_0','direct_32','mix_nt_1_128','mix4','routed4','joint1']+sorted(n for n in fs if n.startswith('quad')):
    f=fs[name]
    a,b=c.loops(f)[0]
    body=f[a:b]
    x=c.census([i._replace(op='vmov') if i.op=='vextracti32x4' else i for i in body])
    v=c.live(body,True)
    stack=sum('rsp' in i.args for i in body)
    assert not stack
    if name.startswith('quad'):
        assert sum('[rdi' in i.args and i.op=='vmovdqa64' for i in body)==64
        assert all('rsp' not in i.args for i in body)
    print(name,len(body),v['max_live'],len(v['live_in']),*(x[k] for k in 'loads load_bytes store_bytes prefetch gf_affine gf_mul xor ternary shuffle insert'.split()),stack)
