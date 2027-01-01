"""Compare optimized and parent packet expressions, independently of the emitter."""
import re

def equivalent(parent,updated):
    # Intern operation trees. XOR is the only operation evaluated here.
    # Values are sets of terms under symmetric difference. All GFNI and
    # shuffle operations are opaque, including operand order and immediates.
    terms={}
    def fresh(expr):
        return frozenset((terms.setdefault(expr,len(terms)),))
    def packet(assembly):
        head,rest=assembly.replace('diag_scan','refresh_scan').split('\n1:\n')
        rows,tail=rest.split(' mov eax,ebx\n and eax,511')
        live=list(range(16))+list(range(20,32))
        reg={i:fresh(('live',i)) for i in live}
        scalars=[]
        stores=[]
        indexes={}
        def read(s):
            if re.fullmatch('zmm[0-9]+',s):return reg[int(s[3:])]
            assert 'mm' not in s
            p=re.search(r'\[rdi\+(r\w+)\*8\]',s)
            if p:return ('routed',indexes[p[1]],len(scalars))
            return s
        for line in rows.splitlines():
            line=line.strip()
            if not line or line.startswith(('#','prefetch')):continue
            if not line.startswith('v'):
                scalars.append(line)
                if line.startswith('movzx'):
                    key,addr=line.split()[1].split(',',1)
                    indexes[{'eax':'rax','r8d':'r8','r11d':'r11','r12d':'r12'}[key]]=line
                continue
            op,args=line.split(' ',1)
            dst,*args=args.split(', ')
            if op=='vmovntdq':
                stores.append((dst,read(args[0])))
                continue
            i=int(dst[3:])
            if op=='vpxord':reg[i]=read(args[0])^read(args[1])
            elif op=='vpternlogd':
                assert args[-1]=='0x96' and len(args)==3
                reg[i]=reg[i]^read(args[0])^read(args[1])
            else:
                reg[i]=fresh((op,dst[:3],tuple(map(read,args))))
        assert len(stores)==32 and sum(x.startswith('movzx') for x in scalars)==128
        return head.split(),tail.split(),scalars,stores,[reg[i] for i in live]
    for key,x,y in zip(('prologue','epilogue','scalar trace','output stores','next packet'),packet(parent),packet(updated)):
        assert x==y,key
