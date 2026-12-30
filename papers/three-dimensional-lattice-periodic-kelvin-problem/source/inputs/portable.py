"""Integer sign filter and entry point for the full two-chamber check."""
from poly import *
import vertices as v

def signs(text):
    it=iter(text.splitlines())
    m,n=map(int,next(it).split())
    assert m>0 and n>0
    A=[list(map(int,next(it).split()))for _ in range(m)]
    t=10**14
    assert all(len(r)==7 and all(0<=x<=t for x in r[:6]) and 0<-r[-1]<=t for r in A)
    # Pack evaluations in independent base-2^120 digits, low index at the right.
    width=120
    size=2**width;high=size//2
    assert t*t<high and 6*t*2**63<high
    def pack(digits):
        assert len(digits)==m and all(0<=x<size for x in digits)
        return sum(x<<(width*i) for i,x in enumerate(digits))
    mask=pack([high]*m)
    cols=[pack([r[j] for r in A]) for j in range(6)]
    offset=pack([high-1+r[6]*t for r in A])
    answer=[]
    for _ in range(n):
        b=list(map(int,next(it).split()))
        assert len(b)==6 and min(b)>=0 and max(b)<2**63
        # The high bit is present exactly for a strictly positive evaluation.
        result=offset+sum(x*y for x,y in zip(b,cols))
        low=mask & ~result
        indices=[]
        while low:
            i=low.bit_length()-1
            assert i%width==width-1
            indices.append(i//width)
            low^=1<<i
        answer.append(' '.join(map(str,reversed(indices))))
    assert next(it,None)is None
    return '\n'.join(answer)+'\n'
if __name__=='__main__':
    v.check(rebuild(),filter_rows=signs)
