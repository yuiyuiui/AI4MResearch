"""Certified regular sector, mean and flux norms for six sides."""
from hexagon_regular import *
def spectral(n):
    a=row(n)
    c0=radial(n,hc.U,0)
    c1=radial(n,hc.V,1)
    print('radial',n,c0.str(8),c1.str(8))
    print(n,'mode',*[y.upper().str(7) for y in a],flush=True)
    def trial(z,i):
        u=scale(spin({k:p for k,p in z.f.items() if k!=i},-i),z.Q.mid()*n**4)
        return u if integral({0:z.f[i]})>0 else scale(u,-1)
    u=trial(hc.U,0)
    v=trial(hc.V,1)
    q=scale(add(v,{-k:p for k,p in v.items()}),R(1)/2)
    d=add(u,scale(q,-1))
    

    h=R(1)/n
    r2=Poly([0,0,1])
    g=multiplier()
    rg=g.derivative().left_shift(1)
    print('lambda',*[z.Q.str(7) for z in [hc.U,hc.V]])
    for z,lt in [(hc.U,'5.78'),(hc.V,'14.68')]:
        print(1/z.Q,lt)
    def der(p,k):
        return p.derivative().left_shift(1)*h,p*(k*h)
    def ng(k):
        return [der(f[k],k) for f in [u,q]]
    fs=Poly([])
    for k in q:
        for a0,b0 in zip(*ng(k)):
            fs+=(a0-g*b0)**2
    err0=a[2];err1=a[11]/(1-h)
    cc=R('.000001')
    ff=trialnorm(n,fs).sqrt()+cc*norm(n,q,0,True)+err0+err1
    assert c0<R("1.062") and c1<R("2.713") and ff<R('.092')
    assert R('5.777')<1/hc.U.Q<R('5.778') and R('14.639')<1/hc.V.Q<R('14.64')
    for idx,v in enumerate(["5.822",".0036",".774","1.01",".765",".652"]):
        assert a[idx+1]<R(v)
    for idx,v in enumerate(["15.898",".0049",".874","1.13",".865",".730"]):
        assert a[idx+10]<R(v)
    print('flux',ff)
if __name__=='__main__': 
    spectral(6)



