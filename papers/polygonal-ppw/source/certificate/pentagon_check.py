"""Bounded ground response and signed pentagon Schur test, normalized as in the manuscript."""
from six_check import R,reg,ctx,hc,redirect_stdout,StringIO,rho,dk,dual
if not __debug__:raise RuntimeError("assertions required")
ctx.prec=164
ctx.threads=1

def coefficients():
    n=5
    for k in range(2,128):
        u,v,t=dk(k)
        j=dual(k) if k<=12 else t/(k*k+13)
        w=(v-2*R('.4')**2*j/R('.013'))/u-rho
        if k<=4: print('rate',k,w.str(10),flush=True)
        assert w>R(['.232','.366','.435'][min(k-2,2)])
    assert 1-R(15)/129**2-rho-R('.32')/R('.013')*360/(129**4*(128**2+13))>R('.435')
    C2,C3,C4=[dk(k)[0]*n**5 for k in (2,3,4)]
    L=C4*R('.435')/4
    assert L>R('1.179')
    assert C2<R('42.88')
    assert R('.232')*C2>2*L*(1+2/R('.75'))
    assert R('.366')*C3>2*L*R('2.25')/R('.75')
    print('Schur',L.str(9))
    with redirect_stdout(StringIO()):hc.startcheck('trial_5_20_10.json',600,260)
    assert hc.n==5
    b=(hc.V.Q-rho*hc.U.Q)*n**5
    print('regular',b.str(8),flush=True)
    assert b<R('1.01')
    ctx.prec=164
def scan(m):
    H2=R(1)/3125
    H=H2.sqrt()
    g=R('1.01')
    eps=g*H2/reg.B**2
    cap=reg.A*((R('.78')*eps).exp()-1)/H2
    M=reg.A+cap*H2
    gap=reg.A-(rho+g*H2/reg.A)*M
    assert eps<R('.11') and cap<R('30.2') and M<R('.183') and gap>R('.1006')
    assert (M-gap).sqrt()+(R(1)/80).sqrt()<R('.401')
    assert M*(1-rho**2)<R('.155') and reg.A-reg.B>R('.104')
    assert R('1.64')>1+(1/reg.B-1/reg.A)*reg.B
    print('cap',cap.str(8),'M',M.str(8),'gap',gap.str(8),flush=True)
    c=R('.4')
    Zs=[]
    for j in range(m):
        z,Z=R(18*j)/m,R(18*(j+1))/m
        N=1+R('.59')*c*H*Z+R('1.64')*c*c*H2*Z**2
        Zs.append((z,Z,N))
    best=R(10)
    count=0
    for i in range(m):
        d,D=R(11*i)/(2*m),R(11*(i+1))/(2*m)
        den=R('.1006')+H2*d*d
        if d*d>R('30.2'):break
        for j,(z,Z,N) in enumerate(Zs):
            if d*d+den*z*z>R('30.2'):break
            count+=1
            y=min(R('30.2'),(D**2+R('.183')*Z**2).upper())
            J=(D**2+R('.401')*D*Z)/R('.104')
            gs=g*(1+H2*y/reg.A)
            p=(gs+rho*y+2*H2*D**4/den)*H2/R('.0227')
            projection=H2*((1-c)*D*D+c*R('.155')*J)**2/den
            base=max((R('.232')*d*d).lower(),(R('.366')*d*d-R('.134')*R('42.88')*p**2).lower())
            if p<R('.25'):base=max(base,R('1.179').lower())
            v=(2*c-rho*N)*den-c*c*(reg.B+R('.607')/26)-R('.013')
            val=base+min((v*z*z).lower(),(v*Z*Z).lower())-c*c*R('.607')*R('.06')*H2*J**2
            val-=R('1.20')*c*H*D*D*Z+rho*(N-1)*D**2+projection+gs*N
            if val.lower()<best:
                best=val.lower()
                loc=(i,j)
    print('grid',m,'retained',count,'lower',best.str(9),loc,flush=True)
    assert best>R('.03')
if __name__=='__main__':
    coefficients()
    scan(256)
