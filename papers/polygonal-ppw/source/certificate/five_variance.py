"""Variance retained in the pentagon compression plus one real orientation."""
from pentspec_cover import *
def test():
    y=R('1.794')
    assert R('1.339')**2<y
    A,B=reg.A,reg.B
    M=A+5*H2
    G=R('.1037')
    assert A-qref*M>G and qref/G<R('3.82')
    ac=(1-eta*R('.447')**2*y*H2/((eta-1)*A*G))/(B+y*H2)
    assert ac>R('14.17')
    assert R('.393')<rho and qref<R('.396') and A<R('.173') and 1/B<R('14.69')
    assert n**5*dk(2)[0]*R('.0421')**2<R('.077')
    assert n**5*dk(3)[0]*(R(2)/3*R('.338'))**2<R('1.02')
    for k in range(2,128):
        f=0 if k==2 else 1 if k==3 else 2
        z=dk(k)
        assert z[1]/z[0]>[R('.722'),R('.796'),R('.845')][f]
        assert modes(k)[0]/z[0]<[R('.00262'),R('.00093'),R('.00039')][f]
    assert R(2)/128**2<R('.00039')
    assert dk(1)[1]>R('.0227')
    assert A*(qref-rho)<R('1.002')*H2
    delta=(R('.00039')*y+R('.00054')*R('1.02')+R('.00223')*R('.077')).sqrt()+R('.135').sqrt()*y*H
    val=R(0)
    for j in range(180):
        l,r=R(j)/100,R(j+1)/100
        low=max((R('.572')+rho*l).lower(),(R('.845')*l-R('.123')*R('.077')-R('.049')*R('1.02')).lower())
        c=R('1.002')+R('.396')*r+R('14.69')*(1+eta*A/G)*H2*y*y-low
        v=R('14.1')/R('1.30')
        b=v-R('3.82')
        z=(v*delta+(v*R('3.82')*delta**2+b*c).sqrt())/b
        assert z>delta
        val=max(val,(r+z*z/G).upper())
    charge=R('1.002')+R('.396')*val+2*H2*y*y/G
    m=charge*H2/R('.0227')
    printrow('a, gap, delta, M, charge, m, E2',ac,G,delta,val,charge,m, R('36.195')*m*m)
    assert val<R('2.619') and charge<R('2.06') and m<R('.0291') and R('36.195')*m*m<R('.0307')
    rounded=R('1.002')+R('.396')*R('2.619')+2*H2*y*y/G
    assert rounded<R('2.06')
    assert dk(5)[1]*n**5>R('5.71')
    assert dk(4)[1]/(2*dk(5)[1])<R('.803')
    assert dk(6)[1]/(2*dk(5)[1])<R('.332')
if __name__=='__main__':test()
