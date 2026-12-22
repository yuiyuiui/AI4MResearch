from shared_phase import reg,R,rho,ctx,dk
from contextlib import redirect_stdout
from io import StringIO
import hessian_check as hc
def regular(n):
    with redirect_stdout(StringIO()):
        hc.startcheck(f"trial_{n}_"+("9_9" if n<=12 else "7_9" if n<=18 else "6_10")+".json",512 if n>=18 else 400,240)
    assert hc.n==n
    b=reg.binomial(n,100)
    low=n**5*sum(b[k]**2*(dk(k*n)[1]-rho*dk(k*n)[0]) for k in range(1,len(b)))
    N=(hc.V.Q-rho*hc.U.Q)*n**5
    D=(hc.U.Q-reg.A)*n**5
    A=n*n*(N-low)
    return N,D,A
if __name__=="__main__":
    for n in range(31,8,-1):print(n,*[v.str(9) for v in regular(n)],flush=True)
