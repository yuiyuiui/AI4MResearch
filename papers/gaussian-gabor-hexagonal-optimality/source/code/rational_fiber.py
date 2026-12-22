"""Gaussian Gabor quantum-theta fibers at rational density.

All returned floating-point spectra are numerical evidence. Gaussian truncation
and phase-grid bounds are analytic bounds; binary64 roundoff is not certified.
The operator is normalized by density, which leaves its condition number intact.
"""
from dataclasses import dataclass
from fractions import Fraction
import math
import numpy as np
from scipy.optimize import minimize

@dataclass
class GaussianFiber:
    density: Fraction
    x: float
    y: float
    radius: int = 8

    def __post_init__(self):
        self.density = Fraction(self.density)
        if self.density <= 1 or self.y <= 0 or self.radius < 1:
            raise ValueError('Require density>1, y>0 and radius>=1.')
        self.p, self.q = self.density.numerator, self.density.denominator
        self.delta = float(self.density)
        self.generator = math.sqrt(self.delta/self.y)*np.array([[1., self.x],[0.,self.y]])
        mm,nn=np.meshgrid(np.arange(-self.radius,self.radius+1),np.arange(-self.radius,self.radius+1),indexing='ij')
        self.m,self.n=mm.ravel(),nn.ravel()
        v=self.generator@np.stack([self.m,self.n])
        self.weights=np.exp(-math.pi*np.sum(v*v,axis=0)/2)
        # Reduce the phase modulo 2 using exact integer arithmetic at p/q.
        self.coefficients=self.weights*np.exp(1j*math.pi*((self.p*self.m*self.n)%(2*self.q))/self.q)
        cols=np.arange(self.q)
        self.rows=(cols[None,:]+self.m[:,None])%self.q
        self.columns=np.broadcast_to(cols,self.rows.shape)
        phase_integer=(self.p*self.n[:,None]*cols[None,:])%self.q
        self.entries=self.coefficients[:,None]*np.exp(2j*math.pi*phase_integer/self.q)
        self.metric_min=float(np.linalg.eigvalsh(self.generator.T@self.generator)[0])
        self.truncation_bound=self._tail_bound()
        self.phase_lipschitz=(2*math.pi/self.q)*np.array([np.sum(abs(self.m)*self.weights),np.sum(abs(self.n)*self.weights)])

    def _tail_bound(self):
        a=math.pi*self.metric_min/2
        # Union bound for |m|>N or |n|>N; monotone Gaussian integral controls tails.
        full=1+math.sqrt(math.pi/a)
        tail=math.sqrt(math.pi/a)*math.erfc(self.radius*math.sqrt(a))
        return 2*full*tail

    def matrices(self, phases):
        phases=np.asarray(phases,dtype=float)
        if phases.shape[-1:]!=(2,):raise ValueError('Last phase dimension must be 2.')
        shape=phases.shape[:-1];flat=phases.reshape(-1,2)
        out=np.zeros((len(flat),self.q,self.q),dtype=complex)
        phase=np.exp((2j*math.pi/self.q)*(flat[:,0,None]*self.m[None,:]+flat[:,1,None]*self.n[None,:]))
        for k in range(len(self.m)):
            out[:,self.rows[k],self.columns[k]]+=phase[:,k,None]*self.entries[k,None,:]
        return out.reshape(*shape,self.q,self.q)

    def eigenvalues(self, phases):
        a=self.matrices(phases)
        residual=np.max(abs(a-np.swapaxes(a.conj(),-1,-2)))
        if residual>1e-11:raise ArithmeticError(f'Hermiticity defect {residual}')
        return np.linalg.eigvalsh(a)

    def phase_grid(self, grid=32, seeds=4, refine=True):
        if grid<2:raise ValueError('grid must be >=2')
        t=np.arange(grid)/grid
        a,b=np.meshgrid(t,t,indexing='ij');phases=np.stack([a.ravel(),b.ravel()],axis=1)
        low=[];high=[]
        for k in range(0,len(phases),256):
            e=self.eigenvalues(phases[k:k+256]);low.extend(e[:,0]);high.extend(e[:,-1])
        low,high=np.array(low),np.array(high)
        amin,bmax=float(low.min()),float(high.max())
        pmin,pmax=phases[low.argmin()].copy(),phases[high.argmax()].copy()
        if refine:
            def objective(t,sign):
                e=self.eigenvalues(np.mod(t,1.));return float(e[0] if sign==1 else -e[-1])
            for sign,indices in [(1,np.argsort(low)[:seeds]),(-1,np.argsort(-high)[:seeds])]:
                for idx in indices:
                    r=minimize(objective,phases[idx],args=(sign,),method='Nelder-Mead',options={'maxiter':180,'xatol':1e-10,'fatol':1e-12})
                    val=sign*float(r.fun)
                    if sign==1 and val<amin:amin,pmin=val,np.mod(r.x,1.)
                    if sign==-1 and val>bmax:bmax,pmax=val,np.mod(r.x,1.)
        grid_error=float(self.phase_lipschitz.sum()/(2*grid))
        tau=self.truncation_bound
        # Grid enclosure uses grid values, not unconstrained local optimization.
        lower_a=float(low.min())-grid_error-tau;upper_a=amin+tau
        lower_b=bmax-tau;upper_b=float(high.max())+grid_error+tau
        bounds=[lower_b/upper_a,upper_b/lower_a] if lower_a>0 and upper_a>0 else [None,None]
        return {'density':str(self.density),'p':self.p,'q':self.q,'x':self.x,'y':self.y,'radius':self.radius,'grid':grid,'a_estimate':amin,'b_estimate':bmax,'condition_estimate':bmax/amin,'a_phase':pmin.tolist(),'b_phase':pmax.tolist(),'gaussian_tail_bound':tau,'phase_grid_error_bound':grid_error,'a_interval_ignoring_roundoff':[lower_a,upper_a],'b_interval_ignoring_roundoff':[lower_b,upper_b],'condition_interval_ignoring_roundoff':bounds,'evidence_status':'NUMERICAL EVIDENCE; roundoff uncertified'}

    def scalar_untwisted(self, phases):
        phases=np.asarray(phases,dtype=float)
        carrier=np.exp(2j*math.pi*(phases[...,0,None]*self.m+phases[...,1,None]*self.n))
        return np.real(np.sum(carrier*self.weights,axis=-1))

    def trace_moment_two(self):
        # Canonical trace kills every nonzero Weyl monomial, even at rational flux.
        return float(np.sum(self.weights*self.weights))


def walnut_rectangular(density,y,phases,radius=8,k_radius=10):
    """Independent time-domain Gaussian product sum for a rectangular fiber."""
    density=Fraction(density);p,q=density.numerator,density.denominator;delta=float(density)
    a=1/math.sqrt(delta*y);b=math.sqrt(y/delta)
    theta1,theta2=phases;t=a*theta2/q
    out=np.zeros((q,q),dtype=complex)
    for j in range(q):
        tj=t+j/b
        for m in range(-radius,radius+1):
            center=round((tj-m/(2*b))/a)
            k=np.arange(center-k_radius,center+k_radius+1)
            product=math.sqrt(2)*np.exp(-math.pi*((tj-k*a)**2+(tj-k*a-m/b)**2))
            out[j,(j-m)%q]+=a*np.sum(product)*np.exp(2j*math.pi*m*theta1/q)
    return out
