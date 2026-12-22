"""Denominator-independent Gaussian Gabor finite sections and analytic error indicators."""
from dataclasses import dataclass
import math
import numpy as np

@dataclass
class GaussianSections:
    density: float
    x: float
    y: float
    radius: int = 10

    def __post_init__(self):
        if not math.isfinite(self.density) or self.density<=1 or self.y<=0 or self.radius<1:
            raise ValueError('Require finite density>1, y>0, radius>=1.')
        self.m=np.arange(-self.radius,self.radius+1);self.n=self.m.copy()
        mm,nn=np.meshgrid(self.m,self.n,indexing='ij')
        norm2=(self.density/self.y)*(mm*mm+2*self.x*mm*nn+(self.x*self.x+self.y*self.y)*nn*nn)
        self.weights=np.exp(-math.pi*norm2/2)
        h=math.sqrt(self.density/self.y)*np.array([[1.,self.x],[0.,self.y]])
        mu=float(np.linalg.eigvalsh(h.T@h)[0]);c=math.pi*mu/2
        self.tail_bound=2*(1+math.sqrt(math.pi/c))*math.sqrt(math.pi/c)*math.erfc(self.radius*math.sqrt(c))
        self.second_hopping_moment=float(np.sum(mm*mm*self.weights))
        self.phase_lipschitz=2*math.pi*float(np.sum(abs(nn)*self.weights))

    def matrix(self,phase,length):
        if length<2:raise ValueError('length must be >=2.')
        indices=np.arange(-length,length+1);size=len(indices);a=np.zeros((size,size),dtype=complex)
        for k,m in enumerate(self.m):
            valid=(indices-m>=-length)&(indices-m<=length);j=indices[valid]
            angles=self.n[:,None]*(phase+self.density*j[None,:]-self.density*m/2)
            values=np.sum(self.weights[k,:,None]*np.exp(2j*math.pi*np.remainder(angles,1.)),axis=0)
            a[j+length,j-m+length]=values
        defect=float(np.max(abs(a-a.conj().T)))
        if defect>2e-10:raise ArithmeticError(f'Hermiticity defect {defect}')
        # This removes numerical conjugation asymmetry only; roundoff remains uncertified.
        return (a+a.conj().T)/2,defect

    def bounds(self,length=32,grid=64,special_phases=(0.,.5,1/3,2/3)):
        phases=np.unique(np.r_[np.arange(grid)/grid,np.asarray(special_phases)])
        aa=[];bb=[];defect=0.
        for phase in phases:
            a,d=self.matrix(float(phase),length);e=np.linalg.eigvalsh(a)
            aa.append(float(e[0]));bb.append(float(e[-1]));defect=max(defect,d)
        amin=min(aa);bmax=max(bb)
        eta=math.pi**2*self.second_hopping_moment/(8*length**2)
        ge=self.phase_lipschitz/(2*grid);tau=self.tail_bound
        al=amin-eta-ge-tau;au=amin+tau;bl=bmax-tau;bu=bmax+eta+ge+tau
        return {'density_float':self.density,'x':self.x,'y':self.y,'radius':self.radius,'length':length,'matrix_size':2*length+1,'phase_grid':grid,'phase_count':len(phases),'a_witness':amin,'b_witness':bmax,'a_phase':float(phases[np.argmin(aa)]),'b_phase':float(phases[np.argmax(bb)]),'gaussian_tail':tau,'localization_error':eta,'phase_grid_error':ge,'max_hermiticity_defect':defect,'a_interval_ignoring_roundoff':[al,au],'b_interval_ignoring_roundoff':[bl,bu],'condition_interval_ignoring_roundoff':[bl/au,bu/al] if al>0 else [None,None],'status':'NUMERICAL EVIDENCE; roundoff and irrational input error uncertified'}


def walnut_open_section(density,y,phase,length,radius=10,k_radius=10):
    """Independent time-domain Gaussian product sum, with open rather than Floquet boundary."""
    a=1/math.sqrt(density*y);b=math.sqrt(y/density);indices=np.arange(-length,length+1)
    out=np.zeros((len(indices),len(indices)),dtype=complex)
    for j in indices:
        tj=a*phase+j/b
        for m in range(-radius,radius+1):
            col=j-m
            if not -length<=col<=length:continue
            center=round((tj-m/(2*b))/a);k=np.arange(center-k_radius,center+k_radius+1)
            product=math.sqrt(2)*np.exp(-math.pi*((tj-k*a)**2+(tj-k*a-m/b)**2))
            out[j+length,col+length]=a*np.sum(product)
    return out
