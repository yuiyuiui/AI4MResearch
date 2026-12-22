"""Finite scalar checks for the second spectral moment method, n>=18."""
from shared_phase import R,ctx,reg,dk,rho,rad
from balance_regular import regular
from math import factorial
ctx.prec=164
ctx.threads=1
if not __debug__:raise RuntimeError("assertions required")

