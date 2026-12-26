# Certificate for the real samples of the integrated residual.
# Single-threaded. All decimal data describe exact rational numbers.
const mp = Base.MPFR.libmpfr
for (name,fun) in ((:add!,:mpfr_add),(:sub!,:mpfr_sub),(:mul!,:mpfr_mul),(:div!,:mpfr_div))
    @eval @inline function $name(z::BigFloat,x::BigFloat,y::BigFloat)
        ccall(($(QuoteNode(fun)),mp), Cint,
              (Ref{BigFloat},Ref{BigFloat},Ref{BigFloat},Cint),z,x,y,0)
        z
    end
end
function values(t,a,L,c)
    m=a[1]
    d=2*m/(c*(1+m*m))
    tau=tanh(t/8)
    v=1/cosh(t/8)
    co=1-2*tau*tau
    si=2*tau*v
    ca=one(t); sa=zero(t); h=zero(t); q=zero(t)
    for j in 1:length(a)-1
        ca,sa=co*ca-si*sa,co*sa+si*ca
        h=h+a[j+1]*(ca-1)
        q=q-a[j+1]*j*sa
    end
    C=cosh(t)
    x=L*sinh(t)
    W=L*C
    p=m*tanh(t)+(d*tanh(t)+v*q/4)/W
    f=m*L*(C-1)+d*log(C)+h
    x,W,p,f
end
function evaluation(a,L,c,J,N,pad)
    tbl=[values(BigFloat(2*j-1)/(2*J),a,L,c) for j in 1:N+pad]
    ref=[2*p*x/(x*x+f*f) for (x,W,p,f) in tbl]
    d,b,h,k,z,q,acc,A,B,C,D=[BigFloat(0) for _ in 1:11]
    bound=zero(BigFloat)
    for i in 1:N
        x,W,p,f=values(BigFloat(i)/J,a,L,c)
        sub!(acc,x,x)
        for j in 1:i+pad
            y,V,u,g=tbl[j]
            sub!(h,x,y)
            add!(k,x,y)
            sub!(d,f,g)
            mul!(b,d,d)
            add!(A,mul!(A,h,h),b)
            add!(B,mul!(B,k,k),b)
            mul!(C,sub!(C,p,u),h)
            mul!(D,add!(D,p,u),k)
            add!(z,div!(C,C,A),div!(D,D,B))
            sub!(q,z,ref[j])
            add!(acc,acc,mul!(q,V,q))
        end
        e=acc/J-c*(x*p-f)
        bound=max(bound,abs(e))
        if i%1040==0 || i==N
            println(i," maximum ",bound)
            flush(stdout)
        end
    end
    bound
end
function samplemain()
    setprecision(BigFloat,384)
    @assert rounding(BigFloat)==RoundNearest
    c,L=parse.(BigFloat,readlines(joinpath(@__DIR__,"cl.dat")))
    a=parse.(BigFloat,readlines(joinpath(@__DIR__,"map960_4.dat")))
    @assert length(a)==961
    println("MPFR ",Base.MPFR.version()," Julia ",VERSION)
    @time e=evaluation(a,L,c,104,10400,104*134)
    @assert e<parse(BigFloat,"1e-49")
end
if abspath(PROGRAM_FILE)==@__FILE__
    samplemain()
end
