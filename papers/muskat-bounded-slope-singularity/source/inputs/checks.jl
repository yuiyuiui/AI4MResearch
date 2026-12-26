# Validated arithmetic for analytic-strip estimates.
# No fast-math flags. Ordinary binary64 with gradual underflow.
struct Disk
    z::ComplexF64
    r::Float64
end
Disk(z::Number)=Disk(ComplexF64(z),0.0)
const bump=1.00000000000002
@inline function sizez(z)
    sqrt(real(z)^2+imag(z)^2)
end
@inline low(z::Disk)=sizez(z.z)/bump-z.r-1.e-145
@inline high(z::Disk)=(sizez(z.z)+z.r)*bump+1.e-145
@inline function Base.:+(a::Disk,b::Disk)
    z=a.z+b.z
    Disk(z,(a.r+b.r+3.e-16*sizez(z))*bump+1.e-145)
end
@inline Base.:-(a::Disk)=Disk(-a.z,a.r)
@inline Base.:-(a::Disk,b::Disk)=a+(-b)
@inline function Base.:*(a::Disk,b::Disk)
    z=ComplexF64(real(a.z)*real(b.z)-imag(a.z)*imag(b.z),
                 real(a.z)*imag(b.z)+imag(a.z)*real(b.z))
    A=sizez(a.z)
    B=sizez(b.z)
    Disk(z,bump*(a.r*b.r+A*b.r+B*a.r+8.e-16*A*B)+1.e-145*(1+A+B))
end
@inline function Base.inv(a::Disk)
    R=real(a.z)
    I=imag(a.z)
    b=R*R+I*I
    @assert 1.e-170<b<1.e170 && 2*a.r<sqrt(b)
    Disk(ComplexF64(R/b,-I/b),bump*(a.r/(sqrt(b)-a.r)+1.e-15)/sqrt(b)+1.e-145)
end
@inline Base.:/(a::Disk,b::Disk)=a*inv(b)
@inline Base.:*(a::Int,b::Disk)=Disk(a)*b
@inline Base.:+(a::Int,b::Disk)=Disk(a)+b
@inline Base.:-(a::Int,b::Disk)=Disk(a)-b
@inline Base.:+(a::Disk,b::Int)=a+Disk(b)
@inline Base.:-(a::Disk,b::Int)=a-Disk(b)
@inline Base.conj(a::Disk)=Disk(conj(a.z),a.r)
# Conversion at 256-bit precision of elementary data and inputs.
function rd(x)
    z=ComplexF64(x)
    Disk(z,4.e-16*sizez(z)+1.e-65)
end
function inputs()
    setprecision(BigFloat,256)
    @assert rounding(BigFloat)==RoundNearest
    c,L=parse.(BigFloat,readlines(joinpath(@__DIR__,"cl.dat")))
    a=parse.(BigFloat,readlines(joinpath(@__DIR__,"map960_4.dat")))
    @assert length(a)==961
    rd(c),rd(L),rd.(a)
end
function hyperbolic(s,y)
    C=cosh(s)*cos(y)+im*(sinh(s)*sin(y))
    X=sinh(s)*cos(y)+im*(cosh(s)*sin(y))
    rd(C),rd(X),rd(log(abs2(C))/2+im*atan(imag(C)/real(C)))
end
struct State
    x::Disk
    W::Disk
    p::Disk
    f::Disk
    w::Disk
end
function point(s,y,c,L,a)
    m=a[1]
    d=2*m/(c*(1+m*m))
    C,X,logC=hyperbolic(s,y)
    C0,X0,_=hyperbolic(s/8,y/8)
    W=L*C
    x=L*X
    tau=X/C
    k=inv(C0)
    t0=X0*k
    e=k+Disk(im)*t0
    g=k-Disk(im)*t0
    e=e*e
    g=g*g
    b=Disk(1)
    v=Disk(1)
    h=q=l=Disk(0)
    for j in 1:length(a)-1
        b=b*e
        v=v*g
        z=Disk(0.5)*(b+v)
        r=Disk(-0.5im)*(b-v)
        h=h+a[j+1]*(z-1)
        q=q-j*a[j+1]*r
        l=l-(j*j)*a[j+1]*z
    end
    H1=Disk(0.25)*k*q
    H2=Disk(0.0625)*k*k*l-Disk(0.125)*t0*H1
    f=m*L*(C-1)+d*logC+h
    p=m*tau+(d*tau+H1)/W
    # Here w denotes W^2 times the physical second derivative.
    w=m*L/C+d*(1-2*tau*tau)+H2-tau*H1
    State(x,W,p,f,w)
end
function samples(K,n,r,c,L,a)
    vec=Vector{State}(undef,2*n+1)
    for i in 0:n
        b=point(BigFloat(i)/K,r,c,L,a)
        vec[i+n+1]=b
        vec[n+1-i]=State(-conj(b.x),conj(b.W),-conj(b.p),conj(b.f),conj(b.w))
    end
    vec
end
function qcheck()
    c,L,a=inputs()
    for b in (18,20,21,30,31,32,40,45,46)
        D=BigFloat(b)/100
        rr=Inf
        top=0.0
        top2=0.0
        fine=1000
        for i=0:12*fine
            P=point(BigFloat(i)/fine,D,c,L,a)
            Q=P.p*P.W/P.x
            rr=min(rr,real(Q.z)-Q.r)
            top=max(top,high(Q))
            top2=max(top2,(abs(imag(Q.z))+Q.r)/(real(Q.z)-Q.r))
        end
        println(b," ",rr," ",top," ",top2)
        flush(stdout)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    @time qcheck()
end
