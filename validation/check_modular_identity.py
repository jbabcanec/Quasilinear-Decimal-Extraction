import mpmath as mp
mp.mp.prec=4096
A,B=13591409,545140134
J=53360**3
L=27*J
assert 163*10005*426880**2*(J+1)==J*B**2
y=mp.mpf(1)/L
for _ in range(10):
    y-=(L*y-(1-4*y)**3)/(L+12*(1-4*y)**2)
W=1-4*y
R=mp.sqrt(1-y)
t=(1-R)/2
assert 0<t<mp.ldexp(1,-53)
H=A+(12*A-2*B)*W**2/L
F,DF,term=mp.mpf(1),mp.mpf(0),mp.mpf(1)
for i in range(1,101):
    term*=-(6*i-5)*(2*i-1)*(6*i-1)
    term/=i**3*(640320**3//24)
    F+=term
    DF+=i*term
u=mp.sqrt(W)/F
d=((DF/F)*(1+8*y)+2*y)*R/W
def bits(x):
    return int(mp.floor(-mp.log(abs(x),2)))
def X(M,D):
    return B*M/(B*D+R*H)
total=mp.mpf(A)*F+B*DF
assert abs(u-mp.agm(1,mp.sqrt(1-t))**2)<mp.ldexp(1,-4000)
assert abs(X(u,d)/mp.sqrt(163)-mp.pi)<mp.ldexp(1,-4000)
assert abs(X(u,d)/mp.sqrt(163*10005)-426880/total)<mp.ldexp(1,-4000)
a=mp.mpf(1)
b=1-t
D=t/2
for j in range(5):
    delta=a-b
    S=(a+b)/2
    e=56*(1<<j)-3
    rho=delta**2/(16*S)
    U1=S-3*rho/2
    D1=D-2**j*rho
    ex=2*(2*e+3)-j-2
    assert abs(delta)<mp.ldexp(1,-e)
    assert abs(U1-u)<mp.ldexp(1,-ex)
    assert abs(D1-d)<mp.ldexp(1,-ex)
    print(j,bits(delta),ex,bits(U1-u),bits(D1-d),bits(X(U1,D1)/mp.sqrt(163)-mp.pi))
    h=mp.sqrt(a*b)
    a,b=(S+h)/2,h
    D-=2**j*(a-b)
