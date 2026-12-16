"""Check packed products, retained diagonals and carry bounds in Sometimes Extraction Is Faster."""
from random import Random
from math import isqrt, factorial
from fractions import Fraction
from collections import Counter

def independent(z, g, unit, radix):
    """Return whether the window test saves a retry relative to the ordinary product."""
    if (g - z) % unit not in (0, 1):
        raise ValueError("invalid incoming carry")
    r = radix*z % unit
    exact = radix*g % unit
    full_accept = min(exact, unit-exact) > 4*radix
    window_accept = 200*r >= 9*radix and 200*(unit-r) >= 409*radix
    if full_accept and not window_accept:
        raise AssertionError("ordinary acceptance must imply band acceptance")
    if window_accept and (radix*z // unit) != (radix*g // unit):
        raise AssertionError("certified cells disagree")
    return window_accept and not full_accept


def evaluate(n,x,y,P,G,w):
    d=(n+2).bit_length() - int((n+2)&(n+1)==0)
    base,radix=2**d,10**w
    u,v=((z.bit_length()+d-1)//d for z in (x,y))
    b=min(u,v).bit_length()
    a=max(0,(P-d-b)//d)
    e=min(u+v-1,(P+G+d-1)//d)
    s=2*d+b
    def digit(z,i,k): return (z>>(i*k))%(1<<k)
    def pack(z,k): return sum(digit(z,i,d)<<(i*s) for i in range(k))
    packed=pack(x,u)*pack(y,v)
    Z=sum(digit(packed,k,s)<<(k*d) for k in range(a,u+v-1))>>P
    z=(sum(digit(x,i,d)*digit(y,k-i,d)<<(k*d)
           for k in range(a,e) for i in range(max(0,k-v+1),min(u,k+1)))>>P)%(1<<G)
    g=(x*y>>P)%(1<<G)
    independent(z, g, 1 << G, radix)
    if Z%(1<<G)!=z or not 0<=x*y-(Z<<P)<(2<<P) or (g-z)%(1<<G) not in (0,1):
        raise ValueError("lift")
    r=(radix*z)%(1<<G)
    decision=min(r,(1<<G)-r)>4*radix
    if decision and (radix*Z>>G)!=(radix*x*y>>(P+G)):
        raise ValueError("prefix")
    return decision,((g-z)%(1<<G)),(radix*Z>>G)%radix

def main():
    rng=Random(347)
    outcomes=Counter()
    for _ in range(4000):
        n=rng.randint(2,220)
        G=rng.choice([42,43,44,45,46,48,96,128])
        P=(n*3321929+999999)//1000000+G+16
        x,y=(rng.randrange(1<<(P-k-1),1<<(P-k)) for k in (5,9))
        key=evaluate(n,x,y,P,G,12)
        outcomes[key[:2]]+=1
    if len(outcomes)!=4:
        raise ValueError("insufficient coverage")
    print("PASS 4000 packed lifts, including",sum(v for k,v in outcomes.items() if k[1]),"incoming carries")
    tested = saved = 0
    for w in (1, 2, 3):
        for G in range(1, 16):
            unit=1 << G
            for z in range(unit):
                for carry in (0, 1):
                    saved += independent(z, (z+carry)%unit, unit, 10**w)
                    tested += 1
    if not saved:
        raise ValueError("no strict inclusion observed")
    print(f"PASS {tested} modular cases, including {saved} where only the asymmetric rule accepts")
    for N in [1,2,7,13,32,100,152,299]:
        n=N-1
        for G in (42,48,96):
            h=(n*3321929+999999)//1000000
            P=128*((h+2*G+143)//128)-G
            terms=(P+110)//47
            S=sum(Fraction((-1)**i*(13591409+545140134*i)*factorial(6*i),
                           factorial(3*i)*factorial(i)**3*640320**(3*i)) for i in range(terms))
            x=round((426880<<P)/S)
            y=(isqrt((10005*10**(2*n))<<(2*G+2))+1)//2
            ok,_,window=evaluate(N,x,y,P,G,12)
            # Direct integer floor of the finite radical with a generous extra tail allowance.
            U=426880*10**(n+12)*S.denominator
            target=(isqrt(10005*U**2)//S.numerator)%10**12
            if (ok and window!=target) or (G==96 and not ok):
                raise ValueError((N,G,window,target))
    print("PASS 24 finite-series comparisons")
if __name__=="__main__":
    main()
