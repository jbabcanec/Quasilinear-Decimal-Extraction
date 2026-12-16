"""Exact tests for reduced sums, fractional bands and unrounded decisions."""
from fractions import Fraction as F
from math import isqrt, factorial, prod, gcd
from functools import cache
from collections import Counter

A, B, C, D, R = 13591409, 545140134, 426880, 10005, 640320
J = R**3 // 24

def ceildiv(a, b):
    return -(-a // b)

def isqrt_up(a):
    x = isqrt(a)
    return x + (x*x < a)

@cache
def agm(q):
    """Rigorous independent prefix bin using outward-rounded AGM intervals."""
    p = 32*q + 32
    while True:
        Q = 1 << p
        al = ah = Q
        bl = isqrt(Q*Q // 2)
        bh = bl+1
        tl = th = Q//4
        step = 1
        while step < p:
            lo, hi = max(0,al-bh), ah-bl
            tl -= ceildiv(step*hi*hi, 4*Q)
            th -= step*lo*lo // (4*Q)
            al, ah, bl, bh = ((al+bl)//2, (ah+bh+1)//2,
                              isqrt(al*bl), isqrt_up(ah*bh))
            step *= 2
        tmin = tl - ceildiv(step*(ah-bl)**2, 2*Q)
        if tmin > 0:
            lower = 10**q * bl*bl // (Q*th)
            upper = 10**q * ah*ah // (Q*tmin)
            if lower == upper:
                return lower
        p *= 2

@cache
def series(k):
    """Use the factorial definition, independently of the merge formulas."""
    return sum(F((-1)**i*(A+B*i)*factorial(6*i),
                 factorial(3*i)*factorial(i)**3*R**(3*i)) for i in range(k+1))

def parts(x, lam):
    mask = (1<<lam)-1
    return [(x>>i)&mask for i in range(0, x.bit_length(), lam)]



CAP = F(1,60)-F(1,2**14)

def project(x, y, P, G, lam, c):
    """Enumerate the selected diagonals, then check their lift with full xy."""
    xs,ys = parts(x,lam),parts(y,lam)
    b = min(len(xs),len(ys)).bit_length()
    a = max(0,(P-lam-b-c)//lam)
    e = min(len(xs)+len(ys)-1,ceildiv(P+G,lam))
    s = sum((xi*ys[j])<<((i+j)*lam) for i,xi in enumerate(xs)
            for j in range(max(0,a-i),min(len(ys),e-i)))
    scale = 1 << P
    modulus = scale<<G
    omitted = (x*y-s)%modulus
    assert (omitted << c) < scale
    return F(s%modulus,scale)


def slices(x,y,P,G,lam,c):
    xs = parts(x,lam)
    f = lam+(len(xs)-1).bit_length()+c
    mod = 1 << (G+f)
    z = [(y >> (P-i*lam-f) if P>=i*lam+f else y << (i*lam+f-P)) % mod
         for i in range(len(xs))]
    return F(sum(a*b for a,b in zip(xs,z))%mod,1<<f)

def dist(q,H):
    return min(q%H,H-q%H)

def decide(q,H,E,loss):
    if dist(q,H)>=E+loss:
        return 'accept'
    return 'retry' if dist(q,H)<E-loss else 'fallback'

def compare(x,y,P,G,lam,w,rho=None):
    D2,U = 1<<P,1<<G
    H = F(U,10**w)
    E = min(CAP,F(x+1+2*y,2*D2)) if rho is None else (rho*(x+2)+2*y)/D2
    # Independently compute the low product without forming x1*y1.
    i = (P+G)//2
    j = P+G-i
    x1,x0 = divmod(x,1<<i)
    y0 = y%(1<<j)
    low = (x0*y+((x1*y0)<<i))%(U*D2)
    assert low == x*y%(U*D2)
    v = F(low,D2)
    exact = v//H if dist(v,H)>=E else None
    c = lam+17
    loss = F(1,1<<c)
    state = []
    for screen in (project,slices):
        q = screen(x,y,P,G,lam,c)
        assert 0 <= (v-q)%U < loss
        how = decide(q,H,E,loss)
        if how=='accept':
            assert q//H==exact
        if how=='retry':
            assert exact is None
        if how=='fallback':
            assert abs(dist(v,H)-E)<=2*loss
        state.append(how)
    return tuple(state),exact,dist(v,H)-E

def arithmetic(N,w,G=None):
    lam = (N+1).bit_length()
    if G is None:
        G = lam+4*w+8
    n = N-1
    U = 1<<G
    P = 128*ceildiv(ceildiv(3321929*n,10**6)+2*G+16,128)-G
    K = ceildiv(P+64,47)-1
    assert K+1<=16384 and G>w and G>=8
    t = (C<<P)/series(K)
    x = (2*t.numerator+t.denominator)//(2*t.denominator)
    y = (1+isqrt(4*D*10**(2*n)*U*U))//2
    target = F(x*y,1<<P)
    s0,s1 = sorted((series(K),series(K+1)))
    rad = C**2*D*U**2*10**(2*n)
    E = min(CAP,F(x+1+2*y,1<<(P+1)))
    assert ((target-E)*s1)**2 < rad < ((target+E)*s0)**2
    state,exact,_ = compare(x,y,P,G,lam,w)
    if exact is not None:
        assert exact == agm(n+w)%10**w
    for rho in (F(33,64),F(65,64)):
        R2 = (rho*(x+2)+2*y)/(1<<P)
        assert R2 < F(1,25)
        assert ((target-R2)*s1)**2 < rad < ((target+R2)*s0)**2
        _,extra,_ = compare(x,y,P,G,lam,w,rho)
        if extra is not None:
            assert extra==agm(n+w)%10**w
    return state

def check_thresholds():
    counts = Counter()
    for H in (F(16,5),F(64,125),F(2048,625)):
        for base in (-H,F(0),H):
            for sign in (-1,1):
                for E in (CAP,F(1031,65536)):
                    for loss in (F(1,2**19),F(1,2**33)):
                        for a in range(-12,13):
                            q = base+sign*(E+a*loss/4)
                            for j in range(8):
                                v = q+j*loss/8
                                rule = decide(q,H,E,loss)
                                raw = v//H if dist(v,H)>=E else None
                                if rule=='accept':
                                    assert raw==q//H
                                if rule=='retry':
                                    assert raw is None
                                if rule=='fallback':
                                    assert abs(dist(v,H)-E)<=2*loss
                                counts[rule]+=1
                        for j in range(8):
                            assert decide(base+sign*j*loss/8,H,E,loss)=='retry'
    assert len(counts)==3
    print("Threshold tests",sum(counts.values()),dict(counts))
    # Manufactured integer inputs with a genuine fallback in both screens.
    # They are NOT Chudnovsky factors. Only the projection logic is tested.
    m = 51
    x = 32*(2**(2*m-1)-2**m+1)+1
    y = (2**(2*m-1)+2**m+2)//2
    st,answer,gap = compare(x,y,111,17,5,1)
    assert gap==F(30,2**112) and st==('fallback','fallback') and answer==0
    print("Synthetic fallback",st,"exact answer",answer)

def check_factors():
    assert F(C,2*13500000)+F(50001,100000)*F(101,65536)+F(1,1<<72)+F(1,1<<45)<CAP
    assert F(314,10000) < F(C,A) < F(C,1)/series(1) < F(3141,100000)
    assert 10**21306<2**70777 and F(70777,21306)<F(33219281,10**7)
    assert 9*(2**25-1)>27*10**7
    assert F(204,65536)<F(1,256) and F(3,256)<F(C,2*A)
    assert 9*(2**26-1)>38*10**7
    assert F(3,2**15)<F(C,64*A)
    assert 1+(4*F(65,64)+404)/1024<2
    assert F(1,2)+F(2,2**8)+F(1,2**70)<F(33,64)
    for r in (33,65):
        for q in (33,65):
            for d in (10,20,100,200,10000,20000):
                assert (r-d*q)%2==1 and (r+d*q)%2==1
    assert series(1)>13500000
    schedules, stress = Counter(), Counter()
    for n in range(1,129):
        for w in (1,2,5,12):
            schedules[arithmetic(n,w)]+=1
            for g in (max(8,(10**w).bit_length()),max(9,(10**w).bit_length()+1)):
                stress[arithmetic(n,w,g)]+=1
    for n,w in [(761,1),(761,2),(755,7),(178,23)]:
        schedules[arithmetic(n,w)]+=1
    stress[arithmetic(4,12,35)]+=1
    print("Initial guard",sum(schedules.values()),dict(schedules))
    print("Smaller guards",sum(stress.values()),dict(stress))

def check_optimized():
    from pathlib import Path
    lines = Path(__file__).with_name("native_result.txt").read_text().splitlines()
    record = dict(line.split("=",1) for line in lines if line.startswith(("x=","y=","ordinary_")))
    x,y = int(record["x"]),int(record["y"])
    Y = D*10**354*2**216
    assert y+1==(isqrt(4*Y)+1)//2
    assert (100000*y+50008)**2<10**10*Y<(100000*y+50009)**2
    assert abs(x-(C<<788)/series(18))<=1
    V = F(x*y,2**788)
    E = min(CAP,F(x+1+2*y,2**789))
    assert ((V+E)*series(18))**2<C**2*Y<((V+F(1,60))*series(19))**2
    for rho in (F(33,64),F(65,64)):
        R2 = (rho*(x+2)+2*y)/2**788
        assert ((V+R2)*series(19))**2>C**2*Y
        for w in (12,23):
            state,answer,_ = compare(x,y,788,108,8,w,rho)
            assert answer==agm(177+w)%10**w
    truth = agm(177+12)%10**12
    assert truth==int(record["ordinary_12_digit_result"])==559644622948
    print("Optimized root example verified by exact inequalities, 12 digits",truth)

def factors(i):
    return (6*i-5)*(2*i-1)*(6*i-1), J*i**3

def Q(j):
    l, threes = j, 0
    while l:
        l, r = divmod(l,3)
        threes += r
    return (1 << (18*j-3*j.bit_count()))*D**(3*j)//3**threes

def check_tree():
    assert 53360**300 > 2**4711 and 10**1000000 < (1<<3321929)
    assert J == 2**15*D**3//3
    primes = [i for i in range(2,1025) if all(i%j for j in range(2,isqrt(i)+1))]
    for n in range(1,129):
        den = prod(factors(i)[1] for i in range(1,n+1))
        for p in primes:
            if p == 2 or p>n:
                continue
            a = p
            while a<=n:
                # Independently count zeros in a complete period.
                hits = [i for i in range(1,a+1) for v in (6*i-5,2*i-1,6*i-1) if v%a==0]
                assert hits == ([ceildiv(a,2)] if p==3 else
                                [ceildiv(a,6),ceildiv(a,2),ceildiv(5*a,6)])
                den, rem = divmod(den,p**(len(hits)*(n//a)))
                assert rem == 0
                a *= p
        assert Q(n)==den and (series(n)*den).denominator==1
        assert Q(2*n) % Q(n)**2 == 0
    H = [series(r)*R**(3*r) for r in range(32)]
    assert all(h.denominator==1 for h in H)
    count, exceptions, first = 0, 0, None
    for t in [1,2,4,8,16,32]:
        for l in range(0,1025-t):
            h = l+t
            pn,qn,T = 1,1,0
            left = {}
            for i in range(l+1,h+1):
                p,q = factors(i)
                pn *= p
                qn *= q
                T = T*q+(-1)**i*(A+B*i)*pn
                left[i] = pn
            assert T
            reduced = qn//gcd(T,qn)
            for p in primes:
                if p<=12*t or R%p==0:
                    continue
                k = (l//p+1)*p
                if k>h:
                    continue
                count += 1
                r = h-k
                assert pn%p and qn%p**3 == 0
                assert (24**r*T - (-1)**k*left[k]*factorial(r)**3*H[r].numerator)%p==0
                if H[r].numerator%p:
                    assert reduced%p**3==0
                else:
                    exceptions += 1
                    if not first:
                        first = (l,h,p,k,r)
                    assert T%p==0
    print("128 exact prefix checks. Congruences:",count,"exceptions:",exceptions,
          "first (l,h,p,k,r):",first)



def check_shifts():
    # Enumerate the common shifts. Compare actual incidences to the
    # residue condition s = k+r mod t, including incomplete ends.
    count, mass, blocks = 0,0,0
    for K in (31,64,127,256,512):
        primes = [i for i in range(13,K+1) if R%i and all(i%j for j in range(2,isqrt(i)+1))]
        shifts = 1 << (K.bit_length()-1)
        for j in range(K.bit_length()):
            t = 1 << j
            eligible = [p for p in primes if p>12*t]
            events = Counter()
            for p in eligible:
                for r in range(t):
                    if (series(r)*R**(3*r)).numerator%p:
                        continue
                    for k in range(p,K+1,p):
                        if t<=k+r<=K:
                            events[(k+r)%t]+=1
            volume = {}
            for l in range(0,K+1-t):
                pn,qn,T = 1,1,0
                for i in range(l+1,l+t+1):
                    p,q = factors(i)
                    pn *= p
                    qn *= q
                    T = T*q+(-1)**i*(A+B*i)*pn
                a = F(T,qn)
                exc = sum(l//p<(l+t)//p and T%p==0 for p in eligible)
                volume[l] = (a.numerator.bit_length(),a.denominator.bit_length(),exc)
            freq, lengths = 0,[0,0]
            for s in range(shifts):
                left = range(s%t,K+1-t,t)
                if t>1:
                    assert all(l%(t//2)==s%(t//2) and (l+t//2)%(t//2)==s%(t//2) for l in left)
                hits = sum(volume[l][2] for l in left)
                assert hits==events[s%t]
                freq += hits
                for idx in (0,1):
                    lengths[idx] += sum(volume[l][idx] for l in left)
                count+=1
                blocks+=len(left)
            assert freq*t==sum(events.values())*shifts
            for idx in (0,1):
                assert lengths[idx]*t==shifts*sum(pair[idx] for pair in volume.values())
            mass+=freq
    assert mass
    print("Shift/width checks",count,"selected nodes",blocks,"exceptional incidences",mass)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_tree()
    check_shifts()
    check_thresholds()
    check_factors()
    check_optimized()
    print("PASS")
