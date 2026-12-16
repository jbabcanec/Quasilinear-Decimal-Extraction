"""Certified direct decimal windows by shared prime groups, experimental.

The implementation demonstrates the arithmetic. Python dictionaries,
Fraction, pow and the in-memory sieve do not model the sequential cost proof.
No digits before the requested window are generated or loaded.
"""
import argparse
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction
from math import isqrt
import json
import sys

from euler_rows import euler_batch

# (A,a,sign,c2,c5,b2,b5,ratio sign). After shifting by 10^n the term
# is sign * parity^t * 2^(n+c2-b2*t) * 5^(n+c5-b5*t) / (A+a*t).
BBP = [(1,8,1,2,0,4,0,1), (1,2,-1,-1,0,4,0,1),
       (5,8,-1,0,0,4,0,1), (3,4,-1,-1,0,4,0,1)]
THREE = [(1,2,1,4,-1,0,2,-1), (1,4,-1,-1,-1,10,4,-1),
         (1,2,1,-4,-2,10,4,-1), (3,4,-1,-6,-3,10,4,-1),
         (1,4,1,1,-2,6,8,-1), (1,2,1,-1,-4,6,8,-1),
         (3,4,1,-2,-6,6,8,-1)]


def primes_to(u):
    flags = bytearray([1])*(u+1)
    for p in range(3,isqrt(u)+1,2):
        if flags[p]:
            flags[p*p::2*p] = bytes((u-p*p)//(2*p)+1)
    return [p for p in range(3,u+1,2) if flags[p]]


def tree(nodes):
    """Balanced sum of disjoint-denominator fractions as integer pairs."""
    if not nodes:
        return 0,1
    while len(nodes)>1:
        level=[]
        for i in range(1,len(nodes),2):
            a,b=nodes[i-1]
            c,d=nodes[i]
            level.append((a*d+b*c,b*d))
        if len(nodes)%2:
            level.append(nodes[-1])
        nodes=level
    return nodes[0]


def prime_fraction(A,a,count,R,primes,limit,U,last_weight):
    """One coefficient per prime. Walk backwards to avoid inverses of R."""
    nodes=[]
    for p in primes:
        if p>limit:
            break
        first=(-A*pow(a,-1,p))%p
        if first>=count:
            continue
        q=p
        while q*p<=U:
            q*=p
        k=first+((count-1-first)//p)*p
        weight=last_weight(k,q)
        step=pow(R,p,q)
        num=0
        for j in range(k,-1,-p):
            rest=A+a*j
            power=1
            while rest%p==0:
                rest//=p
                power*=p
            num=(num+weight*(q//power)*pow(rest,-1,q))%q
            weight=weight*step%q
        nodes.append((num,q))
    x,y=tree(nodes)
    return x%y,y


def group_primes(A,a,R,length,blocks,primes,stats):
    """Build exactly one rational tree per distinct large-prime itinerary."""
    groups=defaultdict(list)
    last=A+a*(blocks*length-1)
    if last>=length*length:
        raise ArithmeticError("large primes may repeat within a denominator")
    cuts=set(range(length,last+1,length))
    for j in range(blocks+1):
        for c in range(1,last//length+1):
            cuts.add((A+a*j*length+c-1)//c)
    cuts=sorted(cuts)
    for p in primes:
        if p<=length:
            continue
        if p>last:
            break
        k=(-A*pow(a,-1,p))%p
        if k>=length*blocks:
            continue
        key=(p%a,bisect_right(cuts,p))
        groups[key].append((pow(R,length-1-k%length,p),p))
    by_block=[[] for _ in range(blocks)]
    states=[]
    for entries in groups.values():
        p=entries[0][1]
        k=(-A*pow(a,-1,p))%p
        itinerary=[(j//length,(A+a*j)//p) for j in range(k,length*blocks,p)]
        mass=sum(p.bit_length() for _,p in entries)
        stats["prime_leaves"]+=len(entries)
        stats["separate_leaves"]+=len(entries)*len(itinerary)
        stats["separate_bits"]+=mass*len(itinerary)
        stats["shared_bits"]+=mass
        v,mod=tree(entries)
        steps={j2-j for (j,_),(j2,_) in zip(itinerary,itinerary[1:])}
        if len(steps)>2:
            raise ArithmeticError("too many distinct strides")
        ratios={d:pow(R,d*length-1,mod) for d in steps}
        idx=len(states)
        states.append([v%mod,mod,ratios])
        prev=None
        for j,c in itinerary:
            by_block[j].append((idx,0 if prev is None else j-prev,c))
            prev=j
    stats["atoms"]+=len(states)
    return states,by_block


def cutoff(f,n,G):
    A,a,sign,c2,c5,b2,b5,parity=f
    begin=min((n+c)//b+1 for c,b in ((c2,b2),(c5,b5)) if b)
    begin=max(0,begin)
    # 2.3219 < log2(5) < 2.3220. Stop when the first omitted
    # numerator has magnitude below 2^(-G-4). More terms are allowed.
    def enough(t):
        x=n+c2-b2*t+G+4
        y=n+c5-b5*t
        return 10000*x+(23220 if y>=0 else 23219)*y<0
    lo,hi=begin,begin+1
    while not enough(hi):
        hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if enough(mid):
            hi=mid
        else:
            lo=mid
    return begin,hi


def merge(left,right,states,scale):
    """Both denominators contain Q. Only the exclusive atoms are missing."""
    x,dx,ix,nx=left
    y,dy,iy,ny=right
    def product(indices):
        return tree([(0,states[i][1]) for i in indices])[1]
    a,b=product(ix-iy),product(iy-ix)
    if dx*b!=dy*a:
        raise ArithmeticError("inconsistent block supports")
    return x*b*scale**ny+y*a,dx*b,ix|iy,nx+ny


def family(f,n,G,primes,U,length,stats):
    A,a,sign,c2,c5,b2,b5,parity=f
    R=parity*(2**b2)*(5**b5)
    begin,end=cutoff(f,n,G)
    blocks=(end-begin+length-1)//length
    end=begin+blocks*length
    starts=[A+a*(begin+i*length) for i in range(blocks)]

    def word(k,q):
        return sign*(parity if k&1 else 1)*pow(2,n+c2-b2*k,q)*pow(5,n+c5-b5*k,q)%q
    words=Fraction(*prime_fraction(A,a,begin,R,primes,A+a*begin,U,word))
    states,events=group_primes(starts[0],a,R,length,blocks,primes,stats)
    D=-R
    C=D+1
    K=(abs(C)-1).bit_length()
    d=(abs(C)*starts[0]//(a*length)).bit_length()-1
    # For small finite inputs the geometric tail alone suffices.
    if d<=K:
        d=abs(C).bit_length()-1
    r=(K*length+8+d-1)//d
    corrections=euler_batch(starts,a,D,r,U,primes,stats)
    stats["blocks"]+=blocks
    stack=[]
    scale=R**length
    for A0,row,h in zip(starts,events,corrections,strict=True):
        nodes=[prime_fraction(A0,a,length,R,primes,length,U,
                              lambda k,q: pow(R,length-1-k,q))]
        for idx,step,c in row:
            v,mod,ratios=states[idx]
            if step:
                v=v*ratios[step]%mod
                states[idx][0]=v
                stats["transitions"]+=1
            s=(-v*pow(mod,-1,c))%c if c>1 else 0
            nodes.append(((v+s*mod)//c,mod))
        x,y=tree(nodes)
        # The infinite weighted block minus its tail approximates the
        # finite block. Recover the missing integer *before* shifting.
        approx=Fraction((-1)**(length-1)*D**length,C*A0)*h
        x+=y*round(approx-Fraction(x,y))
        node=(x,y,{idx for idx,_,_ in row},1)
        while stack and stack[-1][3]==node[3]:
            node=merge(stack.pop(),node,states,scale)
        stack.append(node)
    node=stack.pop()
    while stack:
        node=merge(stack.pop(),node,states,scale)
    core=Fraction(node[0],node[1])
    t=end-1
    core*=sign*(parity if t&1 else 1)*Fraction(2)**(n+c2-b2*t)*Fraction(5)**(n+c5-b5*t)
    return words+core%1


def extract(position,formula="bbp",guard=96):
    if position<1 or guard<1 or formula not in ("bbp","three"):
        raise ValueError("invalid position, guard or formula")
    families=BBP if formula=="bbp" else THREE
    n=position-1
    stats=defaultdict(int)
    while True:
        stats["passes"]+=1
        L=(position+1).bit_length()
        J=max(64,(L+(L+1).bit_length()-1)//(L+1).bit_length())
        bound=max(f[0]+f[1]*cutoff(f,n,guard)[1] for f in families)
        length=max((position+J-1)//J,isqrt(bound)+17,16)
        U=bound+16*length
        primes=primes_to(U)
        total=sum(family(f,n,guard,primes,U,length,stats) for f in families)%1
        window=total*10**12
        digit=window.numerator//window.denominator
        margin=Fraction(10**12,2**guard)
        if digit+margin<window<digit+1-margin:
            stats.update(guard=guard,block_length=length)
            return f"{digit:012d}",dict(stats)
        # One ordinary pass, then the conservative irrationality-measure
        # schedule. An optional low-precision test gets a 96-bit retry first.
        guard=96 if guard<96 else max(2*guard,32*(position+13))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("position",type=int)
    parser.add_argument("--formula",choices=["bbp","three"],default="bbp")
    parser.add_argument("--guard",type=int,default=96)
    args=parser.parse_args()
    digits,info=extract(args.position,args.formula,args.guard)
    print(digits)
    print(json.dumps(info),file=sys.stderr)
