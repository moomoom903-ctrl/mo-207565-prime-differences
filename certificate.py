"""mo-207565: three masked certificates, using exactly three exterior receipts.

Default: rerun the arithmetic on rounded receipts, and independently check
the hidden kernels, the analytic third-difference bound and the tail.
--full: also regenerate the receipts and verify all absolute-rank anchors.
No target differences are computed. The hidden interiors are not enumerated.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, isqrt, prod

N, REF = 19_612_073, 9_803_822
RANKS = (9_775_467, 9_803_819, 9_803_826, 9_808_248, 9_808_255, 9_836_608)
A, L0, L1, R0, R1, B = (175_165_061, 175_700_689, 175_700_869,
                           175_786_187, 175_786_343, 176_324_021)
PHYS = (A, L0, L1, R0, R1, B)
H_L, H_R = L1-L0, R1-R0
VISIBLE = ((A, L0), (L1, R0), (R1, B))
NODES = (-6, -3, 6)
RECEIPTS = tuple(map(F, ("-28.044","-28.009","-27.910")))
E_ROUND, E_THIRD, E_HEIGHT = F("0.0005"), F("0.000052"), F("1.008")
E_SLOPE, E_TAIL, SCALE = F("0.03696"), F(4,10**27), 10**64
SLOWS = (4428,4429)
X0, X1 = RANKS[0], RANKS[-1]
MAX_LAST_PRIME = 500_000_000


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def rank_count(x):
    keys=[]; j=1
    while j <= x:
        v=x//j; keys.append(v); j=x//v+1
    cnt={v:v-1 for v in keys}
    for p in range(2,isqrt(x)+1):
        base=cnt[p-1]
        if base == cnt[p]:
            continue
        for v in keys:
            if v < p*p:
                break
            cnt[v]-=cnt[v//p]-base
    return cnt[x]


def flags(lo, hi):
    check((lo,hi) in VISIBLE,"refusing to enumerate a masked interval")
    found=bytearray(b"\x01")*(hi-lo)
    root=isqrt(hi-1)
    base=bytearray(b"\x01")*(root+1)
    for p in range(2,root+1):
        if not base[p]:
            continue
        if p*p <= root:
            base[p*p::p]=b"\x00"*((root-p*p)//p+1)
        first=max(p*p, -(-lo//p)*p)
        if first < hi:
            found[first-lo::p]=b"\x00"*((hi-1-first)//p+1)
    return found


def divceil(a,b):
    return -((-a)//b)


def times(interval, a, b):
    return interval[0]*a//b, divceil(interval[1]*a,b)


def base_kernels():
    m=N//2
    w={m:(SCALE,SCALE)}
    for i in range(m, X0-1, -1):
        w[i-1]=times(w[i],i,N-i+1)
    for i in range(m,X1):
        w[i+1]=times(w[i],N-i,i+1)
    return w


def row(w,i,t):
    """Fixed-point enclosure of w_(N+t)(i)/w_N(floor(N/2))."""
    a,b=1,1
    if t >= 0:
        for k in range(N+1,N+t+1):
            a*=k; b*=2*(k-i)
    else:
        for k in range(N+t+1,N+1):
            a*=2*(k-i); b*=k
    return times(w[i],a,b)


def ratio(a,b):
    check(0<b[0]<=b[1],"positive reference")
    return F(a[0],b[1]),F(a[1],b[0])


def mul(a,b):
    corners=[x*y for x in a for y in b]
    return min(corners),max(corners)


def bound(q):
    return max(map(abs,q))


def chk_inputs(w):
    root_lo,root_hi=SLOWS
    check(root_lo**2<N<root_hi**2,"sqrt enclosure")
    ref=w[REF]
    fine=isqrt(N*10**16)
    fine_roots=(F(fine,10**8),F(fine+1,10**8))
    # w_N(floor(N/2)) >= 1/sqrt(2(N+1)), a standard central binomial bound.
    check((3*F(ref[0],SCALE))**2*N > 2*(N+1), "w_* > 1/(3sqrt N)")
    vis_len=sum(y-x for x,y in VISIBLE)
    m=N-6
    third=F(4,1)/F("3.14159")/((m+1)*(m+3)) * (3*root_hi)*vis_len
    check(third<E_THIRD,"integral third-difference bound")
    for t in range(-1,4):
        # Both exterior tails are monotone towards their respective cut points.
        tails=max(ratio(row(w,j,t),ref)[1] for j in (X0-1,X1))
        check(tails*MAX_LAST_PRIME<E_TAIL,"exterior tails")
    for t in range(-1,4):
        ht=F(0)
        for lo,hi,H,side in ((RANKS[1],RANKS[2],H_L,-1),(RANKS[3],RANKS[4],H_R,1)):
            h=F(0); v=F(0)
            for i in range(lo,hi):
                u=ratio(row(w,i,t),ref)
                h=max(h,bound(tuple(x-1 for x in u)))
                if t < 3:
                    z=ratio(row(w,i,t+1),ref)
                    slope=mul(fine_roots,(z[0]-u[1],z[1]-u[0]))
                    v=max(v,bound(tuple(x-side for x in slope)))
            ht += H*h
            if side < 0:
                vt=H*v
            else:
                vt+=H*v
        check(ht<E_HEIGHT,"hidden heights")
        if t < 3:
            check(vt<E_SLOPE,"hidden slopes")


def get_receipt(w, lengths, t):
    ref=w[REF]
    lo=hi=0
    for i,l in lengths:
        x,y=row(w,i,t)
        if i%2:
            x,y=-y,-x
        lo+=x*l; hi+=y*l
    check(hi<0,"receipt sign")
    return F(lo,ref[0]),F(hi,ref[1])


def verify_full(w):
    for a,j in zip(PHYS,RANKS):
        check(all(a%d for d in range(2,isqrt(a)+1)), "prime endpoint")
        check(rank_count(a)==j+1,"absolute-rank anchor")
    check(rank_count(MAX_LAST_PRIME)>N+7,"tail bound on primes")
    lengths=[]
    for a,b in VISIBLE:
        first=PHYS.index(a)
        primes=[a+i for i,bit in enumerate(flags(a,b)) if bit]+[b]
        check(len(primes)==RANKS[first+1]-RANKS[first]+1,"visible ranks")
        lengths.extend((RANKS[first]+j,y-x)
                       for j,(x,y) in enumerate(zip(primes,primes[1:])))
    for t,center in zip(NODES,RECEIPTS):
        lo,hi=get_receipt(w,lengths,t)
        check(center-E_ROUND<lo<=hi<center+E_ROUND,"rounded receipt")
        a=lo*10**12; b=hi*10**12
        print(f"  t={t:+}: raw receipt in [{a.numerator//a.denominator},"
              f"{divceil(b.numerator,b.denominator)}] / 10^12")


def lagrange(a,t):
    return prod(F(t-b,a-b) for b in NODES if b!=a)


def choose(x,k):
    return comb(x,k) if x>=k else 0


def interp(t,order):
    co=[sum((-1)**(order-j)*comb(order,j)*lagrange(a,t+j)
            for j in range(order+1)) for a in NODES]
    val=sum(x*y for x,y in zip(co,RECEIPTS))
    gamma=sum(abs(choose(t-v-1,2-order)
                  -sum(c*choose(a-v-1,2) for c,a in zip(co,NODES)))
              for v in range(-6,4))
    rad=E_ROUND*sum(map(abs,co))+E_THIRD*gamma
    return val-rad,val+rad


def prove():
    # For each sign change height bounds restrict the same S.
    heights=[interp(t,0) for t in range(-1,4)]
    height_min=min(lo for lo,_ in heights)
    height_max=max(hi for _,hi in heights)
    s_bound=(-height_max-E_HEIGHT-E_TAIL,-height_min+E_HEIGHT+E_TAIL)
    ss=[s for s in range(-H_L-H_R,H_L+H_R+1)
        if (s-H_R+H_L)%4==0 and s_bound[0]<s<s_bound[1]]
    check(ss==[28],"height grid")

    slopes={}
    for t in range(-1,3):
        lo,hi=mul(SLOWS,interp(t,1))
        rad=E_SLOPE+2*SLOWS[1]*E_TAIL
        slopes[t]=(lo-rad,hi+rad)
    for start in range(-1,2):
        pos,neg=(start,start+1) if start%2 else (start+1,start)
        lo,hi=-slopes[pos][1],-slopes[neg][0]
        ds=[d for d in range(-H_L-H_R,H_L+H_R+1)
            if (d-H_R-H_L)%4==0 and lo<d<hi]
        check(ds==[-48],"slope grid")
        check(all((d-s-2*H_L)%8!=0 for s in ss for d in ds),"joint mod-8 exclusion")
        print(f"  n={N+start+1:,}: S={ss[0]}, D={ds[0]} incompatible mod 8")


def main():
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--full",action="store_true",help="also regenerate all inputs from the exterior prime intervals")
    args=parser.parse_args()
    w=base_kernels()
    chk_inputs(w)
    if args.full:
        verify_full(w)
    else:
        print("Using the 3 rounded receipts; run --full to reconstruct them.")
    prove()
    print("Verified: no triple-negative start at 19,612,073, 19,612,074, or 19,612,075.")


if __name__=="__main__":
    main()
