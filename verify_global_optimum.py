import os, sys, json, time
from fractions import Fraction as Rat
from functools import cache
from math import lcm
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

if not __debug__:
    raise RuntimeError("Use Python without -O")
SCALE = 10**12


def rows(n):
    eye = np.eye(n+1, dtype=object)
    real, imag = 630*eye[:-1], -eye[:-1]
    for idx in range(n-1):
        real[idx,idx+1] = real[idx+1,idx] = -325
    for idx in (0,n-1):
        real[idx,idx] -= 315
        imag[idx,idx] -= 80
    imag[0,n] = 160
    return eye, real, imag


@cache
def propose(n, hi):
    eye, real, imag = rows(n)
    eye = eye.astype(float)
    left = (real.astype(float)+1j*imag.astype(float))/325
    kappa = 4*(float(hi)-1)/65
    right = left-kappa*eye[:-1]
    prod = left.conj()[:,:,None]*right[:,None,:]
    diff = eye[0]-eye[n]
    base = -np.outer(diff,diff)
    mats = np.array([np.outer(eye[n],eye[n]), *prod, *(1j*prod)])
    mats = (mats+mats.conj().transpose(0,2,1))/2
    vec = np.r_[10., np.ones(n), np.full(n,6/kappa)]
    def combine(weights, stack):
        return (weights @ stack.reshape(len(vec),-1)).reshape(n+1,n+1)
    for mu in 0.1**np.arange(1., 11. if n==8 else 8.):
        for iteration in range(40):
            inv = np.linalg.inv(np.linalg.cholesky(base+combine(vec,mats)))
            deriv = inv @ mats @ inv.conj().T
            grad = -np.trace(deriv,axis1=1,axis2=2).real
            grad[0] += 1/mu
            flat = np.ascontiguousarray(deriv).reshape(len(vec),-1).view(float)
            step = np.linalg.solve(flat @ flat.T, -grad)
            dec = -step @ grad
            if dec < .01:
                break
            eig = np.linalg.eigvalsh(combine(step,deriv))
            rate = 1.
            while rate*eig[0] <= -1 or rate*step[0]/mu-np.log1p(rate*eig).sum() > -.05*rate*dec:
                rate *= .5
            vec += rate*step
    return [round(float(val)*SCALE) for val in vec]


def design(n, mid):
    cur, old = np.ones(1,complex), np.zeros(1,complex)
    for idx in reversed(range(n)):
        diag = np.array([630-1j,650-20*float(mid)-1j])[:,None]
        if idx in (0,n-1):
            diag -= 315+80j
        cur, old = (diag*cur-325**2*old).ravel(), np.tile(cur,2)
    best = int(np.argmax(abs(-160j*old/cur-1)**2))
    return format(best, f"0{n}b")


def check_dual(n, hi, vals):
    assert len(vals)==2*n+1 and all(type(val) is int for val in vals)
    assert min(vals[1:n+1])>0
    den = hi.denominator
    eye, ar, ai = rows(n)
    br, bi = den*ar-20*(hi.numerator-den)*eye[:-1], den*ai
    lr = np.array(vals[1:n+1],object)[:,None]
    li = np.array(vals[n+1:],object)[:,None]
    cr, ci = lr*br-li*bi, li*br+lr*bi
    real, imag = ar.T@cr+ai.T@ci, ar.T@ci-ai.T@cr
    real, imag = real+real.T, imag-imag.T
    diff = eye[0]-eye[n]
    real += 2*325**2*den*(vals[0]*np.outer(eye[n],eye[n])-SCALE*np.outer(diff,diff))
    prev = 1
    while len(real):
        piv = real[0,0]
        assert type(piv) is int and piv>0 and imag[0,0]==0
        xr, xi = real[1:,0], imag[1:,0]
        real = piv*real[1:,1:]-np.outer(xr,xr)-np.outer(xi,xi)
        imag = piv*imag[1:,1:]-np.outer(xi,xr)+np.outer(xr,xi)
        assert not (real%prev).any() and not (imag%prev).any()
        real, imag, prev = real//prev, imag//prev, piv


def powers(lo, hi, word):
    den = lcm(lo.denominator,hi.denominator)
    real, imag, oldr, oldi = [np.array([val],object) for val in (1,0,0,0)]
    for idx in reversed(range(len(word))):
        edge = idx in (0,len(word)-1)
        const, slope = (630-315*edge)*den, 0
        if word[idx]=="1":
            const -= 20*int((lo-1)*den)
            slope = -20*int((hi-lo)*den)
        loss = -(1+80*edge)*den
        def advance(cur, cross, old):
            out = np.convolve(cur,np.array([const,slope],object))
            out[:-1] += cross
            out[:len(old)] -= (325*den)**2*old
            return out
        newr = advance(real,-loss*imag,oldr)
        newi = advance(imag,loss*real,oldi)
        real, imag, oldr, oldi = newr, newi, real, imag
    def norm(aa,bb):
        return np.convolve(aa,aa)+np.convolve(bb,bb)
    bottom = norm(real,imag)
    real[:-1] -= 160*den*oldi
    imag[:-1] += 160*den*oldr
    return norm(real,imag), bottom


def ceiling(n, piece):
    lo,hi,vals,word = piece
    pp,qq = powers(lo,hi,word)
    def passes(gap):
        coeff = SCALE*pp-(vals[0]-gap)*qq
        return coeff[0]+sum(min(0,val) for val in coeff[1:])>0
    low, high = 0, (205350 if n==7 else 206603)*10**6
    if not passes(high):
        return None
    while high-low>1:
        mid = (low+high)//2
        if passes(mid):
            high = mid
        else:
            low = mid
    return high


def generate(n):
    def cover(lo,hi):
        assert hi-lo>Rat(1,2**48)
        mid = (lo+hi)/2
        piece = (lo,hi,propose(n,hi),design(n,mid))
        bound = ceiling(n,piece)
        if bound is not None:
            return [(bound,piece)]
        return cover(lo,mid)+cover(mid,hi)
    parts = cover(Rat(2),Rat(6))
    while len(parts)<{7:43,11:9,12:9}.get(n,0):
        idx = max(range(len(parts)),key=lambda pos: parts[pos][0])
        lo,hi,_,_ = parts.pop(idx)[1]
        mid = (lo+hi)/2
        parts[idx:idx] = cover(lo,mid)+cover(mid,hi)
    return [piece for bound,piece in parts]


def verify(table):
    assert set(table)=={str(n) for n in range(2,19)}
    for n in range(2,19):
        end, worst = Rat(2), 0
        parts = table[str(n)]
        for left,right,vals,word in parts:
            lo,hi = Rat(left),Rat(right)
            assert lo==end<hi<=6 and len(word)==n and set(word)<={"0","1"}
            check_dual(n,hi,vals)
            bound = ceiling(n,(lo,hi,vals,word))
            assert bound is not None
            worst, end = max(worst,bound), hi
        assert end==6
        print(n,len(parts),f"{worst//10**6}.{worst%10**6:06d}",file=sys.stderr)


start = time.perf_counter()
raw = sys.stdin.read() if "--check" in sys.argv else json.dumps(
    {n:generate(n) for n in range(2,19)},default=str,separators=(",",":"))
mark = time.perf_counter()
table = json.loads(raw)
verify(table)
stop = time.perf_counter()
print(sum(map(len,table.values())),len(raw),mark-start,stop-mark,stop-start,file=sys.stderr)
if "--dump" in sys.argv:
    print(raw)
