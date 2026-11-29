"""Run with the unchanged 57D archive: python verify.py [proof.tar.xz].

This checks the 55D transport arithmetic and the identity of all reused 57D
inputs. It is not a replacement for the source certificate's run_all.py --full.
Only the Python standard library is required for this transport replay.
"""
import hashlib
from fractions import Fraction as Q
from math import factorial as fac
import json
import pathlib
import sys
import tarfile


if not __debug__:
    raise RuntimeError("Run with assertions enabled")
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

ARCHIVE_SHA = "e3951cc4ac0432acc085a38885516fc108475960da56220ae921a3382cfae1bf"
PACKET = {
    "geometry/THEOREM.md": "415ee1561dbf1cdd620a0e28db29d1b2eb69300acb82efa59c8f54789b16237a",
    "geometry/dim57/frozen.json": "a6a9266ab9787491298805ad9f6ce029504363fde2ff99ff49055a85751f93f9",
    "geometry/dim57/main_trace.bin": "e4801be997f25864c7f04c3c916677bc4dd2b9b607ce92607d509dae1f1216b2",
    "scalar/repaired.json": "98c25da9be7e3a4ba488899bb3bd04eeb67cf3f9ccb5f7519ce9c0d498c56da3",
    "scalar/annular_certificate.json": "52eab8e17725f51644be1facc8f9edcbf070c43ea6a120957d1f776abeb8aabc",
    "scalar/caps/result.json": "94a18d0e15a518446f46f3461cf99c860c1db18cf0da7c15d2c1689d6882af61",
    "scalar/caps/density_result.json": "f76266996da2bc505941f5aa5d7b9202feb437ade8ffc03a8fd8cf41e668e058",
}
D = 10**90


def moment_interval(coefficients, alpha_num, alpha_den):
    """Enclose sum_j coefficients[j]*(alpha)_j under the denominator D."""
    rising_num = rising_den = 1
    lo = hi = 0
    for j, c in enumerate(coefficients):
        if j:
            rising_num *= alpha_num + (j - 1)*alpha_den
            rising_den *= alpha_den
        x, sep, y = c.partition("/")
        u, v = int(x), int(y) if sep else 1
        assert v > 0
        q, r = divmod(D*u*rising_num, v*rising_den)
        lo += q
        hi += q + bool(r)
    return lo, hi


def rise(a, n):
    z = Q(1)
    for j in range(n):
        z *= a + j
    return z


def sphere_mean(k, D, n):
    if k % 2:
        return Q(0)
    j = k//2
    lam = Q(D - 2, 2)
    alpha = Q(n, 2)
    beta = Q(D - n, 2)
    G_at_one = rise(2*lam, k)/fac(k)
    closed = rise(lam, j)*rise(beta, j)/(fac(j)*rise(alpha,j)*G_at_one)
    # Check the same angular integral by literal Gegenbauer expansion.
    expanded = Q(0)
    for i in range(j+1):
        m=j-i
        coefficient = Q((-1)**i*2**(2*m), fac(i)*fac(2*m))*rise(lam,k-i)
        expanded += coefficient*rise(Q(1,2),m)/rise(alpha,m)
    assert expanded/G_at_one == closed and closed > 0
    return closed


def new_origin(kernel, n):
    d = kernel["dimension"]
    co = list(map(Q, kernel["co"]))
    assert len(co) == len(kernel["B"]) == 30
    assert min(co) > 0 and sum(co) == Q(kernel["q"])
    M = [[Q(0),Q(0)],[Q(0),Q(0)]]
    for k,b in enumerate(kernel["B"]):
        B = [[Q(x) for x in r] for r in b]
        assert B[0][1] == B[1][0] and B[0][0] >= 0 and B[1][1] >= 0
        assert B[0][0]*B[1][1] >= B[0][1]**2
        a = co[k]*sphere_mean(k,d,n)
        for i in range(2):
            for j in range(2):
                M[i][j] += a*B[i][j]
    p,r=M[0]
    _,q=M[1]
    det = p*q - r*r
    assert p>0 and det>0
    x,y=map(Q,kernel["z"])
    s=(q*x*x-2*r*x*y+p*y*y)/det
    assert 0<s<Q(kernel["s"])
    return s


def pi_lower():
    def atan_inverse(q,N):
        return sum((Q((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(N)),Q(0))
    # Even number of terms rounds down; odd number rounds up.
    L=16*atan_inverse(5,40)-4*atan_inverse(239,41)
    cut=Q(314159265358979323846264338327950288419716939937510,10**50)
    assert L>cut>3
    return cut


def main(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == ARCHIVE_SHA
    data = {}
    with tarfile.open(path, "r:xz") as archive:
        for name,digest in PACKET.items():
            a=archive.getmember(name)
            assert a.isfile()
            b=archive.extractfile(a).read()
            assert hashlib.sha256(b).hexdigest()==digest, name
            data[name]=b
    r=json.loads(data["scalar/repaired.json"])
    k=json.loads(data["geometry/dim57/frozen.json"])
    c=json.loads(data["scalar/caps/result.json"])
    parent=json.loads(data["scalar/caps/density_result.json"])
    assert r["dimension"]==k["dimension"]==parent["dimension"]==57
    assert r["degree"]==71 and len(r["Q"])==len(r["P"])==72
    assert r["Q"][0]=="1" and r["x_convention"]=="pi*r^2" and r["contact_x"]=="25"
    assert len(c["rows"])==621 and c["rows"][0]["l"]=="25" and c["rows"][-1]["r"]=="180"
    assert all(p["r"]==q["l"] for p,q in zip(c["rows"],c["rows"][1:]))
    E=Q(parent["new_budget"])
    assert E==Q(c["budget"]) and E>=0
    results=[]
    for n,upper in [(55,Q("3.63329064e-8")),(56,Q("2.36711274e-8"))]:
        L,U=moment_interval(r["Q"],57-n,2)
        L2,U2=moment_interval(r["P"],n,2)
        low,high=Q(max(L,L2),D),Q(min(U,U2),D)
        assert 0<low<=high
        s=new_origin(k,n)
        a=(Q(r["P"][0])+s+E)/low
        if n==55:
            assert Q(4*fac(28)**2*25**55,fac(56)**2)*a**2/pi_lower()<upper**2
        else:
            assert Q(25,4)**28*a/fac(28)<upper
        results.append(dict(dimension=n,scope="all packings",upper=str(upper),
                            fourier_moment_interval_numerators=[str(L),str(U)],
                            spatial_moment_interval_numerators=[str(L2),str(U2)],
                            moment_denominator=str(D),new_origin_charge=str(s)))
    print(json.dumps(results,indent=2))


if __name__ == "__main__":
    default = pathlib.Path(__file__).resolve().parent.parent / "general57_pc29_geomfix_20261117" / "proof.tar.xz"
    main(pathlib.Path(sys.argv[1]) if len(sys.argv)>1 else default)
