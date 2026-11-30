"""Independently check exported C++ CF slab witnesses, with no private GMP calls.
Example: ./zeta_cf 3 128 z3.hex && python bridge_witness.py 3 128 z3.hex
Pass --arb for Python-FLINT, otherwise public libmpfr via ctypes on LP64.
"""
import argparse
from ctypes import CDLL, Structure, POINTER, byref, c_int, c_long, c_ulong, sizeof
from ctypes.util import find_library
from math import gcd
from pathlib import Path
import sys

class Mpfr(Structure):
    _fields_=[('precision',c_long),('sign',c_int),('exponent',c_long),
              ('limbs',POINTER(c_ulong))]

def floor_zeta(z, bits, arb=False):
    if arb:
        from flint import arb as ball, ctx
        ctx.prec=bits+128
        integer=(ball(z).zeta()*(1<<bits)).floor().unique_fmpz()
        if integer is None:
            raise ArithmeticError('Arb interval crosses a dyadic boundary')
        return int(integer)
    if sizeof(c_ulong)!=8 or sizeof(c_long)!=8 or sys.byteorder!='little':
        raise RuntimeError('use --arb on a non-little-endian or non-LP64 host')
    lib=CDLL(find_library('mpfr') or 'libmpfr.so')
    lib.mpfr_init2.argtypes=[POINTER(Mpfr),c_long]; lib.mpfr_init2.restype=None
    lib.mpfr_zeta_ui.argtypes=[POINTER(Mpfr),c_ulong,c_int];lib.mpfr_zeta_ui.restype=c_int
    lib.mpfr_clear.argtypes=[POINTER(Mpfr)];lib.mpfr_clear.restype=None
    obj=Mpfr()
    lib.mpfr_init2(byref(obj),bits+128)
    from ctypes import string_at
    try:
        floors=[]
        for rounding in (3,2): # MPFR_RNDD, MPFR_RNDU
            lib.mpfr_zeta_ui(byref(obj),z,rounding)
            assert obj.sign==1 and obj.exponent==1
            nlimbs=(obj.precision+63)//64
            mantissa=int.from_bytes(string_at(obj.limbs,nlimbs*8),'little')
            floors.append(mantissa>>(64*nlimbs-obj.exponent-bits))
        if floors[0]!=floors[1]:raise ArithmeticError('increase MPFR precision')
        return floors[0]
    finally:lib.mpfr_clear(byref(obj))

def tiny(a):
    d=1<<440; n,b=a,d;p0,p1,q0,q1=0,1,1,0;cut=1<<64
    while b:
        k,r=divmod(n,b);p2=k*p1+p0;q2=k*q1+q0
        if q1 and q2>2:
            first=max(2,q1)
            if first<q2 and first<=cut:
                margin=abs(q1*a-p1*d)-cut
                assert margin>0 and 4*first**5*margin**2>d*d
        if q2>cut:return
        n,b,p0,p1,q0,q1=b,r,p1,p2,q1,q2
    raise ArithmeticError('tiny-range precision')

def check(z,top,file,arb=False):
    if not __debug__:raise RuntimeError('requires Python without -O')
    assert z in (2,3) and 128<=top<=2**27
    bits=2*top+1024
    lo=floor_zeta(z,bits,arb)
    tiny(lo>>(bits-440))
    j=64;surplus=top;slabs=0
    with open(file,encoding='ascii') as source:
        for line in source:
            a,b,p,q=line.split()
            u=min(top,j+j//2)
            assert j<top and (int(a),int(b))==(j,u), 'unexpected slab sequence'
            P,Q=int(p,16),int(q,16)
            assert P>0 and Q>1<<u and gcd(P,Q)==1
            qb=Q.bit_length();assert 2*qb<=5*j
            # The file need not record search precision: the finer original
            # dyadic enclosure lies inside every lower-precision search box.
            precision=2*u+512
            d=1<<precision; x=lo>>(bits-precision)
            neg=Q*x-P*d
            assert (max(abs(neg),abs(neg+Q))<<(u+1))<d
            surplus=min(surplus,5*j-2*qb)
            j=u;slabs+=1
    assert j==top, 'truncated bridge'
    print(f'zeta({z}): independently verified {slabs} slabs through 2^{top}, surplus {surplus}')

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('z',type=int,choices=(2,3));ap.add_argument('top',type=int)
    ap.add_argument('witness',type=Path);ap.add_argument('--arb',action='store_true')
    args=ap.parse_args();check(args.z,args.top,args.witness,args.arb)
