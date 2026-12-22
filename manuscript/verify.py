"""Finite checks for the spectral geometric mean note. Python 3 with SymPy and mpmath."""
import json
import sympy as sy
import mpmath as mp
if not __debug__:
    raise RuntimeError("Run with assertions enabled")
u,v,x,y,t,a,b,k,m,z,L,D=sy.symbols("u v x y t a b k m z L D", real=True)
H=u**2*x**2+v**2*y**2+t*u*v*(x**2+y**2)
W=u*v*(x**2-y**2)
identities=[
 (u**2+v**2+2*t*u*v)*(u**2*x**4+v**2*y**4+2*t*u*v*x*x*y*y)-H**2-(1-t*t)*W**2,
 H**2+(1-t*t)*W**2-(1-t*t)*(H+t*W)**2-(t*H-(1-t*t)*W)**2,
 ((a-b)**2+4*z*z)*a*b-z*z*(a+b)**2-(a-b)**2*(a*b-z*z),
 (L*D+t)**2-(L**2-1)*(D**2-1)-(L+t)**2-(D-1)*(D+1+2*t*L),
 (1-z**2)**2-4*(1-x**2)*(x**2-z**2)-(1+z**2-2*x**2)**2,
 (k+2-a)*(a+1)-2*(k+1)-(a-1)*(k-a),
 (k+2-2*m)*(k+a)-a*(k+2-a)-(a-m)**2-(k*(k+2)-2*m*k-m*m),
 x*(x*x+3)-(3*x*x+1)-(x-1)**3]
for p in identities:
    assert sy.expand(p)==0
mp.mp.dps=100
def root(A):
    vals,U=mp.eigh(A)
    assert min(vals)>0
    return U*mp.diag([mp.sqrt(q) for q in vals])*U.H
def tr(A):
    return sum(A[i,i] for i in range(A.rows))
def quotient(R,A,B):
    S=root(A)
    T=S**-1
    X=root(T*root(S*B*S)*T)
    return tr(R*X*A*X)/mp.sqrt(tr(R*A)*tr(R*B))
def family(k,N):
    m=mp.sqrt(2*k*(k+1))-k
    p=(m-1)/(k-1)
    v=mp.matrix([mp.sqrt(p),mp.sqrt(1-p),0])
    R=mp.diag([k,1,1])
    T=(R+mp.eye(3))**-1
    w=T*v/tr(v.T*T*v)-v
    e=w/mp.norm(w)
    h=mp.matrix([0,0,1])
    X=v*v.T+N*(e+h)*(e+h).T/2+(e-h)*(e-h).T/(2*N)
    vN=v+2*w/N
    C=vN*vN.T+mp.eye(3)/N**4
    return quotient(R,X**-1*C*X**-1,X*C*X)
rows=[]
for K in [2,4,9,19,99]:
    k=mp.mpf(K)
    target=3*k+2-2*mp.sqrt(2*k*(k+1))
    values=[family(k,mp.mpf(N)) for N in (10,100,1000,10000)]
    assert all(s<r for s,r in zip(values,values[1:]+[target]))
    assert 0<target-values[-1]<target/1000
    rows.append([K,mp.nstr(target,14),[mp.nstr(q,14) for q in values]])
threshold=[]
for density in ('0.87','0.90','0.95','0.99'):
    d=mp.mpf(density)
    z=mp.sqrt(2*d*d-1)
    R=mp.matrix([[1+z,-mp.sqrt(d*d-z*z)],[-mp.sqrt(d*d-z*z),1-z]])
    for delta in ('-0.001','0','0.001'):
        r=2*mp.sqrt(1-d*d)+mp.mpf(delta)
        D=mp.mpf('0.0001')
        g=mp.sqrt(1-(1-r*r)*mp.cosh(D)**2)
        A=mp.matrix([[mp.exp(D),g],[g,mp.exp(-D)]])
        B=mp.matrix([[mp.exp(-D),g],[g,mp.exp(D)]])
        q=quotient(R,A,B)
        assert (q>1)==(delta=='0.001')
        threshold.append([density,delta,mp.nstr(q-1,12)])
qubit=[]
for d in map(mp.mpf,['0','0.1','0.5','0.9','0.99','1']):
    e=mp.mpf('1e-7')
    R=mp.matrix([[1,-d],[-d,1]])
    A=mp.matrix([[1+e,d],[d,d*d+e]])
    Y=mp.diag([1,e**2])
    q=quotient(R,A,Y*A*Y)
    if d==1:
        assert q>2000
    else:
        assert abs(q*mp.sqrt(1-d*d)-1)<mp.mpf('0.00002')
    qubit.append([str(d),mp.nstr(q,14)])
print(json.dumps(dict(exact_polynomial_identities=len(identities),decimal_precision=mp.mp.dps,
    dimension_three_k_target_values_N_10_100_1000_10000=rows,
    threshold_density_offset_excess=threshold,qubit_delta_value=qubit,
    rounding="mpmath arithmetic at 100 decimal digits, display 14 significant digits (12 for excess), no interval enclosures"),indent=2))
