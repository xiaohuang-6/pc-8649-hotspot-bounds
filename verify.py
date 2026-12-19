"""Check both polynomial certificates, finite skies and directional bounds.
Run python3 verify.py with NumPy. Does not download data.
"""
import numpy as np
from numpy.polynomial.legendre import Legendre as L

def alpha(t):
    k=t//2
    return 1/((k+1)*(k+1+t%2))

def certificate(t):
    k=t//2
    K=sum((2*j+1)*L.basis(j) for j in range(k+1) if t%2==0 or (k-j)%2==0)
    p=(K/K(1))**2
    if t%2:
        p*=L([.5,.5])
    assert len(p.coef)==t+1 and min(p.coef)>-1e-12
    assert abs(p.coef[0]-alpha(t))<1e-12 and abs(p(1)-1)<1e-12
    nodes=np.r_[-1.,K.roots(),1.] if t%2 else np.r_[K.roots(),1.]
    mat=np.array([L.basis(j)(nodes) for j in range(t+1)])
    rhs=np.zeros(t+1)
    rhs[0]=1
    weights=np.linalg.solve(mat[:len(nodes)],rhs[:len(nodes)])
    assert np.all(weights>0) and max(abs(mat @ weights-rhs))<1e-11
    assert abs(weights[-1]-alpha(t))<1e-12
    return p,nodes,weights

def discrete_sky(t,q):
    p,nodes,weights=certificate(t)
    weights=(1-q)*weights
    weights[-1]+=q
    xyz=[]; mass=[]
    for x,w in zip(nodes,weights):
        n=1 if abs(x)==1 else t+1
        s=np.sqrt(1-x*x)
        for a in 2*np.pi*np.arange(n)/n:
            xyz.append([s*np.cos(a),s*np.sin(a),x])
            mass.append(w/n)
    xyz=np.array(xyz)
    mass=np.array(mass)
    cos=xyz @ xyz.T
    errors=[abs(mass @ L.basis(j)(cos) @ mass-q*q) for j in range(1,t+1)]
    assert max(errors)<5e-12
    assert abs(mass[-1]-p(xyz[:,-1]) @ mass)<5e-12
    assert abs(max(mass)-alpha(t)-(1-alpha(t))*q)<5e-12
    return max(errors)

def check_random():
    rng=np.random.RandomState(8649)
    for _ in range(40):
        xyz=rng.normal(size=(24,3))
        xyz/=np.linalg.norm(xyz,axis=1)[:,None]
        mass=np.exp(2*rng.normal(size=24))
        mass/=mass.sum()
        cos=xyz @ xyz.T
        ratios=[]
        for t in range(1,9):
            ratios.append(mass @ L.basis(t)(cos) @ mass)
            p,_,_=certificate(t)
            upper=p.coef[0]+p.coef[1:] @ np.sqrt(np.maximum(ratios,0))
            assert np.max(mass-p(cos) @ mass)<1e-11
            assert np.max(p(cos) @ mass-upper)<1e-11

if __name__=='__main__':
    print('L    alpha     conditional bound for simultaneous ratios <= 0.2')
    error=0
    for t in range(1,13):
        print('%2d   %.8f   %.8f'%(t,alpha(t),alpha(t)+(1-alpha(t))*np.sqrt(.2)))
        for q in (0.,.01,.2,np.sqrt(.2),.8,1.):
            error=max(error,discrete_sky(t,q))
    check_random()
    print('PASS 72 extremal skies, 40 random skies, worst absolute power error',error)
