"""Collocation globale espace-temps pour la chaleur 2D."""
import numpy as np
from scipy.linalg import solve
D = 0.15

def exact(p):
    x,y,t = p.T
    return 100*np.sin(np.pi*x/2)*np.sin(np.pi*y/2)*np.exp(-D*np.pi**2*t/2)

def grid(n, nt, distribution="uniforme"):
    s=np.linspace(0,1,n)
    x=2*s if distribution=="uniforme" else 1-np.cos(np.pi*s)
    return np.stack(np.meshgrid(x,x,np.linspace(0,1,nt),indexing="ij"),axis=-1).reshape(-1,3)

def matrices(p,q,c,kernel):
    d=p[:,None,:]-q[None,:,:]
    r=np.sum(d*d,axis=2)
    if kernel=="MQ":
        v=np.sqrt(r+c*c); a=.5/v; b=-.25/v**3
    elif kernel=="IMQ":
        v=(r+c*c)**(-.5); a=-.5*(r+c*c)**(-1.5); b=.75*(r+c*c)**(-2.5)
    elif kernel=="GA":
        v=np.exp(-r/c**2); a=-v/c**2; b=v/c**4
    else:
        raise ValueError(kernel)
    op=2*d[:,:,2]*a-D*(4*a+4*(d[:,:,0]**2+d[:,:,1]**2)*b)
    return v,op

def fit(n=5,nt=5,c=.5,kernel="MQ",distribution="uniforme"):
    q=grid(n,nt,distribution)
    v,A=matrices(q,q,c,kernel)
    x,y,t=q.T
    boundary=(x==0)|(x==2)|(y==0)|(y==2)
    initial=t==0
    mask=boundary|initial
    A[mask]=v[mask]
    f=np.zeros(len(q))
    f[initial]=exact(q[initial])
    f[boundary]=0
    alpha=solve(A,f)
    return q,alpha,np.linalg.cond(A),np.linalg.norm(A@alpha-f)/np.linalg.norm(f)

def predict(p,q,alpha,c=.5,kernel="MQ"):
    return np.concatenate([matrices(p[i:i+512],q,c,kernel)[0]@alpha for i in range(0,len(p),512)])
