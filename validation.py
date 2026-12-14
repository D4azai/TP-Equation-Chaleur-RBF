"""Validation complémentaire : noyaux, raffinements et stabilité."""
import csv
import warnings
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import solve, LinAlgWarning
from tp_chaleur_rbf import D, T_MAX, u_initiale
from distributions import nodes
from experiences import grid, exact

def matrices(p, q, c, kernel):
    dx=p[:,None,0]-q[None,:,0]
    dt=p[:,None,1]-q[None,:,1]
    s=dx**2+dt**2
    if kernel=="MQ":
        v=np.sqrt(s+c*c); g=.5/v; h=-.25/v**3
    elif kernel=="IMQ":
        v=(s+c*c)**(-.5); g=-.5*(s+c*c)**(-1.5); h=.75*(s+c*c)**(-2.5)
    else:
        v=np.exp(-s/c**2); g=-v/c**2; h=v/c**4
    return v, 2*dt*g-D*(2*g+4*dx**2*h)

def run(nx,nt,c,kernel="MQ",kx="uniforme",kt="uniforme",method="direct"):
    X,T=np.meshgrid(nodes(nx,0,2,kx),nodes(nt,0,T_MAX,kt))
    q=np.column_stack((X.ravel(),T.ravel()))
    V,A=matrices(q,q,c,kernel)
    ci=np.isclose(q[:,1],0)
    bc=np.isclose(q[:,0],0)|np.isclose(q[:,0],2)
    A[ci|bc]=V[ci|bc]
    F=np.zeros(len(q)); F[ci]=u_initiale(q[ci,0])
    P,L=matrices(grid,q,c,kernel)
    interior=(grid[:,0]>0)&(grid[:,0]<2)&(grid[:,1]>0)
    rng=np.random.default_rng(42)
    delta=rng.normal(size=len(F)); delta*=1e-8*np.linalg.norm(F)/np.linalg.norm(delta)
    row=dict(nx=nx,nt=nt,N=len(q),c=c,kernel=kernel,espace=kx,temps=kt,method=method,condition=np.linalg.cond(A))
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always",LinAlgWarning)
        try:
            if method=="direct":
                a=solve(A,F); b=solve(A,F+delta)
            else:
                a=np.linalg.lstsq(A,F,rcond=1e-10)[0]
                b=np.linalg.lstsq(A,F+delta,rcond=1e-10)[0]
            e=P@a-exact
            residual=L@a
            row.update(rmse=np.sqrt(np.mean(e**2)),max_error=np.max(abs(e)),
                       pde_rmse=np.sqrt(np.mean(residual[interior]**2)),
                       algebraic=np.linalg.norm(A@a-F)/np.linalg.norm(F),
                       amplification=np.linalg.norm(b-a)/np.linalg.norm(a)/1e-8)
        except np.linalg.LinAlgError:
            residual=np.full(len(grid),np.nan)
            row.update(rmse=np.nan,max_error=np.nan,pde_rmse=np.nan,algebraic=np.nan,amplification=np.nan)
        row["warning"]="; ".join(str(x.message) for x in w)
    return row,residual

def main():
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "svg.fonttype": "none", "figure.dpi": 150})
    Path("results").mkdir(exist_ok=True); Path("figures").mkdir(exist_ok=True)
    cases=[]
    for n in (5,7,9,11,15):
        cases.extend([("spatial",(n,7,.5)),("temporel",(9,n,.5))])
    for k in ("MQ","IMQ","GA"):
        for c in (.1,.25,.5,.75,1.):
            cases.append(("noyaux",(9,7,c,k)))
    for kx,kt in (("uniforme","uniforme"),("chebyshev","chebyshev"),("centre","initial"),("uniforme","initial")):
        for c in (.1,.25,.5,.75,1.):
            cases.append(("distribution_c",(9,7,c,"MQ",kx,kt)))
    for kx,kt in (("uniforme","uniforme"),("centre","initial")):
        for m in ("direct","svd"):
            cases.append(("stabilite",(15,11,.5,"MQ",kx,kt,m)))
    rows=[]
    for study,args in cases:
        row,_=run(*args); rows.append(dict(study=study,**row)); print(rows[-1])
    with open("results/validation.csv","w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    _,r=run(6,5,.5)
    from experiences import xx,tt
    z=np.abs(r.reshape(xx.shape)); z[0,:]=np.nan; z[:,[0,-1]]=np.nan
    fig,ax=plt.subplots()
    im=ax.pcolormesh(xx,tt,z,shading="auto")
    fig.colorbar(im,ax=ax,label="Résidu absolu EDP")
    ax.set(xlabel="x",ylabel="t",title="Résidu différentiel hors frontières")
    fig.savefig("figures/residu.svg",bbox_inches="tight"); plt.close(fig)
    for study,key,group in (("spatial","nx","kernel"),("temporel","nt","kernel"),("noyaux","c","kernel"),("distribution_c","c","espace")):
        fig,axes=plt.subplots(1,2,figsize=(9,4))
        subset=[r for r in rows if r["study"]==study]
        labels=sorted(set((r[group],r["temps"] if study=="distribution_c" else "") for r in subset))
        for label,kt in labels:
            rr=[r for r in subset if r[group]==label and (not kt or r["temps"]==kt)]
            for ax,metric in zip(axes,("rmse","condition")):
                ax.semilogy([r[key] for r in rr],[r[metric] for r in rr],"o-",label={"chebyshev":"Tchebychev", "uniforme":"Uniforme", "centre":"Centre", "MQ":"MQ", "IMQ":"IMQ", "GA":"Gaussienne"}.get(label,label)+(" / "+{"chebyshev":"Tchebychev", "uniforme":"Uniforme", "initial":"Initial"}.get(kt,kt) if kt else ""))
                ax.set(xlabel={"nx":"Nombre de points spatiaux", "nt":"Nombre d’instants", "c":"Paramètre de forme c"}[key], ylabel={"rmse":"RMSE", "condition":"Conditionnement de A"}[metric]); ax.grid(alpha=.2)
        axes[0].legend(fontsize=7); fig.tight_layout()
        fig.savefig("figures/"+study+".svg"); plt.close(fig)

if __name__=="__main__":
    main()
