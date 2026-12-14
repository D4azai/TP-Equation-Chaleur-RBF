"""Comparaison des distributions de centres RBF."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import solve
from tp_chaleur_rbf import C, T_MAX, rbf, construire_systeme
from experiences import grid, exact

def nodes(n, a, b, kind):
    s = np.linspace(0, 1, n)
    if kind == "chebyshev":
        s = (1-np.cos(np.pi*s))/2
    elif kind == "centre":
        q = 2*s-1
        s = (1+np.sign(q)*np.abs(q)**1.7)/2
    elif kind == "initial":
        s = s**2
    return a+(b-a)*s

def main():
    Path("figures").mkdir(exist_ok=True)
    Path("results").mkdir(exist_ok=True)
    kinds = [("uniforme","uniforme"),("chebyshev","uniforme"),
             ("chebyshev","chebyshev"),("centre","uniforme"),
             ("centre","initial"),("uniforme","initial")]
    rows=[]
    fig, axes = plt.subplots(2,3,figsize=(11,6), constrained_layout=True)
    for ax,(kx,kt) in zip(axes.flat,kinds):
        for nx,nt in [(7,5),(9,7),(11,9),(15,11)]:
            X,T=np.meshgrid(nodes(nx,0,2,kx),nodes(nt,0,T_MAX,kt))
            p=np.column_stack((X.ravel(),T.ravel()))
            A,F=construire_systeme(p,c=C)
            row=dict(espace=kx,temps=kt,N=nx*nt,nx=nx,nt=nt,c=C,condition=np.linalg.cond(A))
            try:
                alpha=solve(A,F)
                e=np.abs(rbf(grid,p,c=C)@alpha-exact)
                row.update(rmse=np.sqrt(np.mean(e**2)),max_error=e.max(),
                           initial_rmse=np.sqrt(np.mean(e[grid[:,1]==0]**2)),
                           positive_time_rmse=np.sqrt(np.mean(e[grid[:,1]>0]**2)))
            except np.linalg.LinAlgError:
                row.update(rmse=np.nan,max_error=np.nan,initial_rmse=np.nan,positive_time_rmse=np.nan)
            rows.append(row)
            print(row)
            if nx==7:
                ax.scatter(p[:,0],p[:,1],s=13)
                ax.set(title=kx+" / "+kt,xlabel="x",ylabel="t")
    fig.savefig("figures/distributions.png",dpi=200)
    plt.close(fig)
    with open("results/distributions.csv","w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    fig,axes=plt.subplots(1,3,figsize=(13,4),constrained_layout=True)
    for kx,kt in kinds:
        r=[v for v in rows if v["espace"]==kx and v["temps"]==kt]
        for ax,metric in zip(axes,["rmse","max_error","condition"]):
            ax.semilogy([v["N"] for v in r],[v[metric] for v in r],"o-",label=kx+"/"+kt)
            ax.set(xlabel="N",ylabel=metric)
    axes[0].legend(fontsize=7)
    fig.savefig("figures/distributions_comparaison.png",dpi=200)
    plt.close(fig)

if __name__=="__main__":
    main()
