"""Validation 2D, comparaison des noyaux et distributions."""
import csv
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from tp_chaleur_2d_rbf import exact,fit,predict,grid

def main():
    Path("figures").mkdir(exist_ok=True)
    Path("results").mkdir(exist_ok=True)
    p=grid(31,11)
    ref=exact(p)
    rows=[]
    for distribution in ("uniforme","tchebychev"):
        for kernel in ("MQ","IMQ","GA"):
            for n in (3,5,7):
                q,a,cond,res=fit(n,5,.5,kernel,distribution)
                e=predict(p,q,a,.5,kernel)-ref
                row=[distribution,kernel,n,len(q),cond,np.sqrt(np.mean(e**2)),np.max(np.abs(e)),res]
                rows.append(row)
                print(row)
    with open("results/chaleur_2d.csv","w",newline="") as f:
        w=csv.writer(f); w.writerow(["distribution","kernel","n","N","condition","rmse","max_error","residual"]); w.writerows(rows)
    q,a,_,_=fit()
    x,y=np.meshgrid(np.linspace(0,2,51),np.linspace(0,2,51))
    fig,axes=plt.subplots(3,3,figsize=(11,10),constrained_layout=True)
    for i,t in enumerate((0,.5,1)):
        p=np.column_stack((x.ravel(),y.ravel(),np.full(x.size,t)))
        u=exact(p).reshape(x.shape)
        v=predict(p,q,a).reshape(x.shape)
        for j,(z,title) in enumerate(((u,"Exacte"),(v,"RBF"),(abs(v-u),"Erreur absolue"))):
            im=axes[i,j].pcolormesh(x,y,z,shading="auto",cmap="viridis",vmin=0,vmax=100 if j<2 else None)
            axes[i,j].set(title=f"{title}, t={t}",xlabel="x",ylabel="y",aspect="equal")
            fig.colorbar(im,ax=axes[i,j])
    fig.savefig("figures/chaleur_2d_cartes.png",dpi=160)
    plt.close(fig)
    fig=plt.figure(figsize=(10,5),constrained_layout=True)
    p=np.column_stack((x.ravel(),y.ravel(),np.full(x.size,.5)))
    for i,(z,title) in enumerate(((exact(p),"Solution analytique"),(predict(p,q,a),"Solution approchée"))):
        ax=fig.add_subplot(1,2,i+1,projection="3d")
        ax.plot_surface(x,y,z.reshape(x.shape),cmap="viridis",vmin=0,vmax=100)
        ax.set(xlabel="x",ylabel="y",zlabel="Température",title=title,zlim=(0,100))
    fig.savefig("figures/chaleur_2d_surfaces.png",dpi=160)
    plt.close(fig)

if __name__=="__main__":
    main()
