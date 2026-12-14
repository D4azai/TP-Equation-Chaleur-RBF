"""Interpolation 1D : profil thermique et fonction de Runge."""
import csv
from timeit import repeat
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.interpolate import BarycentricInterpolator, CubicSpline
from scipy.linalg import solve

def newton_interpolate(q, y, x):
    """Différences divisées et évaluation emboîtée de Newton."""
    a = np.array(y, dtype=float, copy=True)
    for k in range(1, len(q)):
        a[k:] = (a[k:] - a[k-1:-1]) / (q[k:] - q[:-k])
    p = np.full_like(x, a[-1], dtype=float)
    for k in range(len(q)-2, -1, -1):
        p = a[k] + (x-q[k])*p
    return p

def main():
    Path("figures").mkdir(exist_ok=True)
    Path("results").mkdir(exist_ok=True)
    x = np.linspace(0, 2, 2001)
    functions = {"thermique": lambda x: 100*(1-np.abs(x-1)),
                 "runge": lambda x: 1/(1+25*(x-1)**2)}
    rows = []
    diagnostics = []
    for name, f in functions.items():
        fig, axes = plt.subplots(1, 2, figsize=(11,4), constrained_layout=True)
        for ax, distribution in zip(axes, ("uniforme","tchebychev")):
            for n in (7, 11, 15, 21):
                s = np.linspace(0,1,n)
                q = 2*s if distribution=="uniforme" else 1-np.cos(np.pi*s)
                y = f(q)
                c = 0.5
                r = (x[:,None]-q[None,:])**2
                a = (q[:,None]-q[None,:])**2
                predictions = {"Lagrange": BarycentricInterpolator(q,y)(x),
                               "Newton": newton_interpolate(q,y,x),
                               "Spline": CubicSpline(q,y,bc_type="natural")(x)}
                # Chronométrage construction + évaluation, hors tracés.
                lag = lambda z: BarycentricInterpolator(q, y)(z)
                new = lambda z: newton_interpolate(q, y, z)
                diagnostic = dict(fonction=name, distribution=distribution, N=n,
                    ecart_max=float(np.max(np.abs(predictions["Lagrange"]-predictions["Newton"]))),
                    noeuds_lagrange=float(np.max(np.abs(lag(q)-y))),
                    noeuds_newton=float(np.max(np.abs(new(q)-y))),
                    lagrange_us=1e6*np.median(repeat(lambda: lag(x), number=5, repeat=5))/5,
                    newton_us=1e6*np.median(repeat(lambda: new(x), number=5, repeat=5))/5)
                diagnostics.append(diagnostic)
                for method, kernel in (("MQ",lambda s: np.sqrt(s+c*c)),
                                       ("GA",lambda s: np.exp(-s/c**2))):
                    predictions[method] = kernel(r) @ solve(kernel(a),y)
                for method, pred in predictions.items():
                    e = pred-f(x)
                    row = dict(fonction=name,distribution=distribution,N=n,methode=method,
                               rmse=float(np.sqrt(np.mean(e**2))),max_error=float(np.max(np.abs(e))))
                    rows.append(row)
                    print(row)
                    if n==15:
                        ax.plot(x,pred,label=method, linestyle=":" if method=="Newton" else "-")
                if n==15:
                    ax.plot(x,f(x),"k--",label="Exacte")
                    ax.scatter(q,y,c="black",s=12,zorder=5)
            ax.set(title=distribution.capitalize(),xlabel="Position x",ylabel="Valeur interpolée")
            ax.legend(fontsize=8)
            ax.grid(alpha=.2)
        fig.savefig("figures/interpolation_"+name+".svg")
        plt.close(fig)
        fig,axes=plt.subplots(1,2,figsize=(10,4),constrained_layout=True)
        for ax,distribution in zip(axes,("uniforme","tchebychev")):
            for method in ("Lagrange","Newton","Spline","MQ","GA"):
                rr=[r for r in rows if r["fonction"]==name and r["distribution"]==distribution and r["methode"]==method]
                ax.semilogy([r["N"] for r in rr],[r["rmse"] for r in rr],"x:" if method=="Newton" else "o-",label=method)
            ax.set(title=distribution.capitalize(),xlabel="Nombre de points",ylabel="RMSE")
            ax.legend(); ax.grid(alpha=.2)
        fig.savefig("figures/interpolation_erreurs_"+name+".svg")
        plt.close(fig)
    with open("results/interpolation.csv","w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

    with open("results/newton_diagnostics.csv","w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(diagnostics[0])); w.writeheader(); w.writerows(diagnostics)

if __name__=="__main__":
    main()
