"""Experiences complementaires du TP RBF."""
import csv
import warnings
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import solve, LinAlgWarning
from tp_chaleur_rbf import D, C, T_MAX, centres, rbf, construire_systeme, solution_exacte, u_initiale, operateur_rbf

OUT = Path("figures")
DATA = Path("results")
x = np.linspace(0, 2, 121)
t = np.linspace(0, T_MAX, 61)
xx, tt = np.meshgrid(x, t)
grid = np.column_stack((xx.ravel(), tt.ravel()))
exact = solution_exacte(grid)
exact[grid[:, 1] == 0] = u_initiale(grid[grid[:, 1] == 0, 0])

def experiment(nx, nt, c):
    nodes = centres(nx, nt)
    a, f = construire_systeme(nodes, c=c)
    cond = np.linalg.cond(a)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", LinAlgWarning)
        alpha = solve(a, f)
    pred = rbf(grid, nodes, c=c) @ alpha
    err = np.abs(pred - exact)
    row = dict(nx=nx, nt=nt, N=len(nodes), c=c, condition=cond,
               rmse=np.sqrt(np.mean(err**2)), max_error=err.max(),
               initial_rmse=np.sqrt(np.mean(err[grid[:,1]==0]**2)),
               positive_time_rmse=np.sqrt(np.mean(err[grid[:,1]>0]**2)),
               relative_residual=np.linalg.norm(a@alpha-f)/np.linalg.norm(f),
               warning="; ".join(str(w.message) for w in caught))
    return row, pred.reshape(xx.shape), nodes

def surface(z, title, filename, label, cmap):
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_subplot(projection="3d")
    limits = dict(vmin=0, vmax=100) if label == "Temperature" else {}
    s = ax.plot_surface(xx, tt, z, cmap=cmap, linewidth=0, **limits)
    if limits:
        ax.set_zlim(0, 100)
    ax.set(xlabel="Position x", ylabel="Temps t", zlabel=label, title=title)
    fig.colorbar(s, ax=ax, shrink=.65, pad=.12)
    fig.tight_layout()
    fig.savefig(OUT / filename, dpi=200)
    plt.close(fig)

def sweep(cases, name, key):
    rows = []
    for nx, nt, c in cases:
        try:
            row, _, _ = experiment(nx, nt, c)
        except np.linalg.LinAlgError as exc:
            row = dict(nx=nx, nt=nt, N=nx*nt, c=c, warning=str(exc))
        rows.append(row)
        print(row)
    fields = ["nx","nt","N","c","condition","rmse","max_error","initial_rmse",
              "positive_time_rmse","relative_residual","warning"]
    with (DATA / (name+".csv")).open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    valid = [r for r in rows if "rmse" in r and np.isfinite(r["rmse"])]
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    for metric in ("rmse", "max_error", "positive_time_rmse"):
        axes[0].semilogy([r[key] for r in valid], [r[metric] for r in valid], "o-", label=metric)
    axes[0].legend()
    axes[0].set(xlabel=key, ylabel="Erreur")
    axes[1].semilogy([r[key] for r in valid], [r["condition"] for r in valid], "o-")
    axes[1].set(xlabel=key, ylabel="Conditionnement")
    for ax in axes:
        ax.grid(alpha=.25)
    fig.tight_layout()
    fig.savefig(OUT / (name+".png"), dpi=200)
    plt.close(fig)

def main():
    OUT.mkdir(exist_ok=True)
    DATA.mkdir(exist_ok=True)
    row, pred, nodes = experiment(6, 5, C)
    print("Reference:", row)
    ref = exact.reshape(xx.shape)
    surface(ref, "Solution analytique", "exacte_3d.png", "Temperature", "viridis")
    surface(pred, "Solution RBF", "rbf_3d.png", "Temperature", "viridis")
    surface(np.abs(pred-ref), "Erreur absolue", "erreur_3d.png", "Erreur", "magma")
    fig, ax = plt.subplots()
    im = ax.pcolormesh(xx, tt, pred, shading="auto", cmap="inferno")
    fig.colorbar(im, ax=ax, label="Temperature")
    ax.set(xlabel="Position x", ylabel="Temps t", title="Diffusion thermique RBF")
    fig.savefig(OUT / "diffusion.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    fig, ax = plt.subplots()
    initial = nodes[:,1]==0
    boundary = ((nodes[:,0]==0)|(nodes[:,0]==2)) & ~initial
    for mask, label in [(initial,"CI"),(boundary,"CL"),(~(initial|boundary),"EDP")]:
        ax.scatter(nodes[mask,0],nodes[mask,1],label=label)
    ax.set(xlabel="Position x",ylabel="Temps t",title="Points de collocation")
    ax.legend()
    fig.savefig(OUT / "collocation.png",dpi=200,bbox_inches="tight")
    plt.close(fig)
    sweep([(6,5,C),(7,5,C),(9,7,C),(11,9,C),(15,11,C)],"convergence","N")
    sweep([(7,5,c) for c in (.05,.1,.2,.35,.5,.75,1.)],"sensibilite","c")

if __name__ == "__main__":
    main()
