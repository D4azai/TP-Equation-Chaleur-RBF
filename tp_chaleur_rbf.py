"""TP : équation de la chaleur 1D par collocation RBF multiquadrique."""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import solve

# Valeurs de démonstration (non fixées par le support du TP).
D = 0.15
T_MAX = 1.0
C = 0.5
NX, NT = 6, 5  # N = 30 centres de collocation


def u_initiale(x):
    return 100.0 * np.minimum(x, 2.0 - x)


def centres(nx=NX, nt=NT, t_max=T_MAX):
    """Maillage espace-temps, y compris ses frontières."""
    x = np.linspace(0, 2, nx)
    t = np.linspace(0, t_max, nt)
    X, TT = np.meshgrid(x, t, indexing="xy")
    return np.column_stack((X.ravel(), TT.ravel()))


def rbf(points, nodes, c=C):
    dx = points[:, None, 0] - nodes[None, :, 0]
    dt = points[:, None, 1] - nodes[None, :, 1]
    return np.sqrt(dx**2 + dt**2 + c**2)


def operateur_rbf(points, nodes, d=D, c=C):
    """L(phi) = d(phi)/dt - D d²(phi)/dx²."""
    dx = points[:, None, 0] - nodes[None, :, 0]
    dt = points[:, None, 1] - nodes[None, :, 1]
    R = np.sqrt(dx**2 + dt**2 + c**2)
    return dt / R - d * (1.0 / R - dx**2 / R**3)


def construire_systeme(nodes, d=D, c=C):
    a = operateur_rbf(nodes, nodes, d=d, c=c)
    f = np.zeros(len(nodes))
    x, t = nodes[:, 0], nodes[:, 1]
    initial = np.isclose(t, 0)
    bords = np.isclose(x, 0) | np.isclose(x, 2)
    # Les coins (t=0, x=0 ou 2) satisfont les deux types de contraintes.
    # On impose la condition initiale sur toute la ligne t=0.
    a[initial] = rbf(nodes[initial], nodes, c=c)
    f[initial] = u_initiale(x[initial])
    bord_hors_initial = bords & ~initial
    a[bord_hors_initial] = rbf(nodes[bord_hors_initial], nodes, c=c)
    return a, f


def solution_exacte(points, d=D, n_termes=150):
    """Série de Fourier de la condition initiale triangulaire."""
    x, t = points[:, 0], points[:, 1]
    n = np.arange(n_termes)
    m = 2 * n + 1
    angles = np.pi * np.outer(x - 1, m) / 2
    decroissance = np.exp(-d * np.pi**2 * np.outer(t, m**2) / 4)
    result = (800 / np.pi**2) * np.sum(np.cos(angles) * decroissance / m**2, axis=1)
    result[t == 0] = u_initiale(x[t == 0])
    return result


def main():
    points = centres()
    a, f = construire_systeme(points)
    alpha = solve(a, f)
    x = np.linspace(0, 2, 121)
    t = np.linspace(0, T_MAX, 61)
    xx, tt = np.meshgrid(x, t)
    evaluation = np.column_stack((xx.ravel(), tt.ravel()))
    numerique = (rbf(evaluation, points) @ alpha).reshape(xx.shape)
    exacte = solution_exacte(evaluation).reshape(xx.shape)
    erreur = np.abs(numerique - exacte)

    print(f"N = {len(points)}, D = {D}, c = {C}, T = {T_MAX}")
    print(f"Cond(A) = {np.linalg.cond(a):.3e}")
    print(f"RMSE = {np.sqrt(np.mean(erreur**2)):.6g}")
    print(f"Erreur max = {np.max(erreur):.6g}")

    Path("figures").mkdir(exist_ok=True)
    fig, ax = plt.subplots()
    for instant in [0.0, 0.25, 0.5, 1.0]:
        k = int(np.argmin(np.abs(t - instant)))
        ax.plot(x, exacte[k], label=f"Exacte t={t[k]:g}")
        ax.plot(x, numerique[k], "--", label=f"RBF t={t[k]:g}")
    ax.set(xlabel="Position x", ylabel="Température u(x,t)", title="Solution exacte et approximation RBF")
    ax.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig("figures/comparaison.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots()
    im = ax.pcolormesh(xx, tt, erreur, shading="auto")
    fig.colorbar(im, ax=ax, label="Erreur absolue")
    ax.set(xlabel="Position x", ylabel="Temps t", title="Erreur absolue |u_RBF - u_exacte|")
    fig.tight_layout()
    fig.savefig("figures/erreur.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
