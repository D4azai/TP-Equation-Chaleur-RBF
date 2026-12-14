# TP — Équation de la chaleur par RBF

Résolution numérique de l'équation de la chaleur unidimensionnelle par collocation globale avec des fonctions de base radiales multiquadriques (RBF).

## Problème étudié

- Domaine : `0 < x < 2`, `0 < t ≤ T`
- Équation : `∂u/∂t = D ∂²u/∂x²`, avec `D = k/(ρC)`
- Conditions aux limites : `u(0,t)=u(2,t)=0`
- Condition initiale : `u(x,0)=100x` si `0≤x≤1`, et `100(2-x)` si `1<x≤2`.

Le support de TP mentionne **N=30** points et la méthode RBF multiquadrique. Les valeurs `D=0.15`, `T=1` et `c=0.5` dans le code sont des **choix d'expérimentation**, à adapter aux consignes du professeur.

## Démarrage

```bash
pip install -r requirements.txt
python tp_chaleur_rbf.py
```

Le programme crée `figures/comparaison.png` et `figures/erreur.png` et affiche les erreurs sur une grille de validation.

## Expériences complémentaires

Python est autorisé pour ce TP.

```bash
python experiences.py
```

Ce script génère les surfaces 3D exacte, RBF et erreur, la carte de diffusion, le maillage de collocation, les courbes de convergence et de sensibilité. Les tableaux CSV dans `results/` contiennent RMSE globale, initiale et à temps positif, erreur maximale, conditionnement, résidu relatif et avertissements du solveur. La convergence n'est pas supposée monotone.

## Rapport Typst

Ouvrir `rapport.typ` dans Typst (https://typst.app/) après avoir lancé le code Python pour générer les figures. Pour compiler en local :

```bash
typst compile rapport.typ rapport.pdf
```

## À compléter

- vérifier les valeurs physiques et le temps final avec le professeur ;
- comparer plusieurs nombres de centres et paramètres de forme ;
- interpréter les résultats numériques et mettre à jour le rapport ;

Ce projet est un TP pédagogique, et non une validation automatique de la convergence RBF.

## Distribution des points de collocation

Exécuter `python distributions.py` pour comparer six distributions sur quatre tailles de grille. Les figures `distributions.png` et `distributions_comparaison.png` et le CSV `results/distributions.csv` sont générés localement. Les résultats doivent être analysés après exécution.

## Validation avancée

Lancer `python validation.py` pour comparer MQ, IMQ et GA, séparer les raffinements, mesurer le résidu EDP et tester la sensibilité aux perturbations ainsi que la SVD tronquée. Les résultats sont dans results/validation.csv. Les figures SVG sont générées dans figures/. Les nouvelles expériences doivent être interprétées après exécution.

Ordre complet :
```bash
python tp_chaleur_rbf.py
python experiences.py
python distributions.py
python validation.py
python interpolation.py
python experiences_2d.py
typst compile rapport.typ
```

## Interpolation 1D

`python interpolation.py` compare Lagrange, Newton (différences divisées), splines naturelles, MQ et GA sur deux fonctions et deux distributions de points. Il génère quatre figures SVG et `results/interpolation.csv` (80 configurations).

## Extension 2D

Lancer `python experiences_2d.py` pour comparer 18 configurations de collocation espace-temps sur une plaque carrée. Le script produit deux figures et `results/chaleur_2d.csv`. Le modèle sinusoïdal est un choix de validation complémentaire.
