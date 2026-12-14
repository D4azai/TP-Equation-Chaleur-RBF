#set document(title: "Équation de la chaleur par RBF", author: "Aymane CHELLAK")
#set page(paper: "a4", margin: 2.4cm, numbering: "1")
#set text(font: "Libertinus Serif", size: 11pt, lang: "fr")
#set par(justify: true)
#set heading(numbering: "1.1")

#align(center)[
  #text(12pt)[Rapport de travaux pratiques]

  #v(1.5cm)
  #text(21pt, weight: "bold")[Résolution numérique de l'équation de la chaleur par les fonctions de base radiales (RBF)]

  #v(1cm)
  #text(12pt)[Implémentation Python et analyse numérique]

  #v(1cm)
  Réalisé par : Aymane CHELLAK

  Année universitaire : 2026–2027
]
#v(1fr)
#align(center)[Projet pédagogique — résultats expérimentaux à compléter]
#pagebreak()

#outline(title: "Table des matières")
#pagebreak()

= Introduction
L'équation de la chaleur est une équation aux dérivées partielles parabolique décrivant la diffusion de la température dans un milieu. Ce travail étudie une approximation numérique par collocation à l'aide de fonctions de base radiales (RBF), puis la compare à une solution analytique obtenue par séparation des variables.

= Modélisation mathématique
La température $u(x,t)$ est définie sur $0 <= x <= 2$ et $0 <= t <= T$.
On introduit la diffusivité thermique $D = k/(rho C)$.

L'équation étudiée s'écrit :
$ (partial u)/(partial t) = D (partial^2 u)/(partial x^2). $

Les conditions aux limites homogènes sont $u(0,t) = u(2,t) = 0$.

La condition initiale est triangulaire :
$ u(x,0) = cases(100x " si " 0 <= x <= 1, 100(2-x) " si " 1 < x <= 2). $

= Méthode RBF
On cherche une approximation sous la forme
$ u_"RBF"(x,t) = sum_(i=1)^N alpha_i phi_i(x,t). $

La fonction de base multiquadrique utilisée est
$ phi_i(x,t) = sqrt((x-x_i)^2 + (t-t_i)^2 + c^2). $

En définissant l'opérateur
$ cal(L) = partial_t - D partial_x^2, $
on impose $cal(L) u_"RBF"=0$ aux points intérieurs, la condition initiale aux points du bord inférieur et les conditions de Dirichlet sur les bords latéraux.

= Formulation matricielle
La collocation conduit à un système linéaire de la forme
$ A bold(alpha) = bold(F). $
Les inconnues sont les coefficients $alpha_i$ de la combinaison RBF. Le système est résolu avec `scipy.linalg.solve`.

= Implémentation Python
Le script `tp_chaleur_rbf.py` génère 30 centres sur une grille espace-temps, construit les matrices de collocation, calcule les coefficients et évalue la solution numérique sur une grille de visualisation.

Les paramètres numériques provisoires sont $D=0.15$, $T=1$ et $c=0.5$. Ils sont choisis pour illustrer la procédure et doivent être confrontés aux consignes de l'enseignant.

= Solution analytique de référence
La solution de référence s'écrit
$ u_"exacte"(x,t) =
  frac(800,pi^2) sum_(n=0)^infinity
  frac(cos(frac(pi(2n+1)(x-1),2)) exp(-frac(D pi^2(2n+1)^2 t,4)),(2n+1)^2). $

= Résultats numériques
Les figures suivantes sont générées par Python. Les interprétations doivent être rédigées après exécution et validation des résultats.

#figure(
  image("figures/comparaison.png", width: 95%),
  caption: [Comparaison des profils de température exacts et RBF à différents instants.],
)
#figure(
  image("figures/erreur.png", width: 95%),
  caption: [Erreur absolue entre approximation RBF et solution de référence.],
)

== Visualisations tridimensionnelles

#figure(image("figures/exacte_3d.png", width: 90%), caption: [Solution analytique])

#figure(image("figures/rbf_3d.png", width: 90%), caption: [Approximation RBF])

#figure(image("figures/erreur_3d.png", width: 90%), caption: [Erreur absolue])

#figure(image("figures/diffusion.png", width: 90%), caption: [Carte de diffusion thermique])

#figure(image("figures/collocation.png", width: 90%), caption: [Points de collocation])

#figure(image("figures/convergence.png", width: 90%), caption: [Influence du nombre de points])

#figure(image("figures/sensibilite.png", width: 90%), caption: [Influence du paramètre de forme])

Les expériences complémentaires utilisent une grille de validation commune. La condition initiale exacte est évaluée directement à temps nul pour éviter l'erreur de troncature de Fourier. Les résultats détaillés sont exportés dans les fichiers CSV.

= Discussion
À compléter avec les valeurs calculées de l'erreur maximale, de la RMSE et du conditionnement de la matrice. Examiner l'influence de la forme des RBF et du nombre de points de collocation.

= Conclusion
À rédiger après l'analyse effective des résultats.
