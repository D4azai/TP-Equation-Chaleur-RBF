#set document(title: "Résolution numérique de l'équation de la chaleur", author: ("Aymane CHELLAK", "Nawfal TAOUQi"))
#let navy = rgb("#17334a")
#let teal = rgb("#087e83")
#set page(paper: "a4", margin: (x: 2.2cm, y: 2cm), numbering: "1")
#set text(font: "Libertinus Serif", size: 11pt, lang: "fr")
#set par(justify: true, leading: 0.65em)
#set heading(numbering: "1.1")
#show heading.where(level: 1): set text(fill: navy, size: 19pt)
#show heading.where(level: 2): set text(fill: teal, size: 13pt)
#set figure.caption(separator: [ — ])
#let fig(path, cap, w: 82%) = figure(image("figures/" + path + ".png", width: w), caption: cap)
#let tab(..cells) = table(columns: 4, align: (left, right, right, right), inset: 7pt, stroke: 0.4pt + luma(210), fill: (x,y) => if y == 0 { rgb("#e3eef2") } else { white }, ..cells)

#page(numbering: none)[
  #align(center)[
    #text(fill: navy, weight: "bold", size: 14pt)[Université Hassan II de Casablanca]
    #linebreak()
    Faculté des Sciences et Techniques de Mohammedia

    #v(0.4cm)
    #line(length: 100%, stroke: 2pt + teal)
    #v(0.25cm)
    #text(fill: teal, weight: "bold", size: 13pt)[TRAVAUX PRATIQUES • CALCUL SCIENTIFIQUE]
    #v(0.25cm)
    #text(fill: navy, size: 27pt, weight: "bold")[Résolution numérique de l'équation de la chaleur]
    #v(0.3cm)
    #text(size: 16pt)[Méthode des fonctions de base radiales (RBF)]
    #v(0.25cm)
    #image("figures/exacte_3d.png", width: 52%)
    #text(size: 10pt, fill: teal)[Diffusion thermique — solution analytique de référence]
    #v(0.25cm)
    #text(weight: "bold")[Réalisé par : Aymane CHELLAK et Nawfal TAOUQi]
    #linebreak()
    Filière : Data Science et Informatique
    #v(0.3cm)
     #text(size: 10pt, weight: "bold")[Le code source complet du TP est disponible sur GitHub.]
    #v(0.15cm)
    #link("https://github.com/D4azai/TP-Equation-Chaleur-RBF")[#image("github-qr.svg", width: 2.2cm)]
    #linebreak()
    #text(size: 9pt, fill: teal)[#link("https://github.com/D4azai/TP-Equation-Chaleur-RBF")[github.com/D4azai/TP-Equation-Chaleur-RBF]]
    #v(1fr)
    #line(length: 100%, stroke: 1pt + teal)
    Année universitaire 2026–2027
  ]
]
#text(fill: navy, weight: "bold", size: 15pt)[Résumé]

Une étude préalable de 80 configurations compare Lagrange, Newton, les splines cubiques et deux noyaux RBF sur des grilles uniformes et de Tchebychev–Lobatto. Elle met en évidence le phénomène de Runge et la dépendance de la précision à la distribution des nœuds. Ce TP étudie la résolution de l'équation de la chaleur unidimensionnelle par collocation globale à l'aide de fonctions multiquadriques. Une implémentation Python permet de comparer la solution numérique à une série de Fourier sur une grille de validation commune. Pour 30 centres, la RMSE vaut 1,0559 ; elle atteint 0,3726 pour 165 centres, au prix d'une augmentation importante du conditionnement matriciel. L'étude du paramètre de forme montre également un compromis entre précision et sensibilité numérique.

*Mots-clés :* équation de la chaleur, RBF, collocation, Fourier, conditionnement.

#outline(title: "Table des matières", depth: 2)
#pagebreak()

= Introduction
La diffusion thermique décrit le transfert de chaleur des régions chaudes vers les régions froides. Le modèle étudié est une équation aux dérivées partielles parabolique. L'objectif est de transformer cette équation en un système algébrique grâce aux fonctions de base radiales, puis de quantifier la qualité de l'approximation.

Les différences finies approchent les dérivées sur une grille ; les éléments finis utilisent une formulation variationnelle. La collocation RBF choisie ici impose directement les contraintes ponctuelles et permet de modifier la répartition des centres sans reconstruire une connectivité de maillage. En contrepartie, elle produit une matrice dense. Pour les fondements de l’approximation sans maillage, voir Fasshauer (2007) et Wendland (2005).

Après la comparaison des cinq interpolants, le TP comporte trois objectifs : construire le système de collocation, comparer la solution obtenue à une référence analytique et étudier l'influence du nombre de centres et du paramètre de forme.

= Modélisation mathématique
== Équation et conditions
On considère une barre de longueur 2. La température $u(x,t)$ vérifie
$ (partial u)/(partial t) = D (partial^2 u)/(partial x^2), quad D = k/(rho C). $
La conductivité thermique est notée $k$, la masse volumique $rho$ et la capacité thermique massique $C$. La diffusivité $D$ gouverne la vitesse de diffusion.

Les extrémités sont maintenues à température nulle :
$ u(0,t)=u(2,t)=0. $
La condition initiale est
$ u_0(x)=cases(100x " si " 0 <= x <= 1, 100(2-x) " si " 1 < x <= 2). $
Le profil est symétrique et atteint 100 au centre. Il est continu mais présente un changement brutal de pente en $x=1$.

== Solution analytique
On pose $u(x,t)=X(x)G(t)$. En substituant dans l'EDP et en séparant les variables, on obtient
$ G'/(D G)=X''/X=-lambda. $
Les conditions homogènes imposent $X(0)=X(2)=0$. Les solutions non triviales correspondent à $lambda_m=(m pi/2)^2$ et $G(t)=exp(-D lambda_m t)$.

Par orthogonalité, le coefficient de Fourier vaut
$ b_m=integral_0^2 u_0(x) sin(m pi x/2) dif x. $
En scindant l'intégrale en deux à $x=1$ et en intégrant par parties, on obtient $b_m=800 sin(m pi/2)/(m^2 pi^2)$. Les modes pairs s'annulent.

La séparation des variables conduit aux modes propres $sin(m pi x/2)$, associés aux facteurs temporels $exp(-D m^2 pi^2 t/4)$. Les coefficients sont obtenus par projection de la condition initiale sur ces modes. Par symétrie, seuls les modes impairs subsistent. La série peut s'écrire
$ u_"ex"(x,t)=frac(800,pi^2) sum_(n=0)^infinity frac(cos(frac(pi(2n+1)(x-1),2)) exp(-frac(D pi^2 (2n+1)^2 t,4)),(2n+1)^2). $
Dans le calcul, 150 termes sont retenus pour les temps positifs. Pour $t=0$, la condition initiale est évaluée directement dans les expériences complémentaires.

= Interpolation numérique
== Principe et méthodes
À partir de valeurs connues $y_j=f(x_j)$, on cherche une fonction $s$ telle que $s(x_j)=y_j$. Cette étape est distincte de la résolution de l'EDP.

*Lagrange.* Le polynôme interpolateur s'écrit
$ P(x)=sum_(j=1)^N y_j ell_j(x), quad ell_j(x)=product_(k != j) (x-x_k)/(x_j-x_k). $
Le produit porte sur les indices de 1 à N, sauf j. Le calcul utilise la formulation barycentrique pour éviter le développement explicite du polynôme.

*Newton.* Pour N nœuds distincts, on utilise les différences divisées :
$ P(x)=a_0+sum_(k=1)^(N-1) a_k product_(j=0)^(k-1)(x-x_j). $
En posant $d_i^(0)=y_i$, on calcule
$ d_i^(k)=(d_(i+1)^(k-1)-d_i^(k-1))/(x_(i+k)-x_i), quad a_k=d_0^(k). $
Le polynôme est évalué sous forme emboîtée. Newton et Lagrange définissent le même polynôme en arithmétique exacte ; leurs écarts numériques éventuels proviennent des arrondis. Newton ne supprime donc pas le phénomène de Runge.

*Splines cubiques.* Sur chaque intervalle, la fonction est un polynôme de degré au plus trois. La continuité de la fonction et de ses deux premières dérivées est imposée aux nœuds intérieurs. On utilise les conditions naturelles $s''(0)=s''(2)=0$.

*Interpolation RBF.* On écrit
$ s(x)=sum_(i=1)^N alpha_i phi(abs(x-x_i)), quad A_(j i)=phi(abs(x_j-x_i)). $
Les coefficients satisfont $A alpha=y$. On compare les noyaux multiquadrique et gaussien, avec $c=0.5$.

== Distribution et protocole
Les points équidistants sont $x_j=2j/(N-1)$ et les points de Tchebychev–Lobatto sont $x_j=1-cos(j pi/(N-1))$, pour $j=0,dots,N-1$.
On teste quatre tailles : 7, 11, 15 et 21 points, sur le profil initial thermique et sur la fonction de Runge $f(x)=1/(1+25(x-1)^2)$.
Les erreurs sont évaluées sur une grille commune de 2001 points. Le profil thermique présente un angle en x = 1, tandis que la fonction de Runge est lisse et permet d'étudier les oscillations de l'interpolation polynomiale globale.

#for (name, label) in (("thermique", "profil thermique"), ("runge", "fonction de Runge")) {
  figure(image("figures/interpolation_" + name + ".svg", width: 100%), caption: [Comparaison des interpolants pour 15 points : #label.])
  figure(image("figures/interpolation_erreurs_" + name + ".svg", width: 100%), caption: [Évolution de la RMSE : #label.])
}
== Analyse quantitative des interpolants
#table(columns: (2fr, 1fr, 1fr, 1fr, 1fr),
  table.header([Méthode], [Thermique uniforme], [Thermique Tchebychev], [Runge uniforme], [Runge Tchebychev]),
  [Newton], [1898.4061], [0.9733], [11.923549], [0.008004],
  [Lagrange], [1898.4061], [0.9733], [11.923549], [0.008004],
  [Spline], [0.3888], [0.7556], [0.000879], [0.000897],
  [MQ], [0.5251], [0.8595], [0.000964], [0.004547],
  [GA], [66.8602], [0.8823], [0.370953], [0.005221],
)
Les RMSE de Newton et de Lagrange coïncident à la précision affichée. Pour le profil thermique uniforme à 21 points, leur différence de RMSE est d'environ 3.6 × 10⁻⁹ ; il ne s'agit pas de l'écart ponctuel maximal. Les RMSE ci-dessus correspondent à 21 points et aux résultats de l'exécution locale. Pour le profil thermique, les splines sur grille uniforme donnent la meilleure RMSE parmi les configurations testées. Pour Runge, la RMSE de Lagrange uniforme passe de 0.273879 à 11.923549 entre 7 et 21 points, alors que celle sur grille de Tchebychev diminue de 0.155858 à 0.008004. Les splines uniformes atteignent leur meilleure RMSE à 15 points (0.000755).
Le solveur signale une matrice mal conditionnée pour le noyau gaussien à 21 points sur grille uniforme (rcond proche de $9.48 times 10^(-17)$). Les résultats correspondants doivent être interprétés avec prudence : l'erreur peut refléter à la fois le choix du noyau et les effets des arrondis. Ces observations ne démontrent pas une supériorité universelle des splines ni des points de Tchebychev.

== Comparaison algorithmique : Newton et Lagrange
Pour N nœuds, les différences divisées nécessitent un coût quadratique et un stockage linéaire ; l'évaluation emboîtée coûte un nombre linéaire d'opérations par point. La formulation barycentrique générale de Lagrange possède également un coût quadratique de préparation et un coût linéaire par point. Newton permet en outre d'ajouter un nœud sans recalculer tous les coefficients.

Le tableau suivant présente les diagnostics à 21 points. Les temps en microsecondes correspondent à la médiane de cinq séries de cinq appels, construction et évaluation sur 2001 points comprises, hors tracés. Ils dépendent de la machine et des bibliothèques. Les écarts aux nœuds et entre interpolants sont des maxima absolus.

#let diag = csv("results/newton_diagnostics.csv")
#let dr = diag.slice(1).filter(r => r.at(2) == "21")
#let sci(v) = {
  let n = float(v)
  if n == 0 { [0] } else {
    let e = int(calc.floor(calc.log(calc.abs(n), base: 10)))
    [#str(calc.round(n / calc.pow(10, e), digits: 2)) × 10#super(str(e))]
  }
}
#table(columns: (1.5fr, 1fr, 1fr, 1fr, 1fr, 1fr), inset: 4pt,
  table.header([Cas], [Écart N/L], [Nœuds L], [Nœuds N], [L (µs)], [N (µs)]),
  ..dr.map(r => (r.at(0) + "/" + r.at(1), sci(r.at(3)), sci(r.at(4)), sci(r.at(5)), str(calc.round(float(r.at(6)), digits: 1)), str(calc.round(float(r.at(7)), digits: 1)))).flatten()
)
Les écarts numériques ne remettent pas en cause l'unicité du polynôme. Le chronométrage compare les implémentations Python utilisées, non une supériorité intrinsèque de l'une des formulations.

== De l'interpolation à la collocation
L'interpolation impose des valeurs connues. Dans la résolution de l'équation de la chaleur, ces valeurs ne sont disponibles que sur les conditions initiales et aux limites. Aux points intérieurs, on remplace donc les contraintes d'interpolation par l'application de l'opérateur différentiel. Cette généralisation conduit au système de collocation RBF étudié dans la section suivante.

= Méthode RBF
== Approximation multiquadrique
On introduit les centres $X_i=(x_i,t_i)$ et la distance régularisée
$ R_i(X)=sqrt((x-x_i)^2+(t-t_i)^2+c^2), quad c>0. $
La solution est approchée par
$ u_"RBF"(X)=sum_(i=1)^N alpha_i R_i(X). $
Le paramètre $c$ contrôle la courbure des fonctions. Les coefficients $alpha_i$ sont déterminés en imposant les contraintes du problème aux points de collocation.

== Opérateur différentiel
On définit $cal(L)=partial_t-D partial_x^2$. Par dérivation,
$ (partial R_i)/(partial t)=(t-t_i)/R_i, $
$ (partial^2 R_i)/(partial x^2)=1/R_i-(x-x_i)^2/R_i^3. $
Ainsi,
$ cal(L) R_i=(t-t_i)/R_i-D(1/R_i-(x-x_i)^2/R_i^3). $
La linéarité permet d'appliquer cet opérateur à chaque fonction de base indépendamment.

== Construction du système
Pour chaque point $X_j$, une ligne de la matrice est construite selon sa catégorie :
$ A_(j i)=cases(R_i(X_j) " pour CI ou CL", cal(L) R_i(X_j) " sinon"). $
$ F_j=cases(u_0(x_j) " si " t_j=0, 0 " sinon"). $
On obtient $A alpha=F$. Les coins sont traités par la condition initiale, compatible avec les conditions aux limites. Le système est résolu directement par SciPy, sans inversion explicite.

#fig("collocation", [Répartition des 30 points : condition initiale (CI), conditions aux limites (CL) et équation différentielle (EDP).], w: 60%)

= Protocole numérique
Les calculs utilisent Python, NumPy, SciPy et Matplotlib. La configuration de référence comporte six positions spatiales et cinq instants, soit 30 centres. Les valeurs $D=0.15$, $T=1$ et $c=0.5$ sont les paramètres expérimentaux retenus.

La validation utilise une grille indépendante de 121 positions et 61 instants, soit $M=7381$ points. Les indicateurs sont :
$ "RMSE"=sqrt(1/M sum_(j=1)^M (u_"RBF"(X_j)-u_"ex"(X_j))^2), $
$ E_"max"=max_j abs(u_"RBF"(X_j)-u_"ex"(X_j)), $
$ kappa_2(A)=norm(A)_2 norm(A^(-1))_2. $
Le résidu relatif algébrique $norm(A alpha-F)_2/norm(F)_2$ mesure la qualité de résolution du système, et non l'erreur de l'EDP sur tout le domaine.

= Résultats de référence
#fig("comparaison", [Profils de température aux instants 0, 0,25, 0,5 et 1.], w: 88%)

Les courbes montrent une diminution progressive de la température centrale et une bonne concordance aux instants positifs représentés. À l'instant initial, le sommet triangulaire est sous-estimé : la grille spatiale paire ne contient pas $x=1$ et les fonctions multiquadriques sont lisses.

== Distribution thermique et erreur
#grid(columns: (1fr,1fr), gutter: 10pt,
  fig("diffusion", [Carte thermique RBF.], w: 100%),
  fig("erreur", [Carte de l'erreur absolue.], w: 100%),
)
La carte thermique confirme le refroidissement de la barre et la symétrie du profil. La carte d'erreur montre une concentration de l'écart au voisinage de $(1,0)$, là où la condition initiale est non dérivable.

#grid(columns: (1fr,1fr), gutter: 10pt,
  fig("exacte_3d", [Surface analytique.], w: 100%),
  fig("rbf_3d", [Surface numérique RBF.], w: 100%),
)
Les surfaces permettent d'observer simultanément la position, le temps et la température. La différence principale concerne le sommet initial ; les profils se rapprochent ensuite sous l'effet de la diffusion. Les surfaces de température utilisent une échelle commune de 0 à 100 après régénération des figures.

#fig("erreur_3d", [Localisation tridimensionnelle de l'erreur.], w: 57%)

= Étude de convergence
Pour $c=0.5$, cinq configurations ont été évaluées sur la même grille de validation. Les résultats ci-dessous proviennent de l'exécution du script expérimental.

#tab([*N*],[*RMSE*],[*Erreur max.*],[*Conditionnement*],
[30],[1,0559],[13,5526],[1,38 × 10⁴],
[35],[2,2524],[8,7386],[1,71 × 10⁴],
[63],[1,1319],[5,9487],[6,71 × 10⁵],
[99],[0,6746],[4,4306],[2,30 × 10⁷],
[165],[0,3726],[3,4319],[1,04 × 10⁹])

#fig("convergence", [Évolution des erreurs et du conditionnement en fonction de N.], w: 100%)

Entre 30 et 165 centres, la RMSE diminue de 64,7 % et l'erreur maximale de 74,7 %. Cependant, la RMSE augmente d'abord pour 35 centres : inclure le sommet initial ne garantit pas une meilleure approximation globale. Les grilles changent simultanément en espace et en temps ; cette expérience ne démontre donc pas un ordre de convergence.

Le conditionnement augmente de près de cinq ordres de grandeur. Un résidu algébrique faible ne garantit pas à lui seul la robustesse des coefficients face aux perturbations numériques.

= Influence du paramètre de forme
Le nombre de centres est fixé à 35. Sept valeurs du paramètre $c$ sont comparées.

#tab([*c*],[*RMSE*],[*Erreur max.*],[*Conditionnement*],
[0,05],[2,1705],[8,7818],[280],
[0,10],[2,7113],[10,1561],[422],
[0,20],[2,8820],[10,3258],[1 015],
[0,35],[2,4475],[9,3955],[4 070],
[0,50],[2,2524],[8,7386],[17 059],
[0,75],[2,1474],[7,9048],[192 406],
[1,00],[2,2672],[7,3687],[2 417 541])

#fig("sensibilite", [Influence de c sur la précision et le conditionnement.], w: 100%)

La valeur 0,75 fournit la plus faible RMSE parmi les valeurs testées, tandis que 1 minimise l'erreur maximale. La valeur 0,05 présente une RMSE proche du minimum avec un conditionnement nettement inférieur. Le choix dépend donc du critère retenu ; aucune optimalité universelle n'est démontrée.

= Influence de la distribution des points
== Points équidistants
Sur un intervalle $[a,b]$, les points uniformes sont définis par
$ x_i=a+(b-a)i/(N_x-1), quad i=0,dots,N_x-1. $
Ils assurent un espacement constant.

== Points de Tchebychev–Lobatto
$ x_i=(a+b)/2-(b-a)/2 cos(frac(i pi,N_x-1)). $
Cette distribution inclut les extrémités et concentre les points à leur voisinage. Son intérêt en interpolation polynomiale ne garantit pas une meilleure précision en collocation RBF.

== Distributions adaptées
Pour concentrer les points autour du sommet initial, on utilise $s_i=2i/(N_x-1)-1$ et $x_i=1+"sgn"(s_i) abs(s_i)^1.7$. En temps, la transformation $t_j=T(j/(N_t-1))^2$ concentre les points près de l'instant initial. Ces transformations sont des choix expérimentaux.

Six combinaisons sont comparées avec $c=0.5$ et les mêmes valeurs de $N$ sur la grille de validation commune. Les résultats ci-dessous proviennent des 24 exécutions du script distributions.py.

#table(
  columns: (1.55fr, 1fr, 0.8fr, 0.9fr, 1fr),
  inset: 5pt,
  stroke: 0.4pt + luma(210),
  table.header([*Espace*], [*Temps*], [*N*], [*RMSE*], [*$kappa_2(A)$*]),
  [Uniforme], [Uniforme], [35], [2,2524], [1,71 × 10⁴],
  [Uniforme], [Uniforme], [165], [0,3726], [1,04 × 10⁹],
  [Tchebychev], [Uniforme], [35], [3,5894], [6,05 × 10⁴],
  [Tchebychev], [Uniforme], [165], [0,6742], [3,46 × 10¹⁰],
  [Tchebychev], [Tchebychev], [35], [3,0809], [6,74 × 10⁴],
  [Tchebychev], [Tchebychev], [165], [0,6028], [7,78 × 10¹¹],
  [Centre], [Uniforme], [35], [2,2219], [9,29 × 10⁴],
  [Centre], [Uniforme], [165], [32,3668], [1,60 × 10¹²],
  [Centre], [Initial], [35], [2,2143], [9,58 × 10⁵],
  [Centre], [Initial], [165], [51,8831], [4,34 × 10¹⁵],
  [Uniforme], [Initial], [35], [1,5013], [1,93 × 10⁵],
  [Uniforme], [Initial], [165], [0,6940], [2,48 × 10¹²],
)

À $N=165$, les points uniformes en espace et en temps donnent la plus faible RMSE des six distributions testées. Les distributions concentrées au centre dégradent fortement la précision lorsque le maillage est raffiné. La configuration « centre / initial » atteint $kappa_2(A) approx 4.34 times 10^15$ et déclenche un avertissement de matrice mal conditionnée. Ces résultats illustrent que la concentration des points ne suffit pas à améliorer une méthode RBF globale ; elle peut provoquer une instabilité numérique.

La concentration temporelle près de $t=0$ améliore toutefois la RMSE pour $N=35$ avec une grille spatiale uniforme : 1,5013 contre 2,2524. Cet avantage disparaît à $N=165$, où le conditionnement devient beaucoup plus élevé.

#figure(image("figures/distributions.png", width: 95%), caption: [Six répartitions de points de collocation étudiées.])
#figure(image("figures/distributions_comparaison.png", width: 95%), caption: [Influence de la distribution des points sur les erreurs et le conditionnement en fonction du nombre de centres.])

= Implémentation et validation avancée
== Algorithme
#figure(
  align(center)[
    #for (i, step) in ("Paramètres et centres", "Noyaux et dérivées", "Assemblage CI / CL / EDP", "Résolution du système", "Évaluation sur la grille", "Erreurs, résidu et conditionnement").enumerate() {
      if i > 0 { block(above: 2pt, below: 2pt)[↓] }
      block(width: 72%, fill: rgb("#e3eef2"), stroke: 0.6pt + teal, radius: 4pt, inset: 6pt)[#step]
    }
  ], caption: [Organigramme de la résolution numérique.],
)
Le calcul des dérivées repose sur des opérations vectorisées NumPy :
```python
dx = p[:, None, 0] - q[None, :, 0]
dt = p[:, None, 1] - q[None, :, 1]
s = dx**2 + dt**2
```
Les lignes de frontière et de condition initiale remplacent les lignes différentielles correspondantes avant la résolution.

== Noyaux complémentaires
En notant $s=(x-x_i)^2+(t-t_i)^2$, on compare les fonctions multiquadrique, multiquadrique inverse et gaussienne :
$ phi_"MQ"(s)=sqrt(s+c^2), quad phi_"IMQ"(s)=1/sqrt(s+c^2). $
$ phi_"GA"(s)=exp(-s/c^2). $
Pour un noyau écrit comme fonction de $s$, la règle de chaîne donne
$ cal(L) phi=2(t-t_i)phi'(s)-D(2phi'(s)+4(x-x_i)^2 phi''(s)). $
Le même paramètre numérique ne correspond pas nécessairement à la même largeur effective pour tous les noyaux. Voir également Fornberg et Flyer (2015).

== Résidu et stabilité
Le résidu différentiel est $cal(R)(x,t)=cal(L) u_"RBF"(x,t)$. Il est évalué sur les points intérieurs de la grille de validation, distincte de la grille de collocation mais pouvant partager certains points.
Pour une matrice inversible fixée, une perturbation du second membre vérifie
$ norm(delta alpha)/norm(alpha) <= kappa_2(A) norm(delta F)/norm(F). $
Le script validation.py teste une perturbation relative de $10^(-8)$ avec une graine fixée. La SVD tronquée élimine les valeurs singulières inférieures à un seuil relatif de $10^(-10)$ ; elle peut réduire la sensibilité mais introduire un biais.

== Protocole des extensions
Les raffinements spatial et temporel sont étudiés séparément, puis les noyaux et les distributions sont comparés pour plusieurs valeurs de $c$. Les figures suivantes présentent les résultats obtenus. Leur interprétation graphique est donnée après chaque figure.
#for (name, cap) in (("residu", "Résidu différentiel"), ("spatial", "Raffinement spatial"), ("temporel", "Raffinement temporel"), ("noyaux", "Comparaison des noyaux"), ("distribution_c", "Interaction distribution et paramètre de forme")) {
  figure(image("figures/" + name + ".svg", width: if name == "residu" { 68% } else { 95% }), caption: cap)
  if name == "residu" [Le résidu est maximal près du sommet initial et reste notable près des frontières. La collocation ponctuelle ne garantit donc pas la satisfaction globale de l’EDP.] else if name == "spatial" [À nombre d’instants fixé, la RMSE diminue avec le raffinement spatial, tandis que le conditionnement augmente.] else if name == "temporel" [Le gain de précision ralentit aux grands nombres d’instants, malgré une hausse rapide du conditionnement.] else if name == "noyaux" [Le noyau gaussien est particulièrement sensible au paramètre de forme. Le noyau multiquadrique présente une RMSE plus stable sur les valeurs testées.] else [La concentration simultanée des centres peut dégrader fortement la précision lorsque le paramètre de forme augmente.]
}
== Résultats quantitatifs complémentaires
#let rows = csv("results/validation.csv")
#let headers = rows.first()
#let records = rows.slice(1).map(r => headers.enumerate().fold((:), (acc, pair) => { acc.insert(pair.at(1), r.at(pair.at(0))); acc }))
#let fmt(v) = {
  if v == "nan" or v == "inf" { [Non fini] } else {
    let n = float(v)
    if n == 0 { [0] } else if calc.abs(n) >= 10000 or calc.abs(n) < 0.001 {
      let e = int(calc.floor(calc.log(calc.abs(n), base: 10)))
      [#str(calc.round(n / calc.pow(10, e), digits: 3)) × 10#super(str(e))]
    } else { str(calc.round(n, digits: 4)) }
  }
}
#for (study, title) in (("spatial", "Raffinement spatial"), ("temporel", "Raffinement temporel"), ("noyaux", "Noyaux"), ("distribution_c", "Distributions et forme")) {
  heading(level: 3, title)
  let rr = records.filter(r => r.study == study)
  table(columns: (1.6fr, 0.6fr, 0.6fr, 0.8fr, 1fr), inset: 4pt,
    table.header([Configuration], [N], [c], [RMSE], [Conditionnement]),
    ..rr.map(r => (if study == "distribution_c" { r.espace + "/" + r.temps } else { r.kernel }, r.N, r.c, fmt(r.rmse), fmt(r.condition))).flatten()
  )
}
== Comparaison directe et SVD tronquée
#let stable = records.filter(r => r.study == "stabilite")
#table(columns: (1.3fr, 0.8fr, 0.8fr, 1fr, 1fr), inset: 4pt,
  table.header([Distribution], [Méthode], [RMSE], [Résidu algébrique], [Amplification]),
  ..stable.map(r => (r.espace + "/" + r.temps, r.method, fmt(r.rmse), fmt(r.algebraic), fmt(r.amplification))).flatten()
)
L’amplification mesure la variation relative des coefficients divisée par la perturbation relative imposée au second membre. Une réduction de cette amplification ne garantit pas une réduction de la RMSE : la troncature peut introduire un biais. Le conditionnement de la matrice originale ne change pas avec le solveur.

Pour la grille uniforme, les deux solveurs donnent une RMSE de 0,3726 et une amplification de 19,74. Pour la grille centre / initial, la SVD tronquée réduit la RMSE de 51,8843 à 0,2864, mais augmente le résidu algébrique de 0,000871 à 0,02354 et l’amplification de 5,26 à 38,44. La régularisation améliore donc ici la précision de la solution sans réduire la sensibilité mesurée pour cette perturbation particulière.

= Extension bidimensionnelle de l'équation de la chaleur
== Modèle et solution analytique
On considère une plaque carrée de côté 2, avec une diffusivité D = 0,15 et un temps final T = 1. Ces paramètres et le profil sinusoïdal sont des choix expérimentaux complémentaires au problème 1D.
$ partial_t u = D (partial_x^2 u + partial_y^2 u). $
La température est nulle sur les quatre côtés et la condition initiale vaut
$ u(x,y,0)=100 sin(pi x/2) sin(pi y/2). $
Par séparation des variables, le laplacien spatial du produit des sinus vaut $-pi^2/2$ fois ce produit. On obtient donc
$ u(x,y,t)=100 exp(-D pi^2 t/2) sin(pi x/2) sin(pi y/2). $

== Collocation RBF espace-temps
On utilise des centres $q_i=(x_i,y_i,t_i)$ et une approximation $u_h(p)=sum_i alpha_i phi(norm(p-q_i))$. En notant $s=norm(p-q_i)^2$ et $phi(r)=g(r^2)$, les dérivées nécessaires sont
$ partial_t phi=2(t-t_i)g'(s), $
$ Delta_(x,y) phi=4g'(s)+4((x-x_i)^2+(y-y_i)^2)g''(s). $
Les lignes du système imposent les valeurs initiales et de frontière ou l'opérateur différentiel aux points intérieurs. Le nombre de centres vaut $N=n^2 N_t$.

== Résultats expérimentaux
On compare MQ, IMQ et GA pour c = 0,5, cinq instants et trois tailles spatiales (3, 5 et 7 points par direction), sur grilles uniformes et de Tchebychev–Lobatto en espace. La grille indépendante de validation comporte 31 × 31 × 11 points.
#figure(image("figures/chaleur_2d_surfaces.png", width: 100%), caption: [Solutions exacte et approchée à t = 0,5, MQ et 125 centres uniformes.])
#figure(image("figures/chaleur_2d_cartes.png", width: 95%), caption: [Diffusion thermique et erreurs absolues à trois instants. Les cartes de température partagent une échelle commune ; les cartes d'erreur ont des échelles propres.])
#let data2d = csv("results/chaleur_2d.csv").slice(1)
#table(columns: (1.3fr, 0.7fr, 0.6fr, 1fr, 1fr, 1fr), inset: 4pt,
  table.header([Distribution], [Noyau], [N], [RMSE], [Erreur max.], [Conditionnement]),
  ..data2d.map(r => (r.at(0), r.at(1), r.at(3), fmt(r.at(5)), fmt(r.at(6)), fmt(r.at(4)))).flatten()
)
La comparaison doit tenir compte simultanément de la précision et du conditionnement. Le passage à deux dimensions augmente rapidement le nombre de centres et le coût de la résolution dense. Le profil initial lisse de cette extension diffère du profil triangulaire 1D : les erreurs ne sont donc pas directement comparables.

= Discussion
Newton et Lagrange donnent des RMSE identiques à la précision affichée. Le choix de la formulation ne suffit donc pas à éliminer les oscillations de Runge ; la distribution des nœuds est déterminante dans les essais polynomiaux.
L'étude d'interpolation montre que le choix des nœuds dépend de la méthode : les points de Tchebychev réduisent fortement les oscillations de Lagrange, tandis que les splines uniformes sont particulièrement précises dans les essais réalisés. Ces résultats ne se transposent pas directement à la collocation de l'EDP.

La méthode reproduit les tendances physiques attendues. Pour la configuration de référence, la RMSE initiale vaut 3,4359 contre 0,9678 aux temps strictement positifs. La régularisation thermique facilite l'approximation après l'instant initial.

Les deux scripts évaluent désormais directement la condition initiale à temps nul. Les tableaux utilisent la référence expérimentale : RMSE 1,05587 et erreur maximale 13,55261.

Les raffinements indépendants montrent une diminution de la RMSE, accompagnée d'une hausse du conditionnement. Le gain temporel tend à ralentir pour les configurations étudiées. Le résidu différentiel reste particulièrement marqué près du sommet initial et des frontières spatiales. Les principales limites sont le profil initial non dérivable, le conditionnement des matrices denses et la dépendance au choix des centres et du noyau. La comparaison quantitative de la SVD est présentée dans la section précédente.

= Conclusion
Les 80 configurations d'interpolation confirment l'équivalence numérique de Newton et Lagrange à la précision des RMSE affichées, ainsi que l'intérêt des splines sur grille uniforme pour le profil thermique étudié.
La comparaison préalable des interpolants a mis en évidence les oscillations de Lagrange sur grille uniforme et les difficultés numériques du noyau gaussien pour certains choix de centres. Elle souligne l'intérêt de distinguer interpolation et collocation différentielle.

Ce TP a permis de résoudre l'équation de la chaleur par collocation RBF et de comparer les résultats à une solution analytique. La méthode transforme l'EDP en un système linéaire et reproduit la diffusion thermique avec une précision satisfaisante aux instants positifs étudiés.

Le raffinement jusqu'à 165 centres réduit significativement les erreurs, mais augmente fortement le conditionnement. L'étude du paramètre de forme confirme que précision et robustesse numérique doivent être considérées conjointement.

Les distributions uniformes donnent la meilleure RMSE à 165 centres parmi les six configurations testées à c = 0,5. La concentration des centres peut au contraire conduire à une forte dégradation numérique. Cette conclusion reste limitée aux paramètres étudiés. Les raffinements séparés, la comparaison des noyaux et la carte du résidu confirment la nécessité de contrôler simultanément la précision et la stabilité. Une sélection conjointe du noyau, de la distribution et du paramètre de forme constitue une perspective naturelle.

= Références
- G. E. Fasshauer (2007), _Meshfree Approximation Methods with MATLAB_, World Scientific.
- H. Wendland (2005), _Scattered Data Approximation_, Cambridge University Press.
- B. Fornberg et N. Flyer (2015), _A Primer on Radial Basis Functions with Applications to the Geosciences_, SIAM.
- Support de cours : TP 1.2, RBF — Équation de la chaleur, document fourni par l'enseignant.
- Code et expériences numériques : #link("https://github.com/D4azai/TP-Equation-Chaleur-RBF")[dépôt du TP].
