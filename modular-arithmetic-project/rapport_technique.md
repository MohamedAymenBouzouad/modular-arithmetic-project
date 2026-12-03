# Rapport technique : réduction modulaire rapide, exponentiation modulaire et tests de primalité

## 1. Objectif

Le sujet demande, en Python et dans un seul module :

- au moins deux algorithmes de réduction modulaire rapide sur de grands nombres ;
- un algorithme d'exponentiation modulaire (square and multiply) ;
- trois tests de primalité, dont Solovay-Strassen et Miller-Rabin.

Choix faits : **Barrett** et **Montgomery** pour la réduction ; **square and multiply** pour l'exponentiation ; **Fermat**, **Solovay-Strassen** et **Miller-Rabin** pour la primalité. Le symbole de Jacobi, nécessaire à Solovay-Strassen, est dans le même module.

## 2. Vue d'ensemble

L'idée générale : tous les tests de primalité reposent sur le calcul de `a^e mod n` avec de grands nombres. Calculer `a^e` puis réduire est impossible (le nombre aurait des millions de bits), donc on réduit à chaque étape. Le projet sépare trois niveaux :

```
          tests de primalité
   Fermat | Solovay-Strassen | Miller-Rabin
                  |                \
               jacobi               |
                  |                 |
              mod_pow(base, exp, n, method)    <- square and multiply
                  |
     "plain"  |  "barrett"  |  "montgomery"    <- façon de réduire
        %        Barrett       Montgomery
                  |
        gcd / extended_gcd / mod_inverse        <- outils de base
```

- Le niveau du bas fournit pgcd, Bézout et inverse modulaire.
- Le niveau du milieu fournit trois façons de calculer `a*b mod n` : l'opérateur `%`, Barrett, Montgomery.
- `mod_pow` fait le square and multiply et reçoit en paramètre la façon de réduire (`method`). On peut donc comparer les méthodes sans changer l'algorithme.
- Les tests de primalité appellent `mod_pow` et acceptent aussi `method`.

## 3. Architecture des fichiers

| Fichier                            | Rôle                                                                                          |
| ---------------------------------- | --------------------------------------------------------------------------------------------- |
| `modular_arithmetic.py`            | Toutes les implémentations (le seul module d'algorithmes) et le programme interactif `main()` |
| `tests/test_modular_arithmetic.py` | 42 tests automatiques (`unittest`)                                                            |
| `examples/demonstrations.py`       | Exemples détaillés avec valeurs intermédiaires                                                |
| `examples/benchmark.py`            | Mesures de temps                                                                              |
| `README.md`, `requirements.txt`    | Mode d'emploi, aucune dépendance                                                              |

## 4. Bibliothèques utilisées

Uniquement la bibliothèque standard de Python, aucun paquet à installer.

| Bibliothèque | Utilisation                                                                             |
| ------------ | --------------------------------------------------------------------------------------- |
| `random`     | Choix des bases aléatoires des tests ; `random.Random(graine)` pour la reproductibilité |
| `unittest`   | Tests automatiques                                                                      |
| `timeit`     | Mesures de performance                                                                  |
| `math`       | Uniquement dans les tests, comme référence (`math.gcd`)                                 |
| `os`, `sys`  | Uniquement dans les tests et exemples, pour retrouver le module à importer              |

Les opérateurs natifs `%` et `pow(a, e, n)` servent de **référence** dans les tests et le benchmark. Aucun algorithme du module ne s'appuie sur `pow` à trois arguments.

## 5. Les algorithmes

### 5.1 Outils de base

- `gcd` : algorithme d'Euclide, on remplace `(a, b)` par `(b, a mod b)` jusqu'à `b = 0`.
- `extended_gcd` : même boucle, avec en plus les coefficients `u`, `v` tels que `a*u + b*v = pgcd(a, b)` (identité de Bézout).
- `mod_inverse(a, n)` : si `pgcd(a, n) = 1`, le coefficient `u` de Bézout est l'inverse de `a` modulo `n`, sinon une `ValueError` est levée.

### 5.2 Réduction de Barrett

**Principe.** Calculer `x mod n` revient à calculer `x - q*n` avec `q = floor(x / n)`. Au lieu de diviser par `n`, on multiplie par une approximation précalculée de `1/n`.

**Précalcul (une seule division).** Soit `k` le nombre de bits de `n`. On pose `mu = floor(4^k / n)`.

**Réduction.** Pour `0 <= x < n²` :

1. `q = (x * mu) >> 2k` (estimation du quotient, un décalage remplace la division) ;
2. `r = x - q*n` ;
3. tant que `r >= n`, `r = r - n`.

**Pourquoi ça marche.** `mu` est un peu inférieur à `4^k / n`, donc `q` est un peu inférieur à `x / n`. L'erreur sur le quotient est au plus 2, d'où au plus deux soustractions de correction. Le résultat est exact.

**Exemple (calculé par le programme) : `3000 mod 97`.**
`k = 7`, `mu = 16384 // 97 = 168`, `q = (3000 * 168) >> 14 = 504000 >> 14 = 30`, `r = 3000 - 30*97 = 90`. Vérification : `3000 % 97 = 90`.

**Conditions.** Module `n >= 2`, pair ou impair. Entrée `0 <= x < n²` (le produit de deux résidus convient). En dehors, la méthode lève `ValueError`.

### 5.3 Multiplication de Montgomery

**Principe.** On évite la division par `n` en divisant par une puissance de 2, `R = 2^k > n`, ce qui est un simple décalage. Pour que ce soit possible, `R` doit être premier avec `n`, donc **`n` doit être impair**.

**Précalcul.** `R = 2^k`, `n' = -n^(-1) mod R` (par Euclide étendu), `R² mod n`.

**Représentation.** Un nombre `a` est représenté par `a*R mod n`. L'entrée se fait par `to_mont(a) = reduce(a * R²)`, la sortie par `from_mont(a) = reduce(a)`.

**Réduction** `reduce(t)` pour `0 <= t < n*R`, résultat `t * R^(-1) mod n` :

1. `m = ((t mod R) * n') mod R` (masque binaire) ;
2. `s = (t + m*n) / R` (décalage) ;
3. si `s >= n`, `s = s - n`.

**Pourquoi ça marche.** Par construction `m*n ≡ -t (mod R)`, donc `t + m*n` est divisible par `R` et la division est exacte. De plus `t + m*n < 2*n*R`, donc `s < 2n` et une seule soustraction suffit.

**Multiplication.** Pour deux nombres en représentation de Montgomery, `mul(a, b) = reduce(a*b)` reste en représentation de Montgomery. On convertit une fois à l'entrée, on enchaîne les multiplications, on reconvertit une fois à la sortie.

**Exemple (calculé par le programme) : `45 * 60 mod 97`.**
`R = 128`, `n' = 95`, `R² mod 97 = 88`. En représentation de Montgomery : `45 -> 37`, `60 -> 17`. Produit `629`, `m = 107`, `(629 + 107*97) / 128 = 86`. Retour à la représentation normale : `81`, et `45*60 % 97 = 81`.

### 5.4 Square and multiply

On lit l'exposant en binaire de gauche à droite. Pour chaque bit : on élève le résultat au carré, puis si le bit vaut 1 on multiplie par la base. Toutes les multiplications sont réduites modulo `n`, donc les nombres ne dépassent jamais `n²`.

```
résultat = 1
pour chaque bit de l'exposant (du plus fort au plus faible) :
    résultat = résultat * résultat mod n
    si bit = 1 : résultat = résultat * base mod n
```

**Exemple : `7^13 mod 11`**, `13 = 1101` en binaire.

| bit | carré | multiplication |
| --- | ----- | -------------- |
| 1   | 1     | 7              |
| 1   | 5     | 2              |
| 0   | 4     |                |
| 1   | 5     | 2              |

Résultat : `2`.

La fonction `mod_pow` gère aussi : base négative ou supérieure à `n`, exposant nul (résultat 1), module 1 (résultat 0), exposant négatif (via l'inverse modulaire, erreur si l'inverse n'existe pas). Le paramètre `method` choisit `"plain"`, `"barrett"` ou `"montgomery"`.

### 5.5 Symbole de Jacobi

`jacobi(a, n)` pour `n` impair positif vaut 0, 1 ou -1. Pour `n` premier, c'est le symbole de Legendre. Le calcul n'a pas besoin de factoriser `n` : on utilise la loi de réciprocité et la règle sur le facteur 2, avec une boucle de type Euclide. Remarque importante : `(a/n) = 1` n'implique pas que `a` soit un carré modulo `n` (exemple : `(2/15) = 1`, mais 2 n'est pas un carré modulo 15).

### 5.6 Les trois tests de primalité

Pour les trois tests : les cas triviaux (`n < 2`, `n = 2, 3`, `n` pair) sont réglés directement, puis on choisit `rounds` bases `a` dans `[2, n-2]` (ou celles données par l'utilisateur).

**Fermat.** Si `n` est premier et `pgcd(a, n) = 1`, alors `a^(n-1) ≡ 1 (mod n)`. Le test déclare `n` composé si `pgcd(a, n) ≠ 1` ou si `a^(n-1) ≢ 1`. Faiblesse : les **nombres de Carmichael** (561, 1105, 1729...) vérifient la congruence pour toute base première avec `n`. Fermat les accepte, sauf quand la base tirée n'est pas première avec `n`. Il n'y a donc pas de borne d'erreur uniforme.

**Solovay-Strassen.** Si `n` est premier, alors `(a/n) ≡ a^((n-1)/2) (mod n)` (critère d'Euler). Le test calcule le symbole de Jacobi et compare. Si `n` est composé impair, au moins la moitié des bases sont des témoins : l'erreur par tour est au plus 1/2, soit au plus `2^(-k)` après `k` tours. Il détecte les nombres de Carmichael.

**Miller-Rabin.** On écrit `n - 1 = 2^s * d` avec `d` impair. Pour une base `a`, on calcule `x = a^d mod n`. Si `x = 1` ou `x = n-1`, la base ne dit rien. Sinon on élève `x` au carré jusqu'à `s - 1` fois : si on obtient `n-1`, la base ne dit rien, sinon `a` est un **témoin de Miller** et `n` est composé. Pour un composé impair, au moins 3/4 des bases sont des témoins : l'erreur par tour est au plus 1/4, soit au plus `4^(-k)` après `k` tours. C'est le test le plus fiable des trois. Un composé qui passe le test pour une base donnée est un pseudo-premier fort pour cette base (par exemple 2047 pour la base 2).

**Pourquoi les résultats peuvent différer.** Les trois tests cherchent des témoins de nature différente (Fermat : `a^(n-1) ≠ 1` ; Solovay-Strassen : Jacobi ≠ Euler ; Miller-Rabin : suite des carrés). Un composé peut tromper l'un et pas l'autre. Exemple du projet : 561 trompe Fermat pour les bases 2, 5, 7, mais pas Miller-Rabin sur 20 tours ; 2047 trompe Miller-Rabin pour la base 2 seule, mais pas pour la base 3.

### 5.7 Programme interactif

Le module se lance directement avec `python modular_arithmetic.py`. La fonction `main()` affiche un menu en boucle : l'utilisateur choisit l'algorithme (Barrett, Montgomery, exponentiation modulaire, Fermat, Solovay-Strassen, Miller-Rabin, comparaison des trois tests, Jacobi, pgcd et Bézout, inverse modulaire), puis saisit lui-même les nombres. Pour l'exponentiation et les tests de primalité, il choisit aussi la réduction (`%`, Barrett ou Montgomery), et pour les tests le nombre de tours.

Chaque option appelle une petite fonction `run_...` qui lit les entiers avec `read_int` (qui redemande en cas de saisie invalide), appelle l'algorithme du module et affiche le résultat. Les erreurs prévues (module pair pour Montgomery, `x` hors de `[0, n²[` pour Barrett, inverse inexistant, nombre de tours nul) sont attrapées dans `main()` et affichées sans arrêter le programme. Pour Barrett et Montgomery, le programme affiche aussi les valeurs intermédiaires (`mu`, `q`, `R`, `n'`).

## 6. Origine des méthodes

À distinguer pour la présentation orale :

- **Vu dans le cours** : pgcd et algorithme d'Euclide, fonction indicatrice d'Euler, résidus quadratiques, critère d'Euler, symboles de Legendre et de Jacobi (définition), tests de Miller-Rabin et de Solovay-Strassen (étapes et probabilités d'erreur). Le petit théorème de Fermat se déduit du théorème d'Euler vu en cours.
- **Complément, hors cours** : réduction de Barrett, multiplication de Montgomery, square and multiply, coefficients de Bézout par l'Euclide étendu itératif, calcul du symbole de Jacobi par réciprocité sans factorisation, test de Fermat avec contrôle du pgcd, notions de pseudo-premier et de Carmichael. Ces méthodes sont écrites à partir de connaissances générales d'arithmétique, pas à partir des diapositives fournies.

## 7. Vérification

La suite `tests/test_modular_arithmetic.py` contient **42 tests**, exécutés avec `python -m unittest discover -s tests -v` : **42 tests passés** (OK, environ 0,5 s), dont 9 tests du programme interactif avec des saisies simulées. Les graines aléatoires sont fixées, donc les résultats sont reproductibles.

Ce qui est vérifié :

- Barrett et Montgomery comparés à l'opérateur `%` pour des modules de 2 à 2048 bits, pairs et impairs (Barrett), valeurs aux bornes (`0`, `1`, `n-1`, `n`, `n²-1`), et exhaustivement pour tous les petits modules ;
- `mod_pow` comparé à `pow(a, e, n)` pour les trois méthodes : bases négatives ou plus grandes que `n`, exposant nul, module 1, exposant négatif, module pair ;
- identité de Bézout, inverses existants, inverses inexistants (`ValueError`) ;
- Jacobi comparé à Legendre calculé par le critère d'Euler pour tous les premiers < 200, multiplicativité en `n` ;
- primalité : tous les entiers de -5 à 499 pour les trois tests, nombres premiers de Mersenne (jusqu'à `2^521 - 1`), grands composés, nombres de Carmichael, pseudo-premiers forts en base 2, même verdict avec les trois méthodes de réduction ;
- entrées invalides : module pair pour Montgomery, `x` hors intervalle, bases hors de `[2, n-2]`, méthode inconnue.

## 8. Performances mesurées

Mesures obtenues avec `examples/benchmark.py` (Python 3.12.3, une machine de calcul partagée, meilleur de 5 séries, donc à lire comme des ordres de grandeur).

**Réduction d'un produit de deux nombres de n bits (microsecondes par appel).**

| bits | `x % n` | Barrett | Montgomery | init Barrett | init Montgomery |
| ---- | ------- | ------- | ---------- | ------------ | --------------- |
| 64   | 0,09    | 0,23    | 0,23       | 0,27         | 5,49            |
| 128  | 0,10    | 0,22    | 0,31       | 0,31         | 12,82           |
| 256  | 0,21    | 0,34    | 0,42       | 0,46         | 27,37           |
| 512  | 0,64    | 0,89    | 0,95       | 1,01         | 60,38           |
| 1024 | 1,76    | 3,01    | 2,90       | 2,62         | 156,79          |
| 2048 | 6,18    | 9,97    | 10,77      | 8,48         | 496,77          |

**Exponentiation modulaire, exposant de n bits (microsecondes par appel).**

| bits | `pow()` natif | mod_pow plain | Barrett | Montgomery |
| ---- | ------------- | ------------- | ------- | ---------- |
| 64   | 7,0           | 10,7          | 22,5    | 35,6       |
| 128  | 20,8          | 35,5          | 55,5    | 88,6       |
| 256  | 88,6          | 120,0         | 161,7   | 227,5      |
| 512  | 544,2         | 708,8         | 937,6   | 1190,4     |
| 1024 | 3117,0        | 4022,4        | 5877,9  | 5748,8     |
| 2048 | 20497,6       | 26970,3       | 38062,0 | 41213,6    |

**Lecture honnête des résultats.**

- En Python, l'opérateur `%` et `pow` natifs sont les plus rapides à toutes les tailles. Ils sont écrits en C. Barrett et Montgomery exécutent plusieurs opérations Python (multiplications, décalages, masques, appels de méthode) là où `%` fait une seule opération en C. Ce résultat n'est pas surprenant et on ne peut pas prétendre le contraire.
- L'efficacité mathématique est un autre sujet : Barrett et Montgomery remplacent la division par des multiplications et des décalages, ce qui est avantageux en C, en assembleur ou en matériel, notamment pour les gros modules et les nombreuses multiplications avec un même module.
- Le précalcul de Montgomery est cher en Python (environ 500 µs à 2048 bits) parce que l'Euclide étendu est exécuté en Python. Il est amorti sur une exponentiation complète (environ 20 000 µs), mais pas sur une multiplication isolée.
- Dans Miller-Rabin avec `method="montgomery"`, les carrés passent par `mod_pow` et recalculent le précalcul à chaque appel. C'est correct mais peu efficace ; le résultat est le même qu'avec les autres méthodes (testé).

## 9. Complexité

Notation : `k` est le nombre de bits de `n`, et une multiplication de deux nombres de `k` bits coûte `O(k²)` avec la méthode scolaire.

- Euclide et Euclide étendu : `O(k)` divisions.
- Barrett : une division au précalcul, puis par réduction 2 multiplications, un décalage et au plus 2 soustractions.
- Montgomery : précalcul par Euclide étendu ; par réduction 2 multiplications, un masque, un décalage et au plus 1 soustraction.
- Square and multiply : `k` carrés et en moyenne `k/2` multiplications, soit environ `1,5k` multiplications modulaires, donc `O(k³)` opérations binaires.
- Un tour d'un test de primalité coûte une exponentiation modulaire (Jacobi coûte `O(k²)` de plus pour Solovay-Strassen).

## 10. Limites et pistes d'amélioration

- Le module `random` n'est pas cryptographiquement sûr ; pour de vraies clés on utiliserait `secrets`.
- Le code n'est pas protégé contre les attaques par canaux auxiliaires (temps d'exécution dépendant de l'exposant).
- Les tests sont probabilistes : un nombre déclaré premier est « probablement premier ».
- Améliorations possibles : précalcul réutilisé entre les tours de Miller-Rabin avec Montgomery, division préalable par de petits nombres premiers, fenêtre glissante dans l'exponentiation, implémentation en C pour que Barrett et Montgomery deviennent réellement avantageux.

## 11. Conclusion

Le module couvre les exigences du sujet : deux réductions rapides (Barrett et Montgomery), un square and multiply avec choix de la réduction, trois tests de primalité (Fermat, Solovay-Strassen, Miller-Rabin) et le symbole de Jacobi, le tout dans un seul fichier vérifié par 42 tests qui passent. Les mesures montrent que, en Python pur, les opérations natives restent plus rapides ; l'intérêt de Barrett et de Montgomery est d'ordre algorithmique et se révèle dans des implémentations de plus bas niveau.
