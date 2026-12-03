# Réduction modulaire rapide, exponentiation modulaire et tests de primalité

Projet universitaire en Python. Tous les algorithmes sont dans un seul module,
`modular_arithmetic.py`, sans aucune bibliothèque externe.

## Contenu du module

| Élément                                        | Fonction ou classe                   |
| ---------------------------------------------- | ------------------------------------ |
| pgcd, Bézout, inverse modulaire                | `gcd`, `extended_gcd`, `mod_inverse` |
| Réduction de Barrett                           | `Barrett`                            |
| Réduction et multiplication de Montgomery      | `Montgomery`                         |
| Exponentiation modulaire (square and multiply) | `mod_pow(base, exp, n, method)`      |
| Symbole de Jacobi                              | `jacobi`                             |
| Test de Fermat                                 | `is_prime_fermat`                    |
| Test de Solovay-Strassen                       | `is_prime_solovay_strassen`          |
| Test de Miller-Rabin                           | `is_prime_miller_rabin`              |
| Programme interactif                           | `main`                               |

## Arborescence

```
modular-arithmetic-project/
├── modular_arithmetic.py
├── tests/test_modular_arithmetic.py
├── examples/demonstrations.py
├── examples/benchmark.py
├── requirements.txt
├── README.md
└── rapport_technique.md
```

## Installation

Python 3.8 ou plus récent. Rien à installer.

## Utilisation

```python
from modular_arithmetic import Barrett, Montgomery, mod_pow, is_prime_miller_rabin

Barrett(97).reduce(3000)                 # 90
mod_pow(7, 13, 11)                       # 2
mod_pow(7, 13, 11, method="barrett")     # 2
mod_pow(7, 13, 11, method="montgomery")  # 2 (module impair obligatoire)
is_prime_miller_rabin(2**61 - 1)         # True
```

Les trois tests acceptent `rounds` (nombre de tours), `rng` (un
`random.Random(graine)` pour des résultats reproductibles), `bases` (bases
imposées) et `method` (stratégie de réduction).

## Mode interactif

```
python modular_arithmetic.py
```

Un menu permet de choisir l'algorithme (Barrett, Montgomery, exponentiation
modulaire, Fermat, Solovay-Strassen, Miller-Rabin, Jacobi, pgcd, inverse) et de
saisir ses propres nombres. Pour les tests de primalité et l'exponentiation, on
choisit aussi la réduction (`%`, Barrett ou Montgomery).

## Lancer les tests, les démonstrations et le benchmark

```
python -m unittest discover -s tests -v
python examples/demonstrations.py
python examples/benchmark.py
```

## Limites

- Montgomery exige un module impair. Barrett accepte tout module n >= 2 mais
  seulement pour x < n².
- Les tests de primalité sont probabilistes. Le module `random` n'est pas
  cryptographiquement sûr.
- En Python, Barrett et Montgomery sont plus lents que `%` et `pow` natifs
  (voir le rapport pour les mesures).

Le détail de l'architecture, des méthodes et des mesures est dans
`rapport_technique.md`.

## Identification

- **Nom et prénom :** BOUZOUAD Mohamed Aymen
- **Matricule :** 232331201216
- **Groupe :** Group3
