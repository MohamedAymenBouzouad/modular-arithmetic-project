"""Arithmétique modulaire rapide.

Contenu : outils de base (pgcd, inverse), réduction de Barrett, réduction de
Montgomery, exponentiation modulaire (square and multiply), symbole de Jacobi
et trois tests de primalité (Fermat, Solovay-Strassen, Miller-Rabin).
"""

import random


# ---------------------------------------------------------------
# Outils de base
# ---------------------------------------------------------------

def gcd(a, b):
    """Algorithme d'Euclide."""
    while b:
        a, b = b, a % b
    return abs(a)


def extended_gcd(a, b):
    """Euclide étendu : renvoie (g, u, v) avec a*u + b*v = g = pgcd(a, b)."""
    old_r, r = a, b
    old_u, u = 1, 0
    old_v, v = 0, 1
    while r:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_u, u = u, old_u - q * u
        old_v, v = v, old_v - q * v
    if old_r < 0:
        old_r, old_u, old_v = -old_r, -old_u, -old_v
    return old_r, old_u, old_v


def mod_inverse(a, n):
    """Inverse de a modulo n, erreur si pgcd(a, n) != 1."""
    if n <= 0:
        raise ValueError("le module doit être positif")
    g, u, _ = extended_gcd(a % n, n)
    if g != 1:
        raise ValueError(f"{a} n'est pas inversible modulo {n}")
    return u % n


# ---------------------------------------------------------------
# Réduction de Barrett
# ---------------------------------------------------------------

class Barrett:
    """Réduction de Barrett pour un module n >= 2 (pair ou impair).

    On remplace la division par n par une multiplication par mu = 4^k // n,
    suivie d'un décalage de bits. La seule vraie division est dans __init__.
    """

    def __init__(self, n):
        if n < 2:
            raise ValueError("le module doit être >= 2")
        self.n = n
        self.k = n.bit_length()
        self.mu = (1 << (2 * self.k)) // n
        self.limit = n * n

    def reduce(self, x):
        """Renvoie x mod n pour 0 <= x < n^2."""
        if x < 0 or x >= self.limit:
            raise ValueError("x doit vérifier 0 <= x < n^2")
        q = (x * self.mu) >> (2 * self.k)    # estimation du quotient
        r = x - q * self.n
        while r >= self.n:                   # q est trop petit d'au plus 2
            r -= self.n
        return r

    def mul(self, a, b):
        """a*b mod n, avec a et b déjà dans [0, n[."""
        return self.reduce(a * b)


# ---------------------------------------------------------------
# Réduction de Montgomery
# ---------------------------------------------------------------

class Montgomery:
    """Multiplication de Montgomery, module n impair >= 3.

    On travaille avec R = 2^k > n. Un nombre a est représenté par a*R mod n.
    La réduction n'utilise que des multiplications, des masques et des
    décalages, jamais de division par n.
    """

    def __init__(self, n):
        if n < 3 or n % 2 == 0:
            raise ValueError("le module doit être impair et >= 3")
        self.n = n
        self.k = n.bit_length()
        self.R = 1 << self.k
        self.mask = self.R - 1
        self.n_prime = (-mod_inverse(n, self.R)) % self.R   # -n^-1 mod R
        self.R2 = (self.R * self.R) % n
        self.one = self.R % n                               # 1 en repr. de Montgomery

    def reduce(self, t):
        """Renvoie t * R^-1 mod n pour 0 <= t < n*R."""
        if t < 0 or t >= self.n * self.R:
            raise ValueError("t doit vérifier 0 <= t < n*R")
        m = ((t & self.mask) * self.n_prime) & self.mask
        s = (t + m * self.n) >> self.k       # t + m*n est divisible par R
        if s >= self.n:
            s -= self.n
        return s

    def to_mont(self, a):
        return self.reduce((a % self.n) * self.R2)

    def from_mont(self, a):
        return self.reduce(a)

    def mul(self, a, b):
        """Produit de deux nombres en représentation de Montgomery."""
        return self.reduce(a * b)


# ---------------------------------------------------------------
# Exponentiation modulaire (square and multiply)
# ---------------------------------------------------------------

def mod_pow(base, exp, n, method="plain"):
    """base^exp mod n par carrés successifs.

    method : "plain" (opérateur %), "barrett" ou "montgomery".
    Un exposant négatif utilise l'inverse de la base.
    """
    if n < 1:
        raise ValueError("le module doit être >= 1")
    if exp < 0:
        base = mod_inverse(base, n)
        exp = -exp
    if n == 1:
        return 0
    base %= n

    if method == "plain":
        mul = lambda a, b: (a * b) % n
        x, result = base, 1
        convert_back = lambda v: v
    elif method == "barrett":
        mul = Barrett(n).mul
        x, result = base, 1
        convert_back = lambda v: v
    elif method == "montgomery":
        m = Montgomery(n)
        mul = m.mul
        x, result = m.to_mont(base), m.one
        convert_back = m.from_mont
    else:
        raise ValueError(f"méthode inconnue : {method}")

    # on lit les bits de l'exposant de gauche à droite
    for bit in bin(exp)[2:]:
        result = mul(result, result)
        if bit == "1":
            result = mul(result, x)
    return convert_back(result)


# ---------------------------------------------------------------
# Symbole de Jacobi
# ---------------------------------------------------------------

def jacobi(a, n):
    """Symbole de Jacobi (a/n), n impair positif. Vaut -1, 0 ou 1."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("n doit être impair et positif")
    a %= n
    result = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:    # loi de réciprocité
            result = -result
        a %= n
    return result if n == 1 else 0


# ---------------------------------------------------------------
# Tests de primalité
# ---------------------------------------------------------------

def _trivial_cases(n):
    """True/False si n se tranche sans test, None sinon."""
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0:
        return False
    return None


def _choose_bases(n, rounds, rng, bases):
    if bases is not None:
        for a in bases:
            if not 2 <= a <= n - 2:
                raise ValueError("chaque base doit être dans [2, n-2]")
        return list(bases)
    if rounds < 1:
        raise ValueError("le nombre de tours doit être >= 1")
    rng = rng or random
    return [rng.randrange(2, n - 1) for _ in range(rounds)]


def is_prime_fermat(n, rounds=20, rng=None, bases=None, method="plain"):
    """Test de Fermat : a^(n-1) = 1 mod n pour tout a premier avec n."""
    trivial = _trivial_cases(n)
    if trivial is not None:
        return trivial
    for a in _choose_bases(n, rounds, rng, bases):
        if gcd(a, n) != 1:
            return False
        if mod_pow(a, n - 1, n, method) != 1:
            return False
    return True


def is_prime_solovay_strassen(n, rounds=20, rng=None, bases=None, method="plain"):
    """Test de Solovay-Strassen : (a/n) = a^((n-1)/2) mod n."""
    trivial = _trivial_cases(n)
    if trivial is not None:
        return trivial
    for a in _choose_bases(n, rounds, rng, bases):
        if gcd(a, n) != 1:
            return False
        j = jacobi(a, n) % n             # -1 devient n-1
        if mod_pow(a, (n - 1) // 2, n, method) != j:
            return False
    return True


def is_prime_miller_rabin(n, rounds=20, rng=None, bases=None, method="plain"):
    """Test de Miller-Rabin avec n - 1 = 2^s * d, d impair."""
    trivial = _trivial_cases(n)
    if trivial is not None:
        return trivial
    s, d = 0, n - 1
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _choose_bases(n, rounds, rng, bases):
        x = mod_pow(a, d, n, method)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = mod_pow(x, 2, n, method)
            if x == n - 1:
                break
        else:
            return False                 # a est un témoin de Miller
    return True


# ---------------------------------------------------------------
# Programme interactif
# ---------------------------------------------------------------

def read_int(prompt, default=None):
    """Demande un entier, redemande tant que la saisie est invalide."""
    while True:
        text = input(prompt).strip()
        if not text and default is not None:
            return default
        try:
            return int(text)
        except ValueError:
            print("Veuillez entrer un nombre entier.")


def read_method():
    names = {"1": "plain", "2": "barrett", "3": "montgomery"}
    print("Réduction utilisée : 1) opérateur %   2) Barrett   3) Montgomery")
    while True:
        choice = input("Choix [1] : ").strip() or "1"
        if choice in names:
            return names[choice]
        print("Choix invalide.")


def run_barrett():
    x = read_int("x : ")
    n = read_int("n (module) : ")
    b = Barrett(n)
    r = b.reduce(x)                      # lève une erreur si x n'est pas dans [0, n^2[
    q = (x * b.mu) >> (2 * b.k)
    print(f"k = {b.k}, mu = 4^k // n = {b.mu}")
    print(f"q = (x * mu) >> {2 * b.k} = {q}")
    print(f"x - q*n = {x - q * n}  (puis corrections éventuelles)")
    print(f"{x} mod {n} = {r}")


def run_montgomery():
    a = read_int("a : ")
    b = read_int("b : ")
    n = read_int("n (module impair) : ")
    m = Montgomery(n)
    a_m, b_m = m.to_mont(a), m.to_mont(b)
    print(f"R = {m.R}, n' = {m.n_prime}")
    print(f"a -> {a_m}, b -> {b_m} (représentation de Montgomery)")
    result = m.from_mont(m.mul(a_m, b_m))
    print(f"{a} * {b} mod {n} = {result}")


def run_mod_pow():
    base = read_int("base : ")
    exp = read_int("exposant : ")
    n = read_int("n (module) : ")
    method = read_method()
    print(f"{base}^{exp} mod {n} = {mod_pow(base, exp, n, method)}")


def run_jacobi():
    a = read_int("a : ")
    n = read_int("n (impair, positif) : ")
    print(f"({a}/{n}) = {jacobi(a, n)}")


def run_gcd():
    a = read_int("a : ")
    b = read_int("b : ")
    g, u, v = extended_gcd(a, b)
    print(f"pgcd({a}, {b}) = {g}")
    print(f"Bézout : {a}*({u}) + {b}*({v}) = {g}")


def run_inverse():
    a = read_int("a : ")
    n = read_int("n (module) : ")
    print(f"inverse de {a} modulo {n} = {mod_inverse(a, n)}")


PRIMALITY_TESTS = {
    "Fermat": is_prime_fermat,
    "Solovay-Strassen": is_prime_solovay_strassen,
    "Miller-Rabin": is_prime_miller_rabin,
}


def run_primality(names):
    n = read_int("n : ")
    rounds = read_int("Nombre de tours [20] : ", 20)
    method = read_method()
    for name in names:
        prime = PRIMALITY_TESTS[name](n, rounds=rounds, method=method)
        verdict = "probablement premier" if prime else "composé"
        print(f"{name:17s}: {n} est {verdict}")


MENU = """
===== Arithmétique modulaire =====
 1) Réduction de Barrett (x mod n)
 2) Multiplication de Montgomery (a*b mod n)
 3) Exponentiation modulaire (square and multiply)
 4) Test de Fermat
 5) Test de Solovay-Strassen
 6) Test de Miller-Rabin
 7) Comparer les trois tests
 8) Symbole de Jacobi
 9) pgcd et identité de Bézout
10) Inverse modulaire
 0) Quitter"""


def main():
    actions = {
        "1": run_barrett,
        "2": run_montgomery,
        "3": run_mod_pow,
        "4": lambda: run_primality(["Fermat"]),
        "5": lambda: run_primality(["Solovay-Strassen"]),
        "6": lambda: run_primality(["Miller-Rabin"]),
        "7": lambda: run_primality(list(PRIMALITY_TESTS)),
        "8": run_jacobi,
        "9": run_gcd,
        "10": run_inverse,
    }
    try:
        while True:
            print(MENU)
            choice = input("Votre choix : ").strip()
            if choice == "0":
                break
            if choice not in actions:
                print("Choix invalide.")
                continue
            try:
                actions[choice]()
            except ValueError as error:
                print(f"Erreur : {error}")
    except (EOFError, KeyboardInterrupt):
        print()


if __name__ == "__main__":
    main()
