"""Binary Goppa code Γ(L, g) et décodage de Patterson.
Corps fini, polynômes et algèbre linéaire sur GF(2) : bibliothèque galois."""
import itertools
import numpy as np
import galois

GF2 = galois.GF(2)


class DecodingError(Exception):
    """Levée quand Patterson ne trouve pas une erreur cohérente (cas w > t)."""


def make_field(m):
    """GF(2^m) ; pour m = 4, galois utilise x^4 + x + 1 (primitif)."""
    return galois.GF(2**m)


def random_irreducible(F, t, rng):
    """Polynôme unitaire de degré t, irréductible sur GF(2^m)."""
    while True:
        c = rng.integers(0, F.order, size=t)                       # coefficients de z^0 à z^(t-1)
        g = galois.Poly(list(c) + [1], field=F, order="asc")
        if g.is_irreducible():
            return g


class GoppaCode:
    def __init__(self, F, g, L=None):
        self.F, self.g, self.t = F, g, g.degree
        self.L = F.elements if L is None else F(L)                 # support
        self.n = len(self.L)
        self.z = galois.Poly([1, 0], field=F)

        # Conditions de la définition
        assert len(set(self.L.tolist())) == self.n, "support : éléments distincts"
        assert np.all(g(self.L) != 0), "g(αi) ≠ 0 requis"
        assert g.is_irreducible(), "g doit être irréductible"

        # 1/(z − αi) mod g, pour chaque position i
        self.inv_lin = [self.inv_mod(self.z - a) for a in self.L]

        # H[j][i] = αi^j / g(αi)  (t × n sur GF(2^m))
        self.H_ext = np.vstack([self.L**j / g(self.L) for j in range(self.t)])
        # Chaque élément devient m bits -> matrice binaire (m·t) × n
        self.H = GF2(np.vstack([row.vector().T for row in self.H_ext]))

        G = self.H.null_space()                                   # codewords = noyau de H
        self.G = G.row_reduce()                                   # identité sur l'information set
        self.k = self.G.shape[0]
        self.info_set = [int(np.argmax(r != 0)) for r in self.G]  # colonne pivot de chaque ligne

    def inv_mod(self, a):
        """Inverse modulo g par Bézout (galois.egcd) ; existe car g est irréductible."""
        d, s, _ = galois.egcd(a % self.g, self.g)
        assert d.degree == 0, "pas inversible modulo g"
        return s % self.g

    # ---------- encodage ----------
    def encode(self, msg):
        return GF2(msg) @ self.G

    def extract_message(self, codeword):
        """G est échelonnée : le message se lit sur les colonnes pivots."""
        return GF2(codeword)[self.info_set]

    def min_distance(self):
        """Poids minimal des 2^k − 1 codewords non nuls (k petit uniquement)."""
        msgs = GF2(list(itertools.product([0, 1], repeat=self.k))[1:])
        return int(np.asarray(msgs @ self.G).sum(axis=1).min())

    # ---------- décodage ----------
    def syndrome_poly(self, y):
        """s(z) = Σ yi / (z − αi)  mod g.  Nul ⇔ y est un codeword."""
        s = galois.Poly.Zero(self.F)
        for i in np.flatnonzero(y):
            s += self.inv_lin[i]
        return s

    def patterson(self, y, trace=None):
        """Renvoie e (poids ≤ t) tel que y + e soit un codeword.
        trace : dict optionnel qui reçoit les valeurs intermédiaires (pour la démo)."""
        g, t, z = self.g, self.t, self.z
        trace = {} if trace is None else trace
        s = self.syndrome_poly(y)
        trace["s"] = s
        if s == 0:
            return GF2.Zeros(self.n)                                # aucune erreur

        T = self.inv_mod(s)                                       # T = s⁻¹ mod g
        trace["T"] = T
        if T == z:
            sigma = z                                             # T = z : σ(z) = z
        else:
            # √(T + z) dans le corps GF(2^m)[z]/g à 2^(m·t) éléments
            tau = pow(T + z, 2 ** (self.F.degree * t - 1), g)
            # Euclide étendu arrêté tôt : a ≡ b·τ mod g, deg a ≤ t/2
            r0, r1, b0, b1 = g, tau, galois.Poly.Zero(self.F), galois.Poly.One(self.F)
            while r1.degree > t // 2:
                q, r = divmod(r0, r1)
                r0, r1 = r1, r
                b0, b1 = b1, b0 - q * b1
            a, b = r1, b1
            trace.update(tau=tau, a=a, b=b)
            sigma = a**2 + z * b**2                               # σ = a² + z·b²

        trace["sigma"] = sigma
        e = GF2((sigma(self.L) == 0).astype(int))                 # racines de σ = erreurs
        w = int(np.asarray(e).sum())
        if w != sigma.degree or w > t:
            raise DecodingError("σ n'a pas deg(σ) racines dans le support")
        if self.syndrome_poly(GF2(y) + e) != 0:
            raise DecodingError("y + e n'est pas un codeword")
        return e

    def decode(self, y, trace=None):
        """Corrige jusqu'à t erreurs et renvoie le codeword."""
        return GF2(y) + self.patterson(y, trace)
