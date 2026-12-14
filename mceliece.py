"""McEliece simplifié : G_pub = S·G·P."""
import numpy as np

from goppa import GF2, GoppaCode, make_field, random_irreducible


def keygen(m, t, rng, code=None):
    """code : Goppa code déjà construit (optionnel), sinon tiré au hasard."""
    if code is None:
        F = make_field(m)
        code = GoppaCode(F, random_irreducible(F, t, rng))        # support = tout GF(2^m)
    k, n = code.k, code.n

    while True:                                                   # S inversible : rang k
        S = GF2(rng.integers(0, 2, size=(k, k), dtype=np.uint8))
        if np.linalg.matrix_rank(S) == k:
            break
    P = GF2(np.eye(n, dtype=np.uint8)[rng.permutation(n)])        # matrice de permutation
    G_pub = S @ code.G @ P

    public_key = {"G_pub": G_pub, "t": t}
    private_key = {"code": code, "S": S, "P": P,
                   "S_inv": np.linalg.inv(S), "P_inv": P.T}       # P⁻¹ = Pᵀ
    return public_key, private_key


def random_error(n, w, rng):
    """Vecteur de longueur n et de Hamming weight exactement w."""
    e = GF2.Zeros(n)
    e[rng.choice(n, size=w, replace=False)] = 1
    return e


def encrypt(public_key, msg, rng, w=None):
    """y = m·G_pub + e. Par défaut w = t (cas réel)."""
    G_pub = public_key["G_pub"]
    w = public_key["t"] if w is None else w
    e = random_error(G_pub.shape[1], w, rng)
    return GF2(msg) @ G_pub + e, e


def decrypt(private_key, y):
    code = private_key["code"]
    y1 = GF2(y) @ private_key["P_inv"]            # = (mS)·G + e·P⁻¹
    c = code.decode(y1)                           # Patterson retire l'erreur
    mS = code.extract_message(c)                  # c = (mS)·G
    return mS @ private_key["S_inv"]              # m = (mS)·S⁻¹


def key_sizes_bits(public_key, private_key):
    """Tailles en bits, stockage naïf (matrices complètes) et compact."""
    code = private_key["code"]
    k, n, m, t = code.k, code.n, code.F.degree, code.t
    return {
        "public (G_pub complète, k·n)": k * n,
        "public (forme systématique, k·(n−k))": k * (n - k),
        "privée : S (k²)": k * k,
        "privée : P (permutation, n·⌈log2 n⌉)": n * int(np.ceil(np.log2(n))),
        "privée : g (t coefficients de m bits)": t * m,
        "privée : support L (n·m)": n * m,
    }
