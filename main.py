"""Version terminal de la démo :  python main.py [--m 4] [--t 2] [--seed 2026] [--pause]"""
import argparse
import numpy as np

from goppa import GoppaCode, make_field, random_irreducible
from mceliece import keygen, encrypt, decrypt
from experiments import success_rates, plot_success, print_key_sizes


def step(title, pause):
    if pause:
        input("\n[Entrée pour continuer]")
    print("\n" + "=" * 70 + f"\n{title}\n" + "=" * 70)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=4)
    ap.add_argument("--t", type=int, default=2)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--pause", action="store_true", help="attendre Entrée entre les étapes")
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)

    step("Tâche 1 – Goppa code", a.pause)
    F = make_field(a.m)
    code = GoppaCode(F, random_irreducible(F, a.t, rng))
    with F.repr("power"):
        print("g(z) =", code.g, "| irréductible :", code.g.is_irreducible())
    print("H binaire :", code.H.shape, "| G :", code.G.shape)
    print("G·Hᵀ = 0 ?", not (code.G @ code.H.T).any())
    print(f"n = {code.n}, k = {code.k} (≥ n − m·t = {code.n - a.m * a.t})")
    if code.k <= 20:                                    # énumération 2^k raisonnable
        d = code.min_distance()
        print(f"d = {d} (≥ 2t+1 = {2 * a.t + 1}) -> corrige {(d - 1) // 2} erreurs")

    step("Tâche 2 – Clés : G_pub = S·G·P", a.pause)
    pk, sk = keygen(a.m, a.t, rng, code=code)
    print("rang(S) =", np.linalg.matrix_rank(sk["S"]), "| G_pub :", pk["G_pub"].shape,
          "| rang(G_pub) =", np.linalg.matrix_rank(pk["G_pub"]))
    print("G_pub =\n", pk["G_pub"])

    step("Tâche 3 – Chiffrement / déchiffrement", a.pause)
    msg = rng.integers(0, 2, size=code.k, dtype=np.uint8)
    y, e = encrypt(pk, msg, rng)
    m_rec = decrypt(sk, y)
    print("m  =", msg, "\ne  =", e, "\ny  =", y, "\nm' =", m_rec)
    print("OK" if np.array_equal(msg, m_rec) else "ÉCHEC")

    step("Tâche 4 – Taux de succès selon w", a.pause)
    res = success_rates(a.m, a.t, range(0, a.t + 4), seed=a.seed)
    print("  w | succès | échec détecté | mauvais message")
    for w, (ok, det, bad) in res.items():
        print(f" {w:2d} | {100 * ok:5.1f}% | {100 * det:12.1f}% | {100 * bad:6.1f}%")
    print("graphique :", plot_success({(a.m, a.t, code.n, code.k): res}, "success_rate_main.png"))

    step("Tâche 5 – Tailles de clés", a.pause)
    print_key_sizes(pk, sk)


if __name__ == "__main__":
    main()
