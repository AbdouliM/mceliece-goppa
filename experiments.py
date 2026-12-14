"""Tâches 4 et 5 : taux de récupération selon le nombre d'erreurs, tailles de clés."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from goppa import DecodingError
from mceliece import keygen, encrypt, decrypt, key_sizes_bits


def success_rates(m, t, w_values, n_keys=5, n_msgs=200, seed=0):
    """Pour chaque w : proportions (succès, échec détecté, mauvais message silencieux)."""
    rng = np.random.default_rng(seed)
    keys = [keygen(m, t, rng) for _ in range(n_keys)]      # plusieurs clés aléatoires
    results = {}
    for w in w_values:
        ok = detected = wrong = 0
        for pk, sk in keys:
            k = pk["G_pub"].shape[0]
            for _ in range(n_msgs):
                msg = rng.integers(0, 2, size=k, dtype=np.uint8)
                y, _ = encrypt(pk, msg, rng, w=w)
                try:
                    ok_now = np.array_equal(decrypt(sk, y), msg)
                    ok += ok_now
                    wrong += not ok_now                    # décodé vers un autre codeword
                except DecodingError:
                    detected += 1                          # Patterson signale l'échec
        total = n_keys * n_msgs
        results[w] = (ok / total, detected / total, wrong / total)
    return results


def plot_success(all_results, path="success_rate.png"):
    fig, ax = plt.subplots(figsize=(7, 4))
    for (m, t, n, k), res in all_results.items():
        ws = list(res)
        ax.plot(ws, [100 * res[w][0] for w in ws], marker="o", label=f"[n={n}, k={k}], t={t}")
        ax.axvline(t + 0.5, ls=":", lw=1, color=ax.lines[-1].get_color())
    ax.set_xlabel("Nombre d'erreurs ajoutées w")
    ax.set_ylabel("Messages récupérés (%)")
    ax.set_title("Récupération correcte selon w (ligne pointillée : limite t)")
    ax.set_ylim(-5, 105)
    ax.grid(alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


# Tailles officielles en octets (liboqs / classic.mceliece.org / FIPS 203)
REFERENCE_SIZES = {
    "Classic McEliece 348864 (niveau 1)": (261120, 6492, 96),
    "ML-KEM-512 (niveau 1)": (800, 1632, 768),
    "ML-KEM-768 (niveau 3)": (1184, 2400, 1088),
    "ML-KEM-1024 (niveau 5)": (1568, 3168, 1568),
}


def print_key_sizes(pk, sk):
    sizes = key_sizes_bits(pk, sk)
    print("Notre McEliece jouet :")
    for name, bits in sizes.items():
        print(f"  {name:45s} {bits:5d} bits = {bits / 8:6.1f} octets")
    priv = sum(v for kname, v in sizes.items() if kname.startswith("privée"))
    print(f"  {'privée totale (S + P + g + L)':45s} {priv:5d} bits = {priv / 8:6.1f} octets")
    print("\nRéférences réelles (octets) : clé publique | clé privée | ciphertext")
    for name, (pub, priv_b, ct) in REFERENCE_SIZES.items():
        print(f"  {name:38s} {pub:>8,} | {priv_b:>6,} | {ct:>5,}")
