# McEliece simplifié avec un code de Goppa binaire

Implémentation pédagogique du cryptosystème post-quantique **McEliece** à partir d'un petit **code de Goppa binaire** et de son décodeur de **Patterson**.

Projet réalisé dans le cadre du *Programming Assignment 6 – Post-Quantum Cryptography* (Dr. Amor Gueddana, ENICarthage, 2026–2027).

> ⚠️ Projet éducatif : les paramètres sont volontairement minuscules (n = 16). Ce code n'offre **aucune sécurité réelle**.

## Principe

| Étape | Ce qui se passe |
|---|---|
| Code de Goppa | Corps GF(2⁴), polynôme de Goppa g(z) irréductible de degré t = 2, support L = les 16 éléments de GF(16). On obtient un code **[n = 16, k = 8]** qui corrige **t = 2 erreurs**. |
| Clé publique | `G_pub = S · G · P` : S (k × k) inversible mélange les messages, P (n × n) permutation mélange les positions. On publie `(G_pub, t)`. |
| Clé privée | `S`, `P`, `g(z)` et `L` : ce qui permet de retrouver la structure de Goppa et de décoder. |
| Chiffrement | `y = m · G_pub + e`, avec une erreur aléatoire e de poids t. |
| Déchiffrement | `y · P⁻¹` → décodage de Patterson (corrige e) → lecture de `m·S` → multiplication par `S⁻¹`. |

## Résultats

### Tâche 1 : le code
- `n = 16`, `k = 8` (borne théorique `k ≥ n − m·t = 8`)
- distance minimale calculée par énumération : **d = 5** (= 2t + 1), donc **2 erreurs corrigibles**
- vérification `G · Hᵀ = 0`

### Tâche 4 : taux de récupération selon le nombre d'erreurs w
5 clés aléatoires × 200 messages pour chaque valeur de w.

![Taux de récupération](success_rate.png)

| w | Code [16, 8], t = 2 | Code [32, 17], t = 3 |
|---|---|---|
| 0 | 100 % | 100 % |
| 1 | 100 % | 100 % |
| 2 | 100 % | 100 % |
| 3 | 0 % | 100 % |
| 4 | 0 % | 0 % |
| 5 | 0 % | 0 % |

Le résultat est tranché : **100 % tant que w ≤ t, 0 % dès que w > t**. Le décodeur renvoie toujours un mot de code à distance ≤ t du chiffré. Si w > t, le bon mot de code est trop loin pour être trouvé : soit le décodeur signale l'échec, soit il tombe sur un autre mot de code (mauvais message).

### Tâche 5 : tailles de clés

| | Clé publique | Clé privée | Ciphertext |
|---|---|---|---|
| Notre McEliece jouet (n = 16) | 16 octets | 25 octets | 2 octets |
| Classic McEliece 348864 | 261 120 octets | 6 492 octets | 96 octets |
| ML-KEM-512 (Kyber) | 800 octets | 1 632 octets | 768 octets |

La clé publique de McEliece est environ **326 fois** plus grande que celle de Kyber, mais son ciphertext est beaucoup plus petit. La discussion complète (problèmes mathématiques, historique de la cryptanalyse depuis 1978) se trouve à la fin du notebook.

## Installation

```bash
git clone https://github.com/AbdouliM/mceliece-goppa.git
cd mceliece-goppa
pip install -r requirements.txt
```

Sur Google Colab : `!pip install galois` (numpy et matplotlib sont déjà installés).

## Utilisation

- **Notebook** (recommandé) : `jupyter notebook demo.ipynb`, toutes les tâches avec explications. Il est aussi lisible directement sur GitHub.
- **Terminal** : `python main.py`
  - `--pause` : attendre Entrée entre chaque tâche
  - `--m 5 --t 3 --seed 7` : changer les paramètres

## Structure

| Fichier | Rôle |
|---|---|
| `goppa.py` | Code de Goppa : matrices H et G, encodage, distance minimale, décodage de Patterson |
| `mceliece.py` | Génération de clés, chiffrement, déchiffrement, tailles de clés |
| `experiments.py` | Tâche 4 (taux de succès) et tâche 5 (comparaison avec Kyber) |
| `demo.ipynb` | Démo complète des 5 tâches, avec résultats |
| `main.py` | Même démo, en terminal |

## Bibliothèques utilisées

| Bibliothèque | Utilisée pour |
|---|---|
| `galois` | Corps GF(2^m), polynômes (division, `egcd`, puissance modulaire, test d'irréductibilité), algèbre linéaire sur GF(2) |
| `numpy` | Tirages aléatoires, permutations, matrices |
| `matplotlib` | Graphique de la tâche 4 |

Écrit à la main : la construction de la matrice H du code de Goppa, le décodeur de Patterson, McEliece (génération de clés, chiffrement, déchiffrement) et les expériences.

## Références

- [Classic McEliece – site officiel](https://classic.mceliece.org/)
- [Open Quantum Safe – liboqs](https://openquantumsafe.org/liboqs/algorithms/)
- NIST FIPS 203 – *Module-Lattice-Based Key-Encapsulation Mechanism Standard* (ML-KEM)
