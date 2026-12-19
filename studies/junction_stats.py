"""Junction statistics of other reported maze experiments (Section 6.12, Table 5).

Reads reported probabilities of a correct choice at a junction through the pair
law of eqn (16), P = Phi(Delta / (sqrt(2) sigma)), and tests the k-option
comparator on the two- and three-path rates of Khatun et al. (2024).
"""
import json
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm

REPORTED = [  # (system, source, probability of the correct two-way choice)
    ("Camphor disk, shorter of two paths", "Khatun et al. 2024", 0.80),
    ("Pentanol disk, shorter of two paths", "Khatun et al. 2024", 0.88),
    ("Echolocating droplet, open branch", "Mukhopadhyay et al. 2026", 0.80),
    ("Micellar swimmer, branch without recent trail", "Jin et al. 2017 (anticorrelation -0.8)", 0.90),
]
THREE_PATH = {"camphor": (0.80, 0.68), "pentanol": (0.88, 0.74)}  # (two-path, three-path)


def snr(p):
    """Delta/sigma implied by a two-way success probability."""
    return np.sqrt(2.0) * norm.ppf(p)


def info_bsc(p):
    """Information per decision (bit) of a binary symmetric channel with uniform input."""
    h = -(p * np.log2(p) + (1 - p) * np.log2(1 - p))
    return 1.0 - h


def p_k(a, k):
    """Correct-choice probability with k options, the correct one leading each other by a = Delta/sigma."""
    return quad(lambda z: norm.pdf(z) * norm.cdf(z + a) ** (k - 1), -12, 12)[0]


def main():
    out = {"table5": [], "three_path": {}}
    for name, src, p in REPORTED:
        row = dict(system=name, source=src, p=p, snr=round(snr(p), 2),
                   info_bit=round(info_bsc(p), 2), p17=round(p ** 17, 3))
        out["table5"].append(row)
        print(row)
    for name, (p2, p3) in THREE_PATH.items():
        a = snr(p2)
        lo = p_k(a, 3)
        n_1se = lo * (1 - lo) / (lo - p3) ** 2 if lo > p3 else None
        out["three_path"][name] = dict(snr=round(a, 2), predicted_lower=round(lo, 3), upper=p2,
                                       observed=p3, runs_for_one_se=None if n_1se is None else round(n_1se))
        print(name, out["three_path"][name])
    out["fano_ceiling_J17_p08"] = round(info_bsc(0.8) + 1 / 17, 3)
    with open("junction_stats.json", "w") as f:
        json.dump(out, f, indent=1)


if __name__ == "__main__":
    main()
