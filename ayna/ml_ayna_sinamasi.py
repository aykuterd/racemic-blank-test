"""5. adım (b): MD-ET (ReactionAtlas'ın ML potansiyeli) yansımaya karşı değişmez mi?

Kullanım: <md-et ortamının python'u> ayna/ml_ayna_sinamasi.py <ts_geometri.pkl> [örnek_sayısı]

ReactionAtlas'ın kullandığı ayarla (variant="12l", filter_forces=False) rastgele TS
geometrilerinde ölçer:
  kayıt  : E(x) - ts_energy (doğru model ve ayar mı?)
  yansıma: E(x) - E(x'), x' = x aynalanmış (x -> -x). Fizikte tam 0.
  kuvvet : F(x') ile aynalanmış F(x) farkı (eV/Å)
  dönme  : E(x) - E(Rx), rastgele saf döndürme; karşılaştırma tabanı (o da fizikte 0)
"""

import pickle
import sys

import numpy as np
from ase import Atoms
from md_et import load_calculator

EV_KCAL = 23.0605
AYNA = np.array([-1.0, 1.0, 1.0])


def dondurme(rng):
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    return q * np.sign(np.linalg.det(q))  # det = +1


def hesapla(calc, z, pos, q):
    a = Atoms(numbers=z, positions=pos)
    a.info["charge"] = q
    a.calc = calc
    return a.get_potential_energy(), a.get_forces()


def ozet(ad, d, birim):
    d = np.sort(np.abs(d))
    return (f"  {ad:<34} medyan {np.median(d):.4f}  %90 {d[int(len(d) * .9)]:.4f}"
            f"  en büyük {d[-1]:.4f} {birim}")


def main(yol, n):
    with open(yol, "rb") as f:
        geo = pickle.load(f)
    rng = np.random.default_rng(0)
    ids = rng.choice(sorted(geo), size=min(n, len(geo)), replace=False)
    calc = load_calculator(variant="12l", device="cpu", filter_forces=False)

    kayit, yansima, kuvvet, donme = [], [], [], []
    for i, rid in enumerate(ids):
        z, pos, q, e_kayit, _ = geo[rid]
        pos = pos - pos.mean(0)
        e, f = hesapla(calc, z, pos, q)
        e_m, f_m = hesapla(calc, z, pos * AYNA, q)
        R = dondurme(rng)
        e_r, _ = hesapla(calc, z, pos @ R.T, q)
        if e_kayit is not None:
            kayit.append(e - e_kayit)
        yansima.append(e - e_m)
        kuvvet.append(np.abs(f_m - f * AYNA).max())
        donme.append(e - e_r)
        if (i + 1) % 100 == 0:
            print(f"  {i + 1} TS", flush=True)

    print(f"\nMD-ET 12l, {len(ids)} rastgele TS (ReactionAtlas ayarı, filter_forces=False)")
    print(ozet("kayıtlı ts_energy ile fark", np.array(kayit) * EV_KCAL, "kcal/mol"))
    print(ozet("YANSIMA: E(x) - E(ayna x)", np.array(yansima) * EV_KCAL, "kcal/mol"))
    print(ozet("DÖNME:   E(x) - E(Rx)", np.array(donme) * EV_KCAL, "kcal/mol"))
    print(ozet("YANSIMA kuvvet farkı (en büyük bileşen)", np.array(kuvvet), "eV/Å"))
    y = np.abs(yansima) * EV_KCAL
    print(f"  yansıma farkı > 0,1 kcal/mol: %{100 * np.mean(y > .1):.1f};"
          f"  > 1 kcal/mol: %{100 * np.mean(y > 1):.1f}")


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 500)
