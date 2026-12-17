"""4. adım: ayna eşi reaksiyonlarda TS geometrilerini karşılaştırır.

Kullanım: python ayna/geometri.py <dump.sql> <tsv_klasörü> [akiral]

`akiral` ile (f): akiral tepkimelerde TS'ler kendi aralarında karşılaştırılır.

Önce dökümden her reaksiyonun TS geometrisini (ML, `ts_conformer_positions`) ve TS
enerjilerini çeker, <tsv_klasörü>/ts_geometri.pkl olarak saklar (sonraki çalıştırmada
yeniden okumaz). Sonra her ayna dönüşüm çiftinde bir taraftaki TS'yi aynalar (x -> -x) ve
öbür taraftaki TS'lerle atom eşlemeli RMSD hesaplar (RDKit GetBestRMS; bağlar mesafeden
çıkarılır). RMSD ~0 ise eş taraf aynı TS'nin aynasını bulmuş demektir; o zaman enerjiler de
aynı olmalı.
"""

import csv
import io
import pickle
import sys
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdDetermineBonds, rdMolAlign

from ayna_denetimi import EV_KCAL
from reaksiyon_denetimi import SONUC, anahtar, bilesikler, taraflar, yonlu

AYNA = np.array([-1.0, 1.0, 1.0])
ESIK = 0.1  # Å; altı "aynı TS'nin aynası"

SUTUNLAR = ["id", "ts_conformer_positions", "ts_conformer_atomic_numbers",
            "ts_conformer_charge", "ts_energy", '"energy_TS_pbe0"']


def blob(alan):
    """COPY metnindeki bytea (\\\\x...) alanını numpy dizisine çevirir; NULL -> None."""
    if alan == "\\N":
        return None
    return np.load(io.BytesIO(bytes.fromhex(alan[3:])), allow_pickle=False)


def ayikla(dokum, hedef):
    veri = {}
    with open(dokum, "rb") as f:
        for satir in f:
            if satir.startswith(b"COPY public.reactions ("):
                s = satir.decode()
                sutunlar = s[s.index("(") + 1:s.index(")")].split(", ")
                indeks = [sutunlar.index(c) for c in SUTUNLAR]
                break
        for satir in f:
            if satir == b"\\.\n":
                break
            a = satir.rstrip(b"\n").split(b"\t")
            rid, pos, z, q, e, ep = (a[i].decode() for i in indeks)
            pos, z = blob(pos), blob(z)
            if pos is None or z is None:
                continue
            sayi = lambda x: None if x == "\\N" else float(x)
            veri[rid] = (z.astype(int), pos.reshape(-1, 3), int(sayi(q) or 0), sayi(e), sayi(ep))
            if len(veri) % 5000 == 0:
                print(f"  {len(veri):,} TS", flush=True)
    with open(hedef, "wb") as f:
        pickle.dump(veri, f)
    return veri


def mol_yap(z, pos, q):
    """Koordinatlardan bağları mesafeyle çıkarılmış RDKit molekülü (TS için de çalışır)."""
    m = Chem.RWMol()
    for a in z:
        m.AddAtom(Chem.Atom(int(a)))
    conf = Chem.Conformer(len(z))
    for i, p in enumerate(pos):
        conf.SetAtomPosition(i, p.tolist())
    m.AddConformer(conf, assignId=True)
    m = m.GetMol()
    rdDetermineBonds.DetermineConnectivity(m, charge=q)
    m.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(m)
    return m


def rmsd(probe, ref):
    """Atom eşlemeli en iyi RMSD (yalnız döndürme, yansıtma yok); bağ grafiği uymazsa inf."""
    try:
        # ponytail: maxMatches sınırı; çok simetrik yapıda (CH3) en iyi eşleme kaçabilir
        return rdMolAlign.GetBestRMS(probe, ref, maxMatches=20000)
    except RuntimeError:
        return float("inf")


def cift_karsilastir(is_):
    """is_: (anahtar, [(rid, z, pos, q, e_ml, e_pbe0)] A tarafı, ... B tarafı).
    Döndürür: RMSD matrisi (aynalanmış A_i ile B_j) ve iki taraf."""
    k, A, B = is_
    RDLogger.DisableLog("rdApp.*")
    mb = [mol_yap(z, p, q) for _, z, p, q, _, _ in B]
    M = np.full((len(A), len(B)), np.inf)
    for i, (_, z, p, q, _, _) in enumerate(A):
        ma = mol_yap(z, p * AYNA, q)
        for j, (_, zb, _, qb, _, _) in enumerate(B):
            if q == qb and sorted(z) == sorted(zb):  # farklı yük = farklı tür
                M[i, j] = rmsd(ma, mb[j])
    return k, A, B, M


def ayna_ciftleri(klasor, geo):
    """Ayna dönüşüm çiftleri: (kanonik anahtar, A tarafı TS'leri, B tarafı TS'leri)."""
    id_smi, ayna, okunamayan = bilesikler(klasor)
    taraf = taraflar(klasor)
    grup = defaultdict(list)
    for rid, g in taraf["g"].items():
        u = taraf["u"].get(rid)
        if not u or rid not in geo or any(i in okunamayan or i not in id_smi for i in g + u):
            continue
        k, _ = yonlu(anahtar([id_smi[i] for i in g], [id_smi[i] for i in u]))
        grup[k].append((rid, *geo[rid]))
    for k, ts in grup.items():
        ek, _ = yonlu((tuple(sorted(ayna[x] for x in k[0])), tuple(sorted(ayna[x] for x in k[1]))))
        if ek != k and ek in grup and k < ek:
            yield k, ts, grup[ek]


def akiral_kumeler(klasor, geo):
    """(f): akiral tepkimelerin giren-ürün kümeleri; A = B = kümenin TS'leri."""
    id_smi, ayna, okunamayan = bilesikler(klasor)
    taraf = taraflar(klasor)
    grup = defaultdict(list)
    for rid, g in taraf["g"].items():
        u = taraf["u"].get(rid)
        if not u or rid not in geo or any(i in okunamayan or i not in id_smi for i in g + u):
            continue
        gs, us = [id_smi[i] for i in g], [id_smi[i] for i in u]
        if all(ayna[s] == s for s in gs + us):
            grup[yonlu(anahtar(gs, us))[0]].append((rid, *geo[rid]))
    for k, ts in grup.items():
        yield k, ts, ts


def akiral_main(klasor, geo):
    """M[i, i] < ESIK: TS akiral. Kiral TS i için min_{j != i} M[i, j] < ESIK: aynası
    aynı tepkimede ikinci bir TS olarak bulunmuş; enerjiler aynı olmalı."""
    isler = list(akiral_kumeler(klasor, geo))
    print(f"\n(f) akiral tepkimeler: {len(isler):,} giren-ürün kümesi, "
          f"{sum(len(a) for _, a, _ in isler):,} TS", flush=True)
    with Pool() as havuz:
        sonuclar = havuz.map(cift_karsilastir, isler, chunksize=8)
    akiral_ts = kiral_ts = es_var = 0
    de_ml, de_pbe0, satirlar = [], [], []
    kume_kiral = kume_dusuk_kiral = kume_dusuk_es = 0
    for k, A, _, M in sonuclar:
        kiral = [M[i, i] >= ESIK for i in range(len(A))]
        akiral_ts += kiral.count(False)
        kiral_ts += sum(kiral)
        for i, (rid, *_x, e, ep) in enumerate(A):
            if not kiral[i]:
                satirlar.append([" + ".join(k[0]), " + ".join(k[1]), rid, "akiral",
                                 round(float(M[i, i]), 4), "", "", "", ""])
                continue
            diger = [j for j in range(len(A)) if j != i]
            j = min(diger, key=lambda j: M[i, j]) if diger else None
            r = float(M[i, j]) if j is not None else np.inf
            dml = dp = None
            if r < ESIK:
                es_var += 1
                es = A[j]
                if None not in (e, es[4]):
                    dml = abs(e - es[4]) * EV_KCAL
                    de_ml.append(dml)
                if None not in (ep, es[5]):
                    dp = abs(ep - es[5]) * EV_KCAL
                    de_pbe0.append(dp)
            satirlar.append([" + ".join(k[0]), " + ".join(k[1]), rid, "kiral",
                             round(float(M[i, i]), 4), A[j][0] if j is not None else "",
                             round(r, 4) if np.isfinite(r) else "",
                             "" if dml is None else round(dml, 4),
                             "" if dp is None else round(dp, 4)])
        if any(kiral):
            kume_kiral += 1
        i0 = min(range(len(A)), key=lambda i: A[i][4] if A[i][4] is not None else np.inf)
        if kiral[i0]:
            kume_dusuk_kiral += 1
            kume_dusuk_es += bool(min((M[i0, j] for j in range(len(A)) if j != i0),
                                      default=np.inf) < ESIK)
    n = akiral_ts + kiral_ts
    print(f"  akiral TS (kendi aynasıyla RMSD < {ESIK} Å): {akiral_ts:,} (%{100 * akiral_ts / n:.1f})")
    print(f"  kiral TS: {kiral_ts:,} (%{100 * kiral_ts / n:.1f}); aynası aynı tepkimede "
          f"ikinci TS olarak bulunan: {es_var:,} (%{100 * es_var / max(kiral_ts, 1):.1f})")
    print(f"  en az bir kiral TS içeren küme: {kume_kiral:,} / {len(isler):,}")
    print(f"  en düşük ML enerjili TS'si kiral olan küme: {kume_dusuk_kiral:,}; "
          f"bunların aynası da bulunan: {kume_dusuk_es:,} "
          f"(%{100 * kume_dusuk_es / max(kume_dusuk_kiral, 1):.1f})")
    print(f"Aynası bulunan kiral TS'lerde enerji farkı, kcal/mol (0 olmalı):")
    print(ozet("ML TS enerjisi", de_ml))
    print(ozet("PBE0 TS enerjisi", de_pbe0))
    with open(SONUC / "akiral_ts.csv", "w", newline="", encoding="utf-8") as f:
        y = csv.writer(f)
        y.writerow(["girenler", "urunler", "reaction_id", "ts_kiralligi",
                    "kendi_aynasi_rmsd_A", "en_yakin_ayna_ts_id", "ayna_ts_rmsd_A",
                    "ml_ts_enerji_farki_kcal", "pbe0_ts_enerji_farki_kcal"])
        y.writerows(satirlar)
    print(f"Liste: {SONUC / 'akiral_ts.csv'}")


def sinama():
    """R-gliseraldehit konformeri; S'si aynalanıp döndürülmüş ve atomları karıştırılmış kopya."""
    m = Chem.AddHs(Chem.MolFromSmiles("OC[C@@H](O)C=O"))
    AllChem.EmbedMolecule(m, randomSeed=7)
    z = np.array([a.GetAtomicNum() for a in m.GetAtoms()])
    p = m.GetConformer().GetPositions()
    rng = np.random.default_rng(0)
    perm = rng.permutation(len(z))
    rot, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    rot *= np.sign(np.linalg.det(rot))  # saf döndürme
    S = (p * AYNA)[perm] @ rot.T + 3.0
    _, _, _, M = cift_karsilastir((None, [(1, z, p, 0, 0, 0)], [(2, z[perm], S, 0, 0, 0)]))
    assert M[0, 0] < 1e-3, M
    # aynalamadan karşılaştırınca kiral yapı örtüşmemeli
    assert rmsd(mol_yap(z, p, 0), mol_yap(z[perm], S, 0)) > ESIK
    # (f) köşegeni: kiral yapı kendi aynasıyla örtüşmez, akiral su örtüşür
    _, _, _, M = cift_karsilastir((None, [(1, z, p, 0, 0, 0)], [(1, z, p, 0, 0, 0)]))
    assert M[0, 0] > ESIK
    zs = np.array([8, 1, 1])
    ps = np.array([[0.1, 0.2, 0.0], [0.9, 0.3, 0.4], [-0.3, 0.9, -0.2]])
    _, _, _, M = cift_karsilastir((None, [(1, zs, ps, 0, 0, 0)], [(1, zs, ps, 0, 0, 0)]))
    assert M[0, 0] < 1e-3


def ozet(ad, d):
    d = sorted(d)
    if not d:
        return f"  {ad}: veri yok"
    return (f"  {ad:<28} n={len(d):>6}  medyan {d[len(d) // 2]:.3f}  %90 {d[int(len(d) * .9)]:.3f}"
            f"  en büyük {d[-1]:.2f}")


def main(dokum, klasor):
    RDLogger.DisableLog("rdApp.*")
    sinama()
    hedef = klasor / "ts_geometri.pkl"
    if hedef.exists():
        with open(hedef, "rb") as f:
            geo = pickle.load(f)
    else:
        print("Döküm okunuyor (reactions tablosuna kadar atlanır)...", flush=True)
        geo = ayikla(dokum, hedef)
    print(f"{len(geo):,} TS geometrisi")
    if "akiral" in sys.argv[3:]:
        return akiral_main(klasor, geo)

    isler = list(ayna_ciftleri(klasor, geo))
    print(f"{len(isler):,} ayna dönüşüm çifti, "
          f"{sum(len(a) * len(b) for _, a, b in isler):,} TS karşılaştırması", flush=True)
    with Pool() as havuz:
        sonuclar = havuz.map(cift_karsilastir, isler, chunksize=4)

    satirlar, en_yakin, de_ml, de_pbe0 = [], [], [], []
    dusuk_eslesti = dusuk_toplam = 0
    for k, A, B, M in sonuclar:
        for taraf, ts, Mt in (("A", A, M), ("B", B, M.T)):
            es_ts = B if taraf == "A" else A
            for i, (rid, *_x, e, ep) in enumerate(ts):
                j = int(np.argmin(Mt[i]))
                r = float(Mt[i, j])
                es = es_ts[j]
                dml = abs(e - es[4]) * EV_KCAL if None not in (e, es[4]) else None
                dp = abs(ep - es[5]) * EV_KCAL if None not in (ep, es[5]) else None
                en_yakin.append(r)
                if r < ESIK:
                    if dml is not None:
                        de_ml.append(dml)
                    if dp is not None:
                        de_pbe0.append(dp)
                satirlar.append([" + ".join(k[0]), " + ".join(k[1]), taraf, rid, es[0],
                                 round(r, 4) if np.isfinite(r) else "",
                                 "" if dml is None else round(dml, 4),
                                 "" if dp is None else round(dp, 4)])
            # her tarafın en düşük ML enerjili TS'sinin ayna eşi bulunmuş mu?
            i0 = min(range(len(ts)), key=lambda i: ts[i][4] if ts[i][4] is not None else np.inf)
            dusuk_toplam += 1
            dusuk_eslesti += bool(Mt[i0].min() < ESIK)

    n = len(en_yakin)
    sonlu = [r for r in en_yakin if np.isfinite(r)]
    print(f"\n4. adım: her TS için eş taraftaki en yakın aynalanmış TS (RMSD, Å), {n} TS")
    for esik in (0.01, 0.1, 0.3, 1.0):
        print(f"  RMSD < {esik:<4}: %{100 * sum(r < esik for r in en_yakin) / n:.1f}")
    print(f"  bağ grafiği hiçbir eşle uymayan: %{100 * (n - len(sonlu)) / n:.1f}")
    print(ozet("RMSD (sonlu)", sonlu))
    print(f"Aynası bulunan TS'lerde (RMSD < {ESIK}) enerji farkı, kcal/mol (0 olmalı):")
    print(ozet("ML TS enerjisi", de_ml))
    print(ozet("PBE0 TS enerjisi", de_pbe0))
    print("RMSD dilimine göre TS enerji farkı medyanı (ML / PBE0, kcal/mol):")
    for alt, ust in ((0.001, 0.01), (0.01, 0.03), (0.03, 0.1), (0.1, 0.3)):
        d = [(s[6], s[7]) for s in satirlar if s[5] != "" and alt <= s[5] < ust]
        ml = sorted(x for x, _ in d if x != "")
        pb = sorted(x for _, x in d if x != "")
        if ml and pb:
            print(f"  [{alt}, {ust}) Å  n={len(d):>5}  ML {ml[len(ml) // 2]:.3f}  PBE0 {pb[len(pb) // 2]:.3f}")
    print(f"En düşük enerjili TS'nin aynası eş tarafta var: {dusuk_eslesti}/{dusuk_toplam} "
          f"(%{100 * dusuk_eslesti / dusuk_toplam:.1f})")

    with open(SONUC / "ts_eslesme.csv", "w", newline="", encoding="utf-8") as f:
        y = csv.writer(f)
        y.writerow(["girenler", "urunler", "taraf", "reaction_id", "en_yakin_es_id",
                    "rmsd_A", "ml_ts_enerji_farki_kcal", "pbe0_ts_enerji_farki_kcal"])
        y.writerows(satirlar)
    print(f"Liste: {SONUC / 'ts_eslesme.csv'}")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
