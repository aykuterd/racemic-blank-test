"""ReactionAtlas reaksiyon düzeyinde ayna denetimi, 1. adım: reaksiyonları aynalamak.

Her reaksiyonun girenleri ve ürünleri ayna görüntüleriyle değiştirilir ve reaksiyon
üç sınıftan birine konur:
  kendi_aynasi : aynalanınca kendisine dönüşüyor (ör. tüm katılımcılar akiral)
  kurulamaz    : en az bir katılımcının aynası ağda yok
  kurulabilir  : tüm katılımcıların aynası ağda var

2. adım: kurulabilir reaksiyonların ayna eşi ağda reaksiyon olarak aranır, aynı
yönde (girenler -> ürünler) ve ters yönde (eş, ürünler -> girenler olarak kayıtlı).

3. adım: eşi bulunan dönüşümlerde ayrık bariyerler (ML ve PBE0) karşılaştırılır.
Bir dönüşümün birden çok geçiş hali (TS) olabilir; iki ölçü raporlanır:
  en_dusuk : iki taraftaki en düşük ileri bariyerin farkı (kinetik açıdan önemli olan)
  en_yakin : her TS için eş taraftaki en yakın bariyerle fark (aynı TS bulunduysa ~0 olmalı)

Kullanım: python ayna/reaksiyon_denetimi.py <tsv_klasörü>
Girdi: ayna/ayikla.py çıktısı (compounds, reactions, reaction_reactants, reaction_products).
"""

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

from rdkit import Chem, RDLogger

from ayna_denetimi import EV_KCAL, alan, aynala, kanonik

SONUC = Path(__file__).resolve().parent / "sonuclar"


def tsv(klasor, ad):
    with open(klasor / f"{ad}.tsv", encoding="utf-8") as f:
        # COPY kaçışlarını çöz: SMILES'taki E/Z işareti "\\" dökümde "\\\\" olarak durur.
        return [{k: alan(v) for k, v in s.items()}
                for s in csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)]


def anahtar(girenler, urunler):
    """Reaksiyonun kimliği: iki tarafın sıralı kanonik SMILES listesi (çokluk korunur)."""
    return tuple(sorted(girenler)), tuple(sorted(urunler))


def siniflandir(girenler, urunler, ayna, ag):
    """ayna: kanonik SMILES -> aynasının kanonik SMILES'ı; ag: ağdaki kanonik SMILES kümesi."""
    eksik = sorted({s for s in girenler + urunler if ayna[s] not in ag})
    if eksik:
        return "kurulamaz", None, eksik
    a = anahtar([ayna[s] for s in girenler], [ayna[s] for s in urunler])
    if a == anahtar(girenler, urunler):
        return "kendi_aynasi", a, []
    return "kurulabilir", a, []


def es_bul(ayna_anahtar, dizin):
    """Ayna eşinin kimliklerini aynı yönde ve ters yönde döndürür."""
    g, u = ayna_anahtar
    return dizin.get((g, u), []), dizin.get((u, g), [])


def es_durumu(ayni, ters):
    if ayni and ters:
        return "es_iki_yonde"
    return "es_ayni_yonde" if ayni else "es_ters_yonde" if ters else "es_yok"


def yonlu(a):
    """Dönüşümü yönsüz kimliğe çevirir: (kanonik yön anahtarı, ters çevrildi mi)."""
    return (a, False) if a[0] <= a[1] else ((a[1], a[0]), True)


def bariyer_karsilastir(reaksiyonlar, anahtarlar, ayna, sutun_f, sutun_b):
    """Her ayna dönüşüm çifti için (anahtar, en düşük bariyer farkı, en yakın farklar), eV."""
    grup = defaultdict(list)  # kanonik anahtar -> [(ileri, geri)] kanonik yönde
    for r in reaksiyonlar:
        a = anahtarlar.get(r["id"])
        if a is None or r[sutun_f] is None or r[sutun_b] is None:
            continue
        k, ters = yonlu(a)
        f, b = float(r[sutun_f]), float(r[sutun_b])
        if f < 0 or b < 0:
            continue  # fiziksel olmayan (eksi) bariyer
        grup[k].append((b, f) if ters else (f, b))
    sonuc = []
    for k, ts in grup.items():
        ak = (tuple(sorted(ayna[x] for x in k[0])), tuple(sorted(ayna[x] for x in k[1])))
        ek, ters = yonlu(ak)
        if (ek == k and not ters) or ek not in grup or ek < k:
            continue  # kendi aynası, eşi yok ya da çift zaten sayıldı
        es = [(b, f) if ters else (f, b) for f, b in grup[ek]]
        en_dusuk = min(ts)[0] - min(es)[0]
        en_yakin = [min(abs(f - g) for g, _ in es) for f, _ in ts]
        sonuc.append((k, len(ts), len(es), en_dusuk, en_yakin))
    return sonuc


def sinama():
    """Gliseraldehit örneğiyle küçük sağlama."""
    R, S = kanonik(Chem.MolFromSmiles("OC[C@@H](O)C=O")), kanonik(Chem.MolFromSmiles("OC[C@H](O)C=O"))
    assert kanonik(aynala(Chem.MolFromSmiles(R))) == S
    ayna = {R: S, S: R, "C=O": "C=O", "O": "O"}
    assert siniflandir([R, "C=O"], ["O"], ayna, {R, S, "C=O", "O"})[0] == "kurulabilir"
    assert siniflandir([R, "C=O"], ["O"], ayna, {R, "C=O", "O"}) == ("kurulamaz", None, [R])
    assert siniflandir(["C=O"], ["O"], ayna, {"C=O", "O"})[0] == "kendi_aynasi"
    assert siniflandir([R, S], ["O"], ayna, {R, S, "O"})[0] == "kendi_aynasi"
    dizin = {((S,), ("O",)): ["7"], (("C=O",), (R,)): ["9"]}
    assert es_bul(((S,), ("O",)), dizin) == (["7"], [])
    assert es_bul(((R,), ("C=O",)), dizin) == ([], ["9"])
    assert es_durumu([], []) == "es_yok"
    # R -> HCHO (bariyer 1,0/0,4) ile eşi ters yönde kayıtlı: HCHO -> S (0,5/1,1)
    rx = [{"id": "1", "f": "1.0", "b": "0.4"}, {"id": "2", "f": "0.5", "b": "1.1"}]
    an = {"1": ((R,), ("C=O",)), "2": (("C=O",), (S,))}
    (k, n1, n2, fark, yakin), = bariyer_karsilastir(rx, an, ayna, "f", "b")
    assert abs(abs(fark) - 0.1) < 1e-9 and abs(yakin[0] - 0.1) < 1e-9


def bilesikler(klasor):
    """id -> kanonik SMILES, kanonik SMILES -> aynası, okunamayan id'ler."""
    id_smi, ayna, okunamayan = {}, {}, set()
    for b in tsv(klasor, "compounds"):
        mol = Chem.MolFromSmiles(b["smiles"])
        am = aynala(mol) if mol else None
        if am is None:
            okunamayan.add(b["id"])
            continue
        s = kanonik(mol)
        id_smi[b["id"]], ayna[s] = s, kanonik(am)
    return id_smi, ayna, okunamayan


def taraflar(klasor):
    """{"g": reaksiyon id -> giren bileşik id'leri, "u": ... ürünler}."""
    taraf = {"g": defaultdict(list), "u": defaultdict(list)}
    for kisa, ad in (("g", "reaction_reactants"), ("u", "reaction_products")):
        for r in tsv(klasor, ad):
            taraf[kisa][r["reaction_id"]].append(r["compound_id"])
    return taraf


def main(klasor):
    RDLogger.DisableLog("rdApp.*")
    sinama()

    id_smi, ayna, okunamayan = bilesikler(klasor)
    ag = set(ayna)
    taraf = taraflar(klasor)

    reaksiyonlar = tsv(klasor, "reactions")
    sayac, yontem, eksik_bilesik = Counter(), defaultdict(Counter), Counter()
    satirlar, anahtarlar, ayna_anahtarlar = [], {}, {}
    for r in reaksiyonlar:
        g, u = taraf["g"][r["id"]], taraf["u"][r["id"]]
        if not g or not u:
            sinif, eksik = "bos_taraf", []
        elif any(i in okunamayan or i not in id_smi for i in g + u):
            sinif, eksik = "okunamayan", []
        else:
            gs, us = [id_smi[i] for i in g], [id_smi[i] for i in u]
            sinif, ak, eksik = siniflandir(gs, us, ayna, ag)
            eksik_bilesik.update(eksik)
            anahtarlar[r["id"]] = anahtar(gs, us)
            if sinif == "kurulabilir":
                ayna_anahtarlar[r["id"]] = ak
        sayac[sinif] += 1
        yontem[r["discovery_method"]][sinif] += 1
        satirlar.append([r["id"], r["discovery_method"], sinif, len(eksik), " ".join(eksik)])

    # 2. adım: ayna eşini ağda ara.
    dizin = defaultdict(list)
    for rid, a in anahtarlar.items():
        dizin[a].append(rid)
    durum, es_idleri, yontem2 = {}, {}, defaultdict(Counter)
    yontemi = {r["id"]: r["discovery_method"] for r in reaksiyonlar}
    for rid, ak in ayna_anahtarlar.items():
        ayni, ters = es_bul(ak, dizin)
        durum[rid] = es_durumu(ayni, ters)
        es_idleri[rid] = ayni + ters
        yontem2[yontemi[rid]][durum[rid]] += 1
    for satir in satirlar:
        satir += [durum.get(satir[0], ""), " ".join(es_idleri.get(satir[0], []))]

    n = len(reaksiyonlar)
    print(f"Bileşik: {len(id_smi) + len(okunamayan)} (okunamayan {len(okunamayan)}), "
          f"kiral: {sum(s != a for s, a in ayna.items())}")
    print(f"Reaksiyon: {n}")
    for sinif in ("kurulabilir", "kurulamaz", "kendi_aynasi", "bos_taraf", "okunamayan"):
        print(f"  {sinif:<13}: {sayac[sinif]:>6}  (%{100 * sayac[sinif] / n:.1f})")
    print(f"'kurulamaz' reaksiyonları engelleyen farklı bileşik: {len(eksik_bilesik)}")
    print("En çok reaksiyonu engelleyen 10 bileşik:")
    for s, k in eksik_bilesik.most_common(10):
        print(f"  {k:>5}  {s}")
    print("Keşif yöntemine göre:")
    for y, c in sorted(yontem.items(), key=lambda x: -sum(x[1].values())):
        print(f"  {y:<20} " + "  ".join(f"{s} {c[s]}" for s in
                                          ("kurulabilir", "kurulamaz", "kendi_aynasi") if c[s]))

    print("\n2. adım: kurulabilir reaksiyonların ayna eşi")
    tekrar = sum(len(v) > 1 for v in dizin.values())
    print(f"  (Aynı giren/ürün takımına sahip birden çok reaksiyon: {tekrar} takım, "
          f"{sum(len(v) for v in dizin.values() if len(v) > 1)} reaksiyon)")
    d = Counter(durum.values())
    for k in ("es_ayni_yonde", "es_ters_yonde", "es_iki_yonde", "es_yok"):
        print(f"  {k:<14}: {d[k]:>6}  (%{100 * d[k] / len(durum):.1f})")
    print("  Keşif yöntemine göre (eşi bulunan / eşi yok):")
    for y, c in sorted(yontem2.items(), key=lambda x: -sum(x[1].values())):
        print(f"    {y:<20} {sum(c.values()) - c['es_yok']:>6} / {c['es_yok']:>6}  "
              f"(eşi yok %{100 * c['es_yok'] / sum(c.values()):.1f})")

    SONUC.mkdir(exist_ok=True)
    print("\n3. adım: eşi bulunan dönüşümlerde bariyer farkı (kcal/mol, 298 K'de 1,36 = 10 kat hız)")
    bariyer_satir = []
    for tur, sf, sb in (("ML", "barrier_forward_separated", "barrier_backward_separated"),
                        ("PBE0", "barrier_forward_separated_pbe0",
                         "barrier_backward_separated_pbe0")):
        sonuc = bariyer_karsilastir(reaksiyonlar, anahtarlar, ayna, sf, sb)
        dusuk = sorted(abs(x[3]) * EV_KCAL for x in sonuc)
        yakin = sorted(y * EV_KCAL for x in sonuc for y in x[4])
        print(f"  {tur}: {len(sonuc)} ayna dönüşüm çifti")
        for ad, d in (("en_dusuk", dusuk), ("en_yakin", yakin)):
            if not d:
                continue
            print(f"    {ad:<8} n={len(d):>6}  medyan {d[len(d) // 2]:.2f}  %90 {d[int(len(d) * .9)]:.2f}"
                  f"  en büyük {d[-1]:.1f}  <0,01: %{100 * sum(x < .01 for x in d) / len(d):.0f}"
                  f"  >1,36: %{100 * sum(x > 1.364 for x in d) / len(d):.0f}")
        for k, n1, n2, fark, yak in sonuc:
            bariyer_satir.append([tur, " + ".join(k[0]), " + ".join(k[1]), n1, n2,
                                  round(fark * EV_KCAL, 4), round(min(yak) * EV_KCAL, 4)])
    with open(SONUC / "bariyer_farki.csv", "w", newline="", encoding="utf-8") as f:
        y = csv.writer(f)
        y.writerow(["tur", "girenler", "urunler", "ts_sayisi", "es_ts_sayisi",
                    "en_dusuk_bariyer_farki_kcal", "en_yakin_ts_farki_kcal"])
        y.writerows(bariyer_satir)

    with open(SONUC / "reaksiyon_sinif.csv", "w", newline="", encoding="utf-8") as f:
        y = csv.writer(f)
        y.writerow(["reaction_id", "discovery_method", "sinif", "eksik_ayna_sayisi",
                    "aynasi_olmayan_bilesikler", "ayna_es_durumu", "ayna_es_reaksiyonlari"])
        y.writerows(satirlar)
    print(f"Liste: {SONUC / 'reaksiyon_sinif.csv'}")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
