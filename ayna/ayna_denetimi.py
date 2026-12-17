"""ReactionAtlas bileşik düzeyinde ayna denetimi.

Soru: ağdaki her kiral bileşiğin ayna eşi (enantiyomeri) de ağda var mı,
varsa iki eşin enerjisi aynı mı?

Veri: Gugler ve ark., ReactionAtlas, CC BY 4.0,
https://doi.org/10.5281/zenodo.21358136
26,9 GB'lık dökümün yalnız ilk 1,5 MB'ı indirilir; `compounds` tablosu oradadır.
"""

import csv
import urllib.request
import zlib
from collections import Counter
from pathlib import Path

from rdkit import Chem, RDLogger, rdBase

URL = ("https://zenodo.org/api/records/21358136/files/"
       "reaction-atlas-public-20260714.sql.gz/content")
ILK_BAYT = 1_500_000
BEKLENEN_SATIR = 12_542
EV_KCAL = 23.0605          # enerji sütunu eV (değer büyüklüğünden çıkarım)

KOK = Path(__file__).resolve().parent.parent
VERI = KOK / "data" / "reactionatlas"
PARCA = VERI / "ilk_parca.sql.gz.part"
SONUC = Path(__file__).resolve().parent / "sonuclar"

TERS = {
    Chem.ChiralType.CHI_TETRAHEDRAL_CW: Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
    Chem.ChiralType.CHI_TETRAHEDRAL_CCW: Chem.ChiralType.CHI_TETRAHEDRAL_CW,
}


def indir():
    if PARCA.exists() and PARCA.stat().st_size >= ILK_BAYT:
        return
    VERI.mkdir(parents=True, exist_ok=True)
    istek = urllib.request.Request(
        URL, headers={"Range": f"bytes=0-{ILK_BAYT - 1}", "User-Agent": "python-client"})
    with urllib.request.urlopen(istek, timeout=120) as yanit:
        if yanit.status != 206:
            raise RuntimeError(f"Sunucu kısmi indirmeyi kabul etmedi: {yanit.status}")
        PARCA.write_bytes(yanit.read())


def alan(metin):
    """PostgreSQL COPY biçimindeki bir alanı çözer."""
    if metin == r"\N":
        return None
    return metin.replace("\\\\", "\\")


def bilesikleri_oku():
    metin = zlib.decompressobj(31).decompress(PARCA.read_bytes()).decode("utf-8", "replace")
    sutunlar, satirlar = None, []
    for satir in metin.split("\n"):
        if sutunlar is None:
            if satir.startswith("COPY public.compounds ("):
                sutunlar = satir[satir.index("(") + 1:satir.index(")")].split(", ")
        elif satir == "\\.":
            return [dict(zip(sutunlar, map(alan, s.split("\t")))) for s in satirlar]
        else:
            satirlar.append(satir)
    raise RuntimeError("compounds tablosu tamamlanmadı; ILK_BAYT değerini artırın")


def kanonik(mol):
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def aynala(mol):
    """Tüm tetrahedral stereomerkezleri ters çevirir. E/Z aynada değişmez."""
    ayna = Chem.Mol(mol)
    for atom in ayna.GetAtoms():
        etiket = atom.GetChiralTag()
        if etiket in TERS:
            atom.SetChiralTag(TERS[etiket])
    return Chem.MolFromSmiles(Chem.MolToSmiles(ayna, isomericSmiles=True))


def belirsiz_merkez_var(mol):
    merkezler = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False)
    return any(etiket == "?" for _, etiket in merkezler)


def sade(mol):
    """Yüksüz, radikalsiz; C dört, O iki değerlikli; stereomerkezler dört komşulu C."""
    for a in mol.GetAtoms():
        if a.GetFormalCharge() or a.GetNumRadicalElectrons():
            return False
        if a.GetSymbol() == "C" and a.GetTotalValence() != 4:
            return False
        if a.GetSymbol() == "O" and a.GetTotalValence() != 2:
            return False
    merkezler = Chem.FindMolChiralCenters(
        mol, includeUnassigned=True, useLegacyImplementation=False)
    return all(mol.GetAtomWithIdx(i).GetSymbol() == "C"
               and mol.GetAtomWithIdx(i).GetTotalDegree() == 4 for i, _ in merkezler)


def main():
    RDLogger.DisableLog("rdApp.*")
    indir()
    satirlar = bilesikleri_oku()
    if len(satirlar) != BEKLENEN_SATIR:
        print(f"UYARI: {BEKLENEN_SATIR} yerine {len(satirlar)} satır okundu")

    okunamayan, kayitlar = [], []
    for s in satirlar:
        mol = Chem.MolFromSmiles(s["smiles"])
        if mol is None:
            okunamayan.append(s)
            continue
        ayna = aynala(mol)
        if ayna is None:
            okunamayan.append(s)
            continue
        kayitlar.append({**s, "kanonik": kanonik(mol), "ayna": kanonik(ayna),
                         "mol": mol, "ayna_mol": ayna,
                         "C": sum(a.GetSymbol() == "C" for a in mol.GetAtoms())})

    sozluk = {}
    for k in kayitlar:
        sozluk.setdefault(k["kanonik"], []).append(k)
    tekrar = {smi: v for smi, v in sozluk.items() if len(v) > 1}

    kiral = [k for k in kayitlar if k["kanonik"] != k["ayna"]]
    eksik = [k for k in kiral if k["ayna"] not in sozluk]
    esli = [k for k in kiral if k["ayna"] in sozluk]

    # Bağımsız sağlama: InChI de molekülü kiral sayıyor mu?
    supheli = [k for k in eksik
               if Chem.MolToInchi(k["mol"]) == Chem.MolToInchi(k["ayna_mol"])]

    # İkinci sağlama: eksik eş başka bir Lewis yapısıyla yazılmış olabilir mi?
    tum_inchi = {Chem.MolToInchi(k["mol"], options="/FixedH") for k in kayitlar}
    baska_yazim = sum(Chem.MolToInchi(k["ayna_mol"], options="/FixedH") in tum_inchi
                      for k in eksik)
    sade_kiral = [k for k in kiral if sade(k["mol"])]
    sade_eksik = [k for k in sade_kiral if k["ayna"] not in sozluk]

    # Eş enerjileri. Her çift bir kez sayılır.
    farklar, gorulen = [], set()
    for k in esli:
        es = sozluk[k["ayna"]][0]
        cift = frozenset((k["id"], es["id"]))
        if cift in gorulen or k["energy_pbe0"] is None or es["energy_pbe0"] is None:
            continue
        gorulen.add(cift)
        farklar.append((abs(float(k["energy_pbe0"]) - float(es["energy_pbe0"])), k, es))
    farklar.sort(key=lambda x: x[0], reverse=True)

    print(f"RDKit {rdBase.rdkitVersion}")
    print(f"Bileşik: {len(satirlar)}  okunamayan: {len(okunamayan)}")
    print(f"Aynı kanonik SMILES'a düşen kayıt grubu: {len(tekrar)}")
    print(f"Kiral bileşik: {len(kiral)}")
    print(f"  ayna eşi var : {len(esli)}")
    print(f"  ayna eşi yok : {len(eksik)}  (InChI'ye göre şüpheli: {len(supheli)})")
    print(f"  eksiklerden InChI FixedH ile başka yazımda bulunan: {baska_yazim}")
    print(f"Sade (yüksüz, kapalı kabuklu) kiral bileşik: {len(sade_kiral)}, "
          f"eşi yok: {len(sade_eksik)} (%{100 * len(sade_eksik) / len(sade_kiral):.1f})")
    print(f"Belirtilmemiş stereomerkez içeren bileşik: "
          f"{sum(belirsiz_merkez_var(k['mol']) for k in kayitlar)}")

    print("\nKarbon sayısına göre (kiral / eşi yok):")
    toplam = Counter(k["C"] for k in kiral)
    yok = Counter(k["C"] for k in eksik)
    for c in sorted(toplam):
        print(f"  C{c}: {toplam[c]:>5} / {yok[c]:>5}  (%{100 * yok[c] / toplam[c]:.1f})")

    if farklar:
        d = sorted(f[0] * EV_KCAL for f in farklar)
        print(f"\nEnerjisi karşılaştırılan çift: {len(d)}")
        print(f"|ΔE| kcal/mol: medyan {d[len(d) // 2]:.2f}, %90 {d[int(len(d) * 0.9)]:.2f}, "
              f"en büyük {d[-1]:.1f}")
        print(f"  0,01'den küçük: {sum(x < 0.01 for x in d)}   "
              f"1'den büyük: {sum(x > 1 for x in d)}")

    SONUC.mkdir(exist_ok=True)
    with open(SONUC / "eksik_es.csv", "w", newline="", encoding="utf-8") as f:
        y = csv.writer(f)
        y.writerow(["id", "smiles", "formula", "charge", "beklenen_ayna_smiles"])
        for k in eksik:
            y.writerow([k["id"], k["smiles"], k["formula"], k["charge"], k["ayna"]])
    with open(SONUC / "es_enerji_farki.csv", "w", newline="", encoding="utf-8") as f:
        y = csv.writer(f)
        y.writerow(["id_1", "smiles_1", "id_2", "smiles_2", "mutlak_fark_kcal_mol"])
        for fark, k, es in farklar:
            y.writerow([k["id"], k["smiles"], es["id"], es["smiles"], round(fark * EV_KCAL, 4)])
    print(f"\nListeler: {SONUC}")


if __name__ == "__main__":
    main()
