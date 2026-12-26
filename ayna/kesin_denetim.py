"""İki koşusuz denetim (Stanford 2. tur).

Kullanım: python ayna/kesin_denetim.py <tsv> <reaction-atlas deposu>

1. Katsayı bazında kesin vektör alanı testi: f'nin her bileşeni tek terimli (monom) katsayılarına
   toplanır. Ayna eşitliği f(Pc) = P f(c): katsayı(s, m) == katsayı(Ps, Pm). Rasemik değişmezlik:
   c_R = c_S konduğunda f_s ile f_Ps aynı çokterimli mi? Rastgele örneklem yok.
2. Üst kod parite denetimi: ReactionAtlas'ın build_model_from_db fonksiyonu, TSV satırlarını
   döndüren sahte bir oturumla çalıştırılır ve bizim modelle karşılaştırılır.
"""
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parent))
from rdkit import Chem, RDLogger  # noqa: E402

RDLogger.DisableLog("rdApp.*")
TOL = 1e-9  # katsayı farkı / katsayıyı oluşturan terimlerin mutlak toplamı


def cokterimli(kayit, ad=lambda s: s):
    """kayit: (rc, pc, kf, kb). Döner: {(tür, monom): [terimler]}; ad() değişken adını eşler."""
    f = defaultdict(list)
    for rc, pc, kf, kb in kayit:
        for monom_c, k, isaret in ((rc, kf, 1), (pc, kb, -1)):
            m = Counter()
            for s, n in monom_c.items():
                m[ad(s)] += n
            m = tuple(sorted(m.items()))
            for s in set(rc) | set(pc):
                net = pc.get(s, 0) - rc.get(s, 0)
                if net:
                    f[s, m].append(isaret * net * k)
    return f


def farkli(a, b):
    toplam = lambda t: math.fsum(t)
    olcek = math.fsum(map(abs, a)) + math.fsum(map(abs, b))
    return abs(toplam(a) - toplam(b)) > TOL * olcek


def vektor_alani_testi(kayit, ayna):
    """(ayna eşitliğini bozan katsayı, toplam katsayı, rasemik değişmezliği bozan katsayı)."""
    f = cokterimli(kayit)
    P = lambda m: tuple(sorted((ayna(s), n) for s, n in m))
    anahtarlar = set(f) | {(ayna(s), P(m)) for s, m in f}
    bozuk = sum(farkli(f.get((s, m), []), f.get((ayna(s), P(m)), [])) for s, m in anahtarlar)
    g = cokterimli(kayit, ad=lambda s: min(s, ayna(s)))  # c_R = c_S yerine konmuş
    an2 = set(g) | {(ayna(s), m) for s, m in g}
    ras = sum(farkli(g.get((s, m), []), g.get((ayna(s), m), [])) for s, m in an2 if ayna(s) != s)
    return bozuk, len(anahtarlar), ras


def sinama():
    ayna = lambda s: {"R": "S", "S": "R"}.get(s, s)
    A, R, S = Counter("A"), Counter(["R"]), Counter(["S"])
    assert vektor_alani_testi([(A, R, 2.0, 1.0), (A, S, 2.0, 1.0)], ayna)[::2] == (0, 0)
    assert vektor_alani_testi([(A, R, 2.0, 1.0)], ayna)[0] > 0
    # tabloda bozuk ama alanda simetrik: aynı tepkime iki parça halinde yazılmış
    assert vektor_alani_testi([(A, R, 2.0, 1.0), (A, S, 1.5, .5), (A, S, .5, .5)], ayna)[0] == 0
    # R <-> S, kf != kb: rasemik değişmezlik bozulur
    assert vektor_alani_testi([(R, S, 2.0, 1.0)], ayna)[2] > 0


class Oturum:
    """build_model_from_db'nin kullandığı kadarıyla SQLAlchemy oturumu."""

    def __init__(self, satirlar):
        self.satirlar = satirlar  # {"Reaction": [...], "ReactionReactant": [...], ...}

    def query(self, *ne):
        ad = getattr(ne[0], "__name__", None) or ne[0].class_.__name__
        veri = self.satirlar[ad]
        q = SimpleNamespace(all=lambda: veri)
        q.filter = lambda *a: q  # filtreler "bütün kayıtlar" anlamında kullanılıyor
        return q


def ust_model(tsv_yolu, sicaklik):
    from packages.kinetics.model import build_model_from_db
    from reaksiyon_denetimi import tsv
    f = lambda x: None if x is None else float(x)
    say = ("barrier_forward", "barrier_backward", "barrier_forward_separated_pbe0",
           "barrier_backward_separated_pbe0", "manual_k_fwd", "manual_k_bwd")
    satirlar = {
        "Reaction": [SimpleNamespace(**{**r, **{k: f(r[k]) for k in say}}) for r in tsv(tsv_yolu, "reactions")],
        "ReactionReactant": [SimpleNamespace(**r) for r in tsv(tsv_yolu, "reaction_reactants")],
        "ReactionProduct": [SimpleNamespace(**r) for r in tsv(tsv_yolu, "reaction_products")],
        "Compound": [SimpleNamespace(**r) for r in tsv(tsv_yolu, "compounds")],
    }
    return build_model_from_db(Oturum(satirlar), temperature=sicaklik)


def tepkime_kumesi(model, ad):
    """Yönsüz tepkime -> kanonik yönde (kf, kb) listesi; ad() tür adını eşler."""
    d = defaultdict(list)
    for rs, ps, kf, kb in zip(model.reactant_stoich, model.product_stoich, model.k_fwd, model.k_bwd):
        taraf = lambda st: tuple(sorted(Counter({ad(model.smiles_list[i]): n for i, n in st}).items()))
        a, b = taraf(rs), taraf(ps)
        if b < a:
            a, b, kf, kb = b, a, kb, kf
        d[a, b].append((float(kf), float(kb)))
    return {k: sorted(v) for k, v in d.items()}


def main(tsv_yolu, depo):
    sys.path.insert(0, depo)
    from loguru import logger
    logger.remove()
    import kinetik as K
    sinama()
    en_iyi, elle = K.kayitlar(Path(tsv_yolu))
    bizim = K.model_kur(en_iyi, elle)

    print("== parite: build_model_from_db ile")
    ust = ust_model(Path(tsv_yolu), K.SICAKLIK)

    def kanon(s, c={}):
        if s not in c:
            m = Chem.MolFromSmiles(s)
            c[s] = K.kanonik(m) if m else s
        return c[s]

    A, B = tepkime_kumesi(bizim, lambda s: s), tepkime_kumesi(ust, kanon)
    ayni = sum(k in B and len(A[k]) == len(B[k])
               and all(math.isclose(x, y, rel_tol=1e-12) for p, q in zip(A[k], B[k]) for x, y in zip(p, q))
               for k in A)
    ust_turler = {kanon(s) for s in ust.smiles_list}
    print(f"bizim: {bizim.n_species:,} tür, {bizim.n_reactions:,} tepkime")
    print(f"üst  : {ust.n_species:,} tür ({len(ust_turler):,} kanonik), {ust.n_reactions:,} tepkime, "
          f"PBE0 {ust.n_reactions_dft:,}, elle {ust.n_manual_equilibria}")
    print(f"aynı tepkime ve aynı (kf, kb): {ayni:,}; yalnız bizde {len(A.keys() - B.keys())}, "
          f"yalnız üstte {len(B.keys() - A.keys())}, sabit farkı {len(A.keys() & B.keys()) - ayni}")
    fazla = ust_turler - set(bizim.smiles_list)
    print(f"yalnız üstte olan tür: {len(fazla)} {sorted(fazla)[:10]}; "
          f"yalnız bizde: {len(set(bizim.smiles_list) - ust_turler)}")

    print("== katsayı bazında vektör alanı testi")
    for ad in ("O", "S1", "M", "S2", "E", "EM"):
        if ad in ("E", "EM"):
            veri = K.enerji_simetrize(en_iyi, Path(tsv_yolu), ekle=ad == "EM")[0]
        else:
            veri = en_iyi if ad == "O" else K.simetrize(en_iyi, ekle=ad in ("S2", "M"), enerji=ad != "M")[0]
        kayit = list(elle) + [(e["rc"], e["pc"], e["kf"], e["kb"]) for e in veri.values()]
        bozuk, n, ras = vektor_alani_testi(kayit, K.ayna_smi)
        print(f"{ad}: ayna eşitliğini bozan katsayı {bozuk:,} / {n:,}; rasemik değişmezliği bozan {ras:,}",
              flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:3])
