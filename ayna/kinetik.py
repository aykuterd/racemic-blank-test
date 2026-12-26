"""6. adım: aktivasyon enerjisi asimetrisi kinetik simülasyonda yapay enantiyomerik fazlalık
(ee) üretiyor mu?

Kullanım (md-et ortamı; numba, scipy, sqlalchemy, rdkit kurulu):
  python ayna/kinetik.py <tsv_klasörü> <reaction-atlas deposu> [O|S1|S2|M ...]

ReactionAtlas'ın kinetik modelini (packages/kinetics/model.py, build_model_from_db) TSV'lerden
birebir kurar: PBE0 ayrık aktivasyon enerjisi, yoksa ML in-box; '.' içeren (karşılaşma
kompleksi) ve eksi (< -0,05 eV) değerler atılır; giren-ürün kümesi yönsüz tekilleştirilir,
en düşük min(ileri, geri) seçilir; Eyring hız sabiti (difüzyon sınırı 1e10); elle verilen
denge tepkimeleri olduğu gibi; her tür 1 mM başlar (enantiyomerler rasemik başlar).
Çözücü: ReactionAtlas'ın numba RHS ve Jacobian çekirdekleri + scipy BDF; tek fark Jacobian'ın
seyrek (CSC) verilmesi (yoğun 12k x 12k çözücü pratikte bitmez).

Üç senaryo:
  O  : veri olduğu gibi
  S1 : iki tarafı da ağda olan her enantiyomerik tepkime çiftine iki tarafın en düşük
       aktivasyon enerjili kaydı (aynalanarak) ortak verilir; eksik tepkimeler eksik kalır
  S2 : tam ayna kapanışı; her tepkimenin aynası (gerekirse eksik enantiyomer türleriyle)
       eklenir. ee tam 0 çıkmalı (düzeneğin sağlaması).
  M  : yalnız ayna kapanışı; eksik aynalar eklenir ama iki tarafı da olan çiftlerin enerjileri
       ham kalır (enantiyomerleşme düzeltmesi de yok). O/S1/M/S2 = 2x2 tasarım:
       enerji simetrizesi {yok, var} x ayna kapanışı {yok, var}.
  E  : enerji temelli simetrize (enerji_simetrize): enantiyomerlere ve ayna geçiş hâllerine ortak
       enerji verilir, aktivasyon enerjileri yeniden hesaplanır; eksik tepkimeler eksik kalır
  EM : E + ayna kapanışı; ayna simetrisi ve ayrıntılı denge (detailed balance) birlikte sağlanır
Hakem denetiminden sonra eklenen durumlar (hepsi EM'den türer):
  EMyol  : kendi aynası olan ve kiral geçiş hâlinden geçen tepkimede iki ayna yol da sayılır (k x 2)
  EMkirp : hız sınırı geçiş hâline değil, S2'deki gibi iki yöne ayrı ayrı uygulanır
  EMsil01, EMsil10 : ayna çiftlerinin %1'inde / %10'unda bir üye rastgele silinir
  EMgur  : her kiral türün enerjisine bağımsız gürültü eklenir (normal dağılım, 0,5 kcal/mol)
KINETIK_KORUNUM=1: atom ya da yük korumayan tepkimeler ve [HH] içerenler çıkarılır.
"""

import hashlib
import math
import os
import sys
import time
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from rdkit import Chem, RDLogger
from scipy import sparse
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ayna_denetimi import aynala, kanonik  # noqa: E402
from reaksiyon_denetimi import SONUC, taraflar, tsv  # noqa: E402

# Çıktı klasörü (ara kayıt, csv); KINETIK_CIKTI ile harici diske yönlendirilir
CIKTI = Path(os.environ.get("KINETIK_CIKTI", SONUC))
SICAKLIK = float(os.environ.get("KINETIK_T", 500))  # K, ReactionAtlas varsayılanı
# Duyarlılık koşuları için (varsayılanlar makaledeki ana koşu)
RTOL = float(os.environ.get("KINETIK_RTOL", 1e-6))
ATOL = float(os.environ.get("KINETIK_ATOL", 1e-14))
BASLANGIC = os.environ.get("KINETIK_BASLANGIC", "esit")  # "tohum": yalnız ReactionAtlas tohumları; "rastgele"
C0 = float(os.environ.get("KINETIK_C0", 1e-3))  # "esit" başlangıcında her türün derişimi (M)
TABAN = float(os.environ.get("KINETIK_TABAN", 0))  # tohum başlangıcında öbür türlerin derişimi (M)
YONTEM = os.environ.get("KINETIK_YONTEM", "BDF")  # "Radau": BDF çökerse
GORELI = float(os.environ.get("KINETIK_ADIM_GORELI", 0))  # ilk adım >= bu oran x t (0: ana koşudaki gibi 1e-10 s)
ELLESIZ = os.environ.get("KINETIK_ELLESIZ", "0") == "1"  # elle verilen dört dengeyi modelden çıkarır
KORUNUM = os.environ.get("KINETIK_KORUNUM", "0") == "1"  # korunum sağlamayan tepkimeleri çıkarır
KLIP = os.environ.get("KINETIK_KLIP", "0") == "1"  # hız ve Jacobian negatif derişimi 0 sayar


def ayna_smi(s, onbellek={}):
    """Kanonik SMILES'ın aynası (ağda olmasa da); okunamazsa kendisi."""
    if s not in onbellek:
        m = Chem.MolFromSmiles(s)
        am = aynala(m) if m else None
        onbellek[s] = kanonik(am) if am else s
    return onbellek[s]


def baslangic(turler, tur=None, c0=None):
    """Tam rasemik başlangıç vektörü. "rastgele": her tür için 1e-4..1e-2 M (log-düzgün), değer
    türün ve aynasının ortak adından üretilir: c_R = c_S, ve dört senaryoda aynı."""
    tur, c0 = tur or BASLANGIC, c0 or C0
    if tur != "rastgele":
        return np.full(len(turler), c0)
    def deger(s):
        ad = min(s, ayna_smi(s)).encode()
        u = int.from_bytes(hashlib.sha256(ad).digest()[:8], "big") / 2 ** 64
        return 10 ** (-4 + 2 * u)
    return np.array([deger(s) for s in turler])


def kayitlar(klasor):
    """ReactionAtlas politikasıyla seçilmiş tepkimeler: (anahtar, kayıt) ve elle dengeler."""
    from packages.kinetics.model import _eyring_rate
    smi, ham = {}, {}
    for b in tsv(klasor, "compounds"):
        m = Chem.MolFromSmiles(b["smiles"])
        smi[b["id"]] = kanonik(m) if m else b["smiles"]
        ham[b["id"]] = b["smiles"]
    taraf = taraflar(klasor)
    f = lambda x: None if x is None else float(x)
    elle, en_iyi = [], {}
    for r in tsv(klasor, "reactions"):
        g, u = taraf["g"].get(r["id"]), taraf["u"].get(r["id"])
        if not g or not u:
            continue
        rc, pc = Counter(smi[i] for i in g), Counter(smi[i] for i in u)
        if r["discovery_method"] == "manual_equilibrium":
            if r["manual_k_fwd"] is not None and r["manual_k_bwd"] is not None:
                elle.append((rc, pc, f(r["manual_k_fwd"]), f(r["manual_k_bwd"])))
            continue
        bf, bb = f(r["barrier_forward_separated_pbe0"]), f(r["barrier_backward_separated_pbe0"])
        pbe0 = bf is not None and bb is not None
        if not pbe0:
            bf, bb = f(r["barrier_forward"]), f(r["barrier_backward"])
        if bf is None or bb is None:
            continue
        if any("." in ham[i] for i in g + u):
            continue
        if bf < -0.05 or bb < -0.05 or (bf > 10 and bb > 10):
            continue
        k = frozenset((tuple(sorted(rc.items())), tuple(sorted(pc.items()))))
        if k in en_iyi and en_iyi[k]["min"] <= min(bf, bb):
            continue
        en_iyi[k] = {"rc": rc, "pc": pc, "bf": bf, "bb": bb, "min": min(bf, bb), "pbe0": pbe0, "g": g, "u": u,
                     "id": r["id"]}
    for e in en_iyi.values():
        e["kf"], e["kb"] = _eyring_rate(e["bf"], SICAKLIK), _eyring_rate(e["bb"], SICAKLIK)
    return en_iyi, elle


def aynala_kayit(e):
    rc = Counter({ayna_smi(s): n for s, n in e["rc"].items()})
    pc = Counter({ayna_smi(s): n for s, n in e["pc"].items()})
    k = frozenset((tuple(sorted(rc.items())), tuple(sorted(pc.items()))))
    return k, dict(e, rc=rc, pc=pc)


def simetrize(en_iyi, ekle, enerji=True, enant_duzelt=True, ortalama=False):
    """S1 (ekle=False): iki tarafı da olan çiftlerde iki taraf da en iyi kaydı alır.
    S2 (ekle=True): ayrıca eksik aynalar eklenir.
    Her ikisinde enantiyomerleşme tepkimeleri kf = kb yapılır.
    enerji=False (M): mevcut çiftlerin enerjilerine dokunulmaz; yalnız eksik aynalar eklenir.
    enant_duzelt=False (S1nk): enantiyomerleşmede kf = kb yapılmaz.
    ortalama=True (S1ort, S2ort): çiftte en düşük kayıt yerine iki tarafın enerji ortalaması
    (hız sabitlerinin geometrik ortalaması)."""
    yeni = dict(en_iyi)
    degisen = eklenen = enant = 0
    for k, e in en_iyi.items():
        ak, ae = aynala_kayit(e)
        if ak == k:
            # Kendi aynası olan tepkime: akiral, ya da enantiyomerleşme (R <-> S). İkincisinde
            # iki enantiyomerin enerjisi eşit olmalı; kf = kb. Veride ML geometrisinden gelen
            # enerji farkı var (kf/kb ≈ 1e-3 .. 1e2) ve S2'de yapay ee üretiyordu.
            if enerji and enant_duzelt and ae["rc"] != e["rc"]:
                kort = math.sqrt(e["kf"] * e["kb"])
                yeni[k] = dict(e, kf=kort, kb=kort)
                enant += 1
            continue
        if ak in en_iyi:
            if enerji and ortalama:
                o = en_iyi[ak]
                of, ob = (o["kf"], o["kb"]) if o["rc"] == ae["rc"] else (o["kb"], o["kf"])
                yeni[ak] = dict(ae, kf=math.sqrt(ae["kf"] * of), kb=math.sqrt(ae["kb"] * ob))
                degisen += 1
            elif enerji and e["min"] < en_iyi[ak]["min"]:
                yeni[ak] = ae
                degisen += 1
        elif ekle:
            yeni[ak] = ae
            eklenen += 1
    if enant:
        print(f"  enantiyomerleşme tepkimesi (kf = kb yapıldı): {enant:,}", flush=True)
    return yeni, degisen, eklenen


def korunumsuz(e):
    """Tepkime yazıldığı yapılarla atom ya da yük korumuyor mu? [HH] veride yapı olarak H2, formül
    olarak H, elle dengelerde proton: anlamı belirsiz olduğu için onu içerenler de sayılır."""
    def toplam(c):
        a = Counter()
        for s, n in c.items():
            m = Chem.AddHs(Chem.MolFromSmiles(s))
            for x in m.GetAtoms():
                a[x.GetSymbol()] += n
            a["yük"] += n * Chem.GetFormalCharge(m)
        return {k: v for k, v in a.items() if v}
    return "[HH]" in e["rc"] or "[HH]" in e["pc"] or toplam(e["rc"]) != toplam(e["pc"])


def boz(em, klasor, en_iyi, ad, tohum=0):
    """Kusursuz EM'yi bilinen ölçüde bozar (denetimlerin yanıtını ölçmek için)."""
    from packages.kinetics.model import DIFFUSION_LIMIT_M_PER_S, H_EV_S, KB_EV
    rng = np.random.default_rng(tohum)
    if ad.startswith("EMsil"):
        cift = sorted(({k, aynala_kayit(e)[0]} for k, e in em.items() if aynala_kayit(e)[0] != k),
                      key=lambda c: sorted(sorted(map(str, k)) for k in c))[::2]  # her çift iki kez gelir
        sec = rng.choice(len(cift), round(len(cift) * int(ad[5:]) / 100), replace=False)
        sil = {sorted(cift[i], key=lambda k: sorted(map(str, k)))[rng.integers(2)] for i in sec}
        return {k: e for k, e in em.items() if k not in sil}, len(sil)
    kT = KB_EV * SICAKLIK
    on = kT / H_EV_S
    taban = kT * math.log(on / DIFFUSION_LIMIT_M_PER_S)
    _, ortak = tur_enerjileri(klasor, en_iyi)
    kiral = sorted({s for e in em.values() for s in list(e["rc"]) + list(e["pc"]) if ayna_smi(s) != s})
    kayma = dict(zip(kiral, rng.normal(0, 0.5 / 23.0605, len(kiral))))
    top = lambda c, en: math.fsum(n * en.get(s, 0) for s, n in sorted(c.items()))
    yeni = {}
    for k, e in em.items():
        Eg, Eu = top(e["rc"], ortak), top(e["pc"], ortak)
        E_ts = e["bf"] + Eg
        Eg, Eu = Eg + top(e["rc"], kayma), Eu + top(e["pc"], kayma)
        E_ts = max(E_ts, max(Eg, Eu) + taban)
        yeni[k] = dict(e, bf=E_ts - Eg, bb=E_ts - Eu, kf=on * math.exp(-(E_ts - Eg) / kT), kb=on * math.exp(-(E_ts - Eu) / kT))
    return yeni, len(kiral)


def tur_enerjileri(klasor, en_iyi):
    """(kimlik -> PBE0 enerjisi, kanonik SMILES -> enantiyomer çiftinin en düşük enerjisi), eV.
    Enerjisi kayıtlı olmayan 2 bileşik birer tepkimede geçer; enerjileri o tepkimenin iki
    engelinden bulunur: toplam E(ürün) - toplam E(giren) = ileri engel - geri engel."""
    kimlik, ortak = {}, {}
    bilesik = list(tsv(klasor, "compounds"))
    for b in bilesik:
        if b["energy_pbe0"] is not None:
            kimlik[b["id"]] = float(b["energy_pbe0"])
    for e in en_iyi.values():
        eksik = [i for i in e["g"] + e["u"] if i not in kimlik]
        if eksik:
            assert len(eksik) == 1, eksik
            i, isaret = eksik[0], (1 if eksik[0] in e["g"] else -1)
            bilinen = lambda t: math.fsum(kimlik[j] for j in t if j != i)
            kimlik[i] = isaret * (bilinen(e["u"]) - bilinen(e["g"]) - e["bf"] + e["bb"])
    for b in bilesik:
        if b["id"] not in kimlik:
            continue
        e = kimlik[b["id"]]
        m = Chem.MolFromSmiles(b["smiles"])
        s = kanonik(m) if m else b["smiles"]
        for x in (s, ayna_smi(s)):
            ortak[x] = min(e, ortak.get(x, math.inf))
    return kimlik, ortak


def enerji_simetrize(en_iyi, klasor, ekle, T=None, iki_yol=False, yon_kirp=False):
    """Hız sabitleri tek bir enerji kümesinden kurulur; enerjiler ayna altında değişmezdir.
    1. Enantiyomer çifti ortak enerji alır (düşük olan: daha kararlı konformer).
    2. Geçiş hâli enerjisi veriden geri hesaplanır: E(TS) = engel + toplam E(giren), özgün
       enerjilerle; iki yönün verdiği değerin ortalaması. Ayna çiftinde düşük olan alınır.
    3. Engel = E(TS) - toplam E'(giren). kf/kb = exp(-dE/kT) her tepkimede sağlanır.
    Difüzyon sınırı tek yönü kırparsa ayrıntılı denge bozulur; bu yüzden sınır geçiş hâline
    uygulanır: E(TS), yüksek enerjili tarafın en az `taban` üstündedir (negatif engel de kalmaz).
    iki_yol=True: kiral geçiş hâlinden geçen, kendi aynası olan tepkimede iki ayna yol sayılır; geçiş
    hâli enerjisi kT ln 2 düşürülür (iki yönün hızı da iki katına çıkar, denge değişmez).
    yon_kirp=True: sınır geçiş hâline değil iki yöne ayrı uygulanır (karşılaştırma için).
    ekle=True: eksik ayna tepkimeler eklenir. Döner: kayıtlar, sayaçlar."""
    from packages.kinetics.model import DIFFUSION_LIMIT_M_PER_S, H_EV_S, KB_EV
    kT = KB_EV * (T or SICAKLIK)
    on = kT / H_EV_S
    taban = kT * math.log(on / DIFFUSION_LIMIT_M_PER_S)
    kimlik, ortak = tur_enerjileri(klasor, en_iyi)
    say = Counter()
    top = lambda c: math.fsum(n * ortak[s] for s, n in sorted(c.items()))
    if iki_yol:
        import csv
        with open(SONUC / "akiral_ts.csv", encoding="utf-8") as f:
            ts_kiral = {x["reaction_id"]: x["ts_kiralligi"] == "kiral" for x in csv.DictReader(f)}

    def ts(e):
        a = e["bf"] + math.fsum(kimlik[i] for i in e["g"])
        b = e["bb"] + math.fsum(kimlik[i] for i in e["u"])
        say["iki yönün geçiş hâli enerjisi > 0,01 eV farklı"] += abs(a - b) > 0.01
        return (a + b) / 2

    yeni = {}
    for k, e in en_iyi.items():
        if k in yeni:
            continue
        ak, ae = aynala_kayit(e)
        E_ts = ts(e)
        if ak != k and ak in en_iyi:
            E_ts = min(E_ts, ts(en_iyi[ak]))
            say["ayna çifti"] += 1
        Eg, Eu = top(e["rc"]), top(e["pc"])
        if ak == k and ae["rc"] != e["rc"]:   # enantiyomerleşme: dE = 0 (yuvarlama da olmasın)
            Eu = Eg
            say["enantiyomerleşme"] += 1
        if iki_yol and ak == k:
            say["geçiş hâli kiralliği bilinmeyen"] += e["id"] not in ts_kiral
            if ts_kiral.get(e["id"]):
                E_ts -= kT * math.log(2)
                say["iki yol sayılan"] += 1
        say["negatif engel"] += E_ts < max(Eg, Eu)
        if not yon_kirp and E_ts < max(Eg, Eu) + taban:
            E_ts = max(Eg, Eu) + taban
            say["difüzyon sınırına alınan"] += 1
        bf, bb = E_ts - Eg, E_ts - Eu
        y = dict(bf=bf, bb=bb, min=min(bf, bb), kf=on * math.exp(-bf / kT), kb=on * math.exp(-bb / kT))
        if yon_kirp:
            say["iki yönden biri kırpılan"] += max(y["kf"], y["kb"]) > DIFFUSION_LIMIT_M_PER_S
            y["kf"], y["kb"] = (min(y[x], DIFFUSION_LIMIT_M_PER_S) for x in ("kf", "kb"))
        yeni[k] = dict(e, **y)
        if ak != k and (ak in en_iyi or ekle):
            say["eklenen"] += ak not in en_iyi
            yeni[ak] = dict(ae, **y)
    return yeni, say


def model_kur(en_iyi, elle):
    from packages.kinetics.model import ODEModel
    secili = [(rc, pc, kf, kb) for rc, pc, kf, kb in elle] + \
             [(e["rc"], e["pc"], e["kf"], e["kb"]) for e in en_iyi.values()]
    turler = sorted({s for rc, pc, _, _ in secili for s in list(rc) + list(pc)})
    idx = {s: i for i, s in enumerate(turler)}
    n = len(secili)
    return ODEModel(
        smiles_list=turler, n_species=len(turler), n_reactions=n,
        n_reactions_discovered=len(en_iyi), n_reactions_dft=0, n_manual_equilibria=len(elle),
        k_fwd=np.array([x[2] for x in secili]), k_bwd=np.array([x[3] for x in secili]),
        reactant_stoich=[[(idx[s], c) for s, c in rc.items()] for rc, _, _, _ in secili],
        product_stoich=[[(idx[s], c) for s, c in pc.items()] for _, pc, _, _ in secili],
        initial_concs=np.full(len(turler), 1e-3),  # UNIFORM_INITIAL_CONC_M; tohumlar da 1e-3
        barrier_sources=[""] * n, barrier_forwards_eV=[None] * n,
        barrier_backwards_eV=[None] * n, reaction_names=[""] * n)


def coz(model, ad, t_max=1e8):
    """ReactionAtlas _solve_scipy'nin aynısı; Jacobian seyrek (CSC). Her dekadda ara kayıt
    (CIKTI/kinetik_<ad>.npz); yeniden çalıştırınca son kayıttan devam eder."""
    from packages.kinetics.scipy_solver import _prepare_arrays
    a = _prepare_arrays(model)
    ns = a["n_species"]

    t0, son = time.perf_counter(), [0.0]

    def rhs(t, y):
        simdi = time.perf_counter()
        if simdi - son[0] > 15:  # ilerleme: log ölçekte 1e-10 s → t_max
            son[0] = simdi
            yuzde = 100 * (math.log10(max(t, 1e-10)) + 10) / (math.log10(t_max) + 10)
            print(f"    ilerleme %{yuzde:5.1f}  simülasyon t = {t:.1e} s  "
                  f"geçen {simdi - t0:.0f} s", flush=True)
        out = np.zeros(ns)
        y = np.maximum(y, 0) if KLIP else y
        a["compute_rhs"](y, out, a["k_fwd"], a["k_bwd"], a["rs"], a["rsc"], a["rp"], a["ps"],
                         a["psc"], a["pp"], a["S_data"], a["S_indices"], a["S_indptr"],
                         ns, a["n_reactions"])
        return out

    def jac(t, y):
        d = np.zeros(a["jac_nnz"])
        y = np.maximum(y, 0) if KLIP else y
        a["compute_jacobian"](y, d, a["k_fwd"], a["k_bwd"], a["rs"], a["rsc"], a["rp"], a["ps"],
                              a["psc"], a["pp"], a["snet_col_idx"], a["snet_col_val"],
                              a["snet_col_ptr"], a["jac_lookup"], ns, a["n_reactions"])
        return sparse.csr_matrix((d, a["jac_indices"], a["jac_indptr"]), shape=(ns, ns)).tocsc()

    # ponytail: kayıt yalnız dekad sınırında; bir dekad içinde kesilirse o dekad baştan
    kayit = CIKTI / f"kinetik_{ad}.npz"
    ts, ys = [0.0], [a["y0"]]
    if kayit.exists():
        k = np.load(kayit)
        if k["y"].shape[1] == ns and k["n_reactions"] == a["n_reactions"]:
            ts, ys = list(k["t"]), list(k["y"])
            print(f"    ara kayıttan devam: t = {ts[-1]:.0e} s", flush=True)
        else:
            print("    ara kayıt bu modele uymuyor, baştan", flush=True)
    durum = "bitti"
    for t_b in [10.0 ** e for e in range(-6, int(math.log10(t_max)) + 1)]:
        if t_b <= ts[-1]:
            continue
        s = solve_ivp(rhs, (ts[-1], t_b), ys[-1], method=YONTEM, jac=jac,
                      rtol=RTOL, atol=ATOL, first_step=min(max(1e-10, GORELI * ts[-1]), (t_b - ts[-1]) / 10))
        # ReactionAtlas 1e-10/1e-12; t≈30 s'de takıldı
        if not s.success:
            durum = f"t = {s.t[-1]:.1e} s'de durdu: {s.message}"
            break
        ts.append(t_b); ys.append(s.y[:, -1])
        gecici = kayit.with_suffix(".tmp")  # yazarken kapanırsa eski kayıt bozulmasın
        with open(gecici, "wb") as f:
            np.savez(f, t=np.array(ts), y=np.array(ys), n_reactions=a["n_reactions"])
        os.replace(gecici, kayit)
    return SimpleNamespace(t=np.array(ts[1:]), y=np.array(ys[1:]).T.reshape(ns, -1), message=durum)


def durum_kur(ad, en_iyi, klasor):
    """Senaryo adından tepkime kayıtları. Döner: kayıtlar, değişen, eklenen."""
    if ad == "O":
        return en_iyi, 0, 0
    if ad.startswith("E"):
        veri, say = enerji_simetrize(en_iyi, klasor, ekle=ad != "E", iki_yol=ad == "EMyol", yon_kirp=ad == "EMkirp")
        print(f"  {dict(say)}", flush=True)
        if ad.startswith(("EMsil", "EMgur")):
            veri, n = boz(veri, klasor, en_iyi, ad)
            print(f"  bozma {ad}: {n:,} (silinen tepkime ya da enerjisi oynatılan tür)", flush=True)
        else:
            assert ad in ("E", "EM", "EMyol", "EMkirp"), ad
        return veri, 2 * say["ayna çifti"], say["eklenen"]
    return simetrize(en_iyi, ekle=ad.startswith(("S2", "M")), enerji=(ad != "M"),
                     enant_duzelt=(ad != "S1nk"), ortalama=ad.endswith("ort"))


def ee_ozet(model, sol):
    idx = {s: i for i, s in enumerate(model.smiles_list)}
    ciftler = sorted({tuple(sorted((s, ayna_smi(s)))) for s in idx
                      if ayna_smi(s) != s and ayna_smi(s) in idx})
    tek = sum(1 for s in idx if ayna_smi(s) != s and ayna_smi(s) not in idx)
    satirlar = []
    for j, t in enumerate(sol.t):
        y = np.maximum(sol.y[:, j], 0)
        a = np.array([y[idx[p]] for p, _ in ciftler])
        b = np.array([y[idx[q]] for _, q in ciftler])
        top = a + b
        ok = top > 1e-12
        ee = np.abs(a - b)[ok] / top[ok]
        agirlikli = float((np.abs(a - b)[ok]).sum() / top[ok].sum()) if ok.any() else 0.0
        satirlar.append((t, ok.sum(), np.median(ee) if len(ee) else 0, np.quantile(ee, .9) if len(ee) else 0,
                         ee.max() if len(ee) else 0, np.mean(ee > .01) if len(ee) else 0,
                         np.mean(ee > .1) if len(ee) else 0, agirlikli))
    return len(ciftler), tek, satirlar


def main(klasor, depo, senaryolar):
    RDLogger.DisableLog("rdApp.*")
    sys.path.insert(0, str(depo))
    from loguru import logger
    logger.remove()
    en_iyi, elle = kayitlar(klasor)
    if ELLESIZ:
        elle = []
    if KORUNUM:
        n = len(en_iyi)
        en_iyi = {k: e for k, e in en_iyi.items() if not korunumsuz(e)}
        print(f"Korunum: {n - len(en_iyi)} tepkime çıkarıldı", flush=True)
    print(f"Seçilen tepkime: {len(en_iyi):,} (+ {len(elle)} elle denge), T = {SICAKLIK} K", flush=True)
    rapor = []
    for ad in senaryolar:
        veri, deg, ekl = durum_kur(ad, en_iyi, klasor)
        model = model_kur(veri, elle)
        if BASLANGIC != "tohum":
            model.initial_concs = baslangic(model.smiles_list)
        else:
            from packages.kinetics.initial_conditions import DEFAULT_INITIAL_CONCS as tohum
            model.initial_concs = np.array([tohum.get(s, TABAN) for s in model.smiles_list])
            print(f"  yalnız tohum başlangıcı: {(model.initial_concs > 0).sum()} tür", flush=True)
        print(f"  T = {SICAKLIK} K, rtol = {RTOL}, atol = {ATOL}, başlangıç = {BASLANGIC}, c0 = {C0}, taban = {TABAN}, "
              f"yöntem = {YONTEM}, negatifleri kırp = {KLIP}", flush=True)
        t0 = time.perf_counter()
        sol = coz(model, ad)
        sure = time.perf_counter() - t0
        nc, tek, satirlar = ee_ozet(model, sol)
        print(f"\n[{ad}] tür {model.n_species:,}, tepkime {model.n_reactions:,} "
              f"(simetrizede değişen {deg:,}, eklenen {ekl:,}); çözüm {sure:.0f} s, "
              f"ulaşılan t = {sol.t[-1] if len(sol.t) else 0:.0e} s, durum: {sol.message}", flush=True)
        print(f"  enantiyomer çifti (ikisi de modelde): {nc:,}; eşi modelde olmayan kiral tür: {tek:,}")
        print("   t (s)    çift   |ee| medyan  %90    en büyük  >%1    >%10   derişim ağırlıklı |ee|")
        for t, n, med, p90, mx, g1, g10, w in satirlar:
            print(f"  {t:7.0e} {n:6d}   {med:9.2e} {p90:8.2e} {mx:8.3f}  %{100*g1:5.1f} %{100*g10:5.1f}  {w:.2e}")
            rapor.append([ad, t, n, med, p90, mx, g1, g10, w])
    with open(CIKTI / "kinetik_ee.csv", "w", encoding="utf-8") as f:
        f.write("senaryo,t_s,cift,ee_medyan,ee_p90,ee_max,oran_gt_1yuzde,oran_gt_10yuzde,ee_agirlikli\n")
        for r in rapor:
            f.write(",".join(str(x) for x in r) + "\n")
    print(f"Liste: {CIKTI / 'kinetik_ee.csv'}")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:] or ["O", "S1", "S2"])
