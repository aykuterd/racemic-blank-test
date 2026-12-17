# Kullanım: python ayna/ortak_kume.py <veri_klasörü>
# O ile S1'i yalnız iki senaryoda da ölçülebilen (R+S > 1e-12) ortak çift kümesinde karşılaştır
import sys, numpy as np
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent)); V = sys.argv[1]  # içinde tsv/, ra/ ve kinetik_cikti/ olan veri klasörü
sys.path.insert(0, V + "/ra")
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
import kinetik as K
en_iyi, elle = K.kayitlar(__import__("pathlib").Path(V + "/tsv"))
m = K.model_kur(en_iyi, elle)
idx = {s: i for i, s in enumerate(m.smiles_list)}
cif = sorted({tuple(sorted((s, K.ayna_smi(s)))) for s in idx if K.ayna_smi(s) != s and K.ayna_smi(s) in idx})
p = np.array([idx[a] for a, _ in cif]); q = np.array([idx[b] for _, b in cif])
d = {ad: np.load(f"{V}/kinetik_cikti/kinetik_{ad}.npz") for ad in ("O", "S1")}
assert d["O"]["y"].shape == d["S1"]["y"].shape and np.allclose(d["O"]["t"], d["S1"]["t"])
print(" t(s)   ortak  | O: medyan  >%10  ağırlıklı | S1: medyan  >%10  ağırlıklı | S1<O-0,01  S1>O+0,01")
for j, t in enumerate(d["O"]["t"]):
    if t <= 0: continue
    r = {}
    for ad in d:
        y = np.maximum(d[ad]["y"][j], 0); a, b = y[p], y[q]
        r[ad] = (a, b, a + b > 1e-12)
    ok = r["O"][2] & r["S1"][2]
    e = {}
    for ad in d:
        a, b, _ = r[ad]; a, b = a[ok], b[ok]
        e[ad] = (np.abs(a - b) / (a + b), np.abs(a - b).sum() / (a + b).sum())
    eo, es = e["O"][0], e["S1"][0]
    print(f"{t:6.0e} {ok.sum():6d}  |  {np.median(eo):.3f}  %{100*np.mean(eo>.1):4.1f}  {e['O'][1]:.3f}    "
          f"|  {np.median(es):.3f}  %{100*np.mean(es>.1):4.1f}  {e['S1'][1]:.3f}    |  %{100*np.mean(es<eo-0.01):4.1f}   %{100*np.mean(es>eo+0.01):4.1f}")
