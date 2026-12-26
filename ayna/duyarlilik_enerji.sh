#!/bin/bash
# E ve EM durumları 400 ve 600 K'de, aynı anda 2 iş. Yeniden çalıştırmak güvenli: biten atlanır,
# yarım kalan son dekad kaydından devam eder.
# 400 K'de ilk adım t ile orantılı alınır (S2'nin 400 K koşusundaki çözüm; bkz. DURUM.md).
cd "$(dirname "$0")/.." || exit 1
export V=/Volumes/DevData/StudioProjects/python/molecules/molecules_veri
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
is() {  # ayar senaryo [ORTAM=deger ...]
  local ayar=$1 s=$2; shift 2
  local O="$V/kinetik_cikti/duyarlilik/$ayar/$s"; mkdir -p "$O"
  [ -f "$O/kinetik_ee.csv" ] && return
  echo "[$(date '+%F %T')] başladı $ayar/$s"
  env KINETIK_CIKTI="$O" "$@" "$V/venv/bin/python" -u ayna/kinetik.py "$V/tsv" "$V/ra" "$s" >> "$O/kinetik.log" 2>&1
  local rc=$?
  local d; d=$(grep -c "durdu:" "$O/kinetik.log")
  echo "[$(date '+%F %T')] bitti $ayar/$s (çıkış $rc, durdu-uyarısı $d)"
}
export -f is
{
  echo "T400 E KINETIK_T=400 KINETIK_ADIM_GORELI=1e-9"
  echo "T400 EM KINETIK_T=400 KINETIK_ADIM_GORELI=1e-9"
  echo "T600 E KINETIK_T=600"
  echo "T600 EM KINETIK_T=600"
} | xargs -P 2 -I{} bash -c 'is {}'
echo "[$(date '+%F %T')] TÜMÜ BİTTİ"
