#!/bin/bash
# Duyarlılık koşuları, aynı anda 3 iş. Yeniden çalıştırmak güvenli: biten atlanır,
# yarım kalan son dekad kaydından devam eder.
cd "$(dirname "$0")/.." || exit 1
export V=/Volumes/DevData/StudioProjects/python/molecules/molecules_veri
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
is() {  # ayar senaryo [ORTAM=deger ...]
  local ayar=$1 s=$2; shift 2
  local O="$V/kinetik_cikti/duyarlilik/$ayar/$s"; mkdir -p "$O"
  [ -f "$O/kinetik_ee.csv" ] && return
  echo "[$(date '+%F %T')] başladı $ayar/$s"
  env KINETIK_CIKTI="$O" "$@" "$V/venv/bin/python" -u ayna/kinetik.py "$V/tsv" "$V/ra" "$s" >> "$O/kinetik.log" 2>&1
  local rc=$?  # $(date) $?'yi ezerdi
  # çözücü hata verip durursa csv yine yazılır; "t = ... durdu" satırı başarısızlık işaretidir
  local d; d=$(grep -c "durdu:" "$O/kinetik.log")
  echo "[$(date '+%F %T')] bitti $ayar/$s (çıkış $rc, durdu-uyarısı $d)"
}
export -f is
# sıra = öncelik
{
  echo "K_siz S1nk"; echo "ortalama S1ort"; echo "ortalama S2ort"
  for s in O S1 M S2; do echo "tohum $s KINETIK_BASLANGIC=tohum"; done
  for s in O S1 M S2; do echo "T400 $s KINETIK_T=400"; done
  for s in O S1 S2 M; do echo "siki_tol $s KINETIK_RTOL=1e-8 KINETIK_ATOL=1e-16"; done
  for s in O S1 M S2; do echo "T600 $s KINETIK_T=600"; done
} | xargs -P 3 -I{} bash -c 'is {}'
echo "[$(date '+%F %T')] TÜMÜ BİTTİ"
