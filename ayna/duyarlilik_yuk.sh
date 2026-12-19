#!/bin/bash
# Başlangıç derişimi duyarlılığı: 0,1 mM eşit ve düzensiz (ama tam rasemik) başlangıç.
# Aynı anda 3 iş. Yeniden çalıştırmak güvenli: biten atlanır, yarım kalan sürer.
cd "$(dirname "$0")/.." || exit 1
export V=/Volumes/DevData/StudioProjects/python/molecules/molecules_veri
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
is() {  # ayar senaryo ORTAM=deger
  local O="$V/kinetik_cikti/duyarlilik/$1/$2"; mkdir -p "$O"
  [ -f "$O/kinetik_ee.csv" ] && return
  echo "[$(date '+%F %T')] başladı $1/$2"
  env KINETIK_CIKTI="$O" "$3" "$V/venv/bin/python" -u ayna/kinetik.py "$V/tsv" "$V/ra" "$2" >> "$O/kinetik.log" 2>&1
  local rc=$?
  echo "[$(date '+%F %T')] bitti $1/$2 (çıkış $rc, durdu-uyarısı $(grep -c 'durdu:' "$O/kinetik.log"))"
}
export -f is
{
  for s in O S1 M S2; do echo "yuk_1e-4 $s KINETIK_C0=1e-4"; done
  for s in O S1 M S2; do echo "rastgele $s KINETIK_BASLANGIC=rastgele"; done
} | xargs -P 3 -I{} bash -c 'is {}'
echo "[$(date '+%F %T')] TÜMÜ BİTTİ"
