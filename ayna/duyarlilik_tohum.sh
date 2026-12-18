#!/bin/bash
# Tohum başlangıcı yeniden: (a) saf sıfır taban, 1e7 kaydından devam, ilk adım t'ye göreli;
# (b) 1e-12 M taban derişimi, baştan. Üç iş paralel.
cd "$(dirname "$0")/.." || exit 1
export V=/Volumes/DevData/StudioProjects/python/molecules/molecules_veri PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1
is() {
  local ayar=$1 s=$2; shift 2; local O="$V/kinetik_cikti/duyarlilik/$ayar/$s"
  [ -f "$O/kinetik_ee.csv" ] && return
  env KINETIK_CIKTI="$O" KINETIK_BASLANGIC=tohum KINETIK_ADIM_GORELI=1e-9 "$@" "$V/venv/bin/python" -u ayna/kinetik.py "$V/tsv" "$V/ra" "$s" >> "$O/kinetik.log" 2>&1
  local rc=$?; echo "[$(date '+%F %T')] bitti $ayar/$s (çıkış $rc, durdu-uyarısı $(grep -c 'durdu:' "$O/kinetik.log"))"
}
export -f is
{ for s in O S1 M S2; do echo "tohum_g $s"; done; for s in O S1 M S2; do echo "tohum_taban $s KINETIK_TABAN=1e-12"; done; } | xargs -P 3 -I{} bash -c 'is {}'
echo "[$(date '+%F %T')] TOHUM TÜMÜ BİTTİ"
