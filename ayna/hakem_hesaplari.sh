#!/bin/bash
# Hakem denetiminden sonra eklenen sekiz hesap (500 K, 1e8 s), aynı anda 2 iş.
# Yeniden çalıştırmak güvenli: biten atlanır, yarım kalan son dekad kaydından sürer.
cd "$(dirname "$0")/.." || exit 1
export V="${V:?set V to the data folder, see README}"
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
is() {  # klasör senaryo [ORTAM=deger ...]
  local ayar=$1 s=$2; shift 2
  local O="$V/kinetik_cikti/hakem/$ayar"; mkdir -p "$O"
  [ -f "$O/kinetik_ee.csv" ] && return
  echo "[$(date '+%F %T')] başladı $ayar"
  env KINETIK_CIKTI="$O" "$@" "$V/venv/bin/python" -u ayna/kinetik.py "$V/tsv" "$V/ra" "$s" >> "$O/kinetik.log" 2>&1
  local rc=$?
  echo "[$(date '+%F %T')] bitti $ayar (çıkış $rc, durdu-uyarısı $(grep -c 'durdu:' "$O/kinetik.log"))"
}
export -f is
{
  echo "EMyol EMyol KINETIK_ELLESIZ=1"
  echo "EMkirp EMkirp"
  echo "korunum_O O KINETIK_ELLESIZ=1 KINETIK_KORUNUM=1"
  echo "korunum_M M KINETIK_ELLESIZ=1 KINETIK_KORUNUM=1"
  echo "korunum_EM EM KINETIK_ELLESIZ=1 KINETIK_KORUNUM=1"
  echo "EMgur EMgur KINETIK_ELLESIZ=1"
  echo "EMsil10 EMsil10 KINETIK_ELLESIZ=1"
  echo "EMsil01 EMsil01 KINETIK_ELLESIZ=1"
} | xargs -P 2 -I{} bash -c 'is {}'
echo "[$(date '+%F %T')] TÜMÜ BİTTİ"
