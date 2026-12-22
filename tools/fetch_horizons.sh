#!/bin/sh
# Rebuilds data/horizons.csv: yearly state vectors, 2000 to 2030, from NASA JPL Horizons.
# Frame: J2000 ecliptic, solar system barycentre. Units: km, km/s. Times: Julian date, TDB.
# Jupiter outwards are system barycentres, so their moons' mass is included.
set -eu
out="$(dirname "$0")/../data/horizons.csv"
tmp="$(mktemp)"
raw="$(mktemp)"
trap 'rm -f "$tmp" "$raw"' EXIT
echo "body,jd,x,y,z,vx,vy,vz" > "$tmp"
for pair in sun:10 mercury:199 venus:299 earth:399 moon:301 mars:4 jupiter:5 saturn:6 uranus:7 neptune:8; do
  name="${pair%%:*}"
  curl -fsS -m 60 -G https://ssd.jpl.nasa.gov/api/horizons.api \
    -d format=text -d OBJ_DATA=NO -d MAKE_EPHEM=YES -d EPHEM_TYPE=VECTORS \
    --data-urlencode "COMMAND='${pair##*:}'" --data-urlencode "CENTER='500@0'" \
    --data-urlencode "START_TIME='JD2451545.0'" --data-urlencode "STOP_TIME='JD2462502.5'" \
    -d STEP_SIZE=30 -d VEC_TABLE=2 -d REF_PLANE=ECLIPTIC -d OUT_UNITS=KM-S -d CSV_FORMAT=YES -o "$raw"
  awk -F' *, *' -v n="$name" '/\$\$SOE/{on=1;next} /\$\$EOE/{on=0} on{gsub(/ /,"",$1); print n","$1","$3","$4","$5","$6","$7","$8}' "$raw" >> "$tmp"
done
# Every body needs 31 yearly rows of seven numbers.
awk -F, 'NR > 1 { ok = NF == 8 && $2 + 0 == 2451545 + 365.25 * n[$1]++
    for (i = 2; i <= 8; i++) ok = ok && $i ~ /^-?[0-9]+([.][0-9]+)?(E[-+][0-9]+)?$/
    if (!ok) { print "bad row: " $0; bad = 1 } }
  END { for (b in n) { bodies++; if (n[b] != 31) bad = 1 } exit bad || bodies != 10 }' "$tmp" >&2 ||
  { echo "Horizons data is incomplete, keeping the old file" >&2; exit 1; }
cp "$tmp" "$out"
