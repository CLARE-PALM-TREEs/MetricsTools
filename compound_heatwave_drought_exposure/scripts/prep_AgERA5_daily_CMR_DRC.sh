#!/usr/bin/env bash
# =============================================================================
# prep_AgERA5_daily_CMR_DRC.sh
#
# Clean AgERA5 daily variables (one NetCDF per day inside one zip per year) and
# save one compressed file per year plus one multi-year file, over a box that
# covers Cameroon and the DR Congo.
#
# Choose the variable with VAR:
#   VAR=et0     Reference evapotranspiration (Penman-Monteith FAO56), mm/day
#   VAR=precip  Precipitation flux, mm/day
#   VAR=tmean   2 m air temperature, daily mean, converted from kelvin to degrees C
#   VAR=tmax    2 m air temperature, daily maximum (00-00 LT), kelvin -> degrees C
#   VAR=custom  anything else (e.g. daily max/min temperature): give every setting
#               yourself, see "custom variable" below
#
# Input  : <IN_DIR>/<zip of the year>, e.g. AgERA5_precipitation_1995.zip, holding
#          Precipitation-Flux_C3S-glob-agric_AgERA5_19950101_final-v2.0.0.area-subset.40.60.-40.-20.nc ...
# Output : <OUT_DIR>/yearly/<PREFIX>_AgERA5_CMR_DRC_<YEAR>.nc
#          <OUT_DIR>/<PREFIX>_AgERA5_CMR_DRC_<START>_<END>.nc   (all years)
#          <OUT_DIR>/qc_summary.csv      one row per year (see header)
#          <OUT_DIR>/logs/<YEAR>.log     details per year
#
# Cleaning steps for every year
#   1. test the zip, extract the .nc files (flat) into a scratch folder
#   2. match files to calendar dates (taken from the file name); report
#      missing dates and duplicate files (prefers the "final" version)
#   3. open every file with CDO and check (a) it is readable, (b) the date
#      INSIDE the file equals the date in the file name, (c) it holds the
#      expected variable (EXPECT_VAR) and, if set, the expected unit
#      (EXPECT_UNIT, protects against converting kelvin twice); failing files
#      are excluded and logged
#   4. per day: crop to the Cameroon+DRC box, set impossible values to missing
#      (below VALID_MIN or above VALID_MAX), optionally clip tiny negatives to
#      0 (CLIP_TINY_NEG=1, for rainfall/ET0 only), optionally convert kelvin to
#      degrees C (K_TO_C=1), optionally flip latitude
#   5. merge the days of the year in time order, compressed NetCDF4
#   6. quality-control statistics per year -> qc_summary.csv
#   7. merge all years (only if every year succeeded)
# Nothing is interpolated: missing days stay missing and are listed in the QC
# file. Re-index to a full daily calendar in Python if you need one.
#
# Requirements: bash >= 4, cdo, unzip, awk, GNU date.
# Usage:  VAR=tmean bash prep_AgERA5_daily_CMR_DRC.sh
#         VAR=tmax bash prep_AgERA5_daily_CMR_DRC.sh
#         VAR=precip bash prep_AgERA5_daily_CMR_DRC.sh
#         VAR=et0 JOBS=4 FORCE=1 START_YEAR=2000 END_YEAR=2005 bash prep_AgERA5_daily_CMR_DRC.sh
# Every setting can be overridden from the command line.
#
# custom variable (example, adapt names and range to your files):
#   VAR=custom IN_DIR=/path/to/temp ZIP_PATTERN=AgERA5_Tmax_YYYY.zip PREFIX=Tmax \
#   EXPECT_VAR=Temperature_Air_2m_Max_24h EXPECT_UNIT=K K_TO_C=1 VALID_MIN=220 VALID_MAX=340 \
#   bash prep_AgERA5_daily_CMR_DRC.sh
#   VALID_MIN / VALID_MAX are always in the units of the INPUT files (kelvin here);
#   K_TO_C=1 converts to degrees C after the validity check.
# =============================================================================
set -uo pipefail

# ------------------------------ CONFIGURATION --------------------------------
BASE="${BASE:-${PALMTREES_DATA:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data}}"
VAR="${VAR:-}"

# Variable profiles. Values already in the environment win (":=" only fills gaps).
case "$VAR" in
  et0)
    : "${IN_DIR:=${BASE}/ref_evap_transp}"
    : "${ZIP_PATTERN:=reference_evapotranspiration_YYYY.zip}"   # YYYY is replaced by the year
    : "${PREFIX:=ET0_PM_FAO56}"
    : "${EXPECT_VAR:=ReferenceET_PenmanMonteith_FAO56}"
    : "${VALID_MIN:=-0.001}"      # mm/day; below -> missing
    : "${VALID_MAX:=20}"          # mm/day; above -> missing
    : "${CLIP_TINY_NEG:=1}"       # values in [VALID_MIN, 0] -> 0
    ;;
  precip)
    : "${IN_DIR:=${BASE}/precip}"
    : "${ZIP_PATTERN:=AgERA5_precipitation_YYYY.zip}"
    : "${PREFIX:=Precip}"
    : "${EXPECT_VAR:=Precipitation_Flux}"
    : "${VALID_MIN:=-0.001}"      # mm/day; below -> missing
    : "${VALID_MAX:=1000}"        # mm/day; only physically impossible totals are removed
    : "${CLIP_TINY_NEG:=1}"
    ;;
  tmean)
    : "${IN_DIR:=${BASE}/2m_temp}"
    : "${ZIP_PATTERN:=*YYYY*.zip}"  # any zip whose name contains the year (see resolve_zip)
    : "${PREFIX:=T2m_Mean_degC}"
    : "${EXPECT_VAR:=Temperature_Air_2m_Mean_24h}"
    : "${EXPECT_UNIT:=K}"
    : "${VALID_MIN:=220}"         # kelvin (-53 C); below -> missing
    : "${VALID_MAX:=340}"         # kelvin (+67 C); above -> missing
    : "${CLIP_TINY_NEG:=0}"
    : "${K_TO_C:=1}"
    ;;
  tmax)
    : "${IN_DIR:=${BASE}/t2m_max}"
    : "${ZIP_PATTERN:=AgERA5_T2m_24hMax_YYYY.zip}"
    : "${PREFIX:=T2m_Max_degC}"
    : "${EXPECT_VAR:=Temperature_Air_2m_Max_24h}"
    : "${EXPECT_UNIT:=K}"
    : "${VALID_MIN:=220}"         # kelvin; below -> missing
    : "${VALID_MAX:=340}"         # kelvin (+67 C); above -> missing
    : "${CLIP_TINY_NEG:=0}"
    : "${K_TO_C:=1}"
    ;;
  custom)
    for v in IN_DIR ZIP_PATTERN PREFIX VALID_MIN VALID_MAX; do
      [[ -n "${!v:-}" ]] || { echo "ERROR: VAR=custom needs ${v} to be set." >&2; exit 2; }
    done
    : "${EXPECT_VAR:=}"           # empty = do not check the variable name
    : "${CLIP_TINY_NEG:=0}"
    ;;
  *)
    echo "ERROR: set VAR=et0, VAR=precip, VAR=tmean or VAR=custom (see the header of this script)." >&2; exit 2 ;;
esac
: "${K_TO_C:=0}" "${EXPECT_UNIT:=}"

OUT_DIR="${OUT_DIR:-${IN_DIR}/CMR_DRC_clean}"
WORK_DIR="${WORK_DIR:-${OUT_DIR}/.work}"      # scratch space (~1 GB per year in parallel)

START_YEAR="${START_YEAR:-1995}"
END_YEAR="${END_YEAR:-2025}"

# Box covering Cameroon (lon 8.5-16.2, lat 1.6-13.1) and the DRC (lon 12.2-31.3,
# lat -13.5-5.4) with a small margin.
LON_MIN="${LON_MIN:-8.0}"
LON_MAX="${LON_MAX:-32.0}"
LAT_MIN="${LAT_MIN:--14.0}"
LAT_MAX="${LAT_MAX:-14.0}"

INVERT_LAT="${INVERT_LAT:-1}"                 # 1 = latitude ascending (south -> north)
JOBS="${JOBS:-2}"                             # years processed in parallel
FORCE="${FORCE:-0}"                           # 1 = redo years already finished
KEEP_WORK="${KEEP_WORK:-0}"                   # 1 = keep extracted files (debugging)
MERGE_ALL="${MERGE_ALL:-1}"                   # 1 = build the multi-year file
# -----------------------------------------------------------------------------

for tool in cdo unzip awk date xargs; do
  command -v "$tool" >/dev/null 2>&1 || { echo "ERROR: '$tool' not found in PATH." >&2; exit 2; }
done
if (( BASH_VERSINFO[0] < 4 )); then echo "ERROR: bash >= 4 required." >&2; exit 2; fi
[[ -d "$IN_DIR" ]] || { echo "ERROR: IN_DIR not found: $IN_DIR" >&2; exit 2; }
(( START_YEAR <= END_YEAR )) || { echo "ERROR: START_YEAR > END_YEAR" >&2; exit 2; }

mkdir -p "$OUT_DIR"/{yearly,logs,qc} "$WORK_DIR"

BOX="${LON_MIN},${LON_MAX},${LAT_MIN},${LAT_MAX}"
FINAL_ALL="${OUT_DIR}/${PREFIX}_AgERA5_CMR_DRC_${START_YEAR}_${END_YEAR}.nc"

# Print the zip file of a year. ZIP_PATTERN may contain wildcards (e.g. *YYYY*.zip);
# it must match exactly one file.
resolve_zip() {
  local year="$1" m
  local pat="${ZIP_PATTERN//YYYY/$year}"
  shopt -s nullglob
  m=( "${IN_DIR}"/${pat} )
  shopt -u nullglob
  if (( ${#m[@]} == 1 )); then echo "${m[0]}"; return 0; fi
  if (( ${#m[@]} == 0 )); then
    echo "ERROR: no zip matches '${pat}' in ${IN_DIR}. Zip files found there:" >&2
    ls -1 "$IN_DIR" 2>/dev/null | grep -i '[.]zip$' | head -n 8 >&2
    echo "Set ZIP_PATTERN to match them, e.g. ZIP_PATTERN=name_YYYY.zip" >&2
  else
    echo "ERROR: ${#m[@]} zips match '${pat}': ${m[*]##*/}. Make ZIP_PATTERN more specific." >&2
  fi
  return 1
}

is_leap() { local y=$1; (( (y%4==0 && y%100!=0) || y%400==0 )); }

# Process one year. Runs in a subshell so that its redirections and exits never
# touch the caller. Returns 0 on success, 1 on failure.
process_year() (
  year="$1"
  zip=$(resolve_zip "$year") || exit 1
  ydir="${WORK_DIR}/${year}"; raw="${ydir}/raw"; sub="${ydir}/sub"
  out="${OUT_DIR}/yearly/${PREFIX}_AgERA5_CMR_DRC_${year}.nc"
  logf="${OUT_DIR}/logs/${year}.log"; qcf="${OUT_DIR}/qc/${year}.csv"

  exec >"$logf" 2>&1
  echo "=== ${year} $(date '+%F %T') ==="

  if [[ "$FORCE" != "1" && -s "$out" && -s "$qcf" ]]; then
    echo "Already done (use FORCE=1 to redo)."; exit 0
  fi
  rm -f "$out" "$qcf"

  [[ -f "$zip" ]] || { echo "ERROR: zip not found: $zip"; exit 1; }
  unzip -tq "$zip" >/dev/null 2>&1 || { echo "ERROR: zip failed integrity test: $zip"; exit 1; }

  rm -rf "$ydir"; mkdir -p "$raw" "$sub"
  trap '[[ "$KEEP_WORK" == "1" ]] || rm -rf "$ydir"' EXIT

  unzip -q -j -o "$zip" '*.nc' -d "$raw" || { echo "ERROR: extraction failed"; exit 1; }

  # ---- 2. map calendar dates -> files --------------------------------------
  declare -A FILE_OF=()
  n_dup=0; n_unparsed=0; n_other_year=0
  while IFS= read -r f; do
    b=$(basename "$f")
    if [[ $b =~ _([0-9]{8})_ ]]; then d="${BASH_REMATCH[1]}"; else
      echo "WARN: no date in file name, ignored: $b"; n_unparsed=$((n_unparsed+1)); continue
    fi
    if [[ "${d:0:4}" != "$year" ]]; then
      echo "WARN: date outside ${year}, ignored: $b"; n_other_year=$((n_other_year+1)); continue
    fi
    if [[ -n "${FILE_OF[$d]:-}" ]]; then
      n_dup=$((n_dup+1)); echo "WARN: duplicate file for ${d}: $b"
      if [[ $b == *final* && $(basename "${FILE_OF[$d]}") != *final* ]]; then FILE_OF[$d]="$f"; fi
    else
      FILE_OF[$d]="$f"
    fi
  done < <(find "$raw" -type f -name '*.nc' | sort)

  if is_leap "$year"; then ndays=366; else ndays=365; fi
  missing=(); corrupt=(); mismatch=(); n_ok=0

  # ---- 3-4. validate, crop, clean, one output file per day ------------------
  # CDO applies a chain from right to left: crop -> mark too-low -> (clip tiny negatives)
  # -> mark too-high -> (flip latitude)
  ops=( "-setrtomiss,${VALID_MAX},1e30" )
  [[ "$CLIP_TINY_NEG" == "1" ]] && ops+=( "-setrtoc,${VALID_MIN},0,0" )
  ops+=( "-setrtomiss,-1e30,${VALID_MIN}" "-sellonlatbox,${BOX}" )
  # kelvin -> degrees C, applied after the validity checks (which are in kelvin)
  [[ "$K_TO_C" == "1" ]] && ops=( "-chunit,K,degC" "-subc,273.15" "${ops[@]}" )
  if [[ "$INVERT_LAT" == "1" ]]; then
    chain=( invertlat "${ops[@]}" )
  else
    chain=( "${ops[0]#-}" "${ops[@]:1}" )
  fi

  for ((i=0; i<ndays; i++)); do
    d=$(date -d "${year}-01-01 +${i} days" +%Y%m%d)
    f="${FILE_OF[$d]:-}"
    if [[ -z "$f" ]]; then missing+=("$d"); continue; fi

    inside=$(cdo -s showdate "$f" 2>/dev/null | tr -d '[:space:]')
    if [[ -z "$inside" ]]; then echo "WARN: unreadable file for ${d}"; corrupt+=("$d"); continue; fi
    if [[ "$inside" != "${d:0:4}-${d:4:2}-${d:6:2}" ]]; then
      echo "WARN: date inside file (${inside}) differs from file name (${d})"; mismatch+=("$d"); continue
    fi

    if [[ -n "$EXPECT_VAR" ]]; then
      vname=$(cdo -s showname "$f" 2>/dev/null | tr -d '[:space:]')
      if [[ "$vname" != "$EXPECT_VAR" ]]; then
        echo "WARN: file for ${d} holds variable '${vname}', expected '${EXPECT_VAR}'"; corrupt+=("$d"); continue
      fi
    fi

    if [[ -n "$EXPECT_UNIT" ]]; then
      unit_in=$(cdo -s showunit "$f" 2>/dev/null | tr -d '[:space:]')
      if [[ "$unit_in" != "$EXPECT_UNIT" ]]; then
        echo "WARN: file for ${d} has unit '${unit_in}', expected '${EXPECT_UNIT}'"; corrupt+=("$d"); continue
      fi
    fi

    if cdo -s -f nc4 -z zip_1 "${chain[@]}" "$f" "${sub}/day_${d}.nc" 2>>"${ydir}/cdo_errors.txt"; then
      n_ok=$((n_ok+1))
    else
      echo "WARN: CDO failed on ${d}"; corrupt+=("$d"); rm -f "${sub}/day_${d}.nc"
    fi
  done

  echo "Expected days: ${ndays} | processed: ${n_ok} | missing: ${#missing[@]} | unreadable/failed: ${#corrupt[@]} | date mismatch: ${#mismatch[@]} | duplicates: ${n_dup}"
  (( ${#missing[@]}  > 0 )) && echo "Missing dates: ${missing[*]}"
  (( ${#corrupt[@]}  > 0 )) && echo "Unreadable dates: ${corrupt[*]}"
  (( ${#mismatch[@]} > 0 )) && echo "Mismatching dates: ${mismatch[*]}"
  [[ -s "${ydir}/cdo_errors.txt" ]] && { echo "--- CDO messages ---"; head -n 20 "${ydir}/cdo_errors.txt"; }

  (( n_ok > 0 )) || { echo "ERROR: no valid day for ${year}"; exit 1; }

  # ---- 5. merge in time order ------------------------------------------------
  cdo -s -O -f nc4 -z zip_4 mergetime "${sub}"/day_*.nc "${out}.tmp.nc" \
    || { echo "ERROR: mergetime failed"; rm -f "${out}.tmp.nc"; exit 1; }
  mv "${out}.tmp.nc" "$out"

  nt=$(cdo -s ntime "$out" 2>/dev/null | tr -d '[:space:]')
  if [[ "$nt" != "$n_ok" ]]; then echo "ERROR: ${nt} time steps in output, expected ${n_ok}"; exit 1; fi

  # ---- 6. QC statistics (report only; a parsing problem never stops the run) -
  stats=$(cdo -s infon "$out" 2>/dev/null | awk '
      $2==":" && $8==":" { nmiss+=$7; if (n==0||$9<mn) mn=$9; if (n==0||$11>mx) mx=$11; sm+=$10; n++ }
      END { if (n>0) printf "%.4f,%.4f,%.4f,%d", mn, sm/n, mx, nmiss; else printf "NA,NA,NA,NA" }')
  join_by() { local IFS=';'; echo "$*"; }
  echo "${year},${ndays},${n_ok},${#missing[@]},$(join_by "${missing[@]:-}"),${#corrupt[@]},${#mismatch[@]},${n_dup},${stats}" > "$qcf"
  echo "QC (min,mean,max,missing values) = ${stats}"
  echo "Done: $out"
  exit 0
)

export IN_DIR OUT_DIR WORK_DIR ZIP_PATTERN PREFIX EXPECT_VAR EXPECT_UNIT K_TO_C BOX VALID_MIN VALID_MAX CLIP_TINY_NEG INVERT_LAT FORCE KEEP_WORK
export -f process_year is_leap resolve_zip

echo "AgERA5 cleaning [${VAR}] | years ${START_YEAR}-${END_YEAR} | box ${BOX} | valid ${VALID_MIN}..${VALID_MAX} | jobs ${JOBS}"
first_zip=$(resolve_zip "$START_YEAR") || exit 2
echo "Input : ${IN_DIR}   (first zip: ${first_zip##*/})"
[[ "$K_TO_C" == "1" ]] && echo "Conversion: kelvin -> degrees C (validity range ${VALID_MIN}..${VALID_MAX} K)"
echo "Output: ${OUT_DIR}"

failed_file="${OUT_DIR}/failed_years.txt"; : > "$failed_file"
if (( JOBS > 1 )); then
  export failed_file
  seq "$START_YEAR" "$END_YEAR" | xargs -P "$JOBS" -I{} bash -c \
    'if process_year "$1"; then echo "year $1 OK"; else echo "year $1 FAILED"; echo "$1" >> "$failed_file"; fi' _ {}
else
  for y in $(seq "$START_YEAR" "$END_YEAR"); do
    if process_year "$y"; then echo "year ${y} OK"; else echo "year ${y} FAILED"; echo "$y" >> "$failed_file"; fi
  done
fi

# ---- summary table -----------------------------------------------------------
{
  echo "year,days_expected,days_processed,n_missing_dates,missing_dates,n_unreadable,n_date_mismatch,n_duplicates,min,mean,max,n_missing_values"
  cat "${OUT_DIR}"/qc/*.csv 2>/dev/null | awk -F, -v a="$START_YEAR" -v b="$END_YEAR" '$1>=a && $1<=b' | sort -t, -k1,1n
} > "${OUT_DIR}/qc_summary.csv"

n_failed=$(wc -l < "$failed_file" | tr -d ' ')
echo "----------------------------------------------------------------"
if (( n_failed > 0 )); then
  echo "FAILED years ($n_failed): $(sort -n "$failed_file" | tr '\n' ' ')"
  echo "See ${OUT_DIR}/logs/<YEAR>.log. Fix the cause and re-run (finished years are skipped)."
else
  echo "All years processed."
fi
awk -F, 'NR>1 && $4>0 {printf "  %s: %s missing day(s)\n",$1,$4}' "${OUT_DIR}/qc_summary.csv"

# ---- 7. multi-year file --------------------------------------------------------
if [[ "$MERGE_ALL" == "1" ]]; then
  if (( n_failed > 0 )); then
    echo "Multi-year file NOT built because some years failed."
  else
    files=()
    for y in $(seq "$START_YEAR" "$END_YEAR"); do files+=("${OUT_DIR}/yearly/${PREFIX}_AgERA5_CMR_DRC_${y}.nc"); done
    if cdo -s -O -f nc4 -z zip_4 mergetime "${files[@]}" "${FINAL_ALL}.tmp.nc"; then
      mv "${FINAL_ALL}.tmp.nc" "$FINAL_ALL"
      echo "Multi-year file: $FINAL_ALL ($(cdo -s ntime "$FINAL_ALL" | tr -d ' ') days)"
    else
      rm -f "${FINAL_ALL}.tmp.nc"; echo "ERROR: could not build the multi-year file."; n_failed=1
    fi
  fi
fi

[[ "$KEEP_WORK" == "1" ]] || rmdir "$WORK_DIR" 2>/dev/null || true
(( n_failed == 0 ))
