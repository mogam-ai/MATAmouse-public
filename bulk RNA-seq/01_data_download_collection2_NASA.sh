#!/bin/bash
set -u
set -o pipefail

BASE="./rawdata_RNA"
GLDS_IDS=("GLDS-99" "GLDS-103" "GLDS-105")
API_BASE="https://genelab-data.ndc.nasa.gov"

fetch_json() {
  local url="$1"
  local tries=5
  local i json

  for ((i=1; i<=tries; i++)); do
    # -L: follow redirects (301/302)
    # -f: fail on HTTP 4xx/5xx
    # -sS: silent but show errors
    json="$(curl -LfsS --connect-timeout 15 --retry 5 --retry-all-errors "$url" || true)"

    # JSON이면 '{'로 시작
    if [[ -n "$json" && "${json:0:1}" == "{" ]]; then
      echo "$json"
      return 0
    fi

    echo "[WARN] Non-JSON response (try $i/$tries): ${json:0:160}" >&2
    sleep $((i * 2))
  done

  return 1
}

download_file() {
  local url="$1"
  local out="$2"

  [[ -s "$out" ]] && return 0

  if ! curl -L --http1.1 -f --retry 8 --retry-all-errors --connect-timeout 30 -o "$out" "$url"; then
    rm -f "$out"
    echo "[WARN] download failed: $url" >&2
    return 1
  fi

  # fastq.gz 무결성 검사 (손상 파일 자동 삭제)
  if [[ "$out" == *.fastq.gz ]]; then
    if ! gzip -t "$out" 2>/dev/null; then
      echo "[WARN] corrupted gzip removed: $out" >&2
      rm -f "$out"
      return 1
    fi
  fi

  return 0
}

for GLDS in "${GLDS_IDS[@]}"; do
  id="${GLDS#GLDS-}"
  raw_dir="${BASE}/${GLDS}/rawFASTQ"
  cnt_dir="${BASE}/${GLDS}/processed_counts"
  mkdir -p "$raw_dir" "$cnt_dir"

  for page in $(seq 0 200); do
    api_url="${API_BASE}/genelab/data/glds/files/${id}?page=${page}&size=25"

    if ! json="$(fetch_json "$api_url")"; then
      echo "[WARN] Skip $GLDS page=$page (API not JSON)" >&2
      continue
    fi

    # 파일 개수
    n="$(echo "$json" | jq -r --arg GLDS "$GLDS" '.studies[$GLDS].study_files | length // 0' 2>/dev/null || echo 0)"
    [[ "$n" -eq 0 ]] && break

    # file_name / remote_url 추출
    echo "$json" | jq -r --arg GLDS "$GLDS" \
      '.studies[$GLDS].study_files[]? | select(.remote_url != null) | "\(.file_name)\t\(.remote_url)"' \
    | while IFS=$'\t' read -r fname remote; do
        url="${API_BASE}${remote}"

        # raw FASTQ
        if [[ "$fname" == *.fastq.gz ]]; then
          out="${raw_dir}/${fname}"
          download_file "$url" "$out" || true
        fi

        # processed counts (파일명에 counts 포함)
        if echo "$fname" | grep -qi "counts"; then
          out="${cnt_dir}/${fname}"
          download_file "$url" "$out" || true
        fi
      done
  done

  echo "[DONE] $GLDS"
done
