#!/usr/bin/env bash
set -euo pipefail

# ===== Set up the environment =====
BASE="./rawdata_RNA"
META="NASA.metadata.list.txt"
TSV_DIR="."
OUT="md5_verify_report.tsv"


echo -e "glds\tmate\tprefix\tlocal_file\tnasa_key_file\tlocal_md5\tnasa_md5\tstatus\tnote" > "$OUT"

tsv_path_for_glds() {
  echo "${TSV_DIR}/${1}_rna-seq_raw_md5sum_GLbulkRNAseq.tsv"
}

lookup_md5_in_tsv() {
  awk -v f="$2" '$1==f{print $2; exit}' "$1"
}

# NASA TSV에서 사용할 key 파일명 생성
make_nasa_key() {
  local glds="$1" prefix="$2" mate="$3"
  local key_base="${prefix#${glds}_rna_seq_}"

  if [[ "$key_base" == *"_GLbulkRNAseq" ]]; then
    echo "${key_base}_${mate}_raw.fastq.gz"
  else
    echo "${key_base}_GLbulkRNAseq_${mate}_raw.fastq.gz"
  fi
}

# ---- Main loop ----
while IFS=$'\t' read -r glds endv prefix; do
  [[ -z "${glds:-}" || -z "${endv:-}" || -z "${prefix:-}" ]] && continue

  raw_dir="${BASE}/MApublic2/${glds}/rawFASTQ"
  tsv="$(tsv_path_for_glds "$glds")"

  if [[ ! -s "$tsv" ]]; then
    for mate in R1 R2; do
      echo -e "${glds}\t${mate}\t${prefix}\tNA\tNA\tNA\tNA\tSKIP\tTSV_NOT_FOUND" >> "$OUT"
    done
    continue
  fi

  for mate in R1 R2; do
    local_file="${raw_dir}/${prefix}_${mate}_raw.fastq.gz"
    nasa_key="$(make_nasa_key "$glds" "$prefix" "$mate")"

    if [[ ! -s "$local_file" ]]; then
      echo -e "${glds}\t${mate}\t${prefix}\t$(basename "$local_file")\t${nasa_key}\tNA\tNA\tMISSING_LOCAL\t" >> "$OUT"
      continue
    fi

    nasa_md5="$(lookup_md5_in_tsv "$tsv" "$nasa_key")"
    if [[ -z "${nasa_md5:-}" ]]; then
      echo -e "${glds}\t${mate}\t${prefix}\t$(basename "$local_file")\t${nasa_key}\tNA\tNA\tMISSING_NASA_MD5\tNOT_IN_TSV" >> "$OUT"
      continue
    fi

    echo "[MD5] computing $(basename "$local_file")" >&2
    local_md5="$(md5sum "$local_file" | awk '{print $1}')"

    if [[ "$local_md5" == "$nasa_md5" ]]; then
      status="OK"; note=""
    else
      status="FAIL"; note="MD5_MISMATCH"
    fi

    echo -e "${glds}\t${mate}\t${prefix}\t$(basename "$local_file")\t${nasa_key}\t${local_md5}\t${nasa_md5}\t${status}\t${note}" >> "$OUT"
  done

done < "$META"

echo "[DONE] MD5 verification finished → $OUT"

                                                                                                                                                                                             77,0-1        Bot
