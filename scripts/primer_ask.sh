#!/usr/bin/env bash

# Interactive primer-selection helper for mca_qc_ppln.sh.
#
# This file is intended to be sourced, not executed. On success it defines:
#   TRIM_N, CLIP5_R1, CLIP5_R2,
#   R1_ADAP_PRIM_5P, R1_ADAP_PRIM_3P,
#   R2_ADAP_PRIM_5P, R2_ADAP_PRIM_3P.
#
# primers.txt is a tab-separated data file with a header and three columns:
# primer type, read-1 primer, and read-2 primer.

_primer_helper_fail() {
  printf 'primer_ask.sh: %s\n' "$1" >&2
  return 1
}

if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
  printf 'primer_ask.sh must be sourced by a pipeline launcher, not executed directly.\n' >&2
  exit 64
fi

if [[ ! -v PPLN_SCRIPT_DIR || -z "${PPLN_SCRIPT_DIR:-}" ]]; then
  _primer_helper_fail 'PPLN_SCRIPT_DIR is not defined.' || return
fi
primer_table="${PPLN_SCRIPT_DIR}/primers.txt"
if [[ ! -f "$primer_table" ]]; then
  _primer_helper_fail "primer table not found: ${primer_table}" || return
fi

TYPES=()
R1S=()
R2S=()
line_number=0
while IFS=$'\t' read -r primer_type primer_r1 primer_r2 extra ||
      [[ -n "${primer_type}${primer_r1}${primer_r2}${extra}" ]]; do
  line_number=$((line_number + 1))
  primer_type=${primer_type%$'\r'}
  primer_r1=${primer_r1%$'\r'}
  primer_r2=${primer_r2%$'\r'}

  # Ignore the header, blank lines, and comment rows.
  [[ $line_number -eq 1 && "${primer_type,,}" == type* ]] && continue
  [[ -z "$primer_type" || "$primer_type" == \#* ]] && continue
  if [[ -n "${extra:-}" ]]; then
    _primer_helper_fail "primers.txt line ${line_number} contains more than three tab-separated fields." || return
  fi
  if [[ -z "$primer_r1" || -z "$primer_r2" ]]; then
    _primer_helper_fail "primers.txt line ${line_number} must provide both primer sequences." || return
  fi

  TYPES+=("$primer_type")
  R1S+=("$primer_r1")
  R2S+=("$primer_r2")
done < "$primer_table"

if (( ${#TYPES[@]} == 0 )); then
  _primer_helper_fail "no primer definitions were read from ${primer_table}." || return
fi

# Add the three interactive modes after the table-defined primer pairs.
TYPES+=("other" "none" "remove N bases")
R1S+=("" "no clipping" "")
R2S+=("" "no clipping" "")

printf '%s\n' '-------------------------------------------------------------------------------------------------'
printf '| %-6s | %-22s | %-28s | %-28s |\n' 'SELECT' 'TYPE' 'READ1 PRIMER' 'READ2 PRIMER'
printf '%s\n' '-------------------------------------------------------------------------------------------------'
for index in "${!TYPES[@]}"; do
  printf '| %-6s | %-22s | %-28s | %-28s |\n' \
    "$index" "${TYPES[$index]}" "${R1S[$index]}" "${R2S[$index]}"
done
printf '%s\n\n' '-------------------------------------------------------------------------------------------------'

while true; do
  read -r -p 'Please select a primer type [SELECT column]: ' SELECT_NO || {
    _primer_helper_fail 'no selection was read.' || return
  }
  if [[ "$SELECT_NO" =~ ^[0-9]+$ ]] &&
     (( SELECT_NO >= 0 && SELECT_NO < ${#TYPES[@]} )); then
    break
  fi
  printf 'Please enter an integer from 0 to %d.\n' "$(( ${#TYPES[@]} - 1 ))" >&2
done

selected_type=${TYPES[$SELECT_NO]}
PRIMER_R1=''
PRIMER_R2=''
ADAPTER_R1='TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG'
ADAPTER_R2='GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG'
TRIM_N='--trim-n'
CLIP5_R1=-1
CLIP5_R2=-1

_validate_primer_sequence() {
  local sequence=$1 label=$2
  # IUPAC DNA symbols accepted by Cutadapt. Empty values are checked by caller.
  [[ "$sequence" =~ ^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$ ]] || {
    printf '%s must contain only IUPAC DNA symbols.\n' "$label" >&2
    return 1
  }
}

_read_nonnegative_integer() {
  local prompt=$1 response
  while true; do
    read -r -p "$prompt" response || return 1
    if [[ "$response" =~ ^[0-9]+$ ]]; then
      printf '%s' "$response"
      return 0
    fi
    printf 'Enter a non-negative integer.\n' >&2
  done
}

case "$selected_type" in
  other)
    printf 'Enter the read-1 and read-2 primer sequences using IUPAC DNA symbols.\n'
    while true; do
      read -r -p 'Read1: ' PRIMER_R1 || { _primer_helper_fail 'no read-1 primer was supplied.' || return; }
      _validate_primer_sequence "$PRIMER_R1" 'Read1 primer' && break
    done
    while true; do
      read -r -p 'Read2: ' PRIMER_R2 || { _primer_helper_fail 'no read-2 primer was supplied.' || return; }
      _validate_primer_sequence "$PRIMER_R2" 'Read2 primer' && break
    done
    printf 'Consider adding this validated primer pair to %s.\n' "$primer_table"
    ;;
  none)
    CLIP5_R1=0
    CLIP5_R2=0
    TRIM_N=''
    ;;
  'remove N bases')
    printf 'Enter the number of 5-prime bases to remove from each read.\n'
    CLIP5_R1=$(_read_nonnegative_integer 'Read1: ') || { _primer_helper_fail 'no read-1 clipping length was supplied.' || return; }
    CLIP5_R2=$(_read_nonnegative_integer 'Read2: ') || { _primer_helper_fail 'no read-2 clipping length was supplied.' || return; }
    TRIM_N=''
    ;;
  *)
    PRIMER_R1=${R1S[$SELECT_NO]}
    PRIMER_R2=${R2S[$SELECT_NO]}
    _validate_primer_sequence "$PRIMER_R1" 'Read1 primer' || return
    _validate_primer_sequence "$PRIMER_R2" 'Read2 primer' || return
    ;;
esac

_reverse_complement_iupac() {
  printf '%s' "$1" |
    tr 'ACGTRYSWKMBDHVNacgtryswkmbdhvn' 'TGCAYRSWMKVHDBNtgcayrswmkvhdbn' |
    rev
}

R1_ADAP_PRIM_5P=''
R2_ADAP_PRIM_5P=''
R1_ADAP_PRIM_3P=''
R2_ADAP_PRIM_3P=''
if [[ -n "$PRIMER_R1" || -n "$PRIMER_R2" ]]; then
  [[ -n "$PRIMER_R1" && -n "$PRIMER_R2" ]] || {
    _primer_helper_fail 'sequence-based trimming requires both read primers.' || return
  }
  R1_ADAP_PRIM_5P="${ADAPTER_R1}${PRIMER_R1}"
  R2_ADAP_PRIM_5P="${ADAPTER_R2}${PRIMER_R2}"
  R1_ADAP_PRIM_3P=$(_reverse_complement_iupac "$R2_ADAP_PRIM_5P")
  R2_ADAP_PRIM_3P=$(_reverse_complement_iupac "$R1_ADAP_PRIM_5P")
fi

printf 'Selected mode: %s\n' "$selected_type"
printf 'CLIP5_R1=%s; CLIP5_R2=%s; sequence trimming=%s\n' \
  "$CLIP5_R1" "$CLIP5_R2" "$([[ -n "$R1_ADAP_PRIM_5P" ]] && printf enabled || printf disabled)"

unset primer_table line_number primer_type primer_r1 primer_r2 extra index selected_type
unset -f _validate_primer_sequence _read_nonnegative_integer _reverse_complement_iupac _primer_helper_fail
