#!/bin/bash

set -u  # Protect against uninitialized vars.
set -e  # Stop on error
set -o pipefail  # Stop on failures in non-final pipeline commands

FTP_SERVER="ftp://ftp.arb-silva.de/"
SILVA_VERSION="138"
REMOTE_DIR="$FTP_SERVER/release_$SILVA_VERSION/Exports"
FASTA_FILENAME="SILVA_${SILVA_VERSION}_SSURef_Nr99_tax_silva.fasta"
TAXO_PREFIX="tax_slv_ssu_$SILVA_VERSION"

mkdir -p "$KRAKEN2_DB_NAME"
pushd "$KRAKEN2_DB_NAME"
mkdir -p data taxonomy library
pushd data
wget "$REMOTE_DIR/${FASTA_FILENAME}.gz"
gunzip "${FASTA_FILENAME}.gz"
wget "$REMOTE_DIR/taxonomy/${TAXO_PREFIX}.acc_taxid"
wget "$REMOTE_DIR/taxonomy/${TAXO_PREFIX}.txt"

ftp://ftp.arb-silva.de/release_138/Exports

wget --no-check-certificate -O ~/Databases/SILVA_138.1_SSURef_NR99_tax_silva.fasta.gz https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.1_SSURef_NR99_tax_silva.fasta.gz
wget --no-check-certificate -O ~/Databases/SILVA_138.1_SSURef_tax_silva.fasta.gz https://www.arb-silva.de/fileadmin/silva_databases/current/Exports/SILVA_138.1_SSURef_tax_silva.fasta.gz
