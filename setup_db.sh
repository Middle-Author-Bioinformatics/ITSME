#!/usr/bin/env bash

# Build the database directory expected by ITSME.

set -Eeuo pipefail
IFS=$'\n\t'

VERSION="1.1.0"
DB_DIR="$PWD"
THREADS="$(getconf _NPROCESSORS_ONLN 2>/dev/null || printf '1')"
FORCE=false

LEFT_NAME="silva-euk-18s-id95.fasta"
RIGHT_NAME="silva-euk-28s-id98.fasta"
LEFT_URL="https://datacache.galaxyproject.org/indexes/rRNA_databases/silva-euk-18s-id95/silva-euk-18s-id95.fasta"
RIGHT_URL="https://datacache.galaxyproject.org/indexes/rRNA_databases/silva-euk-28s-id98/silva-euk-28s-id98.fasta"
TAXDUMP_URL="https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"

usage() {
    cat <<'EOF'
ITSME database setup v1.1.0

Download and arrange the seed, NCBI BLAST, and taxonomy databases used by
itsme.v2.sh.

Usage:
  setup_db.sh [options]

Options:
  -d, --db-dir DIR    Database directory [current working directory]
  -t, --threads INT   Parallel database-download workers [available CPUs]
      --force         Redownload existing database files
  -h, --help          Show this help
      --version       Show the version

Examples:
  mkdir -p itsme_db && cd itsme_db
  /path/to/setup_db.sh

  setup_db.sh --db-dir /home/ark/databases/itsme_db --threads 8
EOF
}

die() {
    printf 'ERROR: %s\n' "$*" >&2
    exit 1
}

log() {
    printf '[%(%Y-%m-%d %H:%M:%S)T] %s\n' -1 "$*"
}

need_value() {
    (( $# >= 2 )) || die "Option $1 requires a value."
}

while (( $# > 0 )); do
    case "$1" in
        -d|--db-dir)
            need_value "$@"; DB_DIR="$2"; shift 2 ;;
        -t|--threads)
            need_value "$@"; THREADS="$2"; shift 2 ;;
        --force)
            FORCE=true; shift ;;
        -h|--help)
            usage; exit 0 ;;
        --version)
            printf '%s\n' "$VERSION"; exit 0 ;;
        *)
            die "Unknown option: $1" ;;
    esac
done

[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a positive integer."
UPDATER="$(command -v update_blastdb.pl || command -v update_blastdb || true)"
[[ -n "$UPDATER" ]] || die "update_blastdb.pl (or update_blastdb) was not found. Activate the ITSME environment first."
UPDATE_HELP="$("$UPDATER" --help 2>&1 || true)"
has_update_option() {
    [[ "$UPDATE_HELP" =~ (^|[^[:alnum:]_])-{1,2}$1([^[:alnum:]_]|$) ]]
}
command -v tar >/dev/null 2>&1 || die "tar was not found."

if command -v curl >/dev/null 2>&1; then
    DOWNLOADER="curl"
elif command -v wget >/dev/null 2>&1; then
    DOWNLOADER="wget"
else
    die "Either curl or wget is required."
fi

mkdir -p "$DB_DIR"
DB_DIR=$(cd "$DB_DIR" && pwd)
NCBI_DIR="$DB_DIR/NCBI_rRNA_BLAST"
TAX_DIR="$DB_DIR/taxdump"
mkdir -p "$NCBI_DIR" "$TAX_DIR"

download_file() {
    local url="$1"
    local destination="$2"
    local temporary="${destination}.part"

    if [[ -s "$destination" && "$FORCE" == false ]]; then
        log "Keeping existing file: $destination"
        return
    fi

    log "Downloading $(basename "$destination")."
    rm -f "$temporary"
    local candidate success=false
    local urls=("$url")
    # Public Galaxy seed endpoint: try HTTPS first, then the HTTP route reported
    # by users when that endpoint's HTTPS transport is unavailable.
    [[ "$url" == https://datacache.galaxyproject.org/* ]] && urls+=("${url/https:/http:}")
    for candidate in "${urls[@]}"; do
        rm -f "$temporary"
        if [[ "$DOWNLOADER" == "curl" ]]; then
            if curl --fail --location --retry 3 --output "$temporary" "$candidate"; then success=true; fi
        else
            if wget --tries=3 --output-document="$temporary" "$candidate"; then success=true; fi
        fi
        if [[ "$success" == true && "$destination" == *.fasta ]] && ! head -c 1 "$temporary" | grep -q '^>'; then
            log "Response is not FASTA; rejecting $candidate"
            success=false
        fi
        [[ "$success" == true ]] && break
        log "Download failed: $candidate"
    done
    [[ "$success" == true ]] || { rm -f "$temporary"; die "Could not download $url"; }
    [[ -s "$temporary" ]] || die "Download produced an empty file: $url"
    mv -f "$temporary" "$destination"
}

download_file "$LEFT_URL" "$DB_DIR/$LEFT_NAME"
download_file "$RIGHT_URL" "$DB_DIR/$RIGHT_NAME"

log "Downloading NCBI SSU, ITS, LSU, and taxonomy BLAST databases."
UPDATE_ARGS=(--decompress)
if has_update_option num_threads; then
    UPDATE_ARGS+=(--num_threads "$THREADS")
elif has_update_option num_cores; then
    UPDATE_ARGS+=(--num_cores "$THREADS")
else
    log "Downloader has no recognized threading option; using its default."
fi
if [[ "$FORCE" == true ]] && has_update_option force; then UPDATE_ARGS+=(--force); fi
log "Using NCBI downloader: $UPDATER"
(
    cd "$NCBI_DIR"
    "$UPDATER" "${UPDATE_ARGS[@]}" \
        SSU_eukaryote_rRNA \
        ITS_eukaryote_sequences \
        LSU_eukaryote_rRNA \
        taxdb
)

TAX_ARCHIVE="$TAX_DIR/taxdump.tar.gz"
download_file "$TAXDUMP_URL" "$TAX_ARCHIVE"
log "Extracting NCBI taxonomy ranks."
tar -xzf "$TAX_ARCHIVE" -C "$TAX_DIR" nodes.dmp names.dmp merged.dmp

for required in \
    "$DB_DIR/$LEFT_NAME" \
    "$DB_DIR/$RIGHT_NAME" \
    "$TAX_DIR/nodes.dmp" \
    "$TAX_DIR/names.dmp"; do
    [[ -s "$required" ]] || die "Required file is missing or empty: $required"
done

for database in SSU_eukaryote_rRNA ITS_eukaryote_sequences LSU_eukaryote_rRNA; do
    compgen -G "$NCBI_DIR/${database}.n*" >/dev/null || \
        die "NCBI BLAST database was not created: $database"
done

cat > "$DB_DIR/ITSME_DATABASES.txt" <<EOF
ITSME database setup completed: $(date -Is)
Database root: $DB_DIR
18S seed: $LEFT_NAME
28S seed: $RIGHT_NAME
NCBI BLAST databases: NCBI_rRNA_BLAST/
NCBI taxonomy dump: taxdump/
EOF

log "Database setup complete: $DB_DIR"
log "Run ITSME with: --db-dir $DB_DIR"

