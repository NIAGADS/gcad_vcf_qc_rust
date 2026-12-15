#!/usr/bin/env bash
# Build release binaries of a given repo/commit inside a Rocky Linux 9 container, so they run on
# hosts with an old glibc (e.g. Rocky 9.9: glibc 2.34, no clang, no nasm).
#
# Usage: scripts/build_rocky9.sh <repo-path> <commit> <out-dir> [cargo build args...]
#
# The commit is exported with `git archive` (the repo's working tree and branch are not touched;
# submodules are exported from their local checkouts at the pinned commit, offline). Executables
# produced in target/release are copied to <out-dir>, with a BUILD_INFO file (commit, sha256).
# Always builds with `cargo build --release`; extra arguments are appended. Examples:
#   scripts/build_rocky9.sh ~/RustroverProjects/gcad_vcf_qc_rust varoco-qc-parquet target-rocky9/branch
#   scripts/build_rocky9.sh ~/RustroverProjects/gcad_vcf_qc_rust 605fb45 target-rocky9/main
#   scripts/build_rocky9.sh ~/VSCodeProjects/glnexus-rust 39cf50a target-rocky9/varoco \
#       -p glnexus-export --bin varoco-export
# Env: KEEP_TARGET=1 keeps the cargo target dir (<out-dir>/.target) for incremental rebuilds.
#      CARGO_CACHE (default ~/.cache/rocky9-cargo) holds the registry download cache.
set -euo pipefail

[ $# -ge 3 ] || { sed -n 2,16p "$0"; exit 2; }
REPO=$(readlink -f "$1"); COMMIT=$2; OUT=$(mkdir -p "$3" && readlink -f "$3"); shift 3
CARGO_ARGS=("$@")
IMAGE=rocky9-rust-build
CARGO_CACHE=${CARGO_CACHE:-$HOME/.cache/rocky9-cargo}
mkdir -p "$CARGO_CACHE"

FULL=$(git -C "$REPO" rev-parse --verify "$COMMIT^{commit}")

# --- build image (cached by docker; rebuilt only if this Dockerfile text changes) ---
docker build -q -t "$IMAGE" - >/dev/null <<'DOCKERFILE'
FROM rockylinux:9
RUN dnf -y install dnf-plugins-core && dnf config-manager --set-enabled crb && \
    dnf -y install clang clang-devel llvm-devel nasm gcc gcc-c++ make glibc-static cmake autoconf automake libtool perl-core pkgconf-pkg-config \
        zlib-devel bzip2-devel xz-devel libcurl-devel openssl-devel git ca-certificates \
        protobuf-compiler python3-pip unzip && dnf clean all
# bindgen 0.69 (hts-sys, used by rust-htslib) emits opaque structs with Rocky 9's libclang 22, which
# breaks the rust-htslib build. Use libclang 18's shared library (from the PyPI wheel) with bindgen
# and keep the system clang headers for stddef.h/stdint.h.
RUN pip3 download libclang==18.1.1 --no-deps -d /tmp/lc && mkdir -p /opt/libclang && \
    unzip -j /tmp/lc/libclang-*.whl '*/clang/native/libclang.so' -d /opt/libclang && rm -rf /tmp/lc
ENV RUSTUP_HOME=/opt/rustup CARGO_HOME=/opt/cargo LIBCLANG_PATH=/opt/libclang
RUN curl -fsSL https://sh.rustup.rs | sh -s -- -y --profile minimal --default-toolchain stable \
    && chmod -R a+rwX /opt/rustup /opt/cargo
DOCKERFILE

# --- export the exact commit (plus submodules) ---
SRC=$(mktemp -d)
trap 'rm -rf "$SRC"' EXIT
git -C "$REPO" archive "$FULL" | tar -x -C "$SRC"
git -C "$REPO" ls-tree -r "$FULL" | awk '$1=="160000"{print $3" "$4}' | while read -r sha path; do
  if git -C "$REPO/$path" cat-file -e "$sha^{commit}" 2>/dev/null; then
    mkdir -p "$SRC/$path"
    git -C "$REPO/$path" archive "$sha" | tar -x -C "$SRC/$path"
  else
    echo "WARNING: submodule $path at $sha not available locally" >&2
  fi
done

# --- build ---
echo "Building $REPO @ $FULL -> $OUT (cargo build --release ${CARGO_ARGS[*]:-})"
docker run --rm --user "$(id -u):$(id -g)" -e HOME=/tmp -e GCAD_GIT_HASH="$(git -C "$REPO" rev-parse --short "$FULL")" \
  -e CARGO_HOME=/cargo-cache -e RUSTUP_HOME=/opt/rustup -e PATH=/opt/cargo/bin:/usr/local/bin:/usr/bin:/bin \
  -v "$CARGO_CACHE":/cargo-cache \
  -v "$SRC":/src -v "$OUT":/out -w /src "$IMAGE" \
  bash -c 'export BINDGEN_EXTRA_CLANG_ARGS="-isystem $(clang -print-resource-dir)/include"; cargo build --release --target-dir /out/.target "$@"' _ "${CARGO_ARGS[@]}" \
  || { echo "build failed" >&2; exit 1; }

# --- collect executables ---
{
  echo "repo=$REPO"; echo "commit=$FULL"; echo "built=$(date -u +%FT%TZ)"
  echo "cargo_args=--release ${CARGO_ARGS[*]:-}"
} > "$OUT/BUILD_INFO"
for f in "$OUT"/.target/release/*; do
  [ -f "$f" ] && [ -x "$f" ] || continue
  case "$f" in *.d|*.so|*.rlib|*.a) continue;; esac
  cp -f "$f" "$OUT/"; sha256sum "$OUT/$(basename "$f")" | sed "s#$OUT/##" >> "$OUT/BUILD_INFO"
done
[ "${KEEP_TARGET:-0}" = 1 ] || rm -rf "$OUT/.target"
cat "$OUT/BUILD_INFO"
