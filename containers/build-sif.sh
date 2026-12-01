#!/usr/bin/env bash
set -euo pipefail

case "${1:-apptainer}" in
    apptainer|singularity) runtime=${1:-apptainer} ;;
    *) printf 'Usage: %s [apptainer|singularity]\n' "$0" >&2; exit 2 ;;
esac
if (( $# > 1 )); then
    printf 'Usage: %s [apptainer|singularity]\n' "$0" >&2
    exit 2
fi

container_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
for tool in docker "$runtime"; do
    command -v "$tool" >/dev/null || { printf 'Required command not found: %s\n' "$tool" >&2; exit 1; }
done

targets=(reconaming-core reconaming-gene-tree reconaming-generax reconaming-species-tree)
images=(reconaming-core:6.2 reconaming-gene-tree:0.1.0 reconaming-generax:2.0.4 reconaming-species-tree:dev)
for i in "${!images[@]}"; do
    docker image inspect "${images[i]}" >/dev/null || {
        printf 'Cannot access local Docker image: %s\n' "${images[i]}" >&2
        exit 1
    }
    target="$container_dir/${targets[i]}.sif"
    if [[ -e "$target" || -L "$target" ]]; then
        printf 'Move or remove the existing SIF before building: %s\n' "$target" >&2
        exit 1
    fi
done

tmp=$(mktemp -d "$container_dir/.build-sif.XXXXXXXX")
trap 'rm -rf -- "$tmp"' EXIT
for i in "${!images[@]}"; do
    "$runtime" build "$tmp/${targets[i]}.sif" "docker-daemon:${images[i]}"
    test -s "$tmp/${targets[i]}.sif"
done
for name in "${targets[@]}"; do
    ln -- "$tmp/$name.sif" "$container_dir/$name.sif"
done
printf 'Built four SIF images in %s\n' "$container_dir"
