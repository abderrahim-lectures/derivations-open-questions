#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
ROOT="$PWD"
BUILD="$ROOT/.scratch/bd29-build"
mkdir -p "$BUILD/BresarDerivations"
lean -R "$ROOT/lean" -o "$BUILD/BresarDerivations/Basic.olean" "$ROOT/lean/BresarDerivations/Basic.lean"
lean -R "$ROOT/lean" -o "$BUILD/LieDerivations.olean" "$ROOT/lean/LieDerivations.lean"
lean -R "$ROOT/lean" -o "$BUILD/DerInnder.olean" "$ROOT/lean/DerInnder.lean"
LEAN_PATH="$BUILD:$LEAN_PATH" lean -j 1 -M 8000 -R "$ROOT/lean" "$ROOT/lean/BresarDerivations/BD29.lean"
