#!/usr/bin/env bash
# Build navier-stokes.rakshak.dev: copy site/ to site-dist/ and write version.json.
# Used by Cloudflare Workers Builds. The solver itself is not built here.
set -euo pipefail
cd "$(dirname "$0")/.."
rm -rf site-dist && cp -R site site-dist
node scripts/write-version.mjs site-dist
