#!/bin/sh
# Activate the repository's Git hooks (pre-commit safety check). Run once per clone.
set -e
cd "$(dirname "$0")/.."
git config core.hooksPath .githooks
chmod +x .githooks/pre-commit tools/check_sensitive.py
echo "Hooks active: $(git config core.hooksPath)"
