#!/bin/sh
# Add one commit to the publication branch "github" holding the current files of main, then push it with
#   git push origin github:main
# Only this branch is published: an early commit on main contained participant birth dates (removed later), so main's
# history stays local. The files are checked for identifiers first.
set -e
cd "$(git rev-parse --show-toplevel)"
python3 tools/check_sensitive.py --tracked
msg=${1:-"Sync with main $(git rev-parse --short main)"}
c=$(git commit-tree "$(git rev-parse main^{tree})" -p github -m "$msg")
git update-ref refs/heads/github "$c"
git log --oneline -1 github
