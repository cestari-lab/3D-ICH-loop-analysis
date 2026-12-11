#!/usr/bin/env bash
# upload.sh - push the scripts in this folder to a GitHub repository.
# Usage: ./upload.sh <github-repo-url> ["commit message"]
# Example: ./upload.sh https://github.com/yourname/my-scripts.git "Add backup script"

set -e

REPO_URL="$1"
MESSAGE="${2:-Update scripts $(date '+%Y-%m-%d %H:%M')}"
BRANCH="main"

if [ -z "$REPO_URL" ]; then
  echo "Usage: ./upload.sh <github-repo-url> [\"commit message\"]"
  exit 1
fi

if ! command -v git >/dev/null 2>&1; then
  echo "Error: git is not installed. Install it from https://git-scm.com"
  exit 1
fi

# 1. Turn this folder into a git repo the first time
if [ ! -d .git ]; then
  echo "Creating a new git repository..."
  git init
  git checkout -b "$BRANCH"
fi

# 2. Point it at your GitHub repo
if git remote get-url origin >/dev/null 2>&1; then
  git remote set-url origin "$REPO_URL"
else
  git remote add origin "$REPO_URL"
fi

# 3. Stage and commit everything that changed
git add -A
if git diff --cached --quiet; then
  echo "Nothing new to commit."
else
  git commit -m "$MESSAGE"
fi

# 4. Push to GitHub
echo "Uploading to $REPO_URL ..."
git push -u origin "$BRANCH"

echo "Done! Your scripts are on GitHub."
