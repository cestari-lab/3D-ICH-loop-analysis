# upload.ps1 - push the scripts in this folder to a GitHub repository (Windows).
# Usage:   .\upload.ps1 <github-repo-url> ["commit message"]
# Example: .\upload.ps1 https://github.com/yourname/my-scripts.git "Add backup script"

param(
    [Parameter(Mandatory = $true)][string]$RepoUrl,
    [string]$Message = "Update scripts $(Get-Date -Format 'yyyy-MM-dd HH:mm')"
)

$ErrorActionPreference = "Stop"
$Branch = "main"

if (-not (Get-Command git -ErrorAction SilentlyContinue)) {
    Write-Host "Error: git is not installed. Install it from https://git-scm.com"
    exit 1
}

# 1. Turn this folder into a git repo the first time
if (-not (Test-Path ".git")) {
    Write-Host "Creating a new git repository..."
    git init
    git checkout -b $Branch
}

# 2. Point it at your GitHub repo
git remote get-url origin 2>$null | Out-Null
if ($LASTEXITCODE -eq 0) {
    git remote set-url origin $RepoUrl
} else {
    git remote add origin $RepoUrl
}

# 3. Stage and commit everything that changed
git add -A
git diff --cached --quiet
if ($LASTEXITCODE -eq 0) {
    Write-Host "Nothing new to commit."
} else {
    git commit -m $Message
}

# 4. Push to GitHub
Write-Host "Uploading to $RepoUrl ..."
git push -u origin $Branch

Write-Host "Done! Your scripts are on GitHub."
