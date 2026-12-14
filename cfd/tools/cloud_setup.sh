#!/usr/bin/env bash
# Set up a fresh Blob cloud computer (Ubuntu VM) for DentiFlow runs. Idempotent.
#   bash cloud_setup.sh [BRANCH] [DEST]
# Clones the public repo at BRANCH (default blob/steps-1-2-2026-12-14) into DEST (default
# /workspace/dentiflow), installs Docker + OpenFOAM v2406 image, CalculiX, gmsh and a Python venv
# at DEST/.venv. Prints SETUP_OK at the end. apt runs with NEEDRESTART_SUSPEND=1 so Ubuntu's
# needrestart does not restart Blob's own services mid-setup.
set -euo pipefail
BRANCH=${1:-blob/steps-1-2-2026-12-14}
DEST=${2:-/workspace/dentiflow}
REPO=https://github.com/adityatummala5/sanhita-s-science-fair-project.git
export DEBIAN_FRONTEND=noninteractive NEEDRESTART_SUSPEND=1 NEEDRESTART_MODE=l

python3 -c "import email.feedparser" || { echo "BROKEN_SYSTEM_PYTHON"; exit 3; }

sudo -E apt-get update -qq
sudo -E apt-get install -y -qq python3-venv python3-pip libgl1 libxrender1 xvfb git \
  calculix-ccx libglu1-mesa libxcursor1 libxinerama1 libxft2 >/dev/null
command -v docker >/dev/null || sudo -E apt-get install -y -qq docker.io >/dev/null
sudo systemctl enable --now docker >/dev/null 2>&1 || sudo service docker start || true
sudo usermod -aG docker "$(whoami)" || true
sudo chmod 666 /var/run/docker.sock || true

if [ ! -d "$DEST/.git" ]; then
  for i in 1 2 3 4 5; do
    git clone -q --depth 50 --branch "$BRANCH" "$REPO" "$DEST" && break
    echo "clone failed, retry $i"; rm -rf "$DEST"; sleep 10
  done
else
  git -C "$DEST" fetch -q origin "$BRANCH" && git -C "$DEST" checkout -qf FETCH_HEAD
fi
[ -d "$DEST/.git" ] || { echo "CLONE_FAILED"; exit 4; }

docker pull -q opencfd/openfoam-default:2406 >/dev/null &
PULL=$!
python3 -m venv "$DEST/.venv"
"$DEST/.venv/bin/pip" install -q --upgrade pip
"$DEST/.venv/bin/pip" install -q -r "$DEST/cfd/requirements.txt" gmsh
wait "$PULL"
ccx -v 2>/dev/null | head -1 || true
echo "SETUP_OK $(git -C "$DEST" rev-parse --short HEAD) nproc=$(nproc)"
