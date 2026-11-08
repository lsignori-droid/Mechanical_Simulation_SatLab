#!/bin/bash
# Double-click in Finder to run the gravity-boom simulator (ggsim). The first run sets up a private
# Python environment in .venv (a few minutes, needs internet); later runs start straight away.
cd "$(dirname "$0")" || exit 1
REPO="$(pwd)"

pause() { echo; read -r -p "Press Return to go back to the menu " _; }

# ---- find Python 3.10 or newer ----
PY=""
for c in python3.13 python3.12 python3.11 python3.10 python3 /usr/local/bin/python3 /opt/homebrew/bin/python3; do
  if command -v "$c" >/dev/null 2>&1 && "$c" -c 'import sys; sys.exit(0 if sys.version_info >= (3, 10) else 1)' 2>/dev/null; then
    PY="$c"; break
  fi
done
if [ -z "$PY" ]; then
  echo "ggsim needs Python 3.10 or newer, and this Mac does not have it."
  echo "Install it from https://www.python.org/downloads/macos/ (the macOS installer), then double-click this file again."
  read -r -p "Press Return to close " _; exit 1
fi

# ---- one-time setup (redone automatically when pyproject.toml changes) ----
STAMP=".venv/.ggsim-setup-$(shasum pyproject.toml | cut -c1-12)"
if [ ! -f "$STAMP" ]; then
  echo "Setting up ggsim with $("$PY" --version) (first run only, a few minutes)..."
  "$PY" -m venv .venv || { echo "Could not create .venv"; read -r -p "Press Return to close " _; exit 1; }
  # shellcheck disable=SC1091
  source .venv/bin/activate
  python -m pip install --quiet --upgrade pip
  if python -m pip install --quiet -e ".[notebook,dev]" ppigrf; then
    rm -f .venv/.ggsim-setup-*; touch "$STAMP"; echo "Setup done."
  else
    echo "Setup failed (see the messages above). Check the internet connection and try again."
    read -r -p "Press Return to close " _; exit 1
  fi
else
  # shellcheck disable=SC1091
  source .venv/bin/activate
fi

while true; do
  clear
  echo "ggsim: gravity-gradient boom simulator   (repo: $REPO)"
  echo
  echo "  1  Open the interactive dashboard in the browser"
  echo "  2  Simulate the current design (config/side_pocket.yaml, 8 orbits, about 20 s)"
  echo "  3  Spring force to deploy the pantograph (constant-force spring)"
  echo "  4  Disturbance budget (worst-case torques and the tilt each causes)"
  echo "  5  Open the quick-look notebook (Jupyter)"
  echo "  6  Run the test suite"
  echo "  7  Open the Deployment Lab (spring, friction and latch simulator for the pantograph)"
  echo "  8  Monte Carlo reliability of the prototype (59 runs, residual dipole 0.001-0.1 A m^2, about 10 min)"
  echo "  q  Quit"
  echo
  read -r -p "Choose: " choice
  case "$choice" in
    1) open "dashboard/pantograph-boom-simulator.html" ;;
    2) echo; ggsim run config/side_pocket.yaml --out runs/side_pocket && open runs/side_pocket/attitude.png; pause ;;
    3) echo
       read -r -p "Friction felt at the sliding pin, N (Return = 0, ideal orbit): " fr; fr=${fr:-0}
       read -r -p "Load on the top section along the boom, N (Return = 0 in orbit; 6.25 = vertical 1 g test): " tl; tl=${tl:-0}
       echo; python studies/spring_deploy.py --fric "$fr" --tip-load "$tl" --plot && open studies/figures/spring_deploy.png; pause ;;
    4) echo; ggsim budget config/side_pocket.yaml; pause ;;
    5) echo "Jupyter opens in the browser. Close this window (or press Ctrl-C) to stop it."; jupyter lab notebooks/boom_sim.ipynb ;;
    6) echo; python -m pytest -q; pause ;;
    7) open "deploy_lab/Deployment Lab.html" ;;
    8) echo; python studies/reliability_mc.py config/prototype_assembly1.yaml --runs 59 --dipole 0.001 0.1; pause ;;
    q|Q) exit 0 ;;
    *) ;;
  esac
done
