#!/bin/bash
# profile_sweep.sh <full-1|full-2|g1_ship..g6_ship|check>
# Phantasm-playlist profiling sweep: one group of sequential profile_one.sh
# calls per invocation. A failed capture is recorded, the group carries on, and
# the run exits non-zero listing the failures. The groups' union is checked
# against the playlist's show rows first; `check` runs only that (no board).
set -uo pipefail
# shellcheck source=tools/find_python.sh
. "$(dirname "$0")/find_python.sh"
P="$(dirname "$0")/profile_one.sh"
PLAYLIST_DEF="${HS_PROFILE_TREE:-$(dirname "$0")/..}/targets/Phantasm/phantasm_playlist.def"
FAILED=()
GROUP=${1:-}
CAPTURE_BOOT_MARGIN_S=2
SHOW_FRAMES_PER_S=16

case "$GROUP" in
check|full-1|full-2|g[1-6]_ship) ;;
*)
  [ -z "$GROUP" ] || printf 'profile_sweep: unknown group %s\n' "$GROUP" >&2
  echo "usage: profile_sweep.sh <full-1|full-2|g1_ship..g6_ship|check>" >&2
  exit 1
  ;;
esac

playlist_roster() {
  local python
  if ! python="$(hs_find_python)"; then
    echo "profile_sweep: no working Python found (set HS_PYTHON)" >&2
    return 1
  fi
  "$python" "$(dirname "$0")/cpp_roster.py" "$PLAYLIST_DEF"
}

if [[ $GROUP == full-1 || $GROUP == full-2 ]]; then
  roster=$(playlist_roster) || exit 1
  first=${HS_SWEEP_FIRST:-Knotwork}
  second=${HS_SWEEP_SPLIT:-IslamicStars}
  first_index=$(awk -v name="$first" '$1 == name { print NR - 1 }' <<< "$roster")
  second_index=$(awk -v name="$second" '$1 == name { print NR - 1 }' <<< "$roster")
  total=$(wc -l <<< "$roster")
  if [[ -z $first_index || -z $second_index || $first_index == "$second_index" ]]; then
    echo 'The sweep requires two distinct shipping playlist entries.' >&2
    exit 2
  fi
  first_count=$(((second_index - first_index + total) % total))
  if [[ $GROUP == full-1 ]]; then
    exec bash "$P" --slots "$first_count" "$first"
  fi
  exec bash "$P" --slots "$((total - first_count))" "$second"
fi

# Enumerate the reachable groups without flashing a board.
swept_roster() {
  local group
  for group in g{1..6}_ship; do
    HS_PROFILE_ROSTER_DUMP=1 bash "$0" "$group" || return 1
  done
}

check_roster() {
  local playlist swept shown_names swept_names missing extra effect minimum seconds
  if ! playlist="$(playlist_roster | sort -k1,1)" || ! swept="$(swept_roster | sort -k1,1)"; then
    echo "profile_sweep: cannot read and sort the effect rosters" >&2
    return 1
  fi
  if [ -z "$playlist" ]; then
    echo "profile_sweep: parsed no show rows from $PLAYLIST_DEF — the roster scan broke" >&2
    return 1
  fi
  if ! shown_names="$(cut -d ' ' -f1 <<< "$playlist")" ||
      ! swept_names="$(cut -d ' ' -f1 <<< "$swept")" ||
      ! missing="$(comm -23 <(printf '%s\n' "$shown_names") <(printf '%s\n' "$swept_names"))" ||
      ! extra="$(comm -13 <(printf '%s\n' "$shown_names") <(printf '%s\n' "$swept_names"))"; then
    echo "profile_sweep: cannot compare the effect rosters" >&2
    return 1
  fi
  if [ -n "$missing" ] || [ -n "$extra" ]; then
    [ -n "$missing" ] && echo "profile_sweep: shown by the playlist but in no group: $missing" >&2
    [ -n "$extra" ] && echo "profile_sweep: swept but not shown by the playlist: $extra" >&2
    echo "profile_sweep: add the effect to a group below (with its duration and window)," >&2
    echo "or drop it if the playlist no longer carries it." >&2
    return 1
  fi
  while read -r effect minimum; do
    read -r _ seconds <&3 || return 1
    if [ -n "$minimum" ] && ! [ "$seconds" -ge "$minimum" ]; then
      echo "profile_sweep: $effect covers $seconds seconds but the playlist requires $minimum" >&2
      return 1
    fi
  done <<< "$playlist" 3<<< "$swept"
  echo "profile_sweep: $(printf '%s\n' "$playlist" | wc -l | tr -d ' ') effect(s) match the playlist"
}

# run <Effect> <env> <seconds> <window> [extra flags]
run() {
  if [ "${HS_PROFILE_ROSTER_DUMP:-0}" = 1 ]; then
    printf '%s %s\n' "$1" "$3"
    return 0
  fi
  local effect=$1 env=$2 seconds=$3 window=$4
  shift 4
  local duration=$((seconds + CAPTURE_BOOT_MARGIN_S + (window + SHOW_FRAMES_PER_S - 1) / SHOW_FRAMES_PER_S))
  if ! bash "$P" "$effect" "$env" "$duration" "$window" "$@"; then
    echo ">>> FAILED: $effect [$env] — continuing with the rest of the group" >&2
    FAILED+=("$effect/$env")
  fi
}

# Before any capture, so a roster divergence fails fast.
if [ "${HS_PROFILE_ROSTER_DUMP:-0}" != 1 ]; then
  check_roster || exit 1
fi

case "$GROUP" in
check)
  exit 0
  ;;
g1_ship)
  run NeuralStorm profile 72 16
  run Galaxies profile 60 16
  run BZReactionDiffusion profile 60 32
  run Fishbowl profile 60 32
  run DisplacementField profile 121 32
  run GnomonicStars profile 60 32
  run GSReactionDiffusion profile 60 32
  ;;
g2_ship)
  run HopfFibration profile 60 32
  run MobiusGrid profile 105 16
  run PetalFlow profile 30 32
  run Raymarch profile 30 32
  run RingSpin profile 60 32
  run ForkFest profile 60 16
  ;;
g3_ship)
  run ShapeShifter profile 269 16
  run MindSplatter profile 80 16
  run HankinSolids profile 170 16
  run SphericalHarmonics profile 96 16
  ;;
g4_ship)
  run Comets profile 120 16
  run MeshFeedback profile 181 16
  run IslamicStars profile 306 16
  run DreamBalls profile 200 16
  ;;
g5_ship)
  run AlienBrain profile 240 16
  run AlienOcean profile 30 32
  run AlienCore profile 60 32
  run GridSpace profile 60 32
  run GridWorms profile 60 32
  run Millefiori profile 60 32
  # Budget through the wrap marker at the eased midpoint of a final Fade or Collapse.
  run HyperLattice profile 308 16
  run ChromaticLichen profile 60 32
  run CurlFlow profile 60 32
  run MermaidSkin profile 60 32
  run AshCloud profile 60 32
  run Involution profile 60 32
  run LiquidWindows profile 60 32
  run GridWarp profile 60 32
  run Iridescence profile 60 32
  run RiverStones profile 105 32
  run Filigree profile 80 16
  run Knotwork profile 461 16
  ;;
g6_ship)
  run KaleidoscopeHexOil profile 105 16
  run KaleidoscopeSmooth profile 240 16
  run KaleidoscopeHexBright profile 105 32
  run KaleidoscopeFlowers profile 173 16
  run CosmicEyeball profile 60 32
  run JewelMelt profile 60 32
  run KaleidoscopeMelt profile 60 32
  ;;
esac
if [ ${#FAILED[@]} -gt 0 ]; then
  echo "GROUP $GROUP INCOMPLETE — ${#FAILED[@]} failed: ${FAILED[*]}"
  exit 1
fi
[ "${HS_PROFILE_ROSTER_DUMP:-0}" = 1 ] || echo "GROUP $GROUP DONE"
