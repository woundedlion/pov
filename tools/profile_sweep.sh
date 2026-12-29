#!/bin/bash
# profile_sweep.sh <full-1|full-2|g1_ship..g6_ship|check>
# full-1 and full-2 each capture one part of the playlist in a single run.
# Each g*_ship invocation checks the combined group roster against the playlist,
# then captures its effects sequentially and reports failures at the end.
# check runs the roster check alone (no board).
# Env knobs:
#   HS_SWEEP_FIRST=<Effect>  first effect of full-1 (default: Knotwork).
#   HS_SWEEP_SPLIT=<Effect>  first effect of full-2 (default: IslamicStars).
#   HS_PROFILE_TREE=<dir>    checkout whose playlist and captures are used.
set -uo pipefail
# shellcheck source=tools/find_python.sh
. "$(dirname "$0")/find_python.sh"
P="$(dirname "$0")/profile_one.sh"
PLAYLIST_DEF="${HS_PROFILE_TREE:-$(dirname "$0")/..}/targets/Phantasm/phantasm_playlist.def"
FAILED=()
GROUP=${1:-}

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
  local playlist swept missing extra
  if ! playlist="$(playlist_roster | cut -d ' ' -f1 | sort)" || ! swept="$(swept_roster | sort)"; then
    echo "profile_sweep: cannot read and sort the effect rosters" >&2
    return 1
  fi
  if [ -z "$playlist" ]; then
    echo "profile_sweep: parsed no show rows from $PLAYLIST_DEF — the roster scan broke" >&2
    return 1
  fi
  if ! missing="$(comm -23 <(printf '%s\n' "$playlist") <(printf '%s\n' "$swept"))" ||
      ! extra="$(comm -13 <(printf '%s\n' "$playlist") <(printf '%s\n' "$swept"))"; then
    echo "profile_sweep: cannot compare the effect rosters" >&2
    return 1
  fi
  if [ -n "$missing" ] || [ -n "$extra" ]; then
    [ -n "$missing" ] && echo "profile_sweep: shown by the playlist but in no group: $missing" >&2
    [ -n "$extra" ] && echo "profile_sweep: swept but not shown by the playlist: $extra" >&2
    echo "profile_sweep: add 'run <Effect>' to a group in tools/profile_sweep.sh," >&2
    echo "or drop it if the playlist no longer carries it." >&2
    return 1
  fi
  echo "profile_sweep: $(printf '%s\n' "$playlist" | wc -l | tr -d ' ') effect(s) match the playlist"
}

run() {
  local effect=$1 status=0
  if [ "${HS_PROFILE_ROSTER_DUMP:-0}" = 1 ]; then
    printf '%s\n' "$effect"
    return 0
  fi
  bash "$P" "$effect" || status=$?
  if [[ $status == 130 || $status == 143 ]]; then
    exit "$status"
  fi
  if [[ $status != 0 ]]; then
    echo ">>> FAILED: $effect — continuing with the rest of the group" >&2
    FAILED+=("$effect")
  fi
}

if [ "${HS_PROFILE_ROSTER_DUMP:-0}" != 1 ]; then
  if [[ $GROUP == g*_ship && -n ${HS_PROFILE_OUT:-} ]]; then
    echo "profile_sweep: unset HS_PROFILE_OUT for $GROUP and use HS_PROFILE_LABEL for per-effect logs." >&2
    exit 2
  fi
  check_roster || exit 1
fi

case "$GROUP" in
check)
  exit 0
  ;;
g1_ship)
  run NeuralStorm
  run Galaxies
  run BZReactionDiffusion
  run Fishbowl
  run DisplacementField
  run GnomonicStars
  run GSReactionDiffusion
  ;;
g2_ship)
  run HopfFibration
  run MobiusGrid
  run PetalFlow
  run Raymarch
  run RingSpin
  run ForkFest
  ;;
g3_ship)
  run ShapeShifter
  run MindSplatter
  run HankinSolids
  run SphericalHarmonics
  ;;
g4_ship)
  run Comets
  run MeshFeedback
  run IslamicStars
  run DreamBalls
  ;;
g5_ship)
  run AlienBrain
  run AlienOcean
  run AlienCore
  run GridSpace
  run GridWorms
  run Millefiori
  run HyperLattice
  run ChromaticLichen
  run CurlFlow
  run MermaidSkin
  run AshCloud
  run Involution
  run LiquidWindows
  run GridWarp
  run Iridescence
  run RiverStones
  run Filigree
  run Knotwork
  ;;
g6_ship)
  run KaleidoscopeHexOil
  run KaleidoscopeSmooth
  run KaleidoscopeHexBright
  run KaleidoscopeFlowers
  run CosmicEyeball
  run JewelMelt
  run KaleidoscopeMelt
  ;;
esac
if [ ${#FAILED[@]} -gt 0 ]; then
  echo "GROUP $GROUP INCOMPLETE — ${#FAILED[@]} failed: ${FAILED[*]}"
  exit 1
fi
[ "${HS_PROFILE_ROSTER_DUMP:-0}" = 1 ] || echo "GROUP $GROUP DONE"
