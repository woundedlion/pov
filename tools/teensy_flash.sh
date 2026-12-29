#!/bin/bash
# Source after device_lock.sh; flash the board claimed by hs_device_acquire.
# Env knobs:
#   HS_UPLOAD_BACKEND=auto|headless|vendor selects the upload backend. Auto
#     checks for tycmd in the pinned install or on PATH and uses the vendor
#     loader only if tycmd is absent. Verification failure stops the upload.
#   HS_TYCMD=<path> selects the headless executable and forces the headless
#     backend in auto mode.
# Install the pinned headless uploader with python tools/setup_teensy_uploader.py.

_HS_FLASH_HELPER="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/teensy_upload.py"

# hs_teensy_flash <image-dir>: uploads <image-dir>/firmware.hex.
hs_teensy_flash() {
  local image=$1
  [ -n "${_HS_TOKEN:-}" ] || { echo "flash requires a device lock" >&2; return 1; }
  [ -n "${HS_TEENSY_PORT:-}" ] ||
    { echo "device lock did not pin a Teensy port" >&2; return 1; }
  [ -n "${_HS_LOCK_DIR:-}" ] ||
    { echo "device lock directory is missing" >&2; return 1; }
  _hs_resolve_python || return 2
  local -a claim=(--port "$HS_TEENSY_PORT"
    --lock-dir "$(hs_native_path "$_HS_LOCK_DIR")" --lock-token "$_HS_TOKEN")
  local backend=${HS_UPLOAD_BACKEND:-auto} resolved resolve_status
  case "$backend" in
    auto)
      if [ -n "${HS_TYCMD:-}" ]; then
        backend=headless
      else
        if resolved=$("$_HS_LOCK_PYTHON" "$_HS_FLASH_HELPER" --resolve 2>&1); then
          backend=headless
        else
          resolve_status=$?
          if [ "$resolve_status" -eq 2 ]; then
            backend=vendor
          else
            printf '%s\n' "$resolved" >&2
            return "$resolve_status"
          fi
        fi
      fi
      ;;
    headless|vendor) ;;
    *) echo "unknown HS_UPLOAD_BACKEND=$backend" >&2; return 1;;
  esac
  if [ "$backend" = headless ]; then
    "$_HS_LOCK_PYTHON" "$_HS_FLASH_HELPER" \
      "${claim[@]}" --absent-seconds "$(hs_device_absent_budget)" \
      "$(hs_native_path "$image/firmware.hex")"
    return $?
  fi
  local teensy_tools
  teensy_tools=$(hs_teensy_tools) || return 2
  if [ ! -x "$teensy_tools/teensy_ports.exe" ] ||
     [ ! -x "$teensy_tools/teensy_post_compile.exe" ]; then
    echo "Teensy vendor upload tools are missing from $teensy_tools" >&2
    return 2
  fi
  local line listing loc label waited=0 budget interval
  budget=$(hs_device_absent_budget)
  while :; do
    "$_HS_LOCK_PYTHON" "$_HS_FLASH_HELPER" --verify-claim "${claim[@]}" || return $?
    if ! listing=$("$teensy_tools/teensy_ports.exe" -L); then
      echo "teensy_ports.exe failed to list attached devices" >&2
      return 2
    fi
    if ! line=$(awk -v port="$HS_TEENSY_PORT" '$2 == port {print; ++count} END {exit count > 1}' \
      <<<"${listing//$'\r'/}"); then
      echo "teensy_ports.exe listed $HS_TEENSY_PORT more than once" >&2
      return 2
    fi
    [ -z "$line" ] || break
    [ "$waited" -lt "$budget" ] || { echo "no Teensy at $HS_TEENSY_PORT" >&2; return 1; }
    [ "$waited" -ne 0 ] ||
      echo "device: $HS_TEENSY_PORT is off the port list; waiting up to ${budget}s" >&2
    interval=$((budget - waited))
    [ "$interval" -le 5 ] || interval=5
    sleep "$interval"
    waited=$((waited + interval))
  done
  loc=$(echo "$line" | awk '{print $1}')
  label=$(echo "$line" | awk '{print $2" "$3" "$4}')
  "$_HS_LOCK_PYTHON" "$_HS_FLASH_HELPER" --verify-claim "${claim[@]}" || return $?
  "$teensy_tools/teensy_post_compile.exe" -file=firmware \
    -path="$(cygpath -aw "$image")" \
    -tools="$(cygpath -w "$teensy_tools")" -board=TEENSY40 -reboot \
    "-port=$loc" "-portlabel=$label" -portprotocol=Teensy
}
