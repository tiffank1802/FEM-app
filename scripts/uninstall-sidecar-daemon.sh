#!/usr/bin/env bash
# Uninstall the FEM sidecar LaunchAgent (dev.fem.sidecar).
#
# Boots the agent out, removes ~/Library/LaunchAgents/dev.fem.sidecar.plist and
# stops the sidecar container. Idempotent: a second run reports that nothing is
# installed and exits 0.
#
#   uninstall-sidecar-daemon.sh                  uninstall everything
#   uninstall-sidecar-daemon.sh --keep-container keep the container running
#   uninstall-sidecar-daemon.sh --dry-run        print, change nothing
#
# See docs/sidecar-daemon.md.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/sidecar-config.sh
. "$script_dir/lib/sidecar-config.sh"

usage() {
  cat <<'EOF'
usage: uninstall-sidecar-daemon.sh [--dry-run] [--keep-container] [--help]

Boots out dev.fem.sidecar, removes its plist and stops the sidecar container.

  --keep-container  leave the fem-sidecar container running
  --dry-run         print what would be done, without changing anything
EOF
}

dry_run=false
keep_container=false
for arg in "$@"; do
  case "$arg" in
    --dry-run) dry_run=true ;;
    --keep-container) keep_container=true ;;
    -h|--help) usage; exit 0 ;;
    *)
      echo "error: unknown option '$arg'" >&2
      usage >&2
      exit 2
      ;;
  esac
done

sidecar_config_init

if [[ "$dry_run" == true ]]; then
  echo "[dry-run] would run: launchctl bootout gui/$(id -u)/$SIDECAR_LABEL"
  echo "[dry-run] would remove: $SIDECAR_PLIST"
  if [[ "$keep_container" == false ]]; then
    echo "[dry-run] would run: $SIDECAR_SCRIPT stop"
  fi
  exit 0
fi

removed=false
if sidecar_agent_loaded; then
  sidecar_bootout_agent || true
  removed=true
elif [[ -f "$SIDECAR_PLIST" ]]; then
  echo "uninstall: $SIDECAR_LABEL is installed but not loaded"
fi

if [[ -f "$SIDECAR_PLIST" ]]; then
  rm -f "$SIDECAR_PLIST"
  echo "uninstall: removed $SIDECAR_PLIST"
  removed=true
fi

if [[ "$removed" == false ]]; then
  echo "uninstall: $SIDECAR_LABEL is not installed"
fi

if [[ "$keep_container" == false ]]; then
  "$SIDECAR_SCRIPT" stop || echo "warning: could not stop the sidecar container" >&2
fi
