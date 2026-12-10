#!/usr/bin/env bash
# Install the FEM sidecar LaunchAgent (dev.fem.sidecar).
#
# Renders packaging/launchd/dev.fem.sidecar.plist.in with the resolved
# configuration, writes ~/Library/LaunchAgents/dev.fem.sidecar.plist and loads
# it with launchctl. Idempotent: re-running it refreshes the plist and restarts
# the agent with the new configuration.
#
#   install-sidecar-daemon.sh            install and load
#   install-sidecar-daemon.sh --dry-run  validate and print, change nothing
#   install-sidecar-daemon.sh --print    print the rendered plist only
#   install-sidecar-daemon.sh --no-load  write the plist without loading it
#
# See docs/sidecar-daemon.md.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/sidecar-config.sh
. "$script_dir/lib/sidecar-config.sh"

usage() {
  cat <<'EOF'
usage: install-sidecar-daemon.sh [--dry-run|--print|--no-load] [--help]

Installs ~/Library/LaunchAgents/dev.fem.sidecar.plist and loads it.

  --dry-run   validate the plist and print what would change, without writing
              or calling launchctl (the plist goes to stdout)
  --print     print the rendered plist to stdout
  --no-load   write the plist but do not load it with launchctl

Configuration comes from the environment or ~/.config/fem/sidecar.conf; see
docs/sidecar-daemon.md.
EOF
}

dry_run=false
print_only=false
no_load=false
for arg in "$@"; do
  case "$arg" in
    --dry-run) dry_run=true ;;
    --print) print_only=true ;;
    --no-load) no_load=true ;;
    -h|--help) usage; exit 0 ;;
    *)
      echo "error: unknown option '$arg'" >&2
      usage >&2
      exit 2
      ;;
  esac
done

# PATH for the launchd job: docker is not on launchd's default PATH.
launchd_path() {
  local docker_dir="" path="/usr/local/bin:/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin"
  if command -v docker >/dev/null 2>&1; then
    docker_dir="$(dirname "$(command -v docker)")"
    case ":$path:" in
      *":$docker_dir:"*) ;;
      *) path="$docker_dir:$path" ;;
    esac
  fi
  printf '%s' "$path"
}

render_plist() {
  local template="$1" content label script repo studies image poll context container binary log home path
  content="$(cat "$template")"

  label="$(sidecar_xml_escape "$SIDECAR_LABEL")"
  script="$(sidecar_xml_escape "$SIDECAR_SCRIPT")"
  repo="$(sidecar_xml_escape "$SIDECAR_REPO")"
  studies="$(sidecar_xml_escape "$SIDECAR_STUDIES_DIR")"
  image="$(sidecar_xml_escape "$SIDECAR_IMAGE")"
  poll="$(sidecar_xml_escape "$SIDECAR_POLL_MS")"
  context="$(sidecar_xml_escape "$SIDECAR_DOCKER_CONTEXT")"
  container="$(sidecar_xml_escape "$SIDECAR_CONTAINER")"
  binary="$(sidecar_xml_escape "$SIDECAR_BINARY")"
  log="$(sidecar_xml_escape "$SIDECAR_LOG_FILE")"
  home="$(sidecar_xml_escape "$HOME")"
  path="$(sidecar_xml_escape "$(launchd_path)")"

  content="${content//@LABEL@/$label}"
  content="${content//@SCRIPT@/$script}"
  content="${content//@REPO@/$repo}"
  content="${content//@STUDIES_DIR@/$studies}"
  content="${content//@IMAGE@/$image}"
  content="${content//@POLL_MS@/$poll}"
  content="${content//@DOCKER_CONTEXT@/$context}"
  content="${content//@CONTAINER@/$container}"
  content="${content//@BINARY@/$binary}"
  content="${content//@LOG_FILE@/$log}"
  content="${content//@HOME@/$home}"
  content="${content//@PATH@/$path}"
  printf '%s' "$content"
}

# Load the agent, or restart it when it is already loaded.
install_agent() {
  local domain="gui/$(id -u)"
  if sidecar_agent_loaded; then
    echo "launchd: $SIDECAR_LABEL already loaded, restarting it"
    if launchctl kickstart -k "$domain/$SIDECAR_LABEL"; then
      return 0
    fi
    echo "warning: kickstart failed, reloading the agent" >&2
    launchctl bootout "$domain/$SIDECAR_LABEL" >/dev/null 2>&1 || true
  fi
  if launchctl bootstrap "$domain" "$SIDECAR_PLIST" >/dev/null 2>&1; then
    echo "launchd: bootstrapped $SIDECAR_LABEL"
  elif launchctl load -w "$SIDECAR_PLIST" >/dev/null 2>&1; then
    echo "launchd: loaded $SIDECAR_LABEL (legacy syntax)"
  else
    echo "error: cannot load $SIDECAR_LABEL" >&2
    echo "hint: run 'launchctl bootstrap $domain $SIDECAR_PLIST' by hand to see the error" >&2
    return 1
  fi
}

sidecar_config_init
sidecar_validate_config

repo_root="$(cd "$script_dir/.." && pwd)"
template="$repo_root/packaging/launchd/dev.fem.sidecar.plist.in"
if [[ ! -f "$template" ]]; then
  echo "error: plist template not found: $template" >&2
  exit 1
fi

plist="$(render_plist "$template")"

# Validate the rendered plist before it can reach LaunchAgents.
tmp="$(mktemp "${TMPDIR:-/tmp}/fem-sidecar-plist.XXXXXX")"
trap 'rm -f "$tmp"' EXIT
printf '%s' "$plist" >"$tmp"
if command -v plutil >/dev/null 2>&1; then
  if ! plutil -lint "$tmp" >/dev/null; then
    echo "error: rendered plist is not valid:" >&2
    plutil -lint "$tmp" >&2 || true
    exit 1
  fi
fi

if [[ "$print_only" == true ]]; then
  printf '%s' "$plist"
  exit 0
fi

if [[ "$dry_run" == true ]]; then
  echo "[dry-run] plist is valid" >&2
  echo "[dry-run] would write $SIDECAR_PLIST" >&2
  echo "[dry-run] would run: launchctl bootstrap gui/$(id -u) $SIDECAR_PLIST" >&2
  echo "[dry-run] (or: launchctl kickstart -k gui/$(id -u)/$SIDECAR_LABEL when already loaded)" >&2
  printf '%s' "$plist"
  exit 0
fi

mkdir -p "$SIDECAR_LAUNCH_AGENTS_DIR" "$(dirname "$SIDECAR_LOG_FILE")"

if [[ -f "$SIDECAR_PLIST" ]] && printf '%s' "$plist" | cmp -s - "$SIDECAR_PLIST"; then
  echo "install: $SIDECAR_PLIST is up to date"
else
  tmp_plist="$(mktemp "$SIDECAR_LAUNCH_AGENTS_DIR/.dev.fem.sidecar.XXXXXX")"
  printf '%s' "$plist" >"$tmp_plist"
  if ! plutil -lint "$tmp_plist" >/dev/null; then
    rm -f "$tmp_plist"
    echo "error: $SIDECAR_PLIST was not written (invalid plist)" >&2
    exit 1
  fi
  mv "$tmp_plist" "$SIDECAR_PLIST"
  echo "install: wrote $SIDECAR_PLIST"
fi

rm -f "$SIDECAR_STOP_MARKER"
if [[ "$no_load" == true ]]; then
  echo "install: plist written; not loading it (--no-load)"
else
  install_agent
fi
echo "install: done; logs: $SIDECAR_LOG_FILE"
