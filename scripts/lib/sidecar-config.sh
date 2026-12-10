# shellcheck shell=bash
# Shared configuration for the FEM sidecar daemon scripts.
#
# Precedence, highest first:
#   1. environment variable (FEM_STUDIES_DIR, FEM_REPO, ...)
#   2. config file (default ~/.config/fem/sidecar.conf)
#   3. default (repo = this checkout, studies = ~/Documents/FEM Studies)
#
# The config file holds one key=value per line; blank lines and lines starting
# with # are ignored. Values may be quoted, and ~, $HOME or ${HOME} are expanded
# to the home directory. Nothing else is evaluated (no command substitution).
#
#   studies_dir="$HOME/Documents/FEM Studies"
#   repo=/path/to/fem
#   image=dealii/dealii:latest
#   poll_ms=1000
#   docker_context=colima
#   container=fem-sidecar
#   binary=build-dealii/apps/fem_sidecar
#
# See docs/sidecar-daemon.md.

# Trim leading and trailing whitespace.
sidecar_trim() {
  local value="$1"
  value="${value#"${value%%[![:space:]]*}"}"
  value="${value%"${value##*[![:space:]]}"}"
  printf '%s' "$value"
}

# Escape a value for XML text content (the launchd plist template).
sidecar_xml_escape() {
  local value="$1"
  value="${value//&/&amp;}"
  value="${value//</&lt;}"
  value="${value//>/&gt;}"
  printf '%s' "$value"
}

sidecar_config_load_file() {
  [[ -f "$SIDECAR_CONFIG_FILE" ]] || return 0
  local line key value
  while IFS= read -r line || [[ -n "$line" ]]; do
    line="$(sidecar_trim "$line")"
    case "$line" in
      ''|\#*) continue ;;
    esac
    case "$line" in
      *=*) ;;
      *)
        echo "warning: $SIDECAR_CONFIG_FILE: ignoring '$line' (expected key=value)" >&2
        continue
        ;;
    esac
    key="$(sidecar_trim "${line%%=*}")"
    value="$(sidecar_trim "${line#*=}")"
    case "$value" in
      \"*\") value="${value#\"}"; value="${value%\"}" ;;
      \'*\') value="${value#\'}"; value="${value%\'}" ;;
    esac
    case "$value" in
      '~') value="$HOME" ;;
      '~/'*) value="$HOME/${value#\~/}" ;;
    esac
    # Expand a literal $HOME or ${HOME}: the config file is data, not a shell,
    # so nothing else is evaluated.
    value="${value//\$\{HOME\}/$HOME}"
    value="${value//\$HOME/$HOME}"
    case "$key" in
      studies_dir) SIDECAR_STUDIES_DIR="$value" ;;
      repo) SIDECAR_REPO="$value" ;;
      image) SIDECAR_IMAGE="$value" ;;
      poll_ms) SIDECAR_POLL_MS="$value" ;;
      docker_context) SIDECAR_DOCKER_CONTEXT="$value" ;;
      container) SIDECAR_CONTAINER="$value" ;;
      binary) SIDECAR_BINARY="$value" ;;
      log_file) SIDECAR_LOG_FILE="$value" ;;
      *)
        echo "warning: $SIDECAR_CONFIG_FILE: unknown key '$key'" >&2
        ;;
    esac
  done <"$SIDECAR_CONFIG_FILE"
}

sidecar_config_apply_env() {
  if [[ -n "${FEM_STUDIES_DIR:-}" ]]; then SIDECAR_STUDIES_DIR="$FEM_STUDIES_DIR"; fi
  if [[ -n "${FEM_REPO:-}" ]]; then SIDECAR_REPO="$FEM_REPO"; fi
  if [[ -n "${FEM_DEALII_IMAGE:-}" ]]; then SIDECAR_IMAGE="$FEM_DEALII_IMAGE"; fi
  if [[ -n "${FEM_POLL_MS:-}" ]]; then SIDECAR_POLL_MS="$FEM_POLL_MS"; fi
  if [[ -n "${FEM_DOCKER_CONTEXT:-}" ]]; then SIDECAR_DOCKER_CONTEXT="$FEM_DOCKER_CONTEXT"; fi
  if [[ -n "${FEM_SIDECAR_CONTAINER:-}" ]]; then SIDECAR_CONTAINER="$FEM_SIDECAR_CONTAINER"; fi
  if [[ -n "${FEM_SIDECAR_BINARY:-}" ]]; then SIDECAR_BINARY="$FEM_SIDECAR_BINARY"; fi
  if [[ -n "${FEM_SIDECAR_LOG_FILE:-}" ]]; then SIDECAR_LOG_FILE="$FEM_SIDECAR_LOG_FILE"; fi
  if [[ -n "${FEM_SIDECAR_STATE_DIR:-}" ]]; then SIDECAR_STATE_DIR="$FEM_SIDECAR_STATE_DIR"; fi
}

# Resolve every setting into SIDECAR_* variables.
sidecar_config_init() {
  local repo_root
  repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

  SIDECAR_LABEL="dev.fem.sidecar"
  SIDECAR_REPO="$repo_root"
  SIDECAR_STUDIES_DIR="$HOME/Documents/FEM Studies"
  SIDECAR_IMAGE="dealii/dealii:latest"
  SIDECAR_POLL_MS="1000"
  SIDECAR_DOCKER_CONTEXT="colima"
  SIDECAR_CONTAINER="fem-sidecar"
  SIDECAR_BINARY="build-dealii/apps/fem_sidecar"
  SIDECAR_CONFIG_FILE="${FEM_SIDECAR_CONFIG:-${XDG_CONFIG_HOME:-$HOME/.config}/fem/sidecar.conf}"
  SIDECAR_LOG_FILE="$HOME/Library/Logs/fem-sidecar.log"
  SIDECAR_STATE_DIR="$HOME/Library/Application Support/fem-sidecar"

  sidecar_config_load_file
  sidecar_config_apply_env

  SIDECAR_LAUNCH_AGENTS_DIR="$HOME/Library/LaunchAgents"
  SIDECAR_PLIST="$SIDECAR_LAUNCH_AGENTS_DIR/$SIDECAR_LABEL.plist"
  SIDECAR_STOP_MARKER="$SIDECAR_STATE_DIR/stopped"
  # The daemon script that launchd runs is always the one next to this lib,
  # even when FEM_REPO points the container at another checkout.
  SIDECAR_SCRIPT="$repo_root/scripts/sidecar-daemon.sh"
  SIDECAR_CONTAINER_BINARY="/work/${SIDECAR_BINARY#./}"
}

# Check the values that the docker run command depends on.
sidecar_validate_config() {
  local failed=0
  case "$SIDECAR_POLL_MS" in
    ''|*[!0-9]*)
      echo "error: poll_ms must be a positive integer, got '$SIDECAR_POLL_MS'" >&2
      failed=1
      ;;
    *[1-9]*) ;;
    *)
      echo "error: poll_ms must be greater than 0, got '$SIDECAR_POLL_MS'" >&2
      failed=1
      ;;
  esac
  case "$SIDECAR_BINARY" in
    /*)
      echo "error: binary must be relative to the repo root (it is mounted at /work), got '$SIDECAR_BINARY'" >&2
      failed=1
      ;;
  esac
  if [[ ! -d "$SIDECAR_REPO" ]]; then
    echo "error: repo directory not found: $SIDECAR_REPO" >&2
    failed=1
  fi
  return "$failed"
}

# True when the launchd agent is loaded in the current user session.
sidecar_agent_loaded() {
  command -v launchctl >/dev/null 2>&1 || return 1
  launchctl print "gui/$(id -u)/$SIDECAR_LABEL" >/dev/null 2>&1
}

# Unload the launchd agent, modern syntax first, then the legacy one.
sidecar_bootout_agent() {
  local domain="gui/$(id -u)"
  if launchctl bootout "$domain/$SIDECAR_LABEL" >/dev/null 2>&1; then
    echo "launchd: booted out $SIDECAR_LABEL"
    return 0
  fi
  if [[ -f "$SIDECAR_PLIST" ]] && launchctl unload -w "$SIDECAR_PLIST" >/dev/null 2>&1; then
    echo "launchd: unloaded $SIDECAR_LABEL (legacy syntax)"
    return 0
  fi
  echo "warning: could not boot out $SIDECAR_LABEL" >&2
  return 1
}
