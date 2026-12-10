#!/usr/bin/env bash
# Control the FEM sidecar container and supervise it for launchd.
#
#   sidecar-daemon.sh start [--dry-run]   ensure the watcher container runs
#   sidecar-daemon.sh stop [--dry-run]    stop the container (and the agent)
#   sidecar-daemon.sh status              show agent, container and config state
#   sidecar-daemon.sh logs [-f] [-n N]    container logs (--file: agent log)
#   sidecar-daemon.sh supervise           foreground supervisor (launchd uses it)
#
# The sidecar runs in the deal.II container, watching the studies folder that
# SolidCraft writes into. Configuration is read from the environment and from
# ~/.config/fem/sidecar.conf; see docs/sidecar-daemon.md.
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib/sidecar-config.sh
. "$script_dir/lib/sidecar-config.sh"

usage() {
  cat <<'EOF'
usage: sidecar-daemon.sh COMMAND [OPTIONS]

Commands:
  start [--dry-run]    ensure the sidecar container runs in watch mode
  stop [--dry-run]     stop the container and boot out the launchd agent
  status               show configuration, launchd and container state
  logs [-f] [-n N]     show the container logs (--file: the launchd log)
  supervise            foreground supervisor, used by the LaunchAgent

Options:
  --dry-run            print the commands instead of running them
  -f, --follow         follow the log output
  -n, --lines N        number of log lines (default 200)
  --file               read the LaunchAgent log instead of docker logs
  --docker             read the docker logs only (fail when unavailable)
  -h, --help           show this help

Configuration (environment or ~/.config/fem/sidecar.conf):
  FEM_STUDIES_DIR FEM_REPO FEM_DEALII_IMAGE FEM_POLL_MS
  FEM_DOCKER_CONTEXT FEM_SIDECAR_CONTAINER FEM_SIDECAR_BINARY

See docs/sidecar-daemon.md for details.
EOF
}

docker_cmd() {
  if [[ -n "$SIDECAR_DOCKER_CONTEXT" ]]; then
    docker --context "$SIDECAR_DOCKER_CONTEXT" "$@"
  else
    docker "$@"
  fi
}

require_docker() {
  if ! command -v docker >/dev/null 2>&1; then
    echo "error: docker not found in PATH" >&2
    return 1
  fi
  if ! docker_cmd info >/dev/null 2>&1; then
    echo "error: cannot reach the docker daemon (context '${SIDECAR_DOCKER_CONTEXT:-default}')" >&2
    echo "hint: start it with 'colima start' (or 'docker context use ${SIDECAR_DOCKER_CONTEXT:-default}')" >&2
    return 1
  fi
}

print_command() {
  local arg
  printf '[dry-run]'
  for arg in "$@"; do
    printf ' %q' "$arg"
  done
  printf '\n'
}

print_docker_command() {
  if [[ -n "$SIDECAR_DOCKER_CONTEXT" ]]; then
    print_command docker --context "$SIDECAR_DOCKER_CONTEXT" "$@"
  else
    print_command docker "$@"
  fi
}

interruptible_sleep() {
  SLEEP_PID=""
  sleep "$1" &
  SLEEP_PID=$!
  wait "$SLEEP_PID" || true
  SLEEP_PID=""
}

container_exists() {
  docker_cmd inspect "$SIDECAR_CONTAINER" >/dev/null 2>&1
}

container_running() {
  [[ "$(docker_cmd inspect --format '{{.State.Running}}' "$SIDECAR_CONTAINER" 2>/dev/null)" == "true" ]]
}

# True when two paths point at the same directory: equal after removing
# trailing slashes, or the same real path when both exist (handles symlinks,
# e.g. /tmp vs /private/tmp on macOS).
same_path() {
  local a="$1" b="$2"
  a="${a%/}"
  b="${b%/}"
  [[ "$a" == "$b" ]] && return 0
  [[ -d "$a" && -d "$b" ]] || return 1
  [[ "$(cd "$a" 2>/dev/null && pwd -P)" == "$(cd "$b" 2>/dev/null && pwd -P)" ]]
}

# Source of the mount whose destination is $2, in a "dest=source;" list.
mount_source() {
  local mounts="$1" destination="$2" entry
  local IFS=';'
  for entry in $mounts; do
    case "$entry" in
      "$destination="*) printf '%s' "${entry#*=}"; return 0 ;;
    esac
  done
  return 1
}

# True when the existing container already matches the configured image,
# mounts, watch mode and poll interval.
container_matches() {
  local info image mounts cmd studies_mount repo_mount
  info="$(docker_cmd inspect --format '{{.Config.Image}}|{{range .Mounts}}{{.Destination}}={{.Source}};{{end}}|{{json .Config.Cmd}}' "$SIDECAR_CONTAINER" 2>/dev/null)" || return 1
  image="${info%%|*}"
  info="${info#*|}"
  mounts="${info%%|*}"
  cmd="${info#*|}"
  [[ "$image" == "$SIDECAR_IMAGE" ]] || return 1
  studies_mount="$(mount_source "$mounts" /studies)" || return 1
  repo_mount="$(mount_source "$mounts" /work)" || return 1
  same_path "$studies_mount" "$SIDECAR_STUDIES_DIR" || return 1
  same_path "$repo_mount" "$SIDECAR_REPO" || return 1
  case "$cmd" in *--watch*) ;; *) return 1 ;; esac
  case "$cmd" in *--poll-ms*"$SIDECAR_POLL_MS"*) ;; *) return 1 ;; esac
  return 0
}

build_run_command() {
  RUN_CMD=(docker)
  if [[ -n "$SIDECAR_DOCKER_CONTEXT" ]]; then
    RUN_CMD+=(--context "$SIDECAR_DOCKER_CONTEXT")
  fi
  RUN_CMD+=(run -d --name "$SIDECAR_CONTAINER" --restart unless-stopped
    -v "$SIDECAR_STUDIES_DIR:/studies"
    -v "$SIDECAR_REPO:/work"
    -w /work
    --user "$(id -u):$(id -g)"
    -e HOME=/tmp
    "$SIDECAR_IMAGE"
    "$SIDECAR_CONTAINER_BINARY" --watch /studies --poll-ms "$SIDECAR_POLL_MS")
}

ensure_container() {
  if [[ ! -f "$SIDECAR_REPO/$SIDECAR_BINARY" ]]; then
    echo "error: sidecar binary not found: $SIDECAR_REPO/$SIDECAR_BINARY" >&2
    echo "hint: build it with scripts/dealii-container.sh (see docs/development.md)" >&2
    return 1
  fi
  if container_running; then
    if container_matches; then
      echo "sidecar: container '$SIDECAR_CONTAINER' already running"
      return 0
    fi
    echo "sidecar: configuration changed, recreating container '$SIDECAR_CONTAINER'"
    docker_cmd rm -f "$SIDECAR_CONTAINER" >/dev/null
  elif container_exists; then
    if container_matches; then
      echo "sidecar: starting stopped container '$SIDECAR_CONTAINER'"
      docker_cmd start "$SIDECAR_CONTAINER" >/dev/null
      return 0
    fi
    echo "sidecar: configuration changed, recreating container '$SIDECAR_CONTAINER'"
    docker_cmd rm -f "$SIDECAR_CONTAINER" >/dev/null
  fi
  build_run_command
  echo "sidecar: creating container '$SIDECAR_CONTAINER'"
  "${RUN_CMD[@]}" >/dev/null
}

do_start() {
  sidecar_validate_config
  if [[ "$dry_run" == true ]]; then
    echo "[dry-run] studies folder: $SIDECAR_STUDIES_DIR (created when missing)"
    echo "[dry-run] stop marker:   $SIDECAR_STOP_MARKER (removed)"
    echo "[dry-run] container:     $SIDECAR_CONTAINER"
    echo "[dry-run] inspect the existing container:"
    print_docker_command inspect --format '{{.State.Running}} {{.Config.Image}}' "$SIDECAR_CONTAINER"
    echo "[dry-run] reuse it when running and unchanged, or restart it when stopped:"
    print_docker_command start "$SIDECAR_CONTAINER"
    echo "[dry-run] recreate it when the configuration changed:"
    print_docker_command rm -f "$SIDECAR_CONTAINER"
    echo "[dry-run] create it with:"
    build_run_command
    print_command "${RUN_CMD[@]}"
    return 0
  fi
  if [[ ! -d "$SIDECAR_STUDIES_DIR" ]]; then
    mkdir -p "$SIDECAR_STUDIES_DIR"
    echo "sidecar: created studies folder $SIDECAR_STUDIES_DIR"
  fi
  require_docker
  mkdir -p "$SIDECAR_STATE_DIR"
  rm -f "$SIDECAR_STOP_MARKER"
  ensure_container
  echo "sidecar: '$SIDECAR_CONTAINER' is running"
  echo "sidecar: watching $SIDECAR_STUDIES_DIR (poll ${SIDECAR_POLL_MS} ms)"
}

do_stop() {
  if [[ "$dry_run" == true ]]; then
    print_command mkdir -p "$SIDECAR_STATE_DIR"
    print_command touch "$SIDECAR_STOP_MARKER"
    print_command launchctl bootout "gui/$(id -u)/$SIDECAR_LABEL"
    print_docker_command rm -f "$SIDECAR_CONTAINER"
    return 0
  fi
  mkdir -p "$SIDECAR_STATE_DIR"
  : >"$SIDECAR_STOP_MARKER"
  if sidecar_agent_loaded; then
    sidecar_bootout_agent || true
  fi
  if ! command -v docker >/dev/null 2>&1; then
    echo "warning: docker not found; the container was not stopped" >&2
    return 0
  fi
  if ! docker_cmd info >/dev/null 2>&1; then
    echo "warning: docker daemon unavailable (context '${SIDECAR_DOCKER_CONTEXT:-default}'); the container was not stopped" >&2
    return 0
  fi
  if container_exists; then
    docker_cmd rm -f "$SIDECAR_CONTAINER" >/dev/null
    echo "sidecar: container '$SIDECAR_CONTAINER' removed"
  else
    echo "sidecar: container '$SIDECAR_CONTAINER' is not present"
  fi
}

do_status() {
  local state=1 studies_note=""
  echo "FEM sidecar"
  echo "  label:          $SIDECAR_LABEL"
  if [[ -f "$SIDECAR_CONFIG_FILE" ]]; then
    echo "  config file:    $SIDECAR_CONFIG_FILE"
  else
    echo "  config file:    $SIDECAR_CONFIG_FILE (not found, defaults and environment only)"
  fi
  [[ -d "$SIDECAR_STUDIES_DIR" ]] || studies_note=" (missing)"
  echo "  studies folder: $SIDECAR_STUDIES_DIR$studies_note"
  echo "  repo:           $SIDECAR_REPO"
  echo "  image:          $SIDECAR_IMAGE"
  echo "  poll interval:  $SIDECAR_POLL_MS ms"
  echo "  docker context: ${SIDECAR_DOCKER_CONTEXT:-(default)}"
  echo "  container:      $SIDECAR_CONTAINER"
  echo "  log file:       $SIDECAR_LOG_FILE"
  echo

  echo "LaunchAgent:"
  if sidecar_agent_loaded; then
    echo "  state:          loaded"
    state=0
  elif [[ -f "$SIDECAR_PLIST" ]]; then
    echo "  state:          installed but not loaded ($SIDECAR_PLIST)"
  else
    echo "  state:          not installed ($SIDECAR_PLIST)"
  fi
  echo

  echo "Container:"
  if ! command -v docker >/dev/null 2>&1; then
    echo "  state:          unknown (docker not found)"
  elif ! docker_cmd info >/dev/null 2>&1; then
    echo "  state:          unknown (docker daemon unavailable, context '${SIDECAR_DOCKER_CONTEXT:-default}')"
  elif container_running; then
    echo "  state:          running"
    echo "  started:        $(docker_cmd inspect --format '{{.State.StartedAt}}' "$SIDECAR_CONTAINER" 2>/dev/null || true)"
    state=0
  elif container_exists; then
    echo "  state:          stopped ($(docker_cmd inspect --format '{{.State.Status}}' "$SIDECAR_CONTAINER" 2>/dev/null || true))"
  else
    echo "  state:          no container"
  fi

  if [[ -f "$SIDECAR_LOG_FILE" ]]; then
    echo
    echo "Last lines of $SIDECAR_LOG_FILE:"
    tail -n 5 "$SIDECAR_LOG_FILE" | sed 's/^/  /'
  fi
  return "$state"
}

do_logs() {
  local args
  if [[ "$log_source" != "file" ]]; then
    if command -v docker >/dev/null 2>&1 && container_exists; then
      args=(logs --tail "$lines")
      if [[ "$follow" == true ]]; then args+=(-f); fi
      docker_cmd "${args[@]}" "$SIDECAR_CONTAINER"
      return 0
    fi
    if [[ "$log_source" == "docker" ]]; then
      echo "error: container '$SIDECAR_CONTAINER' not found" >&2
      return 1
    fi
    echo "note: docker or the container is unavailable; showing $SIDECAR_LOG_FILE" >&2
  fi
  if [[ ! -f "$SIDECAR_LOG_FILE" ]]; then
    echo "no log file at $SIDECAR_LOG_FILE" >&2
    return 1
  fi
  if [[ "$follow" == true ]]; then
    tail -f -n "$lines" "$SIDECAR_LOG_FILE"
  else
    tail -n "$lines" "$SIDECAR_LOG_FILE"
  fi
}

# Foreground supervisor run by the LaunchAgent. It keeps the container alive,
# restarts it when it exits, and returns 0 once the stop marker exists so that
# KeepAlive (SuccessfulExit=false) does not start it again.
do_supervise() {
  sidecar_validate_config
  echo "supervise: started $(date '+%Y-%m-%d %H:%M:%S') (repo $SIDECAR_REPO)"
  SLEEP_PID=""
  trap 'if [[ -n "$SLEEP_PID" ]]; then kill "$SLEEP_PID" 2>/dev/null || true; fi; echo "supervise: signal received, exiting"; exit 0' TERM INT
  while :; do
    if [[ -f "$SIDECAR_STOP_MARKER" ]]; then
      echo "supervise: stop marker present, exiting"
      exit 0
    fi
    if ! command -v docker >/dev/null 2>&1; then
      echo "supervise: docker not found in PATH, retrying in 30 s"
      interruptible_sleep 30
      continue
    fi
    if ensure_container; then
      while container_running; do
        interruptible_sleep 5
        if [[ -f "$SIDECAR_STOP_MARKER" ]]; then
          echo "supervise: stop marker present, exiting"
          exit 0
        fi
      done
      echo "supervise: container '$SIDECAR_CONTAINER' exited, restarting in 2 s"
      interruptible_sleep 2
    else
      echo "supervise: cannot start the container, retrying in 10 s" >&2
      interruptible_sleep 10
    fi
  done
}

command_name="${1:-}"
if [[ -n "$command_name" ]]; then shift; fi

dry_run=false
follow=false
lines=200
log_source=auto

case "$command_name" in
  start|stop)
    for arg in "$@"; do
      case "$arg" in
        --dry-run) dry_run=true ;;
        -h|--help) usage; exit 0 ;;
        *)
          echo "error: unknown option '$arg'" >&2
          usage >&2
          exit 2
          ;;
      esac
    done
    ;;
  logs)
    while [[ $# -gt 0 ]]; do
      case "$1" in
        -f|--follow) follow=true; shift ;;
        -n|--lines)
          if [[ $# -lt 2 ]]; then
            echo "error: $1 needs a value" >&2
            exit 2
          fi
          lines="$2"
          case "$lines" in
            ''|*[!0-9]*)
              echo "error: --lines needs a positive integer, got '$lines'" >&2
              exit 2
              ;;
          esac
          shift 2
          ;;
        --file) log_source=file; shift ;;
        --docker) log_source=docker; shift ;;
        -h|--help) usage; exit 0 ;;
        *)
          echo "error: unknown option '$1'" >&2
          usage >&2
          exit 2
          ;;
      esac
    done
    ;;
  status|supervise) ;;
  ''|help|-h|--help)
    usage
    exit 0
    ;;
  *)
    echo "error: unknown command '$command_name'" >&2
    usage >&2
    exit 2
    ;;
esac

sidecar_config_init

case "$command_name" in
  start) do_start ;;
  stop) do_stop ;;
  status) do_status ;;
  logs) do_logs ;;
  supervise) do_supervise ;;
esac
