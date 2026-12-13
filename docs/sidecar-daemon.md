# FEM sidecar daemon on macOS

The SolidCraft plugin writes `<study>.study.json` and STEP files into a shared
folder; nothing in the plugin runtime can start a solver (see
[solidcraft-integration.md](solidcraft-integration.md)). The sidecar daemon is
the missing piece: a per-user LaunchAgent keeps a containerized `fem_sidecar`
watch loop alive on that folder, so studies are solved in the background
without the user starting anything by hand.

## How it works

```
launchd (dev.fem.sidecar)
  └─ sidecar-daemon.sh supervise        # foreground supervisor
       └─ docker --context colima run  # container "fem-sidecar"
            └─ fem_sidecar --watch /studies --poll-ms 1000
                 mounts: <studies> → /studies
                         <repo>    → /work
```

- The container is named `fem-sidecar` (the HTTP sidecar is a different
  container, `fem-sidecar-http`, and is left alone).
- `supervise` ensures the container exists and runs, waits while it runs, and
  restarts it when it exits. launchd restarts `supervise` itself if it crashes
  (`KeepAlive` with `SuccessfulExit=false`, `ThrottleInterval` 15 s).
- `stop` writes a stop marker (`~/Library/Application Support/fem-sidecar/stopped`),
  boots the agent out and removes the container. `supervise` exits 0 when it
  sees the marker, so launchd does not start it again. `start` and the
  installer clear the marker.

## Prerequisites

- macOS with a user session (LaunchAgents are per-user).
- Docker through Colima: `colima start`, and `docker --context colima ps`
  works.
- The sidecar binary built in this checkout:
  `build-dealii/apps/fem_sidecar` (see [development.md](development.md)):
  `scripts/dealii-container.sh` builds it in `dealii/dealii:latest`.
- The deal.II image `dealii/dealii:latest` (the same image the development
  container uses).

## Quick start

```sh
# 1. build the sidecar (once)
scripts/dealii-container.sh

# 2. install the LaunchAgent (writes the plist and loads it)
scripts/install-sidecar-daemon.sh

# 3. check it
scripts/sidecar-daemon.sh status

# 4. follow the logs
scripts/sidecar-daemon.sh logs -f
```

The studies folder defaults to `~/Documents/FEM Studies` and is created when
missing. Point SolidCraft's `fem-studies` grant at the same folder.
The installer bakes the resolved configuration into the plist, so re-run it
after a configuration change (it is idempotent and restarts the agent).

## Configuration

Settings come from, in order of precedence:

1. environment variables,
2. the config file `~/.config/fem/sidecar.conf` (override the path with
   `FEM_SIDECAR_CONFIG`),
3. built-in defaults.

| Config file key | Environment variable | Default | Meaning |
|---|---|---|---|
| `studies_dir` | `FEM_STUDIES_DIR` | `~/Documents/FEM Studies` | folder watched for studies (mounted at `/studies`) |
| `repo` | `FEM_REPO` | this checkout | source/build tree (mounted at `/work`) |
| `image` | `FEM_DEALII_IMAGE` | `dealii/dealii:latest` | container image |
| `poll_ms` | `FEM_POLL_MS` | `1000` | watcher poll interval in milliseconds |
| `docker_context` | `FEM_DOCKER_CONTEXT` | `colima` | Docker context |
| `container` | `FEM_SIDECAR_CONTAINER` | `fem-sidecar` | container name |
| `binary` | `FEM_SIDECAR_BINARY` | `build-dealii/apps/fem_sidecar` | sidecar binary, relative to `repo` |
| `log_file` | `FEM_SIDECAR_LOG_FILE` | `~/Library/Logs/fem-sidecar.log` | LaunchAgent stdout/stderr |

The config file holds one `key=value` per line. Blank lines and lines starting
with `#` are ignored; values may be quoted; `~`, `$HOME` and `${HOME}` are
expanded. Nothing is executed (no command substitution).

```sh
# ~/.config/fem/sidecar.conf
studies_dir="$HOME/Documents/FEM Studies"
poll_ms=500
```

`FEM_SIDECAR_STATE_DIR` (default `~/Library/Application Support/fem-sidecar`)
overrides where the stop marker lives.

## Commands

### From SolidCraft

The FEM build of SolidCraft registers native `fem.sidecar_start`,
`fem.sidecar_stop` and `fem.sidecar_status` commands, and the fem-modules
plugin's Solver tab runs them (see
[solidcraft-integration.md](solidcraft-integration.md#starting-the-sidecar-from-solidcraft)).
Give the Solver tab a foreground command such as
`scripts/sidecar-daemon.sh supervise` when you want it to track the process:
`start` ensures the container and exits, so the tab reports it as exited once
the shell is done.

### `scripts/sidecar-daemon.sh`

| Command | Effect |
|---|---|
| `start [--dry-run]` | ensure the container runs in watch mode; restart it if it exited; recreate it when the configuration changed |
| `stop [--dry-run]` | boot the agent out, remove the container, set the stop marker |
| `status` | configuration, LaunchAgent state, container state, last log lines; exit 0 when running or loaded, 1 otherwise |
| `logs [-f] [-n N] [--file\|--docker]` | container logs (default), the LaunchAgent log with `--file`, follow with `-f` |
| `supervise` | foreground supervisor used by launchd; not meant to be run by hand |

`--dry-run` prints the exact docker/launchctl commands without running them,
so it is safe to try before anything exists. `start` refuses to run when the
sidecar binary is missing (build it first).

### `scripts/install-sidecar-daemon.sh`

| Option | Effect |
|---|---|
| (none) | render, validate and write the plist, then load the agent |
| `--dry-run` | validate the rendered plist and print it to stdout plus the planned launchctl calls |
| `--print` | print the rendered plist only |
| `--no-load` | write the plist without loading it |

Installing is idempotent: an unchanged plist is left alone and a loaded agent
is restarted with `launchctl kickstart -k` so the new configuration applies.
On first install it uses `launchctl bootstrap gui/$UID <plist>`, falling back
to the legacy `launchctl load -w` on older macOS.

### `scripts/uninstall-sidecar-daemon.sh`

| Option | Effect |
|---|---|
| (none) | boot the agent out, remove the plist and stop the container |
| `--keep-container` | leave the `fem-sidecar` container running |
| `--dry-run` | print what would be done |

Uninstalling twice is safe: the second run reports that nothing is installed.

## Logs

- `~/Library/Logs/fem-sidecar.log`: stdout/stderr of `supervise` (launchd
  writes it through `StandardOutPath`/`StandardErrorPath`).
- `docker --context colima logs fem-sidecar`: the sidecar's own output,
  including `processing …`, `done: …` and `failed: …` lines per study.
- `scripts/sidecar-daemon.sh logs` shows the container log and falls back to
  the launchd log when the container is unavailable.

Finished studies are renamed to `<study>.study.done.json` or
`<study>.study.failed.json` and get a `<study>.result.json` beside them, as
described in [solidcraft-integration.md](solidcraft-integration.md).

## The LaunchAgent

- Label: `dev.fem.sidecar`
- Plist: `~/Library/LaunchAgents/dev.fem.sidecar.plist` (rendered from
  [`packaging/launchd/dev.fem.sidecar.plist.in`](../packaging/launchd/dev.fem.sidecar.plist.in))
- Runs `/bin/bash <repo>/scripts/sidecar-daemon.sh supervise` at login and
  after a crash, with the configuration baked into `EnvironmentVariables`
  (`HOME`, `PATH`, `FEM_*`).
- Logs: `~/Library/Logs/fem-sidecar.log`

`launchctl print gui/$UID/dev.fem.sidecar` shows launchd's view of the job.

## Troubleshooting

**`status` says docker is unavailable** - start Colima (`colima start`) and
check `docker --context colima ps`. The agent also needs docker on the PATH
baked into the plist; re-run the installer if docker moved.

**`supervise: cannot start the container` in the log** - the sidecar binary is
missing (`build-dealii/apps/fem_sidecar`) or the image cannot be pulled. Build
with `scripts/dealii-container.sh`; `docker --context colima pull
dealii/dealii:latest` fetches the image.

**The container runs but studies stay pending** - the studies folder must be
the folder SolidCraft writes into, and the study's mesh must exist beside it.
`docker --context colima logs fem-sidecar` shows each study's error. Colima
only shares certain host directories with the VM; if the folder is outside the
shared set, move it (for example under `$HOME`) or add it to Colima's mounts
(`colima start --mount <path>:w`).

**Nothing restarts after a stop** - `stop` leaves a stop marker by design.
Run `scripts/install-sidecar-daemon.sh` to reload the agent, or
`scripts/sidecar-daemon.sh start` to run the container by hand.

**The agent is loaded but does nothing** - check
`launchctl print gui/$UID/dev.fem.sidecar` and the log file; `KeepAlive` only
restarts on a non-zero exit, and `supervise` exits 0 when the stop marker is
present.

## Security notes

- The container runs as the invoking user (`--user $(id -u):$(id -g)`), mounts
  only the studies folder and this repo, and exposes no network port.
- The LaunchAgent runs with the user's privileges; the plist is user-owned in
  `~/Library/LaunchAgents`, not a system-wide daemon.
- The sidecar reads study documents and mesh files from the studies folder and
  writes results there. Do not point it at a folder you do not trust.
