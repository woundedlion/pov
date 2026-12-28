# Remote builds on BABUINO

The Windows laptop owns the editable Holosphere and Daydream worktrees. BABUINO
builds their committed revisions, with a cache per slot. The existing local
`just` recipes and pre-push gates also work when BABUINO is offline.

## First use

The `pov-babuino` OpenSSH alias uses the `povbuild` account on port 2222
with strict host-key checking and the laptop's ED25519 identity. Verify the
host fingerprint out of band before adding it to `known_hosts` or changing the
address. The controller uses Windows OpenSSH for the worker, the Git receiver,
and SFTP. Run `ssh-add -l` to see whether the identity is loaded. To unlock it
in the Windows OpenSSH agent, run `ssh-add "$env:USERPROFILE\.ssh\id_ed25519"` in
a local PowerShell and enter the passphrase there. The Windows agent retains
it until you remove it. `just remote-doctor` checks the remote tools and SFTP.

For engine jobs, create a linked Daydream worktree dedicated to this Holosphere
checkout. Run `npm ci --ignore-scripts` there to install the pinned dependencies
without changing shared hook configuration. The distributed checks also use Bash
and the pinned clang-format from the Holosphere tool setup. From the Holosphere
worktree, run

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 pair -DaydreamRoot C:/worktrees/daydream-dev
```

The pairing registry and run logs are under
`%LOCALAPPDATA%\Holosphere\BABUINO`. The slot follows both worktree identities
across branch changes. Each Daydream destination belongs to one pair. The
primary Daydream checkout is excluded. Native tests can run from an unpaired
Holosphere worktree, or with the controller's `test -NativeOnly` option.
After removing either worktree, run `pair` again with the replacement.
Pairing releases missing worktrees and preserves the slot logs.

## Commands

| Command | Outcome |
| --- | --- |
| `just remote-test` | Run the committed native suite on BABUINO. |
| `just remote-build` | Build and smoke-test the committed engine against the paired Daydream revision. |
| `just remote-install` | Build the pinned engine, retrieve and verify the ZIP, install it into the paired Daydream tree, and run the installed-module smoke test. |
| `just distributed-ci` | Run Daydream lint and script type checking while BABUINO builds. Retrieve the engine during native tests when possible, then install after BABUINO and Daydream's source checks pass. Run Daydream app type checking and tests against the installed module. |
| `just remote-status` | Reconcile the latest request with its exact worker result. |

Commit relevant edits before submitting. The controller refuses tracked edits
and nonignored untracked files in either participating checkout. Each install
checks the ZIP hash, the recorded worktree identities and commits, and the
engine pin. A changed checkout leaves the ZIP staged. The installer manages
individual engine files. Its pre-install snapshot stays with the run, and
install or smoke errors restore the previous files.

The laptop waits up to 90 minutes for the worker. On interruption, run `just remote-status` before submitting a new run. To
reconcile a specific request, use the local ID printed at submission.

```powershell
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 status -RunId <id>
powershell.exe -NoProfile -ExecutionPolicy RemoteSigned -File tools/remote_build.ps1 install -RunId <id>
```

The second command retrieves and installs an existing successful install or
check run when the original paired worktrees still match and the request is the
latest for the slot. If native-only execution stopped before its worker ID
reached the laptop, the worker's slot status can supply the ID for
`status -RunId <id> -WorkerRunId <worker-id>`. The controller checks that result
against the original job and full engine SHA. A failed, unknown, or incomplete
required stage prevents a passing distributed run.

If submission never reached BABUINO or the worker stopped before publishing a
final result, run `status -RunId <id>` and confirm that the worker shows no
active run for the slot. Only then use
`status -RunId <id> -Abandon`. The controller checks for a result again.
If the worker status check succeeds and there is still no final result, the
controller marks the interrupted request abandoned even if a worker ID is
recorded. This frees the local slot for another submission without cancelling
a job or recording a pass.
