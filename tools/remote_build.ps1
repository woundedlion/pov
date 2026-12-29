#Requires -Version 5.1
[CmdletBinding()]
param(
    [Parameter(Mandatory)]
    [ValidateSet('pair', 'doctor', 'status', 'test', 'build', 'install', 'check')]
    [string] $Action,
    [string] $HolosphereRoot,
    [string] $DaydreamRoot,
    [switch] $NativeOnly,
    [ValidatePattern('^[a-f0-9]{32}$')]
    [string] $RunId,
    [ValidatePattern('^[a-f0-9]{32}$')]
    [string] $WorkerRunId,
    [switch] $Abandon,
    [ValidateRange(1, 1440)]
    [int] $WaitMinutes = 90
)

if (!$HolosphereRoot) { $HolosphereRoot = Split-Path -Parent $PSScriptRoot }
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false
$state = Join-Path ([Environment]::GetFolderPath('LocalApplicationData')) 'Holosphere\BABUINO'
$registry = Join-Path $state 'pairs.json'
$ssh = Join-Path $env:SystemRoot 'System32\OpenSSH\ssh.exe'
$sftp = Join-Path $env:SystemRoot 'System32\OpenSSH\sftp.exe'
$worker = 'C:\BuildWorker\bin\worker.cmd'
$aliasName = 'pov-babuino'
$failureCode = 1

function New-Directory($Path) {
    [void][IO.Directory]::CreateDirectory($Path)
}

function Open-Lock($Path, $Seconds = 5) {
    $deadline = [DateTime]::UtcNow.AddSeconds($Seconds)
    do {
        try { return [IO.File]::Open($Path, 'OpenOrCreate', 'ReadWrite', 'None') }
        catch [IO.IOException] { Start-Sleep -Milliseconds 150 }
    } while ([DateTime]::UtcNow -lt $deadline)
    throw "Busy: $Path. Check the running command before retrying."
}

function Read-Json($Path) {
    if ([IO.File]::Exists($Path)) { [IO.File]::ReadAllText($Path) | ConvertFrom-Json }
}

function Write-Text($Path, $Text) {
    $temporary = "$Path.$([guid]::NewGuid().ToString('N')).tmp"
    [IO.File]::WriteAllText($temporary, $Text)
    if ([IO.File]::Exists($Path)) {
        [IO.File]::Replace($temporary, $Path, [NullString]::Value)
    } else {
        [IO.File]::Move($temporary, $Path)
    }
}

function Write-Json($Path, $Value) {
    Write-Text $Path (ConvertTo-Json -InputObject $Value -Depth 12)
}

function Invoke-Logged($Program, [string[]] $Arguments, $Log = $null) {
    $ErrorActionPreference = 'Continue'
    & $Program @Arguments 2>&1 | ForEach-Object {
        $line = $_.ToString()
        if ($Log) { [IO.File]::AppendAllText($Log, $line + [Environment]::NewLine) }
        Write-Host $line
    }
    return $LASTEXITCODE
}

function Read-Git($Path, [string[]] $Arguments) {
    $ErrorActionPreference = 'Continue'
    $output = @(& git -C $Path @Arguments 2>&1 | ForEach-Object { $_.ToString() })
    if ($LASTEXITCODE -ne 0) { throw "Git failed in '$Path': $($output -join ' ')" }
    $output
}

function Get-Tree($Path, $Marker) {
    $root = [IO.Path]::GetFullPath((Read-Git $Path @('rev-parse', '--show-toplevel')))
    $gitDir = [IO.Path]::GetFullPath((Read-Git $root @('rev-parse', '--absolute-git-dir')))
    $common = [IO.Path]::GetFullPath((Read-Git $root @('rev-parse', '--path-format=absolute', '--git-common-dir')))
    if (!(Test-Path -LiteralPath (Join-Path $root $Marker) -PathType Leaf)) {
        throw "Expected $Marker in the Git worktree at '$root'."
    }
    [pscustomobject]@{ root = $root; gitDir = $gitDir; common = $common }
}

function Same-Tree($Left, $Right) {
    $Left -and $Right -and $Left.root -ieq $Right.root -and $Left.gitDir -ieq $Right.gitDir
}

function Read-CleanCommit($Tree) {
    $dirty = @(Read-Git $Tree.root @('status', '--porcelain=v1', '--untracked-files=all', '--ignore-submodules=none'))
    if ($dirty.Count) {
        throw "'$($Tree.root)' has changes. Commit them in this worktree or use a clean worktree first.$([Environment]::NewLine)$($dirty -join [Environment]::NewLine)"
    }
    $sha = Read-Git $Tree.root @('rev-parse', '--verify', 'HEAD^{commit}')
    if ($sha -cnotmatch '^[a-f0-9]{40}$') { throw "Unsupported commit ID in '$($Tree.root)'." }
    $sha
}

function Confirm-Inputs($Record) {
    $hs = Get-Tree $Record.holosphere.root 'scripts/wasm_smoke.mjs'
    if (!(Same-Tree $hs $Record.holosphere) -or (Read-CleanCommit $hs) -cne $Record.hs) {
        throw "Holosphere changed since request $($Record.id). The result stays staged."
    }
    if ($Record.daydream) {
        $dd = Get-Tree $Record.daydream.root 'scripts/install-engine-bundle.mjs'
        if ($dd.gitDir -ieq $dd.common -or !(Same-Tree $dd $Record.daydream) -or (Read-CleanCommit $dd) -cne $Record.dd) {
            throw "Daydream changed since request $($Record.id). The result stays staged."
        }
    }
}

function Get-Pair($Hs, $Dd) {
    $lock = Open-Lock (Join-Path $state 'registry.lock')
    try {
        $changed = $false
        $pairs = @(foreach ($entry in (Read-Json $registry)) {
            if ($Dd) {
                if (!(Test-Path -LiteralPath $entry.holosphere.root)) {
                    $changed = $true
                    continue
                }
                if ($entry.daydream -and !(Test-Path -LiteralPath $entry.daydream.root)) {
                    $entry.daydream = $null
                    $changed = $true
                }
            }
            $entry
        })
        $pair = $pairs | Where-Object { Same-Tree $_.holosphere $Hs } | Select-Object -First 1
        if ($Dd) {
            if ($Dd.gitDir -ieq $Dd.common) { throw 'Pair a dedicated linked Daydream worktree, not its primary checkout.' }
            $owner = $pairs | Where-Object { $_.daydream -and ($_.daydream.root -ieq $Dd.root -or $_.daydream.gitDir -ieq $Dd.gitDir) }
            if ($owner -and !(Same-Tree $owner.holosphere $Hs)) {
                throw "Daydream destination '$($Dd.root)' is already paired with '$($owner.holosphere.root)'."
            }
            if ($pair.daydream -and !(Same-Tree $pair.daydream $Dd)) {
                throw "This Holosphere worktree already has a different Daydream destination."
            }
        }
        if (!$pair) {
            do {
                $slot = 'gram-' + [guid]::NewGuid().ToString('N').Substring(0, 20)
            } while ($slot -in $pairs.slot)
            $pair = [pscustomobject]@{ slot = $slot; holosphere = $Hs; daydream = $Dd }
            $pairs += $pair
            $changed = $true
        } elseif ($Dd -and !$pair.daydream) {
            $pair.daydream = $Dd
            $changed = $true
        }
        if ($changed) { Write-Json $registry $pairs }
        $pair
    } finally { $lock.Dispose() }
}

function Invoke-Sftp($Directory, [string[]] $Commands, [switch] $Quiet) {
    $batch = Join-Path $Directory ("sftp-$([guid]::NewGuid().ToString('N')).txt")
    [IO.File]::WriteAllLines($batch, $Commands, [Text.UTF8Encoding]::new($false))
    try {
        if ($Quiet) {
            $ErrorActionPreference = 'Continue'
            & $sftp -S $ssh -b $batch $aliasName 2>&1 | Out-Null
            return $LASTEXITCODE
        }
        Invoke-Logged $sftp @('-S', $ssh, '-b', $batch, $aliasName) (Join-Path $Directory 'sftp.log')
    } finally { [IO.File]::Delete($batch) }
}

function Get-SftpFile($Record, $Path, [switch] $Quiet) {
    if ($Record.workerRunId -cnotmatch '^[a-f0-9]{32}$') { return $false }
    $local = Join-Path $runDirectory "$Path.part"
    [IO.File]::Delete($local)
    $remote = "/C:/BuildWorker/runs/$($Record.workerRunId)/$Path"
    $target = $local.Replace('\', '/')
    $code = Invoke-Sftp $runDirectory @("get ""$remote"" ""$target""") -Quiet:$Quiet
    if ($code -eq 0) { return $true }
    [IO.File]::Delete($local)
    return $false
}

function Save-Run($Record) {
    Write-Json (Join-Path $runDirectory 'request.json') $Record
}

function Save-Finished($Record, $FinalState) {
    $Record.state = $FinalState
    $Record.finishedAt = [DateTime]::UtcNow.ToString('o')
    Save-Run $Record
}

function Save-Failure($Record, $Message) {
    if ($Record.state -notin @('remote-unknown', 'remote-failed', 'abandoned')) { $Record.state = 'failed' }
    $Record.finishedAt = [DateTime]::UtcNow.ToString('o')
    $Record | Add-Member -NotePropertyName error -NotePropertyValue $Message -Force
    Save-Run $Record
}

function Record-Code($Record, $Stage, $Code) {
    $Record.exitCodes | Add-Member -NotePropertyName $Stage -NotePropertyValue $Code -Force
    Save-Run $Record
}

function Send-Commit($Tree, $Sha, $Repo, $Record) {
    $cache = Join-Path $state 'transport'
    New-Directory $cache
    $lock = Open-Lock (Join-Path $cache "$Repo.lock") 60
    try {
        $bare = Join-Path $cache "$Repo.git"
        $log = Join-Path $runDirectory "git-$Repo.log"
        $variables = @{
            GIT_CONFIG_GLOBAL = 'NUL'; GIT_CONFIG_NOSYSTEM = '1'
            GIT_CONFIG_COUNT = '0'; GIT_CONFIG_PARAMETERS = $null
            GIT_SSH_COMMAND = '"' + $ssh.Replace('\', '/') + '"'
            GIT_SSH_VARIANT = 'ssh'
        }
        $previous = @{}
        foreach ($name in $variables.Keys) {
            $previous[$name] = [Environment]::GetEnvironmentVariable($name, 'Process')
            [Environment]::SetEnvironmentVariable($name, $variables[$name], 'Process')
        }
        try {
            if (!(Test-Path -LiteralPath (Join-Path $bare 'HEAD'))) {
                $code = Invoke-Logged git @('init', '--bare', '--template=', $bare) $log
                if ($code) { throw "Cannot initialize $bare (exit $code)." }
            }
            $gitArgs = @('-C', $bare, '-c', 'gc.auto=0', '-c', 'core.hooksPath=disabled-hooks')
            $cacheRef = "+${Sha}:refs/pov/transport/$($Record.slot)"
            $code = Invoke-Logged git ($gitArgs + @('fetch', '--no-tags', '--no-write-fetch-head', $Tree.root, $cacheRef)) $log
            Record-Code $Record "fetch-$Repo" $code
            if ($code) { throw "Local fetch of $Sha failed (exit $code)." }
            $ref = "refs/pov/runs/$($Record.id)"
            $push = $gitArgs + @('push', '--porcelain', '--receive-pack=C:/BuildWorker/bin/receive.cmd')
            $target = @("${aliasName}:$Repo", "${Sha}:$ref")
            $code = Invoke-Logged git ($push + @('--dry-run') + $target) $log
            Record-Code $Record "dry-run-$Repo" $code
            if ($code) { throw "Receiver dry run for $Repo failed (exit $code). See $log." }
            $code = Invoke-Logged git ($push + $target) $log
            Record-Code $Record "push-$Repo" $code
            if ($code) { throw "Transfer of $Sha to $Repo failed (exit $code). See $log." }
        } finally {
            foreach ($name in $previous.Keys) {
                [Environment]::SetEnvironmentVariable($name, $previous[$name], 'Process')
            }
        }
    } finally { $lock.Dispose() }
}

function Read-Result($Record, [switch] $Quiet) {
    if (!(Get-SftpFile $Record 'result.json' -Quiet:$Quiet)) { return }
    $part = Join-Path $runDirectory 'result.json.part'
    $result = Read-Json $part
    $id = $result.run
    $hs = $result.engine
    $dd = $result.frontend
    if ($id -cne $Record.workerRunId -or $result.slot -cne $Record.slot -or
        $hs -cne $Record.hs -or [string]$dd -cne [string]$Record.dd -or $result.job -cne $Record.job) {
        throw "Worker result identity differs from request $($Record.id). See $part."
    }
    $final = Join-Path $runDirectory 'result.json'
    if ([IO.File]::Exists($final)) { [IO.File]::Replace($part, $final, [NullString]::Value) }
    else { [IO.File]::Move($part, $final) }
    $result
}

function Read-RemoteExit($Result) {
    if ($Result.stage -eq 'passed' -and [string]$Result.exit_code -ceq '0') { return 0 }
    [uint32]$code = 0
    if ($Result.stage -eq 'failed' -and [string]$Result.exit_code -match '^[1-9][0-9]*$' -and
        [uint32]::TryParse([string]$Result.exit_code, [ref]$code)) {
        return [long]$code
    }
}

function Save-WorkerLog($Record) {
    $destination = Join-Path $runDirectory 'worker.log'
    if (![IO.File]::Exists($destination) -and (Get-SftpFile $Record 'output.log' -Quiet)) {
        [IO.File]::Move((Join-Path $runDirectory 'output.log.part'), $destination)
    }
}

function Get-Sha256($Path) {
    $stream = [IO.File]::OpenRead($Path)
    try {
        $algorithm = [Security.Cryptography.SHA256]::Create()
        try { [BitConverter]::ToString($algorithm.ComputeHash($stream)).Replace('-', '').ToLowerInvariant() }
        finally { $algorithm.Dispose() }
    } finally { $stream.Dispose() }
}

function Stage-Engine($Record, $Result, [switch] $Quiet) {
    if (!$Result.artifact -or !$Result.sha256) { return $false }
    if (([string]$Result.artifact -split '[/\\]')[-1] -cne 'engine.zip' -or
        $Result.sha256 -cnotmatch '^[a-f0-9]{64}$') {
        throw "Invalid artifact metadata in worker run $($Record.workerRunId)."
    }
    $zipPath = Join-Path $runDirectory 'engine.zip'
    if (Test-Path -LiteralPath $zipPath) {
        if ((Get-Sha256 $zipPath) -cne $Result.sha256) {
            throw "The staged ZIP does not match the worker SHA-256: $zipPath"
        }
        return $true
    }
    if (!(Get-SftpFile $Record 'engine.zip' -Quiet:$Quiet)) { return $false }
    $partial = "$zipPath.part"
    if ((Get-Sha256 $partial) -cne $Result.sha256) {
        throw "Worker ZIP SHA-256 mismatch: $partial"
    }
    [IO.File]::Move($partial, $zipPath)
    $Record.packageStagedAt = [DateTime]::UtcNow.ToString('o')
    Save-Run $Record
    Write-Host "Verified ZIP staged in $runDirectory"
    return $true
}

function Start-LocalChecks($Record) {
    Start-Job -ArgumentList $Record.daydream.root -ScriptBlock {
        param($root)
        Set-Location -LiteralPath $root
        foreach ($check in @('lint', 'typecheck:scripts')) {
            & npm.cmd run $check 2>&1 | ForEach-Object { $_.ToString() }
            [pscustomobject]@{ stage = $check; exitCode = $LASTEXITCODE }
        }
    }
}

function Read-JobOutput($Job, $Record, $Log) {
    foreach ($message in @(Receive-Job $Job)) {
        if ($message -isnot [string]) {
            Record-Code $Record $message.stage $message.exitCode
            continue
        }
        [IO.File]::AppendAllText($Log, $message + [Environment]::NewLine)
        Write-Host $message
        if (!$Record.workerRunId -and $message -match '(?i)(?:\brun(?:[ _-]?id)?\s*[:=]?\s+|[\\/]runs[\\/])([a-f0-9]{32})\b') {
            $Record.workerRunId = $Matches[1].ToLowerInvariant()
            Save-Run $Record
        }
    }
}

function Complete-LocalChecks($Job, $Record) {
    Wait-Job $Job -Timeout 900 | Out-Null
    Read-JobOutput $Job $Record (Join-Path $runDirectory 'daydream-pre.log')
    if ($Job.State -ne 'Completed' -or $Record.exitCodes.lint -ne 0 -or $Record.exitCodes.'typecheck:scripts' -ne 0) {
        throw "Required Daydream source checks failed. See $(Join-Path $runDirectory 'daydream-pre.log')."
    }
}

function Expand-Engine($Directory) {
    Add-Type -AssemblyName System.IO.Compression.FileSystem
    $zip = [IO.Compression.ZipFile]::OpenRead((Join-Path $Directory 'engine.zip'))
    $root = Join-Path $Directory ("bundle-" + [guid]::NewGuid().ToString('N'))
    try {
        New-Directory $root
        $seen = [Collections.Generic.HashSet[string]]::new([StringComparer]::OrdinalIgnoreCase)
        foreach ($entry in $zip.Entries) {
            $name = $entry.FullName
            $relative = $name.TrimEnd('/')
            $kind = ($entry.ExternalAttributes -shr 16) -band 0xf000
            if (!$relative -or $kind -notin @(0, 0x4000, 0x8000) -or ($entry.ExternalAttributes -band 0x400) -or
                $relative -match '[\\:\x00-\x1f<>|?*"]' -or !$seen.Add($relative)) {
                throw "Unsafe or duplicate ZIP path: $name"
            }
            foreach ($part in $relative.Split('/')) {
                if (!$part -or $part.EndsWith('.') -or $part.EndsWith(' ') -or
                    $part -match '^(CON|PRN|AUX|NUL|COM[0-9\u00b9\u00b2\u00b3]|LPT[0-9\u00b9\u00b2\u00b3])(?:\.|$)') {
                    throw "Unsafe ZIP path: $name"
                }
            }
            $destination = Join-Path $root $relative
            if ($name.EndsWith('/')) {
                New-Directory $destination
            } else {
                New-Directory (Split-Path -Parent $destination)
                [IO.Compression.ZipFileExtensions]::ExtractToFile($entry, $destination)
            }
        }
        $root
    } catch {
        Remove-Item -LiteralPath $root -Recurse -Force -ErrorAction SilentlyContinue
        throw
    } finally { $zip.Dispose() }
}

function Invoke-DaydreamRuntimeChecks($Record) {
    $variables = @{
        CI = 'true'; CLANG_FORMAT_REQUIRED = '1'; DAYDREAM_HOOK_SH_REQUIRED = '1'
        HOLOSPHERE_ENGINE_REQUIRED = '1'; HOLOSPHERE_ENGINE_DIR = $Record.holosphere.root
    }
    $previous = @{}
    Push-Location -LiteralPath $Record.daydream.root
    try {
        foreach ($name in $variables.Keys) {
            $previous[$name] = [Environment]::GetEnvironmentVariable($name, 'Process')
            [Environment]::SetEnvironmentVariable($name, $variables[$name], 'Process')
        }
        $failed = $false
        foreach ($command in @(@('run', 'typecheck:app'), @('test'))) {
            $code = Invoke-Logged npm.cmd $command (Join-Path $runDirectory 'daydream-post.log')
            Record-Code $Record $command[-1] $code
            if ($code) { $failed = $true }
        }
        if ($failed) { throw "Daydream runtime checks failed. See $runDirectory." }
    } finally {
        foreach ($name in $previous.Keys) {
            [Environment]::SetEnvironmentVariable($name, $previous[$name], 'Process')
        }
        Pop-Location
    }
}

function Install-Result($Record, $Pointer, $Result) {
    if (!(Stage-Engine $Record $Result)) { throw "Worker ZIP is unavailable for $($Record.workerRunId)." }
    if ((Get-Content -LiteralPath $Pointer -Raw) -cne $Record.id) {
        throw 'A newer request exists. The ZIP stays staged.'
    }
    Confirm-Inputs $Record
    $bundle = Expand-Engine $runDirectory
    try {
        Confirm-Inputs $Record
        $helper = Join-Path $PSScriptRoot 'stage_remote_engine.mjs'
        $code = Invoke-Logged node @($helper, $runDirectory, $bundle, $Record.holosphere.root, $Record.daydream.root, $Record.hs) (Join-Path $runDirectory 'install.log')
    } finally {
        Remove-Item -LiteralPath $bundle -Recurse -Force -ErrorAction SilentlyContinue
    }
    Record-Code $Record 'install-and-smoke' $code
    if ($code) { throw "Engine install or installed-module smoke failed (exit $code). See $runDirectory." }
    if ($Record.job -eq 'check') { Invoke-DaydreamRuntimeChecks $Record }
}

if ($Action -eq 'pair' -and !$DaydreamRoot) { throw 'Specify -DaydreamRoot for a dedicated Daydream worktree.' }
if ($DaydreamRoot -and $Action -ne 'pair') { throw 'Use the pair action to register a Daydream destination first.' }
if ($NativeOnly -and $Action -ne 'test') { throw '-NativeOnly applies only to test.' }
if ($RunId -and $Action -notin @('status', 'install')) { throw '-RunId applies only to status and install.' }
if ($WorkerRunId -and ($Action -ne 'status' -or !$RunId)) { throw '-WorkerRunId requires status -RunId <id>.' }
if ($Abandon -and ($Action -ne 'status' -or !$RunId)) { throw '-Abandon requires status -RunId <id>.' }

try {
    New-Directory $state
    $holosphere = Get-Tree $HolosphereRoot 'scripts/wasm_smoke.mjs'
    $daydream = $null
    if ($DaydreamRoot) { $daydream = Get-Tree $DaydreamRoot 'scripts/install-engine-bundle.mjs' }
    $pair = Get-Pair $holosphere $daydream
    $slot = [string]$pair.slot
    if ($slot -cnotmatch '^gram-[a-f0-9]{20}$') { throw 'Invalid registered worker slot.' }
    if ($Action -eq 'pair') {
        Write-Host "$slot pairs $($holosphere.root) with $($pair.daydream.root)."
        exit 0
    }

    $slotDirectory = Join-Path $state "slots\$slot"
    New-Directory $slotDirectory
    if ($Action -eq 'doctor') {
        $code = Invoke-Logged $ssh @($aliasName, "$worker doctor $slot") (Join-Path $slotDirectory 'doctor.log')
        $doctorCode = $code
        $code = Invoke-Sftp $slotDirectory @('pwd', 'ls -l /C:/BuildWorker/runs')
        if ($doctorCode) { $failureCode = $doctorCode; throw "Worker diagnostic failed. See $(Join-Path $slotDirectory 'doctor.log'). SFTP exit: $code." }
        if ($code) { $failureCode = $code; throw 'SFTP diagnostic failed.' }
        exit 0
    }

    $pointer = Join-Path $slotDirectory 'latest'
    try { $submission = Open-Lock (Join-Path $slotDirectory 'destination.lock') }
    catch {
        if ($Action -ne 'status') { throw }
        $active = if ($RunId) { $RunId } elseif (Test-Path -LiteralPath $pointer) { Get-Content -LiteralPath $pointer -Raw }
        if ($active -cmatch '^[a-f0-9]{32}$') {
            $activeRecord = Join-Path (Join-Path $slotDirectory $active) 'request.json'
            if (Test-Path -LiteralPath $activeRecord) { Get-Content -LiteralPath $activeRecord -Raw | Write-Host }
        }
        throw "Slot $slot has an active laptop command. Its current status is recorded above."
    }
    $latest = if (Test-Path -LiteralPath $pointer) { Get-Content -LiteralPath $pointer -Raw }
    $resumeId = if ($RunId) { $RunId } else { $latest }
    $previous = if ($resumeId) { Read-Json (Join-Path $slotDirectory "$resumeId\request.json") }

    if ($Action -eq 'status' -and !$previous -and !$RunId) {
        exit (Invoke-Logged $ssh @($aliasName, "$worker status $slot") (Join-Path $slotDirectory 'status.log'))
    }

    if ($Action -eq 'status' -or $RunId) {
        if (!$previous) { throw "No request $RunId in slot $slot." }
        if ($Action -eq 'install' -and $previous.job -notin @('install', 'check')) {
            throw 'Select an install or check request.'
        }
        $record = $previous
        $runDirectory = Join-Path $slotDirectory $record.id
        if ($Action -eq 'install' -and $record.state -eq 'passed') {
            Write-Host 'This request already passed.'
            exit 0
        }
        if ($Action -eq 'status' -and $record.state -in @('passed', 'remote-failed', 'abandoned')) {
            Get-Content -LiteralPath (Join-Path $runDirectory 'request.json') -Raw | Write-Host
            if ($record.state -eq 'passed') { exit 0 }
            exit 1
        }
        if ($WorkerRunId) {
            if ($record.workerRunId -or $record.dd) { throw 'An exact remote ID already exists for this request.' }
            $record.workerRunId = $WorkerRunId
        }
        if (!$record.remoteStartedAt) {
            Get-Content -LiteralPath (Join-Path $runDirectory 'request.json') -Raw | Write-Host
            throw "Request $($record.id) stopped before worker submission."
        }
        $result = if ($record.workerRunId) { Read-Result $record }
        $remoteCode = Read-RemoteExit $result
        if ($null -eq $remoteCode) {
            $code = Invoke-Logged $ssh @($aliasName, "$worker status $slot") (Join-Path $slotDirectory 'status.log')
            if ($Abandon -and $record.state -eq 'remote-unknown' -and !$code) {
                if ($WorkerRunId) { $record.workerRunId = $null }
                Save-Finished $record 'abandoned'
                Write-Host "Abandoned local request $($record.id)."
                exit 0
            }
            if ($record.workerRunId) { throw "Worker run $($record.workerRunId) is pending or unknown. Check the same ID again." }
            throw "Native request $($record.id) has no confirmed worker ID. Check worker status (exit $code) and supply -WorkerRunId with -RunId to reconcile it."
        }
        $workerOnly = $record.job -in @('test', 'build')
        if ($workerOnly -or $record.state -eq 'remote-unknown') {
            $record.PSObject.Properties.Remove('error')
            $record.finishedAt = if ($remoteCode) { [DateTime]::UtcNow.ToString('o') }
        }
        if ($remoteCode) { $record.state = 'remote-failed' }
        elseif ($workerOnly -or $record.state -eq 'remote-unknown') {
            $record.state = 'remote-completed'
        }
        Record-Code $record 'remote' $remoteCode
        Save-WorkerLog $record
        if ($remoteCode) { $failureCode = $remoteCode; throw "Worker run $($record.workerRunId) failed. See $runDirectory." }
        try {
            if ($result.artifact -and !(Stage-Engine $record $result)) {
                throw "Worker ZIP is unavailable for $($record.workerRunId)."
            }
        } catch {
            if ($Action -eq 'status' -and $workerOnly) { Save-Failure $record $_.Exception.Message }
            throw
        }
        if ($workerOnly) {
            Save-Finished $record 'passed'
        }
        if ($Action -eq 'status') {
            Get-Content -LiteralPath (Join-Path $runDirectory 'request.json') -Raw | Write-Host
            if ($record.state -ne 'passed') { exit 1 }
            exit 0
        }
        if ($latest -cne $record.id) { throw 'A newer request exists. The ZIP stays staged.' }
        Confirm-Inputs $record
        if ($record.job -eq 'check') {
            $localJob = Start-LocalChecks $record
            Complete-LocalChecks $localJob $record
        }
        Install-Result $record $pointer $result
        $record.PSObject.Properties.Remove('error')
        Save-Finished $record 'passed'
        exit 0
    }

    if ($previous.state -eq 'remote-unknown') {
        throw "Resolve interrupted request $($previous.id) with status before submitting a new run."
    }
    $ddTree = $null
    if (!$NativeOnly) { $ddTree = $pair.daydream }
    if ($Action -in @('build', 'install', 'check') -and !$ddTree) {
        throw 'Pair this checkout with a dedicated Daydream worktree first.'
    }
    $hsPin = Read-CleanCommit $holosphere
    $ddPin = $null
    $workerId = $null
    $id = [guid]::NewGuid().ToString('N')
    if ($ddTree) {
        $ddPin = Read-CleanCommit $ddTree
        $workerId = $id
    }
    $runDirectory = Join-Path $slotDirectory $id
    New-Directory $runDirectory
    $record = [pscustomobject]@{
        id = $id; slot = $slot; job = $Action; holosphere = $holosphere; daydream = $ddTree
        hs = $hsPin; dd = $ddPin; workerRunId = $workerId
        state = 'transferring'; startedAt = [DateTime]::UtcNow.ToString('o')
        remoteStartedAt = $null; packageStagedAt = $null; finishedAt = $null
        exitCodes = [pscustomobject]@{}
    }
    Save-Run $record
    Write-Host "Request $id, slot $slot, job $Action. Logs: $runDirectory"
    Write-Host "Holosphere $hsPin  Daydream $ddPin"
    Write-Text $pointer $id
    if ($Action -eq 'check') {
        if (!(Test-Path -LiteralPath (Join-Path $ddTree.root 'node_modules/.bin/eslint.cmd'))) {
            throw "Install the pinned Daydream dependencies with npm ci --ignore-scripts in '$($ddTree.root)'."
        }
        $localJob = Start-LocalChecks $record
    }
    Send-Commit $holosphere $hsPin Holosphere $record
    if ($ddTree) { Send-Commit $ddTree $ddPin daydream $record }
    Confirm-Inputs $record

    $remoteCommand = "$worker $Action $slot $hsPin"
    if ($ddPin) { $remoteCommand += " $ddPin $id" }
    $record.state = 'remote-unknown'
    $record.remoteStartedAt = [DateTime]::UtcNow.ToString('o')
    Save-Run $record
    $remoteJob = Start-Job -ArgumentList $ssh, $aliasName, $remoteCommand -ScriptBlock {
        param($binary, $target, $command)
        & $binary $target $command 2>&1 | ForEach-Object { $_.ToString() }
        [pscustomobject]@{ stage = 'ssh'; exitCode = $LASTEXITCODE }
    }
    $log = Join-Path $runDirectory 'remote.log'
    $nextProbe = [DateTime]::UtcNow
    $deadline = $nextProbe.AddMinutes($WaitMinutes)
    while ($remoteJob.State -in @('NotStarted', 'Running')) {
        Read-JobOutput $remoteJob $record $log
        if ($localJob) { Read-JobOutput $localJob $record (Join-Path $runDirectory 'daydream-pre.log') }
        if ($Action -eq 'check' -and !$record.packageStagedAt -and [DateTime]::UtcNow -ge $nextProbe) {
            try {
                $intermediate = Read-Result $record -Quiet
                if ($intermediate) { [void](Stage-Engine $record $intermediate -Quiet) }
            } catch {
                [IO.File]::AppendAllText((Join-Path $runDirectory 'sftp.log'), $_.Exception.Message + [Environment]::NewLine)
            }
            $nextProbe = [DateTime]::UtcNow.AddSeconds(5)
        }
        if ([DateTime]::UtcNow -ge $deadline) {
            throw "Laptop wait expired. Reconcile exact request $id with status before submitting again."
        }
        Start-Sleep -Milliseconds 350
    }
    Read-JobOutput $remoteJob $record $log
    if ($record.exitCodes.ssh -eq 255 -or $null -eq $record.exitCodes.ssh) {
        throw "SSH was interrupted. Reconcile exact request $id with status before submitting again."
    }
    $result = Read-Result $record
    $remoteCode = Read-RemoteExit $result
    # SSH can report the unsigned Windows crash code as a signed or truncated exit.
    $sshCode = $record.exitCodes.ssh
    $crashMatch = $remoteCode -gt [int]::MaxValue -and $sshCode -ne 0 -and
        (($sshCode -band [uint32]::MaxValue) -eq $remoteCode -or $sshCode -eq ($remoteCode -band 255))
    if ($null -eq $remoteCode -or ($sshCode -ne $remoteCode -and !$crashMatch)) {
        throw "Missing or inconsistent final worker result for $id. Reconcile with status."
    }
    $record.state = if ($remoteCode) { 'remote-failed' } else { 'remote-completed' }
    Record-Code $record 'remote' $remoteCode
    Save-WorkerLog $record
    if ($remoteCode) { $failureCode = $remoteCode }
    $zipUnavailable = $result.artifact -and !(Stage-Engine $record $result)
    $localError = $null
    if ($localJob) {
        try { Complete-LocalChecks $localJob $record }
        catch { $localError = $_.Exception.Message }
    }
    if ($remoteCode) { throw ("BABUINO failed (exit $remoteCode). See $runDirectory. " + $localError).TrimEnd() }
    if ($localError) { throw $localError }
    if ($zipUnavailable) { throw "Worker ZIP is unavailable for $($record.workerRunId)." }
    if ($Action -in @('install', 'check')) { Install-Result $record $pointer $result }
    Save-Finished $record 'passed'
    Write-Host "Passed $Action for $slot. Evidence: $runDirectory"
} catch {
    if ($record -and $Action -ne 'status') {
        Save-Failure $record $_.Exception.Message
    }
    [Console]::Error.WriteLine($_.Exception.Message)
    # PowerShell exits successfully for a value outside Int32.
    if ($failureCode -gt [int]::MaxValue) { exit 1 }
    exit $failureCode
} finally {
    foreach ($job in @($localJob, $remoteJob)) {
        if ($job) { Remove-Job $job -Force -ErrorAction SilentlyContinue }
    }
    if ($submission) { $submission.Dispose() }
}
