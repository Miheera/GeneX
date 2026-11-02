$ErrorActionPreference = 'Stop'

$projectRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
$backendRoot = Join-Path $projectRoot 'backend'
$pythonPath = Join-Path $projectRoot '.venv\Scripts\python.exe'

if (-not (Test-Path -LiteralPath $pythonPath)) {
    $pythonCommand = Get-Command python -ErrorAction SilentlyContinue
    if (-not $pythonCommand) {
        throw 'Python was not found. Install Python 3.10+ and the requirements in backend\requirements.txt.'
    }
    $pythonPath = $pythonCommand.Source
}

$health = $null
try { $health = Invoke-RestMethod -Uri 'http://localhost:8000/health' -TimeoutSec 2 } catch {}

if (-not $health) {
    Start-Process -FilePath $pythonPath `
        -ArgumentList @('-m', 'uvicorn', 'main:app', '--host', '127.0.0.1', '--port', '8000', '--no-access-log') `
        -WorkingDirectory $backendRoot `
        -WindowStyle Hidden

    for ($attempt = 0; $attempt -lt 45; $attempt++) {
        Start-Sleep -Seconds 1
        try {
            $health = Invoke-RestMethod -Uri 'http://localhost:8000/health' -TimeoutSec 2
            break
        } catch {}
    }
}

if (-not $health -or $health.status -ne 'ok') {
    throw 'GenX backend did not become ready. Check that port 8000 is available and Python requirements are installed.'
}

Start-Process 'http://localhost:8000'
