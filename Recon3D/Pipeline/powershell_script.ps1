$pythonScript = "Recon3D\Pipeline\pipeline.py"
$condaEnv = "ENVIRONMENT_NAME" # Replace with your actual conda environment name
$memoryThresholdMB = 52428 * 1024 # 80% of 64 GB

function Kill-PythonProcesses {
    Write-Host "Killing all Python processes..."
    Get-Process -Name "python" -ErrorAction SilentlyContinue | Stop-Process -Force
}

function Start-PythonScript {
    Write-Host "Starting Python script in background..."
    Start-Process -FilePath "conda" `
        -ArgumentList "run", "-n", $condaEnv, "python", $pythonScript `
        -WorkingDirectory "YOUR_WORKING_DIRECTORY" `
        -NoNewWindow -PassThru | Out-Null
}

while ($true) {
    Start-PythonScript

    while ($true) {
        Start-Sleep -Seconds 10

        $usedMemory = (Get-CimInstance Win32_OperatingSystem).TotalVisibleMemorySize - `
                      (Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory

        if ($usedMemory -gt $memoryThresholdMB) {
            Write-Host "`n*** Memory threshold exceeded. Restarting Python script... ***"
            Kill-PythonProcesses
            break
        }

        $pythonRunning = Get-Process -Name "python" -ErrorAction SilentlyContinue
        if (-not $pythonRunning) {
            Write-Host "`n Python script finished. Assuming all tasks are complete."
            exit 0
        }
    }

    Start-Sleep -Seconds 5
}