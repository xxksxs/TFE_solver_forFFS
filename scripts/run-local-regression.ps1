[CmdletBinding()]
param(
    [ValidateSet('native', 'mkl', 'mumps', 'mkl-mumps')]
    [string[]]$Profile = @('native'),
    [ValidateSet('Debug', 'Release')]
    [string[]]$Configuration = @('Release'),
    [string]$BuildRoot,
    [string]$DependencyCache,
    [string]$MklDir,
    [string]$NinjaPath,
    [string]$PythonExecutable,
    [ValidateSet('Ninja', 'Visual Studio 17 2022', 'Visual Studio 18 2026')]
    [string]$Generator = 'Ninja',
    [ValidateSet('quick', 'all', 'full')]
    [string]$Suite = 'all',
    [string]$BenchmarkRoot,
    [string]$NativeSolver,
    [string]$SmokeScript,
    [ValidateRange(1, 256)]
    [int]$Jobs = 4
)

$ErrorActionPreference = 'Stop'
$source = (Get-Item -LiteralPath (Join-Path $PSScriptRoot '..')).FullName
if (-not $BuildRoot) {
    $BuildRoot = Join-Path $source 'build/local-regression'
}
$BuildRoot = $ExecutionContext.SessionState.Path.GetUnresolvedProviderPathFromPSPath($BuildRoot)

$dependencyArgs = @()
if ($DependencyCache) {
    $dependencyArgs += '-C', (Resolve-Path -LiteralPath $DependencyCache).ProviderPath
}
if ($PythonExecutable) {
    $pythonPath = (Resolve-Path -LiteralPath $PythonExecutable).ProviderPath
    if (-not (Test-Path -LiteralPath $pythonPath -PathType Leaf)) {
        throw 'PythonExecutable must refer to an interpreter file.'
    }
    $dependencyArgs += "-DPython3_EXECUTABLE:FILEPATH=$pythonPath"
}
if (-not $NinjaPath -and $env:VSINSTALLDIR -and -not (Get-Command ninja -ErrorAction SilentlyContinue)) {
    $candidate = Join-Path $env:VSINSTALLDIR 'Common7/IDE/CommonExtensions/Microsoft/CMake/Ninja/ninja.exe'
    if (Test-Path -LiteralPath $candidate) {
        $NinjaPath = $candidate
    }
}
if ($Generator -eq 'Ninja' -and $NinjaPath) {
    $dependencyArgs += "-DCMAKE_MAKE_PROGRAM:FILEPATH=$((Resolve-Path -LiteralPath $NinjaPath).ProviderPath)"
}
if ($SmokeScript) {
    $SmokeScript = (Resolve-Path -LiteralPath $SmokeScript).ProviderPath
}

$generatorArgs = @('-G', $Generator)
$testArgs = @('--output-on-failure', '--no-tests=error')
$multiConfig = $Generator -ne 'Ninja'
if ($multiConfig) { $generatorArgs += @('-A', 'x64') }
if ($Suite -eq 'quick') { $testArgs += @('-L', 'quick') }
if ($Suite -ne 'full' -and ($BenchmarkRoot -or $NativeSolver)) {
    throw 'BenchmarkRoot and NativeSolver require -Suite full.'
}
foreach ($backend in $Profile) {
    $useMkl = if ($backend -in 'native', 'mumps') { 'OFF' } else { 'ON' }
    $useMumps = if ($backend -in 'mkl-mumps', 'mumps') { 'ON' } else { 'OFF' }
    $mklArgs = @()
    if ($useMkl -eq 'ON' -and $PSBoundParameters.ContainsKey('MklDir')) {
        if ([string]::IsNullOrWhiteSpace($MklDir) -or -not (Test-Path -LiteralPath $MklDir -PathType Container)) {
            throw "MklDir must refer to a oneMKL package directory: '$MklDir'"
        }
        $mklArgs += "-DMKL_DIR:PATH=$((Resolve-Path -LiteralPath $MklDir).ProviderPath)"
    }
    foreach ($config in $Configuration) {
        $suffix = if ($multiConfig) { '-' + ($Generator -replace ' ', '-') } else { '' }
        $build = Join-Path $BuildRoot "$backend-$config$suffix"
        $nodeTests = if ($Suite -eq 'full' -and $useMkl -eq 'ON') { 'ON' } else { 'OFF' }
        Write-Host "Building $backend / $config in $build"
        $profileArgs = @(
            '-DBUILD_TESTING=ON'
            '-DBPFEM_PYTHON_TESTS=ON'
            "-DBPFEM_INTEGRATION_TESTS=$nodeTests"
            "-DBPFEM_USE_MKL=$useMkl"
            "-DBPFEM_REQUIRE_MKL=$useMkl"
            "-DBPFEM_USE_MUMPS=$useMumps"
        )
        if (-not $multiConfig) { $profileArgs += "-DCMAKE_BUILD_TYPE=$config" }
        if ($nodeTests -eq 'ON') {
            $bench = if ($BenchmarkRoot) { (Resolve-Path -LiteralPath $BenchmarkRoot).ProviderPath } else { '' }
            $native = if ($NativeSolver) { (Resolve-Path -LiteralPath $NativeSolver).ProviderPath } else { '' }
            $profileArgs += @("-DBPFEM_BENCHMARK_ROOT:PATH=$bench", "-DBPFEM_NATIVE_SOLVER:FILEPATH=$native")
        }
        & cmake -S $source -B $build @generatorArgs @dependencyArgs @mklArgs @profileArgs
        if ($LASTEXITCODE -ne 0) { throw "CMake configure failed for $backend / $config" }

        & cmake --build $build --parallel $Jobs --config $config
        if ($LASTEXITCODE -ne 0) { throw "Build failed for $backend / $config" }

        & ctest --test-dir $build -C $config @testArgs
        if ($LASTEXITCODE -ne 0) { throw "CTest failed for $backend / $config" }

        if ($SmokeScript) {
            $exeName = if ($env:OS -eq 'Windows_NT') { 'bp_fem_solver.exe' } else { 'bp_fem_solver' }
            $bin = if ($multiConfig) { Join-Path $build $config } else { $build }
            $solver = Join-Path $bin $exeName
            $smokeOutput = Join-Path $build 'smoke'
            New-Item -ItemType Directory -Path $smokeOutput -Force | Out-Null
            $LASTEXITCODE = 0
            & $SmokeScript -SolverPath $solver -OutputDir $smokeOutput -BackendProfile $backend
            if (-not $? -or $LASTEXITCODE -ne 0) { throw "CLI smoke test failed for $backend / $config" }
        }
    }
}
