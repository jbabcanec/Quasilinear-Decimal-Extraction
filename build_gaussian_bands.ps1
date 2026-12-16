#requires -Version 7.3
param([switch]$Tests)
$ErrorActionPreference='Stop'
$env:PATH='C:\msys64\ucrt64\bin;'+$env:PATH
Push-Location $PSScriptRoot
try {
    $flags=@('-std=c++17','-O3','-march=native','-Wall','-Wextra','-Werror')
    & g++.exe @flags decimal_extract_band.cpp -lgmpxx -lgmp -o extract_gaussian_bands.exe
    if($LASTEXITCODE){throw 'Extractor build failed'}
    & g++.exe @flags -DGAUSSIAN_SHARED decimal_extract_band.cpp -lgmpxx -lgmp -o extract_gaussian_shared.exe
    if($LASTEXITCODE){throw 'Grouped build failed'}
    if($Tests){
        foreach($name in 'band_power','band_components','band_euler','gaussian_groups','gaussian_events','gaussian_bands','gaussian_shared'){
            $exe=Join-Path ([IO.Path]::GetTempPath()) ("check-"+[guid]::NewGuid().ToString()+'.exe')
            try {
                [string[]]$source=if($name -eq 'gaussian_shared'){@('-DGAUSSIAN_SHARED','validation/check_gaussian_bands.cpp')}else{"validation/check_$name.cpp"}
                & g++.exe @flags @source -lgmpxx -lmpfr -lgmp -o $exe
                if($LASTEXITCODE){throw "Test build failed for $name"}
                & $exe
                if($LASTEXITCODE){throw "Test failed for $name"}
            }finally{
                if(Test-Path -LiteralPath $exe){Remove-Item -LiteralPath $exe}
            }
        }
        foreach($arg in @('0','100000001','+1','1.2','1 0','1 1001','1 12 3','1 12 65537')){
            $options=$arg.Split(' ')
            $out=& ./extract_gaussian_bands.exe @options 2>$null
            if($LASTEXITCODE -ne 2 -or $out){throw "Accepted invalid request $arg"}
        }
        Write-Host '8 invalid requests rejected'
        $global:LASTEXITCODE=0
    }
}finally{ Pop-Location }
