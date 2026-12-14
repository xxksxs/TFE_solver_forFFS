$ErrorActionPreference = 'Stop'

$root = Split-Path -Parent $PSScriptRoot
$workDir = Join-Path $root 'tmp\wcawe_project_intro'
$powerPoint = $null
$presentation = $null

try {
    $powerPoint = New-Object -ComObject PowerPoint.Application
    $presentation = $powerPoint.Presentations.Add(0)

    Get-ChildItem -LiteralPath $workDir -Filter '*.svg' | ForEach-Object {
        $svgText = Get-Content -LiteralPath $_.FullName -Raw
        if ($svgText -notmatch 'width="([0-9.]+)"\s+height="([0-9.]+)"') {
            throw "Cannot read SVG dimensions: $($_.FullName)"
        }

        $widthPx = [int][double]$Matches[1]
        $heightPx = [int][double]$Matches[2]
        $presentation.PageSetup.SlideWidth = $widthPx * 72.0 / 96.0
        $presentation.PageSetup.SlideHeight = $heightPx * 72.0 / 96.0

        $slide = $presentation.Slides.Add($presentation.Slides.Count + 1, 12)
        $slide.FollowMasterBackground = 0
        $slide.Background.Fill.ForeColor.RGB = 16777215
        $shape = $slide.Shapes.AddPicture($_.FullName, 0, -1, 0, 0, $presentation.PageSetup.SlideWidth, $presentation.PageSetup.SlideHeight)

        $pngPath = [System.IO.Path]::ChangeExtension($_.FullName, '.png')
        $slide.Export($pngPath, 'PNG', $widthPx, $heightPx)
        $slide.Delete()
    }
}
finally {
    if ($presentation) {
        $presentation.Close()
        [void][System.Runtime.InteropServices.Marshal]::ReleaseComObject($presentation)
    }
    if ($powerPoint) {
        $powerPoint.Quit()
        [void][System.Runtime.InteropServices.Marshal]::ReleaseComObject($powerPoint)
    }
    [GC]::Collect()
    [GC]::WaitForPendingFinalizers()
}
