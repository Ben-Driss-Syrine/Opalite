# Generate large FASTQ test file for benchmarking
param(
    [int]$SizeMB = 100,  # Default 100MB, use 1000 for 1GB
    [string]$OutputFile = "test_data\test_large.fastq"
)

Write-Host "Generating $SizeMB MB test FASTQ file..."

# DNA bases
$bases = @('A', 'C', 'G', 'T')

# Quality scores (Phred+33, high quality)
$quals = @('I', 'H', 'G', 'F', 'E', 'D', 'C', 'B', 'A', '@', '?', '>')

# Calculate number of records needed
$readLength = 150  # bases per read
$bytesPerRecord = 4 + 20 + 1 + $readLength + 1 + 1 + 1 + $readLength + 1  # @ID + seq + + + qual + newlines
$recordsNeeded = [math]::Ceiling(($SizeMB * 1024 * 1024) / $bytesPerRecord)

Write-Host "Generating $recordsNeeded records..."

$random = New-Object System.Random
$outputPath = Join-Path $PSScriptRoot $OutputFile

# Create output directory if needed
$outputDir = Split-Path $outputPath -Parent
if (-not (Test-Path $outputDir)) {
    New-Item -ItemType Directory -Path $outputDir -Force | Out-Null
}

# Generate file
$sw = [System.IO.StreamWriter]::new($outputPath, $false, [System.Text.Encoding]::ASCII)

try {
    for ($i = 0; $i -lt $recordsNeeded; $i++) {
        # Progress
        if ($i % 10000 -eq 0) {
            $pct = [math]::Round(($i / $recordsNeeded) * 100, 1)
            Write-Host "`rProgress: $pct% ($i / $recordsNeeded records)" -NoNewline
        }
        
        # Generate sequence ID
        $sw.WriteLine("@SEQ_ID_$i")
        
        # Generate random DNA sequence
        $seq = -join (1..$readLength | ForEach-Object { $bases[$random.Next(4)] })
        $sw.WriteLine($seq)
        
        # Separator
        $sw.WriteLine("+")
        
        # Generate quality scores
        $qual = -join (1..$readLength | ForEach-Object { $quals[$random.Next($quals.Length)] })
        $sw.WriteLine($qual)
    }
} finally {
    $sw.Close()
}

Write-Host "`nDone!"
$fileInfo = Get-Item $outputPath
$sizeMB = [math]::Round($fileInfo.Length / 1MB, 2)
Write-Host "Generated file: $outputPath"
Write-Host "Size: $sizeMB MB ($($fileInfo.Length) bytes)"
Write-Host "Records: $recordsNeeded"
Write-Host ""
Write-Host "Run benchmark with:"
Write-Host "  .\target\release\opalite_benchmark.exe --input $OutputFile"
