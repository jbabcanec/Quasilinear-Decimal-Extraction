# memes/pi direct-decimal baseline

`pi.go` is the unmodified `v2/pi.go` from
[`memes/pi` commit `7eab76e1f855d0a7bf80f8dfb7835bfc92c404ce`](https://github.com/memes/pi/tree/7eab76e1f855d0a7bf80f8dfb7835bfc92c404ce).
Its MIT license is retained. The upstream source credits Bellard's earlier
`pi.c` recurrence. It returns nine decimal digits directly using modular sums;
it does not compute or consult a prefix of pi. Its upstream comments do not
guarantee accuracy or efficiency, so every benchmark result needs an independent
digit check.

The adapter in `cmd/decimal-window/main.go` invokes `pi.BBPDigits(N - 1)` once
by default, translating a **one-based position after the decimal point** into
the library's zero-based offset. It prints exactly nine digits on stdout, then
JSON statistics on stderr. It sets `GOMAXPROCS(1)`. A benchmark harness can also
restrict the process to one Windows logical processor to prevent runtime helper
threads from executing on multiple cores.

`--warmup=K` performs K independent calls before measuring the final call and
reports their elapsed time separately. No returned digits enter another call.
The function has no digit cache. For a fresh-process measurement, use the
default `--warmup=0`.

The upstream library's only non-standard import is `github.com/go-logr/logr`.
The default logger discards messages. The minimal `go.mod` pins the same v1.4.4
as the upstream module; the dependency's upstream `go.sum` hashes were checked
by Go during vendoring. `vendor/` permits subsequent offline builds. The
original module and checksum files are retained as `go.mod.upstream` and
`go.sum.upstream`. HTTP, RPC, telemetry, caches, and other service code were
not imported into this benchmark executable.

The prepared executable uses the official portable Go 1.27.3 Windows/amd64
toolchain, whose archive SHA-256 was verified against `https://go.dev/dl/?mode=json`.
Its archive, executable, source, and vendor hashes are recorded in
`provenance.json`. The toolchain lives under the ignored workspace `tmp/`
directory and does not modify a system installation. `GOAMD64=v3` enables the
AMD64 feature level supported by this benchmark's Ryzen 7 5700.

From this directory, with the portable toolchain executable selected:

```powershell
$env:GOTOOLCHAIN = 'local'
$env:GOAMD64 = 'v3'
$env:CGO_ENABLED = '0'
$env:GOMAXPROCS = '1'
& $goExe build -p=1 -trimpath -buildvcs=false -mod=vendor -o $outputExe ./cmd/decimal-window
& $outputExe --warmup=0 100000
```

`-buildvcs=false` avoids embedding the enclosing benchmark repository's commit
as if it were the external library's provenance. Arithmetic source, prime
selection, precision, and logging calls were not edited.
