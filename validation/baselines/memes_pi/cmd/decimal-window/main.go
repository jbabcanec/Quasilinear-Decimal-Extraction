// Benchmark adapter: calls the unmodified upstream library once, without its
// HTTP/RPC services or caches. POSITION is one-based after the decimal point.
package main

import (
	"encoding/json"
	"flag"
	"fmt"
	"os"
	"runtime"
	"strconv"
	"time"

	"github.com/memes/pi/v2"
)

func main() {
	runtime.GOMAXPROCS(1)
	warmup := flag.Int("warmup", 0, "number of untimed calls before the final call")
	flag.Parse()
	if flag.NArg() != 1 || *warmup < 0 {
		fmt.Fprintln(os.Stderr, "usage: memes_pi [--warmup=K] POSITION (one-based decimal position)")
		os.Exit(2)
	}
	n, err := strconv.ParseInt(flag.Arg(0), 10, 64)
	if err != nil || n < 1 {
		fmt.Fprintln(os.Stderr, "POSITION must be a positive integer")
		os.Exit(2)
	}
	warmStart := time.Now()
	for i := 0; i < *warmup; i++ {
		// No returned digits are passed to the next call. The upstream function
		// has no digit cache or state that is reused by subsequent calls.
		result := pi.BBPDigits(n - 1)
		runtime.KeepAlive(result)
	}
	warmSeconds := time.Since(warmStart).Seconds()
	start := time.Now()
	result := pi.BBPDigits(n - 1)
	kernelSeconds := time.Since(start).Seconds()
	fmt.Println(result)
	stats := map[string]any{
		"kernel_seconds": kernelSeconds,
		"warmup":         *warmup,
		"warmup_seconds": warmSeconds,
		"position":       n,
		"computed_width": 9,
		"gomaxprocs":     runtime.GOMAXPROCS(0),
	}
	if err := json.NewEncoder(os.Stderr).Encode(stats); err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
}
