package main

import (
	"flag"
	"fmt"
	"os"
	"path/filepath"
)

// Result paths are relative to the invocation directory unless overridden.
func resultPath(name string) string {
	dir := os.Getenv("CKKSOPT_RESULTS")
	if dir == "" {
		dir = filepath.Join("build", "results")
	}
	return filepath.Join(dir, name)
}

func main() {
	mode := flag.String("mode", "", "Mode: ablation | ablation16 | matched16 | public | crossparam | bench | isolated | n65536 | all")
	keys := flag.Int("keys", 2, "Number of independent keys")
	trials := flag.Int("trials", 10, "Number of benchmark trials per key")
	warmup := flag.Int("warmup", 2, "Warmup trials for isolated mode")
	arm := flag.String("arm", "R1_stock", "Arm name for isolated/n65536 mode")
	seed := flag.Int("seed", 1, "Key index / seed for isolated/n65536 mode")
	outCSV := flag.String("out", "", "Output CSV path for isolated/n65536 mode")
	metaJSON := flag.String("meta", "", "Output meta JSON path for isolated/n65536 mode")
	flag.Parse()
	if *mode == "" {
		flag.Usage()
		return
	}
	if *keys < 1 || *trials < 1 || *warmup < 0 {
		fmt.Fprintln(os.Stderr, "keys and trials must be positive and warmup must be nonnegative")
		os.Exit(2)
	}
	if (*mode == "isolated" || *mode == "n65536") && *outCSV == "" {
		fmt.Fprintln(os.Stderr, "use -out for isolated measurements")
		os.Exit(2)
	}
	must(os.MkdirAll(resultPath(""), 0755))

	switch *mode {
	case "ablation":
		runAblation(*keys, 2, 2)
	case "public":
		exportPublic()
	case "ablation16":
		runAblation(*keys, 2, 4)
	case "matched16":
		runAblation(*keys, 4, 4)
	case "crossparam":
		runCrossParam()
	case "bench":
		runBench(*keys, *trials)
	case "isolated":
		runIsolated(*arm, *seed, *trials, *warmup, *outCSV, *metaJSON)
	case "n65536":
		runN65536(*arm, *seed, *trials, *warmup, *outCSV, *metaJSON)
	case "all":
		runCrossParam()
		runAblation(*keys, 2, 2)
		runBench(*keys, *trials)
	default:
		fmt.Fprintf(os.Stderr, "unknown mode: %s\n", *mode)
		os.Exit(1)
	}
}
