//go:build !windows

package main

import (
	"runtime"
	"syscall"
)

func maxRSSBytes() int64 {
	var ru syscall.Rusage
	must(syscall.Getrusage(syscall.RUSAGE_SELF, &ru))
	// Linux reports KiB. Darwin reports bytes.
	if runtime.GOOS == "linux" {
		return int64(ru.Maxrss) * 1024
	}
	return int64(ru.Maxrss)
}
