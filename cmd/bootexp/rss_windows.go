package main

import (
	"syscall"
	"unsafe"
)

// Windows reports peak working set in bytes. Sample it once after all trials.
func maxRSSBytes() int64 {
	type processMemoryCounters struct {
		Size, PageFaultCount                     uint32
		PeakWorkingSetSize, WorkingSetSize       uintptr
		PeakPaged, Paged, PeakNonPaged, NonPaged uintptr
		PagefileUsage, PeakPagefileUsage         uintptr
	}
	var c processMemoryCounters
	c.Size = uint32(unsafe.Sizeof(c))
	process, err := syscall.GetCurrentProcess()
	must(err)
	getInfo := syscall.NewLazyDLL("kernel32.dll").NewProc("K32GetProcessMemoryInfo")
	ok, _, err := getInfo.Call(uintptr(process), uintptr(unsafe.Pointer(&c)), uintptr(c.Size))
	if ok == 0 {
		panic(err)
	}
	return int64(c.PeakWorkingSetSize)
}
