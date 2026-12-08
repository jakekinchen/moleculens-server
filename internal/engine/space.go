package engine

import (
	"fmt"
	"syscall"
)

// StorageReserve keeps the API and small jobs usable while a large worker owns
// its scratch allocation. Each worker separately requires its full attempt budget
// plus this reserve before claiming. The VPS profile runs one large worker and
// one 1-GiB worker; provision additional reserve for additional large workers.
const StorageReserve uint64 = 2 << 30

func SpaceStats(root string) (free, total uint64, err error) {
	var s syscall.Statfs_t
	if err = syscall.Statfs(root, &s); err != nil {
		return 0, 0, err
	}
	return uint64(s.Bavail) * uint64(s.Bsize), uint64(s.Blocks) * uint64(s.Bsize), nil
}

func CheckSpace(root string) error {
	return checkSpace(root, StorageReserve)
}

func checkSpace(root string, required uint64) error {
	free, _, err := SpaceStats(root)
	if err != nil {
		return err
	}
	if free < required {
		return fmt.Errorf("artifact filesystem has less than %d MiB free", required>>20)
	}
	return nil
}
