// The CPU half of testInitGridRefMode.cu.
#include "bssnCtx.h"
#include "testInitGridRefMode.h"

Counts initialGridCpu() { return initialGrid<bssn::BSSNCtx>(); }
