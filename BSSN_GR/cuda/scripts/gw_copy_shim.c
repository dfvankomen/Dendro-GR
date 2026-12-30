// LD_PRELOAD shim for test_gw_copy_ranks.sh: every stream poll answers "not
// ready", so the timing of a copy never decides the test. A driver that does
// not poll never calls it.
//   GW_SHIM_FAST_RANK=r   except on rank r, which always answers "ready"
#include <mpi.h>
#include <stdlib.h>

int cudaStreamQuery(void* stream) {
    (void)stream;
    const char* fast = getenv("GW_SHIM_FAST_RANK");
    int rank;
    PMPI_Comm_rank(MPI_COMM_WORLD, &rank);
    // cudaSuccess, cudaErrorNotReady
    return fast && rank == atoi(fast) ? 0 : 600;
}
