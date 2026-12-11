// Communicator of the cuDSS solver in its distributed (multi-GPU multi-node) mode.
// cuDSS takes the address of a C communicator and keeps it: the communicator of the Fortran
// side is converted here and stored on the heap until cudss_free_comm is called.
#ifdef USE_CUDSS
#include <stdlib.h>
#include <mpi.h>
#include "cudss.h"

// Set the communicator for host and device buffers (comm_c is returned for cudss_free_comm)
void cudss_set_comm(cudssHandle_t handle, cudssData_t data, MPI_Fint *comm_f, void **comm_c, int *status) {

  MPI_Comm *comm = (MPI_Comm *)malloc(sizeof(MPI_Comm));

  *comm   = MPI_Comm_f2c(*comm_f);
  *comm_c = (void *)comm;

  *status = (int)cudssDataSet(handle, data, CUDSS_DATA_COMM_HOST, comm, sizeof(MPI_Comm *));
  if (*status != (int)CUDSS_STATUS_SUCCESS) return;

  *status = (int)cudssDataSet(handle, data, CUDSS_DATA_COMM_DEVICE, comm, sizeof(MPI_Comm *));

  return;
}

// Free the communicator storage (after the cuDSS data object is destroyed)
void cudss_free_comm(void **comm_c) {

  if (*comm_c != NULL) free(*comm_c);
  *comm_c = NULL;

  return;
}
#endif
