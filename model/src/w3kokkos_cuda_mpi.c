/* SPDX-License-Identifier: LGPL-3.0-or-later */
/* Device pointers stay opaque to Fortran and are passed directly to MPI C. */
#include <mpi.h>
#ifdef OMPI_MAJOR_VERSION
#include <mpi-ext.h>
#endif
#include <stdlib.h>

int ww_xyp3_mpi_cuda_aware(void) {
#if defined(MPIX_CUDA_AWARE_SUPPORT) && MPIX_CUDA_AWARE_SUPPORT
  return MPIX_Query_cuda_support();
#else
  return 0;
#endif
}

int ww_xyp3_mpi_exchange_device(int comm_f, int rank, int nranks, int tag,
                               const void *send_buffer, const int *soff, const int *scnt,
                               void *recv_buffer, const int *roff, const int *rcnt) {
  const float *send = send_buffer;
  float *recv = recv_buffer;
  MPI_Comm comm = MPI_Comm_f2c((MPI_Fint)comm_f);
  MPI_Request *requests = calloc(2 * (size_t)nranks, sizeof(*requests));
  if (!requests) return MPI_ERR_NO_MEM;
  int error = MPI_SUCCESS;
  int count = 0;
  for (int peer = 0; peer < nranks; ++peer) {
    if (peer == rank || rcnt[peer] == 0) continue;
    error = MPI_Irecv(recv + roff[peer], rcnt[peer], MPI_FLOAT, peer, tag, comm, &requests[count]);
    if (error != MPI_SUCCESS) break;
    ++count;
  }
  if (error == MPI_SUCCESS) {
    for (int peer = 0; peer < nranks; ++peer) {
      if (peer == rank || scnt[peer] == 0) continue;
      error = MPI_Isend(send + soff[peer], scnt[peer], MPI_FLOAT, peer, tag, comm, &requests[count]);
      if (error != MPI_SUCCESS) break;
      ++count;
    }
  }
  if (error == MPI_SUCCESS && count)
    error = MPI_Waitall(count, requests, MPI_STATUSES_IGNORE);
  if (error != MPI_SUCCESS && count)
    MPI_Abort(comm, error); /* Requests may still refer to the exchange buffers. */
  free(requests);
  return error;
}
