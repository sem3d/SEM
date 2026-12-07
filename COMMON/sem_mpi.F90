!! This file is part of SEM
!!
!! Copyright CEA, ECP, IPGP
!!
!>
!! stub mpi module that either use the real mpi module or a fake one
!!
!<
#include "optims.h"

module sem_mpi
#ifdef __MPI
    use mpi_f08
#ifdef SINGLEPRECISION
    type(MPI_datatype), parameter :: MPI_REAL_FPP=MPI_REAL
#else
    type(MPI_datatype), parameter :: MPI_REAL_FPP=MPI_DOUBLE_PRECISION
#endif

    INTERFACE MPI_Allreduce_inp
        MODULE PROCEDURE MPI_Allreduce_inp_i1
    END INTERFACE

#else
    use fake_mpi
    integer, parameter :: MPI_REAL_FPP=3
#endif

contains

    subroutine acc_init_rank(local_rank)
#if (defined(_OPENACC) || defined(OPENACC)) && defined(__MPI)
        use openacc
#endif
        integer, intent(in) :: local_rank
#if (defined(_OPENACC) || defined(OPENACC)) && defined(__MPI)
        integer(acc_device_kind) :: devtype
        integer :: ndev, devid
        devtype = acc_get_device_type()
        ndev = acc_get_num_devices(devtype)
        if (ndev > 0) then
            devid = mod(max(local_rank, 0), ndev)
            call acc_set_device_num(devid, devtype)
        end if
#endif
    end subroutine acc_init_rank

    subroutine acc_init()
#if (defined(_OPENACC) || defined(OPENACC)) && defined(__MPI)
        character(len=16) :: local_rank_env
        integer :: status, local_rank
        ! Use the environment variable set by Slurm, as MPI_Comm_rank cannot be used here
        ! since this routine is used BEFORE the initialisation of MPI
        call get_environment_variable(name="SLURM_LOCALID", value=local_rank_env, status=status)
        if (status /= 0) then
            call get_environment_variable(name="OMPI_COMM_WORLD_LOCAL_RANK", value=local_rank_env, status=status)
        end if
        if (status == 0) then
            read(local_rank_env, *) local_rank
            call acc_init_rank(local_rank)
        else
            call acc_init_rank(0)
        end if
#endif
    end subroutine acc_init

#ifdef __MPI
    subroutine MPI_Allreduce_inp_i1 (recvbuf, long, type, op, comm, ierr)
        implicit none

        integer, intent(in) :: long
        type(MPI_datatype), intent(in) :: type
        type(MPI_Op), intent(in) :: op
        type(MPI_Comm), intent(in) :: comm
        integer, intent(inout) :: ierr
        integer, intent(inout) :: recvbuf
        call MPI_Allreduce(MPI_IN_PLACE, recvbuf, long, type, op, comm, ierr)
    end subroutine MPI_Allreduce_inp_i1
#endif
end module sem_mpi
