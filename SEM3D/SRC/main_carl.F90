!! MPMD entry point for SEM3D in CArl Time-PH coupling mode (sem3d_carl.exe)
!! on branch openacc-stable-carl (MI250X OpenACC GPU + CPU).
!! Handshake with CArl_PH_persistent_mf / CArl_PH_nonlinear_ssi is FROZEN:
!!   color 0 = CArl (libMesh A + interface CG)
!!   color 1 = SEM3D (crust B)
!!   tag 777 = CArl <-> SEM3D intercommunicator
!! GPU device pinning uses the SEM3D node-local rank (after MPI_Comm_split) so
!! MPMD co-located CPU ranks never shift SEM3D's GPU index out of range.
program SEM3D_CARL
    use iso_c_binding, only : c_char, c_int, c_null_char
    use sem_mpi
    use semdatafiles
    use drive_sem
    use mcarl, only : carl_set_intercomm
    implicit none

    interface
        integer(c_int) function c_chdir(path) bind(C, name="chdir")
            import :: c_char, c_int
            character(kind=c_char), intent(in) :: path(*)
        end function c_chdir
    end interface

    character(Len=MAX_FILE_SIZE), parameter :: p_param = "."
    character(Len=MAX_FILE_SIZE), parameter :: p_traces = "./traces"
    character(Len=MAX_FILE_SIZE), parameter :: p_results = "./res"
    character(Len=MAX_FILE_SIZE), parameter :: p_data = "."
    character(Len=MAX_FILE_SIZE), parameter :: p_prot = "./prot"
    character(Len=MAX_FILE_SIZE), parameter :: p_mat = "./mat"
    character(Len=MAX_FILE_SIZE), parameter :: p_mirror = "./mirror"

    integer :: ierr, wrank, wsize, srank, local_srank, carl_leader, sem_leader
    type(MPI_Comm) :: sem_comm, inter_comm, node_comm
    character(len=1024) :: workdir
    integer(c_int) :: rc

    call MPI_Init(ierr)
    call MPI_Comm_rank(MPI_COMM_WORLD, wrank, ierr)
    call MPI_Comm_size(MPI_COMM_WORLD, wsize, ierr)

    if (command_argument_count() >= 1) then
        call get_command_argument(1, workdir)
        rc = c_chdir(trim(workdir)//c_null_char)
        if (rc /= 0) then
            write(*,'(a,i0,2a)') "[carl-mpmd] rank ", wrank, " ERROR: chdir failed: ", trim(workdir)
            call MPI_Abort(MPI_COMM_WORLD, 8)
        end if
    end if

    ! Color 1 = SEM3D; symmetric leader discovery with CArl (color 0) — FROZEN protocol
    call MPI_Comm_split(MPI_COMM_WORLD, 1, wrank, sem_comm, ierr)
    call MPI_Allreduce(wsize, carl_leader, 1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
    call MPI_Allreduce(wrank, sem_leader,  1, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, ierr)
    call MPI_Intercomm_create(sem_comm, 0, MPI_COMM_WORLD, carl_leader, 777, inter_comm, ierr)

    ! Pin OpenACC GPU using node-local rank within sem_comm only
    call MPI_Comm_split_type(sem_comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, node_comm, ierr)
    call MPI_Comm_rank(node_comm, local_srank, ierr)
    call MPI_Comm_free(node_comm, ierr)
    call acc_init_rank(local_srank)

    call carl_set_intercomm(inter_comm)
    call init_sem_path(p_param, p_traces, p_results, p_data, p_prot, p_mat, p_mirror)
    call sem(carl_leader, sem_comm, MPI_COMM_WORLD)

    call MPI_Barrier(sem_comm, ierr)
    call MPI_Comm_rank(sem_comm, srank, ierr)
    if (srank == 0) write(*,*) "[carl-mpmd] SEM3D finished cleanly"

    call MPI_Comm_free(inter_comm, ierr)
    call MPI_Comm_free(sem_comm, ierr)
    call MPI_Finalize(ierr)
end program SEM3D_CARL
