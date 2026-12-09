!! Non-intrusive CArl Time-PH (V2) entry point for SEM3D (sem3d_carl_v2.exe).
!! Supports both persistent MPMD (--transport mpmd) and atomic file spool
!! (--transport file:<dir>) with zero coupling matrices C_B in SEM3D.
!!
!! Usage:
!!   sem3d_carl_v2.exe <workdir> [--transport mpmd|file:<dir>|none] [--dt <val>]
program SEM3D_CARL_V2
  use iso_c_binding, only : c_char, c_int, c_double, c_null_char
  use sem_mpi
  use semdatafiles
  use drive_sem
  use carl_ph_client_f, only : carl_init, carl_finalize
  use carl_state_sem3d, only : carl_sem3d_set_dt, carl_sem3d_finalize
  implicit none

  interface
    integer(c_int) function c_chdir(path) bind(C, name="chdir")
      import :: c_char, c_int
      character(kind=c_char), intent(in) :: path(*)
    end function c_chdir
  end interface

  character(Len=MAX_FILE_SIZE), parameter :: p_param   = "."
  character(Len=MAX_FILE_SIZE), parameter :: p_traces  = "./traces"
  character(Len=MAX_FILE_SIZE), parameter :: p_results = "./res"
  character(Len=MAX_FILE_SIZE), parameter :: p_data    = "."
  character(Len=MAX_FILE_SIZE), parameter :: p_prot    = "./prot"
  character(Len=MAX_FILE_SIZE), parameter :: p_mat     = "./mat"
  character(Len=MAX_FILE_SIZE), parameter :: p_mirror  = "./mirror"

  integer :: ierr, wrank, srank, local_srank, hc_f, nargs, ia
  type(MPI_Comm) :: sem_comm, node_comm
  character(len=1024) :: arg, workdir, transport
  real(c_double) :: dt_val
  integer(c_int) :: rc

  call MPI_Init(ierr)
  call MPI_Comm_rank(MPI_COMM_WORLD, wrank, ierr)

  workdir   = ""
  transport = "mpmd"
  dt_val    = -1.0_c_double

  nargs = command_argument_count()
  ia = 1
  do while (ia <= nargs)
    call get_command_argument(ia, arg)
    if (trim(arg) == "--transport" .and. ia < nargs) then
      ia = ia + 1
      call get_command_argument(ia, transport)
    else if (trim(arg) == "--dt" .and. ia < nargs) then
      ia = ia + 1
      call get_command_argument(ia, arg)
      read(arg, *) dt_val
    else if (len_trim(workdir) == 0) then
      workdir = arg
    end if
    ia = ia + 1
  end do

  if (len_trim(workdir) > 0) then
    rc = c_chdir(trim(workdir)//c_null_char)
    if (rc /= 0) then
      write(*,'(a,i0,2a)') "[carl-v2] rank ", wrank, " ERROR: chdir failed: ", trim(workdir)
      call MPI_Abort(MPI_COMM_WORLD, 8, ierr)
    end if
  end if
  if (dt_val > 0.0_c_double) call carl_sem3d_set_dt(dt_val)

  ! V2 client init: model_id = 2 (SEM3D), splits world cleanly into sem_comm
  call carl_init(MPI_COMM_WORLD%MPI_VAL, 2, hc_f, trim(transport))
  sem_comm%MPI_VAL = hc_f

  ! Pin OpenACC GPU using node-local rank within sem_comm only
  call MPI_Comm_split_type(sem_comm, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, node_comm, ierr)
  call MPI_Comm_rank(node_comm, local_srank, ierr)
  call MPI_Comm_free(node_comm, ierr)
  call acc_init_rank(local_srank)

  call init_sem_path(p_param, p_traces, p_results, p_data, p_prot, p_mat, p_mirror)
  call sem(-1, sem_comm, sem_comm)

  call MPI_Comm_rank(sem_comm, srank, ierr)
  call carl_sem3d_finalize()
  call carl_finalize()
  if (srank == 0) write(*,*) "[carl-v2] SEM3D finished cleanly"

  call MPI_Finalize(ierr)
end program SEM3D_CARL_V2
