!
! Copyright or © or Copr. Marco Pala (December 27, 2026)
! DPIA, University of Udine, Italy
! e-mail: marco.pala@uniud.it
!
! This software is a computer program whose purpose is
! to perform self-consistent simulations of nanosystems with
! the non-equilibrium Green's function method.
!
! This file is distributed under the terms of the GNU General Public License.
! See the file 'License' in https://www.gnu.org/licenses/gpl-3.0.txt
!
! The fact that you are presently reading this means that you have had
! knowledge of the license and that you accept its terms.
!
!
! Green-Tea MPI version
!
module parallel_t
  use mpi
  use iso_fortran_env, only: int64, real64, output_unit, error_unit
  use omp_lib, only: omp_get_max_threads, omp_in_parallel, omp_set_dynamic
  implicit none
  private
  public :: gt_rank, gt_nproc, gt_root, gt_threads, gt_init, gt_finalize, gt_abort
  public :: gt_bounds, gt_halo_bounds, gt_pair_ranges, gt_exchange_halo
  public :: gt_sum_all, sum_root_real, sum_root_complex, sum_root_integer, gt_bcast
  integer :: gt_rank=0, gt_nproc=1, gt_threads=1
  logical :: gt_root=.true.
  integer(int64), parameter :: chunk=16777216_int64 ! MPI LP64 count limit, bounded chunks
contains
  subroutine gt_init()
    integer :: ierr, provided
    character(64) :: logfile
    call MPI_Init_thread(MPI_THREAD_FUNNELED,provided,ierr)
    if(ierr/=MPI_SUCCESS) error stop 'MPI_Init_thread failed'
    call MPI_Comm_rank(MPI_COMM_WORLD,gt_rank,ierr)
    call MPI_Comm_size(MPI_COMM_WORLD,gt_nproc,ierr)
    gt_root=gt_rank==0
    if(provided<MPI_THREAD_FUNNELED) call gt_abort('MPI_THREAD_FUNNELED unavailable')
    gt_threads=max(1,omp_get_max_threads())
    call omp_set_dynamic(.false.)
    !! Keep stdout of rank 0 compatible with original regression log.
    !if(.not.gt_root)then
    !   write(logfile,'(a,i0,a)') 'mpi_rank_',gt_rank,'.log'
    !   open(unit=output_unit,file=trim(logfile),status='replace',action='write')
    !endif
    write(*,*) 'Green-Tea MPI version: rank, ranks, OMP cap =',gt_rank,gt_nproc,gt_threads
  end subroutine

  subroutine gt_finalize()
    integer :: ierr
    flush(output_unit)
    call MPI_Finalize(ierr)
  end subroutine

  subroutine gt_abort(message)
    character(*), intent(in) :: message
    integer :: ierr
    write(error_unit,*) 'MPI error, rank',gt_rank,': ',message
    if(omp_in_parallel()) error stop 1
    call MPI_Abort(MPI_COMM_WORLD,1,ierr)
    error stop 1
  end subroutine

  pure subroutine gt_bounds(n,p,r,lo,hi)
    integer,intent(in):: n,p,r
    integer,intent(out):: lo,hi
    integer :: q, rem
    q=n/p; rem=mod(n,p)
    lo=1+r*q+min(r,rem)
    hi=lo+q-1
    if(r<rem) hi=hi+1
  end subroutine

  pure subroutine gt_halo_bounds(n,lo,hi,width,hlo,hhi)
    integer,intent(in):: n,lo,hi,width
    integer,intent(out):: hlo,hhi
    hlo=max(1,lo-width); hhi=min(n,hi+width)
  end subroutine

  pure subroutine gt_pair_ranges(n,p,r,peer,width,slo,shi,rlo,rhi)
    integer,intent(in):: n,p,r,peer,width
    integer,intent(out):: slo,shi,rlo,rhi
    integer :: lo,hi,plo,phi,hlo,hhi,phlo,phhi
    call gt_bounds(n,p,r,lo,hi)
    call gt_bounds(n,p,peer,plo,phi)
    call gt_halo_bounds(n,lo,hi,width,hlo,hhi)
    call gt_halo_bounds(n,plo,phi,width,phlo,phhi)
    slo=max(lo,phlo); shi=min(hi,phhi)
    rlo=max(plo,hlo); rhi=min(phi,hhi)
  end subroutine

  subroutine gt_exchange_halo(a,n1,n2,n3,n4,n,width,hlo,hhi)
    integer,intent(in):: n1,n2,n3,n4,n,width,hlo,hhi
    complex(real64),intent(inout):: a(n1,n2,n3,n4,hlo:hhi)
    integer :: peer,slo,shi,rlo,rhi
    integer(int64) :: per_energy
    if(gt_nproc==1.or.width==0) return
    per_energy=int(n1,int64)*n2*n3*n4
    do peer=0,gt_nproc-1
       if(peer==gt_rank) cycle
       call gt_pair_ranges(n,gt_nproc,gt_rank,peer,width,slo,shi,rlo,rhi)
       call exchange_flat(a,per_energy,hlo,peer,slo,shi,rlo,rhi)
    enddo
  end subroutine

  subroutine exchange_flat(a,per_energy,hlo,peer,slo,shi,rlo,rhi)
    complex(real64),intent(inout):: a(*)
    integer(int64),intent(in):: per_energy
    integer,intent(in):: hlo,peer,slo,shi,rlo,rhi
    integer(int64):: ns,nr,off,si,ri
    integer :: sc,rc,ierr,status(MPI_STATUS_SIZE)
    complex(real64) :: dummy_send(1),dummy_recv(1)
    ns=int(max(0,shi-slo+1),int64)*per_energy
    nr=int(max(0,rhi-rlo+1),int64)*per_energy
    dummy_send=0
    do off=0_int64,max(ns,nr)-1_int64,chunk
       sc=int(max(0_int64,min(chunk,ns-off)))
       rc=int(max(0_int64,min(chunk,nr-off)))
       si=1_int64+int(slo-hlo,int64)*per_energy+off
       ri=1_int64+int(rlo-hlo,int64)*per_energy+off
       if(sc>0.and.rc>0)then
          call MPI_Sendrecv(a(si:si+sc-1),sc,MPI_DOUBLE_COMPLEX,peer,21,a(ri:ri+rc-1),rc,MPI_DOUBLE_COMPLEX,peer,21, &
               MPI_COMM_WORLD,status,ierr)
       else if(sc>0)then
          call MPI_Sendrecv(a(si:si+sc-1),sc,MPI_DOUBLE_COMPLEX,peer,21,dummy_recv,0,MPI_DOUBLE_COMPLEX,peer,21, &
               MPI_COMM_WORLD,status,ierr)
       else
          call MPI_Sendrecv(dummy_send,0,MPI_DOUBLE_COMPLEX,peer,21,a(ri:ri+rc-1),rc,MPI_DOUBLE_COMPLEX,peer,21, &
               MPI_COMM_WORLD,status,ierr)
       endif
       if(ierr/=MPI_SUCCESS) call gt_abort('MPI_Sendrecv failed')
    enddo
  end subroutine

  subroutine gt_sum_all(a,n)
    integer(int64),intent(in):: n
    real(real64),intent(inout):: a(*)
    integer(int64):: i
    integer :: m,ierr
    if(gt_nproc==1) return
    do i=1_int64,n,chunk
       m=int(min(chunk,n-i+1))
       call MPI_Allreduce(MPI_IN_PLACE,a(i:i+m-1),m,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
       if(ierr/=MPI_SUCCESS) call gt_abort('MPI_Allreduce failed')
    enddo
  end subroutine

  subroutine gt_bcast(a,n)
    integer(int64),intent(in):: n
    real(real64),intent(inout):: a(*)
    integer(int64):: i
    integer :: m,ierr
    if(gt_nproc==1) return
    do i=1_int64,n,chunk
       m=int(min(chunk,n-i+1))
       call MPI_Bcast(a(i:i+m-1),m,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
       if(ierr/=MPI_SUCCESS) call gt_abort('MPI_Bcast failed')
    enddo
  end subroutine

  subroutine sum_root_real(a,n)
    integer(int64),intent(in):: n
    real(real64),intent(inout):: a(*)
    real(real64) :: ignored(1)
    integer(int64):: i
    integer :: m,ierr
    if(gt_nproc==1) return
    do i=1_int64,n,chunk
       m=int(min(chunk,n-i+1))
       if(gt_root)then
          call MPI_Reduce(MPI_IN_PLACE,a(i:i+m-1),m,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
       else
          call MPI_Reduce(a(i:i+m-1),ignored,m,MPI_DOUBLE_PRECISION,MPI_SUM,0,MPI_COMM_WORLD,ierr)
       endif
       if(ierr/=MPI_SUCCESS) call gt_abort('MPI_Reduce failed')
    enddo
  end subroutine

  subroutine sum_root_complex(a,n)
    integer(int64),intent(in):: n
    complex(real64),intent(inout):: a(*)
    complex(real64) :: ignored(1)
    integer(int64):: i
    integer :: m,ierr
    if(gt_nproc==1) return
    do i=1_int64,n,chunk
       m=int(min(chunk,n-i+1))
       if(gt_root)then
          call MPI_Reduce(MPI_IN_PLACE,a(i:i+m-1),m,MPI_DOUBLE_COMPLEX,MPI_SUM,0,MPI_COMM_WORLD,ierr)
       else
          call MPI_Reduce(a(i:i+m-1),ignored,m,MPI_DOUBLE_COMPLEX,MPI_SUM,0,MPI_COMM_WORLD,ierr)
       endif
       if(ierr/=MPI_SUCCESS) call gt_abort('MPI_Reduce failed')
    enddo
  end subroutine

  subroutine sum_root_integer(a,n)
    integer(int64),intent(in):: n
    integer,intent(inout):: a(*)
    integer :: ignored(1)
    integer(int64):: i
    integer :: m,ierr
    if(gt_nproc==1) return
    do i=1_int64,n,chunk
       m=int(min(chunk,n-i+1))
       if(gt_root)then
          call MPI_Reduce(MPI_IN_PLACE,a(i:i+m-1),m,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ierr)
       else
          call MPI_Reduce(a(i:i+m-1),ignored,m,MPI_INTEGER,MPI_SUM,0,MPI_COMM_WORLD,ierr)
       endif
       if(ierr/=MPI_SUCCESS) call gt_abort('MPI_Reduce failed')
    enddo
  end subroutine
end module parallel_t
