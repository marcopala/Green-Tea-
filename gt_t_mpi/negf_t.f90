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
MODULE negf
!
USE static  
USE indata
use parallel_t, only: gt_root, gt_rank, gt_nproc, gt_bounds, gt_halo_bounds, gt_exchange_halo, &
     gt_sum_all, sum_root_real, sum_root_complex, sum_root_integer, gt_abort, gt_bcast
use omp_lib
!
INTEGER, ALLOCATABLE :: NM(:), flag(:,:)
INTEGER              :: iyz, jyz, imyz, jmyz

CONTAINS

SUBROUTINE negf_mixed(POT3D,charge_n,charge_p,ISDcurrent,IDScurrent,IDScurrentb,ss,gg,ext_iter)

IMPLICIT NONE

REAL(DP), INTENT(IN)     :: POT3D(1:NTOT_X,1:NTOT_Y,1:NTOT_Z)
INTEGER,  INTENT(IN)     :: ss,gg,ext_iter

REAL(DP), INTENT(OUT)    :: ISDcurrent,IDScurrent,IDScurrentb
REAL(DP), INTENT(OUT)    :: charge_n(1:NTOT_X,1:NTOT_Y,1:NTOT_Z)
REAL(DP), INTENT(OUT)    :: charge_p(1:NTOT_X,1:NTOT_Y,1:NTOT_Z)

INTEGER                  :: i, j, l, n, is, ix, iqx, iy, iz, ip, ii, xx, ll, pp, nn, nni,nnf,nde, indij(Ngt,Ngt)
INTEGER                  :: Nop,ref_index, nmax, ee, nee, nsol, SCBA_iter, comp_ch(NCX_D)

REAL(DP)                 :: Gcon, en, epsilon, emin_local, bose_factor, tint
REAL(DP), ALLOCATABLE    :: con(:),cone(:),conb(:)

COMPLEX(DP), ALLOCATABLE :: g_lesser_diag_local(:,:,:), g_lesser(:,:,:,:,:)
COMPLEX(DP), ALLOCATABLE :: g_greater_diag_local(:,:,:), g_greater(:,:,:,:,:)
COMPLEX(DP), ALLOCATABLE :: g_r_diag_local(:,:,:)
COMPLEX(DP), ALLOCATABLE :: sigma_lesser_ph(:,:,:,:,:)
COMPLEX(DP), ALLOCATABLE :: sigma_greater_ph(:,:,:,:,:)
COMPLEX(DP), ALLOCATABLE :: sigma_lesser_ph_prev(:,:,:,:,:)
COMPLEX(DP), ALLOCATABLE :: sigma_greater_ph_prev(:,:,:,:,:)
!COMPLEX(DP), ALLOCATABLE :: sigma_r_ph_prev(:,:,:,:)

REAL(DP), ALLOCATABLE    :: emin_yz(:), emax_yz(:), SCBA_error(:), SCBA_x(:), SCBA_f(:)
REAL(DP)                 :: SCBA_scalar
REAL(DP)                 :: n_bose_g, n_bose_so

REAL(DP), ALLOCATABLE    :: degeneracy(:), trans(:,:,:,:), cur(:,:,:,:)
REAL(DP), ALLOCATABLE    :: ldos(:,:,:,:), zdos(:,:,:,:), ndos(:,:,:,:), pdos(:,:,:,:), Jdensz(:,:,:), R_in(:,:,:,:), R_out(:,:,:,:)
REAL(DP)                 :: tr,tre,ttr,sumt,sums,kappax,n_2D,vec(3)

COMPLEX(DP), allocatable :: Hi(:,:,:,:),tvec(:)
COMPLEX(dp), allocatable :: dosn(:,:,:,:),dosp(:,:,:,:)
COMPLEX(dp), allocatable :: dosn_loc(:,:,:),dosp_loc(:,:,:),Hi_loc(:,:,:)
COMPLEX(dp), allocatable :: U(:,:), GBB(:,:), Gcc(:,:), A(:,:), B(:,:), C(:,:),D(:,:),T(:,:,:),X(:,:,:)
REAL(DP), allocatable    :: subband(:,:,:), neutr(:,:)
COMPLEX(DP), allocatable ::  Ann(:,:), A_Nn(:,:), U_nn(:,:), P_Nn(:,:,:) 
COMPLEX(DP), allocatable :: SNn(:,:), S_nn(:,:)
COMPLEX(DP), allocatable :: g_nn_l(:,:,:,:,:), g_nn_g(:,:,:,:,:)
COMPLEX(DP), allocatable :: Sig_nn_l(:,:,:,:), Sig_nn_g(:,:,:,:)
REAL(dp), allocatable    :: pt(:), CR(:,:), Ry(:), Rz(:)
REAL(dp), allocatable    :: Dac_x(:),Dop_g_x(:)
INTEGER,  allocatable    :: Nop_g_x(:)

! MPI: owned energy interval and projected-G halo (global energy indices).
integer :: ie_lo, ie_hi, halo_lo, halo_hi, halo_width
integer, allocatable :: flag_history(:,:,:)
real(dp) :: energy_range(2)
real(4) :: t1,t2,t3,t4

!\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
!\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
!\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\

  ISDcurrent=0.0_dp
  IDScurrent=0.0_dp
  charge_n=0.0_dp
  charge_p=0.0_dp
  Gcon=0.0_dp
  
  if (phonons)then
     allocate(Dac_x(Ncx_d),Dop_g_x(Ncx_d),Nop_g_x(Ncx_d))
     if(uni_phonons)then
        Dac_x=Dac
        Dop_g_x=Dop_g
        Nop_g_x=Nop_g
     else
!!! 
        open(unit=10,file=TRIM(outdir)//'phonon.par',status='old',action='read')
        do l=1,ncx_d
           read(10,*)Dac_x(l),Dop_g_x(l),Nop_g_x(l)
        end do
        close(10)
     end if
  end if
!  uni_phonons=.false.
  !
  allocate(RY(NY+1))
  do iy=1,NY+1
     RY(iy)=dble(iy)*Dy
  end do
  allocate(RZ(NZ+1))
  do iz=1,NZ+1
     RZ(iz)=dble(iz)*Dz
  end do

   if (gt_root) write(*,*)'NTOT_X=',nTOT_X
   if (gt_root) write(*,*)'NTOT_Y=',nTOT_Y
   if (gt_root) write(*,*)'NTOT_Z=',nTOT_Z


   if (gt_root) write(*,*)'ac',ac
   if (gt_root) write(*,*)'dx',dx
   if (gt_root) write(*,*)'dy',dy
   if (gt_root) write(*,*)'dz',dz
   if (gt_root) write(*,*)'nx',nx
   if (gt_root) write(*,*)'ny',ny
   if (gt_root) write(*,*)'nz',nz

if(gt_root)then ! MPI: shared output files belong to rank 0
open(unit=10,file=TRIM(outdir)//'poty_'//TRIM(STRINGA(ext_iter))//'.dat',status='unknown')
do j=Ntot_y/2,NTOT_Y/2
   do i=1,NTOT_X
      do l=1,NTOT_Z
          write(10,*)i,l,POT3D(i,j,l)
       enddo
    write(10,*)
    enddo
 enddo
close(10)

open(unit=10,file=TRIM(outdir)//'potx.dat',status='unknown')
 do l=1,NTOT_Z
    do j=1,Ntot_y
       do i=NTOT_X/2,NTOT_X/2
          write(10,*)j,l,POT3D(i,j,l)
       enddo
    enddo
    write(10,*)
 enddo
close(10)

open(unit=10,file=TRIM(outdir)//'potz.dat',status='unknown')
 do l=NTOT_Z/2,NTOT_Z/2
    do j=1,Ntot_y
       do i=1,NTOT_X
          write(10,*)i,j,POT3D(i,j,l)
       enddo
    write(10,*)
    enddo
 enddo
close(10)
end if

allocate(con(NMK),cone(NMK),conb(NMK))
  con=0.0_dp
  cone=0.0_dp
  conb=0.0_dp

   if (gt_root) write(*,*)'NKGt=',Ngt*npol
   if (gt_root) write(*,*)'NKGt*Nrx=',Ngt*npol*Nrx

  allocate(NM(ncx_d))
  do l=1,ncx_d
     NM(l)=nm_mat(imat(l))
  end do

do i=1,Ngt
   do j=1,Ngt
      indij(i,j)=i-j+Ngt
   end do
end do

NMAX=maxval(NM)
 if (gt_root) write(*,*)'NMAX',NMAX

comp_ch=0
do xx=1,NCX_D
   if( schottky_source .and. xx <= source_len/Ndeltax ) comp_ch(xx)=11
   if( schottky_drain  .and. xx > (source_len+2*spacer+gate_len)/Ndeltax ) comp_ch(xx)=12
end do

allocate(Hi(NMAX,NMAX,ncx_d,nmk))
Hi=0.0_dp

allocate(degeneracy(nmk))
degeneracy=0.0_dp
do iyz=1,NKYZ !!! loop over transverse k-vectors
   if(k_selec(iyz))then
   imyz = ind_mk(iyz)
   degeneracy(imyz)=deg_kyz(iyz)*g_spin
    if (gt_root) write(*,*) 
    if (gt_root) write(*,*)iyz,'degeneracy',int(deg_kyz(iyz)),imyz,int(degeneracy(imyz))
    if (gt_root) write(*,*)
   if(allocated(kgt))deallocate(kgt)
   allocate(KGt(4,1*Ngt))
   KGt(1:4,1:1*Ngt)=KGt_kyz(1:4,1:1*Ngt,iyz)

if(.not. onlyT .or. in_pot)then
      
 if (gt_root) write(*,*)'Transforming the potential, ikyz=',iyz
   t1=SECNDS(0.0)
allocate(U(Ngt,(Ny+1)*(Nz+1))); U=0.0_dp
do iy=1,NY+1
   do iz=1,NZ+1
      j=iy+(iz-1)*(NY+1)
      U(1:Ngt,j)=exp( dcmplx(0.0_dp,-1.0_dp)*KGt_kyz(2,1:Ngt,iyz)*2.0_dp*pi/ac*Ry(iy)+&
           dcmplx(0.0_dp,-1.0_dp)*KGt_kyz(3,1:Ngt,iyz)*2.0_dp*pi/ac*Rz(iz) )/sqrt(dble((Ny+1)*(Nz+1)))
   end do
end do

allocate(Hi_loc(NMAX,NMAX,ncx_d)); Hi_loc=0.0_dp

call omp_set_num_threads(Nomp_PP) !!! this sets the environment variable

!$omp parallel default(none) private(xx,ix,iy,iz,i,j,n,ip,pt,Gcc,tvec,GBB,A,B,C,CR,t1,t2,t3) &
!$omp shared(NCX_D,Nrx,Ndeltax,Ndeltay,Ndeltaz,Ny,Nz,NMAX,NM,NGT,npol,imyz,imat,indij,ac,&
!$omp ULCBB,pot3D,KGt_kyz,Ry,Rz,Hi_loc,U,deltay,deltaz,dy,dz,to2_lft,to2_bot ,gt_root)

allocate(Gcc(Ngt,Ngt))
allocate(pt((Ny+1)*(Nz+1)))
allocate(A(Ngt,(Ny+1)*(Nz+1)))
allocate(CR(2,2))
allocate(tvec(2*Ngt-1))

!$omp do
do xx=1,Ncx_D
if (gt_root) write(*,*) xx
do ip=1,npol

   
   !!!! TRANSFORMING POT INTO THE Bloch state BASIS

   allocate(GBB(Ngt,NM(xx)))
   allocate(B(NM(xx),NM(xx)))
   allocate(C(Ngt,NM(xx)))
   do n=1,Nrx
      
      if( mod(n,ceiling(dble(Nrx)/dble(Ndeltax))) == 1)then
         ix=ceiling(dble(n)/dble(Nrx)*dble(Ndeltax))
         if(ix > Ndeltax)then
            if (gt_root) write(*,*) 'error in the interpolation',ix,Ndeltax
            call gt_abort('negf: original STOP condition')
         end if
         
      pt=0.0_dp
      do iy=1,Ny+1
      do iz=1,Nz+1
         CR(1,1)=pot3D(ix+(xx-1)*Ndeltax, to2_lft+ceiling(dble(iy-1)*dy/deltay+1.0d-3),  to2_bot+ceiling(dble(iz-1)*dz/deltaz+1.0d-3))
         CR(2,1)=pot3D(ix+(xx-1)*Ndeltax, to2_lft+ceiling(dble(iy-1)*dy/deltay+1.0d-3+1),to2_bot+ceiling(dble(iz-1)*dz/deltaz+1.0d-3))
         CR(1,2)=pot3D(ix+(xx-1)*Ndeltax, to2_lft+ceiling(dble(iy-1)*dy/deltay+1.0d-3),  to2_bot+ceiling(dble(iz-1)*dz/deltaz+1.0d-3+1))
         CR(2,2)=pot3D(ix+(xx-1)*Ndeltax, to2_lft+ceiling(dble(iy-1)*dy/deltay+1.0d-3+1),to2_bot+ceiling(dble(iz-1)*dz/deltaz+1.0d-3+1))
         call surf_interp(iy,iz,CR,pt(iy+(iz-1)*(NY+1)))
      end do
      end do

   
      forall (i = 1:Ngt, j = 1:(Ny+1)*(Nz+1) ) A(i,j) = U(i,j) * pt(j)     
   !   call zgemm('n','c',Ngt,ngt,(Ny+1)*(Nz+1),alpha,A,ngt,U(1:ngt,1:(Ny+1)*(Nz+1)),ngt,beta,Gcc,ngt)
     
      do i=1,Ngt
         j=1
         tvec(indij(i,j)) = dot_product(U(j,:),A(i,:)) !sum ( C(1:(Ny+1)*(Nz+1),i) * pt(1:(Ny+1)*(Nz+1)), dim=1 )
      end do
      do j=1,Ngt
         i=1
         tvec(indij(i,j)) = dot_product(U(j,:),A(i,:)) !sum ( C(1:(Ny+1)*(Nz+1),i) * pt(1:(Ny+1)*(Nz+1)), dim=1 )
      end do
      do i=1,Ngt
         do j=1,Ngt
            Gcc(i,j)=tvec(indij(i,j))
         end do
      end do

   end if

   t2=SECNDS(0.0)
      C(1:ngt,1:NM(xx))=ULCBB(imyz,imat(xx))%H(1+(n-1)*Ngt+(ip-1)*ngt*nrx:n*Ngt+(ip-1)*ngt*nrx,1:NM(xx))
      call ZGEMM('n','n',ngt,NM(xx),ngt,alpha,Gcc,ngt,&
           C,Ngt,beta,GBB,Ngt)
      call ZGEMM('c','n',NM(xx),NM(xx),Ngt,alpha,C,&
           Ngt,GBB,Ngt,beta,B,NM(xx))
      
      Hi_loc(1:NM(xx),1:NM(xx),xx)=Hi_loc(1:NM(xx),1:NM(xx),xx)+B(1:NM(xx),1:NM(xx))
   end do
   deallocate(GBB,B,C)
end do

end do
!$omp end do nowait

deallocate(pt)
deallocate(tvec)
deallocate(Gcc)
deallocate(A)
deallocate(CR)
!
!$omp end parallel
!
do xx=1,ncx_d
   Hi(1:NM(xx),1:NM(xx),xx,imyz)=(Hi_loc(1:NM(xx),1:NM(xx),xx)+transpose(dconjg(Hi_loc(1:NM(xx),1:NM(xx),xx))))/2.0_dp
end do
deallocate(Hi_loc)
if(allocated(U))deallocate(U)
t2=SECNDS(t1)
 if (gt_root) write(*,*)'Potential transformed in ',t2,'s'
end if
!
end if
end do !fine loop kyz

nsol=nsolv+nsolc
allocate(subband(nsol,ncx_d,1:nmk)); subband=0.0_dp
allocate(emin_yz(1:NMK),emax_yz(1:NMK))
emin_yz=0.0_dp
emax_yz=0.0_dp


!! neutrality point for the semiconductors
if(.not.allocated(neutr))allocate(neutr(ncx_d,1:nmk)); neutr=0.0_dp

do iyz=1,NKYZ
   if(k_selec(iyz))then
     imyz = ind_mk(iyz)
call omp_set_num_threads(min(Nomp_PP,NCX_D)) ! MPI: respect per-rank thread budget

!$omp parallel default(none) private(xx,ref_index,kappax,A,B) &
!$omp shared(NCX_D,imyz,NM,nrx,ngt,npol,imat,ihet,nband_val,ULCBB,Hi,Si,HL,TL,nsolv,nsolc,subband,kc_min,kv_max,chtype)
!$omp do
do xx=1,ncx_d
   ref_index=nband_val(imat(xx))
   
   allocate(B(NM(xx),NM(xx)))
   B(1:NM(xx),1:NM(xx))=Si(imyz,imat(xx))%H(1:NM(xx),1:NM(xx))
      
   kappax=0.0d0

   allocate(A(NM(xx),NM(xx)))
   Hi(1:NM(xx),1:NM(xx),xx,imyz)=Hi(1:NM(xx),1:NM(xx),xx,imyz)+HL(imyz,imat(xx))%H(1:NM(xx),1:NM(xx))
   if(nband_val(imat(xx))>0)then
      kappax=kv_max(imyz,imat(xx))
      A(1:NM(xx),1:NM(xx))=Hi(1:NM(xx),1:NM(xx),xx,imyz)+&
           (TL(imyz,imat(xx))%H(1:NM(xx),1:NM(xx)))*exp(dcmplx(0.0_dp,1.0_dp)*kappax*2.0_dp*pi)+&
           transpose(dconjg(TL(imyz,imat(xx))%H(1:NM(xx),1:NM(xx))))*exp(dcmplx(0.0_dp,-1.0_dp)*kappax*2.0_dp*pi)
      call SUB_DEF_Z0_GEN(ref_index-nsolv+1,ref_index,NM(xx),A,B, subband(1:nsolv,xx,imyz))
   end if
   kappax=kc_min(imyz,imat(xx))
   A(1:NM(xx),1:NM(xx))=Hi(1:NM(xx),1:NM(xx),xx,imyz)+&
        (TL(imyz,imat(xx))%H(1:NM(xx),1:NM(xx)))*exp(dcmplx(0.0_dp,1.0_dp)*kappax*2.0_dp*pi)+&
        transpose(dconjg(TL(imyz,imat(xx))%H(1:NM(xx),1:NM(xx))))*exp(dcmplx(0.0_dp,-1.0_dp)*kappax*2.0_dp*pi)
   call SUB_DEF_Z0_GEN(ref_index+1,ref_index+nsolc,NM(xx),A, B, subband(nsolv+1:nsolv+nsolc,xx,imyz))

   deallocate(A,B)

end do
!$omp end do nowait
!$omp end parallel

if(nsolv==0 .and. chtype /= 'n')then
   write(*,*)'pb w nsolv or chtype'
end if


do xx=1,ncx_d
   if(nsolv>0)then
      neutr(xx,imyz)=(subband(nsolv,xx,imyz)+subband(nsolv+1,xx,imyz))/2.0_dp
   else
      neutr(xx,imyz)=subband(nsolv+1,xx,imyz)-100.0d-3
   end if
enddo

  epsilon=max(5*Nop_g*Eop,NKT*(BOLTZ*TEMP))

  SELECT CASE (chtype)
  CASE ('n')
        emin_yz(imyz)=min(min(mud,mus),MINVAL(subband(nsolv+1,1:ncx_d,imyz)))-epsilon   
        emax_yz(imyz)=max(max(mus,mud),MAXVAL(subband(nsolv+1,1:ncx_d,imyz)))+NKT*(BOLTZ*TEMP)
        
   CASE ('p')
        emin_yz(imyz)=min(min(mud,mus),MINVAL(subband(nsolv,:,imyz)))-NKT*(BOLTZ*TEMP)
        emax_yz(imyz)=max(max(mus,mud),MAXVAL(subband(nsolv,:,imyz)))+epsilon

  CASE ('t')
     if(mud.ge.mus)then

        emin_yz(imyz)=mus-NKT*(BOLTZ*TEMP) !!!MIN(mud,MINVAL(subband(nsolv+1,:)))-NKT*(BOLTZ*TEMP)
        emax_yz(imyz)=mud+NKT*(BOLTZ*TEMP) !!!MAX(mus,MAXVAL(subband(nsolv,:)))+NKT*(BOLTZ*TEMP)
        if(MINVAL(subband(nsolv+1,:,imyz)).gt.mus+NKT*(BOLTZ*TEMP)) emax=mud+NKT*(BOLTZ*TEMP)
        if(MAXVAL(subband(nsolv,:,imyz)).lt.mud-NKT*(BOLTZ*TEMP))   emin=mus-NKT*(BOLTZ*TEMP)

        if(MINVAL(subband(nsolv+1,:,imyz)).gt.mud+1*(BOLTZ*TEMP) .and. &
             MAXVAL(subband(nsolv,:,imyz)).lt.mus-1*(BOLTZ*TEMP)) emin_yz(imyz)=emax_yz(imyz)
   else
        emin_yz(imyz)=MIN(mud,MINVAL(subband(nsolv+1,:,imyz)))-NKT*(BOLTZ*TEMP)
        emax_yz(imyz)=MAX(mus,MAXVAL(subband(nsolv,:,imyz)))+NKT*(BOLTZ*TEMP)
        if(MINVAL(subband(nsolv+1,:,imyz)).gt.mus+NKT*(BOLTZ*TEMP))emax=mud
        if(MAXVAL(subband(nsolv,:,imyz)).lt.mud-NKT*(BOLTZ*TEMP))  emin=mus
        if(MINVAL(subband(nsolv+1,:,imyz)).gt.mus+NKT*(BOLTZ*TEMP) .and. &
             MAXVAL(subband(nsolv,:,imyz)).lt.mud-NKT*(BOLTZ*TEMP)) emin_yz(imyz)=emax_yz(imyz)
     end if
     
  END SELECT

if(gt_root)then
  do j=1,nsol
     do xx=1,ncx_d
        write(400+j,*)xx,subband(j,xx,imyz)
     enddo
  enddo
end if

  if (gt_root) write(*,*) 
  if (gt_root) write(*,*) iyz,'emin =',emin_yz(imyz),'emax =',emax_yz(imyz)
  
end if
end do  ! end of loop over kyz


  emax=maxval(emax_yz(:))
  emin=minval(emin_yz(:))

  if(onlyT .and. .not. in_pot)then
     emin=min(emin,min(mus,mud))-NKT*(BOLTZ*TEMP)
     emax=max(emax,max(mus,mud))+NKT*(BOLTZ*TEMP)
  end if

  deallocate(emin_yz,emax_yz)

! MPI: root defines the common energy grid.
energy_range=[emin,emax]
call gt_bcast(energy_range,2_8)
emin=energy_range(1); emax=energy_range(2)
  Nop=FLOOR((emax-emin)/Eop+0.5_dp)

  if (gt_root) write(*,*) 
  if (gt_root) write(*,*) 'GLOBAL ENERGY RANGE'
  if (gt_root) write(*,*) 'Emin=',emin,'Emax=',emax
  if (gt_root) write(*,*) 'Nop=',Nop
  if (gt_root) write(*,*) 
  if (gt_root) write(*,*) 'mus=',mus
  if (gt_root) write(*,*) 'mud=',mud
  if (gt_root) write(*,*) 
  
  allocate(flag(Nop,NMK));flag=0
allocate(flag_history(Nop,NMK,Nsub)); flag_history=0
  
!!!!!!!!!! define proj !!!!!!!!!!!!
if(phonons.and.proj)then 
   !!! We assume in_bnd is the first band with nkx  !!!  
   !!! TO DO : general formulation for band with different kx !!!
   !! What I do :
   !! P = S*(S_cond)^-1;  P_{mn}=<Phi_m|Phi_nn*_i>  
   !! Phi_nn* : element duale du subspace choisi (eq 5 de Soriano et al. mais calculé sur le subspace)
   !! On ne prend pas le duale sur tout l'espace car les élements du subspace aurait des composantes
   !! sur les éléments qu'on retire ce qui recréerait la divergence..
   !! On projete les elements de la base dans la base duale du subspace
   !   nn=(fi_bnd-in_bnd+1)*nkx  
   !  nni=1+(in_bnd-1)*nkx0
   !  nnf=(in_bnd-1)*nkx0+nn

   nni=np_in;  nnf=np_fi; nn=nnf-nni+1
   
   if (gt_root) write(*,*) 'nn,nni,nnf =',nn,nni,nnf
   xx=1
   allocate(P_Nn(1:NMAX,1:nn,1:NMK)); P_Nn=0.0_dp

   do iyz=1,NKYZ
      if(k_selec(iyz))then
         imyz = ind_mk(iyz)
         allocate(S_nn(1:nn,1:nn));S_nn=0.0_dp
         S_nn(1:nn,1:nn)=Si(imyz,imat(xx))%H(nni:nnf,nni:nnf) 
         call invert(S_nn(1:nn,1:nn),nn,nn)   !!! (S_cond_bnd)^-1
         allocate(SNn(1:NMAX,1:nn));SNn=0.0_dp
         SNn(1:NMAX,1:nn)=Si(imyz,imat(xx))%H(1:NMAX,nni:nnf)  !! S = <Phi_n|Phi_m>
         call zgemm('n','n',NMAX,nn,nn,alpha,SNn(1:NMAX,1:nn),NMAX,&
         S_nn(1:nn,1:nn),nn,beta,P_Nn(1:NMAX,1:nn,imyz),NMAX)   
      deallocate(S_nn,SNn)
      endif
   enddo
end if
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  IF(Nop.le.0)THEN
     if (gt_root) write(*,*)  'NOP null, stopping the job...'
     call gt_abort('NOP <= 0')
  END IF
  if(gt_nproc>Nop) call gt_abort('More MPI ranks than energy points')
  call gt_bounds(Nop,gt_nproc,gt_rank,ie_lo,ie_hi)
  halo_width=0
  if(phonons)then
     ! v0.2 supports the projected, non-DFPT scattering path only.
     if(dfpt.or..not.proj) call gt_abort('v0.2 requires dfpt=F and proj=T for phonons')
     if(minval(Nop_g_x)<1.or.maxval(Nop_g_x)>=Nop) call gt_abort('Invalid optical energy shift')
     halo_width=maxval(Nop_g_x)
     if(Dop_so>0.0_dp)then
        if(Nop_so<1.or.Nop_so>=Nop) call gt_abort('Invalid SO energy shift')
        halo_width=max(halo_width,Nop_so)
     endif
  endif
  call gt_halo_bounds(Nop,ie_lo,ie_hi,halo_width,halo_lo,halo_hi)
  if (gt_root) write(*,*)  'MPI energy ownership: rank, first, last, halo first, halo last', &
       gt_rank,ie_lo,ie_hi,halo_lo,halo_hi
  
  allocate(dosn(1:NMAX,1:NMAX,1:NcX_d,1:NMK))
  allocate(dosp(1:NMAX,1:NMAX,1:NcX_d,1:NMK))
  dosn=0.0_dp
  dosp=0.0_dp
  ALLOCATE(cur(1:Nsub,1:Nop,1:Ncx_d-1,1:NMK)); cur=0.0_dp
  ALLOCATE(ldos(1:Nsub,1:Nop,1:Ncx_d,1:NMK)); ldos=0.0_dp
  ALLOCATE(zdos(1:Nsub,1:Nop,1:Ncx_d,1:NMK)); zdos=0.0_dp
  ALLOCATE(ndos(1:Nsub,1:Nop,1:Ncx_d,1:NMK)); ndos=0.0_dp
  ALLOCATE(pdos(1:Nsub,1:Nop,1:Ncx_d,1:NMK)); pdos=0.0_dp
  ALLOCATE(trans(1:Nsub,1:Nop,4,1:NMK)); trans=0.0_dp
  if(phonons)then
     allocate(R_in(1:Nsub,1:Nop,1:Ncx_d,1:NMK),R_out(1:Nsub,1:Nop,1:Ncx_d,1:NMK))
     R_in=0.0_dp; R_out=0.0_dp
  endif
  
  ! ==========  Start of parallel resolution ===========================
  if (gt_root) write(*,*)  'starting the parallel loop'
  
  call omp_set_num_threads(min(Nomp,ie_hi-ie_lo+1))
  
  if(phonons)then
     ALLOCATE(sigma_greater_ph(1:NMAX,1:NMAX,1:Ncx_d,1:nmk,ie_lo:ie_hi)); sigma_greater_ph=0.0_dp
  ALLOCATE(sigma_lesser_ph(1:NMAX,1:NMAX,1:Ncx_d,1:nmk,ie_lo:ie_hi)); sigma_lesser_ph=0.0_dp
  ALLOCATE(sigma_greater_ph_prev(1:NMAX,1:NMAX,1:Ncx_d,1:nmk,ie_lo:ie_hi)); sigma_greater_ph_prev=0.0_dp
  ALLOCATE(sigma_lesser_ph_prev(1:NMAX,1:NMAX,1:Ncx_d,1:nmk,ie_lo:ie_hi)); sigma_lesser_ph_prev=0.0_dp
     ALLOCATE(SCBA_error(1:Nop),SCBA_x(1:Nop),SCBA_f(1:Nop)); SCBA_error=1.0_dp
     if (gt_root) write(*,*)  'MPI SCBA six full-matrix arrays, GiB per rank:', &
          6.0_dp*16.0_dp*real(size(sigma_greater_ph,kind=8),dp)/2.0_dp**30
     if (gt_root) write(*,*)  'MPI projected-G arrays incl. halo, GiB per rank:', &
          2.0_dp*16.0_dp*real(nn,dp)*nn*ncx_d*nmk*(halo_hi-halo_lo+1)/2.0_dp**30
  endif

  do ee=1,Nsub

     emin_local=en_global(ee) 
     flag=0
     
  SCBA_iter=0
  if(phonons)then 

     SCBA_scalar=1.0_dp
     SCBA_iter=0
 
        sigma_greater_ph_prev=0.0_dp
        sigma_lesser_ph_prev =0.0_dp
        
     ALLOCATE(g_lesser(NMAX,NMAX,ncx_d,NMK,ie_lo:ie_hi),g_greater(NMAX,NMAX,ncx_d,NMK,ie_lo:ie_hi))
        g_lesser  = 0.0_dp
        g_greater = 0.0_dp
        
     DO WHILE((SCBA_scalar.gt.SCBA_tolerance).and.(SCBA_iter.lt.SCBA_max_iter))
   
        t1=SECNDS(0.0)
        SCBA_iter=SCBA_iter+1
        
        
        do iyz=1,NKYZ !loop over ( kyz' = kyz - qyz ) ! this is the idex of k_yz' = k_yz - q_yz 
           if(k_selec(iyz))then
              imyz=ind_mk(iyz)
              t3=SECNDS(0.0)
            
              !$omp parallel default(none)  private(ii,ll,ix,nee,xx,pp,nn,EN,tr,tre,g_lesser_diag_local,g_greater_diag_local,g_r_diag_local,T,X,pt) &
              !$omp shared(ie_lo,ie_hi,scba_iter,ee,imyz,Nop,nm,imat,ncx_d,ncy,ncz,nmax,nkyz,nqmodes,k_vec,emin,emin_local,Eop,mus,mud,hi,&
              !$omp sigma_lesser_ph_prev,sigma_greater_ph_prev,cur,ldos,ndos,pdos,zdos,chtype,neutr,&
              !$omp degeneracy,g_spin,w,temp,trans,g_lesser,g_greater,el_ph_mtrx,flag,k_selec,dfpt,Si,scba_tolerance)

        ALLOCATE(g_lesser_diag_local(1:NMAX,1:NMAX,1:Ncx_d)); g_lesser_diag_local=0.0_dp
        ALLOCATE(g_greater_diag_local(1:NMAX,1:NMAX,1:Ncx_d)); g_greater_diag_local=0.0_dp
        ALLOCATE(g_r_diag_local(1:NMAX,1:NMAX,1:Ncx_d)); g_r_diag_local=0.0_dp
        allocate(X(1:NMAX,1:NMAX,1:ncx_d),T(1:NMAX,1:NMAX,1:ncx_d))
        allocate(pt(1:Ncx_d-1));pt=0.0_dp
        !$omp do 
        do nee=ie_lo,ie_hi
        
           EN=emin+emin_local+dble(nee-1)*Eop
           T(1:NMAX,1:NMAX,1:Ncx_d)=sigma_lesser_ph_prev(1:NMAX,1:NMAX,1:Ncx_d,imyz,nee);  X(1:NMAX,1:NMAX,1:Ncx_d)=sigma_greater_ph_prev(1:NMAX,1:NMAX,1:Ncx_d,imyz,nee)
           call RGF(NMAX,flag(nee,imyz),EN,mus,mud,Hi(1:NMAX,1:NMAX,1:Ncx_d,imyz),&
                T(1:NMAX,1:NMAX,1:Ncx_d),X(1:NMAX,1:NMAX,1:Ncx_d),&
                g_lesser_diag_local(1:NMAX,1:NMAX,1:Ncx_d),g_greater_diag_local(1:NMAX,1:NMAX,1:Ncx_d),g_r_diag_local(1:NMAX,1:NMAX,1:Ncx_d),&
                tr,tre,pt)
           cur(ee,nee,1:Ncx_d-1,imyz)=pt(1:Ncx_d-1)

           do xx=1,ncx_d
              g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee) = (g_lesser_diag_local (1:nm(xx),1:nm(xx),xx) - transpose(conjg(g_lesser_diag_local (1:nm(xx),1:nm(xx),xx))))/2.0_dp
              g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee) = (g_greater_diag_local(1:nm(xx),1:nm(xx),xx) - transpose(conjg(g_greater_diag_local(1:nm(xx),1:nm(xx),xx))))/2.0_dp
           end do

           
        end do  ! end do nee
        !$omp end do nowait
        DEALLOCATE(g_lesser_diag_local)
        DEALLOCATE(g_greater_diag_local)
        DEALLOCATE(g_r_diag_local)
        DEALLOCATE(X,T)
        deallocate(pt)
        !$omp end parallel
        
        t4=SECNDS(t3)
        if (gt_root) write(*,*) 'time spent to compute G for iyz=',iyz,t4
     end if
       
  end do !End of the loop over ( kyz + qyz )
  t2=SECNDS(t1)
  if (gt_root) write(*,*) 'time spent to compute G',t2

  !!!!!  self-energies calculation
  
  t1=SECNDS(0.0)

  
  if (dfpt) then
     sigma_lesser_ph=0.0_dp
     sigma_greater_ph=0.0_dp
     
     !$omp parallel default(none)  private(NdE,ll,iqx,ii,imyz,iyz,jmyz,jyz,is,nee,xx,nn,tint,bose_factor,vec,A,B,C,D,U,i,j) &
     !$omp shared(Nop,nmax,nqx,nkyz,g_spin,ncx_d,ncy,ncz,nm,in_bnd,fi_bnd,nkx,nkx0,ind_mk,nnkyz,gt_root,&
     !$omp sigma_lesser_ph,sigma_greater_ph,g_lesser,g_greater,SCBA_iter,Eop,temp,omega_q,ind_q,nqmodes,k_selec,modes_selec,dfpt,el_ph_mtrx,k_vec,kq_vec,imat,degeneracy)
     nn=(fi_bnd-in_bnd+1)*nkx  
     allocate(A(nn,nn),B(nn,nn),C(nn,nn),D(nn,nn),U(nn,nn)) 
     A=0.0_dp;  B=0.0_dp;  C=0.0_dp;  D=0.0_dp;  U=0.0_dp
     !$omp do
     DO nee=1,Nop
        
        do jyz = 1,NKYZ   ! index of k_yz 
           if(k_selec(jyz))then
              jmyz = ind_mk(jyz)
              !
              do ii = 1,NNKYZ ! this is the idex of q_yz 
                 !
                 vec(:)=k_vec(:,jyz) - kq_vec(:,ii); iyz  = ind_kyz( vec(2:3) ) !   ! this is the idex of k_yz' = k_yz - q_yz
                 imyz = ind_mk(iyz)
                 if( k_selec(iyz)  )then 
                    is = ind_kyz( kq_vec(2:3,ii) ) 
                    !   
                   do ll=1,nqmodes !this is the index of the phonon branch
                      if(modes_selec(ll))then

                      do iqx=1,nqx ! this is the index of q_x
                      !    
                                                  
                         NdE=ceiling( omega_q(ind_q(iqx,ii),ll)/Eop ) ! !!!if(nde/=0) bose_factor = bose( NdE * Eop / (BOLTZ * TEMP) )
                         !!!tint=omega_q(ind_q(iqx,ii),ll)/Eop - dble(NdE)
                              !!!    if (gt_root) write(*,*)  'tint',tint,1.0_dp-tint

                         if(NdE /= 0)then
                        !! if( dble(omega_q(ind_q(iqx,ii),ll)).gt.dble(Eop))then
                           !!bose_factor=1.0_dp/(EXP((omega_q(ind_q(iqx,ii),ll))/(BOLTZ*TEMP)) - 1.0_dp)
                           bose_factor=1.0_dp/(EXP((dble(NdE)*Eop)/(BOLTZ*TEMP)) - 1.0_dp)
                        else 
                            bose_factor=1.0_dp/(EXP(Eop/(BOLTZ*TEMP)) - 1.0_dp)
                         end if
                            !
                            
                      !                                            
                      do xx=1,ncx_d
                       ! if(nqx.eq.4)then
                       ! if(iqx.eq.2.and.ii.eq.1)then    !!! q = G is removed !!!
                       !  if(ll.eq.14.or.ll.eq.13)then
                         !!if(ll.le.3)then
                           el_ph_mtrx(jyz,iqx,ii,imat(xx))%M(1:nm(xx),1:nm(xx),ll)=0.0_dp
                       !  endif
                       !  endif

!!                        if(ll.eq.14.or.ll.eq.13)then                           
!!                          el_ph_mtrx(jyz,iqx,ii,imat(xx))%M(ll,1:nm(xx),1:nm(xx))=0.0_dp
!!                         endif
!!                         endif
                       ! else   
                       ! if(iqx.eq.3.and.ii.eq.1)then                     
                       !  if(ll.eq.14.or.ll.eq.13)then                           
                         !! el_ph_mtrx(jyz,iqx,ii,imat(xx))%M(ll,1:nm(xx),1:nm(xx))=0.0_dp
                       !  endif
                       ! endif
                       ! endif
!                         if(nqx.eq.12)then
!                        if(iqx.eq.6.and.ii.eq.1)then    !!! q = G is removed !!!
!                         if(ll.eq.14.or.ll.eq.13)then
                         !!if(ll.le.3)then
                           el_ph_mtrx(jyz,iqx,ii,imat(xx))%M(1:nm(xx),1:nm(xx),ll)=0.0_dp
 !                        endif
 !                        endif
 !                        endif
                        if(NdE.eq.0)then   
                           el_ph_mtrx(jyz,iqx,ii,imat(xx))%M(1:nm(xx),1:nm(xx),ll)=0.0_dp
                        endif
                         !!!if(ll.le.4)then
                         !!!     el_ph_mtrx(jyz,iqx,ii,imat(xx))%M(ll,1:nm(xx),1:nm(xx))=0.0_dp
                         !!!endif
                     C = 0.0_dp;  D = 0.0_dp;  

                      IF(nee <= (NdE+1))THEN
                          IF(nee <= Nop-(NdE+1))THEN
                             ! E+Eop
                             C(1:nn,1:nn) =  (1.0_dp - tint) *  g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+NdE)*( bose_factor + 1.0_dp ) + &
                                  (tint) * g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+(NdE+1))*( bose_factor + 1.0_dp )
                             D(1:nn,1:nn) =  (1.0_dp - tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+NdE)*( bose_factor )  + &
                                  (tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+(NdE+1))*( bose_factor )
                          END IF
                       ELSE
                          IF(nee <= Nop-(NdE+1))THEN
                             ! E+Eop and E-Eop
                             C(1:nn,1:nn) = (1.0_dp - tint) * g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+NdE)*( bose_factor + 1.0_dp ) + &
                                  (tint) * g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+(NdE+1))*( bose_factor + 1.0_dp ) + &
                                  (1.0_dp - tint) * g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-NdE)*( bose_factor ) + &
                                  (tint) * g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-(NdE+1))*( bose_factor )
 !                            
                             D(1:nn,1:nn) = (1.0_dp - tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+NdE)*( bose_factor ) + &
                                  (tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee+(NdE+1))*( bose_factor ) + &
                                  (1.0_dp - tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-NdE)*( bose_factor + 1.0_dp ) + &
                                  (tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-(NdE+1))*( bose_factor + 1.0_dp )
                          ELSE 
                             ! E-Eop
                             C(1:nn,1:nn) =  (1.0_dp - tint) *  g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-NdE)*( bose_factor )  + &
                                  (tint) * g_lesser (1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-(NdE+1))*( bose_factor ) 
                             D(1:nn,1:nn) =  (1.0_dp - tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-NdE)*( bose_factor + 1.0_dp )  + &
                                  (tint) * g_greater(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,imyz,nee-(NdE+1))*( bose_factor + 1.0_dp ) 
                          END IF
                       END IF
                       ! end if
                      A = 0.0_dp;  B = 0.0_dp; 
                      U = 0.0_dp 
!!$                       if( nee+(NdE+1) < Nop ) A(1:nn,1:nn) = (1.0_dp - tint) *  g_lesser(nee+NdE,1:nn,1:nn,xx,imyz) +  (tint) * g_lesser(nee+(NdE+1),1:nn,1:nn,xx,imyz)
!!$                       if( nee-(NdE+1) >  1  ) B(1:nn,1:nn) = (1.0_dp - tint) *  g_lesser(nee-NdE,1:nn,1:nn,xx,imyz) +  (tint) * g_lesser(nee-(NdE+1),1:nn,1:nn,xx,imyz)
!!$                       C(1:nn,1:nn) = A(1:nn,1:nn) *( bose_factor + 1.0_dp ) + B(1:nn,1:nn) * ( bose_factor )
!!$                       A = 0.0_dp;  B = 0.0_dp;  
!!$                       if( nee+(NdE+1) < Nop ) A(1:nn,1:nn) = (1.0_dp - tint) *  g_greater(nee+NdE,1:nn,1:nn,xx,imyz) + (tint) * g_greater(nee+(NdE+1),1:nn,1:nn,xx,imyz)
!!$                       if( nee-(NdE+1) >  1  ) B(1:nn,1:nn) = (1.0_dp - tint) *  g_greater(nee-NdE,1:nn,1:nn,xx,imyz) + (tint) * g_greater(nee-(NdE+1),1:nn,1:nn,xx,imyz)
!!$                       D(1:nn,1:nn) = A(1:nn,1:nn) * ( bose_factor ) + B(1:nn,1:nn) * ( bose_factor + 1.0_dp )
                       !  
                       U(1:nn,1:nn)=el_ph_mtrx(jyz,iqx,ii,imat(xx))%M(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,ll)!!/6.0_dp!; 
                       U(1:nn,1:nn)=( U(1:nn,1:nn)  +  transpose(conjg(U(1:nn,1:nn))) )/2.0_dp
                       !      
                       call zgemm('n','n',nn,nn,nn,alpha,U(1:nn,1:nn),nn,C(1:nn,1:nn),nn,beta,B(1:nn,1:nn),nn)
                       call zgemm('n','c',nn,nn,nn,alpha,B(1:nn,1:nn),nn,U(1:nn,1:nn),nn,beta,A(1:nn,1:nn),nn)
                       !
                       sigma_lesser_ph(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,jmyz,nee) = sigma_lesser_ph(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,jmyz,nee)+&
                            degeneracy(imyz)/g_spin/dble(NQX*NCY*NCZ)*&
                            A(1:nn,1:nn)
                       !
                       !!! A = 0.0_dp;  B = 0.0_dp;  
                       call zgemm('n','n',nn,nn,nn,alpha,U(1:nn,1:nn),nn,D(1:nn,1:nn),nn,beta,B(1:nn,1:nn),nn) 
                       call zgemm('n','c',nn,nn,nn,alpha,B(1:nn,1:nn),nn,U(1:nn,1:nn),nn,beta,A(1:nn,1:nn),nn)      
                       !
                       sigma_greater_ph(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,jmyz,nee) = sigma_greater_ph(1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,1+(in_bnd-1)*nkx0:(in_bnd-1)*nkx0+nn,xx,jmyz,nee)+&
                            degeneracy(imyz)/g_spin/dble(NQX*NCY*NCZ)*&
                            A(1:nn,1:nn)
                       !
                    end do !end xx
                       !
                       
                 end do  !end iqx qx
              end if
           end do !end ll modes
        endif
     end do
  end if
end do
  
END DO
!$omp end do nowait

     
DEALLOCATE(A,B,C,D,U)

!$omp end parallel
end if
               
                    
  if ( .not. dfpt) then

     sigma_lesser_ph=0.0_dp
     sigma_greater_ph=0.0_dp

     if (proj) then ! start computing sigma with projection
        
!     nn=(fi_bnd-in_bnd+1)*nkx  
!     nni=1+(in_bnd-1)*nkx0
!     nnf=(in_bnd-1)*nkx0+nn   
!     nni=np_in;  nnf=np_fi; nn=nnf-nni+1
     
      allocate(g_nn_l(nn,nn,ncx_d,NMK,halo_lo:halo_hi)); g_nn_l=0.0_dp
      allocate(g_nn_g(nn,nn,ncx_d,NMK,halo_lo:halo_hi)); g_nn_g=0.0_dp
      !$omp parallel default(none) private(nee,xx,iyz,imyz,A) &
      !$omp shared(ie_lo,ie_hi,Nop,ncx_d,NKYZ,nmax,nn,k_selec,ind_mk,P_Nn,g_lesser,g_greater,g_nn_l,g_nn_g)
      allocate(A(nmax,nn));A=0.0_dp
      !$omp do
      DO nee=ie_lo,ie_hi
         do iyz=1,NKYZ
            if(k_selec(iyz))then
               imyz=ind_mk(iyz)
               do xx=1,ncx_d
               !!!! A=G<P  !!!
                  call zgemm('n','n',nmax,nn,nmax,alpha,g_lesser(1:nmax,1:nmax,xx,imyz,nee),nmax,&
                       P_Nn(1:nmax,1:nn,imyz),nmax,beta,A(1:nmax,1:nn),nmax)
               !!!! G<_nn=P'G<P  !!!
                  call zgemm('c','n',nn,nn,nmax,alpha,P_Nn(1:nmax,1:nn,imyz),nmax,&
                       A(1:nmax,1:nn),nmax,beta,g_nn_l(1:nn,1:nn,xx,imyz,nee),nn)
               !!!! Same with G> !!!
                  call zgemm('n','n',nmax,nn,nmax,alpha,g_greater(1:nmax,1:nmax,xx,imyz,nee),nmax,&
                       P_Nn(1:nmax,1:nn,imyz),nmax,beta,A(1:nmax,1:nn),nmax)
                  call zgemm('c','n',nn,nn,nmax,alpha,P_Nn(1:nmax,1:nn,imyz),nmax,&
                       A(1:nmax,1:nn),nmax,beta,g_nn_g(1:nn,1:nn,xx,imyz,nee),nn)
               end do
            endif
         end do
      END DO
      !$omp end do
      deallocate(A)
      !$omp end parallel
! MPI: exchange only projected Green functions, outside OpenMP.
      call gt_exchange_halo(g_nn_l,nn,nn,ncx_d,NMK,Nop,halo_width,halo_lo,halo_hi)
      call gt_exchange_halo(g_nn_g,nn,nn,ncx_d,NMK,Nop,halo_width,halo_lo,halo_hi)
      

     !$omp parallel default(none) &
     !$omp private(i,j,ii,ix,imyz,iyz,jmyz,jyz,is,nee,xx,vec,A,Ann,A_Nn,B,C,D,U_nn,&
     !$omp n_bose_g,n_bose_so,Sig_nn_l,Sig_nn_g) &
     !$omp shared(ie_lo,ie_hi,Nop,nmax,nqx,nkyz,nnkyz,nn,nni,nnf,ncx_d,ncy,ncz,nm,nmk,Nop_g_x,Nop_so,ind_mk,&
     !$omp sigma_lesser_ph,sigma_greater_ph,P_Nn,g_nn_l,g_nn_g,Dop_g_x,Dop_so,Dac_x,Eop,temp,&
     !$omp k_selec,el_ph_mtrx,k_vec,kq_vec,imat,gt_root)
      allocate(A(nmax,nmax), Ann(nn,nn), A_Nn(nmax,nn))
      allocate(U_nn(nn,nn), B(nn,nn), C(nn,nn), D(nn,nn))
      allocate(Sig_nn_l(nn,nn,ncx_d,nmk), Sig_nn_g(nn,nn,ncx_d,nmk))
      A=0.0_dp; Ann=0.0_dp; A_Nn=0.0_dp; B=0.0_dp; C=0.0_dp; D=0.0_dp; U_nn=0.0_dp
      !$omp do
      DO nee=ie_lo,ie_hi
         Sig_nn_l=0.0_dp; Sig_nn_g=0.0_dp

         do jyz = 1,NKYZ   ! index of k_yz
            if(k_selec(jyz))then
               jmyz = ind_mk(jyz)
               do ii = 1,NNKYZ ! this is the idex of q_yz
                  vec(:)=k_vec(:,jyz) - kq_vec(:,ii)
                  iyz = 0 ! 
                  if( abs(vec(2)) <= k_vec(2,NKYZ)+1.0d-3 .or. abs(vec(2)) >= 1.0_dp-k_vec(2,NKYZ)-1.0d-3 ) &
                     iyz = ind_kyz( vec(2:3) ) ! index of k_yz' = k_yz - q_yz
                  if( iyz > 0 )then
                  if( k_selec(iyz) )then
                     imyz = ind_mk(iyz)
                     is = ii !!ind_kyz( kq_vec(2:3,ii) )

                 !vec(:)=k_vec(:,jyz) - kq_vec(:,ii); iyz  = ind_kyz( vec(2:3) ) !   ! this is the idex of k_yz' = k_yz - q_yz
                 !imyz = ind_mk(iyz)
                 !if( k_selec(iyz)  )then 
                 !   is = ind_kyz( kq_vec(2:3,ii) ) 
                  
                     do xx=1,ncx_d
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!! acoustic + optical phonons !!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                        n_bose_g=1.0_dp/(EXP((Nop_g_x(xx)*Eop)/(BOLTZ*TEMP)) - 1.0_dp)
                              C(1:nn,1:nn)=0.0_dp
                              D(1:nn,1:nn)=0.0_dp
                        IF(nee.le.Nop_g_x(xx))THEN
                           IF(nee.le.Nop-Nop_g_x(xx))THEN
                              ! E+Eop_g
                              C(1:nn,1:nn)=&
                                   Dop_g_x(xx)*g_nn_l(1:nn,1:nn,xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                                   Dac_x(xx) * g_nn_l(1:nn,1:nn,xx,imyz,nee)
                              D(1:nn,1:nn)=&
                                   Dop_g_x(xx)*g_nn_g(1:nn,1:nn,xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g ) +&
                                   Dac_x(xx) * g_nn_g(1:nn,1:nn,xx,imyz,nee)
                           END IF
                        ELSE
                           IF(nee.le.Nop-Nop_g_x(xx))THEN
                              ! E+Eop_g and E-Eop_g
                              C(1:nn,1:nn)=&
                                   Dop_g_x(xx)*g_nn_l(1:nn,1:nn,xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                                   Dop_g_x(xx)*g_nn_l(1:nn,1:nn,xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g )  +&
                                   Dac_x(xx) * g_nn_l(1:nn,1:nn,xx,imyz,nee)
                              D(1:nn,1:nn)=&
                                   Dop_g_x(xx)*g_nn_g(1:nn,1:nn,xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g ) + &
                                   Dop_g_x(xx)*g_nn_g(1:nn,1:nn,xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                                   Dac_x(xx) * g_nn_g(1:nn,1:nn,xx,imyz,nee)
                           ELSE
                              ! E-Eop_g
                              C(1:nn,1:nn)=&
                                   Dop_g_x(xx)*g_nn_l(1:nn,1:nn,xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g ) +&
                                   Dac_x(xx) * g_nn_l(1:nn,1:nn,xx,imyz,nee)
                              D(1:nn,1:nn)=&
                                   Dop_g_x(xx)*g_nn_g(1:nn,1:nn,xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                                   Dac_x(xx) * g_nn_g(1:nn,1:nn,xx,imyz,nee)
                           END IF
                        END IF

                        do ix=1,nqx
                           Ann=0.0_dp

                           U_nn(1:nn,1:nn)=el_ph_mtrx(jyz,ix,is,imat(xx))%M(nni:nnf,nni:nnf,1)
                           call zgemm('n','n',nn,nn,nn,alpha,U_nn(1:nn,1:nn),nn,&
                                C(1:nn,1:nn),nn,beta,B(1:nn,1:nn),nn)
                           call zgemm('n','c',nn,nn,nn,alpha,B(1:nn,1:nn),nn,&
                                U_nn(1:nn,1:nn),nn,alpha,Ann(1:nn,1:nn),nn)
                           Sig_nn_l(1:nn,1:nn,xx,jmyz) = Sig_nn_l(1:nn,1:nn,xx,jmyz)+&
                                1.0_dp/dble(NQX*NCY*NCZ)*Ann(1:nn,1:nn)
                           Ann=0.0_dp
                           call zgemm('n','n',nn,nn,nn,alpha,U_nn(1:nn,1:nn),nn,&
                                D(1:nn,1:nn),nn,beta,B(1:nn,1:nn),nn)
                           call zgemm('n','c',nn,nn,nn,alpha,B(1:nn,1:nn),nn,&
                                U_nn(1:nn,1:nn),nn,alpha,Ann(1:nn,1:nn),nn)
                           Sig_nn_g(1:nn,1:nn,xx,jmyz) = Sig_nn_g(1:nn,1:nn,xx,jmyz)+&
                                1.0_dp/dble(NQX*NCY*NCZ)*Ann(1:nn,1:nn)
                        end do

                        if(Dop_so > 0.0_dp)then
                           n_bose_so=1.0_dp/(EXP((Nop_so*Eop)/(BOLTZ*TEMP)) - 1.0_dp)
                                 C(1:nn,1:nn) = 0.0_dp
                                 D(1:nn,1:nn) = 0.0_dp
                           IF(nee <= (Nop_so+1))THEN
                              IF(nee <= Nop-(Nop_so+1))THEN
                                 ! E+Eop
                                 C(1:nn,1:nn) = (Dop_so) * g_nn_l(1:nn,1:nn,xx,imyz,nee+Nop_so)*( n_bose_so + 1.0_dp )
                                 D(1:nn,1:nn) = (Dop_so) * g_nn_g(1:nn,1:nn,xx,imyz,nee+Nop_so)*( n_bose_so )
                              END IF
                           ELSE
                              IF(nee <= Nop-(Nop_so+1))THEN
                                 ! E+Eop and E-Eop
                                 C(1:nn,1:nn) = (Dop_so) * g_nn_l(1:nn,1:nn,xx,imyz,nee+Nop_so)*( n_bose_so + 1.0_dp ) + &
                                                (Dop_so) * g_nn_l(1:nn,1:nn,xx,imyz,nee-Nop_so)*( n_bose_so )
                                 D(1:nn,1:nn) = (Dop_so) * g_nn_g(1:nn,1:nn,xx,imyz,nee+Nop_so)*( n_bose_so ) + &
                                                (Dop_so) * g_nn_g(1:nn,1:nn,xx,imyz,nee-Nop_so)*( n_bose_so + 1.0_dp )
                              ELSE
                                 ! E-Eop
                                 C(1:nn,1:nn) = (Dop_so) * g_nn_l(1:nn,1:nn,xx,imyz,nee-Nop_so)*( n_bose_so )
                                 D(1:nn,1:nn) = (Dop_so) * g_nn_g(1:nn,1:nn,xx,imyz,nee-Nop_so)*( n_bose_so + 1.0_dp )
                              END IF
                           END IF

                           do ix=1,nqx
                              Ann=0.0_dp

                              U_nn(1:nn,1:nn)=el_ph_mtrx(jyz,ix,is,imat(xx))%M(nni:nnf,nni:nnf,2)
                              call zgemm('n','n',nn,nn,nn,alpha,U_nn(1:nn,1:nn),nn,&
                                   C(1:nn,1:nn),nn,beta,B(1:nn,1:nn),nn)
                              call zgemm('n','c',nn,nn,nn,alpha,B(1:nn,1:nn),nn,&
                                   U_nn(1:nn,1:nn),nn,alpha,Ann(1:nn,1:nn),nn)
                              Sig_nn_l(1:nn,1:nn,xx,jmyz) = Sig_nn_l(1:nn,1:nn,xx,jmyz)+&
                                   1.0_dp/dble(NQX*NCY*NCZ)*Ann(1:nn,1:nn)
                              Ann=0.0_dp
                              call zgemm('n','n',nn,nn,nn,alpha,U_nn(1:nn,1:nn),nn,&
                                   D(1:nn,1:nn),nn,beta,B(1:nn,1:nn),nn)
                              call zgemm('n','c',nn,nn,nn,alpha,B(1:nn,1:nn),nn,&
                                   U_nn(1:nn,1:nn),nn,alpha,Ann(1:nn,1:nn),nn)
                              Sig_nn_g(1:nn,1:nn,xx,jmyz) = Sig_nn_g(1:nn,1:nn,xx,jmyz)+&
                                   1.0_dp/dble(NQX*NCY*NCZ)*Ann(1:nn,1:nn)
                           end do
                        end if
                     end do !end xx
                  end if !end k_selec
               end if ! iyz > 0
               end do !end ii
            end if
         end do  !end jyz

         !!! back to the full space
         do jyz = 1,NKYZ
            if(k_selec(jyz))then
               jmyz = ind_mk(jyz)
               do xx=1,ncx_d
                  call zgemm('n','n',nm(xx),nn,nn,alpha,P_Nn(1:nm(xx),1:nn,jmyz),nm(xx),&
                       Sig_nn_l(1:nn,1:nn,xx,jmyz),nn,beta,A_Nn(1:nm(xx),1:nn),nm(xx))
                  call zgemm('n','c',nm(xx),nm(xx),nn,alpha,A_Nn(1:nm(xx),1:nn),nm(xx),&
                       P_Nn(1:nm(xx),1:nn,jmyz),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))
                  sigma_lesser_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)= A(1:nm(xx),1:nm(xx))

                  call zgemm('n','n',nm(xx),nn,nn,alpha,P_Nn(1:nm(xx),1:nn,jmyz),nm(xx),&
                       Sig_nn_g(1:nn,1:nn,xx,jmyz),nn,beta,A_Nn(1:nm(xx),1:nn),nm(xx))
                  call zgemm('n','c',nm(xx),nm(xx),nn,alpha,A_Nn(1:nm(xx),1:nn),nm(xx),&
                       P_Nn(1:nm(xx),1:nn,jmyz),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))
                  sigma_greater_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)= A(1:nm(xx),1:nm(xx))
               end do !end xx
            end if
         end do !end jyz

      end DO  !end nee
      !$omp end do
      DEALLOCATE(A,Ann,A_Nn,U_nn,B,C,D,Sig_nn_l,Sig_nn_g)
      !$omp end parallel

      deallocate(g_nn_l,g_nn_g)

     else  ! start computing sigma without projection

  !$omp parallel default(none)  private(i,j,ii,ix,imyz,iyz,jmyz,jyz,is,nee,xx,vec,A,B,C,D,U) &
  !$omp shared(uni_phonons,Nop,nmax,nqx,nkyz,nnkyz,nkx,nkx0,fi_bnd,in_bnd,nn,ncx_d,ncy,ncz,nm,Nop_g_x,Nop_so, ind_mk,&
  !$omp sigma_lesser_ph,sigma_greater_ph,sigma_lesser_ph_prev,sigma_greater_ph_prev,gt_root,&
  !$omp g_lesser,g_greater,SCBA_iter,Dop_g_x,Dop_so,n_bose_g,n_bose_so,Dac_x,Eop,temp,k_selec,dfpt,el_ph_mtrx,k_vec,kq_vec,imat,degeneracy)
       
     nn=NMAX
     allocate(A(NN,NN),B(NN,NN),C(NN,NN),D(NN,NN),U(NN,NN)) 
     A=0.0_dp;  B=0.0_dp;  C=0.0_dp;  D=0.0_dp;  U=0.0_dp
     !$omp do
     DO nee=1,Nop
        do jyz = 1,NKYZ   ! index of k_yz 
           if(k_selec(jyz))then
              jmyz = ind_mk(jyz)
              !
              do ii = 1,NNKYZ ! this is the idex of q_yz 
                 !
                 vec(:)=k_vec(:,jyz) - kq_vec(:,ii)
                  iyz = 0 ! 
                  if( abs(vec(2)) <= k_vec(2,NKYZ)+1.0d-3 .or. abs(vec(2)) >= 1.0_dp-k_vec(2,NKYZ)-1.0d-3 ) &
                     iyz = ind_kyz( vec(2:3) ) ! index of k_yz' = k_yz - q_yz
                  if( iyz > 0 )then
                  if( k_selec(iyz) )then
                     imyz = ind_mk(iyz)
                     is = ii !!ind_kyz( kq_vec(2:3,ii) )
                     
                 !vec(:)=k_vec(:,jyz) - kq_vec(:,ii); iyz  = ind_kyz( vec(2:3) ) !   ! this is the idex of k_yz' = k_yz - q_yz
                 !imyz = ind_mk(iyz)
                 !if( k_selec(iyz)  )then 
                 !   is = ind_kyz( kq_vec(2:3,ii) ) 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!! acoustic + optical phonons !!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
                    
                 do xx=1,ncx_d

                   n_bose_g=1.0_dp/(EXP((Nop_g_x(xx)*Eop)/(BOLTZ*TEMP)) - 1.0_dp)
                   
                   IF(nee.le.Nop_g_x(xx))THEN
                      IF(nee.le.Nop-Nop_g_x(xx))THEN
                         ! E+Eop_g
                         
                         C(1:nm(xx),1:nm(xx))=&
                              Dop_g_x(xx)*g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                              Dac_x(xx) * g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee)
                         
                         D(1:nm(xx),1:nm(xx))=&
                              Dop_g_x(xx)*g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g ) +&
                              Dac_x(xx) * g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee)
                         
                      END IF
                      
                   ELSE
                      
                      IF(nee.le.Nop-Nop_g_x(xx))THEN
                         ! E+Eop_g and E-Eop_g
                         
                         C(1:nm(xx),1:nm(xx))=&
                              Dop_g_x(xx)*g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                              Dop_g_x(xx)*g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g )  +&
                              Dac_x(xx) * g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee)
                         
                         D(1:nm(xx),1:nm(xx))=&
                              Dop_g_x(xx)*g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_g_x(xx))* ( n_bose_g ) + &
                              Dop_g_x(xx)*g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                              Dac_x(xx) * g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee)
                         
                      ELSE 
                         ! E-Eop_g
                         
                         C(1:nm(xx),1:nm(xx))=&
                              Dop_g_x(xx)*g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g ) +&
                              Dac_x(xx) * g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee)
                         
                         D(1:nm(xx),1:nm(xx))=&
                              Dop_g_x(xx)*g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_g_x(xx))* ( n_bose_g + 1.0_dp ) +&
                              Dac_x(xx) * g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee)  
                         
                      END IF
                   END IF
                   do ix=1,nqx
                      U(1:nm(xx),1:nm(xx))=el_ph_mtrx(jyz,ix,is,imat(xx))%M(1:nm(xx),1:nm(xx),1)
                    
                      call zgemm('n','n',nm(xx),nm(xx),nm(xx),alpha,U(1:nm(xx),1:nm(xx)),nm(xx),C(1:nm(xx),1:nm(xx)),nm(xx),beta,B(1:nm(xx),1:nm(xx)),nm(xx))
                      call zgemm('n','c',nm(xx),nm(xx),nm(xx),alpha,B(1:nm(xx),1:nm(xx)),nm(xx),U(1:nm(xx),1:nm(xx)),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))
                      
                      sigma_lesser_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)=sigma_lesser_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)+&
                           1.0_dp/dble(nqx*NCY*NCZ) * A(1:nm(xx),1:nm(xx))
                      
                      call zgemm('n','n',nm(xx),nm(xx),nm(xx),alpha,U(1:nm(xx),1:nm(xx)),nm(xx),D(1:nm(xx),1:nm(xx)),nm(xx),beta,B(1:nm(xx),1:nm(xx)),nm(xx)) 
                      call zgemm('n','c',nm(xx),nm(xx),nm(xx),alpha,B(1:nm(xx),1:nm(xx)),nm(xx),U(1:nm(xx),1:nm(xx)),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))      
                                            
                      sigma_greater_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)=sigma_greater_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)+&
                           1.0_dp/dble(nqx*NCY*NCZ) * A(1:nm(xx),1:nm(xx))
                   enddo
                   
                   if(Dop_so > 0.0_dp)then
                   !
                   n_bose_so=1.0_dp/(EXP((Nop_so*Eop)/(BOLTZ*TEMP)) - 1.0_dp)
                   !
                   IF(nee <= (Nop_so+1))THEN
                          IF(nee <= Nop-(Nop_so+1))THEN
                             ! E+Eop
                             C(1:nm(xx),1:nm(xx)) = (Dop_so) *  g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_so)*(  n_bose_so  + 1.0_dp ) 
                             D(1:nm(xx),1:nm(xx)) = (Dop_so) * g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_so)*(  n_bose_so )  
                          END IF
                       ELSE
                          IF(nee <= Nop-(Nop_so+1))THEN
                             ! E+Eop and E-Eop
                             C(1:nm(xx),1:nm(xx)) =   (Dop_so) * g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_so)*(  n_bose_so + 1.0_dp ) + &
                                  (Dop_so) * g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_so)*( n_bose_so )  
                              !                            
                             D(1:nm(xx),1:nm(xx)) =   (Dop_so) * g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee+Nop_so)*( n_bose_so  ) + &
                                  (Dop_so) * g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_so)*(  n_bose_so  + 1.0_dp )
                          ELSE 
                             ! E-Eop
                             C(1:nm(xx),1:nm(xx)) =   (Dop_so) *  g_lesser (1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_so)*(  n_bose_so  )
                             D(1:nm(xx),1:nm(xx)) =   (Dop_so) * g_greater(1:nm(xx),1:nm(xx),xx,imyz,nee-Nop_so)*( n_bose_so + 1.0_dp )
                          END IF
                       END IF
!      
                       do ix=1,nqx
                         
                          U(1:nm(xx),1:nm(xx))=el_ph_mtrx(jyz,ix,is,imat(xx))%M(1:nm(xx),1:nm(xx),2)
                      
                          call zgemm('n','n',nm(xx),nm(xx),nm(xx),alpha,U(1:nm(xx),1:nm(xx)),nm(xx),C(1:nm(xx),1:nm(xx)),nm(xx),beta,B(1:nm(xx),1:nm(xx)),nm(xx))
                          call zgemm('n','c',nm(xx),nm(xx),nm(xx),alpha,B(1:nm(xx),1:nm(xx)),nm(xx),U(1:nm(xx),1:nm(xx)),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))
                      
                          sigma_lesser_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)=sigma_lesser_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)+&
                               1.0_dp/dble(nqx*NCY*NCZ) * A(1:nm(xx),1:nm(xx))
                      
                          call zgemm('n','n',nm(xx),nm(xx),nm(xx),alpha,U(1:nm(xx),1:nm(xx)),nm(xx),D(1:nm(xx),1:nm(xx)),nm(xx),beta,B(1:nm(xx),1:nm(xx)),nm(xx)) 
                          call zgemm('n','c',nm(xx),nm(xx),nm(xx),alpha,B(1:nm(xx),1:nm(xx)),nm(xx),U(1:nm(xx),1:nm(xx)),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))      
                                            
                          sigma_greater_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)=sigma_greater_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)+&
                               1.0_dp/dble(nqx*NCY*NCZ) * A(1:nm(xx),1:nm(xx))
                          !
                       end do
                       !
                    end if
                
                 end do !end xx
           
                 !  if (gt_root) write(*,*)  'iyz=',iyz
              end if !end k_selec
           end if
        end do !end ii
           !
     end if
        !if (gt_root) write(*,*) 
  end do  !end jyz
     !
end DO  !end nee
  !$omp end do nowait
  DEALLOCATE(A,B,C,D,U)
  !$omp end parallel

end if  !end if proj
end if  !end if not dfpt

t2=SECNDS(t1)
IF (GT_ROOT) WRITE(*,*) 'TIME SPENT TO COMPUTE SIGMA_LESSER_PH (s)',t2
! MPI v0.2: omit per-SCBA-iteration fort.* diagnostics (no full G/Sigma gather).
  
  SCBA_f=0.0_dp
  SCBA_x=0.0_dp
    
  !$omp parallel default(none)  private(nee,xx,i,jyz,jmyz) shared(ie_lo,ie_hi,Nop,nkyz,ncx_d,k_selec,NM,SCBA_f,SCBA_x,ind_mk,&
  !$omp sigma_lesser_ph,sigma_greater_ph,sigma_lesser_ph_prev,sigma_greater_ph_prev)
  
  !$omp do  
  do nee=ie_lo,ie_hi
     do jyz=1,NKYZ
        if(k_selec(jyz))then
           jmyz = ind_mk(jyz)
           DO xx=1,Ncx_D
              do i=1,NM(xx)
                 
                 SCBA_f(nee)=SCBA_f(nee)+((dimag(sigma_lesser_ph(i,i,xx,jmyz,nee)-sigma_lesser_ph_prev(i,i,xx,jmyz,nee)))**2 +&
                      (dimag(sigma_greater_ph(i,i,xx,jmyz,nee)-sigma_greater_ph_prev(i,i,xx,jmyz,nee)))**2   )
                 SCBA_x(nee)=SCBA_x(nee)+((dimag(sigma_lesser_ph(i,i,xx,jmyz,nee)))**2 + (dimag(sigma_greater_ph(i,i,xx,jmyz,nee)))**2)
                 
              end do
           END DO
        end if
     end do
  end do
  !$omp end do  
  !$omp end parallel
  
  ! MPI: recover the original energy-ordered residual on every rank.
  call gt_sum_all(SCBA_f,size(SCBA_f,kind=8))
  call gt_sum_all(SCBA_x,size(SCBA_x,kind=8))
  SCBA_error(:)=SCBA_f(:)/(SCBA_x(:) + 1.0d-16)
  SCBA_scalar=sum(sqrt(SCBA_f(:))) /(sum(sqrt(SCBA_x(:))) + 1.0d-16)

  do nee=ie_lo,ie_hi
  DO jyz=1,NKYZ
     if(k_selec(jyz))then
        jmyz = ind_mk(jyz)
        
        DO xx=1,Ncx_D
           sigma_lesser_ph_prev(1:nm(xx),1:nm(xx),xx,jmyz,nee)=sigma_lesser_ph_prev(1:nm(xx),1:nm(xx),xx,jmyz,nee) + &
                (SCBA_alpha)*(sigma_lesser_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)-sigma_lesser_ph_prev(1:nm(xx),1:nm(xx),xx,jmyz,nee))     
           sigma_greater_ph_prev(1:nm(xx),1:nm(xx),xx,jmyz,nee)=sigma_greater_ph_prev(1:nm(xx),1:nm(xx),xx,jmyz,nee) + &
                (SCBA_alpha)*(sigma_greater_ph(1:nm(xx),1:nm(xx),xx,jmyz,nee)-sigma_greater_ph_prev(1:nm(xx),1:nm(xx),xx,jmyz,nee))
        END DO
     end if
  END DO
end do
  if (gt_root) write(*,*) ee,'scba_iter',SCBA_iter,SCBA_scalar
  
END DO ! END of the SCBA di Born

  DEALLOCATE(g_lesser,g_greater)

end if ! endif phonons

do iyz=1,NKYZ !loop over kyz
   if(k_selec(iyz))then
      imyz = ind_mk(iyz)
      allocate(dosn_loc(1:NMAX,1:NMAX,1:Ncx_d)) ; dosn_loc = 0.0_dp
      allocate(dosp_loc(1:NMAX,1:NMAX,1:Ncx_d)) ; dosp_loc = 0.0_dp
      allocate(Hi_loc(1:NMAX,1:NMAX,1:Ncx_d)) ; Hi_loc=Hi(1:NMAX,1:NMAX,1:Ncx_d,imyz)
   !$omp parallel default(none) &
   !$omp private(nee,xx,i,j,ix,iy,iz,EN,tr,tre,g_lesser_diag_local,g_greater_diag_local,g_r_diag_local,A,B,C,T,X,pt) &
   !$omp shared(ie_lo,ie_hi,gt_root,scba_iter,ee,imyz,Nop,ncx_d,nkyz,nmax,nm,nrz,nsolv,imat,emin,emin_local,Eop,mus,mud,Hi_loc,&
   !$omp sigma_lesser_ph_prev,sigma_greater_ph_prev,subband, &
   !$omp cur,ldos,ndos,pdos,zdos,chtype,neutr,degeneracy,w,temp,con,cone,conb,trans, psipsi, flag,phonons,R_in,R_out) &
   !$omp reduction(+:dosn_loc, dosp_loc)

  ALLOCATE(g_lesser_diag_local(1:NMAX,1:NMAX,1:Ncx_d)); g_lesser_diag_local=0.0_dp
  ALLOCATE(g_greater_diag_local(1:NMAX,1:NMAX,1:Ncx_d)); g_greater_diag_local=0.0_dp
  ALLOCATE(g_r_diag_local(1:NMAX,1:NMAX,1:Ncx_d)); g_r_diag_local=0.0_dp
  ALLOCATE(A(1:nmax,1:nmax)); A=0.0_dp
  allocate(pt(1:Ncx_d-1)); pt=0.0_dp
  allocate(T(1:NMAX,1:NMAX,1:Ncx_d), X(1:NMAX,1:NMAX,1:Ncx_d)); T=0.0_dp; X=0.0_dp
  !$omp do  
  do nee=ie_lo,ie_hi
     EN=emin+emin_local+dble(nee-1)*Eop
     
     if(phonons)then
!!! elastic calculation with the same band profile of the inelastic calculation
        T=0.0_dp
        call RGF(NMAX,flag(nee,imyz),EN,mus,mud,Hi_loc,T,T,&
             g_lesser_diag_local,g_greater_diag_local,g_r_diag_local,tr,tre,pt)
        cur(ee,nee,1:Ncx_d-1,imyz)=pt(1:Ncx_d-1)
        !$omp atomic
        conb(imyz) = conb(imyz) + degeneracy(imyz)*w(ee)*(tr)
        !$omp end atomic
        T(1:NMAX,1:NMAX,1:Ncx_d)=sigma_lesser_ph_prev(1:NMAX,1:NMAX,1:Ncx_d,imyz,nee);  X(1:NMAX,1:NMAX,1:Ncx_d)=sigma_greater_ph_prev(1:NMAX,1:NMAX,1:Ncx_d,imyz,nee)
        call RGF(NMAX,flag(nee,imyz),EN,mus,mud,Hi_loc,&
             T(1:NMAX,1:NMAX,1:Ncx_d),X(1:NMAX,1:NMAX,1:Ncx_d),&
             g_lesser_diag_local,g_greater_diag_local,g_r_diag_local,tr,tre,pt)
        cur(ee,nee,1:Ncx_d-1,imyz)=pt(1:Ncx_d-1)
     else
        T=0.0_dp
        call RGF(NMAX,flag(nee,imyz),EN,mus,mud,Hi_loc,T, T, &
             g_lesser_diag_local,g_greater_diag_local,g_r_diag_local,tr,tre,pt)
        cur(ee,nee,1:Ncx_d-1,imyz)=pt(1:Ncx_d-1)
     end if

     do xx=1,ncx_d
        allocate( C(NM(xx),NM(xx)), B(NM(xx),NM(xx)) )
        B(1:NM(xx),1:NM(xx)) = psipsi(imyz,imat(xx))%H(1:NM(xx),1:NM(xx))
        
        C=g_r_diag_local(1:NM(xx),1:NM(xx),xx)
        ldos(ee,nee,xx,imyz)=-sum(dimag(C*B)) !!-traccia(dimag(C))

        C=g_greater_diag_local(1:NM(xx),1:NM(xx),xx)      
        pdos(ee,nee,xx,imyz)=-sum(dimag(C*B)) !!-traccia(dimag(C))

        C=g_lesser_diag_local(1:NM(xx),1:NM(xx),xx)
        ndos(ee,nee,xx,imyz)= sum(dimag(C*B)) !!traccia(dimag(C))
        
     
        zdos(ee,nee,xx,imyz)= 2.0_dp*ldos(ee,nee,xx,imyz) - pdos(ee,nee,xx,imyz) - ndos(ee,nee,xx,imyz)        
        deallocate(C,B)
     end do
     
     if(phonons)then  
        do xx=1,ncx_d
           allocate( C(NM(xx),NM(xx)), B(NM(xx),NM(xx)) )
           B(1:NM(xx),1:NM(xx)) = sigma_lesser_ph_prev(1:NM(xx),1:NM(xx),xx,imyz,nee); C(1:NM(xx),1:NM(xx)) = g_greater_diag_local(1:NM(xx),1:NM(xx),xx)
           call zgemm('n','n',nm(xx),nm(xx),nm(xx),alpha,B(1:NM(xx),1:NM(xx)),nm(xx),C(1:NM(xx),1:NM(xx)),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))
           R_in (ee,nee,xx,imyz)=traccia(dble(A(1:nm(xx),1:nm(xx))))
           B(1:NM(xx),1:NM(xx)) = sigma_greater_ph_prev(1:NM(xx),1:NM(xx),xx,imyz,nee); C(1:NM(xx),1:NM(xx)) = g_lesser_diag_local(1:NM(xx),1:NM(xx),xx)
           call zgemm('n','n',nm(xx),nm(xx),nm(xx),alpha,B(1:NM(xx),1:NM(xx)),nm(xx),C(1:NM(xx),1:NM(xx)),nm(xx),beta,A(1:nm(xx),1:nm(xx)),nm(xx))
           R_out(ee,nee,xx,imyz)=traccia(dble(A(1:nm(xx),1:nm(xx))))
           deallocate(C,B)
        end do
     end if
     trans(ee,nee,1,imyz)=tr
     trans(ee,nee,2,imyz)=tre
     if(abs((1.0_dp/(1.0_dp+dexp((EN-mus)/(BOLTZ*TEMP)))-1.0_dp/(1.0_dp+dexp((EN-mud)/(BOLTZ*TEMP))))) > 1.0d-20)then
        trans(ee,nee,3,imyz)=tr /(1.0_dp/(1.0_dp+dexp((EN-mus)/(BOLTZ*TEMP)))-1.0_dp/(1.0_dp+dexp((EN-mud)/(BOLTZ*TEMP))))
        trans(ee,nee,4,imyz)=tre/(1.0_dp/(1.0_dp+dexp((EN-mud)/(BOLTZ*TEMP)))-1.0_dp/(1.0_dp+dexp((EN-mus)/(BOLTZ*TEMP))))
     end if
     do xx=1,ncx_d   
        !$omp critical(gt_dos_update)
        SELECT CASE (chtype)
        CASE ('t')  
          if(EN .ge. neutr(xx,imyz))then
              
              dosn_loc(1:NM(xx),1:NM(xx),xx)=dosn_loc(1:NM(xx),1:NM(xx),xx)+&
                   degeneracy(imyz)*w(ee)*(g_lesser_diag_local(1:NM(xx),1:NM(xx),xx))/(2.0_dp*pi)
              
           elseif(EN .lt. neutr(xx,imyz))then 
              
              dosp_loc(1:NM(xx),1:NM(xx),xx)=dosp_loc(1:NM(xx),1:NM(xx),xx)+&
                   degeneracy(imyz)*w(ee)*(g_greater_diag_local(1:NM(xx),1:NM(xx),xx))/(2.0_dp*pi)
              
           end if
        
        CASE ('n')           
          if(EN .ge. neutr(xx,imyz))then 
              
              dosn_loc(1:NM(xx),1:NM(xx),xx)=dosn_loc(1:NM(xx),1:NM(xx),xx)+&
                   degeneracy(imyz)*w(ee)*(g_lesser_diag_local(1:NM(xx),1:NM(xx),xx))/(2.0_dp*pi)
              
           end if
           
        CASE ('p')
          if(EN .lt. neutr(xx,imyz))then
              
              dosp_loc(1:NM(xx),1:NM(xx),xx)=dosp_loc(1:NM(xx),1:NM(xx),xx)+&
                   degeneracy(imyz)*w(ee)*(g_greater_diag_local(1:NM(xx),1:NM(xx),xx))/(2.0_dp*pi)
              
           end if
        END SELECT
        !$omp end critical(gt_dos_update)
     end do
     !$omp atomic
     con(imyz) = con(imyz)  + degeneracy(imyz)*w(ee)*(tr)
     !$omp end atomic
  
     !$omp atomic
     cone(imyz)= cone(imyz) + degeneracy(imyz)*w(ee)*(tre)
     !$omp end atomic
          
  enddo  ! Nop
 !$omp end do nowait
     
  DEALLOCATE(g_lesser_diag_local)
  DEALLOCATE(g_greater_diag_local)
  DEALLOCATE(g_r_diag_local)
  DEALLOCATE(A,X,T)
  deallocate(pt)

 !$omp end parallel

  
  !
  do xx=1,Ncx_d
     dosn(1:NM(xx),1:NM(xx),xx,imyz) = dosn(1:NM(xx),1:NM(xx),xx,imyz) + dosn_loc(1:NM(xx),1:NM(xx),xx)
     dosp(1:NM(xx),1:NM(xx),xx,imyz) = dosp(1:NM(xx),1:NM(xx),xx,imyz) + dosp_loc(1:NM(xx),1:NM(xx),xx)
  end do
!
deallocate(dosn_loc,dosp_loc)
deallocate(Hi_loc)
!
end if !end if k_selec
end do !end loop kyz
     
flag_history(:,:,ee)=flag(:,:)
enddo     ! Nsub

  if(phonons)deallocate(sigma_greater_ph_prev)
  if(phonons)deallocate(sigma_lesser_ph_prev)
  if(phonons)deallocate(sigma_greater_ph)
  if(phonons)deallocate(sigma_lesser_ph)
  if(phonons)deallocate(SCBA_error,SCBA_x,SCBA_f)
  deallocate(flag)
  ! MPI: sum integrated matrices and spectra only; never gather full G/Sigma.
  call sum_root_complex(dosn,size(dosn,kind=8))
  call sum_root_complex(dosp,size(dosp,kind=8))
  call sum_root_real(con,size(con,kind=8))
  call sum_root_real(cone,size(cone,kind=8))
  call sum_root_real(conb,size(conb,kind=8))
  call sum_root_real(cur,size(cur,kind=8))
  call sum_root_real(ldos,size(ldos,kind=8))
  call sum_root_real(zdos,size(zdos,kind=8))
  call sum_root_real(ndos,size(ndos,kind=8))
  call sum_root_real(pdos,size(pdos,kind=8))
  call sum_root_real(trans,size(trans,kind=8))
  if(phonons)then
     call sum_root_real(R_in,size(R_in,kind=8))
     call sum_root_real(R_out,size(R_out,kind=8))
  endif
  call sum_root_integer(flag_history,size(flag_history,kind=8))
  if(.not.gt_root)then
     ! Local allocatables are automatically released on return.
     deallocate(NM,KGt)
     return
  endif
  ! Preserve the original interpolation order, including across rank boundaries.
  do ee=1,Nsub
     do imyz=1,NMK
  do nee= 2,Nop-1
     if(flag_history(nee,imyz,ee)/=0)then
        ldos(ee,nee,1:ncx_d,imyz)=( ldos(ee,nee-1,1:ncx_d,imyz) + ldos(ee,nee+1,1:ncx_d,imyz) )/2.0_dp
        ndos(ee,nee,1:ncx_d,imyz)=( ndos(ee,nee-1,1:ncx_d,imyz) + ndos(ee,nee+1,1:ncx_d,imyz) )/2.0_dp
        pdos(ee,nee,1:ncx_d,imyz)=( pdos(ee,nee-1,1:ncx_d,imyz) + pdos(ee,nee+1,1:ncx_d,imyz) )/2.0_dp
        cur(ee,nee,1:Ncx_d-1,imyz)=( cur(ee,nee-1,1:Ncx_d-1,imyz) + cur(ee,nee+1,1:Ncx_d-1,imyz) )/2.0_dp
        trans(ee,nee,1:4,imyz)=( trans(ee,nee-1,1:4,imyz) + trans(ee,nee+1,1:4,imyz) )/2.0_dp
     end if
  end do
     enddo
  enddo
  deallocate(flag_history)

 write(*,*) 
 write(*,*) 'Writing output files ...'
 write(*,*) 

   t1=SECNDS(0.0)

do iyz=1,NKYZ  
   if(k_selec(iyz))then
      imyz = ind_mk(iyz)
  ! ==========  End of parallel resolution ===========================
if(imyz <= 10)then

if(phonons)then
   OPEN(UNIT=10,FILE=TRIM(outdir)//'scat_pdens_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=20,FILE=TRIM(outdir)//'scat_ndens_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=30,FILE=TRIM(outdir)//'scat_LDOS_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=60,FILE=TRIM(outdir)//'scat_ZDOS_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=40,FILE=TRIM(outdir)//'scat_Jdens_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=41,FILE=TRIM(outdir)//'scat_Jx_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=50,FILE=TRIM(outdir)//'scat_Jspectrum_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=51,FILE=TRIM(outdir)//'scat_Tspectrum_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=61,FILE=TRIM(outdir)//'scat_subv_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=62,FILE=TRIM(outdir)//'scat_subc_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
else
   OPEN(UNIT=10,FILE=TRIM(outdir)//'bal_pdens_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=20,FILE=TRIM(outdir)//'bal_ndens_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=30,FILE=TRIM(outdir)//'bal_LDOS_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=60,FILE=TRIM(outdir)//'bal_ZDOS_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=40,FILE=TRIM(outdir)//'bal_Jdens_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=41,FILE=TRIM(outdir)//'bal_Jx_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=50,FILE=TRIM(outdir)//'bal_Jspectrum_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=51,FILE=TRIM(outdir)//'bal_Tspectrum_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=61,FILE=TRIM(outdir)//'bal_subv_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=62,FILE=TRIM(outdir)//'bal_subc_convergence_kyz_'//TRIM(STRINGA(iyz))//'_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
end if


  do xx=1,ncx_d
     if(nsolv > 0) write(61,*)(xx-1)*ac1*1.0d7,subband(nsolv,xx,imyz)
     write(62,*)(xx-1)*ac1*1.0d7,subband(nsolv+1,xx,imyz)
   end do
   
do nee=1,Nop
   do ee=1,Nsub
      emin_local=en_global(ee) 
      EN=emin+emin_local+dble(nee-1)*Eop
      do xx=1,ncx_d
         write(10,*)(xx-1)*ac1*1.0d7,EN,pdos(ee,nee,xx,imyz)
         write(20,*)(xx-1)*ac1*1.0d7,EN,ndos(ee,nee,xx,imyz)
         write(30,*)(xx-1)*ac1*1.0d7,EN,ldos(ee,nee,xx,imyz)
         write(60,*)(xx-1)*ac1*1.0d7,EN,zdos(ee,nee,xx,imyz)
      end do
      do xx=1,ncx_d-1
         write(40,*)dble(xx-0.5)*ac1*1.0d7,EN,degeneracy(imyz)*cur(ee,nee,xx,imyz)
      end do
      write(10,*)
      write(20,*)
      write(30,*)
      write(60,*)
      write(40,*)
      write(50,*)EN,degeneracy(imyz)*trans(ee,nee,1,imyz),degeneracy(imyz)*trans(ee,nee,2,imyz)
      write(51,*)EN,degeneracy(imyz)*trans(ee,nee,3,imyz),degeneracy(imyz)*trans(ee,nee,4,imyz)
   end do
end do
do xx=1,ncx_d-1
   ttr=0.0_dp
   do ee=1,Nsub
      do nee=1,Nop
         ttr=ttr+degeneracy(imyz)*w(ee)*cur(ee,nee,xx,imyz)
      end do
   end do
   write(41,*)(xx-1)*ac1*1.0d7,ttr/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
end do
end if


CLOSE (UNIT=10)
CLOSE (UNIT=20)
CLOSE (UNIT=60)
CLOSE (UNIT=30)
CLOSE (UNIT=40)
CLOSE (UNIT=41)
CLOSE (UNIT=50)
CLOSE (UNIT=51)
CLOSE (UNIT=61)
CLOSE (UNIT=62)

!!!stop

if(.not.onlyT)then    
   imyz=ind_mk(iyz)
   Write(*,*) 'Transforming the carrier density',', ikyz =',iyz,imyz

  ! t1=SECNDS(0.0)
   
   call omp_set_num_threads(Nomp)
   
  !$omp parallel default(none) private(xx,n,i,j,ii) &
  !$omp shared(chtype,imyz,imat,NCX_D,Nrx,Ndeltax,Ndeltay,Ndeltaz,NM,dosn,dosp, &
  !$omp PSI_CHARGE,charge_n,charge_p,to2_lft,to2_bot,comp_ch)
   
  !$omp do reduction(+: charge_n, charge_p )
   do xx=1,NCX_D
      do ii=1,Ndeltax
         
         if((chtype .eq. 'n') .or. (chtype .eq. 't'))then
            do i=1,NM(xx)
               do j=1,NM(xx)
                  charge_n(ii+(xx-1)*Ndeltax,1+to2_lft:Ndeltay+1+to2_lft ,1+to2_bot:Ndeltaz+1+to2_bot )=&
                       charge_n(ii+(xx-1)*Ndeltax,1+to2_lft:Ndeltay+1+to2_lft ,1+to2_bot:Ndeltaz+1+to2_bot ) &
                       + dimag(dosn(i,j,xx,imyz)*psi_charge(imyz,imat(xx))%K(i+(j-1)*NM(xx),ii,1:Ndeltay+1,1:Ndeltaz+1))
               end do
            end do
         end if
         
         if((chtype .eq. 'p') .or. (chtype .eq. 't'))then
            do i=1,NM(xx)
               do j=1,NM(xx)
                  charge_p(ii+(xx-1)*Ndeltax,1+to2_lft:Ndeltay+1+to2_lft ,1+to2_bot:Ndeltaz+1+to2_bot )=&
                       charge_p(ii+(xx-1)*Ndeltax,1+to2_lft:Ndeltay+1+to2_lft ,1+to2_bot:Ndeltaz+1+to2_bot )  &
                       - dimag(dosp(i,j,xx,imyz)*psi_charge(imyz,imat(xx))%K(i+(j-1)*NM(xx),ii,1:Ndeltay+1,1:Ndeltaz+1))
               end do
            end do
         end if
            
      end do
   end do
   !$omp end do nowait
   !$omp end parallel

   
   
end if

end if
end do ! end do iyz

if(phonons)then
   OPEN(UNIT=10,FILE=TRIM(outdir)//'scat_pdens_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=20,FILE=TRIM(outdir)//'scat_ndens_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=30,FILE=TRIM(outdir)//'scat_LDOS_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=40,FILE=TRIM(outdir)//'scat_Jdens_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=50,FILE=TRIM(outdir)//'scat_Jspectrum_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=41,FILE=TRIM(outdir)//'scat_Jx_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=42,FILE=TRIM(outdir)//'scat_Junbalance_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=43,FILE=TRIM(outdir)//'scat_Qdens_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=44,FILE=TRIM(outdir)//'scat_Rin_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=45,FILE=TRIM(outdir)//'scat_Rout_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=47,FILE=TRIM(outdir)//'scat_Jdxx_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=51,FILE=TRIM(outdir)//'scat_Qx_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
else
   OPEN(UNIT=10,FILE=TRIM(outdir)//'bal_pdens_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=20,FILE=TRIM(outdir)//'bal_ndens_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=30,FILE=TRIM(outdir)//'bal_LDOS_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=40,FILE=TRIM(outdir)//'bal_Jdens_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=41,FILE=TRIM(outdir)//'bal_Jx_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
   OPEN(UNIT=50,FILE=TRIM(outdir)//'bal_Jspectrum_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
end if


do nee=1,Nop
   do ee=1,Nsub
      emin_local=en_global(ee) !local minimum
      EN=emin+emin_local+dble(nee-1)*Eop
      
      do xx=1,ncx_d
         sumt=0.0_dp
         do iyz=1,nkyz
            if(k_selec(iyz))  imyz =  ind_mk(iyz);  sumt=sumt+pdos(ee,nee,xx,imyz)*degeneracy(imyz)
         end do
         write(10,*)(xx-1)*ac1*1.0d7,EN,sumt
      end do
      do xx=1,ncx_d
         sumt=0.0_dp
         do iyz=1,nkyz
            if(k_selec(iyz))  imyz =  ind_mk(iyz);  sumt=sumt+ndos(ee,nee,xx,imyz)*degeneracy(imyz)
         end do
         write(20,*)(xx-1)*ac1*1.0d7,EN,sumt
      end do
      do xx=1,ncx_d
         sumt=0.0_dp
         do iyz=1,nkyz
            if(k_selec(iyz))  imyz =  ind_mk(iyz);  sumt=sumt+ldos(ee,nee,xx,imyz)*degeneracy(imyz)
         end do
         write(30,*)(xx-1)*ac1*1.0d7,EN,sumt
      end do
      do xx=1,ncx_d-1
         sumt=0.0_dp
         do iyz=1,nkyz
            if(k_selec(iyz))  imyz =  ind_mk(iyz);    sumt=sumt+cur(ee,nee,xx,imyz)*degeneracy(imyz)
         end do
         write(40,*)(xx-1)*ac1*1.0d7,EN,sumt/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
      end do
      sums=0.0_dp
      sumt=0.0_dp
      do iyz=1,nkyz
         if(k_selec(iyz))then
            imyz =  ind_mk(iyz)
            sumt=sumt+degeneracy(imyz)*trans(ee,nee,1,imyz)/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
            sums=sums+degeneracy(imyz)*trans(ee,nee,2,imyz)/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
         end if
      end do
      write(50,*)EN,sumt,sums
      !
      if (phonons) then
      do  xx=1,ncx_d-2
         sumt=0.0_dp
         do iyz=1,nkyz
            if(k_selec(iyz)) imyz =  ind_mk(iyz);sumt=sumt+(cur(ee,nee,xx+1,imyz)-cur(ee,nee,xx,imyz))*degeneracy(imyz)
         end do
         write(42,*)xx*ac1*1.0d7,EN,sumt/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
      end do
      
      do  xx=1,ncx_d-2
         sumt=0.0_dp
         do iyz=1,nkyz
            if(k_selec(iyz))imyz =  ind_mk(iyz); sumt=sumt+(cur(ee,nee,xx+1,imyz)-cur(ee,nee,xx,imyz))*degeneracy(imyz)
         end do
         write(43,*)(xx)*ac1*1.0d7,EN,-EN*sumt/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
      end do
      write(42,*)
      write(43,*)
   end if
      
      write(10,*)
      write(20,*)
      write(30,*)
      write(40,*)
   end do
end do

if(phonons)then
   do nee=1,Nop
      do ee=1,Nsub
         emin_local=en_global(ee) !local minimum
         EN=emin+emin_local+dble(nee-1)*Eop
         do xx=1,ncx_d
            sumt=0.0_dp
            do iyz=1,nkyz
               if(k_selec(iyz))  imyz =  ind_mk(iyz);  sumt=sumt+R_in(ee,nee,xx,imyz)*degeneracy(imyz)
            end do
            write(44,*)xx*ac1*1.0d7,EN,sumt/dble(NCY*NCZ)
         end do
         do xx=1,ncx_d
            sumt=0.0_dp
            do iyz=1,nkyz
               if(k_selec(iyz))imyz =  ind_mk(iyz);    sumt=sumt+R_out(ee,nee,xx,imyz)*degeneracy(imyz)
            end do
            write(45,*)xx*ac1*1.0d7,EN,sumt/dble(NCY*NCZ)
         end do
         
!!$         do xx=1,ncx_d-1
!!$            if(xx==1)then
!!$               sums=0.0_dp
!!$               sumt=0.0_dp
!!$               do iyz=1,nkyz
!!$                  if(k_selec(iyz))  imyz =  ind_mk(iyz);    sumt=sumt+cur(ee,nee,xx,imyz)*degeneracy(imyz)
!!$               end do
!!$            else
!!$               sumt=0.0_dp
!!$               do iyz=1,nkyz
!!$                  if(k_selec(iyz))  imyz =  ind_mk(iyz);    sumt=sumt+(R_in(ee,nee,xx,imyz)-R_out(ee,nee,xx,imyz))*degeneracy(imyz)
!!$               end do
!!$            end if
!!$            write(46,*)(xx-1)*ac1*1.0d7,EN,(sumt+sums)/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
!!$            sums=sumt+sums
!!$         end do
         
         do xx=ncx_d-1,1,-1
            if(xx==ncx_d-1)then
               sums=0.0_dp
               sumt=0.0_dp
               do iyz=1,nkyz
                  if(k_selec(iyz))  imyz =  ind_mk(iyz);    sumt=sumt+cur(ee,nee,xx,imyz)*degeneracy(imyz)
               end do
            else
               sumt=0.0_dp
               do iyz=1,nkyz
                  if(k_selec(iyz))  imyz =  ind_mk(iyz);    sumt=sumt-(R_in(ee,nee,xx+1,imyz)-R_out(ee,nee,xx+1,imyz))*degeneracy(imyz)
               end do
            end if
            write(47,*)(xx-1)*ac1*1.0d7,EN,(sumt+sums)/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
            sums=sumt+sums
         end do
      write(44,*)
      write(45,*)
!!$      write(46,*)
      write(47,*)
   end do
end do
close(42)
close(43)
close(44)
close(45)
!!$close(46)
close(47)

do xx=1,ncx_d-2
   ttr=0.0_dp
   do iyz=1,NKYZ
      if(k_selec(iyz))then
         imyz =  ind_mk(iyz) 
         do ee=1,Nsub
            do nee=1,Nop
               emin_local=en_global(ee) !local minimum
               EN=emin+emin_local+dble(nee-1)*Eop
               ttr=ttr+degeneracy(imyz)*w(ee)* (-EN) * (cur(ee,nee,xx+1,imyz)-cur(ee,nee,xx,imyz))
            end do
         end do
      end if
   end do
   write(51,*)(xx)*ac1*1.0d7,ttr/dble(NCY*NCZ)/ac1/(hbar*2.0_dp*pi)*ELCH**2
end do
close(51)

end if
      
do xx=1,ncx_d-1
   ttr=0.0_dp
   do iyz=1,NKYZ
      if(k_selec(iyz))then
         imyz =  ind_mk(iyz) 
         do ee=1,Nsub
            do nee=1,Nop
               ttr=ttr+degeneracy(imyz)*w(ee)*cur(ee,nee,xx,imyz)
            end do
         end do
      end if
   end do
   write(41,*)(xx-1)*ac1*1.0d7,ttr/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
end do


close(10)
close(20)
close(30)
close(40)
close(50)
close(41)

deallocate(trans)
deallocate(ldos)
deallocate(zdos)
deallocate(ndos)
deallocate(pdos)
deallocate(cur)
deallocate(dosn)
deallocate(dosp)
if(phonons)deallocate(R_in,R_out)

deallocate(subband)
deallocate(Hi)
     


charge_n=abs(charge_n)/(DX*DY*DZ)/dble(NCY*NCZ)
charge_p=abs(charge_p)/(DX*DY*DZ)/dble(NCY*NCZ)



charge_n(NTOT_X,1:NTOT_Y,1:NTOT_Z)=charge_n((Ncx_d-1)*Ndeltax+1,1:NTOT_Y,1:NTOT_Z)
charge_p(NTOT_X,1:NTOT_Y,1:NTOT_Z)=charge_p((Ncx_d-1)*Ndeltax+1,1:NTOT_Y,1:NTOT_Z)

open(unit=10,file='caricx_'//TRIM(STRINGA(ext_iter))//'.dat',status='unknown')
if(chtype == 'n')then
do xx=1,1!Ncx_d
   do ix=1,1!Ndeltax
      do iz=1,NTOT_Z
         do iy=1,NTOT_Y
            write(10,*)(iy-1)*deltay*1d7,(iz-1)*deltaz*1d7,charge_n(ix+(xx-1)*Ndeltax,iy,iz)
         end do
         write(10,*)
      end do
   end do
end do
else
do xx=1,1!Ncx_d
   do ix=1,1!Ndeltax
      do iz=1,NTOT_Z
         do iy=1,NTOT_Y
            write(10,*)(iy-1)*deltay*1d7,(iz-1)*deltaz*1d7,charge_p(ix+(xx-1)*Ndeltax,iy,iz)
         end do
         write(10,*)
      end do
   end do
end do
end if
close(10)

open(unit=10,file='caricy_'//TRIM(STRINGA(ext_iter))//'.dat',status='unknown')
OPEN(UNIT=11,FILE=TRIM(outdir)//'charge_n2D_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
if(chtype == 'n')then
do xx=1,Ncx_d
   do ix=1,Ndeltax
      n_2D=0.0_dp
      do iz=1,NTOT_Z
         do iy=NTOT_Y/2+1,NTOT_Y/2+1
            write(10,*)ix+(xx-1)*Ndeltax,iz,charge_n(ix+(xx-1)*Ndeltax,iy,iz)
         end do
         do iy=1,NTOT_Y
            n_2D=n_2D+charge_n(ix+(xx-1)*Ndeltax,iy,iz)*deltaz/NTOT_Y
         end do
      end do
      write(11,*)ix+(xx-1)*Ndeltax,n_2D
      write(10,*)
   end do
end do
else
do xx=1,Ncx_d
   do ix=1,Ndeltax
      do iz=1,NTOT_Z
         do iy=NTOT_Y/2,NTOT_Y/2
            write(10,*)ix+(xx-1)*Ndeltax,iz,charge_p(ix+(xx-1)*Ndeltax,iy,iz)
         end do
      end do
      write(10,*)
   end do
end do
end if

close(10)
close(11)
if(chtype == 't')then
OPEN(UNIT=11,FILE=TRIM(outdir)//'charge_n2D_convergence_vd_'//TRIM(STRINGA(ss))//'_vg_'//TRIM(STRINGA(gg))//'.dat',STATUS='replace')
do xx=1,Ncx_d
   do ix=1,Ndeltax
      n_2D=0.0_dp
      do iz=1,NTOT_Z
         do iy=1,NTOT_Y
            n_2D=n_2D+(charge_p(ix+(xx-1)*Ndeltax,iy,iz)-charge_n(ix+(xx-1)*Ndeltax,iy,iz))*deltaz/NTOT_Y
         end do
      end do
      write(11,*)ix+(xx-1)*Ndeltax,n_2D
      write(10,*)
   end do
end do
   
close(11)
end if

deallocate(KGt)
deallocate(NM,degeneracy,Ry,Rz)
if(allocated(Dac_x)) deallocate(Dac_x)
if(allocated(Dop_g_x)) deallocate(Dop_g_x)
if(allocated(Nop_g_x)) deallocate(Nop_g_x)

t2=SECNDS(t1)
WRITE(*,*)'TIME SPENT TO COMPUTE THE CHARGE (s)',t2
WRITE(*,*)     

  IDScurrent=sum(con(1:NMK))/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
  ISDcurrent=sum(cone(1:NMK))/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
  if(phonons)then
     IDScurrentb=sum(conb(1:NMK))/dble(NCY*NCZ)/(hbar*2.0_dp*pi)*ELCH**2
  else
     IDScurrentb=IDScurrent
  end if
  
  write(*,*)
  write(*,*)'IDScurrent =',IDScurrent,ISDcurrent
  write(*,*)
  write(*,*)'Bal_IDScurrent=', IDScurrentb
  
  Gcon=sum(con(1:NMK))/abs(mud-mus)

  write(*,*)'Gcon=',Gcon,sum(cone(1:nmk))/abs(mud-mus)
  write(*,*)

  deallocate(con,cone,conb)

!stop
END SUBROUTINE negf_mixed



subroutine RGF(nmax,ff,E,mul,mur,Hii,sigma_lesser_ph,sigma_greater_ph,ndens,pdens,ldos,tr,tre,cur) 

  implicit none
  
  INTEGER, intent(inout)    :: ff 
  INTEGER                   :: nmax,i,j,l,s,imyz
  REAL(dp), intent(in)      :: E,mul,mur
  REAL(dp), intent(out)     :: tr,tre
  REAL(dp) , intent(out)    :: cur(Ncx_d-1)
  COMPLEX(dp), intent(in)   :: Hii(nmax,nmax,ncx_d),sigma_lesser_ph(nmax,nmax,Ncx_d),sigma_greater_ph(nmax,nmax,Ncx_d)
  COMPLEX(dp), allocatable  :: sig(:,:),sigmal(:,:),sigmar(:,:) !,sigma_r_ph(:,:)
  COMPLEX(dp), allocatable  :: Gn(:,:),Gp(:,:),G00(:,:),GN0(:,:)
  !COMPLEX(dp), allocatable :: Gl(:,:,:),Gln(:,:,:),Glp(:,:,:)
  COMPLEX(dp),intent(out)   :: ldos(nmax,nmax,ncx_d),ndens(nmax,nmax,ncx_d),pdens(nmax,nmax,ncx_d)
  COMPLEX(dp), allocatable  :: H00(:,:),H10(:,:)
  COMPLEX(dp), allocatable  :: A(:,:),B(:,:),C(:,:),Id(:,:)
  COMPLEX(dp) :: z
  real(dp)    :: zeta

  imyz=ind_mk(iyz)
  
if(ff == 0)then

   allocate( Gn(nmax,nmax), Gp(nmax,nmax), G00(nmax,nmax), GN0(nmax,nmax) ); Gn=0.0_dp; Gp=0.0_dp; G00=0.0_dp; GN0=0.0_dp
   allocate( sig(nmax,nmax), sigmal(nmax,nmax), sigmar(nmax,nmax) ); sig=0.0_dp; sigmal=0.0_dp; sigmar=0.0_dp
   allocate( H00(nmax,nmax), H10(nmax,nmax), A(nmax,nmax), B(nmax,nmax), C(nmax,nmax), Id(nmax,nmax) ); A=0.0_dp; B=0.0_dp; C=0.0_dp
   
  z=dcmplx(E,0.0d-3)

  !Gln=0.0_dp
  !Glp=0.0_dp
  !Gl=0.0_dp
  ldos=0.0_dp
  ndens=0.0_dp
  pdens=0.0_dp
  cur=0.0_dp

 !! do l=1,ncx_d
 !!    sigma_lesser_ph(1:nm(l),1:nm(l),l)=(sigma_lesser_ph(1:nm(l),1:nm(l),l) - &
 !!         transpose(dconjg(sigma_lesser_ph(1:nm(l),1:nm(l),l))))/2.0_dp
 !!    sigma_greater_ph(1:nm(l),1:nm(l),l)=(sigma_greater_ph(1:nm(l),1:nm(l),l) - &
 !!         transpose(dconjg(sigma_greater_ph(1:nm(l),1:nm(l),l))))/2.0_dp
 !! end do
  
! self energy on the left contact
  l=1
  Id(1:nm(l),1:nm(l))=Si(imyz,imat(l))%H(1:NM(l),1:NM(l))
 
  !sigma_r_ph(1:nm(l),1:nm(l))=(sigma_greater_ph(1:nm(l),1:nm(l),l) - sigma_lesser_ph(1:nm(l),1:nm(l),l))/2.0_dp
  H00(1:nm(l),1:nm(l))=Hii(1:nm(l),1:nm(l),l)+(sigma_greater_ph(1:nm(l),1:nm(l),l) - sigma_lesser_ph(1:nm(l),1:nm(l),l))/2.0_dp !sigma_r_ph(1:nm(l),1:nm(l))
  H10(1:nm(l),1:nm(l)) = TL(imyz,ihet(l))%H(1:NM(l),1:NM(l)) !!!! H_{1,0}
  A(1:nm(l),1:nm(l))=transpose(dconjg(H10(1:nm(l),1:nm(l))))
  !
  call oldsancho(nm(l),E,eta,H00(1:nm(l),1:nm(l)),A(1:nm(l),1:nm(l)),id(1:nm(l),1:nm(l)),G00(1:nm(l),1:nm(l))) 
  s = 0
  do i=1,nm(l)
     do j=1,nm(l)
        if ( G00(i,j) /= G00(i,j) )then
           G00=0.0_dp
           s=1;ff=l
           exit
        end if
     end do
  end do
  !
!!$  if(s == 1 ) then
!!$     write(*,*)'using reduced eta for E =',E
!!$     call oldsancho(nm(l),E,sqrt(eta),H00(1:nm(l),1:nm(l)),A(1:nm(l),1:nm(l)),id(1:nm(l),1:nm(l)),G00(1:nm(l),1:nm(l)))
!!$     !
!!$     do i=1,nm(l)
!!$        do j=1,nm(l)
!!$           if ( G00(i,j) /= G00(i,j) )then
!!$              G00=0.0_dp
!!$              write(*,*)'NaN warning! Pb w lft snch. Eliminating E =',E
!!$              ff=l
!!$              exit
!!$           !else
!!$           !   write(*,*)'Convergence attained for E =',E
!!$           end if
!!$        end do
!!$     end do
!!$  end if
  H10(1:nm(l),1:nm(l))=TL(imyz,ihet(l))%H(1:NM(l),1:NM(l))  !!!! H_{1,0}
  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,H10(1:nm(l),1:nm(l)),nm(l),G00(1:nm(l),1:nm(l)),nm(l),beta,A(1:nm(l),1:nm(l)),nm(l)) 
  call zgemm('n','c',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),H10(1:nm(l),1:nm(l)),nm(l),beta,sigmal(1:nm(l),1:nm(l)),nm(l))  
  A(1:nm(l),1:nm(l))=z*Id(1:nm(l),1:nm(l))-H00(1:nm(l),1:nm(l))-sigmal(1:nm(l),1:nm(l))
  call invert(A(1:nm(l),1:nm(l)),nm(l),nm(l))
  ldos(1:nm(l),1:nm(l),l)=A(1:nm(l),1:nm(l))!Gl(1:nm(l),1:nm(l),l)=A(1:nm(l),1:nm(l))

  zeta=(E-mul)/(BOLTZ*TEMP)
  sig(1:nm(l),1:nm(l))=-(sigmal(1:nm(l),1:nm(l))-transpose(dconjg(sigmal(1:nm(l),1:nm(l)))))*ferm(zeta) 
  sig(1:nm(l),1:nm(l))=sig(1:nm(l),1:nm(l))+sigma_lesser_ph(1:nm(l),1:nm(l),l)
  
  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),sig(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l))
  call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),A(1:nm(l),1:nm(l)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
  !C(1:nm(l),1:nm(l))=(C(1:nm(l),1:nm(l))-transpose(dconjg(C(1:nm(l),1:nm(l)))))/2.0_dp
  ndens(1:nm(l),1:nm(l),l)=C(1:nm(l),1:nm(l))!Gln(1:nm(l),1:nm(l),l)=C(1:nm(l),1:nm(l))

  sig(1:nm(l),1:nm(l))=(sigmal(1:nm(l),1:nm(l))-transpose(dconjg(sigmal(1:nm(l),1:nm(l)))))*ferm(-zeta)
  sig(1:nm(l),1:nm(l))=sig(1:nm(l),1:nm(l))+sigma_greater_ph(1:nm(l),1:nm(l),l)

  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),sig(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l))
  call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),A(1:nm(l),1:nm(l)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
  pdens(1:nm(l),1:nm(l),l)=C(1:nm(l),1:nm(l))!Glp(1:nm(l),1:nm(l),l)=C(1:nm(l),1:nm(l))

  
  Do l=2,Ncx_d-1
 
     Id(1:nm(l),1:nm(l))=Si(imyz,imat(l))%H(1:NM(l),1:NM(l))
     H00(1:nm(l),1:nm(l))=Hii(1:nm(l),1:nm(l),l)+(sigma_greater_ph(1:nm(l),1:nm(l),l) - sigma_lesser_ph(1:nm(l),1:nm(l),l))/2.0_dp !sigma_r_ph(1:nm(l),1:nm(l))
     H10(1:nm(l),1:nm(l-1))=TL(imyz,ihet(l))%H(1:NM(l),1:NM(l-1)) !!!! H_{l,l-1}
   
     !call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),Gl(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l)) 
     call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),ldos(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l)) 
     call zgemm('n','c',nm(l),nm(l),nm(l-1),alpha,B(1:nm(l),1:nm(l-1)),nm(l),H10(1:nm(l),1:nm(l-1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
     A(1:nm(l),1:nm(l))=z*Id(1:nm(l),1:nm(l))-H00(1:nm(l),1:nm(l))-C(1:nm(l),1:nm(l))              
     call invert(A(1:nm(l),1:nm(l)),nm(l),nm(l))
     ldos(1:nm(l),1:nm(l),l)=A(1:nm(l),1:nm(l))!Gl(1:nm(l),1:nm(l),l)=A(1:nm(l),1:nm(l))     

     sig(1:nm(l-1),1:nm(l-1))=ndens(1:nm(l-1),1:nm(l-1),l-1)!Gln(1:nm(l-1),1:nm(l-1),l-1)
     call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),sig(1:nm(l-1),1:nm(l-1)),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l)) 
     call zgemm('n','c',nm(l),nm(l),nm(l-1),alpha,B(1:nm(l),1:nm(l-1)),nm(l),H10(1:nm(l),1:nm(l-1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
     C(1:nm(l),1:nm(l))=C(1:nm(l),1:nm(l))+sigma_lesser_ph(1:nm(l),1:nm(l),l)

     call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),C(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l)) 
     call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),A(1:nm(l),1:nm(l)),nm(l),beta,Gn(1:nm(l),1:nm(l)),nm(l))
     ndens(1:nm(l),1:nm(l),l)=Gn(1:nm(l),1:nm(l))!Gln(1:nm(l),1:nm(l),l)=Gn(1:nm(l),1:nm(l))

     sig(1:nm(l-1),1:nm(l-1))=pdens(1:nm(l-1),1:nm(l-1),l-1)!Glp(1:nm(l-1),1:nm(l-1),l-1)
     call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),sig(1:nm(l-1),1:nm(l-1)),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l))
     call zgemm('n','c',nm(l),nm(l),nm(l-1),alpha,B(1:nm(l),1:nm(l-1)),nm(l),H10(1:nm(l),1:nm(l-1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))

     C(1:nm(l),1:nm(l))=C(1:nm(l),1:nm(l))+sigma_greater_ph(1:nm(l),1:nm(l),l)

     call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),C(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l))
     call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),A(1:nm(l),1:nm(l)),nm(l),beta,Gp(1:nm(l),1:nm(l)),nm(l))
  !!!   !Gp(1:nm(l),1:nm(l))=(Gp(1:nm(l),1:nm(l))-transpose(dconjg(Gp(1:nm(l),1:nm(l)))))/2.0_dp
     pdens(1:nm(l),1:nm(l),l)=Gp(1:nm(l),1:nm(l))!Glp(1:nm(l),1:nm(l),l)=Gp(1:nm(l),1:nm(l))

  enddo
  
! self energy on the right contact
  l=Ncx_d

  Id(1:nm(l),1:nm(l))=Si(imyz,imat(l))%H(1:NM(l),1:NM(l))
 
  !sigma_r_ph(1:nm(l),1:nm(l))=(sigma_greater_ph(1:nm(l),1:nm(l),l) - sigma_lesser_ph(1:nm(l),1:nm(l),l))/2.0_dp
  H00(1:nm(l),1:nm(l))=Hii(1:nm(l),1:nm(l),l)+(sigma_greater_ph(1:nm(l),1:nm(l),l) - sigma_lesser_ph(1:nm(l),1:nm(l),l))/2.0_dp !sigma_r_ph(1:nm(l),1:nm(l))
  H10(1:nm(l),1:nm(l))=TL(imyz,ihet(l+1))%H(1:NM(l),1:NM(l))   !!! H(N+1,N)
  
  call oldsancho(nm(l),E,eta,H00(1:nm(l),1:nm(l)),H10(1:nm(l),1:nm(l)),id(1:nm(l),1:nm(l)),G00(1:nm(l),1:nm(l)))
  s=0
  do i=1,nm(l)
     do j=1,nm(l)
        if ( G00(i,j) /= G00(i,j) )then
           G00=0.0_dp
           s=1; ff=l
           exit
        end if
     end do
  end do  

  !
!!$  if( s==1 ) then
!!$     write(*,*)'using reduced eta for E =',E
!!$     call oldsancho(nm(l),E,sqrt(eta),H00(1:nm(l),1:nm(l)),H10(1:nm(l),1:nm(l)),id(1:nm(l),1:nm(l)),G00(1:nm(l),1:nm(l)))
!!$     !
!!$     do i=1,nm(l)
!!$        do j=1,nm(l)
!!$           if ( G00(i,j) /= G00(i,j) )then
!!$              G00=0.0_dp
!!$              write(*,*)'NaN warning! Pb w rgt snch. Eliminating E =',E
!!$              ff=l
!!$              exit
!!$           !else
!!$           !   write(*,*)'Convergence attained for E =',E
!!$           end if
!!$        end do
!!$     end do
!!$  end if
  !!if( traccia(dimag(- G00(1:nm(l),1:nm(l)))) <= 0.0d0 )then 
  !!   G00=0.0_dp
  !!   ff=l
  !!   !write(*,*)'pb w snch r, E=',E,traccia(dimag(- G00(1:nm(l),1:nm(l))))
  !!end if

  call zgemm('c','n',nm(l),nm(l),nm(l),alpha,H10(1:nm(l),1:nm(l)),nm(l),G00(1:nm(l),1:nm(l)),nm(l),beta,A(1:nm(l),1:nm(l)),nm(l)) 
  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),H10(1:nm(l),1:nm(l)),nm(l),beta,sigmar(1:nm(l),1:nm(l)),nm(l)) 

  H10(1:nm(l),1:nm(l-1))=TL(imyz,ihet(l))%H(1:NM(l),1:NM(l-1)) !!! H(N,N-1)
!  call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),Gl(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l)) 
  call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),ldos(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l)) 
  call zgemm('n','c',nm(l),nm(l),nm(l-1),alpha,B(1:nm(l),1:nm(l-1)),nm(l),H10(1:nm(l),1:nm(l-1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))

  G00(1:nm(l),1:nm(l))=z*Id(1:nm(l),1:nm(l))-H00(1:nm(l),1:nm(l))-sigmar(1:nm(l),1:nm(l))-C(1:nm(l),1:nm(l))   
  call invert(G00(1:nm(l),1:nm(l)),nm(l),nm(l))

  !call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),Gln(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l)) 
  call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),ndens(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l)) 
  call zgemm('n','c',nm(l),nm(l),nm(l-1),alpha,B(1:nm(l),1:nm(l-1)),nm(l),H10(1:nm(l),1:nm(l-1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))

  l=ncx_d
  zeta=(E-mur)/(BOLTZ*TEMP)
  sig(1:nm(l),1:nm(l))=-(sigmar(1:nm(l),1:nm(l))-transpose(dconjg(sigmar(1:nm(l),1:nm(l)))))*ferm(zeta)+C(1:nm(l),1:nm(l))

  sig(1:nm(l),1:nm(l))=sig(1:nm(l),1:nm(l))+sigma_lesser_ph(1:nm(l),1:nm(l),l)

  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,G00(1:nm(l),1:nm(l)),nm(l),sig(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l)) 
  call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),G00(1:nm(l),1:nm(l)),nm(l),beta,Gn(1:nm(l),1:nm(l)),nm(l)) 

!  call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),Glp(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l))
  call zgemm('n','n',nm(l),nm(l-1),nm(l-1),alpha,H10(1:nm(l),1:nm(l-1)),nm(l),pdens(1:nm(l-1),1:nm(l-1),l-1),nm(l-1),beta,B(1:nm(l),1:nm(l-1)),nm(l))
  call zgemm('n','c',nm(l),nm(l),nm(l-1),alpha,B(1:nm(l),1:nm(l-1)),nm(l),H10(1:nm(l),1:nm(l-1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
  
  sig(1:nm(l),1:nm(l))=(sigmar(1:nm(l),1:nm(l))-transpose(dconjg(sigmar(1:nm(l),1:nm(l)))))*ferm(-zeta)+C(1:nm(l),1:nm(l))
  sig(1:nm(l),1:nm(l))=sig(1:nm(l),1:nm(l))+sigma_greater_ph(1:nm(l),1:nm(l),l)

  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,G00(1:nm(l),1:nm(l)),nm(l),sig(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l))
  call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),G00(1:nm(l),1:nm(l)),nm(l),beta,Gp(1:nm(l),1:nm(l)),nm(l))

  ndens(1:nm(l),1:nm(l),l)=Gn(1:nm(l),1:nm(l))
  pdens(1:nm(l),1:nm(l),l)=Gp(1:nm(l),1:nm(l))
  ldos(1:nm(l),1:nm(l),l) = G00(1:nm(l),1:nm(l))
  
  A(1:nm(l),1:nm(l))=-(sigmar(1:nm(l),1:nm(l))-transpose(dconjg(sigmar(1:nm(l),1:nm(l)))))*ferm(zeta)
  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),Gp(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l))
  A(1:nm(l),1:nm(l))=(sigmar(1:nm(l),1:nm(l))-transpose(dconjg(sigmar(1:nm(l),1:nm(l)))))*ferm(-zeta)
  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),Gn(1:nm(l),1:nm(l)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))

  A(1:nm(l),1:nm(l))=B(1:nm(l),1:nm(l))-C(1:nm(l),1:nm(l))
  tr=-traccia(dble(A(1:nm(l),1:nm(l))))

!-------------------------

  C(1:nm(l),1:nm(l))=( pdens(1:nm(l),1:nm(l),l) - ndens(1:nm(l),1:nm(l),l) &
       - ldos(1:nm(l),1:nm(l),l) + transpose(dconjg(ldos(1:nm(l),1:nm(l),l))) )
  if( abs(traccia(dimag(C(1:nm(l),1:nm(l))))) > seuil )then
     ff=l
  end if
  
  do l=Ncx_d-1,1,-1

     H10(1:nm(l+1),1:nm(l))=TL(imyz,ihet(l+1))%H(1:NM(l+1),1:NM(l)) !!! H(l+1,l)
     
!!$     call zgemm('n','c',nm(l+1),nm(l),nm(l),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),Gl(1:nm(l),1:nm(l),l),nm(l),beta, B(1:nm(l+1),1:nm(l)), nm(l+1)) 
!!$     if(chtype == 'p')then
!!$        call zgemm('n','n',nm(l+1),nm(l),nm(l+1),alpha,Gp(1:nm(l+1),1:nm(l+1)),nm(l+1),B(1:nm(l+1),1:nm(l)),nm(l+1),beta, C(1:nm(l+1),1:nm(l)), nm(l+1))
!!$     else
!!$        call zgemm('n','n',nm(l+1),nm(l),nm(l+1),alpha,Gn(1:nm(l+1),1:nm(l+1)),nm(l+1),B(1:nm(l+1),1:nm(l)),nm(l+1),beta, C(1:nm(l+1),1:nm(l)), nm(l+1))
!!$     end if
!!$     if(chtype == 'p')then
!!$        call zgemm('n','n',nm(l+1),nm(l),nm(l),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),Glp(1:nm(l),1:nm(l),l),nm(l),beta, B(1:nm(l+1),1:nm(l)), nm(l+1))
!!$     else
!!$        call zgemm('n','n',nm(l+1),nm(l),nm(l),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),Gln(1:nm(l),1:nm(l),l),nm(l),beta, B(1:nm(l+1),1:nm(l)), nm(l+1))
!!$     end if
!!$     call zgemm('n','n',nm(l+1),nm(l),nm(l+1),alpha,G00(1:nm(l+1),1:nm(l+1)),nm(l+1),B(1:nm(l+1),1:nm(l)),nm(l+1),beta, A(1:nm(l+1),1:nm(l)), nm(l+1))
!!$     B(1:nm(l+1),1:nm(l))=C(1:nm(l+1),1:nm(l))+A(1:nm(l+1),1:nm(l))
!!$     call zgemm('c','n',nm(l),nm(l),nm(l+1),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),B(1:nm(l+1),1:nm(l)),nm(l+1),beta,A(1:nm(l),1:nm(l)),nm(l))      !!! G<_i+1,i
!!$     
!!$     cur(l)=2.0_dp*traccia(dble(A(1:nm(l),1:nm(l))))

     call zgemm('n','c',nm(l+1),nm(l),nm(l),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),ldos(1:nm(l),1:nm(l),l),nm(l),beta, B(1:nm(l+1),1:nm(l)), nm(l+1)) 
     call zgemm('n','n',nm(l+1),nm(l),nm(l+1),alpha,Gn(1:nm(l+1),1:nm(l+1)),nm(l+1),B(1:nm(l+1),1:nm(l)),nm(l+1),beta, sig(1:nm(l+1),1:nm(l)), nm(l+1))  !!!G^<_{i+1,i+1}H_{i+1,i}g^L_{i,i}
     
     call zgemm('n','n',nm(l+1),nm(l),nm(l),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),ndens(1:nm(l),1:nm(l),l),nm(l),beta, B(1:nm(l+1),1:nm(l)), nm(l+1))
     call zgemm('n','n',nm(l+1),nm(l),nm(l+1),alpha,G00(1:nm(l+1),1:nm(l+1)),nm(l+1),B(1:nm(l+1),1:nm(l)),nm(l+1),beta, A(1:nm(l+1),1:nm(l)), nm(l+1))

     B(1:nm(l+1),1:nm(l))=sig(1:nm(l+1),1:nm(l))+A(1:nm(l+1),1:nm(l))
     call zgemm('c','n',nm(l),nm(l),nm(l+1),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),B(1:nm(l+1),1:nm(l)),nm(l+1),beta,A(1:nm(l),1:nm(l)),nm(l))      !!! G<_i+1,i
     
     cur(l)=traccia(dble(A(1:nm(l),1:nm(l))))

     call zgemm('c','c',nm(l),nm(l+1),nm(l+1),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),G00(1:nm(l+1),1:nm(l+1)),nm(l+1),beta, B(1:nm(l),1:nm(l+1)), nm(l)) 
     call zgemm('n','n',nm(l),nm(l+1),nm(l),alpha,ndens(1:nm(l),1:nm(l),l),nm(l),B(1:nm(l),1:nm(l+1)),nm(l),beta, C(1:nm(l),1:nm(l+1)), nm(l))
     
     call zgemm('c','n',nm(l),nm(l+1),nm(l+1),alpha,H10(1:nm(l+1),1:nm(l)),nm(l+1),Gn(1:nm(l+1),1:nm(l+1)),nm(l+1),beta, B(1:nm(l),1:nm(l+1)), nm(l))
     call zgemm('n','n',nm(l),nm(l+1),nm(l),alpha,ldos(1:nm(l),1:nm(l),l),nm(l),B(1:nm(l),1:nm(l+1)),nm(l),beta, A(1:nm(l),1:nm(l+1)), nm(l))

     B(1:nm(l),1:nm(l+1))=C(1:nm(l),1:nm(l+1))+A(1:nm(l),1:nm(l+1))
     call zgemm('n','n',nm(l),nm(l),nm(l+1),alpha,B(1:nm(l),1:nm(l+1)),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,A(1:nm(l),1:nm(l)),nm(l))      !!! G<_i+1,i
              
     cur(l)=cur(l) - traccia(dble(A(1:nm(l),1:nm(l))))
     
        
     !-------------------------

     call zgemm('n','c',nm(l),nm(l+1),nm(l),alpha,ldos(1:nm(l),1:nm(l),l),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,B(1:nm(l),1:nm(l+1)),nm(l)) 
     call zgemm('n','n',nm(l),nm(l+1),nm(l+1),alpha,B(1:nm(l),1:nm(l+1)),nm(l),G00(1:nm(l+1),1:nm(l+1)),nm(l+1),beta,GN0(1:nm(l),1:nm(l+1)),nm(l))      !!! G_i,i+1


     
     call zgemm('n','n',nm(l),nm(l),nm(l+1),alpha,GN0(1:nm(l),1:nm(l+1)),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,B(1:nm(l),1:nm(l)),nm(l))
     call zgemm('n','n',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),ldos(1:nm(l),1:nm(l),l),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
     
     G00(1:nm(l),1:nm(l)) = ldos(1:nm(l),1:nm(l),l) + C(1:nm(l),1:nm(l))                                       !!! G_i,i
!-------------------------
     
     call zgemm('n','c',nm(l),nm(l+1),nm(l),alpha,ldos(1:nm(l),1:nm(l),l),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,A(1:nm(l),1:nm(l+1)),nm(l))  
     call zgemm('n','n',nm(l),nm(l),nm(l+1),alpha,A(1:nm(l),1:nm(l+1)),nm(l),sig(1:nm(l+1),1:nm(l)),nm(l+1),beta,C(1:nm(l),1:nm(l)),nm(l))     !!!g^L_{i,i}H_{i,i+1}G^<_{i+1,i+1}H_{i+1,i}g^L_{i,i}
!!$     call zgemm('n','n',nm(l),nm(l+1),nm(l+1),alpha,A(1:nm(l),1:nm(l+1)),nm(l),Gn(1:nm(l+1),1:nm(l+1)),nm(l+1),beta,C(1:nm(l),1:nm(l+1)),nm(l)) 
!!$     call zgemm('n','n',nm(l),nm(l),nm(l+1),alpha,C(1:nm(l),1:nm(l+1)),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,B(1:nm(l),1:nm(l)),nm(l))
!!$     call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),Gl(1:nm(l),1:nm(l),l),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))

     Gn(1:nm(l),1:nm(l)) = ndens(1:nm(l),1:nm(l),l) + C(1:nm(l),1:nm(l)) 

     call zgemm('n','n',nm(l),nm(l),nm(l+1),alpha,GN0(1:nm(l),1:nm(l+1)),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,sig(1:nm(l),1:nm(l)),nm(l)) 
     call zgemm('n','n',nm(l),nm(l),nm(l),alpha,sig(1:nm(l),1:nm(l)),nm(l),ndens(1:nm(l),1:nm(l),l),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))     
     
     Gn(1:nm(l),1:nm(l)) = Gn(1:nm(l),1:nm(l))+C(1:nm(l),1:nm(l)) !!!-transpose(dconjg(C(1:nm(l),1:nm(l)))) !!!! I am using  (G<)^+ = -G< 	 !!! G<_i,i
     
     call zgemm('n','c',nm(l),nm(l+1),nm(l),alpha,ndens(1:nm(l),1:nm(l),l),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,B(1:nm(l),1:nm(l+1)),nm(l)) 
     call zgemm('n','c',nm(l),nm(l),nm(l+1),alpha,B(1:nm(l),1:nm(l+1)),nm(l),GN0(1:nm(l),1:nm(l+1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
     
     Gn(1:nm(l),1:nm(l)) = Gn(1:nm(l),1:nm(l))+C(1:nm(l),1:nm(l))
     
!-------------------------
     
     call zgemm('n','n',nm(l),nm(l+1),nm(l+1),alpha,A(1:nm(l),1:nm(l+1)),nm(l),Gp(1:nm(l+1),1:nm(l+1)),nm(l+1),beta,C(1:nm(l),1:nm(l+1)),nm(l))
     
     call zgemm('n','n',nm(l),nm(l),nm(l+1),alpha,C(1:nm(l),1:nm(l+1)),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,B(1:nm(l),1:nm(l)),nm(l))
     call zgemm('n','c',nm(l),nm(l),nm(l),alpha,B(1:nm(l),1:nm(l)),nm(l),ldos(1:nm(l),1:nm(l),l),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))

     Gp(1:nm(l),1:nm(l)) = pdens(1:nm(l),1:nm(l),l) + C(1:nm(l),1:nm(l))
     
     call zgemm('n','n',nm(l),nm(l),nm(l),alpha,sig(1:nm(l),1:nm(l)),nm(l),pdens(1:nm(l),1:nm(l),l),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))     
     
     Gp(1:nm(l),1:nm(l)) = Gp(1:nm(l),1:nm(l))+C(1:nm(l),1:nm(l)) !!!-transpose(dconjg(C(1:nm(l),1:nm(l))))   !!! G<_i,i
          
     call zgemm('n','c',nm(l),nm(l+1),nm(l),alpha,pdens(1:nm(l),1:nm(l),l),nm(l),H10(1:nm(l+1),1:nm(l)),nm(l+1),beta,B(1:nm(l),1:nm(l+1)),nm(l)) 
     call zgemm('n','c',nm(l),nm(l),nm(l+1),alpha,B(1:nm(l),1:nm(l+1)),nm(l),GN0(1:nm(l),1:nm(l+1)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))
     
     Gp(1:nm(l),1:nm(l)) = Gp(1:nm(l),1:nm(l))+C(1:nm(l),1:nm(l))
     !-------------------------
     
     ndens(1:nm(l),1:nm(l),l) = Gn (1:nm(l),1:nm(l))
     pdens(1:nm(l),1:nm(l),l) = Gp (1:nm(l),1:nm(l))
     ldos(1:nm(l),1:nm(l),l)  = G00(1:nm(l),1:nm(l))
    
     C(1:nm(l),1:nm(l))=( pdens(1:nm(l),1:nm(l),l) - ndens(1:nm(l),1:nm(l),l) &
          - ldos(1:nm(l),1:nm(l),l) + transpose(dconjg(ldos(1:nm(l),1:nm(l),l))) )
     if( abs(traccia(dimag(C(1:nm(l),1:nm(l))))) > seuil )then
        ff=l
     end if
     
  end do

  l=1
  zeta=(E-mul)/(BOLTZ*TEMP)
  A(1:nm(l),1:nm(l))=-(sigmal(1:nm(l),1:nm(l))-transpose(dconjg(sigmal(1:nm(l),1:nm(l)))))*ferm(zeta)
  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),Gp(1:nm(l),1:nm(l)),nm(l),beta,B(1:nm(l),1:nm(l)),nm(l))
  A(1:nm(l),1:nm(l))=(sigmal(1:nm(l),1:nm(l))-transpose(dconjg(sigmal(1:nm(l),1:nm(l)))))*ferm(-zeta)
  call zgemm('n','n',nm(l),nm(l),nm(l),alpha,A(1:nm(l),1:nm(l)),nm(l),Gn(1:nm(l),1:nm(l)),nm(l),beta,C(1:nm(l),1:nm(l)),nm(l))

  tre=-traccia(dble(B(1:nm(l),1:nm(l))-C(1:nm(l),1:nm(l))))

  if ( ff /= 0 ) then
     !!write(*,*)'ignoring E =',E
     tr=0.0_dp
     tre=0.0_dp
     ndens=0.0_dp
     pdens=0.0_dp
     ldos=0.0_dp
     cur=0.0_dp
  end if

!  deallocate( Gl, Gln, Glp )
  deallocate( Gn, Gp, G00, GN0 )
  deallocate( sig, sigmal, sigmar) 
  deallocate( H00, H10, A , B, C, Id )
  
elseif ( ff /= 0 ) then
   tr=0.0_dp
   tre=0.0_dp
   ndens=0.0_dp
   pdens=0.0_dp
   ldos=0.0_dp
   cur=0.0_dp
end if

end subroutine RGF


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Sancho-Rubio
subroutine sancho(nm,E,H00,H10,S,G00)
  implicit none
  integer, intent(IN) :: nm
  integer :: i
  integer :: nmax = 100
  COMPLEX(DP) :: z
  REAL(DP), intent(IN) :: E
  REAL(DP) :: TOL=1.0D-20, error

  COMPLEX(DP), INTENT(IN)  :: H00(nm,nm), H10(nm,nm), S(nm,nm)
  COMPLEX(DP), INTENT(OUT) :: G00(nm,nm)

  COMPLEX(DP), ALLOCATABLE :: A(:,:), B(:,:), C(:,:)
  COMPLEX(DP), ALLOCATABLE :: H_BB(:,:), H_SS(:,:), H_01(:,:), H_10(:,:)

  Allocate( H_BB(nm,nm) )
  Allocate( H_SS(nm,nm) )
  Allocate( H_01(nm,nm) )
  Allocate( H_10(nm,nm) )
  Allocate( A(nm,nm) ); A=0.0_dp
  Allocate( B(nm,nm) ); B=0.0_dp
  Allocate( C(nm,nm) ); C=0.0_dp
  
  z = dcmplx(E,eta)
  
  H_BB = H00 
  H_SS = H_BB 
  H_10 = H10
  H_01 = TRANSPOSE( DCONJG( H10 ) )

  do i = 1,nmax
     
     A = z*S - H_BB
     call invert(A,nm,nm)
     call zgemm('n','n',nm,nm,nm,alpha,H_10,nm,A,nm,beta,B,nm)
     call zgemm('n','n',nm,nm,nm,alpha,H_01,nm,A,nm,beta,C,nm)
     call zgemm('n','n',nm,nm,nm,alpha,C,nm,H_10,nm,beta,A,nm)
     H_SS = H_SS + A
     H_BB = H_BB + A
     call zgemm('n','n',nm,nm,nm,alpha,B,nm,H_01,nm,beta,A,nm)
     H_BB = H_BB + A
     call zgemm('n','n',nm,nm,nm,alpha,C,nm,H_01,nm,beta,A,nm)
     H_01 = A
     call zgemm('n','n',nm,nm,nm,alpha,B,nm,H_10,nm,beta,A,nm)
     H_10 = A

     error = abs( sum(sum(H_10, dim=2), dim=1) ) + abs(sum(sum(H_01, dim=2), dim=1) )
!     error = traccia(abs(A(1:nm,1:nm)))
     
     !     write(*,*)i,E,error
     IF ( abs(error) .lt. TOL ) THEN
        EXIT
     END IF
     
  enddo

  if (i == nmax)then
     write(*,*)'pb nmax',E,error
     G00=0.0_dp
  else
     G00 = E*S - H_SS
     call invert(G00,nm,nm)
  end if


  Deallocate( A )
  Deallocate( B )
  Deallocate( C )
  Deallocate( H_BB )
  Deallocate( H_SS )
  Deallocate( H_01 )
  Deallocate( H_10 )

end subroutine sancho


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

! Old Sancho-Rubio
subroutine oldsancho(nm,E,etain,H00,H10,Id,G00)

  integer, intent(IN) :: nm
  integer i,nmax
  COMPLEX(DP) :: z
  real(dp), intent(IN) :: E, etain
  REAL(DP) :: TOL=1.0D-25, error

  COMPLEX(DP), INTENT(IN) :: H00(nm,nm), H10(nm,nm), Id(nm,nm)
  COMPLEX(DP), INTENT(OUT) :: G00(nm,nm)

  COMPLEX(DP), ALLOCATABLE :: A(:,:), B(:,:), C(:,:)
  COMPLEX(DP), ALLOCATABLE :: H_BB(:,:), H_SS(:,:), H_01(:,:), H_10(:,:)

  Allocate( H_BB(nm,nm) )
  Allocate( H_SS(nm,nm) )
  Allocate( H_01(nm,nm) )
  Allocate( H_10(nm,nm) )
  Allocate( A(nm,nm) ); A=0.0_dp
  Allocate( B(nm,nm) ); B=0.0_dp
  Allocate( C(nm,nm) ); C=0.0_dp

  nmax=100

  z = cmplx(E, etain, kind=dp)

  H_BB = H00
  H_SS = H00
  H_10 = H10
  H_01 = TRANSPOSE( DCONJG( H10 ) )

  do i = 1, nmax

     A = z*Id - H_BB
     call invert(A,nm,nm)
     call zgemm('n','n',nm,nm,nm,alpha,A,nm,H_10,nm,beta,B,nm)
     call zgemm('n','n',nm,nm,nm,alpha,H_01,nm,B,nm,beta,C,nm)
     H_SS = H_SS + C
     H_BB = H_BB + C
     call zgemm('n','n',nm,nm,nm,alpha,H_10,nm,B,nm,beta,C,nm)
     call zgemm('n','n',nm,nm,nm,alpha,A,nm,H_01,nm,beta,B,nm)
     call zgemm('n','n',nm,nm,nm,alpha,H_10,nm,B,nm,beta,A,nm)
     H_BB = H_BB + A
     H_10 = C
     call zgemm('n','n',nm,nm,nm,alpha,H_01,nm,B,nm,beta,C,nm)
     H_01 = C
     error=traccia(abs(C(1:nm,1:nm)))
    ! write(*,*)i,error
     IF ( abs(error) .lt. TOL ) THEN
!       write(*,*) 'SR: Exited, abs(error)=',abs(error)
       EXIT
     END IF

     IF (i == nmax) THEN
        write(*,*) 'warning: nmax reached in sancho!!!',error
 !       write(*,*) 'trying to reduce eta for E =',E
        EXIT
     END IF

  enddo

  !if (i==nmax)then
  !   G00=0.0_dp
  ! else
     G00 = E*Id - H_SS
     call invert(G00,nm,nm)
  ! end if

  Deallocate( A )
  Deallocate( B )
  Deallocate( C )

  Deallocate( H_BB )
  Deallocate( H_SS )
  Deallocate( H_01 )
  Deallocate( H_10 )

end subroutine oldsancho

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function traccia(A)
  real(dp) :: A(:,:)
  real(dp) :: traccia
  integer :: i,j

  traccia=dble(sum( a(:,:), &
       reshape( (/((i==j,i=1,size(a,1)),j=1,size(a,2))/), &
       (/size(a,1),size(a,2)/) ) ) ) 

end function traccia

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function bose(a)
  real(dp) a,bose
  bose = 1.0_dp/( EXP(a) - 1.0_dp )
end function bose

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

Function ferm(a)
  real(dp) a,ferm
  ferm = 1.0_dp/( Exp(a) + 1.0_dp)
End Function ferm

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


subroutine invert(A,n,np)

  implicit none
      
  integer :: info,n,np
      
  integer, dimension(np) :: ipiv
      
  complex(dp) :: A(n,n)    
  complex(dp) :: work(np*np)   

  call zgetrf(n,n,A,n,ipiv,info)
  call zgetri(n,A,n,ipiv,work,np*np,info)

end subroutine invert


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


SUBROUTINE surf_interp(iy,iz,mat,interp)
  implicit none

  integer,intent(in)   :: iy, iz
  real(dp),intent(in)  :: mat(2,2)
  real(dp),intent(out) :: interp 
  real(dp)             ::  vecl(2), vecr(2)
  
  vecl(1) = ceiling(dble(iz-1)*dz/deltaz+1.0d-3+1)*deltaz - (iz-1)*dz
  vecl(2) = - ceiling(dble(iz-1)*dz/deltaz+1.0d-3)*deltaz + (iz-1)*dz
  
  call dgemv('n', 2, 2, dalpha, mat, 2, vecl, 1, dbeta, vecr, 1)
  
  vecl(1) = ceiling(dble(iy-1)*dy/deltay+1.0d-3+1)*deltay - (iy-1)*dy
  vecl(2) = - ceiling(dble(iy-1)*dy/deltay+1.0d-3)*deltay + (iy-1)*dy

  interp=(vecl(1)*vecr(1)+vecl(2)*vecr(2))/deltaz/deltay
 
END SUBROUTINE surf_interp
         
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

 integer function ind_Kyz(v)
   implicit none

   INTEGER  :: iz,iy,l
   real(dp) :: v(2),vv(2)

   ind_kyz=0

   vv = v !tmp vec

   if(abs(V(1))>0.5_dp) vv(1)=abs(abs(v(1))-1.0_dp)
   if(abs(V(2))>0.5_dp) vv(2)=abs(abs(v(2))-1.0_dp)
   
   do iz=1,nkz
      do iy=1,nky
         l = iy + (iz-1)*nky
         if(  abs(abs(vv(1))-abs(k_vec(2,l))) < 1.0d-3 .and. &
              abs(abs(vv(2))-abs(k_vec(3,l))) < 1.0d-3 )then
            ind_kyz=l
            exit
         end if
      end do
   end do
   if( ind_kyz == 0 )then
      write(*,*)'pb w ind_kyz',v(1)
      write(*,*)k_vec(2,:)
      call gt_abort('negf: original STOP condition')
   end if
   
 end function ind_Kyz
   
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

END MODULE negf


