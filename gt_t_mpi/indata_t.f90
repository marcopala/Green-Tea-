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
MODULE indata

  USE static
  use parallel_t, only: gt_root, gt_abort

  IMPLICIT NONE

  SAVE

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!Energy integral parameters!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  REAL(DP), ALLOCATABLE :: en_global(:) !Energy vector in the interval [0 Eop]
  REAL(DP), ALLOCATABLE :: w(:)  !weights
  REAL(DP) :: emin, emax
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  INTEGER :: NUMEL_3D !number of elements 3D geometry
  INTEGER :: NUMN_3D  !number of nodes 3D geometry
  INTEGER :: NTOT_X   !total number of nodes in x direction
  INTEGER :: NTOT_Y   !total number of nodes in y direction
  INTEGER :: NTOT_Z   !total number of nodes in z direction
  INTEGER :: NUMBOUND_3D  !number of diricleth boundary nodes
  INTEGER :: NUMELECT_3D  !number of electrodes
  INTEGER :: LWORK_3D     !number of unknows in Poisson solution
  INTEGER :: nnz_3D       !number of non-zero entries of the laplacian
  INTEGER :: NUMBOUNDOLD 
 
  REAL(DP), ALLOCATABLE :: coord_3D(:,:)      !nodes coordinates (number in progressive order)
  REAL(DP), ALLOCATABLE :: coord_3D_ord(:,:)  !nodes coordinates ("unknows first" order)
  INTEGER,  ALLOCATABLE :: list_3D(:,:)       !element nodes (number in progressive order)
  INTEGER,  ALLOCATABLE :: list_3D_ord(:,:)   !element nodes ("unknows first" order)
  INTEGER,  ALLOCATABLE :: whichkind_3D(:)
  INTEGER,  ALLOCATABLE :: whichkind_3D_ord(:)
  INTEGER,  ALLOCATABLE :: type_3D(:,:,:)

  REAL(DP), ALLOCATABLE :: dop_vec(:)
  INTEGER,  ALLOCATABLE :: coul(:)
  REAL(DP)              :: potelectr, potelectr11, potelectr12
  REAL(DP), ALLOCATABLE ::   epsilon_3D(:)  ! dielectric constant for each element
  INTEGER, ALLOCATABLE  :: nodelectr(:) 
  INTEGER, ALLOCATABLE  :: map_3D(:) !Transformation map between the two orders
  INTEGER, ALLOCATABLE  :: connect_3D(:,:) !Connectivity for the unknows

  INTEGER  :: NUMVG,NUMVD,NUMBZ

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!Input parameters!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  INTEGER  :: source_len
  INTEGER  :: drain_len 
  INTEGER  :: gate_len

  REAL(DP) :: source_dop_val
  REAL(DP) :: channel_dop_val
  REAL(DP) :: drain_dop_val
   
  INTEGER  :: tox_lft, to2_lft
  INTEGER  :: tox_rgt, to2_rgt
  INTEGER  :: tox_top, to2_top
  INTEGER  :: tox_bot, to2_bot

  INTEGER  :: tsc_h
  INTEGER  :: tsc_w

  INTEGER  :: spacer

  INTEGER  :: num_add_gate
  LOGICAL  :: add_gate
  LOGICAL  :: top_gate
  LOGICAL  :: bot_gate
  LOGICAL  :: lft_gate
  LOGICAL  :: rgt_gate
  LOGICAL  :: schottky_source, schottky_drain
  REAL(DP) :: source_sol, channel_sol, drain_sol

  INTEGER,  allocatable :: gate_xi(:), gate_xf(:), gate_z(:)
  REAL(DP), allocatable :: gate_pot(:)

  LOGICAL  :: onlyT, NO_SC
  LOGICAL  :: in_pot, in_sol
  LOGICAL  :: magnetic

  CHARACTER(2) :: updw
  CHARACTER(1) :: chtype  
  INTEGER  :: Ndeltax, Ndeltay, Ndeltaz
  REAL(DP) :: deltax
  REAL(DP) :: deltay
  REAL(DP) :: deltaz

  INTEGER  :: nsolv,nsolc
  
  REAL(DP) :: ERROR_INNER
  INTEGER  :: MAX_ITER_INNER
  REAL(DP) :: ERROR_OUTER
  INTEGER  :: MAX_ITER_OUTER
  REAL(DP) :: alphapot  
  REAL(DP) :: N_C,N_V      
  REAL(DP) :: TEMP
  INTEGER  :: NKT

  INTEGER  :: nband,nband_c,nband_v,nk1,MM,ni,nf,nkx,nkx0,nqx,Nk,nkyz,nnkyz,nmk,nky,nkz,nmod,nmodes_ph
  INTEGER  :: nx, ny, nz, NKGt, NMODES
  INTEGER  :: Nrx,Nry,Nrz,ngt,npol,Ncy,Ncz,Ncx_D
  integer,  allocatable :: Nez(:), Ney(:), Nex(:), nband_val(:), ind_mk(:)
  real(dp)              :: dx, dy, dz
  REAL(DP), ALLOCATABLE :: kx(:), ky(:), kz(:), Kyz(:), KGt(:,:), k_vec(:,:),kq_vec(:,:), KGt_kyz(:,:,:)
  REAL(DP), ALLOCATABLE :: deg_kx(:), deg_ky(:), deg_kz(:), deg_kyz(:), kv_max(:,:), kc_min(:,:), off_set(:)

  LOGICAL,  ALLOCATABLE :: k_selec(:),modes_selec(:)
  LOGICAL               :: phonons, uni_phonons, dfpt, proj 
  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  type I_BLOCKS
     integer, allocatable :: I(:)
  end type I_BLOCKS
  type(I_blocks),allocatable :: ind_bnd(:,:)
  
  type J_BLOCKS
     integer, allocatable :: J(:,:)
  end type J_BLOCKS
  type(J_blocks),allocatable :: ind_basis(:,:)
  
  type N_BLOCKS
     real(dp), allocatable :: N(:)
  end type N_BLOCKS
  type(N_blocks),allocatable :: kx_vec(:,:)
  
  type H_blocks
     complex(dp), allocatable :: H(:,:)
  end type H_blocks
  type(H_blocks),allocatable :: HL(:,:), TL(:,:), ULCBB(:,:),  psibb(:,:)
  type(H_blocks),allocatable :: Si_m05(:,:), Si_p05(:,:), Si(:,:), SC(:,:), psipsi(:,:)
  
  type M_blocks
     COMPLEX(DP), ALLOCATABLE :: M(:,:,:)
  end type M_blocks
  type(M_blocks),allocatable :: el_ph_mtrx(:,:,:,:)

  type K_tensor
     complex(dp), allocatable :: K(:,:,:,:)
  end type K_tensor
  type(k_tensor),allocatable :: PSI_charge(:,:)
  

  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  REAL(DP)  :: E_GAP,ref,ac,ac1,ac2,ac3,g_spin,Ecut,mu,eta

  CHARACTER :: domag, lspinorb, okvan
  
  INTEGER               :: num_mat, num_reg, num_het, nqs, nqmodes,nkread
  INTEGER,  ALLOCATABLE :: imat(:), ihet(:), nc_reg(:), typ_mat(:), ind_q(:,:)
  INTEGER,  ALLOCATABLE :: nm_mat(:), mat_l(:), mat_r(:), ihh(:,:)
  REAL(DP), ALLOCATABLE :: ref_ev(:),ref_ec(:)
  REAL(DP), ALLOCATABLE :: omega_q(:,:),x_q(:,:)

  REAL(DP) :: Eop
  INTEGER  :: Nop_g
  REAL(DP) :: Dop_g
  INTEGER  :: Nop_so
  REAL(DP) :: Dop_so
  INTEGER  :: Nsub,Nomp,Nomp_PP
  REAL(DP) :: Dac, Dac_e
  REAL(DP) :: Dac_h
  REAL(DP) :: seuil
  REAL(DP) :: SCBA_alpha
  REAL(DP) :: SCBA_tolerance
  INTEGER  :: SCBA_max_iter
  INTEGER  :: in_bnd, fi_bnd, np_in, np_fi
  
  REAL(DP) :: VGMIN
  REAL(DP) :: VGMAX
  REAL(DP) :: DELTAVG
  REAL(DP) :: VDMIN
  REAL(DP) :: VDMAX
  REAL(DP) :: DELTAVD
  REAL(DP) :: BZMIN
  REAL(DP) :: BZMAX
  REAL(DP) :: DELTABZ
  REAL(DP) :: mus
  REAL(DP) :: mud
  REAL(DP) :: workgate
  REAL(DP) :: DIEL_SC
  REAL(DP) :: DIEL_OX
  REAL(DP) :: DIEL_O2
  
  CHARACTER(LEN=130) :: outdir
  CHARACTER(LEN=130) :: inputdir
  CHARACTER(LEN=130) :: input_file_DFPT
  CHARACTER(LEN=130) :: input_kpoints


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!All integer quantities are referred as NUMBER OF ELEMENTS!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  NAMELIST /indata_mesh/                       &
       &  Ndeltax,                             &
       &  Ndeltay,                             &
       &  Ndeltaz  
  NAMELIST /indata_lenghts/                    &
       &  source_len,                          &
       &  drain_len,                           &
       &  gate_len,                            &
       &  spacer
  NAMELIST /indata_oxide/                      &
       &  tox_top,                             &
       &  tox_bot,                             &
       &  tox_lft,                             &
       &  tox_rgt,                             &
       &  to2_top,                             &
       &  to2_bot,                             &
       &  to2_lft,                             &
       &  to2_rgt
  NAMELIST /indata_channel/                    &
       &  tsc_h,                               &
       &  tsc_w  
  NAMELIST /indata_regions/                    &
       &  num_mat,                             &
       &  num_reg
  NAMELIST /indata_heterojunctions/            &
       &  num_het                              
  NAMELIST /indata_doping/                     &
       &  source_dop_val,                      &
       &  drain_dop_val,                       &
       &  channel_dop_val
  NAMELIST /indata_gate/                       &
       &  top_gate,                            &
       &  bot_gate,                            &
       &  lft_gate,                            &
       &  rgt_gate,                            &
       &  schottky_source, schottky_drain, add_gate, num_add_gate
  NAMELIST /indata_device/                     &
       &  chtype,                              &
       &  DIEL_SC,                             &      
       &  DIEL_OX,                             &     
       &  DIEL_O2,                             &     
       &  N_C, N_V	   	   
  NAMELIST /indata_dimensionality/             &
       &  Ncy,                                 &
       &  Ncz,                                 &
       &  nqx,                                 &
       &  nkx,nkx0,                            &
       &  Nky,                                 &
       &  Nkz
  NAMELIST /indata_basis/                      &
       &  nsolv,                               &
       &  nsolc,                               &
       &  magnetic,                            &
       &  updw,                                &  
       &  npol,                                &
       &  g_spin,                              &
       &  Ecut
  NAMELIST /indata_cell/                       &
       &  ac1,                                 &
       &  ac2,                                 &
       &  ac3
  NAMELIST /indata_convergence/                &
       &  ERROR_INNER,                         &
       &  MAX_ITER_INNER,                      &
       &  ERROR_OUTER,                         &
       &  MAX_ITER_OUTER,                      &
       &  alphapot,                            &
       &  Nomp,                                &
       &  Nomp_PP
  NAMELIST /indata_energy/                     &
       &  dfpt, in_bnd, fi_bnd,np_fi,np_in,                &
       &  uni_phonons, proj,                        &
       &  Eop,                                 &
       &  Nop_g,                               &
       &  Dop_g,                               &
       &  Nop_so,                              &
       &  Dop_so,                              &
       &  Dac,                                 &
       &  Nsub,                                &
       &  SCBA_alpha,                          &
       &  SCBA_tolerance,                      &
       &  SCBA_max_iter,                       &
       &  seuil,                               &  
       &  TEMP,                                &
       &  NKT,                                 &
       &  eta                            
  NAMELIST /indata_stimulus/                   &
       &  in_pot,                              &   
       &  in_sol,                              &
       &  source_sol, channel_sol, drain_sol,  &
       &  onlyT, NO_SC,                        &
       &  VGMIN,                               &
       &  VGMAX,                               &
       &  DELTAVG,                             & 
       &  VDMIN,                               &
       &  VDMAX,                               &
       &  DELTAVD,                             &
!       &  BZMIN,                               &
!       &  BZMAX,                               &
!       &  DELTABZ,                             &
       &  workgate                         
  NAMELIST /indata_inout/                       &
       &  outdir, inputdir,                     &
       &  input_file_DFPT,                      &
       &  input_kpoints


CONTAINS
  
  SUBROUTINE indata_grid()
    
    IMPLICIT NONE
    
    ac=ac1
    
     if (gt_root) write(*,*)'unit cell volume',ac1*ac2*ac3
    
    ncx_d=(source_len+drain_len+gate_len+2*spacer)
    
     if (gt_root) write(*,*)'NCX_D=',NCX_D
     if (gt_root) write(*,*)'NCY_D=',NCY
     if (gt_root) write(*,*)'NCZ_D=',NCZ
     if (gt_root) write(*,*)'Ndeltax=',Ndeltax
     if (gt_root) write(*,*)'Ndeltay=',Ndeltay
     if (gt_root) write(*,*)'Ndeltaz=',Ndeltaz

     IF (GT_ROOT) WRITE(*,*)'NQX=',NQX
    
     IF (GT_ROOT) WRITE(*,*)'NKX=',NKx
     IF (GT_ROOT) WRITE(*,*)'NKY=',NKY
     IF (GT_ROOT) WRITE(*,*)'NKZ=',NKZ

    allocate(kx(1:nkx))
    allocate(ky(1:nky))
    allocate(kz(1:nkz))
    
    allocate(deg_kx(nkx),deg_ky(nky),deg_kz(nkz))
    deg_kx=2.0_dp
    deg_ky=2.0_dp    
    deg_kz=2.0_dp  
    
  END SUBROUTINE indata_grid


  SUBROUTINE indata_readinput()

    IMPLICIT NONE    
    INTEGER       :: i,j,l,nc,iy,iz, config_unit, config_ios
    character(len=1024) :: config_path
    CHARACTER(20) :: comment
    
!!! DEFAULT VALUES !!!
!    vec_field_new=.FALSE.
!    vec_field_old=.FALSE.
    NO_SC=.false.
    onlyT=.false.
    in_pot=.false.
    in_sol=.false.
    dfpt=.false.
    tox_top=0
    tox_bot=0
    tox_lft=0
    tox_rgt=0
    to2_top=0
    to2_bot=0
    to2_lft=0
    to2_rgt=0
    tsc_w=1
    tsc_h=1 
    spacer=0
    num_mat=1
    num_reg=1 
    num_het=0
    proj=.false.
    uni_phonons=.true.
    top_gate=.false.
    bot_gate=.false.
    lft_gate=.false.
    rgt_gate=.false.
    add_gate=.false.
    schottky_source=.false.
    schottky_drain=.false.
    num_add_gate=0
    DIEL_SC=1.0d0
    DIEL_OX=1.0d0
    DIEL_O2=1.0d0
    N_C = 5.4d18; N_V = 2.0d18  ! default values
    ncy=1
    ncz=1
    nqx=5
    nkx=2; nkx0=nkx
    nky=1
    nkz=1
    source_dop_val  = 0.0d20
    drain_dop_val   = 0.0d20
    channel_dop_val = 0.0d20
    ERROR_INNER = 1.0d-10
    MAX_ITER_INNER=30
    ERROR_OUTER = 1.0d-3
    MAX_ITER_OUTER=30
    alphapot=1.0_dp
    Nomp=1
    Nomp_PP = 0
    Dop_g=0.0_dp
    Dop_so=0.0_dp
    Nop_so=1
    Nop_g=1
    Dac=0.0_dp
    Nsub=1
    SCBA_alpha=1.0_dp
    SCBA_max_iter=50
    SCBA_tolerance=1.0d-3
    eta=1.0d-6
    seuil=eta*1.0d3
    TEMP=300.0_dp
    NUMBZ=0
    BZMIN=0.0_dp
    BZMAX=0.0_dp
    DELTABZ=1.0d0
    source_sol=0.0_dp
    channel_sol=0.0_dp
    drain_sol=0.0_dp
    
!!!!!!!!!!!!!!!!!!!!!!!!!!
    
    
    ! MPI: stdin is usually forwarded to rank 0 only. All ranks read the same file.
    config_path='input.config.trans'
    if(command_argument_count()>0) call get_command_argument(1,config_path)
    open(newunit=config_unit,file=trim(config_path),status='old',action='read',iostat=config_ios)
    if(config_ios/=0) call gt_abort('Cannot open input: '//trim(config_path))
    read(config_unit,NML=indata_mesh)
    read(config_unit,NML=indata_lenghts)
    read(config_unit,NML=indata_oxide)
    read(config_unit,NML=indata_channel)

    if(tox_lft+tox_rgt+tsc_w .ne. Ndeltay)then
        if (gt_root) write(*,*)'structure error along the lateral direction (y-axis)'
        if (gt_root) write(*,*)tox_lft,tox_rgt,tsc_w 
       call gt_abort('indata_t.f90: original STOP condition')
    end if
    if(tox_bot+tox_top+tsc_h.ne. Ndeltaz)then
        if (gt_root) write(*,*)'structure error along the vertical direction (z-axis)'
        if (gt_root) write(*,*)tox_bot,tox_top,tsc_h 
       call gt_abort('indata_t.f90: original STOP condition')
    end if

    read(config_unit,NML=indata_regions)             !        num_mat,    num_reg
    allocate(nc_reg(num_reg),typ_mat(num_reg))
    read(config_unit,*)comment
     if (gt_root) write(*,*)comment
    do i=1,num_reg
       read(config_unit,*)j,nc_reg(j),typ_mat(j)
    end do
    !check coherence of the inputs
    do i=1,num_reg
       if(typ_mat(i) > num_mat)call gt_abort('indata_t.f90: original STOP condition')
    end do
    nc=0
    do i=1,num_reg
       nc=nc+nc_reg(i)
    end do
    if( nc /= source_len+drain_len+gate_len+2*spacer )then
       write(*,*)'Error! nc_reg wrong...'
       call gt_abort('indata_t.f90: original STOP condition')
    end if
    allocate(imat(1:nc+1),ihet(1:nc+1))
    imat=0
    ihet=0
    l=0

    do i=1,num_reg
       do j=1,nc_reg(i)
          l=l+1
          imat(l)=typ_mat(i)
          ! if (gt_root) write(*,*)l,'imat',imat(l)
       end do
    end do
    imat(nc+1)=imat(nc)
    read(config_unit,NML=indata_heterojunctions)
    if(num_het>0)then
       read(config_unit,*)comment
        if (gt_root) write(*,*)comment
       allocate(mat_l(num_het),mat_r(num_het))
       mat_l=0
       mat_r=0
       allocate(ihh(num_mat,num_mat))
       ihh=0
       do i=1,num_het
          read(config_unit,*)j,mat_l(j),mat_r(j)
          ihh(mat_l(i),mat_r(i))=j
       end do

    end if
    ihet(1)=imat(1)
    do i=2,nc
       if(imat(i) == imat(i-1))then
          ihet(i)=imat(i)
       else
          ihet(i)= num_mat+ihh(imat(i-1),imat(i))
       end if
    end do
    ihet(nc+1)=imat(nc)
    allocate(ref_ec(num_mat),ref_ev(num_mat))
    

    read(config_unit,NML=indata_doping)
    read(config_unit,NML=indata_gate)

    if ( add_gate ) then
       if(num_add_gate <= 0)then
           if (gt_root) write(*,*)'pb w num_add_gate',num_add_gate
          call gt_abort('indata_t.f90: original STOP condition')
       end if
        if (gt_root) write(*,*)
        if (gt_root) write(*,*)'++++++++++++++++'
        if (gt_root) write(*,*)'WARNING: ADDITIONAL GATES OPTION IS TURNED ON'
        if (gt_root) write(*,*)'USE THIS CAREFULLY: gate nodes SHOULD NOT SUPERIMPOSE with the ones of another gate'
        if (gt_root) write(*,*)
        if (gt_root) write(*,*)'ADDITIONAL GATES CAN BE DEFINED ONLY AT THE EDGES OF STRUCTURE'
        if (gt_root) write(*,*)'++++++++++++++++'
        if (gt_root) write(*,*)
       allocate(gate_xi(num_add_gate), gate_xf(num_add_gate), gate_z(num_add_gate),gate_pot(num_add_gate))
       read(config_unit,*)comment
        if (gt_root) write(*,*)comment
       do i=1,num_add_gate
          read(config_unit,*) j, gate_xi(j), gate_xf(j), gate_z(j), gate_pot(j)
           if (gt_root) write(*,*)j, gate_xi(j), gate_xf(j), gate_z(j), gate_pot(j)
       end do
        if (gt_root) write(*,*)
    end if
   
    read(config_unit,NML=indata_device)
    read(config_unit,NML=indata_dimensionality)
    read(config_unit,*)comment
     if (gt_root) write(*,*)comment
    NKyz=nky*nkz
     if (gt_root) write(*,*)'Nkyz',Nkyz
    NNKYZ=NCY*NCZ
     if (gt_root) write(*,*)'NNKYZ',NNkyz
    allocate(k_vec(3,Nkyz))
    allocate(kq_vec(3,NNkyz))
    allocate(ind_mk(Nkyz))
    allocate(k_selec(NKyz))
    ind_mk=0
    nmk=0
    do iz=1,nkz
       do iy=1,nky
          l = iy + (iz-1)*nky
          read(config_unit,*) k_vec(2,l), k_vec(3,l), k_selec(l)  !!!!!, off_k_nvb(l)
           if (gt_root) write(*,*) k_vec(2,l), k_vec(3,l), k_selec(l)
          if(k_selec(l)) then
             nmk=nmk+1
             ind_mk(l)=nmk
          end if
       end do
    end do
     if (gt_root) write(*,*)'NMK=',nmk
  
    magnetic=.false.
    updw='ni'
    read(config_unit,NML=indata_basis)
    if(magnetic)then
       select case (updw)
       case( 'ni')
           if (gt_root) write(*,*)'error: magnetization direction must be either up or dw'
          call gt_abort('indata_t.f90: original STOP condition')
       case('up')
            if (gt_root) write(*,*)'magnetic polarization is up'
       case('dw')
            if (gt_root) write(*,*)'magnetic polarization is dw'
       end select
    end if
    read(config_unit,*)comment
     if (gt_root) write(*,*)comment
    allocate(nm_mat(num_mat),nband_val(num_mat),off_set(num_mat))
    do i=1,num_mat
       read(config_unit,*)j,nm_mat(j),nband_val(j),off_set(j)
        if (gt_root) write(*,*)j,nm_mat(j),nband_val(j),off_set(j)
    end do
    fi_bnd=nm_mat(1);in_bnd=1
    read(config_unit,NML=indata_cell)

     if (gt_root) write(*,*)  'ac1 =',ac1
     if (gt_root) write(*,*)  'ac2 =',ac2
     if (gt_root) write(*,*)  'ac3 =',ac3
    
    allocate(HL(NMk,num_mat))    
    allocate(TL(NMK,num_mat+num_het))
    allocate(ULCBB(NMK,num_mat))
    allocate(PSIBB(NKyz,num_mat))
   !!!! allocate(U_PSI(NKyz,num_mat))
    allocate(Si(NMK,num_mat))   
    allocate(Si_p05(NMK,num_mat))  
    allocate(Si_m05(NMK,num_mat)) 
    allocate(SC(NMK,num_mat))  

    allocate(PSI_charge(NMK,num_mat))
    allocate(psipsi(NMK,num_mat))
    
    deltax=ac1/dble(Ndeltax)
    deltay=ac2/dble(Ndeltay)
    deltaz=ac3/dble(Ndeltaz)
     if (gt_root) write(*,*)'deltax=',deltax
     if (gt_root) write(*,*)'deltay=',deltay
     if (gt_root) write(*,*)'deltaz=',deltaz

    read(config_unit,NML=indata_convergence)
    read(config_unit,NML=indata_energy)
    read(config_unit,NML=indata_stimulus)
    read(config_unit,NML=indata_inout)
    close(config_unit)

     if (gt_root) write(*,*) 'Channel height  (no ox)=',tsc_h*deltaz
     if (gt_root) write(*,*) 'Channel width (no ox)=',tsc_w*deltay 
     if (gt_root) write(*,*) 'Channel length =',gate_len*deltax
     
     if (gt_root) write(*,*) 'Drain height  (no ox)=',tsc_h*deltaz
     if (gt_root) write(*,*) 'Drain width (no ox)=',tsc_w*deltay 
     if (gt_root) write(*,*) 'Drain lenght  =',drain_len*deltax    
 
     if (gt_root) write(*,*) 'Source height  (no ox)=',tsc_h*deltaz
     if (gt_root) write(*,*) 'Source width (no ox)=',tsc_w*deltay 
     if (gt_root) write(*,*) 'Source length =',source_len*deltax    

     if (gt_root) write(*,*) 'Spacer length =',spacer*deltax

     if (gt_root) write(*,*) 'Total length =', (gate_len+source_len+drain_len+2*spacer)*Ndeltax*deltax 
     if (gt_root) write(*,*) 'Total height =', ac3+(to2_top+to2_bot)*deltaz
     if (gt_root) write(*,*) 'Total width =', ac2+(to2_lft+to2_rgt)*deltay

     if (gt_root) write(*,*) 'Damping factor= ', alphapot
     if (gt_root) write(*,*) 'NKT', NKT

  
    phonons=.FALSE.
    if(dac > 0.0_dp .or. dop_g > 0.0_dp) phonons=.TRUE.
    if(dfpt)  phonons=.TRUE.

    if(phonons) then
        if (gt_root) write(*,*)'PHONONS ON'
        if (gt_root) write(*,*)'SCBA_max_iter=',SCBA_max_iter
        if (gt_root) write(*,*)'SCBA_tolerance=',SCBA_tolerance
    else
        if (gt_root) write(*,*)'PHONONS OFF, balistic simulation'
    end if

    if(phonons) allocate(el_ph_mtrx(NKyz,Nqx,NNKyz,num_mat))
    
!    if(phonons)then
       allocate(kx_vec(NKyz,num_mat))
       allocate(ind_bnd(NKyz,num_mat))
       if (dfpt) allocate(ind_q(nqx,nkyz))
       if (dfpt) allocate(ind_basis(nkyz,num_mat))
!    end if
    
     if (gt_root) write(*,*)'VGS inputs:',  VGMIN,   VGMAX,   DELTAVG
     if (gt_root) write(*,*)'VDS inputs:', VDMIN,VDMAX,DELTAVD

    if(Nomp_PP==0)Nomp_PP=Nomp
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  IF((mod(tsc_h-tsc_h,2).ne.0).or.(mod(tsc_w-tsc_w,2).ne.0))call gt_abort('Error in structure declaration')
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
  END SUBROUTINE indata_readinput

SUBROUTINE indata_structure_init()

IMPLICIT NONE

INTEGER :: icc,ii,jj,ig,offset,vertical_offset,lateral_offset,plane_index,inplane_y,inplane_z,type

icc=0

!!! THIS CONVERTS the number of unit cells along x in number of elements!!!!
source_len=source_len*Ndeltax
drain_len=drain_len*Ndeltax
gate_len=gate_len*Ndeltax
spacer=spacer*Ndeltax

!!! Number of NODES in the macrogrid
NTOT_X=(source_len+drain_len+gate_len+2*spacer)+1
NTOT_Y=(tsc_w+tox_lft+tox_rgt+to2_lft+to2_rgt)+1
NTOT_Z=(tsc_h+tox_top+tox_bot+to2_top+to2_bot)+1

 if (gt_root) write(*,*)'NTOT_X=',NTOT_X
 if (gt_root) write(*,*)'NTOT_Y=',NTOT_Y
 if (gt_root) write(*,*)'NTOT_Z=',NTOT_Z

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

NUMN_3D=NTOT_X*NTOT_Y*NTOT_Z  
NUMEL_3D=(NTOT_X-1)*(NTOT_Y-1)*(NTOT_Z-1) 

 if (gt_root) write(*,*)'Total number of nodes=',NUMN_3D
 if (gt_root) write(*,*)'Total number of elements=',NUMEL_3D

lateral_offset=1 !(((tsc_w+2*tox_w)-(tsc_w+2*tox_w_ch))/2 + 1)
vertical_offset=1 !(((tsc_h+2*tox_h)-(tsc_h+2*tox_h_ch))/2 + 1)

NUMBOUND_3D=0
NUMBOUNDOLD=0


IF(schottky_source)THEN
   NUMBOUND_3D=NUMBOUND_3D+source_len*NTOT_Y*NTOT_Z   
END IF
IF(schottky_drain)THEN
   NUMBOUND_3D=NUMBOUND_3D+drain_len*NTOT_Y*NTOT_Z   
END IF
!!! 
IF(lft_gate)THEN
NUMBOUND_3D=NUMBOUND_3D+(gate_len)*NTOT_Z*lateral_offset
icc=icc+1
END IF
NUMBOUNDOLD=NUMBOUND_3D
IF(rgt_gate)THEN
NUMBOUND_3D=NUMBOUND_3D+(gate_len)*NTOT_Z*lateral_offset
icc=icc+1
END IF
NUMBOUNDOLD=NUMBOUND_3D
IF(top_gate)THEN
NUMBOUND_3D=NUMBOUND_3D+(gate_len)*NTOT_Y*vertical_offset
icc=icc+1
END IF
NUMBOUNDOLD=NUMBOUND_3D
IF(bot_gate)THEN
NUMBOUND_3D=NUMBOUND_3D+(gate_len)*NTOT_Y*vertical_offset
icc=icc+1
END IF
IF(add_gate)THEN
   do ig=1,num_add_gate
      if(gate_xf(ig)<gate_xi(ig))then
          if (gt_root) write(*,*)'pb w gate_xf and gate_xi',gate_xf(ig),gate_xi(ig)
         call gt_abort('indata_t.f90: original STOP condition')
      end if
      NUMBOUND_3D=NUMBOUND_3D+((gate_xf(ig) - gate_xi(ig))*Ndeltax)*NTOT_Y*vertical_offset
      icc=icc+1
   end do
END IF

!!!!!!!!!!!!!!!!!!!!!!!!!
!Removing double counting
!!!!!!!!!!!!!!!!!!!!!!!!!
IF(lft_gate.and.top_gate)THEN
NUMBOUND_3D=NUMBOUND_3D-vertical_offset*lateral_offset*(gate_len)
END IF
IF(lft_gate.and.bot_gate)THEN
NUMBOUND_3D=NUMBOUND_3D-vertical_offset*lateral_offset*(gate_len)
END IF
IF(rgt_gate.and.top_gate)THEN
NUMBOUND_3D=NUMBOUND_3D-vertical_offset*lateral_offset*(gate_len)
END IF
IF(rgt_gate.and.bot_gate)THEN
NUMBOUND_3D=NUMBOUND_3D-vertical_offset*lateral_offset*(gate_len)
END IF
!!!!!!!!!!!!!!!!!!!!!!!!!

NUMELECT_3D=icc
 if (gt_root) write(*,*)'Number of gates',icc
 if (gt_root) write(*,*)'Total number of gate nodes',NUMBOUND_3D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!Allocation of arrays!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ALLOCATE(coord_3D(1:3,0:NUMN_3D-1))
    coord_3D(:,:)=0.0_dp
    ALLOCATE(whichkind_3D(0:NUMN_3D-1))
    whichkind_3D(:)=0
    ALLOCATE(list_3D(1:8,0:NUMEL_3D-1))
    list_3D(:,:)=0
    ALLOCATE(epsilon_3D(0:NUMEL_3D-1))
    epsilon_3D(:)=0.0_dp 

    potelectr=0.0_dp
    potelectr11=0.0_dp
    potelectr12=0.0_dp

    ALLOCATE(type_3D(1:NTOT_X-1,1:NTOT_Y-1,1:NTOT_Z-1))
    type_3D=0

LWORK_3D = NUMN_3D - NUMBOUND_3D

 if (gt_root) write(*,*)'Number of unknows in Poisson solution=', LWORK_3D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!Definition of the real coordinates and!!!!!!!!!
!!!!!!!!!!!!of the grid point qualifiers!!!!!!!!!!!!! 
!! -1 Unknonw for Poisson & Schroedinger 2D
!!  0 Unknonw for Poisson
!!  1 Not an unknown
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

whichkind_3D=-1 !Default for unknows nodes
jj=0
DO ii=0, NUMN_3D-1

plane_index=ii/(NTOT_Y*NTOT_Z)
inplane_y=mod(ii-plane_index*(NTOT_Y*NTOT_Z),NTOT_Y)
inplane_z=(ii-plane_index*(NTOT_Y*NTOT_Z))/NTOT_Y

coord_3D(1,ii)=plane_index*deltax
coord_3D(2,ii)=inplane_y*deltay
coord_3D(3,ii)=inplane_z*deltaz

IF((inplane_y.eq.0).or.(inplane_z.eq.0).or.(inplane_y.eq.NTOT_Y-1).or.(inplane_z.eq.NTOT_Z-1))whichkind_3D(ii)=0 !Boundary node. Not un unknown for Schroedinger 2D

IF(schottky_source)THEN
   IF((plane_index.le.(source_len)))THEN
      whichkind_3D(ii)=11 !set nodes
   END IF
END IF

IF(schottky_drain)THEN
   IF((plane_index.gt.(source_len+2*spacer+gate_len)))THEN
      whichkind_3D(ii)=12 !set nodes
   END IF
END IF

IF((plane_index.gt.(source_len+spacer)).and.(plane_index.le.(source_len+spacer+gate_len)))THEN
!Gated area
IF(rgt_gate)THEN
IF(inplane_y.ge.((lateral_offset-1)+tox_lft+tox_rgt+tsc_w+to2_lft+to2_rgt))THEN
whichkind_3D(ii)=1 !Gate node
END IF
END IF
IF(lft_gate)THEN
IF(inplane_y.le.(lateral_offset-1))THEN
whichkind_3D(ii)=1 !Gate node
END IF
END IF
IF(bot_gate)THEN
IF(inplane_z.le.(vertical_offset-1))THEN
   whichkind_3D(ii)=1 !Gate node
END IF
END IF
IF(top_gate)THEN
IF(inplane_z.ge.((vertical_offset-1)+tox_top+tox_bot+tsc_h+to2_top+to2_bot))THEN
whichkind_3D(ii)=1 !Gate node
END IF
END IF
END IF
!!!! ADDITIONAL GATES
if(add_gate)then
   do ig=1,num_add_gate
      IF((plane_index .ge. ( gate_xi(ig)*Ndeltax )).and.(plane_index.lt.( gate_xf(ig)*Ndeltax )))THEN
         IF( inplane_z .eq. gate_z(ig))THEN
            whichkind_3D(ii)=20+ig !Gate node with pinned potential
         END IF
      END IF
   end do
end if

!!!!!IF(plane_index.eq.0)whichkind_3D(ii)=1 !! THE DIRICHLECT NODES ARE LOCATED AT THE SOURCE (FIRST SLICE)

END DO
 if (gt_root) write(*,*)'number of zero whichkind',jj

lateral_offset  =0!((tsc_w+tox_lft+tox_rgt)-(tsc_w+2*tox_w_ch))/2
vertical_offset =0!((tsc_h+2*tox_h)-(tsc_h+2*tox_h_ch))/2

DO ii=0, NUMEL_3D -1

plane_index=ii/(NUMEL_3D/(NTOT_X-1))
offset=plane_index*(NUMEL_3D/(NTOT_X-1))
inplane_y=mod(ii-offset,(NTOT_Y-1))
inplane_z=(ii-offset)/(NTOT_Y-1)

list_3D(1,ii)=plane_index*NTOT_Y*NTOT_Z+mod(ii,(NTOT_Y-1)*(NTOT_Z-1))+inplane_z
list_3D(2,ii)=list_3D(1,ii)+1
list_3D(3,ii)=list_3D(1,ii)+1+NTOT_Y
list_3D(4,ii)=list_3D(1,ii)+NTOT_Y
list_3D(5,ii)=(plane_index+1)*NTOT_Y*NTOT_Z+mod(ii,(NTOT_Y-1)*(NTOT_Z-1))+inplane_z
list_3D(6,ii)=list_3D(5,ii)+1
list_3D(7,ii)=list_3D(5,ii)+1+NTOT_Y
list_3D(8,ii)=list_3D(5,ii)+NTOT_Y


epsilon_3D(ii)=DIEL_0*DIEL_O2     !Default as external oxide
type=2

IF((plane_index.lt.source_len).or.(plane_index.ge.(source_len+2*spacer+gate_len)))THEN
!RESERVOIR REGION!
IF((inplane_z.ge.(to2_bot)).and.(inplane_z.lt.(to2_bot+tox_bot+tsc_h+tox_top)).and. &
   (inplane_y.ge.(to2_lft)) .and.(inplane_y.lt.(to2_lft +tox_lft +tsc_w+tox_rgt)))THEN
IF((inplane_z.ge.(tox_bot+to2_bot)).and.(inplane_z.lt.(tox_bot+to2_bot+tsc_h)).and. &
   (inplane_y.ge.(tox_lft +to2_lft)) .and.(inplane_y.lt.(tox_lft +to2_lft +tsc_w)))THEN
epsilon_3D(ii)=DIEL_0*DIEL_SC  !Semiconductor
type=1
ELSE
epsilon_3D(ii)=DIEL_0*DIEL_OX  !Internal Oxide
type=2
END IF
END IF
ELSE
IF((plane_index.gt.(source_len+spacer)).or.(plane_index.le.(source_len+spacer+gate_len)))THEN
!GATED REGION!
IF((inplane_z.ge.(to2_bot+vertical_offset)).and.(inplane_z.lt.(to2_bot+tox_bot+tsc_h+vertical_offset+tox_top)).and. &
   (inplane_y.ge.(to2_lft +lateral_offset)) .and.(inplane_y.lt.(to2_lft +tox_lft +tsc_w+lateral_offset+tox_rgt)))THEN
IF((inplane_z.ge.tox_bot +to2_bot+vertical_offset).and.(inplane_z.lt.tox_bot+to2_bot+tsc_h+vertical_offset).and. &
   (inplane_y.ge.tox_lft  +to2_lft+lateral_offset)  .and.(inplane_y.lt.tox_lft +to2_lft +tsc_w+lateral_offset))THEN
epsilon_3D(ii)=DIEL_0*DIEL_SC !Semiconductor
type=1
ELSE
epsilon_3D(ii)=DIEL_0*DIEL_OX !Internal Oxide
type=2
END IF
END IF
IF((inplane_z.lt.vertical_offset).and.bot_gate)THEN
epsilon_3D(ii)=DIEL_0*DIEL_METAL !Gate
write(*,*)ii,epsilon_3D(ii)
end IF
IF((inplane_z.ge.(tox_bot+tox_top+tsc_h+to2_bot+to2_top+vertical_offset)).and.top_gate)epsilon_3D(ii)=DIEL_0*DIEL_METAL !Gate
IF((inplane_y.lt.lateral_offset).and.lft_gate)epsilon_3D(ii)=DIEL_0*DIEL_METAL !Gate
IF((inplane_y.ge.(tox_lft+tox_rgt+tsc_w+to2_lft+to2_rgt+lateral_offset)).and.rgt_gate)epsilon_3D(ii)=DIEL_0*DIEL_METAL !Gate
ELSE
!SPACER REGION!
IF((inplane_z.ge.(to2_bot+vertical_offset)).and.(inplane_z.lt.(to2_bot+tsc_h+vertical_offset+tox_bot+tox_top)).and. &
   (inplane_y.ge.(to2_lft +lateral_offset)) .and.(inplane_y.lt.(to2_lft +tsc_w+lateral_offset+tox_lft+tox_rgt)))THEN
IF((inplane_z.ge.(tox_bot+to2_bot+vertical_offset)).and.(inplane_z.lt.(tox_bot+to2_bot+tsc_h+vertical_offset)).and. &
   (inplane_y.ge.(tox_lft +to2_lft +lateral_offset)) .and.(inplane_y.lt.(tox_lft +to2_lft +tsc_w+lateral_offset)))THEN
epsilon_3D(ii)=DIEL_0*DIEL_SC !Semiconductor
type=1
ELSE
epsilon_3D(ii)=DIEL_0*DIEL_OX !Internal  Oxide
type=2
END IF
END IF
END IF
END IF


type_3D(plane_index+1,inplane_y+1,inplane_z+1)=type

END DO

!stop


!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!   Reordering of the nodes:    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!! 1. Unknowns Schroedinger+Poisson  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!! 2. Unknowns Poisson           !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!! 3. Gate nodes                 !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!


    ALLOCATE(coord_3D_ord(1:3,0:NUMN_3D-1))
    coord_3D_ord(:,:)=0.0_dp
    ALLOCATE(whichkind_3D_ord(0:NUMN_3D-1))
    whichkind_3D_ord(:)=0
    ALLOCATE(list_3D_ord(1:8,0:NUMEL_3D-1))
    list_3D_ord(:,:)=0
    ALLOCATE(map_3D(0:NUMN_3D-1))
    map_3D(:)=0
    
jj=0
    !//// Unknows Schro+Poisson////
    DO ii=0,NUMN_3D-1
       IF(whichkind_3D(ii) == -1) THEN
          map_3D(ii)=jj
          jj=jj+1
       END IF
    END DO
    !//// Unknowns Poisson //////
    DO ii=0,NUMN_3D-1   
       IF(whichkind_3D(ii) == 0) THEN
          map_3D(ii)=jj
          jj=jj+1
       END IF
    END DO
    !///// gate ////////////
    DO ii=0,NUMN_3D-1
       IF(whichkind_3D(ii) == 1) THEN
          map_3D(ii)=jj
          jj=jj+1
       END IF
    END DO
    !///// add gate ////////////
    if(add_gate)then
       DO ii=0,NUMN_3D-1
          do ig = 1, num_add_gate
             IF(whichkind_3D(ii) == 20+ig) THEN
                map_3D(ii)=jj
                jj=jj+1
             END IF
          end do
       END DO
    end if
    !///// schottky ////////////
    DO ii=0,NUMN_3D-1
       IF(whichkind_3D(ii) == 11) THEN
          map_3D(ii)=jj
          jj=jj+1
       END IF
       IF(whichkind_3D(ii) == 12) THEN
          map_3D(ii)=jj
          jj=jj+1
       END IF
    END DO


    IF (jj.ne.NUMN_3D)THEN
       write(*,*)'indata_struttura_init: errore in reordering',jj,NUMN_3D
       call gt_abort('indata_t.f90: original STOP condition')
    END IF
    DO ii=0,NUMN_3D-1
       whichkind_3D_ord(map_3D(ii))=whichkind_3D(ii)
       coord_3D_ord(1,map_3D(ii))=coord_3D(1,ii)
       coord_3D_ord(2,map_3D(ii))=coord_3D(2,ii)
       coord_3D_ord(3,map_3D(ii))=coord_3D(3,ii)
    END DO
    DO ii=0,NUMEL_3D-1
       list_3D_ord(1,ii)=map_3D(list_3D(1,ii))
       list_3D_ord(2,ii)=map_3D(list_3D(2,ii))
       list_3D_ord(3,ii)=map_3D(list_3D(3,ii))
       list_3D_ord(4,ii)=map_3D(list_3D(4,ii))
       list_3D_ord(5,ii)=map_3D(list_3D(5,ii))
       list_3D_ord(6,ii)=map_3D(list_3D(6,ii))
       list_3D_ord(7,ii)=map_3D(list_3D(7,ii))
       list_3D_ord(8,ii)=map_3D(list_3D(8,ii))
    END DO


     if (gt_root) write(*,*) 'Calling INDATA_CONNECTIVITY...'
    CALL INDATA_CONNECTIVITY()
     if (gt_root) write(*,*) '...done'

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!Non zero entries of the Poisson laplacian!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    nnz_3D=0
    DO ii=0,LWORK_3D-1
       nnz_3D=nnz_3D+(connect_3D(ii,7)+1) 
    END DO
     if (gt_root) write(*,*) "nnz_3D=",nnz_3D

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!Doping and coulumb auxiliary vec!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
   ALLOCATE(dop_vec(0:LWORK_3D-1))
   ALLOCATE(coul(0:LWORK_3D-1))
   dop_vec=0.0_dp
   coul=0
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!Allocation of global energy and integral weights arrays!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!    

    ALLOCATE(en_global(1:Nsub))
    ALLOCATE(w(1:Nsub))

    call gaussianlegendre(0.0_dp, 1.0_dp, en_global, w, Nsub)
    
    en_global=en_global*Eop
    w=w*Eop
    
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  END SUBROUTINE indata_structure_init

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!  

SUBROUTINE indata_CONNECTIVITY()
  
  IMPLICIT NONE
  INTEGER  :: ii,jj,nel,icc,found
  REAL(DP) :: xi,yi,xj,yj,zi,zj
  INTEGER  :: checked(0:NUMN_3D-1)    
  
  ALLOCATE(connect_3D(0:LWORK_3D-1,1:7)) 
  
  connect_3D(:,:)=0
  
    !\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\
    !\\\\ internal nodes connectivity \\
    !\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\\

  icc=0
  found=0
  checked(:)=0
  
  DO nel=0,NUMEL_3D-1
     
     DO ii=1,8
        
        IF ((whichkind_3D_ord(list_3D_ord(ii,nel)).le.0)) THEN 
           
           xi=coord_3D_ord(1,list_3D_ord(ii,nel))
           yi=coord_3D_ord(2,list_3D_ord(ii,nel))
           zi=coord_3D_ord(3,list_3D_ord(ii,nel))
           
           DO jj=1,8
              
              found=0
              IF (whichkind_3D_ord(list_3D_ord(jj,nel)).le.0) THEN 
                 
                 IF(list_3D_ord(jj,nel).ne.list_3D_ord(ii,nel))THEN
                    
                    xj=coord_3D_ord(1,list_3D_ord(jj,nel))
                    yj=coord_3D_ord(2,list_3D_ord(jj,nel))
                    zj=coord_3D_ord(3,list_3D_ord(jj,nel))   
                    
                    IF (((xi.ne.xj).and.((yi.eq.yj).and.(zi.eq.zj))).or.&
                         ((xi.eq.xj).and.((yi.ne.yj).and.(zi.eq.zj))).or.&
                         ((xi.eq.xj).and.((yi.eq.yj).and.(zi.ne.zj))))THEN
                       DO icc=1,connect_3D(list_3D_ord(ii,nel),7)
                          IF(connect_3D(list_3D_ord(ii,nel),icc).eq.list_3D_ord(jj,nel)) found = 1
                       END DO
                       IF(found .ne. 1) THEN
                          connect_3D(list_3D_ord(ii,nel),7)=connect_3D(list_3D_ord(ii,nel),7)+1  
                          connect_3D(list_3D_ord(ii,nel),connect_3D(list_3D_ord(ii,nel),7))=list_3D_ord(jj,nel)
                       END IF
                    END IF
                    
                 END IF
                 
              END IF
           END DO
           
        END IF
     END DO
  END DO
  
END SUBROUTINE indata_CONNECTIVITY



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  SUBROUTINE indata_build_doping(doping,coul,s_val,d_val,c_val,n,lwork)

  REAL(DP), INTENT(OUT) :: doping(0:lwork-1)
  INTEGER,  INTENT(OUT) :: coul(0:lwork-1)

  REAL(DP), INTENT(IN)  :: s_val
  REAL(DP), INTENT(IN)  :: d_val
  REAL(DP), INTENT(IN)  :: c_val
  INTEGER,  INTENT(IN)  :: lwork
  INTEGER,  INTENT(IN)  :: n

  INTEGER :: ii, plane_index, inplane_y, inplane_z
  REAL(DP) :: dop
   
  doping=0.0_dp
  coul=0

   if (gt_root) write(*,*)'tox_lft',tox_lft,'tsc_w',tsc_w
   if (gt_root) write(*,*)'tox_bot',tox_bot,'tsc_h',tsc_h,'tox_top',tox_top

  if(gt_root) open(unit=99,file='doping_profile.dat',status='unknown')
  DO ii=0, n-1

     plane_index=ii/(NTOT_Y*NTOT_Z)
     inplane_y=mod(ii-plane_index*(NTOT_Y*NTOT_Z),NTOT_Y)
     inplane_z=(ii-plane_index*(NTOT_Y*NTOT_Z))/NTOT_Y

     dop=0.0_dp

     IF((inplane_y .ge.tox_lft +to2_lft) .and.(inplane_y.le.(tox_lft +to2_lft +tsc_w)).and.  &
     &  (inplane_z .ge.tox_bot+to2_bot).and.(inplane_z.le.(tox_bot+to2_bot+tsc_h)) )THEN
        IF( plane_index .le.  source_len)                     dop = s_val !Source  doped node
        IF( plane_index .ge. (source_len+gate_len+2*spacer))  dop = d_val !Drain   doped node
        IF((plane_index .gt.  source_len) .and. &
           (plane_index .lt. (source_len+gate_len+2*spacer))) dop = c_val !Channel doped node
        
        if(whichkind_3D(ii).le.0) doping(map_3D(ii))=ELCH*dop

        if(gt_root) write(99,*)(plane_index-1)*deltax*1.0d7,dop
        
     END IF
     
  END DO
  if(gt_root) close(99)
  
  END SUBROUTINE indata_build_doping

 SUBROUTINE map_potential(potA,potB,which,map,nx,ny,nz,lwork)
 
 REAL(DP), INTENT(OUT) :: potA(1:nx,1:ny,1:nz)

 REAL(DP), INTENT(IN)  :: potB(0:lwork-1)
 INTEGER,  INTENT(IN)  :: which(0:nx*ny*nz-1)
 INTEGER,  INTENT(IN)  :: map(0:nx*ny*nz-1)
 INTEGER,  INTENT(IN)  :: nx
 INTEGER,  INTENT(IN)  :: ny
 INTEGER,  INTENT(IN)  :: nz
 INTEGER,  INTENT(IN)  :: lwork
 INTEGER               :: ii,ig,x_index,y_index,z_index

 potA=0.0_dp
 
 DO ii=0, nx*ny*nz-1

 x_index=ii/(ny*nz) +1
 y_index=mod(mod(ii,ny*nz),ny) +1
 z_index=mod(ii,ny*nz)/ny +1

 IF(which(ii) == 1)THEN
    potA(x_index,y_index,z_index)=-potelectr
 ELSE IF(which(ii) == 11)THEN
    potA(x_index,y_index,z_index)=-potelectr11
 ELSE IF(which(ii) == 12)THEN
    potA(x_index,y_index,z_index)=-potelectr12
 ELSE IF(which(ii) == 21 .and. num_add_gate >= 1)THEN
    potA(x_index,y_index,z_index)=-gate_pot(1)
 ELSE IF(which(ii) == 22 .and. num_add_gate >= 1)THEN
    potA(x_index,y_index,z_index)=-gate_pot(2)
 ELSE
    potA(x_index,y_index,z_index)=potB(map(ii))
 END IF
 
 END DO
!!!! IMPOSE NEUMANN conditions for the potential seen by the GREEN module
  pota(1:NX,1,1:NZ)  = pota(1:NX,2,1:NZ)
  pota(1:NX,NY,1:NZ) = pota(1:NX,NY-1,1:NZ)
  pota(1:NX,1:NY,1)  = pota(1:NX,1:NY,2)
  pota(1:NX,1:NY,NZ) = pota(1:NX,1:NY,NZ-1)

 END SUBROUTINE map_potential

 SUBROUTINE inverse_map_charge(rhoA,rhoB,which,map,nx,ny,nz,lwork)
 
 REAL(DP), INTENT(OUT) :: rhoA(1:nx,1:ny,1:nz)

 REAL(DP), INTENT(IN)  :: rhoB(0:lwork-1)
 INTEGER,  INTENT(IN)  :: which(0:nx*ny*nz-1)
 INTEGER,  INTENT(IN)  :: map(0:nx*ny*nz-1)
 INTEGER,  INTENT(IN)  :: nx
 INTEGER,  INTENT(IN)  :: ny
 INTEGER,  INTENT(IN)  :: nz
 INTEGER,  INTENT(IN)  :: lwork
 INTEGER               :: ii,x_index,y_index,z_index

 rhoA=0.0_dp
 
 DO ii=0, nx*ny*nz-1

 x_index=ii/(ny*nz) +1
 y_index=mod(mod(ii,ny*nz),ny) +1
 z_index=mod(ii,ny*nz)/ny +1
 
 IF(which(ii).le.0)THEN
 rhoA(x_index,y_index,z_index)=rhoB(map(ii))
 END IF
 
 END DO

 END SUBROUTINE inverse_map_charge

 SUBROUTINE map_charge(rhoA,rhoB,which,map,nx,ny,nz,lwork)
 
 REAL(DP), INTENT(OUT)  :: rhoA(0:lwork-1)
 REAL(DP), INTENT(IN)   :: rhoB(1:nx,1:ny,1:nz)
 INTEGER,  INTENT(IN)   :: which(0:nx*ny*nz-1)
 INTEGER,  INTENT(IN)   :: map(0:nx*ny*nz-1) 
 INTEGER,  INTENT(IN)   :: nx
 INTEGER,  INTENT(IN)   :: ny
 INTEGER,  INTENT(IN)   :: nz
 INTEGER,  INTENT(IN)   :: lwork
 INTEGER                :: ii,x_index,y_index,z_index

 rhoA=0.0_dp

 DO ii=0, nx*ny*nz-1

 x_index=ii/(ny*nz) +1
 y_index=mod(mod(ii,ny*nz),ny) +1
 z_index=mod(ii,ny*nz)/ny +1
 
 IF(which(ii).le.0)THEN
    rhoA(map(ii))=rhoB(x_index,y_index,z_index)
 END IF
 
 END DO

 END SUBROUTINE map_charge


 SUBROUTINE shift_potential(potA,potB,shift,econd,which,map,list_ord,which_ord,&
      epsilon3D,nx,ny,nz,numel,lwork)

 REAL(DP), INTENT(OUT)  :: potA(0:lwork-1)
 REAL(DP), INTENT(IN)   :: potB(0:lwork-1)
 REAL(DP), INTENT(IN)   :: shift
 REAL(DP), INTENT(IN)   :: econd
 INTEGER,  INTENT(IN)   :: which(0:nx*ny*nz-1)
 INTEGER,  INTENT(IN)   :: map(0:nx*ny*nz-1)
 INTEGER,  INTENT(IN)   :: list_ord(1:8,0:numel-1)
 INTEGER,  INTENT(IN)   :: which_ord(0:nx*ny*nz-1)
 REAL(DP), INTENT(IN)   :: epsilon3D(0:numel-1)
 INTEGER,  INTENT(IN)   :: nx
 INTEGER,  INTENT(IN)   :: ny
 INTEGER,  INTENT(IN)   :: nz
 INTEGER,  INTENT(IN)   :: lwork
 INTEGER,  INTENT(IN)   :: numel
 INTEGER                :: ll, nn, ii
 INTEGER                :: checked(0:lwork-1)

 checked=0

 DO ii=0, nx*ny*nz-1
    IF(which(ii).le.0)THEN
       potA(map(ii))=potB(map(ii))+econd 
    endif
 enddo

 DO ll=0, numel-1
    
    IF((epsilon3D(ll).eq.DIEL_0*DIEL_OX).or.(epsilon3D(ll).eq.DIEL_0*DIEL_O2))THEN
       DO nn=1,8
          
          IF(which_ord(list_ord(nn,ll)).le.0)THEN
             
             IF(checked(list_ord(nn,ll)).ne.1)THEN
                potA(list_ord(nn,ll))=potA(list_ord(nn,ll))+shift
                checked(list_ord(nn,ll))=1
             END IF
             
          END IF
          
       END DO
    END IF
 END DO
 
END SUBROUTINE shift_potential

 
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

subroutine gaussianlegendre(x1, x2, x, w, n) ! Gauss-Legendre integrals

  implicit none
  
  INTEGER,  intent(in)  :: n
  REAL(DP), intent(in)  :: x1, x2
  REAL(DP), intent(out) :: x(n), w(n)
  INTEGER               :: i, j, m
  REAL(DP)              :: p1, p2, p3, pp, xl, xm, z, z1
  REAL(DP), parameter   :: eps=3.0d-14
      
  m = (n+1)/2
  xm = 0.5_dp*(x2+x1)
  xl = 0.5_dp*(x2-x1)
  do i=1,m
    z = cos(3.141592654_dp*(i-0.25_dp)/(n+0.5_dp))
    z1 = 0.0
    do while(abs(z-z1) .gt. eps)
      p1 = 1.0_dp
      p2 = 0.0_dp
      do j=1,n
        p3 = p2
        p2 = p1
        p1 = ((2.0_dp*j-1.0_dp)*z*p2-(j-1.0_dp)*p3)/j
      end do
      pp = n*(z*p1-p2)/(z*z-1.0_dp)
      z1 = z
      z = z1 - p1/pp
    end do
    x(i) = xm - xl*z
    x(n+1-i) = xm + xl*z
    w(i) = (2.0_dp*xl)/((1.0_dp-z*z)*pp*pp)
    w(n+1-i) = w(i)
  end do

end subroutine gaussianlegendre

  
SUBROUTINE invertR(A,n,np)

  IMPLICIT NONE
  
  INTEGER :: info,n,np
  INTEGER, DIMENSION(np) :: ipiv
  REAL(DP), dimension(np,np) :: A
  REAL(DP), dimension(np*np) :: work
  
  CALL dgetrf(n,n,A,n,ipiv,info)
  CALL dgetri(n,A,n,ipiv,work,np*np,info)
  
END SUBROUTINE invertR


SUBROUTINE SUB_DEF_Z0(Mi,Mf,ny,A,subband)

  implicit none
  integer                  :: ny,mi,mf
  real(dp)                 :: subband(1:(Mf-Mi+1))
  complex(dp)              :: A(1:NY,1:NY),Uii(1:NY,1:Mf-Mi+1)
  integer                  :: INFO, inm
  integer, allocatable     :: iwork(:), supp(:)
  complex(dp), allocatable :: work(:)
  real(dp), allocatable    :: rwork(:)
  REAL(DP), EXTERNAL       :: DLAMCH


  allocate(WORK(20*ny))
  allocate(RWORK(24*ny))
  allocate(IWORK(10*ny))
  allocate(Supp(2*ny))
  inm = Mf-Mi+1
  call ZHEEVR('N','I','U',ny,A,ny,0.0_dp,0.0_dp,mi,mf,2*DLAMCH('S'),&
       inm,subband,Uii,ny,SUPP,WORK,20*ny,RWORK,24*ny,IWORK,10*ny,INFO)
  
  deallocate(work)
  deallocate(rwork)
  deallocate(supp)
  deallocate(iwork)
  
  if (INFO.ne.0)then
     write(*,*)'SEVERE WARNING: SUB_DEF HAS FAILED. INFO=',INFO
     call gt_abort('indata_t.f90: original STOP condition')
  endif

END SUBROUTINE SUB_DEF_Z0

  
!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

function stringa(ii) result(rr)
  integer,       intent(in) :: ii
  character(:), allocatable :: rr
  character(range(ii)+2)    :: tt
  
  write(tt,'(i0)') ii
  rr = trim(tt)

end function stringa



!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

SUBROUTINE SUB_DEF_Z_GEN(Mi,Mf,ny,A,C,subband,U)
implicit none
integer :: ny,mi,mf
real(dp) :: subband(1:(Mf-Mi+1))
complex(dp) :: A(1:NY,1:NY),B(1:NY,1:NY),C(1:NY,1:NY),U(1:NY,1:(Mf-Mi+1))
integer :: INFO, inm
integer, allocatable :: iwork(:),ifail(:)
complex(dp), allocatable :: work(:)
real(dp), allocatable :: rwork(:)
REAL(DP), EXTERNAL :: DLAMCH

B=C

allocate(WORK(20*ny))
allocate(RWORK(7*ny))
allocate(IWORK(5*ny))
allocate(ifail(ny))

inm = Mf-Mi+1
call zhegvx(1,'V','I','U',ny,A,ny,B,ny,0.0_dp,0.0_dp,mi,mf,2*DLAMCH('S'),inm,subband,U,ny,WORK,20*ny,RWORK,IWORK,ifail,INFO )

deallocate(ifail)
deallocate(work)
deallocate(rwork)
deallocate(iwork)

if (INFO.ne.0)then
   write(*,*)'SEVERE WARNING: SUB_DEF_Z_GEN HAS FAILED. INFO=',INFO
   call gt_abort('indata_t.f90: original STOP condition')
endif     

END SUBROUTINE SUB_DEF_Z_GEN

SUBROUTINE SUB_DEF_Z0_GEN(Mi,Mf,ny,A,C,subband)
implicit none
integer :: ny,mi,mf
real(dp) :: subband(1:(Mf-Mi+1))
complex(dp) :: A(1:NY,1:NY),B(1:NY,1:NY),C(1:NY,1:NY),U(1:NY,1:(Mf-Mi+1))
integer :: INFO, inm
integer, allocatable :: iwork(:),ifail(:)
complex(dp), allocatable :: work(:)
real(dp), allocatable :: rwork(:)
REAL(DP), EXTERNAL :: DLAMCH

B=C

allocate(WORK(20*ny))
allocate(RWORK(7*ny))
allocate(IWORK(5*ny))
allocate(ifail(ny))

!call  ZPOTRF('U', Ny, B, ny, INFO)
!write(*,*)'info2 =',info
inm = Mf-Mi+1
CALL ZHEGVX (1,'N','I','U',ny,A,ny,B,ny,0.0_dp,0.0_dp,mi,mf,2*DLAMCH('S'), inm, subband,U,ny,work,20*ny,rwork,iwork,ifail,info)

deallocate(ifail)
deallocate(work)
deallocate(rwork)
deallocate(iwork)

if (INFO.ne.0)then
   write(*,*)'SEVERE WARNING: SUB_DEF_Z0_GEN HAS FAILED. INFO=',INFO
   call gt_abort('indata_t.f90: original STOP condition')
endif     

END SUBROUTINE SUB_DEF_Z0_GEN


SUBROUTINE SUB_DEF_Z(Mi,Mf,ny,A,subband,U)
implicit none
integer :: ny,mi,mf
real(dp) :: subband(1:(Mf-Mi+1))
complex(dp) :: A(1:NY,1:NY),U(1:NY,1:(Mf-Mi+1))
integer :: INFO, inm !,LWORK
integer, allocatable :: iwork(:), supp(:)
complex(dp), allocatable :: work(:)
real(dp), allocatable :: rwork(:)
REAL(DP), EXTERNAL :: DLAMCH


allocate(WORK(20*ny))
allocate(RWORK(24*ny))
allocate(IWORK(10*ny))
allocate(Supp(2*ny))
inm = Mf-Mi+1

call ZHEEVR('V','I','U',ny,A,ny,0.0_dp,0.0_dp,mi,mf,2*DLAMCH('S'),inm,subband,U,ny,SUPP,WORK,20*ny,RWORK,24*ny,IWORK,10*ny,INFO)

deallocate(work)
deallocate(rwork)
deallocate(supp)
deallocate(iwork)

if (INFO.ne.0)then
   write(*,*)'SEVERE WARNING: SUB_DEF HAS FAILED. INFO=',INFO
   call gt_abort('indata_t.f90: original STOP condition')
endif     

END SUBROUTINE SUB_DEF_Z

!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  
END MODULE indata

