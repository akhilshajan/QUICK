#include "util.fh"
!*******************************************************
! inidivcon
!------------------------------------------------------
! Preparation for divide-and-conquers method
!
! Yipu Miao 10/01/2010:
! Add parallazation option
!
! Yipu Miao 05/21/2010:
! change the output in elegent way. Add 'atombasis' and 'residuebasis' keyword
! if in residue basis mode, pdb file is needed. In atom basis mode, every atom
! is treated as residue.
!
! Yipu Miao 05/20/2010:
! This subroutine is to initialize div and con method.
! Frag or residue will read from pdb file. Some refine will
! do in future so we can get rid of pdb file.
! note: pdb file must contain the same information with in file
!
! Xiao He 07/12/2008 Reset the allocatable arrays
!
!
! Please send all comment or queries to
! miao@qtp.ufl.edu
!-------------------------------------------------------
!
!
! np is the fragment number
! ifragbasis =1 Atom Basis (default)
!            =2 Residue Basis (Need extra pdb file to spcify residue, not suggest, test only)
!            =3 Non-Hydrogen Atom Basis (Please use it carefully)
!
!-------------------------------------------------------

subroutine inidivcon(natomsaved)
  use quick_constants_module, only: BOHR
  use quick_divcon_module, only: DCCore, DCBuffer1, DCBuffer2, DCSub, wtospoint, &
                                 DCCoren, DCBuffer1n, DCBuffer2n, DCSubn, nBasisDC, &
                                 nElecDCSub, selectNN, nElecMP2Sub, DCSubn1, &
                                 DCOverlap, DCConnect, kShellS, kShellF, DCLogic, &
                                 invDCOverlap, ODCSub, PDCSub, PDCSubOld, PDCSubHistory, XDCSub, SMatrixDCSub, &
                                 coDCSub, PDCSubtran, coDCSubtran, OneDCSub, &
                                 OBDCSub, PBDCSub, cobDCSub, PBDCSubtran, cobDCSubtran, &
                                 eValDCSub, eValbDCSub, disDivMFCC, np, NNMax, npsaved, &
                                 selectC, charge, spin, selectN, selectCA, ccharge, &
                                 mpi_dc_fragn, mpi_dc_frag, mpi_dc_nbasis, BasisFragMaxOverlap, &
                                 BasisFragCount, BasisFragList, BasisFragLocalIdx, BasisFragBuffer1, &
                                 GPUFragOffset, GPUUseCompactO, GPUCompactOBuf, GPUCompactOSaveBuf, &
                                 GPUCFMMFarCompactBuf, &
                                 GPUUseCompactDense, GPUCompactDenseBuf, PDCSubValid, &
                                 DCOverlapOffset, DCOverlapNeighbor, DCOverlapWeight
  use quick_basis_module, only: quick_basis, nbasis, jshell, dense_prim_tables
  use quick_method_module, only: quick_method
  use quick_molspec_module, only: quick_molspec, natom, xyz
  use quick_files_module, only: iOutFile, iPDBFile, PDBFileName, &
                                 iFragPreFile, iFragPostFile, fragPreFileName, fragPostFileName
  use quick_mfcc_module, only: Ftmp, linetmp
  use quick_mpi_module, only: master
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm, quick_comm_size, quick_comm_rank, quick_mpi_error
  use mpi
#endif

  implicit none

  ! Former implicit locals, declared explicitly with no change to their
  ! original implicit types.
  double precision :: dis, rmin
  integer :: i, icc, ii, iiii, io, itemp, itt, j, j2, jblockatom, jj, jnum, &
             jtemp, jtt, jtt2, k1, k2, kk, m1, m2, m10, m20, nntemp, iblockatom

  double precision rbuffer1,rbuffer2
  character*6,allocatable:: sn(:)             ! series no.
  double precision,allocatable::coord(:,:)    ! cooridnates
  integer,allocatable::class(:),ttnumber(:)   ! class and residue number
  character*4,allocatable::atomname(:)        ! atom name
  character*4,allocatable::residue(:)         ! residue name (cols 18:21)

  character*80 :: pdbline                     ! raw PDB record buffer
  integer :: ipdbstat                         ! iostat for PDB record reads

  logical templog
  logical,allocatable:: templog2(:)
  logical,allocatable:: divconmfcc(:,:)
  logical,allocatable:: buffer2log(:,:)
  logical,allocatable:: embedded(:,:)
  integer,allocatable:: temp1d(:),temp2d(:,:)
  integer :: itt_gpu_upload                   ! loop var for GPUFragOffset, kept distinct from the itt used elsewhere in this subroutine
  integer,allocatable:: isurv(:)              ! subsystems surviving elimination
  integer nsurv                               ! how many of them
  integer ndcmax                              ! max atoms in any one fragment's dcsub, for dclogic
  integer tempinteger,tempinteger2
  integer natomt,natomsaved
  logical bEliminate  ! if elimination step needed (absolute must for large systems)
  integer:: nlines = 0
  integer, PARAMETER :: ownmax = 15
  integer,dimension (ownmax) :: incore,inbuff ! Reads DNC files line by line
  integer :: nfrags,ifrag
  ! Phase 6 memory-footprint goal (ideas/quick_dnc_100k_audit Sec 18.14/
  ! 18.16): skips the dense dcoverlap/invdcoverlap(natomt,natomt)
  ! allocation entirely once piece 1's sparse construction/lookup
  ! (BuildSparseDCOverlap/CheckSparseDCOverlapStage1/
  ! SparseInvDCOverlapLookup) covers every consumer. Same exclusion
  ! list as dcLocalSkipFullx/dcLocalSkipS/dcLocalSkipOne.
  logical :: dcLocalSkipDCOverlap
  ! Reduced copies of the fragment distribution used only by the
  ! unsupported-combination check further down. Declared here rather than
  ! under a guard because the check is the only consumer either way.
  integer :: idcdist_bad, nfrags_min

  ! ownmax limits number of atoms in OWNFRAG-defined fragments to 15.
  ! ownmax can be increased if needed, but for larger fragments
  ! the current read-in code of OWNFRAG is inefficient.

  natomt=natomsaved ! avoid modification of important variable natomsaved

  ! BEoff is to be used only if fragments have to be small.
  ! BEoff is primarly designed for usage with OWNFRAG.

  if (quick_method%beoff) then
     bEliminate=.false.
  else
     bEliminate=.true.
  endif

  allocate(sn(natomt))                     ! ="ATOM"
  allocate(coord(3,natomt))                ! Coordinates, equalance with xyz, but with bohr unit
  allocate(class(natomt))                  ! Residue Name
  allocate(ttnumber(natomt))               ! Atom Serial Number
  allocate(atomname(natomt))               ! AtomName
  allocate(residue(natomt))                ! Residue Serial Number


  !===================================================================
  ! STEP 1. Read Mol Info, including atoms, coorinates, and fragment type
  !         read fragment depending on fragment method
  !===================================================================

  !-------------------MPI/MASTER--------------------------------------
  masterwork_inidivcon_readmol: if (master) then
     !--------------------End MPI/MASTER---------------------------------

     !----------------------------------------------
     ! Read Moleculer information. The residue information also can be read from the pdb file.
     !----------------------------------------------
     if (quick_method%ifragbasis.eq.2) then
        ! Only ATOM/HETATM records are coordinate records. Skip everything
        ! else (COMPND, AUTHOR, REMARK, TER, CONECT, ...) so that PDB files
        ! written by common tools can be read as-is. Record i must still
        ! correspond to atom i of the input file.
        open(iPDBFile,file=PDBFileName)
        i=0
        do while (i.lt.natomt)
           read(iPDBFile,'(a80)',iostat=ipdbstat) pdbline
           if (ipdbstat.ne.0) exit
           if (pdbline(1:4).ne.'ATOM'.and.pdbline(1:6).ne.'HETATM') cycle
           i=i+1
           read(pdbline,100)sn(i),ttnumber(i),atomname(i),residue(i),class(i),(coord(j,i),j=1,3)
! Residue sequence number is columns 23-26 of a pdb ATOM record. Reading it as
! 3x,I3 skips column 23 and takes only 24-26, so anything past residue 999 comes
! back silently truncated to its last three digits: T4-Lysozyme's last water,
! residue 9382, was read as 382. Every residue above 999 then collapses onto a
! wrong, already-occupied residue index. Reading the name as a4 takes columns
! 18:21, so the following 1x skips the chain id in column 22 and I4 reads the
! whole 23:26 field. Files with 999 residues or fewer parse identically either
! way, since column 23 is blank for them.
!
! The name is read four characters wide to match mfcc_start, so that a CHARMM
! file parses the same in both readers. Nothing here uses it -- the divide and
! conquer partitioning keys on the residue number and the atom names -- but
! leaving the two readers disagreeing is how the next reader of this file gets
! caught out.
100        format(a6,1x,I4,1x,a4,1x,a4,1x,I4,4x,3f8.3)
        enddo
        close(iPDBFile)

        if (i.ne.natomt) then
           call PrtErr(iOutFile,'PDB file does not contain one ATOM/HETATM record per atom of the input file.')
           call quick_exit(iOutFile,1)
        endif
     else
        do i=1,natomt
           coord(1,i)=xyz(1,I)*bohr
           coord(2,i)=xyz(2,I)*bohr
           coord(3,i)=xyz(3,I)*bohr
        enddo
     endif

     !----------------------------------------------
     ! Distribute parameters for corresponding fragment method
     !----------------------------------------------

     select case (quick_method%ifragbasis)    ! define buffer region for different fragment method and number of fragment
     case (1)
        rbuffer1=7.0d0
        rbuffer2=0.0d0
        np=natomt               ! Atom basis
     case (2)
        rbuffer1=5.0d0
        rbuffer2=0.0d0
        ! Residue basis: one fragment per residue of the pdb file.
        !
        ! This used to be np=class(natomt), the residue number of the last atom,
        ! which assumes the residue numbers run 1..n with no gaps and that the
        ! last atom belongs to the last residue. Neither holds for a solvated
        ! structure: waters and ions usually carry their own numbering, often
        ! starting well above the protein's. More importantly np has to agree
        ! with the number of core groups the scan below actually produces,
        ! because every loop from here on runs 1..np. Counting the runs of equal
        ! residue number gives exactly that, and reduces to the old value for a
        ! bare peptide numbered from one.
        np=1
        do i=2,natomt
           if (class(i).ne.class(i-1)) np=np+1
        enddo
     case (3)
        rbuffer1=6.0d0
        rbuffer2=0.0d0
        np=quick_molspec%nNonHAtom            ! Non-H Atom basis
     case (4)
        rbuffer1=0.0d0          ! For OWNFRAG buffer is extracted from BUFFER.DNC file,
        rbuffer2=0.0d0          ! which means rbuffer1 and rbuffer2 are not used

      ! For OWNFRAG number of fragments is defined
      ! based on number of lines in CORE.DNC file
        open (10, file = 'CORE.DNC')
        do
          read(10,*,iostat=io)
          if (io/=0) exit
          nlines = nlines + 1
        enddo
        close (10)
        np = nlines
     end select

     ! Save atoms based on case 1, 2 or 3 (above)
     npsaved=np

     ! Assign rbuffer1 to DNCRB, if size of buffer is expicitly specified by user
     if (quick_method%isDefaultDNCRB .eqv. .false.) then
        rbuffer1 = quick_method%DNCRB
     else
        rbuffer1 = rbuffer1
     endif

     ! Assign rbuffer2 to DNCRB2, if size of buffer is expicitly specified by user
     if (quick_method%isDefaultDNCRB2 .eqv. .false.) then
        rbuffer2 = quick_method%DNCRB2
     else
        rbuffer2 = rbuffer2
     endif

     ! Output basic div-con information
     call PrtAct(iOutfile,"Now Begin Div & Con Fragment")
     ! This is the count before fragment elimination. Elimination may merge
     ! subsystems and lower it; the surviving count is reported as "Total Frag"
     ! once the core and buffer table has been rebuilt.
     write(iOutfile,'("NUMBER OF FRAG (BEFORE ELIMINATION)=",i3)') np

     ! RBuffer is not used when OWNFRAG is on.
     ! All atoms are defined by user input.

     if(quick_method%ifragbasis.lt.4) then
     write(iOutfile,'("RBuffer=",f7.2," A")') rbuffer1
     endif

     !-------------------MPI/MASTER---------------------------------------
  endif masterwork_inidivcon_readmol
  !--------------------End MPI/MASTER----------------------------------

#ifdef MPIV
  !-------------------MPI/ALL NODES------------------------------------
  if (bMPI) then
     call MPI_BCAST(np,1,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(npsaved,1,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(NNmax,1,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BARRIER(quick_comm,quick_mpi_error)
  endif
  !-------------------END MPI/ALL NODES--------------------------------
#endif

  ! CFMM extension (2026-12-19): .not.quick_method%cfmm removed here too,
  ! to match dnc_scf.f90's fermiSCF copy of this same condition (now
  ! CFMM-inclusive) -- this is the allocation-time copy (decides whether
  ! dcoverlap/invdcoverlap below get allocated at all), so leaving it
  ! stale would have been merely a missed memory optimization for CFMM,
  ! not a crash (the dense arrays would just stay allocated), but kept
  ! consistent anyway -- a module flag computed independently in two
  ! places instead of once is exactly the gating-consistency bug class
  ! already fixed once this session (GPUUseCompactODirect).
  dcLocalSkipDCOverlap = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
      .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
      .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
      .not.quick_method%sadmo .and. &
      .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
      .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

  ! cudampi+DCLOCAL segfault fix, part 2 (2026-12-19, ideas/quick_dnc_100k_audit):
  ! BuildSparseDCOverlap (Phase 6 piece 1, below) that this skip's whole
  ! point is to make safe to rely on instead of the dense array is itself
  ! #ifndef MPIV only -- under MPI it never runs, so DCOverlapOffset/
  ! Neighbor/Weight stay unallocated forever. Without this exclusion,
  ! dcLocalSkipDCOverlap still skipped the dense invDCOverlap/DCOverlap
  ! allocation under MPI too (its own condition above has no MPI
  ! exclusion), leaving every SparseInvDCOverlapLookup caller (dnc_scf.f90/
  ! dnc_uscf.f90) reading those never-allocated sparse arrays whenever
  ! quick_method%dcLocal was set -- confirmed via a symbolized ASan crash
  ! inside SparseInvDCOverlapLookup, called from FermiSCF, on an MPI rank.
  ! Keeping the dense array allocated under MPI isn't enough by itself
  ! though -- see the matching .not.bMPI added to every
  ! SparseInvDCOverlapLookup call site's own quick_method%dcLocal check,
  ! which is what actually routes those callers back to reading dense
  ! invdcoverlap under MPI instead of calling the sparse lookup at all.
#ifdef MPIV
  if (bMPI) dcLocalSkipDCOverlap = .false.
#endif

  ! Allocate Varibles

  allocate(selectC(np+2),charge(np),spin(np))
  allocate(selectN(0:np+2),selectCA(np+2),ccharge(np))
  allocate(divconmfcc(np,np))
  allocate(buffer2log(np,np))
  ! A fragment's core+buffer region can in principle include any atom in the
  ! system, so natomt is the only bound on dccore/dcbuffer1/dcbuffer2/dcsub
  ! that is guaranteed correct rather than guessed. temp2d below (also sized
  ! natomt) already assumed as much for its own copy of dcsub's contents
  ! during fragment-elimination compaction; dcsub itself just never matched.
  ! A hardcoded 500 here silently corrupted memory for any solvated system
  ! whose buffer sphere happened to hold more than 500 atoms, with no check
  ! anywhere catching it (T4 Lysozyme, 2026-10-20). Costs ~585MB total for
  ! this system's scale (np~3151, natomt=11608) -- trivial next to the node
  ! memory this run already needs.
  allocate(dccore(np,natomt))
  allocate(dcbuffer1(np,natomt))
  allocate(dcbuffer2(np,natomt))
  allocate(dcsub(np,natomt))
  allocate(dcsubn(np))
  allocate(dcsubn1(np))
  allocate(dccoren(np))
  allocate(dcbuffer1n(np))
  allocate(dcbuffer2n(np))
  ! Phase 6 memory-footprint goal (ideas/quick_dnc_100k_audit Sec 18.14-
  ! 18.16): skips this allocation once BuildSparseDCOverlap (below)
  ! covers every real consumer. A first attempt at this (2026-12-18,
  ! §18.15) broke the SCF energy for an unrelated reason: BuildOneEWeight
  ! (this file) used to read size(invDCOverlap,1) to learn natomt --
  ! undefined behavior once this array is unallocated, which silently
  ! undersized cnt/invOneEOverlap and corrupted the heap (root-caused via
  ! ASAN on Isilon/Linux, §18.16: AddressSanitizer bad-free inside
  ! electdiisdc, traced back to BuildOneEWeight's bogus natomt). Fixed by
  ! sourcing natomt from quick_molspec%natom instead -- with that fix,
  ! this allocation-skip is safe.
  if (.not. dcLocalSkipDCOverlap) then
     allocate(dcoverlap(natomt,natomt))
     allocate(invdcoverlap(natomt,natomt))
  endif
  allocate(nbasisdc(np))
  allocate(nelecdcsub(np))
  allocate(disdivmfcc(np,np))
  allocate(selectNN(np+1))
  ! dclogic is allocated later (STEP 2, once dcsubn's final per-fragment counts
  ! are known after elimination) sized exactly to the true largest fragment,
  ! not a guess -- see the ndcmax computation and allocate below. Sizing it
  ! np*natomt*natomt here instead, to match dcsub above, is exactly the 1.58TB
  ! allocation failure this was fixed to avoid (T4 Lysozyme, 2026-10-20):
  ! dclogic(itt,.,.) is squared in natomt where dcsub/dccore/etc. are only
  ! linear, so the natomt bound that is cheap for those is not cheap here.
  allocate(embedded(np,np))
  allocate(templog2(np))
  allocate(temp1d(natomt))
  allocate(temp2d(natomt,natomt))
  allocate(isurv(np))
  if (allocated(Ftmp)) deallocate(Ftmp)
  allocate(Ftmp(natomt))
  allocate(kshells(natom))
  allocate(kshellf(natom))
  ! not needed when the pair-list build screens on the DnC patterns
  if (dense_prim_tables) allocate(dcconnect(jshell,jshell))
  ! Zeroed here, next to the allocate, because both are on the all-ranks path.
  ! It used to be zeroed inside STEP 2's master-only block, which was fine
  ! while STEP 3 (its only producer) was also master-only and the result was
  ! broadcast. Now that STEP 3 runs everywhere and only SETS the connected
  ! entries to 1, a zeroing that happened on master alone would leave every
  ! other rank's unconnected entries at whatever allocate returned.
  if (allocated(dcconnect)) dcconnect = 0
  if (quick_method%mp2) allocate(nelecmp2sub(np))

  !===================================================================
  ! STEP 2. Building fragment and subsystems
  !===================================================================

  !-------------------MPI/MASTER---------------------------------------
  masterwork_inidivcon_buildsystem: if (master) then
     !--------------------End MPI/MASTER---------------------------------

     !---------------------------------------------------------------
     ! initial some varibles
     !---------------------------------------------------------------

     kshells(1)=1
     j=0

     ! kshell : show shell type for atoms
     do i=1,natom
        j=j+quick_basis%kshell(quick_molspec%iattype(i))
        kshellf(i)=j
        if(i.ne.natom)then
           kshells(i+1)=j+1
        endif
     enddo

     ! dcconnect : flag to show the connectivity of fragments.
     ! Its zeroing moved up to the allocate, which is on the all-ranks path.

     ! divconmfcc and buffer2log : flag to show appliable method
     do i=1,np
        do j=1,np
           divconmfcc(i,j)=.false.
           buffer2log(i,j)=.false.
        enddo
     enddo

     !---------------------------------------------------------------
     ! Mark Nitrogen Atoms.
     !###############################################################
     ! It can treat as residue marker in residue-based
     ! fragment method and will be dummy in atom-based fragment method
     ! j2=amount of N +1
     ! selectN indicates no. of N
     !---------------------------------------------------------------

     ! If OWNFRAG is used this section of code is skipped
     if(quick_method%ifragbasis.lt.4) then

     j2=1
     selectN(1)=1

     do i=2,natomt
        if(quick_method%ifragbasis.eq.2) then            ! Residue-based method
           ! A new fragment starts wherever the pdb residue number changes.
           !
           ! This used to test atomname(i).eq.' N  ', i.e. it cut the system at
           ! every backbone nitrogen. For a protein the two agree, since a pdb
           ! residue begins with its N and only the backbone nitrogen carries
           ! that name. But water is O,H,H and a metal ion is a single atom:
           ! neither has a nitrogen, so neither could ever start a fragment, and
           ! every solvent atom was swallowed into whichever residue preceded
           ! it. A solvated protein therefore produced one enormous subsystem
           ! holding the last residue plus the entire solvent box, while the
           ! remaining np-j2 fragments stayed empty with zero core atoms, which
           ! PrtLab then indexed as Ftmp(1) of an empty slice.
           if(class(i).ne.class(i-1))then
              j2=j2+1
              selectN(j2)=i
           endif
        else if(quick_method%ifragbasis.eq.3) then
           if(quick_molspec%iattype(i).ne.1) then     ! Atom-based method
              j2=j2+1
              selectN(j2)=i
           endif
        else
           j2=j2+1                          ! Non-H Atom based method (in test)
           selectN(j2)=i
        endif
     enddo

     ! Mark the last atom as the last N atom even it was not
     selectN(j2+1)=natomt+1

     do i=1,j2+1
        selectNN(i)=selectN(i)
     enddo

     !---------------------------------------------------------------
     ! Generate core region contents
     !---------------------------------------------------------------
     do i=1,j2
        icc=0
        do j=selectN(i),selectN(i+1)-1
           icc=icc+1
           !dccore(i,j) stands for the no. of atom for the jth atom in fragment i
           dccore(i,j-selectN(i)+1)=j
        enddo
        !dccoren(i) stands for the amount of atoms for fragment i.
        dccoren(i)=icc
     enddo

     !-----------------------------------------------------------------
     !Searching for the buffer groups.
     !#################################################################
     !Here dcbuffer(i) and dcbuffer1(i,j) stands for the amount of buffer atoms and no. of jth atoms
     !buffer1 means atom distance less than rbuffer1
     !buffer2 means atom distance less than rbuffer2 but larger than rbuffer1
     !-----------------------------------------------------------------
     do i=1,j2
        dcbuffer1n(i)=0
        dcbuffer2n(i)=0
        do ii=1,natomt
           rmin=99.0d0
           templog=.true.
           do j=selectN(i),selectN(i+1)-1
              if(ii.eq.j)then
                 templog=.false.
              endif
           enddo
           if(templog)then
              do j=selectN(i),selectN(i+1)-1
                 dis=dsqrt((coord(1,j)-coord(1,ii))**2.0d0 + &
                      (coord(2,j)-coord(2,ii))**2.0d0 + &
                      (coord(3,j)-coord(3,ii))**2.0d0)
                 rmin=min(rmin,dis)  ! the closest distant between two fragment
              enddo
              !-----------------------------------------------------------------
              ! if rmin<rbuffer1
              !-----------------------------------------------------------------
              if(rmin.le.rbuffer1)then
                 do iiii=1,j2
                    if(ii.ge.selectN(iiii).and.ii.le.(selectN(iiii+1)-1))then
                       divconmfcc(i,iiii)=.true. ! Conjucated atoms
                    endif
                 enddo
              endif

              !-----------------------------------------------------------------
              ! if rbuffer1<rmin<rbuffer2
              !-----------------------------------------------------------------
              if((rmin.le.rbuffer2).and.(rmin.gt.rbuffer1))then
                 do iiii=1,j2
                    if(ii.ge.selectN(iiii).and.ii.le.(selectN(iiii+1)-1))then
                       buffer2log(i,iiii)=.true. ! Buffered atoms
                    endif
                 enddo
              endif
           endif
        enddo
     enddo

     !-----------------------------------------------------------------
     ! generates all the buffer atoms
     !#################################################################
     ! dcbuffer1n stands for the buffer atom number for fragment i  r < rbuffer1
     ! dcbuffer1  stands for buffer atom for fragment i for         r < rbuffer1
     ! dcbuffer2n stands for the buffer atom number for fragment i  rbuffer1 < r < rbuffer2
     ! dcbuffer2  stands for buffer atom for fragment i             rbuffer1 < r < rbuffer2
     !-----------------------------------------------------------------
     do i=1,j2
        dcbuffer1n(i)=0
        dcbuffer2n(i)=0
        do ii=1,j2
           if(divconmfcc(i,ii).eqv..true.)then
              nntemp=selectN(ii+1)-1
              if(ii.eq.np)nntemp=natomt
              do jnum=selectN(ii),nntemp
                 dcbuffer1n(i)=dcbuffer1n(i)+1
                 dcbuffer1(i,dcbuffer1n(i))=jnum
              enddo
           endif
        enddo

        do ii=1,j2
           if((buffer2log(i,ii).eqv..true.).and.(divconmfcc(i,ii).eqv..false.))then
              nntemp=selectN(ii+1)-1
              if(ii.eq.np)nntemp=natomt
              do jnum=selectN(ii),nntemp
                 dcbuffer2n(i)=dcbuffer2n(i)+1
                 dcbuffer2(i,dcbuffer2n(i))=jnum
              enddo
           endif
        enddo
     enddo
    ! The assigment of core and buffer as defined above is skiped
    ! when OWNFRAG is used. Extracted from CORE.DNC and BUFFER.DNC files instead.
     else
     write(ioutfile,*) '  '
     write(iOutfile,*) 'Reading fragments from CORE.DNC and BUFFER.DNC files'
     write(ioutfile,*) '  '
    endif

    ! Read CORE.DNC and BUFFER.DNC only if OWNFRAG is used
    if(quick_method%ifragbasis.eq.4) then

    ! Assigment of core in OWNFRAG
    open (10, file = 'CORE.DNC',access="sequential", form="formatted")

    do i=1,np
     read (10, '( *(i3) )' ) incore
        dccoren(i)=0
        do j=1,ownmax
           if (incore(j).ne.0) then
           dccore(i,j)=incore(j)
           dccoren(i)=dccoren(i)+1
           endif
        enddo
     rewind (20)
    enddo
    close (10)

    ! Assigment of buffer in OWNFRAG
    open (10, file = 'BUFFER.DNC',access="sequential", form="formatted")

    do i=1,np
     read (10, '( *(i3) )' ) inbuff
        dcbuffer1n(i)=0
        do j=1,ownmax
           if (inbuff(j).ne.0) then
           dcbuffer1(i,j)=inbuff(j)
           dcbuffer1n(i)=dcbuffer1n(i)+1
           endif
        enddo
     rewind (20)
    enddo
    close (10)
    endif

     !-----------------------------------------------------------------
     ! Now combine core and buffer regions to generate subsystems
     !#################################################################
     ! dcsubn stands for subsystem atom number for fragment i
     ! dcsub  stands for subsystem atom for fragment i
     !-----------------------------------------------------------------
     do i=1,np
        dcsubn(i)=0
        do j=1,dccoren(i)
           dcsubn(i)=dcsubn(i)+1
           dcsub(i,dcsubn(i))=dccore(i,j)
        enddo

        do j=1,dcbuffer1n(i)
           dcsubn(i)=dcsubn(i)+1
           dcsub(i,dcsubn(i))=dcbuffer1(i,j)
        enddo

        dcsubn1(i)=dcsubn(i)

     ! If OWNFRAG is used this section of code is skipped
       if(quick_method%ifragbasis.lt.4) then
        do j=1,dcbuffer2n(i)
           dcsubn(i)=dcsubn(i)+1
           dcsub(i,dcsubn(i))=dcbuffer2(i,j)
        enddo
       endif
     enddo

     !-----------------------------------------------------------------
     ! Now we are going to make an important step, which we called elimination.
     ! bEliminate is the flag to indicate if it will be taken.
     ! We will eliminate some embedded subsystem to save calculation cost and avoid
     ! double calculation.
     !-----------------------------------------------------------------

     ! Dump the subsystems as they stand before any elimination. Written
     ! unconditionally of bEliminate so the pre file always reflects the true
     ! starting partition; with BEOFF it simply matches the post file.
     if (quick_method%fragxyz) call write_frag_xyz(iFragPreFile,fragPreFileName,coord,natomt,.false.)

     divcon_elimination: if (bEliminate) then


        !-----------------------------------------------------------------
        ! Before that we output core and buffer infos before elimiantion
        !-----------------------------------------------------------------
        write(iOutfile,'("============================================================")')
        write(iOutfile,'("The Core and Buffer Atoms before elimination")')
        write(iOutfile,'("============================================================")')
        write(iOutfile,'("Frag",7x,"CoreAtom",5x,"CoreTot",5x,"BufAtom",7x,"BufTot",2x,"SubTot")')

        do i=1,np
           write(iOutfile,'(1x,i4)',advance="no") i
           Ftmp(1:dccoren(i))=dccore(i,1:dccoren(i))
           call PrtLab(linetmp,dccoren(i),Ftmp)
           call EffChar(linetmp,1,20,k1,k2)
           write(iOutfile,'(2x,a)',advance="no") linetmp(k1:k1+15)
           write(iOutfile,'(i4)',advance="no") dccoren(i)
           Ftmp(1:dcbuffer1n(i))=dcbuffer1(i,1:dcbuffer1n(i))
           call PrtLab(linetmp,dcbuffer1n(i),Ftmp)
           call EffChar(linetmp,1,20,k1,k2)
           write(iOutfile,'(7x,a)',advance="no") linetmp(k1:k1+15)
           write(iOutfile,'(i4,5x,i4,5x)') dcbuffer1n(i),dcsubn(i)
        enddo
        write(iOutfile,'("-----------------------------------------------------------")')
        write(iOutfile,'("Total Frag=",i4)') np
        write(iOutfile,'("===========================================================")')


        !-----------------------------------------------------------------
        ! First, let's search the embedded subsystems
        !-----------------------------------------------------------------
        do i=1,np
           do j=1,np
              Embedded(i,j)=.true.
              if (i.eq.j) cycle
              do jj=1,dcsubn1(i)
                 if ((Any(dcsub(j,1:dcsubn1(j)).eq.dcsub(i,jj))).eqv..false.) then
                    Embedded(i,j)=.false.
                 endif
              enddo
           enddo
        enddo

        !-----------------------------------------------------------------
        ! then begin to move them
        !
        ! A merge target must still be alive. Without that check the tie-break
        ! below picks j=i-1 when all subsystems are the same size, which builds
        ! a chain (2->1, 3->2, 4->3, ...) instead of collapsing everything onto
        ! one root. Each link resurrects a subsystem whose core was just zeroed,
        ! so dccoren and dcsubn end up with different surviving index sets and
        ! cores are silently lost. Seen with ATOMBASIS, where every core is a
        ! single atom and every subsystem is therefore identical.
        !-----------------------------------------------------------------
        do i=1,np
           ! if the embedded number equals 2, then there will be an possibility that two subsystems are
           ! entirely same. In that case just remove any one.
           if (count(embedded(i,1:np).eqv..true.).eq.2) then
              do j=1,np
                 if (i==j) cycle ! don't consider itself
                 if (dcsubn(j)==0) cycle ! target already merged away, would resurrect it
                 if ((dcsubn1(j)==dcsubn1(i)).and.(j>i)) cycle ! elimiate the subsystem with smaller serier no.
                 if (embedded(i,j)) then
                    ! Move process
                    dcsubn(i)=0
                    dccore(j,dccoren(j)+1:dccoren(j)+dccoren(i))=dccore(i,1:dccoren(i))
                    dccoren(j)=dccoren(j)+dccoren(i)
                    dccoren(i)=0
                    write(iOutfile,*) "move the subsystem ",i," into ",j
                 endif
              enddo
           endif
           ! if the embedded number larger than 3, just try to combine small embedding subsystem
           ! into largest embedded one
           if (count(embedded(i,1:np).eqv..true.)>2) then
              jj=i
              do j=1,np
                 if (i==j) cycle
                 if (dcsubn(j)==0) cycle ! target already merged away, would resurrect it
                 if ((dcsubn1(j)==dcsubn1(i)).and.(j>i)) cycle
                 if(embedded(i,j)) then
                    if (dcsubn1(j)>=dcsubn1(jj)) jj=j ! pick up the largest embedded subsystem
                 endif
              enddo
              if (jj.ne.i) then
                 ! Move process
                 dcsubn(i)=0
                 dccore(jj,dccoren(jj)+1:dccoren(jj)+dccoren(i))=dccore(i,1:dccoren(i))
                 dccoren(jj)=dccoren(jj)+dccoren(i)
                 dccoren(i)=0
                 write(iOutfile,*) "move the subsystem ",i," into ",jj
              endif
           endif
        enddo
        call flush(iOutfile)

        !-----------------------------------------------------------------!
        ! Now rebuild and rearrange core and subsystems
        !
        ! dccore and dcsub are compacted onto the SAME surviving index set.
        ! Counting dccoren and dcsubn separately lets the two disagree, and the
        ! fragment count taken from one of them then silently discards the cores
        ! held by the other.
        !-----------------------------------------------------------------

        nsurv=0 ! fragment number after elimination
        do i=1,np
           if(dcsubn(i).ne.0) then
              nsurv=nsurv+1
              isurv(nsurv)=i
           endif
        enddo

        ! store new dccore and dccoren
        do i=1,nsurv
           temp1d(i)=dccoren(isurv(i))
           temp2d(i,1:dccoren(isurv(i)))=dccore(isurv(i),1:dccoren(isurv(i)))
        enddo

        ! format dccore and dccoren
        do i=1,np
           dccoren(i)=0
           do j=1,natomt
              dccore(i,j)=0
           enddo
        enddo

        ! pass value to new dccoren and dccore
        do i=1,nsurv
           dccoren(i)=temp1d(i)
           do j=1,dccoren(i)
              dccore(i,j)=temp2d(i,j)
           enddo
        enddo

        ! doesn't have much meaning, but just reorder the dccore
        do i=1,nsurv
           do j=1,dccoren(i)
              temp1d(j)=dccore(i,j)
           enddo
           call iOrder(dccoren(i),temp1d)
           do j=1,dccoren(i)
              dccore(i,j)=temp1d(j)
           enddo
        enddo

        ! we finish dccore, now we will work on dcsub
        do i=1,nsurv
           temp1d(i)=dcsubn(isurv(i))
           temp2d(i,1:dcsubn(isurv(i)))=dcsub(isurv(i),1:dcsubn(isurv(i)))
        enddo

        ! format dcsub and dcsubn
        do i=1,np
           dcsubn(i)=0
           do j=1,natomt
              dcsub(i,j)=0
           enddo
        enddo

        ! pass value to dcsub and dcsubn
        do i=1,nsurv
           dcsubn(i)=temp1d(i)
           do j=1,dcsubn(i)
              dcsub(i,j)=temp2d(i,j)
           enddo
        enddo

        do i=1,nsurv
           do j=1,dcsubn(i)
              temp1d(j)=dcsub(i,j)
           enddo
           call iOrder(dcsubn(i),temp1d)
           do j=1,dcsubn(i)
              dcsub(i,j)=temp1d(j)
           enddo
        enddo

        ! finally it's time to rebuild buffers
        np=nsurv ! get new fragment number

        !-----------------------------------------------------------------!
        ! The surviving cores must still tile the molecule: every atom in
        ! exactly one core. If they do not, the density assembled in fermiSCF
        ! cannot hold the right number of electrons, and the failure would only
        ! surface much later as a diverged Fermi level search.
        !-----------------------------------------------------------------
        tempinteger=0
        do i=1,np
           tempinteger=tempinteger+dccoren(i)
        enddo
        if (tempinteger.ne.natomt) then
           write(iOutfile,'("Core atoms after elimination =",i6,", expected",i6)') tempinteger,natomt
           call PrtErr(iOutFile,'Divide and conquer fragment elimination lost atoms: the &
                 &surviving cores do not cover the molecule.')
           call quick_exit(iOutFile,1)
        endif

        !-----------------------------------------------------------------!
        ! Elimination can merge every subsystem into one. That is a correct
        ! result, not an error, but the run is then a full SCF carrying the
        ! divide and conquer overhead, so say so plainly rather than let the
        ! user read "DIV & CON" in the header and assume otherwise.
        !-----------------------------------------------------------------
        if (np.eq.1) then
           call PrtWrn(iOutFile,'Fragment elimination merged every subsystem into one.')
           write(iOutfile,'("|          This calculation is effectively UNFRAGMENTED: the single")')
           write(iOutfile,'("|          subsystem spans the whole molecule, so the result should")')
           write(iOutfile,'("|          match a plain SCF and none of the expected divide and")')
           write(iOutfile,'("|          conquer savings are delivered.")')
           write(iOutfile,'("|")')
           write(iOutfile,'("|          This happens when the buffer radius reaches every atom,")')
           write(iOutfile,'("|          which is common for small molecules. It is useful for")')
           write(iOutfile,'("|          checking divide and conquer against a full SCF. To")')
           write(iOutfile,'("|          fragment for real, reduce the buffer with the DNCRB")')
           write(iOutfile,'("|          keyword or choose a coarser fragmentation.")')
           write(iOutfile,'(a)')
           call flush(iOutfile)
        endif
        do i=1,np
           dcbuffer1n(i)=dcsubn(i)-dccoren(i) ! nbuffer=nsub-ndccore
           tempinteger=0
           do j=1,dcsubn(i)
              if(Any(dccore(i,1:dccoren(i)).eq.dcsub(i,j))) cycle ! that atom belongs to core, so cycle
              tempinteger=tempinteger+1
              dcbuffer1(i,tempinteger)=dcsub(i,j)
           enddo
        enddo

     endif divcon_elimination

     !-----------------------------------------------------------------!
     ! Now we finish the elimination step, and calculate elec number and basis set number of frags
     !-----------------------------------------------------------------!
     do i=1,np
        nbasisdc(i)=0
        nelecdcsub(i)=0
        do j=1,dcsubn(i)
           nbasisdc(i)=nbasisdc(i)+quick_basis%last_basis_function(dcsub(i,j))-quick_basis%first_basis_function(dcsub(i,j))+1
           nelecdcsub(i)=nelecdcsub(i)+quick_molspec%iattype(dcsub(i,j))
        enddo
     enddo

     ! Max basis no. of subsystmes
     NNmax=0
     do i=1,np
        NNmax=max(NNmax,nbasisdc(i))
     enddo
    ! Max atoms in any one fragment's dcsub, now that elimination has settled
     ! and dcsubn holds its final values -- sizes dclogic (below) to exactly
     ! what the largest surviving fragment needs instead of guessing a cap.
     ndcmax=0
     do i=1,np
        ndcmax=max(ndcmax,dcsubn(i))
     enddo

     !-----------------------------------------------------------------!
     ! Finally, Time to output them
     !-----------------------------------------------------------------!

     write(iOutfile,'("============================================================")')
     write(iOutfile,'("The Core and Buffer Atoms")')
     write(iOutfile,'("============================================================")')
     write(iOutfile,'("Frag",7x,"CoreAtom",5x,"CoreTot",5x,"BufAtom",7x,"BufTot",5x,"SubAtom",5x,"SubTot",4x,"Elec",4x,"NBasis")')
     do i=1,np
        write(iOutfile,'(1x,i4)',advance="no") i
        Ftmp(1:dccoren(i))=dccore(i,1:dccoren(i))
        call PrtLab(linetmp,dccoren(i),Ftmp)
        call EffChar(linetmp,1,20,k1,k2)
        write(iOutfile,'(2x,a)',advance="no") linetmp(k1:k1+15)
        write(iOutfile,'(i4)',advance="no") dccoren(i)
        Ftmp(1:dcbuffer1n(i))=dcbuffer1(i,1:dcbuffer1n(i))
        call PrtLab(linetmp,dcbuffer1n(i),Ftmp)
        call EffChar(linetmp,1,20,k1,k2)
        write(iOutfile,'(7x,a)',advance="no") linetmp(k1:k1+15)
        write(iOutfile,'(i4)',advance="no") dcbuffer1n(i)
        Ftmp(1:dcsubn(i))=dcsub(i,1:dcsubn(i))
        call PrtLab(linetmp,dcsubn(i),Ftmp)
        call EffChar(linetmp,1,20,k1,k2)
        write(iOutfile,'(7x,a)',advance="no") linetmp(k1:k1+15)
        write(iOutfile,'(i4,2x,i4,2x,i4)') dcsubn(i),nelecdcsub(i),nbasisdc(i)
        call flush(iOutfile)
     enddo

     write(iOutfile,'("-----------------------------------------------------------")')
     write(iOutfile,'("Total Frag=",i4)') np
     write(iOutfile,'("NBasis Max=",i4)') NNmax
     write(iOutfile,'("===========================================================")')

     ! Dump the surviving subsystems. Electron and basis counts exist by now,
     ! so these frames carry more metadata than the pre-elimination ones.
     if (quick_method%fragxyz) call write_frag_xyz(iFragPostFile,fragPostFileName,coord,natomt,.true.)

     !-------------------MPI/MASTER---------------------------------------
  endif masterwork_inidivcon_buildsystem
  !--------------------End MPI/MASTER----------------------------------

#ifdef MPIV
  !-------------------MPI/ALL NODES------------------------------------
  ! The fragment description, moved here from STEP 4's mpi_setup_inidivcon.
  !
  ! These are STEP 2's outputs and STEP 3's inputs. Distributing them here
  ! rather than after STEP 3 lets STEP 3 run on every rank, which is what
  ! removes its three outputs -- dcoverlap, invdcoverlap and dcconnect -- from
  ! the wire entirely. That is the cheaper direction by a wide margin, because
  ! those three are the quadratic ones:
  !
  !   sent now (STEP 2's outputs)  : 16*np*natomt + 26*np + 8*natom  bytes
  !   no longer sent (STEP 3's)    : 12*natomt^2 + 4*jshell^2        bytes
  !
  ! At the scale the DnC comments already quote for this code (np~3151,
  ! natomt=11608) the second line is ~1.6 GB of dcoverlap/invdcoverlap alone,
  ! against ~585 MB for the first -- and the first was being sent anyway, just
  ! later. Nothing new goes on the wire here; something large stops going.
  ! Recomputing STEP 3 on every rank is pure local integer/divide work over
  ! the same arrays, once per job.
  if (bMPI) then
     call MPI_BCAST(np,1,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(NNmax,1,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(ndcmax,1,mpi_integer,0,quick_comm,quick_mpi_error)

     ! Shell ranges per atom (STEP 2 builds them from quick_basis).
     call MPI_BCAST(kshells,natom,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(kshellf,natom,mpi_integer,0,quick_comm,quick_mpi_error)

     ! Core/buffer/subsystem atom lists. Sized (np,natomt) with the
     ! PRE-elimination np, which is what npsaved holds -- np itself has since
     ! been reduced by elimination, so it must not be used for these counts.
     call MPI_BCAST(dccore,npsaved*natomt,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(dcbuffer1,npsaved*natomt,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(dcbuffer2,npsaved*natomt,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(dcsub,npsaved*natomt,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(dccoren,npsaved,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(dcbuffer1n,npsaved,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(dcbuffer2n,npsaved,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(dcsubn,npsaved,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(nbasisdc,npsaved,mpi_integer,0,quick_comm,quick_mpi_error)
     call MPI_BCAST(nelecdcsub,npsaved,mpi_integer,0,quick_comm,quick_mpi_error)

     call MPI_BARRIER(quick_comm,quick_mpi_error)
  endif
  !-------------------END MPI/ALL NODES--------------------------------
#endif

  !===================================================================
  ! STEP 3. Set varibles since we know everything about fragment
  !===================================================================

  !-------------------MPI/ALL NODES------------------------------------
  ! Runs on EVERY rank now, not just master. Every input it reads was
  ! broadcast immediately above, and its three outputs -- dcoverlap,
  ! invdcoverlap and dcconnect -- are each quadratic (natomt^2, natomt^2,
  ! jshell^2), so recomputing them locally is far cheaper than sending them.
  ! The work is a handful of integer passes plus one divide per atom pair.
  !
  ! The if(master) that used to be here was also why dcoverlap/invdcoverlap/
  ! dcconnect had to be on the wire at all; STEP 4 no longer carries them.
     !--------------------End MPI/ALL NODES-------------------------------

     !-----------------------------------------------------------------
     ! Fisrt, is overlap. Notice, it's not overlap integral
     !
     if (.not. dcLocalSkipDCOverlap) then
     do i=1,natomt
        do j=1,natomt
           dcoverlap(i,j)=0
        enddo
     enddo

     do i=1,np
        do j=1,dccoren(i)
           itemp=dccore(i,j)
           do j2=1,dccoren(i)
              jtemp=dccore(i,j2)
              dcoverlap(itemp,jtemp)=dcoverlap(itemp,jtemp)+1
           enddo
           do j2=1,dcbuffer1n(i)
              jtemp=dcbuffer1(i,j2)
              dcoverlap(itemp,jtemp)=dcoverlap(itemp,jtemp)+1
              dcoverlap(jtemp,itemp)=dcoverlap(jtemp,itemp)+1
           enddo
        enddo
     enddo

     ! to handle an error which is overlap(i,j) not equals to overlap (j,i)
     do i=1,natomt
        do j=1,natomt
           ! master only: every rank now computes the same dcoverlap, so an
           ! unguarded print would repeat this line once per rank.
           if(dcoverlap(i,j).ne.dcoverlap(j,i).and.master)then
              print*,'error',dcoverlap(i,j),i,j
           endif
        enddo
     enddo

     ! But foundmantally, we need 1/overlap, that is invdcoverlap
     do i=1,natomt
        do j=1,natomt
           if(dcoverlap(i,j).le.0.01d0)then
              invdcoverlap(i,j)=0.0d0
           else
              invdcoverlap(i,j)=1.0d0/real(dcoverlap(i,j))
           endif
        enddo
     enddo
     endif

     ! try to block and find connection matrix
     do itt=1,np
        do jtt=1,dcsubn(itt)
           Iblockatom=dcsub(itt,jtt)
           do jtt2=1,dcsubn(itt)
              Jblockatom=dcsub(itt,jtt2)
              if (allocated(dcconnect)) then
                 do itemp=kshells(Iblockatom),kshellf(Iblockatom)
                    do jtemp=kshells(Jblockatom),kshellf(Jblockatom)
                       dcconnect(itemp,jtemp)=1
                       dcconnect(jtemp,itemp)=1
                    enddo
                 enddo
              endif
           enddo
        enddo
     enddo

     ! Phase 6 piece 1 (ideas/quick_dnc_100k_audit §18.12): sparse
     ! DCOverlap/invDCOverlap construction, built alongside the dense
     ! array just completed above -- diagnostic-validated against it
     ! before anything consumes it. Gated behind quick_method%dcLocal
     ! alone (2026-12-18: DCLOCAL and DCLOCALFOCK consolidated to a single
     ! keyword for every gate added this session -- DCLOCALFOCK's own
     ! pre-existing, narrower CheckLocalFockStage1/2 gate in
     ! dnc_scf_operator.f90 is untouched, a separate decision), never
     ! inherited from the broader DnC+DENSDIIS capability check,
     ! serial/non-MPI only for now, matching Phase 6 Stage 1's own scope
     ! (this whole Step 3 now runs on every rank under MPI, not just
     ! master, per upstream's restructuring just above -- our own call
     ! stays #ifndef MPIV regardless, so no master guard is needed here
     ! either way).
#ifndef MPIV
     if (quick_method%dcLocal) then
        call BuildSparseDCOverlap(natomt)
        if (.not. dcLocalSkipDCOverlap) call CheckSparseDCOverlapStage1(natomt)
     endif
#endif

     !-------------------END MPI/ALL NODES--------------------------------

  !===================================================================
  ! STEP 4. broadcast all the info and variables to other nodes
  !===================================================================

#ifdef MPIV
  allocate(mpi_dc_fragn(0:quick_comm_size-1))       ! frag no. a node has
  allocate(mpi_dc_frag(0:quick_comm_size-1,np)) ! frag a node has
  allocate(mpi_dc_nbasis(0:quick_comm_size-1))  ! total basis set a node has

  ! make it compatible for non-mpi calculation
  mpi_dc_fragn(0)=np
  do i=1,np
     mpi_dc_frag(0,i)=i
  enddo

  !-------------------MPI/ALL NODES------------------------------------
  if (bMPI) then
     call mpi_setup_inidivcon(natomt)
     call MPI_BARRIER(quick_comm,quick_mpi_error)
  endif
  !-------------------END MPI/ALL NODES--------------------------------
#endif

   nfrags = np
#ifdef MPIV
   if (bMPI) then
      nfrags = mpi_dc_fragn(quick_comm_rank)
   endif
#endif
   allocate(Odcsub(NNmax,NNmax,nfrags))
   allocate(codcsub(NNmax,NNmax,nfrags))
   allocate(codcsubtran(NNmax,NNmax,nfrags))
   allocate(Pdcsub(NNmax,NNmax,nfrags))
   allocate(Pdcsubtran(NNmax,NNmax,nfrags))
   allocate(PdcsubOld(NNmax,NNmax,nfrags))
   allocate(Xdcsub(NNmax,NNmax,nfrags))
   allocate(Smatrixdcsub(NNmax,NNmax,nfrags))
   allocate(evaldcsub(NNmax,nfrags))
   allocate(Onedcsub(NNmax,NNmax,nfrags))
   allocate(dclogic(ndcmax,ndcmax,nfrags))

   dclogic(:,:,:)=0

   do ifrag=1,nfrags
      itt = ifrag
#ifdef MPIV
      if (bMPI) then
         itt = mpi_dc_frag(quick_comm_rank, ifrag)
      endif
#endif
      do jtt=1,dcsubn(itt)
         Iblockatom=dcsub(itt,jtt)
         do jtt2=1,dcsubn(itt)
            Jblockatom=dcsub(itt,jtt2)
            do m1=1,dcbuffer1n(itt)
               m10=dcbuffer1(itt,m1)
               do m2=1,dcbuffer1n(itt)
                  m20=dcbuffer1(itt,m2)
                  if(Iblockatom.eq.m10.and.Jblockatom.eq.m20)then
                     dclogic(jtt,jtt2,ifrag)=1
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo


   ! Zero the per-fragment density. The plain path overwrites every element it
   ! ever reads before reading it, so this changes nothing there. Under
   ! DNCCAPOP it matters: the first operator build runs before the first Fermi
   ! search, and it reads the cap block of PDCSub for the cap rows and columns
   ! of its density. Without this that first read is of uninitialised memory.
   !
   ! Has to be here, not at upstream's original spot further up: these two are
   ! only allocated on the line above now.
   Pdcsub = 0.0d0
   Pdcsubtran = 0.0d0
   PdcsubOld = 0.0d0
   PDCSubValid = .false.

   ! The beta set has to be distributed on the same footing as the alpha set.
   ! Leaving it global while the alpha arrays are local would mean uelectdiisdc
   ! indexing one half of its own loop with the local position and the other
   ! half with the global subsystem number -- and whichever half kept the
   ! global index would only ever have 1/nranks of its fragments filled.
   if (quick_method%unrst) then
      allocate(evalbdcsub(NNmax,nfrags))
      allocate(Obdcsub(NNmax,NNmax,nfrags))
      allocate(Pbdcsub(NNmax,NNmax,nfrags))
      allocate(Pbdcsubtran(NNmax,NNmax,nfrags))
      allocate(cobdcsub(NNmax,NNmax,nfrags))
      allocate(cobdcsubtran(NNmax,NNmax,nfrags))
   endif

#ifdef MPIV
   ! These arrays are now indexed 1..nfrags, i.e. by this rank's position in
   ! mpi_dc_frag, not by the global subsystem number. Two consumers were never
   ! converted and still walk them with "do itt = 1, np":
   !
   !   calmp2divcon.f90:71,394-419   COdcsub(:,:,itt), eValDCSub(:,itt)
   !
   ! With nfrags < np that reads and writes past the end of the allocation.
   ! Fortran does not check, so the symptom is corrupted memory or a quietly
   ! wrong energy rather than a crash -- which is exactly the failure mode
   ! worth refusing up front. Stop here instead, with the reason named.
   !
   ! The condition is rank-local, and the rank that trips it is usually NOT
   ! master: with np=1 on two ranks, rank 0 holds 1 of 1 and rank 1 holds 0 of
   ! 1, so only rank 1 qualifies. Writing the diagnostic there sends it
   ! nowhere useful -- iOutFile is never opened on a non-master rank, so
   ! Fortran diverts the whole message to a stray "fort.2021" in the run
   ! directory while the real .out file ends in "Normal Termination" and the
   ! user sees only a bare MPI_ABORT with no reason given.
   !
   ! So agree on the condition across the communicator first, then let master
   ! -- the only rank whose iOutFile is a real file -- do the writing, and
   ! have every rank leave together.
   idcdist_bad = 0
   if (nfrags .lt. np) idcdist_bad = 1
   nfrags_min = nfrags
   if (bMPI) then
      call MPI_ALLREDUCE(MPI_IN_PLACE, idcdist_bad, 1, mpi_integer, MPI_MAX, &
                         quick_comm, quick_mpi_error)
      call MPI_ALLREDUCE(MPI_IN_PLACE, nfrags_min, 1, mpi_integer, MPI_MIN, &
                         quick_comm, quick_mpi_error)
   endif

   if (bMPI .and. idcdist_bad .eq. 1 .and. (quick_method%MP2 .or. &
       quick_method%DCMP2only)) then
      if (master) then
         if (quick_method%MP2 .or. quick_method%DCMP2only) then
            call PrtErr(iOutFile,'DC-MP2 is not supported with distributed divide and conquer under MPI.')
            write(iOutfile,'("          calmp2divcon reads COdcsub and eValDCSub for every subsystem,")')
            write(iOutfile,'("          but this rank only holds ",i6," of ",i6,".")') nfrags, np
            write(iOutfile,'("          Run DC-MP2 on a single MPI rank, or gather those two arrays")')
            write(iOutfile,'("          before calmp2divcon and distribute its own subsystem loop.")')
            call quick_exit(iOutFile,1)
         endif
      endif
      ! Hold every rank until master's message is on disk. quick_exit calls
      ! mpi_abort, which would otherwise be free to tear master down in the
      ! middle of writing it.
      call MPI_BARRIER(quick_comm, quick_mpi_error)
      call quick_exit(iOutFile,1)
   endif
#endif

  if (master) then
     call PrtAct(iOutfile,"Now End Div & Con Fragment")
  endif

  ! Deallocate some varibles
  if (allocated(templog2)) deallocate(templog2)
  if (allocated(divconmfcc)) deallocate(divconmfcc)
  if (allocated(buffer2log)) deallocate(buffer2log)
  if (allocated(embedded)) deallocate(embedded)
  if (allocated(temp1d)) deallocate(temp1d)
  if (allocated(temp2d)) deallocate(temp2d)
  if (allocated(isurv)) deallocate(isurv)
  if (allocated(Ftmp)) deallocate(Ftmp)

  ! dcsub/dcsubn/np are now consistent on every rank (STEP 4's broadcast
  ! above), so every rank can build this lookup locally -- cheap integer
  ! bookkeeping, no new communication needed. Gated exactly like the
  ! fullX skip (quick_overlap_module.f90) it exists to support: this
  ! lookup is currently unused by anything outside the single-point
  ! DnC+DENSDIIS energy path that rewrite targets, so building it outside
  ! that scope would just be dead work on every other DnC job (DC-MP2,
  ! gradient, optimization, frequency, plain DIIS).
  !
  ! DFT is excluded as well, and that exclusion is load-bearing rather than
  ! an efficiency choice: gpu_get_cshell_xc_ (gpu_get2e_getxc_drivers.h)
  ! downloads, symmetrizes and DownloadSums gpu->gpu_calculated->o with no
  ! use_compact_o guard anywhere in it, so the XC driver would dereference
  ! the dense O buffer that compact mode never allocates. Gating here rather
  ! than in gpu_upload_fragmap_ because quick_method%DFT is unambiguous at
  ! this point, whereas gpu_sim.method depends on gpu_upload_method having
  ! run first. Lift this once the XC driver learns the compact layout.
  if (quick_method%DivCon .and. quick_method%densdiis .and. &
      .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
      .not.quick_method%grad .and. .not.quick_method%opt .and. &
      .not.quick_method%freq .and. .not.quick_method%DFT) then
     call BuildBasisFragMap
     if (master) then
        write(iOutfile,'(a)')
        write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: BuildBasisFragMap built")')
        write(iOutfile,'("   nbasis=",i0,"  np(fragments)=",i0,"  BasisFragMaxOverlap=",i0)') &
           nbasis, np, BasisFragMaxOverlap
        write(iOutfile,'("   BasisFragList+BasisFragLocalIdx storage: ~",f10.3," GB &
           &(2 x nbasis x BasisFragMaxOverlap x 4-byte int)")') &
           2.0d0*dble(nbasis)*dble(BasisFragMaxOverlap)*4.0d0/1024.0d0**3
        write(iOutfile,'("   per-fragment O/P compact-block equivalent (sum nbasisdc(itt)^2): ~", &
           &f10.3," GB each, vs dense (nbasis,nbasis): ~",f10.3," GB each")') &
           sum(dble(nBasisDC(1:np))**2)*8.0d0/1024.0d0**3, &
           dble(nbasis)*dble(nbasis)*8.0d0/1024.0d0**3
        call flush(iOutfile)
     endif

     ! Upload the fragment map to GPU so the 2e-integral kernel can write O
     ! into a compact per-fragment-block buffer instead of a dense
     ! (nbasis,nbasis) one -- see 9.14 / FOCK_ATOMIC_ADD_O. Only for GPU
     ! builds; gated identically to BuildBasisFragMap above. P/dense is NOT
     ! compacted (Coulomb terms read cross-fragment density pairs), so this
     ! only shrinks O's GPU footprint, not P's.
#if defined CUDA || defined CUDA_MPIV || defined HIP || defined HIP_MPIV
     if (quick_method%bGPU) then
        if (allocated(GPUFragOffset)) deallocate(GPUFragOffset)
        allocate(GPUFragOffset(0:np))
        GPUFragOffset(0) = 0
        do itt_gpu_upload = 1, np
           GPUFragOffset(itt_gpu_upload) = GPUFragOffset(itt_gpu_upload-1) + &
              nBasisDC(itt_gpu_upload)*nBasisDC(itt_gpu_upload)
        enddo
        if (master) then
           write(iOutfile,'("   compact O GPU buffer actually allocated: ~",f10.3,&
              &" GB (",i0," elements)")') &
              dble(GPUFragOffset(np))*8.0d0/1024.0d0**3, GPUFragOffset(np)
           call flush(iOutfile)
        endif
        call gpu_upload_fragmap(nbasis, np, BasisFragMaxOverlap, BasisFragCount, &
           BasisFragList, BasisFragLocalIdx, GPUFragOffset, nBasisDC)

        if (master) then
           write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: gpu_upload_fragmap returned")')
           call flush(iOutfile)
        endif

        ! gpu_upload_fragmap_ can force compact-O off on a build it doesn't
        ! support (legacy fixed-point atomics or open-shell -- see gpu.cu).
        ! Read the actual outcome back once here so dnc_scf_operator.f90
        ! knows whether to gather from the compact buffer each iteration or
        ! rely on the ordinary dense-O path.
        call gpu_get_use_compact_o(GPUUseCompactO)

        if (master) then
           write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: gpu_get_use_compact_o &
              &returned, GPUUseCompactO=",l1)') GPUUseCompactO
           call flush(iOutfile)
        endif

        if (GPUUseCompactO) then
           if (allocated(GPUCompactOBuf)) deallocate(GPUCompactOBuf)
           allocate(GPUCompactOBuf(GPUFragOffset(np)))
           if (master) then
              write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: GPUCompactOBuf allocated, &
                 &",i0," elements")') GPUFragOffset(np)
              call flush(iOutfile)
           endif

           ! Persistent compact carry-forward of the 2e term (see its own
           ! declaration comment, quick_divcon_module.f90). Re-allocated
           ! alongside GPUCompactOBuf every time the geometry changes;
           ! the very first SCF cycle on a fresh geometry is always
           ! .not.deltaO, which SETs (not ADDs) this buffer in
           ! dnc_scf_operator.f90, so leaving it uninitialized here is
           ! safe.
           if (allocated(GPUCompactOSaveBuf)) deallocate(GPUCompactOSaveBuf)
           allocate(GPUCompactOSaveBuf(GPUFragOffset(np)))

           ! CFMM Option A extension (2026-12-19): same size/layout, same
           ! allocate-alongside-GPUCompactOSaveBuf pattern. Only written
           ! to on a cycle that actually has cfmm_prod active (dnc_cfmm_far,
           ! dnc_scf_operator.f90); harmless to allocate unconditionally
           ! here regardless of whether CFMM ends up on for this run.
           if (allocated(GPUCFMMFarCompactBuf)) deallocate(GPUCFMMFarCompactBuf)
           allocate(GPUCFMMFarCompactBuf(GPUFragOffset(np)))

           ! Phase 6 kernel-read cutover ("compactDense", ideas/quick_dnc_
           ! 100k_audit §18.12/§18.17): upload the sparse invDCOverlap CSR
           ! (DCOverlapOffset/Neighbor/Weight, piece 1) + the buffer1-
           ! exclusion flags (BasisFragBuffer1, Stage 1) so the 2e-integral
           ! kernel can read density values via FOCK_COMPACT_READ_DENSE
           ! instead of a dense devSim.dense array -- see gpu_get2e_subs.h.
           ! Strictly gated behind quick_method%dcLocal: without that
           ! keyword this block never runs, GPUUseCompactDense stays at its
           ! module default of .false., and the kernel macro always falls
           ! back to the original, unconditional dense read -- zero
           ! behavior change for every job that doesn't ask for this.
           ! Serial/non-MPI only for now, matching BuildSparseDCOverlap's
           ! own #ifndef MPIV scope (the sparse CSR this reuses is only
           ! ever built there); restricted to closed-shell (not UNRST),
           ! matching gpu_upload_compact_dense_map_'s own OSHELL guard.
#ifndef MPIV
           if (quick_method%dcLocal .and. .not.quick_method%cfmm .and. &
               .not.quick_method%sadmo .and. &
               .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
               .not.quick_method%unrst .and. .not.quick_method%dipole .and. &
               .not.quick_method%writeqmdata) then
              call gpu_upload_compact_dense_map(natomt, size(DCOverlapNeighbor), &
                 DCOverlapOffset, DCOverlapNeighbor, DCOverlapWeight, BasisFragBuffer1)
              call gpu_get_use_compact_dense(GPUUseCompactDense)

              if (master) then
                 write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: gpu_get_use_compact_dense &
                    &returned, GPUUseCompactDense=",l1)') GPUUseCompactDense
                 call flush(iOutfile)
              endif

              if (GPUUseCompactDense) then
                 if (allocated(GPUCompactDenseBuf)) deallocate(GPUCompactDenseBuf)
                 allocate(GPUCompactDenseBuf(GPUFragOffset(np)))
                 if (master) then
                    write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: GPUCompactDenseBuf &
                       &allocated, ",i0," elements")') GPUFragOffset(np)
                    call flush(iOutfile)
                 endif

                 ! Phase 6 (§18.17 follow-up fix): PDCSub's own DENSDIIS
                 ! history, same shape as PDCSub plus a maxdiisscf slot
                 ! dimension, mirroring alloperator(nbasis,nbasis,
                 ! maxdiisscf) one-for-one but per fragment block -- see
                 ! PDCSubHistory's declaration comment, quick_divcon_
                 ! module.f90, and dnc_scf.f90's DENSDIIS block for where
                 ! it gets filled/combined. Allocated only when
                 ! GPUUseCompactDense actually ends up true, like
                 ! GPUCompactDenseBuf above -- this is exactly the
                 ! fragment-local, bounded-size array the memory concern
                 ! that motivated compactDense in the first place rules
                 ! out keeping around unconditionally.
                 if (allocated(PDCSubHistory)) deallocate(PDCSubHistory)
                 allocate(PDCSubHistory(NNmax,NNmax,nfrags,quick_method%maxdiisscf))
                 PDCSubHistory = 0.0d0
              endif
           endif
#endif
        else if (master) then
           write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: compact-O not supported &
              &on this GPU build (legacy atomics and/or open-shell); falling back to dense O")')
           call flush(iOutfile)
        endif
     endif
#endif
  endif

  !===================================================================
  ! End of inidivcon
  !===================================================================
  return
end subroutine inidivcon

!*******************************************************
! Onedivided
!-------------------------------------------------------
! To get O matrix from D&C
!

! DCLOCAL phase 3 (oneElecO) (ideas/quick_dnc_100k_audit): builds
! invOneEOverlap (quick_divcon_module.f90), the weight the %o reseed
! scatter (quick_oei_module.f90's get1e) needs to exactly reconstruct a
! value that is identical across every covering fragment -- see that
! array's declaration comment for why invDCOverlap is the wrong weight
! for this. Counts, for every (Iblockatom,Jblockatom) pair, how many
! (jtt,jtt2,itt) triples have DCLogic(jtt,jtt2,itt)==0 -- exactly the set
! the reseed scatter sums over -- and takes 1/that count. DCLogic is
! (ndcmax,ndcmax,nfrags): the two subsystem-local atom positions first,
! the fragment slot last (f85efe9c "parallelize DCLogic", merged
! 2026-12-19 -- this subroutine's own read was left on the old
! (itt,jtt,jtt2) order and silently read the wrong, but in-bounds,
! entries until caught and fixed here). dcsub/dcsubn/np are broadcast to
! every rank by this point (mpi_setup_inidivcon); DCLogic itself is now
! rebuilt locally per rank (inidivcon.f90's own STEP 3), not broadcast.
! This still runs identically, redundantly, on every rank. Called once,
! lazily, from Onedivided, the first consumer that needs it.
subroutine BuildOneEWeight
  use quick_divcon_module, only: np, dcsubn, dcsub, DCLogic, invOneEOverlap
#ifdef MPIV
  use quick_divcon_module, only: mpi_dc_fragn, mpi_dc_frag
#endif
  use quick_molspec_module, only: quick_molspec
#ifdef MPIV
  use mpi
  use quick_mpi_module, only: bMPI, quick_comm, quick_comm_rank, quick_mpi_error
#endif
  implicit none
  integer :: itt, jtt, jtt2, Iblockatom, Jblockatom, natomt, ifrag, myrank
  integer, allocatable :: cnt(:,:)

  if (allocated(invOneEOverlap)) return

  ! natomt used to be read off size(invDCOverlap,1) -- convenient since
  ! invDCOverlap happened to always be allocated (natomt,natomt), but
  ! size() on an unallocated array is undefined behavior. Phase 6
  ! (ideas/quick_dnc_100k_audit Sec 18.15/18.16) needs invDCOverlap's
  ! dense allocation to become conditional, which exposed this: with it
  ! unallocated, size() silently returned garbage, undersizing cnt/
  ! invOneEOverlap and corrupting the heap. quick_molspec%natom is the
  ! real, always-available source (same value inidivcon's caller passes
  ! in as natomsaved, main.f90:256) and has no such dependency.
  natomt = quick_molspec%natom
  allocate(cnt(natomt,natomt))
  cnt = 0

  myrank = 0
#ifdef MPIV
  if (bMPI) myrank = quick_comm_rank
#endif

  ! cudampi+DCLOCAL segfault fix (2026-12-19, ideas/quick_dnc_100k_audit):
  ! DCLogic's 3rd dimension is sized to this rank's own LOCAL fragment
  ! count under MPI (f85efe9c "parallelize DCLogic" -- see dnc_scf.f90's
  ! dc_assemble_density, which already indexes it via mpi_dc_frag/
  ! mpi_dc_fragn), not the global np. The old "do itt=1,np ...
  ! DCLogic(jtt,jtt2,itt)" loop below indexed straight past DCLogic's
  ! real bound on every rank that doesn't own all np fragments, landing
  ! far outside the allocation -- confirmed via an ASan-instrumented
  ! build: plain SIGSEGV at this exact line, no ASan heap-overflow
  ! report, because the offset lands outside any redzone, in unmapped
  ! memory. Fixed to loop over this rank's own fragments only, same
  ! remapping dc_assemble_density uses for this identical indexing.
  ! That makes cnt a per-rank PARTIAL count, so it's summed across ranks
  ! below before computing invOneEOverlap, matching how %o's own
  ! compact-O fold is reduced across ranks elsewhere in this pipeline --
  ! the result is the same true global weight on every rank this would
  ! have produced before DCLogic stopped being broadcast whole.
#ifdef MPIV
  do ifrag=1, mpi_dc_fragn(myrank)
     itt = mpi_dc_frag(myrank, ifrag)
#else
  do itt=1,np
     ifrag=itt
#endif
     do jtt=1,dcsubn(itt)
        Iblockatom=dcsub(itt,jtt)
        do jtt2=1,dcsubn(itt)
           Jblockatom=dcsub(itt,jtt2)
           if (DCLogic(jtt,jtt2,ifrag).eq.0) then
              cnt(Iblockatom,Jblockatom) = cnt(Iblockatom,Jblockatom) + 1
           endif
        enddo
     enddo
  enddo

#ifdef MPIV
  if (bMPI) then
     call MPI_ALLREDUCE(MPI_IN_PLACE, cnt, natomt*natomt, mpi_integer, MPI_SUM, quick_comm, quick_mpi_error)
  endif
#endif

  allocate(invOneEOverlap(natomt,natomt))
  where (cnt .gt. 0)
     invOneEOverlap = 1.0d0/dble(cnt)
  elsewhere
     invOneEOverlap = 0.0d0
  end where

  deallocate(cnt)
end subroutine BuildOneEWeight

subroutine Onedivided
  use quick_divcon_module, only: np, dcsubn, dcsub, OneDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis
  use quick_calculated_module, only: quick_qm_struct
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none
  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp

  integer :: ifrag, myrank

   call BuildOneEWeight

   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank =quick_comm_rank
   endif

   do ifrag=1, mpi_dc_fragn(myrank)
      i = mpi_dc_frag(myrank, ifrag)
#else
   do i=1,np
     ifrag=i
#endif
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 ! DCLOCAL phase 3 (oneElecO) (ideas/quick_dnc_100k_audit):
                 ! reads %o, not %oneElecO. At every call site this runs
                 ! right after the one-time Hcore build (get1e,
                 ! quick_oei_module.f90), where the two hold identical
                 ! values -- under the real oneElecO-skip gate, %oneElecO
                 ! is never allocated at all, so %o is the only source.
                 Onedcsub(Kstart1+itemp-quick_basis%first_basis_function(j)+1,&
                        kstart2+jtemp-quick_basis%first_basis_function(j2)+1,ifrag) &
                      =quick_qm_struct%o(itemp,jtemp)
              enddo
              Kstart2=Kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo

end subroutine Onedivided


!*******************************************************
! Xdivided
!-------------------------------------------------------
! To get X matrix from D&C
!
subroutine Xdivided
  use quick_divcon_module, only: np, dcsubn, dcsub, XDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis
  use quick_calculated_module, only: quick_qm_struct
#if defined(MPIV)
     use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none
  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp

  integer :: ifrag, myrank
   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank =quick_comm_rank
   endif

   do ifrag=1, mpi_dc_fragn(myrank)
      i = mpi_dc_frag(myrank, ifrag)
#else
   do i=1,np
     ifrag=i
#endif
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 Xdcsub(Kstart1+itemp-quick_basis%first_basis_function(j)+1, &
                        kstart2+jtemp-quick_basis%first_basis_function(j2)+1,ifrag) &
                      =quick_qm_struct%x(itemp,jtemp)
              enddo
              Kstart2=Kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo
end subroutine Xdivided

!*******************************************************
! Odivided
!-------------------------------------------------------
! To get O matrix from D&C
!

subroutine Odivided
  use quick_divcon_module, only: np, dcsubn, dcsub, ODCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis
  use quick_calculated_module, only: quick_qm_struct
#if defined(MPIV)
     use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none
  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp

  integer :: ifrag, myrank
   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank =quick_comm_rank
   endif

   do ifrag=1, mpi_dc_fragn(myrank)
      i = mpi_dc_frag(myrank, ifrag)
#else
   do i=1,np
     ifrag=i
#endif
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 Odcsub(Kstart1+itemp-quick_basis%first_basis_function(j)+1,&
                        kstart2+jtemp-quick_basis%first_basis_function(j2)+1,ifrag) &
                      =quick_qm_struct%o(itemp,jtemp)
              enddo
              Kstart2=Kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo

end subroutine Odivided

!*******************************************************
! Obdivided
!-------------------------------------------------------
! To get O matrix from D&C
!

subroutine OBdivided
  use quick_divcon_module, only: np, dcsubn, dcsub, OBDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis
  use quick_calculated_module, only: quick_qm_struct
#if defined(MPIV)
   use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none
  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp
  integer :: ifrag, myrank

   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank =quick_comm_rank
   endif
#endif

#ifdef MPIV
   do ifrag=1, mpi_dc_fragn(myrank)
      i = mpi_dc_frag(myrank, ifrag)
#else
   do i=1,np
     ifrag=i
#endif
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 Obdcsub(Kstart1+itemp-quick_basis%first_basis_function(j)+1,&
                        kstart2+jtemp-quick_basis%first_basis_function(j2)+1,ifrag) &
                      =quick_qm_struct%ob(itemp,jtemp)
              enddo
              Kstart2=Kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo

end subroutine OBdivided

!*******************************************************
! pdcdivided
!-------------------------------------------------------
! pdc model for D&C
!
subroutine Pdcdivided
  use quick_divcon_module, only: np, dcsubn, dcsub, PDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis
  use quick_calculated_module, only: quick_qm_struct
#if defined(MPIV)
     use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none
  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp

  integer :: ifrag, myrank
   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank =quick_comm_rank
   endif

   do ifrag=1, mpi_dc_fragn(myrank)
      i = mpi_dc_frag(myrank, ifrag)
#else
   do i=1,np
     ifrag=i
#endif
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 Pdcsub(Kstart1+itemp-quick_basis%first_basis_function(j)+1, &
                      kstart2+jtemp-quick_basis%first_basis_function(j2)+1,ifrag) &
                      =quick_qm_struct%dense(itemp,jtemp)
              enddo
              Kstart2=Kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo

end subroutine Pdcdivided

!*******************************************************
! pbdcdivided
!-------------------------------------------------------
! pbdc model for D&C
!
subroutine PBdcdivided
  use quick_divcon_module, only: np, dcsubn, dcsub, PBDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis
  use quick_calculated_module, only: quick_qm_struct
#if defined(MPIV)
   use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none
  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp
  integer :: ifrag, myrank

   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank =quick_comm_rank
   endif

   do ifrag=1, mpi_dc_fragn(myrank)
      i = mpi_dc_frag(myrank, ifrag)
#else
   do i=1,np
     ifrag=i
#endif
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 Pbdcsub(Kstart1+itemp-quick_basis%first_basis_function(j)+1, &
                      kstart2+jtemp-quick_basis%first_basis_function(j2)+1,ifrag) &
                      =quick_qm_struct%denseb(itemp,jtemp)
              enddo
              Kstart2=Kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo

end subroutine PBdcdivided


!*******************************************************
! divideS
!-------------------------------------------------------
! To get S matrix from D&C
!
subroutine divideS
  use quick_divcon_module, only: np, dcsubn, dcsub, SMatrixDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis, itype, aexp, dcoeff, ncontract
  use quick_calculated_module, only: quick_qm_struct
  use quick_method_module, only: quick_method
  use quick_molspec_module, only: xyz
  use quick_overlap_module, only: overlap, gpt
#if defined(MPIV)
   use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none
  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp
  integer :: ifrag, myrank
  logical :: dcLocalSkipS
  ! DCLOCAL phase 2 (S), real wiring locals -- used only under dcLocalSkipS.
  integer :: Ibas, Jbas, ii, jj, kk, iang, jang, kang, Icon, Jcon, g_count, li, lj
  double precision :: SJI, g_table(200), Px, Py, Pz, a, b, Ax, Ay, Az, Bx, By, Bz

   ! DCLOCAL phase 2 (S) (ideas/quick_dnc_100k_audit): same gate as fullx's
   ! dense-%s-skip (quick_overlap_module.f90) -- under it, quick_qm_struct%s
   ! is not allocated, so it cannot be read here either. Computes each
   ! SMatrixDCSub entry directly instead, replicating fullx's exact
   ! integral formula and operation order (same convention: the lower
   ! global basis index plays Ibas, the higher plays Jbas), restricted to
   ! pairs within this fragment's own atom list -- validated bit-exact
   ! against the dense build by the DCLOCALS diagnostic (CheckLocalSStage1,
   ! below), on real data, before this real wiring was added.
   ! CFMM (ideas/quick_dnc_100k_audit, 2026-12-19): no longer excluded --
   ! %s is the pure one-electron overlap matrix, which CFMM's far-field J
   ! never reads except for one informational setup diagnostic
   ! (cfmm_report_setup's "order-0 moments vs overlap matrix" line,
   ! quick_cfmm_module.f90), now itself guarded by allocated(%s). Same
   ! conclusion already reached for Phase 3 (dcLocalSkipOne) this
   ! session, applied here after checking %s's own CFMM-module usage
   ! directly rather than assuming. dcLocalSkipDCOverlap (Phase 6,
   ! dnc_scf.f90) is aliased to this exact flag, so it is no longer
   ! excluded under CFMM either -- confirmed invdcoverlap/dcoverlap has
   ! zero references anywhere in quick_cfmm_module.f90.
   dcLocalSkipS = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
       .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
       .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
       .not.quick_method%sadmo .and. &
       .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
       .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank =quick_comm_rank
   endif

   do ifrag=1, mpi_dc_fragn(myrank)
      i = mpi_dc_frag(myrank, ifrag)
#else
   do i=1,np
     ifrag=i
#endif
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 li = Kstart1+itemp-quick_basis%first_basis_function(j)+1
                 lj = kstart2+jtemp-quick_basis%first_basis_function(j2)+1
                 if (.not. dcLocalSkipS) then
                    Smatrixdcsub(li,lj,ifrag) = quick_qm_struct%s(itemp,jtemp)
                 else
                    Ibas = min(itemp,jtemp)
                    Jbas = max(itemp,jtemp)
                    ii = itype(1,Ibas); jj = itype(2,Ibas); kk = itype(3,Ibas)
                    Bx = xyz(1,quick_basis%ncenter(Ibas))
                    By = xyz(2,quick_basis%ncenter(Ibas))
                    Bz = xyz(3,quick_basis%ncenter(Ibas))
                    iang = itype(1,Jbas); jang = itype(2,Jbas); kang = itype(3,Jbas)
                    g_count = iang+ii+jang+jj+kang+kk
                    Ax = xyz(1,quick_basis%ncenter(Jbas))
                    Ay = xyz(2,quick_basis%ncenter(Jbas))
                    Az = xyz(3,quick_basis%ncenter(Jbas))

                    SJI = 0.0d0
                    do Icon=1,ncontract(Ibas)
                       b = aexp(Icon,Ibas)
                       do Jcon=1,ncontract(Jbas)
                          a = aexp(Jcon,Jbas)
                          call gpt(a,b,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_count,g_table)
                          SJI = SJI + dcoeff(Jcon,Jbas)*dcoeff(Icon,Ibas) * &
                                overlap(a,b,iang,jang,kang,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table)
                       enddo
                    enddo
                    Smatrixdcsub(li,lj,ifrag) = SJI
                 endif
              enddo
              Kstart2=Kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo
end subroutine divideS

!-------------------------------------------------------
! CheckLocalSStage1 -- Track B phase 2 (S) diagnostic (see
! ideas/quick_dnc_100k_audit). Gated by DCLOCALS. Read-only: recomputes
! each fragment's local overlap block directly, via the identical integral
! formula fullx uses (quick_overlap_module's overlap/gpt), restricted to
! pairs within that fragment's own atom list -- instead of divideS's
! extraction from the already-built dense quick_qm_struct%s -- and diffs
! the two. This exists to confirm the restricted-loop computation
! reproduces the same values before any production code is changed to
! depend on it (i.e. before fullx's dense %s build or divideS's extraction
! are touched).
!
! Unlike CheckLocalH1EStage1, no coverage check is needed here: overlap is
! a genuinely 2-center, zero-cross-fragment-physics quantity (the audit's
! section 5 -- "not disputed anywhere in the codebase"), so nothing is
! lost by restricting to within-fragment pairs. The only open question is
! whether the restricted computation itself is correct, which is exactly
! what this checks.
!
! The nbasis-by-nbasis covered() mask below is diagnostic-scale only
! (meant for the small/medium test systems this runs on), not something
! to carry into the 100k-atom target.
subroutine CheckLocalSStage1
  use quick_divcon_module, only: np, dcsubn, dcsub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis, nbasis, itype, aexp, dcoeff, ncontract
  use quick_calculated_module, only: quick_qm_struct
  use quick_molspec_module, only: xyz
  use quick_overlap_module, only: overlap, gpt
  use quick_files_module, only: iOutFile
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none

  integer :: itt, ifrag, jxiao, j, itemp, jxiao2, j2, jtemp, myrank
  integer :: Ibas, Jbas, ii, jj, kk, iang, jang, kang, Icon, Jcon, g_count
  integer(kind=8) :: ncovered
  double precision :: SJI, dmax, drms, candidate
  double precision :: g_table(200), Px, Py, Pz
  double precision :: a, b, Ax, Ay, Az, Bx, By, Bz
  logical, allocatable :: covered(:,:)

  allocate(covered(nbasis,nbasis))
  covered = .false.

  myrank = 0
#ifdef MPIV
  if (bMPI) myrank = quick_comm_rank
#endif

  dmax = 0.0d0
  drms = 0.0d0
  ncovered = 0

#ifdef MPIV
  do ifrag=1, mpi_dc_fragn(myrank)
     itt = mpi_dc_frag(myrank, ifrag)
#else
  do itt=1,np
     ifrag=itt
#endif
     do jxiao=1,dcsubn(itt)
        j=dcsub(itt,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           do jxiao2=1,dcsubn(itt)
              j2=dcsub(itt,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 if (.not. covered(itemp,jtemp)) then
                    ! Same convention as fullx: compute with the lower
                    ! global index playing Ibas, higher playing Jbas, so
                    ! this is bit-for-bit the same sum fullx would have
                    ! produced for this pair.
                    Ibas = min(itemp,jtemp)
                    Jbas = max(itemp,jtemp)

                    ii = itype(1,Ibas); jj = itype(2,Ibas); kk = itype(3,Ibas)
                    Bx = xyz(1,quick_basis%ncenter(Ibas))
                    By = xyz(2,quick_basis%ncenter(Ibas))
                    Bz = xyz(3,quick_basis%ncenter(Ibas))

                    iang = itype(1,Jbas); jang = itype(2,Jbas); kang = itype(3,Jbas)
                    g_count = iang+ii+jang+jj+kang+kk
                    Ax = xyz(1,quick_basis%ncenter(Jbas))
                    Ay = xyz(2,quick_basis%ncenter(Jbas))
                    Az = xyz(3,quick_basis%ncenter(Jbas))

                    SJI = 0.0d0
                    do Icon=1,ncontract(Ibas)
                       b = aexp(Icon,Ibas)
                       do Jcon=1,ncontract(Jbas)
                          a = aexp(Jcon,Jbas)
                          call gpt(a,b,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_count,g_table)
                          SJI = SJI + dcoeff(Jcon,Jbas)*dcoeff(Icon,Ibas) * &
                                overlap(a,b,iang,jang,kang,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table)
                       enddo
                    enddo

                    candidate = SJI
                    drms = drms + (candidate - quick_qm_struct%s(itemp,jtemp))**2
                    dmax = max(dmax, abs(candidate - quick_qm_struct%s(itemp,jtemp)))
                    ncovered = ncovered + 1
                    covered(itemp,jtemp) = .true.
                 endif
              enddo
           enddo
        enddo
     enddo
  enddo

  if (ncovered > 0) drms = sqrt(drms / dble(ncovered))

  write(iOutFile,'(" DCLOCALS CHECK (stage 1, direct-vs-dense): max|diff| = ",es10.3, &
       &", rms = ",es10.3," over ",i0," fragment-local pairs on this rank")') dmax, drms, ncovered
  call flush(iOutFile)

  deallocate(covered)

end subroutine CheckLocalSStage1

!*******************************************************
! divideX
!-------------------------------------------------------
! To get X matrix from D&C (new_method)
!

subroutine divideX
  use quick_divcon_module, only: np, dcsubn, nBasisDC, SMatrixDCSub, XDCSub, &
                                 ODCSubtemp, VECtemp, Vtemp, EVAL1temp, IDEGEN1temp, &
                                 mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: nbasis
  use quick_scratch_module, only: quick_scratch
#if defined(MPIV)
   use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  use quick_method_module, only: quick_method
  implicit none

  ! Former implicit locals, declared explicitly with no change to their
  ! original implicit types. "sum" shadows the SUM intrinsic within this
  ! scope, exactly as it did implicitly before.
  integer :: itt, iixiao, jjxiao, i, j, k
  double precision :: sum
  double precision :: Sminhalf(nbasis), &
       V(3,nbasis)
  integer :: IDEGEN1(nbasis)
  integer :: ifrag, myrank

  ! The purpose of this subroutine is to calculate the transformation
  ! matrix X.  The first step is forming the overlap matrix (Smatrix).

  ! Now diagonalize HOLD to generate the eigenvectors and eigenvalues.

  ! The nbasissave=nbasis / nbasis=nbasissave pair that used to bracket the
  ! loop below is gone with the "nbasis = nbasisdc(itt)" it existed to undo
  ! (see the MAT_DIAG call). A save/restore around a body that no longer
  ! changes nbasis is worse than nothing: it reads as though nbasis were the
  ! fragment dimension in here, which is exactly the assumption that broke
  ! when the assignment was dropped and the restore was not.
  ! Sminhalf, V and IDEGEN1 above are sized from the global nbasis at entry,
  ! which is what they want -- they are indexed by nbasisdc(itt) below, so
  ! global-sized is simply large enough.

   myrank = 0
#ifdef MPIV
   if (bMPI) then
      myrank = quick_comm_rank
   endif
   do ifrag=1, mpi_dc_fragn(myrank)
      itt = mpi_dc_frag(myrank, ifrag)
#else
   do itt=1,np
      ifrag=itt
#endif
     ! XIAO HE reconsider
     allocate(Odcsubtemp(nbasisdc(itt),nbasisdc(itt)))
     allocate(VECtemp(nbasisdc(itt),nbasisdc(itt)))
     allocate(Vtemp(3,nbasisdc(itt)))
     allocate(EVAL1temp(nbasisdc(itt)))
     allocate(IDEGEN1temp(nbasisdc(itt)))

     do iixiao=1,nbasisdc(itt)
        do jjxiao=1,nbasisdc(itt)
           Odcsubtemp(iixiao,jjxiao)=Smatrixdcsub(iixiao,jjxiao,ifrag)
        enddo
     enddo

     ! The fragment's own dimension, passed explicitly.
     !
     ! This read "MAT_DIAG(Odcsubtemp, NBASIS, NBASIS, ...)" and relied on a
     ! "nbasis = nbasisdc(itt)" assignment a few lines above, which temporarily
     ! shrank the GLOBAL basis count so that NBASIS meant the fragment's
     ! dimension here. Both upstream branches have that assignment --
     ! dnc-development as "nbasis = nbasisdc(itt)", dnc-mm-coulomb as
     ! "nbasis = nk" inside its DNCCAPOP block -- and the merge dropped it
     ! along with that block while keeping the nbasissave/restore pair that
     ! bracketed it.
     !
     ! Without it this asked for an nbasis x nbasis eigenproblem out of arrays
     ! allocated nbasisdc(itt) x nbasisdc(itt): the matrix was read at the wrong
     ! stride and far past its end, and eval/evec were written past theirs. The
     ! symptom was "MAT_DIAG: eigensolver FAILED, info = 426, matrix dimension =
     ! 439" -- dsyevd failing to converge on garbage, with 439 the global nbasis
     ! rather than any fragment's size.
     !
     ! Fixed by naming the dimension instead of restoring the global mutation.
     ! MAT_DIAG takes (A, LDA, N, ...) and Odcsubtemp/VECtemp are allocated
     ! exactly nbasisdc(itt) square, so LDA = N = nbasisdc(itt). Nothing else in
     ! this routine reads nbasis as a fragment dimension -- every loop below
     ! already says nbasisdc(itt) -- so the global is now left alone entirely
     ! and the trap cannot come back.
     call MAT_DIAG(Odcsubtemp, nbasisdc(itt), nbasisdc(itt), EVAL1temp, VECtemp)

     ! Consider the following:

     ! X = U * s^(-.5) * transpose(U)

     ! s^-.5 is a diagonal matrix filled with the eigenvalues of S taken to
     ! to the 1/square root.  If we define an intermediate matrix A for the
     ! purposes of this discussion:

     ! A   = U * s^(-.5)
     ! or Aij = Sum(k=1,m) Uik * s^(-.5)kj

     ! s^(-.5)kj = 0 unless k=j so

     ! Aij = Uij * s^(-.5)jj

     ! X   = A * transpose(U)
     ! Xij = Sum(k=1,m) Aik * transpose(U)kj
     ! Xij = Sum(k=1,m) Uik * s^(-.5)kk * transpose(U)kj
     ! Xij = Sum(k=1,m) Uik * s^(-.5)kk * Ujk

     ! Similarly:
     ! Xji = Sum(k=1,m) Ajk * transpose(U)ki
     ! Xji = Sum(k=1,m) Ujk * s^(-.5)kk * transpose(U)ki
     ! Xji = Sum(k=1,m) Ujk * s^(-.5)kk * Uik

     ! This aggravating little demonstration contains two points:
     ! 1)  X can be calculated without crossing columns in the array
     ! which adds to speed.
     ! 2)  X has to be symmetric. Thus we only have to fill the bottom
     ! half. (Lower Diagonal)

     do I=1,nbasisdc(itt)
        Sminhalf(I) = EVAL1temp(I)**(-.5d0)
        !        print*,'test',I,Sminhalf(I)
     enddo

     ! Transpose U onto X then copy on to U.  Now U contains U transpose.

     do I = 1,nbasisdc(itt)
        do J = 1,nbasisdc(itt)
           quick_scratch%hold(I,J) = VECtemp(J,I)
        enddo
     enddo
     do I = 1,nbasisdc(itt)
        do J = 1,nbasisdc(itt)
           VECtemp(J,I) = quick_scratch%hold(J,I)
        enddo
     enddo

     ! Now calculate X.
     ! Xij = Sum(k=1,m) Transpose(U)kj * s^(-.5)kk * Transpose(U)ki

     do I = 1,nbasisdc(itt)
        do J=I,nbasisdc(itt)
           sum = 0.d0
           do K=1,nbasisdc(itt)
              sum = VECtemp(K,I)*VECtemp(K,J)*Sminhalf(K)+sum
           enddo
           Xdcsub(I,J,ifrag) = sum
           Xdcsub(J,I,ifrag) = Xdcsub(I,J,ifrag)
        enddo
     enddo


     ! At this point we have the transformation matrix (X) which is necessary
     ! to orthogonalize the operator matrix, and the overlap matrix (S) which
     ! is used in the DIIS-SCF procedure.

     if (allocated(Odcsubtemp)) deallocate(Odcsubtemp)
     if (allocated(VECtemp)) deallocate(VECtemp)
     if (allocated(Vtemp)) deallocate(Vtemp)
     if (allocated(EVAL1temp)) deallocate(EVAL1temp)
     if (allocated(IDEGEN1temp)) deallocate(IDEGEN1temp)

  enddo

  return
end subroutine dividex


subroutine wtoscorr
  use quick_divcon_module, only: np, dcsubn, dcsub, wtospoint
  use quick_basis_module, only: quick_basis
  implicit none
  integer :: itt, itempcount, jtt, k, iii

  do itt=1,np
     itempcount=0
     do jtt=1,dcsubn(itt)
        k=dcsub(itt,jtt)
        do iii=quick_basis%first_basis_function(k),quick_basis%last_basis_function(k)
           wtospoint(itt,iii)=itempcount+iii-quick_basis%first_basis_function(k)+1
        enddo
        itempcount=itempcount+quick_basis%last_basis_function(k)-quick_basis%first_basis_function(k)+1
     enddo
  enddo

end subroutine wtoscorr

!-------------------------------------------------------
! write_frag_xyz
!-------------------------------------------------------
! Dump the divide and conquer subsystems as a multi-frame xyz file, one
! frame per fragment. Each frame holds the whole subsystem (core atoms
! followed by buffer atoms, which is the order dcsub is built in), so the
! comment line can record where the core ends and a viewer can select it
! by index. Coordinates in coord are already in Angstrom.
!
! lpost selects the richer comment line used after elimination, where the
! per-subsystem electron and basis function counts have been computed.
!-------------------------------------------------------

subroutine write_frag_xyz(iunit,fname,coord,natomt,lpost)
  use quick_files_module, only: iOutFile
  use quick_divcon_module, only: np, dcsubn, dcsub, dccoren, nelecdcsub, nbasisdc
  use quick_constants_module, only: symbol
  use quick_molspec_module, only: quick_molspec
  implicit none

  integer, intent(in) :: iunit,natomt
  character(len=*), intent(in) :: fname
  double precision, intent(in) :: coord(3,natomt)
  logical, intent(in) :: lpost

  integer :: i,j,iat,ierr1

  ! 'R' (REPLACE) rather than 'U': a re-run with fewer fragments must not
  ! leave the tail of a longer previous dump behind.
  ierr1 = 0
  call quick_open(iunit,fname,'R','F','R',.true.,ierr1)
  if (ierr1 /= 0) then
     call PrtWrn(iOutFile,'Could not open fragment xyz file, skipping the dump.')
     return
  endif

  do i=1,np
     write(iunit,'(i8)') dcsubn(i)
     if (lpost) then
        write(iunit,'("fragment ",i0,"/",i0," | core ",i0," | buffer ",i0, &
              &" | sub ",i0," | elec ",i0," | nbasis ",i0)') &
              i,np,dccoren(i),dcsubn(i)-dccoren(i),dcsubn(i),nelecdcsub(i),nbasisdc(i)
     else
        write(iunit,'("fragment ",i0,"/",i0," | core ",i0," | buffer ",i0, &
              &" | sub ",i0)') i,np,dccoren(i),dcsubn(i)-dccoren(i),dcsubn(i)
     endif
     do j=1,dcsubn(i)
        iat=dcsub(i,j)
        write(iunit,'(a2,3(2x,f14.8))') symbol(quick_molspec%iattype(iat)), &
              coord(1,iat),coord(2,iat),coord(3,iat)
     enddo
  enddo

  close(iunit)

end subroutine write_frag_xyz

!*******************************************************
! BuildBasisFragMap
!-------------------------------------------------------
! Builds, once per geometry, an O(nbasis) reverse lookup from each global
! basis index to the (small, buffer-overlap-bounded) list of fragments
! that contain it, together with its LOCAL index within each such
! fragment's own ODCSub/PDCSub numbering (same Kstart convention as
! divideS/Odivided, so it stays compatible with them). This is the
! opposite shape from wtospoint (np x nbasis, allocated only by the DC-MP2
! path): BasisFragMaxOverlap is bounded by how many fragments' buffer
! regions can overlap at one atom, not by np, so this does not grow
! quadratically with system size.
!
subroutine BuildBasisFragMap
  use quick_divcon_module, only: np, dcsubn, dcsub, BasisFragCount, BasisFragList, &
                                 BasisFragLocalIdx, BasisFragMaxOverlap, BasisFragBuffer1, &
                                 DCBuffer1, DCBuffer1n
  use quick_basis_module, only: quick_basis, nbasis
  implicit none

  integer :: itt, jtt, iblockatom, itemp, a, kstart1, m, isbuffer1

  ! Pass 1: count, per basis index, how many fragments contain it.
  if (.not. allocated(BasisFragCount)) allocate(BasisFragCount(nbasis))
  BasisFragCount = 0

  do itt=1,np
     do jtt=1,dcsubn(itt)
        iblockatom = dcsub(itt,jtt)
        do itemp=quick_basis%first_basis_function(iblockatom), &
                 quick_basis%last_basis_function(iblockatom)
           BasisFragCount(itemp) = BasisFragCount(itemp) + 1
        enddo
     enddo
  enddo

  BasisFragMaxOverlap = maxval(BasisFragCount)

  ! Pass 2: size to the actual max overlap found (not a guessed constant),
  ! then fill both the fragment id and this basis index's local offset
  ! within that fragment's own ODCSub/PDCSub block.
  if (allocated(BasisFragList)) deallocate(BasisFragList)
  if (allocated(BasisFragLocalIdx)) deallocate(BasisFragLocalIdx)
  if (allocated(BasisFragBuffer1)) deallocate(BasisFragBuffer1)
  allocate(BasisFragList(nbasis,BasisFragMaxOverlap))
  allocate(BasisFragLocalIdx(nbasis,BasisFragMaxOverlap))
  allocate(BasisFragBuffer1(nbasis,BasisFragMaxOverlap))
  BasisFragList = 0
  BasisFragLocalIdx = 0
  BasisFragBuffer1 = 0
  BasisFragCount = 0

  do itt=1,np
     kstart1=0
     do jtt=1,dcsubn(itt)
        iblockatom = dcsub(itt,jtt)
        ! Matches DCLogic's own construction (inidivcon.f90, the
        ! dcoverlap/dclogic build block) exactly: an atom is "buffer1" for
        ! THIS fragment iff it appears in that fragment's own DCBuffer1 list.
        isbuffer1 = 0
        do m=1,DCBuffer1n(itt)
           if (DCBuffer1(itt,m) == iblockatom) then
              isbuffer1 = 1
              exit
           endif
        enddo
        do itemp=quick_basis%first_basis_function(iblockatom), &
                 quick_basis%last_basis_function(iblockatom)
           a = itemp
           BasisFragCount(a) = BasisFragCount(a) + 1
           BasisFragList(a,BasisFragCount(a)) = itt
           BasisFragLocalIdx(a,BasisFragCount(a)) = &
              kstart1 + itemp - quick_basis%first_basis_function(iblockatom) + 1
           BasisFragBuffer1(a,BasisFragCount(a)) = isbuffer1
        enddo
        kstart1 = kstart1 + quick_basis%last_basis_function(iblockatom) - &
                            quick_basis%first_basis_function(iblockatom) + 1
     enddo
  enddo

end subroutine BuildBasisFragMap

!-------------------------------------------------------------------
! BuildSparseDCOverlap (ideas/quick_dnc_100k_audit §18.12, Phase 6 piece 1)
!-------------------------------------------------------------------
! Builds DCOverlapOffset/DCOverlapNeighbor/DCOverlapWeight -- a sparse,
! CSR-like equivalent of the dense invDCOverlap(natomt,natomt) array --
! WITHOUT ever allocating an O(natomt^2) array anywhere in this
! construction (the Track A/§9.2 problem this piece fixes). Exactly
! replicates DCOverlap's own definition (this file's masterwork_
! inidivcon_setvar section, the "Fisrt, is overlap" block): for each
! fragment, every (core,core) atom pair and every (core,buffer1)/
! (buffer1,core) pair is one occurrence; DCOverlap(i,j) is the TOTAL
! occurrence count across every fragment, invDCOverlap(i,j)=1/DCOverlap(i,j).
!
! Three passes, each O(natomt + total fragment-local pairs) -- NOT
! O(natomt^2) -- since DnC fragment sizes are bounded by the method's own
! locality, not by system size:
!   1. Emit one RAW (possibly-duplicate) occurrence per (atom,atom) pair,
!      mirroring the dense loop's own increments exactly (including its
!      explicit core-buffer1 symmetrization -- core-core is naturally
!      symmetric from the double loop itself).
!   2. Bucket the raw occurrences by their first atom (counting sort),
!      using one O(natomt) offset array, reused -- not O(natomt^2).
!   3. Within each atom's own (small, bounded) bucket, sort (insertion
!      sort -- bucket sizes are bounded by DnC's own fragment-overlap
!      locality, not by natomt) and merge duplicate neighbors into a
!      single summed count, then invert to get the final weight. Done
!      once to size the final arrays, once more to fill them.
!
! Built ALONGSIDE the existing dense DCOverlap/invDCOverlap this round,
! not replacing it -- diagnostic-validated against it
! (CheckSparseDCOverlapStage1, below) before anything consumes it, per
! the project's standing diagnostic-first discipline. Serial/non-MPI
! only for now (matching Phase 6 Stage 1's own scope); call site is
! gated behind quick_method%dcLocal alone (DCLOCAL/DCLOCALFOCK
! consolidated to one keyword, 2026-12-18).
!-------------------------------------------------------------------
subroutine BuildSparseDCOverlap(natomt)
  use quick_divcon_module, only: np, dccoren, dccore, dcbuffer1n, dcbuffer1, &
      DCOverlapOffset, DCOverlapNeighbor, DCOverlapWeight
  implicit none

  integer, intent(in) :: natomt

  integer :: i, j, j2, itemp, jtemp, nraw, iraw, ipos, k, m
  integer, allocatable :: rawI(:), rawJ(:), tempOffset(:), fillPos(:), bucketJ(:)
  integer :: bucketStart, bucketEnd, bucketLen, nmerged

  ! Pass 1a: count total raw occurrences (same traversal as the dense
  ! construction, just counting instead of incrementing).
  nraw = 0
  do i=1,np
     do j=1,dccoren(i)
        nraw = nraw + dccoren(i)
        nraw = nraw + 2*dcbuffer1n(i)
     enddo
  enddo

  allocate(rawI(nraw), rawJ(nraw))

  ! Pass 1b: fill the raw occurrence list.
  iraw = 0
  do i=1,np
     do j=1,dccoren(i)
        itemp=dccore(i,j)
        do j2=1,dccoren(i)
           jtemp=dccore(i,j2)
           iraw = iraw + 1
           rawI(iraw) = itemp
           rawJ(iraw) = jtemp
        enddo
        do j2=1,dcbuffer1n(i)
           jtemp=dcbuffer1(i,j2)
           iraw = iraw + 1
           rawI(iraw) = itemp
           rawJ(iraw) = jtemp
           iraw = iraw + 1
           rawI(iraw) = jtemp
           rawJ(iraw) = itemp
        enddo
     enddo
  enddo

  ! Pass 2: bucket the raw list by its first atom (counting sort), one
  ! O(natomt) offset array, reused -- not O(natomt^2).
  allocate(tempOffset(0:natomt))
  tempOffset = 0
  do iraw=1,nraw
     tempOffset(rawI(iraw)) = tempOffset(rawI(iraw)) + 1
  enddo
  do i=1,natomt
     tempOffset(i) = tempOffset(i) + tempOffset(i-1)
  enddo

  allocate(bucketJ(nraw), fillPos(natomt))
  do i=1,natomt
     fillPos(i) = tempOffset(i-1)
  enddo
  do iraw=1,nraw
     i = rawI(iraw)
     fillPos(i) = fillPos(i) + 1
     bucketJ(fillPos(i)) = rawJ(iraw)
  enddo
  deallocate(fillPos, rawI, rawJ)

  ! Pass 3a: for each atom's own bucket, sort and merge duplicate
  ! neighbors to count how many UNIQUE neighbors this atom has, to size
  ! the final arrays.
  if (allocated(DCOverlapOffset)) deallocate(DCOverlapOffset)
  allocate(DCOverlapOffset(0:natomt))
  DCOverlapOffset = 0

  do i=1,natomt
     bucketStart = tempOffset(i-1) + 1
     bucketEnd = tempOffset(i)
     bucketLen = bucketEnd - bucketStart + 1
     if (bucketLen <= 0) cycle
     call insertion_sort_sub(bucketJ(bucketStart:bucketEnd), bucketLen)
     nmerged = 0
     k = bucketStart
     do while (k <= bucketEnd)
        m = k
        do while (m < bucketEnd)
           if (bucketJ(m+1) /= bucketJ(k)) exit
           m = m + 1
        enddo
        nmerged = nmerged + 1
        k = m + 1
     enddo
     DCOverlapOffset(i) = nmerged
  enddo

  do i=1,natomt
     DCOverlapOffset(i) = DCOverlapOffset(i) + DCOverlapOffset(i-1)
  enddo

  if (allocated(DCOverlapNeighbor)) deallocate(DCOverlapNeighbor)
  if (allocated(DCOverlapWeight)) deallocate(DCOverlapWeight)
  allocate(DCOverlapNeighbor(DCOverlapOffset(natomt)))
  allocate(DCOverlapWeight(DCOverlapOffset(natomt)))

  ! Pass 3b: re-walk each atom's already-sorted bucket (still intact from
  ! pass 3a), write the final merged (neighbor, 1/count) pairs into the
  ! flat output arrays at this atom's final offset.
  do i=1,natomt
     bucketStart = tempOffset(i-1) + 1
     bucketEnd = tempOffset(i)
     bucketLen = bucketEnd - bucketStart + 1
     if (bucketLen <= 0) cycle
     ipos = DCOverlapOffset(i-1)
     k = bucketStart
     do while (k <= bucketEnd)
        m = k
        do while (m < bucketEnd)
           if (bucketJ(m+1) /= bucketJ(k)) exit
           m = m + 1
        enddo
        ipos = ipos + 1
        DCOverlapNeighbor(ipos) = bucketJ(k)
        DCOverlapWeight(ipos) = 1.0d0 / dble(m - k + 1)
        k = m + 1
     enddo
  enddo

  deallocate(bucketJ, tempOffset)

end subroutine BuildSparseDCOverlap

!-------------------------------------------------------------------
! insertion_sort_sub: small helper, sorts an integer array in place.
! Used only by BuildSparseDCOverlap, on bucket slices that are bounded
! by DnC's own fragment-overlap locality (not by system size), so O(n^2)
! insertion sort is appropriate here, not a performance concern.
!-------------------------------------------------------------------
subroutine insertion_sort_sub(arr, n)
  implicit none
  integer, intent(in) :: n
  integer, intent(inout) :: arr(n)
  integer :: i, key, j
  do i=2,n
     key = arr(i)
     j = i - 1
     do while (j >= 1)
        if (arr(j) <= key) exit
        arr(j+1) = arr(j)
        j = j - 1
     enddo
     arr(j+1) = key
  enddo
end subroutine insertion_sort_sub

!-------------------------------------------------------------------
! CheckSparseDCOverlapStage1 (ideas/quick_dnc_100k_audit §18.12, Phase 6
! piece 1): diagnostic only, read-only, zero production behavior change.
! Confirms BuildSparseDCOverlap's sparse (DCOverlapOffset/Neighbor/
! Weight) reconstruction is EXACTLY equivalent to the existing dense
! invDCOverlap(natomt,natomt) array it was built alongside -- both
! directions: every sparse entry matches the dense value at that (i,j),
! AND every nonzero dense entry has a corresponding sparse entry (so the
! sparse structure isn't silently missing anything the dense one has).
!-------------------------------------------------------------------
subroutine CheckSparseDCOverlapStage1(natomt)
  use quick_divcon_module, only: invDCOverlap, DCOverlapOffset, DCOverlapNeighbor, DCOverlapWeight
  use quick_files_module, only: iOutFile
  implicit none

  integer, intent(in) :: natomt
  integer :: i, j, k, kk, nsparse, ndense_nonzero, nmismatch, nmissing
  double precision :: maxdiff, diffval
  logical :: found

  maxdiff = 0.0d0
  nmismatch = 0
  nsparse = 0

  ! Direction 1: every sparse entry must match the dense value exactly.
  do i=1,natomt
     do k=DCOverlapOffset(i-1)+1, DCOverlapOffset(i)
        nsparse = nsparse + 1
        j = DCOverlapNeighbor(k)
        diffval = abs(DCOverlapWeight(k) - invDCOverlap(i,j))
        if (diffval > maxdiff) maxdiff = diffval
        if (diffval > 1.0d-12) nmismatch = nmismatch + 1
     enddo
  enddo

  ! Direction 2: every nonzero dense entry must appear in the sparse
  ! structure (so nothing is silently dropped).
  ndense_nonzero = 0
  nmissing = 0
  do i=1,natomt
     do j=1,natomt
        if (invDCOverlap(i,j) /= 0.0d0) then
           ndense_nonzero = ndense_nonzero + 1
           found = .false.
           do kk=DCOverlapOffset(i-1)+1, DCOverlapOffset(i)
              if (DCOverlapNeighbor(kk) == j) then
                 found = .true.
                 exit
              endif
           enddo
           if (.not. found) nmissing = nmissing + 1
        endif
     enddo
  enddo

  write(iOutFile,'(" DCLOCALSPARSEOVERLAP CHECK: ",i0," sparse entries, ",i0," nonzero dense entries, &
     &",i0," value mismatches (max|diff|=",es12.4,"), ",i0," dense entries missing from sparse")') &
     nsparse, ndense_nonzero, nmismatch, maxdiff, nmissing
  call flush(iOutFile)

end subroutine CheckSparseDCOverlapStage1

!-------------------------------------------------------------------
! SparseInvDCOverlapLookup (ideas/quick_dnc_100k_audit §18.12, Phase 6
! piece 1): drop-in replacement for a dense invDCOverlap(iatom,jatom)
! read, sourced from the sparse DCOverlapOffset/Neighbor/Weight
! structure instead. Linear search over atom iatom's own (small,
! bounded-degree) neighbor bucket -- no O(natomt) or O(natomt^2) cost.
! Returns 0.0d0 if jatom isn't a neighbor, matching the dense array's
! own default-zero behavior exactly (confirmed equivalent for every
! nonzero entry by CheckSparseDCOverlapStage1 above). Callers must gate
! their own use of this on quick_method%dcLocal explicitly (DCLOCAL/
! DCLOCALFOCK consolidated to one keyword, 2026-12-18) -- this function
! itself has no gate, since it's a pure lookup with no knowledge of the
! caller's context.
!-------------------------------------------------------------------
double precision function SparseInvDCOverlapLookup(iatom, jatom)
  use quick_divcon_module, only: DCOverlapOffset, DCOverlapNeighbor, DCOverlapWeight
  implicit none
  integer, intent(in) :: iatom, jatom
  integer :: k

  SparseInvDCOverlapLookup = 0.0d0
  do k=DCOverlapOffset(iatom-1)+1, DCOverlapOffset(iatom)
     if (DCOverlapNeighbor(k) == jatom) then
        SparseInvDCOverlapLookup = DCOverlapWeight(k)
        return
     endif
  enddo
end function SparseInvDCOverlapLookup

! Gathers the GPU's compact per-fragment-block O buffer (written by
! FOCK_ATOMIC_ADD_O in the 2e-integral kernel, see 9.14 design notes) back
! into the dense Fortran-side quick_qm_struct%o, ADDing it (matching the
! dense path's DownloadSum semantics -- quick_qm_struct%o may already hold
! an oSave baseline from the deltaO optimization).
!
! Mirrors Odivided's own per-fragment loop exactly (source/target swapped):
! walks each fragment's own atom list once, so this is O(np * avg fragment
! size^2), the same cost class as Odivided itself -- NOT an O(nbasis^2) scan.
! Uses plain SET into a zeroed temporary dense array first, then one single
! array-level ADD into quick_qm_struct%o: every fragment containing a given
! (I,J) holds the identical value (by construction -- the GPU write fans
! the same running total out to every common fragment), so revisiting (I,J)
! via more than one fragment and re-SETting it is harmless; only final
! fold-in needs ADD semantics, done once, not per-visit (visited more than
! once with += would double-count).
!
! Validated (scatter+gather round trip, flattened column-major offset
! arithmetic base+(lc-1)*nb+lr, matching LOC2's convention) bit-for-bit
! against a real local DnC+DENSDIIS run before this was written.
subroutine GatherCompactO(compactO, fragOffsetArr)
  use quick_divcon_module, only: np, dcsubn, dcsub, nBasisDC
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  implicit none

  double precision, intent(in) :: compactO(*)
  integer, intent(in) :: fragOffsetArr(0:np)

  integer :: itt, nb, base, jxiao, jtemp2, jxiao2, j, j2, itemp, kstart1, kstart2, li, lj
  double precision, allocatable :: oDelta(:,:)

  allocate(oDelta(nbasis,nbasis))
  oDelta = 0.0d0

  do itt = 1, np
     nb = nBasisDC(itt)
     base = fragOffsetArr(itt-1)
     kstart1 = 0
     do jxiao = 1, dcsubn(itt)
        j = dcsub(itt,jxiao)
        do itemp = quick_basis%first_basis_function(j), quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2 = 0
           do jxiao2 = 1, dcsubn(itt)
              j2 = dcsub(itt,jxiao2)
              do jtemp2 = quick_basis%first_basis_function(j2), quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp2 - quick_basis%first_basis_function(j2) + 1
                 oDelta(itemp,jtemp2) = compactO(base + (lj-1)*nb + li)
              enddo
              kstart2 = kstart2 + quick_basis%last_basis_function(j2) - &
                                   quick_basis%first_basis_function(j2) + 1
           enddo
        enddo
        kstart1 = kstart1 + quick_basis%last_basis_function(j) - &
                             quick_basis%first_basis_function(j) + 1
     enddo
  enddo

  quick_qm_struct%o = quick_qm_struct%o + oDelta
  deallocate(oDelta)
end subroutine GatherCompactO


!-----------------------------------------------------------------
! CFMM Option A extension (2026-12-19, ideas/quick_dnc_100k_audit §16):
! GatherCompactO's mirror image -- compact FROM dense, instead of dense
! FROM compact. Slices oFar (a throwaway dense scratch array cfmm_jfar
! wrote this cycle's far-field J into, dnc_scf_operator.f90's
! dnc_cfmm_far) into compactFar using the identical flat layout/loop
! convention as GatherCompactO (base + (lj-1)*nb + li, looping every
! fragment globally -- GPUCompactOSaveBuf's layout covers every
! fragment on every rank, same as GatherCompactO assumes for
! GPUCompactOBuf, so this loop is NOT restricted to this rank's own
! fragments the way OdcsubFromCompact's output-side loop is). SETs
! (not adds) compactFar, since the caller handles its own MPI
! reduction and the add onto GPUCompactOSaveBuf separately.
!-----------------------------------------------------------------
subroutine ScatterFarFieldToCompact(oFar, compactFar, fragOffsetArr)
  use quick_divcon_module, only: np, dcsubn, dcsub, nBasisDC
  use quick_basis_module, only: quick_basis, nbasis
  implicit none

  double precision, intent(in) :: oFar(nbasis,nbasis)
  double precision, intent(out) :: compactFar(*)
  integer, intent(in) :: fragOffsetArr(0:np)

  integer :: itt, nb, base, jxiao, jtemp2, jxiao2, j, j2, itemp, kstart1, kstart2, li, lj

  do itt = 1, np
     nb = nBasisDC(itt)
     base = fragOffsetArr(itt-1)
     kstart1 = 0
     do jxiao = 1, dcsubn(itt)
        j = dcsub(itt,jxiao)
        do itemp = quick_basis%first_basis_function(j), quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2 = 0
           do jxiao2 = 1, dcsubn(itt)
              j2 = dcsub(itt,jxiao2)
              do jtemp2 = quick_basis%first_basis_function(j2), quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp2 - quick_basis%first_basis_function(j2) + 1
                 compactFar(base + (lj-1)*nb + li) = oFar(itemp,jtemp2)
              enddo
              kstart2 = kstart2 + quick_basis%last_basis_function(j2) - &
                                   quick_basis%first_basis_function(j2) + 1
           enddo
        enddo
        kstart1 = kstart1 + quick_basis%last_basis_function(j) - &
                             quick_basis%first_basis_function(j) + 1
     enddo
  enddo
end subroutine ScatterFarFieldToCompact


!-----------------------------------------------------------------
! DCLOCALFOCK diagnostic, Stage 1 of the Track B.1 plan (see
! ideas/quick_dnc_100k_audit's Track B.1 section): validates that each
! fragment's local Fock block, reconstructed directly from the compact
! two-electron buffer plus a oneElecO (H_core) slice, matches what
! Odivided extracts from the dense %o at this point in the cycle --
! called from scf_operatordc right after GatherCompactO, before the CFMM
! far-field add. Restricted by the caller to non-deltaO (full-rebuild)
! cycles: get1e only resets %o to oneElecO when .not.deltaO (see
! quick_oei_module.f90's "if (.not. deltaO) quick_qm_struct%o = oneElecO"),
! so on a deltaO cycle %o instead carries the oSave/H_core history
! restored on master only (scf_operatordc's deltaO branch) -- an
! additional term this first check does not attempt to reconstruct, left
! for a later stage rather than guessed at here.
!
! Read-only: calls Odivided for ground truth (safe to call early; the
! later, real call in dnc_scf.f90 simply overwrites Odcsub again once the
! full dense %o, CFMM included, is ready) and changes no SCF output.
!-----------------------------------------------------------------
! Reconstructs the dense one-electron (Hcore) matrix from the fragment-local
! OneDCSub cache, exactly the same invOneEOverlap-weighted scatter get1e's
! own regular-cycle reseed uses (quick_oei_module.f90) -- needed because,
! once dcLocalSkipOne (Phase 3) is really active, dense quick_qm_struct%
! oneElecO is never allocated, so CheckLocalFockStage1/2 can no longer read
! it as ground truth the way they did when they were first written (before
! Phase 3's real wiring existed). This is diagnostic-only scratch: unlike
! the real SCF path, it is fine to pay for one dense nbasis x nbasis array
! here, since this check does not run every cycle.
subroutine BuildLocalOneElecDense(tempOneE)
  use quick_basis_module, only: nbasis, quick_basis
  use quick_divcon_module, only: np, dcsubn, dcsub, DCLogic, OneDCSub, invOneEOverlap, &
      mpi_dc_fragn, mpi_dc_frag
  ! Temporary verification addition (§18.4 stage-1 diagnostic, ideas/
  ! quick_dnc_100k_audit): this subroutine's accumulation loop below only
  ! ever summed DCLogic==0 blocks, the same condition gapCovered (quick_oei_
  ! module.f90) uses to decide which pairs have NO covering fragment at all
  ! -- i.e. tempOneE was, by construction, missing the gap-pair restore the
  ! real production Hcore reseed applies. Testing whether applying that same
  ! restore here closes the RESIDUEBASIS DCLOCALFOCK CHECK mismatch (2.744e-
  ! 3, job 7512132) -- if it does, the two-electron compactO buffer itself
  ! was never wrong; only this diagnostic's separately-built ground truth was
  ! stale relative to §17's gap-pair fix.
  use quick_oei_module, only: gapI, gapJ, gapVal, gapN
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none

  double precision, intent(out) :: tempOneE(nbasis,nbasis)
  integer :: itt, ifrag, jtt, jtt2, Iblockatom, Jblockatom, itemp, jtemp, Kstart1, Kstart2, myrank, gn

  tempOneE = 0.0d0
  myrank = 0
#ifdef MPIV
  if (bMPI) myrank = quick_comm_rank
  do ifrag=1, mpi_dc_fragn(myrank)
     itt = mpi_dc_frag(myrank, ifrag)
#else
  do itt=1,np
     ifrag=itt
#endif
     Kstart1=0
     do jtt=1,dcsubn(itt)
        Iblockatom=dcsub(itt,jtt)
        do itemp=quick_basis%first_basis_function(Iblockatom),quick_basis%last_basis_function(Iblockatom)
           Kstart2=0
           do jtt2=1,dcsubn(itt)
              Jblockatom=dcsub(itt,jtt2)
              if(DCLogic(jtt,jtt2,itt).eq.0)then
                 do jtemp=quick_basis%first_basis_function(Jblockatom),quick_basis%last_basis_function(Jblockatom)
                    tempOneE(itemp,jtemp) = tempOneE(itemp,jtemp) + &
                          invOneEOverlap(Iblockatom,Jblockatom)* &
                          OneDCSub(Kstart1+itemp-quick_basis%first_basis_function(Iblockatom)+1, &
                          Kstart2+jtemp-quick_basis%first_basis_function(Jblockatom)+1,ifrag)
                 enddo
              endif
              Kstart2=Kstart2+quick_basis%last_basis_function(Jblockatom)-quick_basis%first_basis_function(Jblockatom)+1
           enddo
        enddo
        Kstart1=Kstart1+quick_basis%last_basis_function(Iblockatom)-quick_basis%first_basis_function(Iblockatom)+1
     enddo
  enddo

  ! Verification restore -- see this subroutine's header comment. Mirrors
  ! quick_oei_module.f90's own gap-pair restore onto the real dense %o.
  do gn=1,gapN
     tempOneE(gapI(gn),gapJ(gn)) = gapVal(gn)
  enddo
end subroutine BuildLocalOneElecDense


subroutine CheckLocalFockStage1(compactO, fragOffsetArr)
  use quick_divcon_module, only: np, dcsubn, dcsub, nBasisDC, Odcsub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  use quick_method_module, only: quick_method
  use quick_files_module, only: iOutFile
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none

  double precision, intent(in) :: compactO(*)
  integer, intent(in) :: fragOffsetArr(0:np)

  integer :: itt, ifrag, nb, base, jxiao, j, itemp, li, jxiao2, j2, jtemp2, lj, kstart1, kstart2, myrank, ndiff
  double precision :: candidate, dmax, drms
  double precision, allocatable :: tempOneE(:,:)
  logical :: dcLocalSkipOne

  dcLocalSkipOne = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
      .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
      .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
      .not.quick_method%sadmo .and. &
      .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
      .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

  if (dcLocalSkipOne) then
     allocate(tempOneE(nbasis,nbasis))
     call BuildLocalOneElecDense(tempOneE)
  endif

  call Odivided

  myrank = 0
#ifdef MPIV
  if (bMPI) myrank = quick_comm_rank
#endif

  dmax = 0.0d0
  drms = 0.0d0
  ndiff = 0

#ifdef MPIV
  do ifrag = 1, mpi_dc_fragn(myrank)
     itt = mpi_dc_frag(myrank, ifrag)
#else
  do itt = 1, np
     ifrag = itt
#endif
     nb = nBasisDC(itt)
     base = fragOffsetArr(itt-1)
     kstart1 = 0
     do jxiao = 1, dcsubn(itt)
        j = dcsub(itt,jxiao)
        do itemp = quick_basis%first_basis_function(j), quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2 = 0
           do jxiao2 = 1, dcsubn(itt)
              j2 = dcsub(itt,jxiao2)
              do jtemp2 = quick_basis%first_basis_function(j2), quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp2 - quick_basis%first_basis_function(j2) + 1
                 if (dcLocalSkipOne) then
                    candidate = compactO(base + (lj-1)*nb + li) + tempOneE(itemp,jtemp2)
                 else
                    candidate = compactO(base + (lj-1)*nb + li) + quick_qm_struct%oneElecO(itemp,jtemp2)
                 endif
                 drms = drms + (candidate - Odcsub(li,lj,ifrag))**2
                 dmax = max(dmax, abs(candidate - Odcsub(li,lj,ifrag)))
                 ndiff = ndiff + 1
              enddo
              kstart2 = kstart2 + quick_basis%last_basis_function(j2) - quick_basis%first_basis_function(j2) + 1
           enddo
        enddo
        kstart1 = kstart1 + quick_basis%last_basis_function(j) - quick_basis%first_basis_function(j) + 1
     enddo
  enddo

  if (allocated(tempOneE)) deallocate(tempOneE)

  if (ndiff > 0) drms = sqrt(drms / dble(ndiff))
  write(iOutFile,'(" DCLOCALFOCK CHECK (stage 1, pre-CFMM, full-rebuild cycle): max|diff| = ",es10.3, &
       &", rms = ",es10.3," over ",i0," local pairs on this rank")') dmax, drms, ndiff
  call flush(iOutFile)

end subroutine CheckLocalFockStage1

!-----------------------------------------------------------------
! DCLOCALFOCK diagnostic, Stage 2 of the Track B.1 plan (see
! ideas/quick_dnc_100k_audit's Track B.1 section): extends Stage 1 to
! cover the CFMM far-field add. Stage 1 already confirmed (to ~1e-14)
! that compactO(block) + oneElecO(block) matches Odivided's extraction of
! %o taken BEFORE dnc_cfmm_end's call to cfmm_jfar. This stage adds, to
! that same local block, the local slice of the dense far-field delta
! (%o AFTER cfmm_jfar minus %o BEFORE it, passed in as oBeforeFar) and
! compares the sum against Odivided's extraction of the FINAL %o (far
! field included) -- using the exact same local-index construction
! (kstart1/kstart2/li/lj) that GatherCompactO and Stage 1 use. A clean
! match here means the far-field delta can be sliced by fragment-local
! block with no off-diagonal/cross-fragment surprise, which is the
! prerequisite for ever adding it directly onto the compact per-fragment
! buffer instead of the dense nbasis x nbasis matrix in a real rewrite.
!
! Called from dnc_cfmm_end (an internal subroutine of scf_operatordc,
! dnc_scf_operator.f90), master rank only -- cfmm_jfar's far-field add is
! itself master-only, so there is nothing to check on other ranks. Same
! non-deltaO/compact-O-active restriction as Stage 1, applied by the
! caller.
!
! Read-only: calls Odivided again for ground truth (harmless re-extract,
! see Stage 1's header) and changes no SCF output.
!-----------------------------------------------------------------
subroutine CheckLocalFockStage2(compactO, fragOffsetArr, oBeforeFar)
  use quick_divcon_module, only: np, dcsubn, dcsub, nBasisDC, Odcsub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  use quick_method_module, only: quick_method
  use quick_files_module, only: iOutFile
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none

  double precision, intent(in) :: compactO(*)
  integer, intent(in) :: fragOffsetArr(0:np)
  double precision, intent(in) :: oBeforeFar(nbasis,nbasis)

  integer :: itt, ifrag, nb, base, jxiao, j, itemp, li, jxiao2, j2, jtemp2, lj, kstart1, kstart2, myrank, ndiff
  double precision :: candidate, farDelta, dmax, drms
  double precision, allocatable :: tempOneE(:,:)
  logical :: dcLocalSkipOne

  dcLocalSkipOne = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
      .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
      .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
      .not.quick_method%sadmo .and. &
      .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
      .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

  if (dcLocalSkipOne) then
     allocate(tempOneE(nbasis,nbasis))
     call BuildLocalOneElecDense(tempOneE)
  endif

  call Odivided

  myrank = 0
#ifdef MPIV
  if (bMPI) myrank = quick_comm_rank
#endif

  dmax = 0.0d0
  drms = 0.0d0
  ndiff = 0

#ifdef MPIV
  do ifrag = 1, mpi_dc_fragn(myrank)
     itt = mpi_dc_frag(myrank, ifrag)
#else
  do itt = 1, np
     ifrag = itt
#endif
     nb = nBasisDC(itt)
     base = fragOffsetArr(itt-1)
     kstart1 = 0
     do jxiao = 1, dcsubn(itt)
        j = dcsub(itt,jxiao)
        do itemp = quick_basis%first_basis_function(j), quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2 = 0
           do jxiao2 = 1, dcsubn(itt)
              j2 = dcsub(itt,jxiao2)
              do jtemp2 = quick_basis%first_basis_function(j2), quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp2 - quick_basis%first_basis_function(j2) + 1
                 farDelta = quick_qm_struct%o(itemp,jtemp2) - oBeforeFar(itemp,jtemp2)
                 if (dcLocalSkipOne) then
                    candidate = compactO(base + (lj-1)*nb + li) + tempOneE(itemp,jtemp2) + farDelta
                 else
                    candidate = compactO(base + (lj-1)*nb + li) + quick_qm_struct%oneElecO(itemp,jtemp2) + farDelta
                 endif
                 drms = drms + (candidate - Odcsub(li,lj,ifrag))**2
                 dmax = max(dmax, abs(candidate - Odcsub(li,lj,ifrag)))
                 ndiff = ndiff + 1
              enddo
              kstart2 = kstart2 + quick_basis%last_basis_function(j2) - quick_basis%first_basis_function(j2) + 1
           enddo
        enddo
        kstart1 = kstart1 + quick_basis%last_basis_function(j) - quick_basis%first_basis_function(j) + 1
     enddo
  enddo

  if (allocated(tempOneE)) deallocate(tempOneE)

  if (ndiff > 0) drms = sqrt(drms / dble(ndiff))
  write(iOutFile,'(" DCLOCALFOCK CHECK (stage 2, post-CFMM far-field add): max|diff| = ",es10.3, &
       &", rms = ",es10.3," over ",i0," local pairs on this rank")') dmax, drms, ndiff
  call flush(iOutFile)

end subroutine CheckLocalFockStage2

!-----------------------------------------------------------------
! Two-electron ENERGY canonicalization diagnostic (ideas/
! quick_dnc_100k_audit §18.6/§18.7, Option A): validates, read-only,
! that a "canonical owning fragment per basis pair" scheme can
! correctly reconstruct the SCALAR two-electron energy contribution
! directly from compactO, without ever materializing a dense
! (nbasis,nbasis) buffer -- the piece that broke the first stage-1
! production attempt (§18.6). getCshellEriEnergy's dense energy trace
! (E = 0.5*sum[P*(O+Hcore)]) needs the complete two-electron Fock in
! dense %o; compactO's own replication rule (every fragment containing
! a given (i,j) holds an identical copy -- see FOCK_ATOMIC_ADD_O and
! GatherCompactO's own header comment) means a naive per-fragment
! accumulation of compactO values would multi-count any pair covered
! by more than one fragment, by exactly its coverage multiplicity.
!
! Canonical owner of pair (itemp,jtemp): the smallest-indexed fragment
! covering both, found via BasisFragList's reverse lookup
! (BuildBasisFragMap, this file), which is already sorted ascending by
! fragment index (built by a do itt=1,np loop, in order) -- so finding
! it is a bounded (BasisFragMaxOverlap^2 worst case, not
! nbasis-dependent) intersection scan over an existing data structure,
! not a new one.
!
! Called from scf_operatordc right after GatherCompactO, same gate and
! same restriction to non-deltaO (full-rebuild) cycles as
! CheckLocalFockStage1 (see its own header comment for why): at this
! point in the cycle, quick_qm_struct%o = oneElecO + G_2e (the fold has
! already happened, CFMM's far-field add has not yet run), so
! E2eDenseRef = 0.5*sum(dense(P) .* (o - oneElecO)) is a simple,
! trustworthy dense-trace ground truth for the identical quantity.
! Changes no SCF output.
!-----------------------------------------------------------------
subroutine CheckLocalEnergyStage1(compactO, fragOffsetArr)
  use quick_divcon_module, only: np, dcsubn, dcsub, nBasisDC, mpi_dc_fragn, mpi_dc_frag, &
      BasisFragList, BasisFragCount
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  use quick_method_module, only: quick_method
  use quick_files_module, only: iOutFile
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none

  double precision, intent(in) :: compactO(*)
  integer, intent(in) :: fragOffsetArr(0:np)

  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp, li, lj, nb, base
  integer :: ifrag, myrank, owner, ii, jj
  double precision :: e2eCompact, e2eDenseRef, ovalue
  double precision, allocatable :: tempOneE(:,:)
  logical :: dcLocalSkipOne

  ! quick_qm_struct%oneElecO is not allocated once DCLOCAL phase 3 is
  ! live (quick_calculated_module.f90 -- same gate) -- mirror
  ! CheckLocalFockStage1's own handling rather than read it directly.
  dcLocalSkipOne = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
      .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
      .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
      .not.quick_method%sadmo .and. &
      .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
      .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

  if (dcLocalSkipOne) then
     allocate(tempOneE(nbasis,nbasis))
     call BuildLocalOneElecDense(tempOneE)
  endif

  e2eCompact = 0.0d0
  myrank = 0
#ifdef MPIV
  if (bMPI) then
     myrank = quick_comm_rank
  endif

  do ifrag=1, mpi_dc_fragn(myrank)
     i = mpi_dc_frag(myrank, ifrag)
#else
  do i=1,np
     ifrag=i
#endif
     nb = nBasisDC(i)
     base = fragOffsetArr(i-1)
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp - quick_basis%first_basis_function(j2) + 1

                 ! Canonical owner: smallest fragment index present in
                 ! BOTH itemp's and jtemp's covering-fragment lists.
                 ! BasisFragList is sorted ascending (BuildBasisFragMap
                 ! appends it in a do itt=1,np loop), so the first
                 ! common entry found while scanning itemp's list in
                 ! order is it.
                 owner = 0
                 do ii=1,BasisFragCount(itemp)
                    do jj=1,BasisFragCount(jtemp)
                       if (BasisFragList(itemp,ii) == BasisFragList(jtemp,jj)) then
                          owner = BasisFragList(itemp,ii)
                          exit
                       endif
                    enddo
                    if (owner /= 0) exit
                 enddo

                 if (owner == i) then
                    ovalue = compactO(base + (lj-1)*nb + li)
                    e2eCompact = e2eCompact + quick_qm_struct%dense(itemp,jtemp) * ovalue
                 endif
              enddo
              kstart2=kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        kstart1=kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo
  e2eCompact = 0.5d0 * e2eCompact

  if (dcLocalSkipOne) then
     e2eDenseRef = 0.5d0 * sum(quick_qm_struct%dense(1:nbasis,1:nbasis) * &
         (quick_qm_struct%o(1:nbasis,1:nbasis) - tempOneE(1:nbasis,1:nbasis)))
     deallocate(tempOneE)
  else
     e2eDenseRef = 0.5d0 * sum(quick_qm_struct%dense(1:nbasis,1:nbasis) * &
         (quick_qm_struct%o(1:nbasis,1:nbasis) - quick_qm_struct%oneElecO(1:nbasis,1:nbasis)))
  endif

  write(iOutFile,'(" DCLOCALENERGY CHECK (two-electron energy, canonical-owner vs dense): &
     &compact=",f20.12," dense_ref=",f20.12," diff=",es12.4)') &
     e2eCompact, e2eDenseRef, e2eCompact - e2eDenseRef
  call flush(iOutFile)

end subroutine CheckLocalEnergyStage1

!-----------------------------------------------------------------
! Cross-cycle compact-oSave diagnostic (ideas/quick_dnc_100k_audit
! §18.7/§18.8, Option A continued): §18.7 found that the GatherCompactO
! round trip is also load-bearing for oSave/deltaO's cycle-to-cycle
! baseline, since oSave caches a dense %o snapshot as the thing the
! next deltaO cycle restores and adds its own delta onto. This checks
! whether an entirely COMPACT equivalent -- a saved copy of the compact
! buffer itself, SET from compactO on a full-rebuild cycle and ADDed to
! (element-wise, in compact space, no cross-fragment bookkeeping) on a
! deltaO cycle -- tracks the real, validated dense %o across MANY
! cycles, including the deltaO transition itself (neither
! CheckLocalFockStage1/2 nor CheckLocalEnergyStage1 ever exercised
! deltaO=true, which is exactly the gap that broke both stage-1
! production attempts in §18.6/§18.7).
!
! Deliberately read-only and self-contained: diagCompactOSave is a
! SAVE'd local, entirely separate from any production state (including
! the real oSave), so this has zero chance of perturbing the SCF even
! if the hypothesis here turns out wrong. Tested WITHOUT CFMM (no
! far-field term) so %o at this call site, right after the real
! GatherCompactO fold, is exactly Hcore + G_2e,complete -- the full
! target value, not a partial one -- making this the cleanest possible
! test of the compact carry-forward scheme in isolation.
!-----------------------------------------------------------------
subroutine CheckCompactOSaveStage1(compactO, fragOffsetArr, deltaO)
  use quick_divcon_module, only: np, dcsubn, dcsub, nBasisDC
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  use quick_method_module, only: quick_method
  use quick_files_module, only: iOutFile
  implicit none

  double precision, intent(in) :: compactO(*)
  integer, intent(in) :: fragOffsetArr(0:np)
  logical, intent(in) :: deltaO

  double precision, allocatable, save :: diagCompactOSave(:)
  logical, save :: firstCall = .true.
  integer :: itt, nb, base, jxiao, jtemp2, jxiao2, j, j2, itemp, kstart1, kstart2, li, lj
  double precision, allocatable :: oRecon(:,:), tempOneE(:,:)
  double precision :: dmax, drms
  integer :: ndiff
  logical :: dcLocalSkipOne

  if (firstCall) then
     allocate(diagCompactOSave(fragOffsetArr(np)))
     diagCompactOSave = 0.0d0
     firstCall = .false.
  endif

  if (deltaO) then
     diagCompactOSave(1:fragOffsetArr(np)) = diagCompactOSave(1:fragOffsetArr(np)) + &
         compactO(1:fragOffsetArr(np))
  else
     diagCompactOSave(1:fragOffsetArr(np)) = compactO(1:fragOffsetArr(np))
  endif

  dcLocalSkipOne = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
      .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
      .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
      .not.quick_method%sadmo .and. &
      .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
      .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

  allocate(oRecon(nbasis,nbasis))
  oRecon = 0.0d0
  if (dcLocalSkipOne) then
     allocate(tempOneE(nbasis,nbasis))
     call BuildLocalOneElecDense(tempOneE)
  endif

  do itt = 1, np
     nb = nBasisDC(itt)
     base = fragOffsetArr(itt-1)
     kstart1 = 0
     do jxiao = 1, dcsubn(itt)
        j = dcsub(itt,jxiao)
        do itemp = quick_basis%first_basis_function(j), quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2 = 0
           do jxiao2 = 1, dcsubn(itt)
              j2 = dcsub(itt,jxiao2)
              do jtemp2 = quick_basis%first_basis_function(j2), quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp2 - quick_basis%first_basis_function(j2) + 1
                 if (dcLocalSkipOne) then
                    oRecon(itemp,jtemp2) = tempOneE(itemp,jtemp2) + diagCompactOSave(base+(lj-1)*nb+li)
                 else
                    oRecon(itemp,jtemp2) = quick_qm_struct%oneElecO(itemp,jtemp2) + diagCompactOSave(base+(lj-1)*nb+li)
                 endif
              enddo
              kstart2 = kstart2 + quick_basis%last_basis_function(j2) - &
                                   quick_basis%first_basis_function(j2) + 1
           enddo
        enddo
        kstart1 = kstart1 + quick_basis%last_basis_function(j) - &
                             quick_basis%first_basis_function(j) + 1
     enddo
  enddo
  if (dcLocalSkipOne) deallocate(tempOneE)

  dmax = 0.0d0
  drms = 0.0d0
  ndiff = 0
  do itt = 1, np
     kstart1 = 0
     do jxiao = 1, dcsubn(itt)
        j = dcsub(itt,jxiao)
        do itemp = quick_basis%first_basis_function(j), quick_basis%last_basis_function(j)
           kstart2 = 0
           do jxiao2 = 1, dcsubn(itt)
              j2 = dcsub(itt,jxiao2)
              do jtemp2 = quick_basis%first_basis_function(j2), quick_basis%last_basis_function(j2)
                 dmax = max(dmax, abs(oRecon(itemp,jtemp2) - quick_qm_struct%o(itemp,jtemp2)))
                 drms = drms + (oRecon(itemp,jtemp2) - quick_qm_struct%o(itemp,jtemp2))**2
                 ndiff = ndiff + 1
              enddo
           enddo
        enddo
     enddo
  enddo
  if (ndiff > 0) drms = sqrt(drms / dble(ndiff))
  deallocate(oRecon)

  write(iOutFile,'(" DCLOCALCOMPACTOSAVE CHECK (compact carry-forward vs real dense %o, deltaO=",l1, &
     &"): max|diff| = ",es10.3,", rms = ",es10.3," over ",i0," local pairs")') &
     deltaO, dmax, drms, ndiff
  call flush(iOutFile)

end subroutine CheckCompactOSaveStage1

!-----------------------------------------------------------------
! Production two-electron energy trace for the stage-1 cutover
! (ideas/quick_dnc_100k_audit §18.7/§18.8, Option A continued): adds
! the 0.5*sum(P*G2e) term directly to quick_qm_struct%Eel via the
! canonical-owner sum (smallest-indexed fragment covering both basis
! functions of a pair), reading from the CARRIED-FORWARD compact
! buffer (compactOSave argument -- pass GPUCompactOSaveBuf, never the
! raw per-cycle GPUCompactOBuf, which is only this cycle's own delta
! on a deltaO cycle, not the complete operator). Same canonical-owner
! logic as CheckLocalEnergyStage1, which validated the scheme itself
! read-only; this is its production counterpart, called only when
! GPUUseCompactODirect is active (dnc_scf_operator.f90, right after
! getCshellEriEnergy).
!-----------------------------------------------------------------
subroutine AddTwoElecEnergyFromCompact(compactOSave, fragOffsetArr)
  use quick_divcon_module, only: np, dcsubn, dcsub, nBasisDC, BasisFragList, BasisFragCount
  use quick_basis_module, only: quick_basis
  use quick_calculated_module, only: quick_qm_struct
  implicit none

  double precision, intent(in) :: compactOSave(*)
  integer, intent(in) :: fragOffsetArr(0:np)

  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp, li, lj, nb, base
  integer :: owner, ii, jj
  double precision :: e2eCompact, ovalue

  e2eCompact = 0.0d0
  do i=1,np
     nb = nBasisDC(i)
     base = fragOffsetArr(i-1)
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp - quick_basis%first_basis_function(j2) + 1

                 ! Canonical owner: smallest fragment index present in
                 ! BOTH itemp's and jtemp's covering-fragment lists (see
                 ! CheckLocalEnergyStage1's own comment on why the first
                 ! common entry found is it).
                 owner = 0
                 do ii=1,BasisFragCount(itemp)
                    do jj=1,BasisFragCount(jtemp)
                       if (BasisFragList(itemp,ii) == BasisFragList(jtemp,jj)) then
                          owner = BasisFragList(itemp,ii)
                          exit
                       endif
                    enddo
                    if (owner /= 0) exit
                 enddo

                 if (owner == i) then
                    ovalue = compactOSave(base + (lj-1)*nb + li)
                    e2eCompact = e2eCompact + quick_qm_struct%dense(itemp,jtemp) * ovalue
                 endif
              enddo
              kstart2=kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        kstart1=kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo
  e2eCompact = 0.5d0 * e2eCompact

  quick_qm_struct%Eel = quick_qm_struct%Eel + e2eCompact

end subroutine AddTwoElecEnergyFromCompact

!-----------------------------------------------------------------
! Production Odcsub extraction for the stage-1 cutover (ideas/
! quick_dnc_100k_audit §18.7/§18.8, Option A continued): per-fragment
! local Fock block, built directly from the CARRIED-FORWARD compact
! buffer (compactOSave argument -- pass GPUCompactOSaveBuf, never the
! raw per-cycle GPUCompactOBuf, for the same reason as
! AddTwoElecEnergyFromCompact above) plus Hcore, instead of reading
! dense %o the way Odivided (inidivcon.f90) does. Same indexing
! convention as GatherCompactO/Odivided (flattened column-major offset
! base+(lj-1)*nb+li). Called only when GPUUseCompactODirect is active
! (dnc_scf.f90, in place of the ordinary call Odivided).
!-----------------------------------------------------------------
subroutine OdcsubFromCompact(compactOSave, fragOffsetArr)
  use quick_divcon_module, only: np, dcsubn, dcsub, ODCSub, nBasisDC, OneDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  use quick_method_module, only: quick_method
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none

  double precision, intent(in) :: compactOSave(*)
  integer, intent(in) :: fragOffsetArr(0:np)

  integer :: i, kstart1, jxiao, j, itemp, kstart2, jxiao2, j2, jtemp, li, lj, nb, base, ifrag, myrank
  logical :: dcLocalSkipOne

  ! quick_qm_struct%oneElecO is not allocated once DCLOCAL phase 3 is
  ! live (quick_calculated_module.f90) -- mirror CheckLocalEnergyStage1's
  ! own handling rather than read it directly.
  dcLocalSkipOne = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
      .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
      .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
      .not.quick_method%sadmo .and. &
      .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
      .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

  ! DCLOCAL (ideas/quick_dnc_100k_audit): OneDCSub(li,lj,ifrag) already
  ! holds exactly this fragment's own Hcore block -- Onedivided copied it
  ! straight out of the one-time dense %o build, unconditionally, for
  ! every (itemp,jtemp) pair in this fragment's own buffer, no DCLogic
  ! gating. That is exactly the range this loop visits below, so it is
  ! already gap-free: BuildLocalOneElecDense's gap-pair restore exists for
  ! pairs outside every fragment's own buffer, which this loop never
  ! touches. Previously this read a dense (nbasis,nbasis) scratch rebuilt
  ! from OneDCSub via a weighted multi-fragment reconstruction
  ! (BuildLocalOneElecDense, itself only ever meant as a one-off §18.4
  ! verification diagnostic) every single cycle -- an O(nbasis^2)
  ! allocate+rebuild of something that cannot change after cycle 1, and
  ! less precise than this direct read (the weighted sum is only
  ! bit-identical to a plain copy up to ~1e-12 relative, same reason the
  ! per-cycle %o reseed was dropped in favor of a plain copy elsewhere in
  ! this effort).

  ! MPI extension (2026-12-19, ideas/quick_dnc_100k_audit): OneDCSub and
  ! Odcsub are NOT globally-replicated arrays under MPI -- Onedivided/
  ! Odivided (this file) only ever fill them for mpi_dc_frag(myrank,:),
  ! each rank's own local fragment subset, leaving every other fragment's
  ! slot stale/uninitialized on this rank. A blanket do i=1,np here (as
  ! this loop used to run, validated only ever under non-MPI where every
  ! fragment is "local") read that uninitialized OneDCSub for every
  ! fragment this rank doesn't own, feeding garbage Hcore blocks into
  ! Odcsub and producing the ~1e21-magnitude "implausible orbital
  ! energies" seen the first time this path actually ran under MPI
  ! (job 7540511). Restricted to this rank's own fragments under MPI,
  ! matching Onedivided/Odivided exactly.
  myrank = 0
#ifdef MPIV
  if (bMPI) myrank = quick_comm_rank
  do ifrag=1, mpi_dc_fragn(myrank)
     i = mpi_dc_frag(myrank, ifrag)
#else
  do i=1,np
     ifrag=i
#endif
     nb = nBasisDC(i)
     base = fragOffsetArr(i-1)
     kstart1=0
     do jxiao=1,dcsubn(i)
        j=dcsub(i,jxiao)
        do itemp=quick_basis%first_basis_function(j),quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2=0
           do jxiao2=1,dcsubn(i)
              j2=dcsub(i,jxiao2)
              do jtemp=quick_basis%first_basis_function(j2),quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp - quick_basis%first_basis_function(j2) + 1
                 if (dcLocalSkipOne) then
                    Odcsub(li,lj,ifrag) = compactOSave(base+(lj-1)*nb+li) + OneDCSub(li,lj,ifrag)
                 else
                    Odcsub(li,lj,ifrag) = compactOSave(base+(lj-1)*nb+li) + quick_qm_struct%oneElecO(itemp,jtemp)
                 endif
              enddo
              kstart2=kstart2+quick_basis%last_basis_function(j2)-quick_basis%first_basis_function(j2)+1
           enddo
        enddo
        kstart1=kstart1+quick_basis%last_basis_function(j)-quick_basis%first_basis_function(j)+1
     enddo
  enddo

end subroutine OdcsubFromCompact

!-----------------------------------------------------------------
! DCLOCALH1E diagnostic, Stage 1 of the Track B.2 plan (see
! ideas/quick_dnc_100k_audit's Track B.2 section): oneElecO (H_core) is
! cached once per job as a dense nbasis x nbasis array (get1e.f90) and
! restored into %o every later non-deltaO cycle via a straight array
! copy. A real Track B.2 rewrite would instead cache it compactly, per
! fragment (OneDCSub, already declared in quick_divcon_module and
! already populated by the existing but currently-unused Onedivided
! extraction -- see the commented-out debug dump in dnc_scf.f90), and
! restore %o from that compact cache -- never holding the dense
! oneElecO array at all.
!
! Before trusting that, two things need checking, and this diagnostic
! checks both on real data:
!
! 1) Round-trip correctness: scatter OneDCSub back using the same
!    kstart1/kstart2/li/lj local-index construction Onedivided itself
!    uses, and diff the result against the real oneElecO over exactly
!    the pairs some fragment actually covers. This should be an EXACT
!    match (not just close): no arithmetic happens in either direction,
!    only index bookkeeping, so any nonzero diff here means the loop
!    nest itself is wrong, not a tolerance problem.
!
! 2) Coverage: oneElecO is NOT restricted to fragment-local pairs the
!    way the compact two-electron buffer is -- kineticO (and attrashell,
!    on the CPU/non-compact-O path) compute it for literally every
!    (i,j) pair in the system, fragment membership or not. A
!    compact-only cache would read these "uncovered" pairs as zero.
!    That is only safe if the reassembled density is ALSO exactly zero
!    there (DnC's density reassembly -- see fermiSCF/Pdcsub -- is itself
!    strictly block-local to fragment overlaps, so this is expected, but
!    checked here rather than assumed): this also reports the largest
!    |oneElecO| and |dense| found outside fragment coverage, and the
!    E1e-style energy contribution (sum of dense*oneElecO) from exactly
!    those uncovered pairs. A near-zero energy contribution there means
!    a compact-only oneElecO loses nothing that the energy expression
!    (or any per-fragment-local use of %o) actually consumes, regardless
!    of what oneElecO's own value happens to be at those pairs.
!
! Called once per job (same timing Onedivided would run at: right after
! oneElecO is cached in get1e.f90, inside the bCalc1e branch, both the
! serial-master and MPI branches). Read-only: changes no SCF output.
!-----------------------------------------------------------------
subroutine CheckLocalH1EStage1
  use quick_divcon_module, only: np, dcsubn, dcsub, OneDCSub, mpi_dc_fragn, mpi_dc_frag
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  use quick_files_module, only: iOutFile
#if defined(MPIV)
  use quick_mpi_module, only: bMPI, quick_comm_rank
#endif
  implicit none

  integer :: itt, ifrag, jxiao, j, itemp, li, jxiao2, j2, jtemp2, lj, kstart1, kstart2, myrank
  integer(kind=8) :: ncovered, ntotal
  double precision :: dmax, drms, candidate
  double precision :: offmax_one, offmax_dense, offenergy
  logical, allocatable :: covered(:,:)

  call Onedivided

  allocate(covered(nbasis,nbasis))
  covered = .false.

  myrank = 0
#ifdef MPIV
  if (bMPI) myrank = quick_comm_rank
#endif

  dmax = 0.0d0
  drms = 0.0d0
  ncovered = 0

#ifdef MPIV
  do ifrag = 1, mpi_dc_fragn(myrank)
     itt = mpi_dc_frag(myrank, ifrag)
#else
  do itt = 1, np
     ifrag = itt
#endif
     kstart1 = 0
     do jxiao = 1, dcsubn(itt)
        j = dcsub(itt,jxiao)
        do itemp = quick_basis%first_basis_function(j), quick_basis%last_basis_function(j)
           li = kstart1 + itemp - quick_basis%first_basis_function(j) + 1
           kstart2 = 0
           do jxiao2 = 1, dcsubn(itt)
              j2 = dcsub(itt,jxiao2)
              do jtemp2 = quick_basis%first_basis_function(j2), quick_basis%last_basis_function(j2)
                 lj = kstart2 + jtemp2 - quick_basis%first_basis_function(j2) + 1
                 if (.not. covered(itemp,jtemp2)) then
                    candidate = OneDCSub(li,lj,ifrag)
                    drms = drms + (candidate - quick_qm_struct%oneElecO(itemp,jtemp2))**2
                    dmax = max(dmax, abs(candidate - quick_qm_struct%oneElecO(itemp,jtemp2)))
                    ncovered = ncovered + 1
                    covered(itemp,jtemp2) = .true.
                 endif
              enddo
              kstart2 = kstart2 + quick_basis%last_basis_function(j2) - quick_basis%first_basis_function(j2) + 1
           enddo
        enddo
        kstart1 = kstart1 + quick_basis%last_basis_function(j) - quick_basis%first_basis_function(j) + 1
     enddo
  enddo

  if (ncovered > 0) drms = sqrt(drms / dble(ncovered))

  offmax_one = 0.0d0
  offmax_dense = 0.0d0
  offenergy = 0.0d0
  do jtemp2 = 1, nbasis
     do itemp = 1, nbasis
        if (.not. covered(itemp,jtemp2)) then
           offmax_one = max(offmax_one, abs(quick_qm_struct%oneElecO(itemp,jtemp2)))
           offmax_dense = max(offmax_dense, abs(quick_qm_struct%dense(itemp,jtemp2)))
           offenergy = offenergy + quick_qm_struct%dense(itemp,jtemp2)*quick_qm_struct%oneElecO(itemp,jtemp2)
        endif
     enddo
  enddo

  ntotal = int(nbasis,8)*int(nbasis,8)

  write(iOutFile,'(" DCLOCALH1E CHECK (stage 1, round trip): max|diff| = ",es10.3, &
       &", rms = ",es10.3," over ",i0," fragment-covered pairs on this rank")') dmax, drms, ncovered
  write(iOutFile,'(" DCLOCALH1E CHECK (stage 1, coverage, on this rank): ",i0," of ",i0," pairs (",f6.2, &
       &"%) are outside any fragment local block; there max|oneElecO| = ",es10.3, &
       &", max|dense| = ",es10.3,", sum(dense*oneElecO) = ",es12.4)') &
       ntotal - ncovered, ntotal, 100.0d0*dble(ntotal - ncovered)/dble(ntotal), &
       offmax_one, offmax_dense, offenergy
  call flush(iOutFile)

  deallocate(covered)

end subroutine CheckLocalH1EStage1

!-----------------------------------------------------------------
! Phase 6 (ideas/quick_dnc_100k_audit §18.2/§18.4 stage 2, "compact P"):
! diagnostic only, zero production behavior change. quick_qm_struct%dense
! is still the real production target -- this checks whether it COULD be
! replaced by a compact per-fragment read without changing any value,
! answering the open question BuildBasisFragMap's own gate comment left
! unresolved ("P/dense is NOT compacted (Coulomb terms read cross-fragment
! density pairs)"): can an ARBITRARY (row,col) density element -- not just
! one local to a single fragment's own block, which is what a Coulomb
! term's cross-fragment density read actually needs -- be reconstructed
! purely from BasisFragList's existing per-basis-index reverse lookup
! (built for O, reused here unchanged) plus the new BasisFragBuffer1
! classification, with no per-pair DCSub/DCLogic re-derivation at all --
! the same shape of lookup a GPU kernel macro would need?
!
! DCLogic(itt,jtt,jtt2) is 1 (excluded from the real assembly scatter,
! dnc_scf.f90's fermiSCF) exactly when BOTH jtt and jtt2 are in fragment
! itt's DCBuffer1 list (confirmed by reading DCLogic's own construction,
! this file's dcoverlap/dclogic build block, before writing this) --
! i.e. BasisFragList's plain "both atoms somewhere in fragment itt"
! membership is NOT enough on its own; a common fragment whose shared
! coverage is buffer-buffer must still be excluded. BasisFragBuffer1
! carries exactly that per-occurrence bit.
!
! Step 1, build: a compact buffer with the IDENTICAL flat layout
! convention as compactO (base+(lj-1)*nb+li, fragOffsetArr-indexed),
! populated directly from the already-live, already-correct PDCSub
! (confirmed: PDCSub's own (I,J) indexing is the same Kstart-based
! concatenation of dcsub(itt,:) atom blocks that BasisFragLocalIdx uses,
! by direct comparison of their construction loops -- fermiSCF's own
! Pdcsub-to-dense scatter, dnc_scf.f90, uses that identical Kstart
! bookkeeping) -- storing RAW, unweighted density values, exactly like
! oCompact stores raw O values and leaves weighting to read time.
!
! Step 2, gather: for every GLOBAL (row,col) pair -- no restriction to
! any one fragment's own local block -- sum over every fragment common to
! both row's and col's BasisFragList entries, excluding any fragment
! whose shared coverage is buffer-buffer, weighted by invdcoverlap exactly
! as the real assembly does. Diffs the result against the real
! quick_qm_struct%dense.
!
! Serial/non-MPI only for now (loops do itt=1,np / row,col=1,nbasis
! directly): an MPI rank only owns its own fragments' share of %dense
! before fermiSCF's own MPI_ALLREDUCE, which this is called after, so a
! per-rank partial-sum version of this check is not yet done -- matching
! how every DCLOCAL diagnostic in this project has been proven serial
! first. O(nbasis^2 * BasisFragMaxOverlap^2): acceptable for a one-off
! per-cycle check since BasisFragMaxOverlap is bounded by local fragment
! overlap, not by np (see BuildBasisFragMap's own comment). Read-only:
! writes to local diagnostic arrays only, never to quick_qm_struct%dense
! or PDCSub.
!-----------------------------------------------------------------
!-----------------------------------------------------------------
! Phase 6 kernel-read cutover ("compactDense", ideas/quick_dnc_100k_audit
! §18.12/§18.17): fills buf with this cycle's PDCSub values at the same
! compact per-fragment-block flat offsets GPUFragOffset/fragOffsetArr
! already uses for compact-O (identical loop shape to
! CheckCompactDenseStage1's own "Build" step below, and to that
! diagnostic's own validated formula -- kept as a separate, minimal
! subroutine rather than refactored to share code with the diagnostic, so
! this production path can't be affected by any future change to that
! read-only check). Called every SCF cycle from dnc_scf_operator.f90, only
! when GPUUseCompactDense is active (itself only ever true under
! quick_method%dcLocal).
!-----------------------------------------------------------------
subroutine BuildCompactDenseBuf(buf, fragOffsetArr, deltaO)
  ! deltaO: when true, builds from (PDCSub-PDCSubOld) instead of PDCSub
  ! directly, mirroring quick_qm_struct%dense's own (dense-denseOld) delta
  ! transform under the same flag (dnc_scf_operator.f90). Valid because the
  ! reassembly below is linear in PDCSub -- see PDCSubOld's own declaration
  ! comment, quick_divcon_module.f90.
  use quick_divcon_module, only: np, dcsubn, dcsub, nbasisdc, PDCSub, PDCSubOld
  use quick_basis_module, only: quick_basis
  implicit none

  integer, intent(in) :: fragOffsetArr(0:np)
  double precision, intent(out) :: buf(fragOffsetArr(np))
  logical, intent(in) :: deltaO

  integer :: itt, jtt, jtt2, iblockatom, jblockatom, itemp, jtemp, kstart1, kstart2, &
             li, lj, nb, base

  do itt=1,np
     nb = nbasisdc(itt)
     base = fragOffsetArr(itt-1)
     kstart1=0
     do jtt=1,dcsubn(itt)
        iblockatom=dcsub(itt,jtt)
        do itemp=quick_basis%first_basis_function(iblockatom),quick_basis%last_basis_function(iblockatom)
           li = kstart1+itemp-quick_basis%first_basis_function(iblockatom)+1
           kstart2=0
           do jtt2=1,dcsubn(itt)
              jblockatom=dcsub(itt,jtt2)
              do jtemp=quick_basis%first_basis_function(jblockatom),quick_basis%last_basis_function(jblockatom)
                 lj = kstart2+jtemp-quick_basis%first_basis_function(jblockatom)+1
                 if (deltaO) then
                    buf(base+(lj-1)*nb+li) = PDCSub(li,lj,itt) - PDCSubOld(li,lj,itt)
                 else
                    buf(base+(lj-1)*nb+li) = PDCSub(li,lj,itt)
                 endif
              enddo
              kstart2=kstart2+quick_basis%last_basis_function(jblockatom)-quick_basis%first_basis_function(jblockatom)+1
           enddo
        enddo
        kstart1=kstart1+quick_basis%last_basis_function(iblockatom)-quick_basis%first_basis_function(iblockatom)+1
     enddo
  enddo
end subroutine BuildCompactDenseBuf

subroutine CheckCompactDenseStage1(fragOffsetArr)
  use quick_divcon_module, only: np, dcsubn, dcsub, nbasisdc, PDCSub, invdcoverlap, &
      BasisFragList, BasisFragLocalIdx, BasisFragCount, BasisFragBuffer1
  use quick_basis_module, only: quick_basis, nbasis
  use quick_calculated_module, only: quick_qm_struct
  use quick_files_module, only: iOutFile
  implicit none

  integer, intent(in) :: fragOffsetArr(0:np)

  double precision, allocatable :: compactDenseBuf(:), denseRecon(:,:)
  integer :: itt, jtt, jtt2, iblockatom, jblockatom, itemp, jtemp, kstart1, kstart2, &
             li, lj, nb, base, row, col, k1, k2, frag
  double precision :: maxdiff, rmsdiff, diffval, w
  integer(8) :: npairs
  logical :: excluded

  allocate(compactDenseBuf(fragOffsetArr(np)))
  compactDenseBuf = 0.0d0

  ! Build: identical loop shape to GatherCompactO's own flat-index
  ! construction and to fermiSCF's Pdcsub-to-dense scatter, just storing
  ! raw PDCSub values at the compactO-style flat offset instead of (or in
  ! addition to) folding them, weighted, into %dense.
  do itt=1,np
     nb = nbasisdc(itt)
     base = fragOffsetArr(itt-1)
     kstart1=0
     do jtt=1,dcsubn(itt)
        iblockatom=dcsub(itt,jtt)
        do itemp=quick_basis%first_basis_function(iblockatom),quick_basis%last_basis_function(iblockatom)
           li = kstart1+itemp-quick_basis%first_basis_function(iblockatom)+1
           kstart2=0
           do jtt2=1,dcsubn(itt)
              jblockatom=dcsub(itt,jtt2)
              do jtemp=quick_basis%first_basis_function(jblockatom),quick_basis%last_basis_function(jblockatom)
                 lj = kstart2+jtemp-quick_basis%first_basis_function(jblockatom)+1
                 compactDenseBuf(base+(lj-1)*nb+li) = PDCSub(li,lj,itt)
              enddo
              kstart2=kstart2+quick_basis%last_basis_function(jblockatom)-quick_basis%first_basis_function(jblockatom)+1
           enddo
        enddo
        kstart1=kstart1+quick_basis%last_basis_function(iblockatom)-quick_basis%first_basis_function(iblockatom)+1
     enddo
  enddo

  ! Gather: pure per-basis-index reverse lookup, no dcsub/dclogic
  ! re-derivation -- the read rule a GPU kernel macro would actually use.
  allocate(denseRecon(nbasis,nbasis))
  denseRecon = 0.0d0

  do row=1,nbasis
     do col=1,nbasis
        do k1=1,BasisFragCount(row)
           frag = BasisFragList(row,k1)
           do k2=1,BasisFragCount(col)
              if (BasisFragList(col,k2) == frag) then
                 excluded = (BasisFragBuffer1(row,k1)==1 .and. BasisFragBuffer1(col,k2)==1)
                 if (.not. excluded) then
                    li = BasisFragLocalIdx(row,k1)
                    lj = BasisFragLocalIdx(col,k2)
                    nb = nbasisdc(frag)
                    base = fragOffsetArr(frag-1)
                    w = invdcoverlap(quick_basis%ncenter(row), quick_basis%ncenter(col))
                    denseRecon(row,col) = denseRecon(row,col) + w * compactDenseBuf(base+(lj-1)*nb+li)
                 endif
              endif
           enddo
        enddo
     enddo
  enddo

  maxdiff = 0.0d0
  rmsdiff = 0.0d0
  npairs = 0
  do row=1,nbasis
     do col=1,nbasis
        diffval = abs(denseRecon(row,col) - quick_qm_struct%dense(row,col))
        if (diffval > maxdiff) maxdiff = diffval
        rmsdiff = rmsdiff + diffval*diffval
        npairs = npairs + 1
     enddo
  enddo
  rmsdiff = sqrt(rmsdiff/dble(npairs))

  write(iOutFile,'(" DCLOCALDENSE CHECK (compact-P reconstruction vs dense, global pairs): &
     &max|diff|=",es12.4,", rms=",es12.4," over ",i0," pairs")') maxdiff, rmsdiff, npairs
  call flush(iOutFile)

  deallocate(compactDenseBuf, denseRecon)

end subroutine CheckCompactDenseStage1
