#include "util.fh"

  subroutine scf_operatordc(deltaO)
  !-------------------------------------------------------
  !  The purpose of this subroutine is to form the operator matrix
  !  for a full Hartree-Fock/DFT calculation, i.e. the Fock matrix.  The
  !  Fock matrix is as follows:  O(I,J) =  F(I,J) = KE(I,J) + IJ attraction
  !  to each atom + repulsion_prim
  !  with each possible basis  - 1/2 exchange with each
  !  possible basis. Note that the Fock matrix is symmetric.
  !  This code now also does all the HF energy calculation. Ed.
  !-------------------------------------------------------
     use quick_calculated_module, only: quick_qm_struct
     use quick_method_module, only: quick_method
     use quick_scratch_module, only: quick_scratch
     use quick_basis_module, only: nbasis, jshell, cutmatrix, dense_prim_tables
#if defined(MPIV)
     use quick_basis_module, only: mpi_jshelln, mpi_jshell
#endif
     use quick_timer_module, only: timer_begin, timer_end, timer_cumer
     use quick_cutoff_module, only: cshell_density_cutoff
     use quick_dnc_screen_module, only: scr_on, scr_update, scr_check, screen_check_on
     use quick_eri_cshell_module, only: getCshellEriDC, getCshellEriEnergy, getCshellEriDCPairs
     use quick_oei_module, only:get1eEnergy,get1e,bCalc1e
     use quick_shellpair_module, only: quick_spl
     use quick_dnc_pattern_module, only: patP, patF, dnc_patterns_setup, dnc_pattern_find
     use quick_files_module, only: iOutFile
     ! Unconditional (not CUDA/HIP-only): GPUUseCompactODirect is read and
     ! set at the top of this subroutine regardless of build type (always
     ! false, and the GPU-only buffers never allocated, on a CPU-only
     ! build -- see each variable's own declaration comment,
     ! quick_divcon_module.f90).
     use quick_divcon_module, only: GPUUseCompactO, GPUCompactOBuf, GPUFragOffset, &
                                     GPUCompactOSaveBuf, GPUUseCompactODirect, np, &
                                     GPUUseCompactDense, GPUCompactDenseBuf, PDCSubValid, &
                                     PDCSub, PDCSubOld

#if defined(MPIV)
     use quick_mpi_module, only: bMPI, master, quick_comm, quick_comm_rank, quick_comm_size, quick_mpi_error
     use mpi
#else
     use quick_mpi_module, only: master
#endif

     implicit none
  !   double precision oneElecO(nbasis,nbasis)
     logical :: deltaO
     logical :: cfmm_prod = .false.
     ! Phase 6 kernel-read cutover ("compactDense"): whether this cycle's
     ! GPUCompactDenseBuf is trustworthy to upload/use -- see its own
     ! computation site below for why (PDCSub not yet built on cycle 1;
     ! PDCSub doesn't participate in the deltaO delta transform).
     logical :: compactDenseCycleValid
     integer(kind=8) :: cfmm_nq0 = 0
     integer :: envStatCFMM
     ! far field already added this cycle (QUICK_CFMM_OVERLAP), and its time
     logical :: cfmm_far_done = .false.
     double precision :: cfmm_tfar = 0.0d0
     integer II,JJ,KK,LL,NBI1,NBI2,NBJ1,NBJ2,NBK1,NBK2,NBL1,NBL2, I, J
     common /hrrstore/II,JJ,KK,LL,NBI1,NBI2,NBJ1,NBJ2,NBK1,NBK2,NBL1,NBL2
     double precision tst, te, tred
#ifdef MPIV
     integer ierror
     double precision :: Eelsum, Excsum, aelec, belec

     quick_scratch%osum=0.0d0
     Eelsum=0.0d0
     Excsum=0.0d0
     aelec=0.0d0
     belec=0.0d0
#endif

     quick_qm_struct%o = 0.0d0
     quick_qm_struct%Eel=0.0d0

     ! Stage-1 cutover gate (ideas/quick_dnc_100k_audit §18.7/§18.8,
     ! Option A continued): whether to use the compact carry-forward
     ! (GPUCompactOSaveBuf) directly in place of the dense
     ! GatherCompactO fold this cycle, bypassing dense %o's role as the
     ! 2e-term carrier entirely (covers all three dense-%o dependencies
     ! found this session: Odcsub extraction, the energy trace, and the
     ! oSave baseline). Computed once here -- not re-derived separately
     ! at each of the several call sites below and in dnc_scf.f90 -- and
     ! stored in the shared module flag GPUUseCompactODirect, the same
     ! single-flag pattern that fixed a gating-consistency bug earlier
     ! this session. GPUUseCompactO itself is set once per geometry in
     ! inidivcon.f90, so it is already valid here at the top of the
     ! cycle. Restricted to CFMM off, HF (not DFT), and non-MPI -- the
     ! only configuration validated so far (CheckCompactOSaveStage1, both
     ! RESIDUEBASIS and ATOMBASIS, through the entire deltaO transition,
     ! at machine precision, without CFMM); CFMM's own incremental
     ! far-field dependency on deltaO is a separate, not-yet-addressed
     ! piece (see the audit doc). CFMM can also switch on via the
     ! QUICK_CFMM environment variable (dnc_cfmm_begin's own
     ! compatibility fallback, independent of the keyword) -- checked
     ! here too, since cfmm_prod itself isn't known until
     ! dnc_cfmm_begin runs, deep inside the iteration, well after this
     ! gate is needed at the top of the cycle.
     !
     ! Explicit DCLOCAL opt-in: every other condition below
     ! (DivCon+densdiis+single-point+GPUUseCompactO+no CFMM/DFT/MPI) is
     ! also true for an ordinary, already-production DnC+DENSDIIS GPU job
     ! that never asked for this rewrite -- without this line, THAT job
     ! would silently take the compact carry-forward path too. Gated
     ! behind quick_method%dcLocal alone (2026-12-18: DCLOCALFOCK dropped
     ! from this condition to match every other gate added this session,
     ! which already consolidated to DCLOCAL alone -- this was the one
     ! remaining holdout. dcLocalFock itself remains a separate,
     ! independent diagnostic toggle below, unaffected by this), keeping
     ! every other qualifying job on the original, long-validated dense
     ! GatherCompactO fold (the "else" branch below), unchanged.
     call get_environment_variable('QUICK_CFMM', status=envStatCFMM)
     ! CFMM extension (2026-12-19, ideas/quick_dnc_100k_audit §16): no
     ! longer excluded outright -- cfmm_jfar's far-field now folds into
     ! GPUCompactOSaveBuf via GPUCFMMFarCompactBuf (dnc_cfmm_far below)
     ! instead of requiring a persistent dense %o. Still excludes the
     ! QUICK_CFMM_OVERLAP=1 opt-in mode specifically (dnc_cfmm_overlap(),
     ! defined below in this same subroutine) -- that mode calls
     ! dnc_cfmm_far() earlier in the cycle, before this cycle's near-field
     ! SET/ADD into GPUCompactOSaveBuf has run, which the fold-in above
     ! assumes already done. (envStatCFMM is still read here for anyone
     ! re-adding a CFMM-conditioned clause later; unused on its own now.)
     GPUUseCompactODirect = quick_method%DivCon .and. quick_method%densdiis .and. &
         quick_method%dcLocal .and. &
         .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
         .not.quick_method%grad .and. .not.quick_method%opt .and. &
         .not.quick_method%freq .and. GPUUseCompactO .and. &
         .not.quick_method%dft .and. .not. dnc_cfmm_overlap()
     ! MPI extension (2026-12-19, ideas/quick_dnc_100k_audit): the
     ! .not.bMPI exclusion this line used to add is gone now that
     ! GPUCompactOSaveBuf's SET/ADD below is MPI_ALLREDUCE'd across
     ! ranks (with the same master-only accumulate guard the oSave
     ! restore above uses) -- every other consumer of this flag
     ! (OdcsubFromCompact, AddTwoElecEnergyFromCompact, both
     ! inidivcon.f90) already loops over every fragment globally and
     ! reads only already-rank-identical data, so they needed no
     ! changes of their own.

  !-----------------------------------------------------------------
  !  Step 1. evaluate 1e integrals
  !-----------------------------------------------------------------

  !  if only calculate operation difference
     if (deltaO) then
  !     save density matrix
        quick_qm_struct%denseSave(:,:) = quick_qm_struct%dense(:,:)
        quick_qm_struct%dense=quick_qm_struct%dense-quick_qm_struct%denseOld

        ! FIX: restore oSave on master only under MPI. quick_qm_struct%o was
        ! already zeroed above (every rank); each rank then accumulates only
        ! its own partial slice of the fresh two-electron contributions
        ! (get1e/gpu_get_cshell_eri below), and the MPI_REDUCE(SUM) further
        ! down sums every rank's O together. Restoring the complete oSave on
        ! EVERY rank here (as a non-MPI build correctly does, since it has
        ! only one rank) made that reduce sum nranks copies of oSave instead
        ! of one -- the operator (and total energy) was growing by ~nranks
        ! every cycle once this deltaO path activates (jscf>=ncyc, default
        ! cycle 3), which is exactly the ~4x-per-cycle blowup measured on a
        ! 4-rank job. Restoring it on master only, and leaving non-master
        ! ranks at the zero set above, makes the reduce sum oSave exactly
        ! once (from master) plus every rank's own fresh partial delta --
        ! matching the non-MPI/single-rank result.
#if defined(MPIV)
        if (bMPI .and. .not.master) then
           ! leave quick_qm_struct%o at the zero set above
        else
#endif
        if (GPUUseCompactODirect) then
           ! Phase 5 (ideas/quick_dnc_100k_audit §18.20, 2026-12-18): this
           ! branch used to reseed dense %o every cycle (either via
           ! BuildLocalOneElecDense or the %oneElecO copy below) to satisfy
           ! get1e's own internal precondition for its now-dormant
           ! .not.deltaO branch. Traced every consumer of dense %o under
           ! this gate and found none: Odivided -- the only thing that
           ! would ever read %o to build Odcsub (the array actually
           ! diagonalized, dnc_scf.f90) -- is itself bypassed in favor of
           ! OdcsubFromCompact (dnc_scf.f90:646-650), which builds its OWN
           ! local Hcore temp via the same BuildLocalOneElecDense call and
           ! combines it with the compact 2e carry-forward
           ! (GPUCompactOSaveBuf) directly, never touching %o. get1e's own
           ! deltaO=true branch already leaves %o alone (dormant by
           ! design), and get1e's .not.deltaO branch unconditionally
           ! overwrites whatever %o held before get1e even looks at it.
           ! So this reseed was pure dead work -- a full O(nbasis^2) dense
           ! rebuild every cycle that nothing downstream ever read. Left
           ! as a no-op; %o keeps whatever stale/zeroed value it has under
           ! this gate, since nothing consumes it.
        else if(quick_method%dft) then
          quick_qm_struct%o = quick_qm_struct%oSave-quick_qm_struct%oxc
        else
          quick_qm_struct%o(:,:) = quick_qm_struct%oSave(:,:)
        endif
#if defined(MPIV)
        endif
#endif
     endif

  !  Delta density matrix cutoff
     ! Pair-list screening data: on the DnC patterns when scr_on, else the
     ! dense cutmatrix. QUICK_SCREEN_CHECK keeps both and compares them.
     if (scr_on) then
        call scr_update(quick_qm_struct%dense)
        ! the dense cutmatrix exists only for the check modes that keep the
        ! old tables (QUICK_SCREEN_CHECK, QUICK_PAIR_ERI_CHECK, ...); keep
        ! it current for them, and compare when asked
        if (allocated(cutmatrix)) then
           call cshell_density_cutoff
           if (screen_check_on()) call scr_check(iOutFile)
        endif
     else
        call cshell_density_cutoff
     endif

#ifdef MPIV
     call MPI_BARRIER(quick_comm,quick_mpi_error)
#endif


#if defined CUDA || defined CUDA_MPIV || defined HIP || defined HIP_MPIV
     if (quick_method%bGPU) then

        if (quick_method%DivCon .and. quick_method%densdiis .and. &
            .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
            .not.quick_method%grad .and. .not.quick_method%opt .and. &
            .not.quick_method%freq .and. master) then
           write(iOutfile,'(" @ DEBUG [DnC+DENSDIIS, single-point]: uploading dense O+P(density) to &
              &GPU this iteration, nbasis=",i0,", ~",f10.3," GB each (~",f10.3," GB combined)")') &
              nbasis, dble(nbasis)*dble(nbasis)*8.0d0/1024.0d0**3, &
              2.0d0*dble(nbasis)*dble(nbasis)*8.0d0/1024.0d0**3
           call flush(iOutfile)
        endif

        call gpu_upload_calculated(quick_qm_struct%o,quick_qm_struct%co, &
        quick_qm_struct%vec,quick_qm_struct%dense)

        ! Phase 6 kernel-read cutover ("compactDense", ideas/quick_dnc_
        ! 100k_audit §18.12/§18.17/§18.18): upload this cycle's PDCSub-
        ! derived compact density so the 2e-integral kernel's
        ! FOCK_COMPACT_READ_DENSE macro can read it instead of the dense
        ! devSim.dense just uploaded above. GPUUseCompactDense is only
        ! ever true under quick_method%dcLocal (set once per geometry,
        ! inidivcon.f90) -- for every other job this whole block is
        ! skipped, dense P is the only thing the kernel reads, unchanged.
        !
        ! Stage B attempted and REVERTED (§18.19, 2026-12-18): tried
        ! skipping/freeing the dense P upload above whenever this cycle's
        ! use_compact_dense ends up true, to turn Stage A's proven-safe
        ! read choice into an actual GPU memory reduction. Crashed
        ! reproducibly inside cudaFree the first time any buffer actually
        ! got freed mid-run -- both compute-sanitizer (memcheck, 0 device
        ! errors) and an ASan host-heap-corruption build (0 errors, but a
        ! symbolized backtrace pinning the crash exactly to that free
        ! call) came back clean, and adding an explicit
        ! gpuDeviceSynchronize() before the free (testing whether
        ! memcheck's own serialization was masking an async race) didn't
        ! help either. Root cause unresolved; reverted to dense P staying
        ! uploaded unconditionally every cycle (Stage A's state) rather
        ! than ship a crash. See §18.19 for the full diagnostic trail if
        ! this gets revisited.
        ! BUG FOUND (2026-12-18, job 7530020): PDCSub never participated in
        ! the deltaO delta-density optimization -- that transform only ever
        ! happened to %dense/%denseOld above (dense = dense - denseOld).
        ! BuildCompactDenseBuf reading the FULL PDCSub every cycle once
        ! deltaO activates (jscf>=ncyc, default cycle 3) fed the 2e-integral
        ! kernel the FULL density while the rest of the DnC machinery
        ! expected only the cycle's DELTA -- a compounding over-count that
        ! diverged the gly6 DCLOCAL energy from -1299.5 to +424306 by cycle
        ! 9. Fixed by excluding deltaO cycles outright (fall back to dense
        ! for them).
        !
        ! §18.17 follow-up, take 2 (2026-12-18). First attempt: gave
        ! PDCSub its own denseOld-style delta (PDCSubOld) so compactDense
        ! could cover deltaO cycles too, not just the ~2 before it kicks
        ! in. Looked mathematically sound (linear reassembly, same
        ! snapshot timing as denseOld) but was wrong on HPC: true baseline
        ! (no compactDense at all) converges gly6 RESIDUEBASIS DCLOCAL in
        ! 13 cycles to -1299.501858360; that attempt took 28 cycles to a
        ! different, wrong value (job 7530576).
        !
        ! Root cause (found after reverting and re-deriving from scratch):
        ! not a PDCSubOld timing bug at all. DENSDIIS (dnc_scf.f90)
        ! replaces %dense with a Pulay/Anderson-mixed combination of
        ! several past densities every cycle once it has history --
        ! PDCSub was never given the same treatment, so from the cycle
        ! DIIS history first has >=2 entries onward, %dense and PDCSub
        ! are simply different densities. The deltaO-exclusion fallback
        ! below never noticed because it only ever read PDCSub at cycle
        ! 2, the one point they still coincided by construction.
        !
        ! Fixed at the source instead (dnc_scf.f90's DENSDIIS block):
        ! PDCSub now gets its own history (PDCSubHistory) and the exact
        ! same COEFF combination %dense gets, so reassembly(PDCSub) stays
        ! equal to %dense at every cycle, not just before DIIS history
        ! builds up -- which is what the PDCSubOld delta (P_(k-1)-
        ! P_(k-2)) actually needed to be correct in the first place. With
        ! that in place, deltaO cycles are no longer excluded.
        if (GPUUseCompactDense) then
           compactDenseCycleValid = PDCSubValid
           ! Only worth building when it'll actually be used.
           if (compactDenseCycleValid) call BuildCompactDenseBuf(GPUCompactDenseBuf, GPUFragOffset, deltaO)
           call gpu_upload_compact_dense(GPUCompactDenseBuf, compactDenseCycleValid)
        endif

        call gpu_upload_cutoff(cutmatrix,quick_method%integralCutoff,quick_method%primLimit,quick_method%DMCutoff, &
                                quick_method%coreIntegralCutoff)

     endif
#endif

     call get1e(deltaO)

     if(quick_method%printEnergy) call get1eEnergy(deltaO)

!write(*,*) "1e energy:", quick_qm_struct%Eel

!     if (quick_method%nodirect) then
!#ifdef CUDA
!        call gpu_addint(quick_qm_struct%o, intindex, intFileName)
!#else
!#ifndef MPI
!        call addInt
!#endif
!#endif
!     else
  !-----------------------------------------------------------------
  ! Step 2. evaluate 2e integrals
  !-----------------------------------------------------------------
  !
  ! The previous two terms are the one electron part of the Fock matrix.
  ! The next two terms define the two electron part.
  !-----------------------------------------------------------------
  !  Start the timer for 2e-integrals
     RECORD_TIME(timer_begin%T2e)

#if defined CUDA || defined CUDA_MPIV || defined HIP || defined HIP_MPIV
        if (quick_method%bGPU) then
           ! QUICK_CFMM: the GPU kernels skip the far quartets (atom-pair
           ! near mask) and the far-field J is added on the CPU afterwards
           call dnc_cfmm_begin()
           call dnc_cfmm_gpu_mask(.true.)
           ! QUICK_CFMM_OVERLAP=1: start the GPU kernels, add the CPU far
           ! field into o while they run, then wait for the GPU result
           ! (gpu_get_cshell_eri adds it into o and does not launch again)
           if (dnc_cfmm_overlap()) then
              call gpu_launch_cshell_eri()
              call dnc_cfmm_far()
           endif
           call gpu_get_cshell_eri(deltaO, quick_qm_struct%o)

           ! O-compaction (9.14): when active, gpu_get_cshell_eri just
           ! downloaded the compact per-fragment-block O buffer on the C++
           ! side (gpu->gpu_calculated->oCompact) instead of folding a dense
           ! O into quick_qm_struct%o. Retrieve it and scatter+fold it in
           ! here. GPUUseCompactO reflects the actual per-build outcome
           ! (inidivcon.f90), not just the upload request, so this is a
           ! no-op dense-O build/open-shell/legacy-atomics.
           if (quick_method%DivCon .and. quick_method%densdiis .and. &
               .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
               .not.quick_method%grad .and. .not.quick_method%opt .and. &
               .not.quick_method%freq .and. GPUUseCompactO) then
              call gpu_download_compact_o(GPUCompactOBuf)
              call gpu_release_compact_o()

              if (GPUUseCompactODirect) then
                 ! Stage-1 cutover (ideas/quick_dnc_100k_audit §18.7/
                 ! §18.8): skip the dense SET-then-ADD fold entirely.
                 ! Maintain the persistent compact carry-forward instead
                 ! -- SET on a full-rebuild cycle, element-wise ADD on a
                 ! deltaO cycle -- exactly the scheme validated
                 ! read-only by CheckCompactOSaveStage1 (machine-
                 ! precision agreement with the real dense %o through
                 ! the whole deltaO transition, both RESIDUEBASIS and
                 ! ATOMBASIS, without CFMM).
                 !
                 ! MPI extension (2026-12-19, ideas/quick_dnc_100k_audit):
                 ! GPUCompactOBuf is this rank's own PARTIAL two-electron
                 ! contribution under MPI (2e-integral shell-pair work is
                 ! MPI-distributed), same as on the GatherCompactO/dense
                 ! %o path below -- but unlike that path, nothing
                 ! downstream of this branch ever reduces it across ranks
                 ! (it never touches dense %o, which is what gets its own
                 ! MPI_ALLREDUCE further down this subroutine). On a
                 ! deltaO (ADD) cycle, every rank's existing
                 ! GPUCompactOSaveBuf already holds the correct GLOBAL
                 ! running total from the prior reduction -- adding each
                 ! rank's own partial delta on top of that, then reducing
                 ! again, would sum nranks copies of the old total (the
                 ! same bug class the oSave restore above this was fixed
                 ! for). So non-master ranks add their own delta onto a
                 ! zeroed copy instead of their real running total; the
                 ! ALLREDUCE afterwards then gives master's (real_total +
                 ! its own delta) summed with every other rank's (0 + its
                 ! own delta) = real_total + the full cycle's delta,
                 ! identically on every rank. The SET (non-deltaO) case
                 ! has no running total to protect -- every rank just
                 ! contributes its own partial GPUCompactOBuf, and the
                 ! same ALLREDUCE sums them into the fresh global total.
                 if (deltaO) then
#ifdef MPIV
                    if (bMPI .and. .not.master) then
                       GPUCompactOSaveBuf(1:GPUFragOffset(np)) = GPUCompactOBuf(1:GPUFragOffset(np))
                    else
#endif
                    GPUCompactOSaveBuf(1:GPUFragOffset(np)) = GPUCompactOSaveBuf(1:GPUFragOffset(np)) + &
                        GPUCompactOBuf(1:GPUFragOffset(np))
#ifdef MPIV
                    endif
#endif
                 else
                    GPUCompactOSaveBuf(1:GPUFragOffset(np)) = GPUCompactOBuf(1:GPUFragOffset(np))
                 endif
#ifdef MPIV
                 if (bMPI) then
                    call MPI_ALLREDUCE(MPI_IN_PLACE, GPUCompactOSaveBuf(1:GPUFragOffset(np)), GPUFragOffset(np), &
                       mpi_double_precision, MPI_SUM, quick_comm, quick_mpi_error)
                 endif
#endif
              else
                 call GatherCompactO(GPUCompactOBuf, GPUFragOffset)

                 ! DCLOCALFOCK diagnostic, Track B.1 Stage 1 (see
                 ! ideas/quick_dnc_100k_audit): read-only, changes no SCF
                 ! output. Restricted to non-deltaO cycles -- see
                 ! CheckLocalFockStage1's header comment for why.
                 if (quick_method%dcLocalFock .and. .not. deltaO) then
                    call CheckLocalFockStage1(GPUCompactOBuf, GPUFragOffset)

                    ! Two-electron energy canonicalization diagnostic
                    ! (ideas/quick_dnc_100k_audit §18.6/§18.7, Option A):
                    ! read-only, changes no SCF output. Same gate as
                    ! CheckLocalFockStage1 above (it needs %o = oneElecO +
                    ! G_2e, true only right here, before CFMM's far-field
                    ! add). See CheckLocalEnergyStage1's own header comment.
                    call CheckLocalEnergyStage1(GPUCompactOBuf, GPUFragOffset)
                 endif

                 ! Cross-cycle compact-oSave diagnostic (ideas/quick_dnc_
                 ! 100k_audit §18.7/§18.8, Option A continued): unlike the
                 ! two diagnostics above, this one is NOT restricted to
                 ! .not.deltaO -- it needs to run every cycle to validate
                 ! tracking across the deltaO transition itself. Only
                 ! meaningful without CFMM (this call site is before the
                 ! far-field add, so %o is complete only when there's no
                 ! far-field term to be missing). See
                 ! CheckCompactOSaveStage1's own header comment.
                 if (quick_method%dcLocalFock) then
                    call CheckCompactOSaveStage1(GPUCompactOBuf, GPUFragOffset, deltaO)
                 endif
              endif
           endif

           ! QUICK_CFMM: skip off again; the far-field J goes into the dense
           ! Fock matrix after the compact-O fold above
           call dnc_cfmm_gpu_mask(.false.)
           call dnc_cfmm_end()
        else
#endif
  !  Schwartz cutoff is implemented here. (ab|cd)**2<=(ab|ab)*(cd|cd)
  !  Reference: Strout DL and Scuseria JCP 102(1995),8448.

#if defined MPIV && !defined CUDA_MPIV && !defined HIP_MPIV
  !  Every nodes will take about jshell/nodes shells integrals such as 1 water,
  !  which has
  !  4 jshell, and 2 nodes will take 2 jshell respectively.
     if(bMPI) then
        if (quick_spl%npair > 0) then
           ! pair-list build, bra pairs dealt round-robin over the ranks;
           ! the far field (QUICK_CFMM): each rank adds that of its own atoms
           ! (dnc_cfmm_end), summed with the Fock matrix afterwards
           call dnc_cfmm_begin()
           call getCshellEriDCPairs(quick_comm_rank+1, quick_comm_size)
           call dnc_cfmm_end()
        else
           if (.not. dense_prim_tables) then
              call PrtErr(iOutFile, 'DnC Fock build: empty shell-pair list and no dense tables')
              call quick_exit(iOutFile, 1)
           endif
           do i=1,mpi_jshelln(quick_comm_rank)
              ii=mpi_jshell(quick_comm_rank,i)
              call getCshellEriDC(II)
           enddo
        endif
     else
        call dnc_two_electron_serial()
     endif
#else
        call dnc_two_electron_serial()
#endif

#if defined CUDA || defined CUDA_MPIV || defined HIP || defined HIP_MPIV
        endif
#endif
 !    endif

  !  Remember the operator is symmetric
     ! Stage-2 cutover, %o/%oSave (ideas/quick_dnc_100k_audit §18.9,
     ! "Track B.2"/copySym step): under GPUUseCompactODirect, %o at this
     ! point is Hcore-only, reseeded either by get1e's own dcLocalSkipOne
     ! scatter (quick_oei_module.f90:498-524) or by BuildLocalOneElecDense
     ! (inidivcon.f90:2270-2330) -- both are symmetric by construction
     ! (their double loop ranges jtt/jtt2 over the SAME fragment-local set,
     ! and DCLogic/invOneEOverlap/OneDCSub are each symmetric in their two
     ! atom arguments), and nothing else writes to %o between that reseed
     ! and here under this gate (gpu_get_cshell_eri's own dense-%o
     ! download-sum is itself skipped under use_compact_o -- gpu.cu's
     ! gpu_get2e_getxc_drivers.h). copySym is therefore a verified no-op
     ! here, not just an assumed one; skip it to remove one more thing that
     ! would otherwise require %o to already be a real dense array.
     if (.not. GPUUseCompactODirect) call copySym(quick_qm_struct%o,nbasis)

  !  recover density if calculate difference
     if (deltaO) quick_qm_struct%dense(:,:) = quick_qm_struct%denseSave(:,:)

  !  Give the energy, E=1/2*sigma[i,j](Pij*(Fji+Hcoreji))
  ! Stage-2 cutover, %o/%oSave (ideas/quick_dnc_100k_audit §18.9): under
  ! GPUUseCompactODirect, get1eEnergy above already set Eel = E1e =
  ! Tr(P*Hcore) via its own compact (OneDCSub-based) reconstruction --
  ! get_cshell_eri_energy's Sum2Mat(dense, o) term, with %o Hcore-only
  ! under this gate, computes that SAME Tr(P*Hcore) again via a dense
  ! read, then (E1e + that)/2 averages two numerically-near-identical
  ! copies of the same quantity back down to ~E1e. Skipping the call
  ! removes a dense-%o read that was mathematically redundant with E1e
  ! (confirmed via get1eEnergy's own formula, quick_oei_module.f90) while
  ! leaving Eel at the same value (E1e) that AddTwoElecEnergyFromCompact
  ! below already expects and builds its correction on top of --
  ! AddTwoElecEnergyFromCompact itself never reads %o (only %dense and
  ! %Eel, inidivcon.f90:2816-2874), so it is unaffected either way.
  if(quick_method%printEnergy .and. .not. GPUUseCompactODirect) call getCshellEriEnergy

  ! Stage-1 cutover (ideas/quick_dnc_100k_audit §18.7/§18.8): under
  ! GPUUseCompactODirect, dense %o/getCshellEriEnergy above never had
  ! the two-electron term folded in at all (dense %o is Hcore-only
  ! throughout this cutover) -- add the missing 0.5*sum(P*G2e) term via
  ! the canonical-owner sum over the carried-forward compact buffer
  ! (GPUCompactOSaveBuf, NOT the raw per-cycle GPUCompactOBuf -- the
  ! latter is only this cycle's own delta on a deltaO cycle, not the
  ! complete two-electron operator; using it directly here was the root
  ! cause behind both of this session's earlier failed attempts, which
  ! reproduced the identical wrong energy until this was fixed).
  !
  ! MPI extension (2026-12-19): moved from here to right after the MPI
  ! reduction block below (dnc_scf_operator.f90, after the %Eel
  ! ALLREDUCE). AddTwoElecEnergyFromCompact adds e2eCompact, which --
  ! unlike E1e above -- is already the complete, identical value on
  ! every rank (GPUCompactOSaveBuf is globally-reduced by this point,
  ! and the canonical-owner sum itself loops over every fragment
  ! globally, redundantly, on every rank). Calling it here, before the
  ! %Eel ALLREDUCE(SUM) further down, meant that already-complete value
  ! got summed again across ranks -- multiplying it by nranks (invisible
  ! at -np 1, a 4x inflation at -np 4, reproducing the +139190 Ha
  ! "implausible orbital energies" blowup, job 7540629). Calling it
  ! after that reduce instead adds it exactly once, on every rank, on
  ! top of the now-correctly-reduced E1e.

!write(*,*) "2e Energy added", quick_qm_struct%Eel


#ifdef MPIV
     call MPI_BARRIER(quick_comm,quick_mpi_error)
#endif

  !  Terminate the timer for 2e-integrals
     RECORD_TIME(timer_end%T2e)

  !  add the time to cumer
     timer_cumer%T2e=timer_cumer%T2e+timer_end%T2e-timer_begin%T2e

  !-----------------------------------------------------------------
  !  Step 3. If DFT, evaluate the exchange/correlation contribution
  !          to the operator
  !-----------------------------------------------------------------

#ifdef MPIV
     call MPI_BARRIER(quick_comm,quick_mpi_error)
#endif

     if (quick_method%DFT) then

  !  Start the timer for exchange correlation calculation
        RECORD_TIME(timer_begin%TEx)

  !  Calculate exchange correlation contribution & add to operator
!        call get_xc(deltaO)

  !  Remember the operator is symmetric
        call copySym(quick_qm_struct%o,nbasis)

#ifdef MPIV
     call MPI_BARRIER(quick_comm,quick_mpi_error)
#endif

  !  Stop the exchange correlation timer
        RECORD_TIME(timer_end%TEx)

  !  Add time total time
        timer_cumer%TEx=timer_cumer%TEx+timer_end%TEx-timer_begin%TEx
     endif

#ifdef MPIV
  !  MPI reduction operations

     call MPI_BARRIER(quick_comm,quick_mpi_error)

     RECORD_TIME(timer_begin%TEred)

     if (quick_method%DFT) then
     call MPI_REDUCE(quick_qm_struct%Exc, Excsum, 1, mpi_double_precision, MPI_SUM, 0, quick_comm, IERROR)
     call MPI_REDUCE(quick_qm_struct%aelec, aelec, 1, mpi_double_precision, MPI_SUM, 0, quick_comm, IERROR)
     call MPI_REDUCE(quick_qm_struct%belec, belec, 1, mpi_double_precision, MPI_SUM, 0, quick_comm, IERROR)
     !call MPI_ALLREDUCE(MPI_IN_PLACE, quick_qm_struct%Exc, Excsum, 1, mpi_double_precision, MPI_SUM, quick_comm, IERROR)
     !call MPI_ALLREDUCE(MPI_IN_PLACE, quick_qm_struct%aelec, aelec, 1, mpi_double_precision, MPI_SUM, quick_comm, IERROR)
     !call MPI_ALLREDUCE(MPI_IN_PLACE, quick_qm_struct%belec, belec, 1, mpi_double_precision, MPI_SUM, quick_comm, IERROR)

     if(master) then
       quick_qm_struct%Exc = Excsum
       quick_qm_struct%aelec  = aelec
       quick_qm_struct%belec  = belec
     endif
     endif

     !call MPI_REDUCE(quick_qm_struct%o, quick_scratch%osum, nbasis*nbasis, mpi_double_precision, MPI_SUM, 0, quick_comm, IERROR)
     !call MPI_REDUCE(quick_qm_struct%Eel, Eelsum, 1, mpi_double_precision, MPI_SUM, 0, quick_comm, IERROR)
     call MPI_ALLREDUCE(MPI_IN_PLACE, quick_qm_struct%o, nbasis*nbasis, mpi_double_precision, MPI_SUM, quick_comm, IERROR)
     call MPI_ALLREDUCE(MPI_IN_PLACE, quick_qm_struct%Eel, 1, mpi_double_precision, MPI_SUM, quick_comm, IERROR)
     !if(master) then
     !  quick_qm_struct%o(:,:) = quick_scratch%osum(:,:)
     !  quick_qm_struct%Eel    = Eelsum
     !endif

     ! FIX: broadcast the fully-combined operator to every rank. Without
     ! this, only master ever holds the true, complete Fock matrix after
     ! the reduce above -- non-master ranks keep just their own GPU/MPI
     ! partition slice. oSave (saved below) is used by the deltaO
     ! acceleration path to restore O at the top of the *next* cycle
     ! (quick_qm_struct%o(:,:) = quick_qm_struct%oSave(:,:) above), which
     ! only gives the correct result if oSave holds the complete previous
     ! Fock matrix on every rank -- exactly as it naturally does on a
     ! single-GPU/non-MPI build. Without the broadcast, every rank's oSave
     ! held only that rank's own small partial slice, so the next cycle's
     ! deltaO restore + fresh per-rank delta build effectively double-counted
     ! each rank's own contribution once reduced, which is the root cause of
     ! the ~2x operator-trace divergence between GPU+MPI DnC and single-GPU.
     !call MPI_BCAST(quick_qm_struct%o, nbasis*nbasis, mpi_double_precision, 0, quick_comm, quick_mpi_error)

     ! FIX: broadcast the fully-combined operator to every rank. Without
     ! this, only master ever holds the true, complete Fock matrix after
     ! the reduce above -- non-master ranks keep just their own GPU/MPI
     ! partition slice. oSave (saved below) is used by the deltaO
     ! acceleration path to restore O at the top of the *next* cycle
     ! (quick_qm_struct%o(:,:) = quick_qm_struct%oSave(:,:) above), which
     ! only gives the correct result if oSave holds the complete previous
     ! Fock matrix on every rank -- exactly as it naturally does on a
     ! single-GPU/non-MPI build. Without the broadcast, every rank's oSave
     ! held only that rank's own small partial slice, so the next cycle's
     ! deltaO restore + fresh per-rank delta build effectively double-counted
     ! each rank's own contribution once reduced, which is the root cause of
     ! the ~2x operator-trace divergence between GPU+MPI DnC and single-GPU.
     call MPI_BCAST(quick_qm_struct%o, nbasis*nbasis, mpi_double_precision, 0, quick_comm, quick_mpi_error)

     RECORD_TIME(timer_end%TEred)
     timer_cumer%TEred=timer_cumer%TEred+timer_end%TEred-timer_begin%TEred

#endif

     ! See this call's own header comment (above, where it used to sit,
     ! right after getCshellEriEnergy) for why it now runs here instead --
     ! after the %Eel ALLREDUCE above, not before it.
     if (quick_method%printEnergy .and. GPUUseCompactODirect) then
        call AddTwoElecEnergyFromCompact(GPUCompactOSaveBuf, GPUFragOffset)
     endif

     ! Save the fully-combined operator for the deltaO acceleration path's
     ! restore at the top of the next cycle. On an MPI build this is now
     ! the broadcast value above (correct on every rank); on a non-MPI
     ! build quick_qm_struct%o is already the complete Fock matrix, so this
     ! is unchanged from before.
     !
     ! Phase 5 (ideas/quick_dnc_100k_audit §18.20, 2026-12-18): under
     ! GPUUseCompactODirect, %oSave is never read back -- the restore this
     ! comment describes only happens in the %dft/else branches above
     ! (lines ~170-174), both skipped once GPUUseCompactODirect is true.
     ! Skip the write under that gate; same dead-work removal as %o's own
     ! reseed just above.
     if (.not. GPUUseCompactODirect) quick_qm_struct%oSave(:,:) = quick_qm_struct%o(:,:)

  return

  contains

  !-----------------------------------------------------------------
  ! Two-electron part of the DnC Fock build on one process: over the
  ! shell-pair list when it exists (built for DnC by the master), else
  ! the four loops over shells. With QUICK_PAIR_ERI_CHECK set in the
  ! environment, the four-loop result is computed as well and the
  ! largest difference printed, for validating the pair-list path.
  !-----------------------------------------------------------------
  subroutine dnc_two_electron_serial()
     integer :: ish_first, stat
     double precision :: t0, t1, t2
     double precision, allocatable :: obefore(:,:), oref(:,:)
     character(len=8) :: env
     logical :: check

     if (quick_spl%npair == 0) then
        if (.not. dense_prim_tables) then
           call PrtErr(iOutFile, 'DnC Fock build: empty shell-pair list and no dense tables')
           call quick_exit(iOutFile, 1)
        endif
        do ish_first = 1, jshell
           call getCshellEriDC(ish_first)
        enddo
        return
     endif

     call dnc_cfmm_check()

     call get_environment_variable('QUICK_PAIR_ERI_CHECK', env, status=stat)
     check = (stat == 0 .or. stat == -1)
     if (check) then
        allocate(obefore(nbasis,nbasis), oref(nbasis,nbasis))
        obefore = quick_qm_struct%o
        call cpu_time(t0)
        do ish_first = 1, jshell
           call getCshellEriDC(ish_first)
        enddo
        call cpu_time(t1)
        oref = quick_qm_struct%o
        quick_qm_struct%o = obefore
     endif

     call dnc_cfmm_begin()
     call dnc_screen_stats_begin()
     call getCshellEriDCPairs(1, 1)
     call dnc_screen_stats_end()
     call dnc_cfmm_end()

     if (check) then
        call cpu_time(t2)
        write(iOutFile,'(" PAIR ERI CHECK: max |F(pair list) - F(shell loops)| = ",es10.3, &
             &"   max |F| = ",es10.3,"   cpu s: shell loops ",f9.2,", pair list ",f9.2)') &
             maxval(abs(quick_qm_struct%o - oref)), maxval(abs(oref)), t1-t0, t2-t1
        deallocate(obefore, oref)
     endif
  end subroutine dnc_two_electron_serial


  !-----------------------------------------------------------------
  ! QUICK_CFMM (stage 3): far quartets are skipped in the real Fock
  ! build and their Coulomb part is added from the multipole far field.
  ! With the exchange safety on (default), a far quartet has no exchange
  ! because P is exactly zero between its atom groups; the largest |P|
  ! outside the density pattern is reported every cycle to confirm it.
  !-----------------------------------------------------------------
  ! QUICK_SCREEN_STATS: count what the pair-list loop visits and computes
  subroutine dnc_screen_stats_begin()
     use quick_dnc_screen_module, only: scr_stats, scr_n_visit, scr_n_schwarz, scr_n_comp, &
          scr_n_jonly, scr_n_konly, scr_n_both
     integer :: stat
     call get_environment_variable('QUICK_SCREEN_STATS', status=stat)
     scr_stats = (stat == 0 .or. stat == -1)
     scr_n_visit = 0; scr_n_schwarz = 0; scr_n_comp = 0
     scr_n_jonly = 0; scr_n_konly = 0; scr_n_both = 0
  end subroutine dnc_screen_stats_begin


  subroutine dnc_screen_stats_end()
     use quick_dnc_screen_module, only: scr_stats, scr_n_visit, scr_n_schwarz, scr_n_comp, &
          scr_n_jonly, scr_n_konly, scr_n_both
     if (.not. scr_stats) return
     write(iOutFile,'(" SCREEN STATS: kets visited ",i0,", pass Schwarz ",i0,", computed ",i0, &
          &" (Coulomb only ",i0,", exchange only ",i0,", both ",i0,")")') &
          scr_n_visit, scr_n_schwarz, scr_n_comp, scr_n_jonly, scr_n_konly, scr_n_both
  end subroutine dnc_screen_stats_end


  subroutine dnc_cfmm_begin()
     use quick_cfmm_module, only: cfmm_setup, cfmm_report_setup, cfmm_filter, cfmm_nquart, cfmm_ready, cfmm_stats_reset
     integer :: stat, ierr
     logical, save :: reported = .false., noted_off = .false.

     ! on with the input keyword CFMM (read once, broadcast to every MPI
     ! rank) or, for compatibility, the environment variable QUICK_CFMM
     call get_environment_variable('QUICK_CFMM', status=stat)
     cfmm_prod = quick_method%cfmm .or. (stat == 0 .or. stat == -1)
     if (.not. cfmm_prod) return
     ! CFMM serves closed-shell DnC HF single-point energies, built on the
     ! shell-pair list. Without the list (e.g. geometry optimizations), or
     ! with gradients/frequencies (computed from exact integrals), it is off.
     if (quick_spl%npair == 0 .or. quick_method%grad .or. quick_method%opt .or. quick_method%freq) then
        if (master .and. .not. noted_off) write(iOutFile,'(" CFMM: not used in this job (it serves", &
             &" divide and conquer HF single-point energies); exact integrals throughout")')
        noted_off = .true.
        cfmm_prod = .false.
        return
     endif
     ierr = 0
     call cfmm_setup(ierr)
     if (ierr /= 0) then
        call PrtErr(iOutFile, 'CFMM: setup failed (the order CFMM_L / QUICK_CFMM_L must be 0..20; or no spherical basis, CFMM_SPH)')
        call quick_exit(iOutFile, 1)
     endif
     if (.not. reported) then
        if (master) call cfmm_report_setup(iOutFile)
        if (master) call dump_subsystems()
        reported = .true.
     endif
     cfmm_nq0 = cfmm_nquart
     cfmm_filter = .true.
     call cfmm_stats_reset()
  end subroutine dnc_cfmm_begin

  ! diagnostic, with QUICK_CFMM_DUMP=1 (next to the CFMM dump files):
  ! cfmm_dnc.dat, one line per subsystem: k, number of atoms, then the
  ! atoms, core atoms given as negative numbers
  subroutine dump_subsystems()
     use quick_divcon_module, only: np, dcsub, dcsubn, dccore, dccoren
     integer :: st, k, i, a, u
     character(len=16) :: s
     call get_environment_variable('QUICK_CFMM_DUMP', s, status=st)
     if (st /= 0 .or. len_trim(s) == 0 .or. trim(s) == '0') return
     open(newunit=u, file='cfmm_dnc.dat', status='replace')
     do k = 1, np
        write(u,'(i8,i8)', advance='no') k, dcsubn(k)
        do i = 1, dcsubn(k)
           a = dcsub(k,i)
           if (any(dccore(k,1:dccoren(k)) == a)) a = -a
           write(u,'(i8)', advance='no') a
        enddo
        write(u,*)
     enddo
     close(u)
  end subroutine dump_subsystems


  subroutine dnc_cfmm_end()
     use quick_cfmm_module, only: cfmm_jfar, cfmm_filter, cfmm_nquart, cfmm_lmax, cfmm_pout, &
          cfmm_nint_node, cfmm_nint_atom, cfmm_ladapt, cfmm_nterm, cfmm_cost_full, cfmm_cost_used, cfmm_stats_print, &
          cfmm_stats, cfmm_st_n, cfmm_st_kb, cfmm_st_kmax
     use iso_fortran_env, only: int64
     double precision :: t0, t1
     integer, save :: ncall = 0
     integer :: stat, pcheck
     character(len=16) :: sval

     integer(kind=8) :: nq, nqsum
     character(len=24) :: cnq, cpout
#ifdef MPIV
     integer :: ierr
     integer(int64) :: stn(6)
     double precision :: stkb(2), stkm(2)
#endif

     if (.not. cfmm_prod) return
     cfmm_filter = .false.
     nq = cfmm_nquart - cfmm_nq0
     nqsum = nq
#if defined MPIV && !defined CUDA_MPIV && !defined HIP_MPIV
     ! each rank computed its share of the exact quartets
     if (bMPI) call MPI_REDUCE(nq, nqsum, 1, MPI_INTEGER8, MPI_SUM, 0, quick_comm, ierr)
     ! QUICK_CFMM_STATS: totals over the ranks (counters are reset each cycle)
     if (bMPI .and. cfmm_stats) then
        call MPI_REDUCE(cfmm_st_n, stn, 6, MPI_INTEGER8, MPI_SUM, 0, quick_comm, ierr)
        call MPI_REDUCE(cfmm_st_kb, stkb, 2, MPI_DOUBLE_PRECISION, MPI_SUM, 0, quick_comm, ierr)
        call MPI_REDUCE(cfmm_st_kmax, stkm, 2, MPI_DOUBLE_PRECISION, MPI_MAX, 0, quick_comm, ierr)
        if (master) then
           cfmm_st_n = stn
           cfmm_st_kb = stkb
           cfmm_st_kmax = stkm
        endif
     endif
#endif
     ! Every rank adds the far field of its own atoms' pairs to its part of
     ! the Fock matrix; the parts are summed with the Fock matrix afterwards.
     call dnc_cfmm_far()
     t0 = 0.0d0
     t1 = cfmm_tfar
     cfmm_far_done = .false.
     if (.not. master) return
     ! DCLOCALFOCK diagnostic, Track B.1 Stage 2 (see ideas/quick_dnc_
     ! 100k_audit): previously snapshotted O just before the direct
     ! cfmm_jfar call that used to live right here and isolated its
     ! contribution via CheckLocalFockStage2. Dropped during the upstream
     ! merge (2026-12-18) -- upstream moved the actual cfmm_jfar call into
     ! the new dnc_cfmm_far() (called earlier, on every rank, before the
     ! master-only return above), so there is no longer a before/after
     ! snapshot point in this subroutine to hang the diagnostic on. It was
     ! read-only and never wired to a real behavior change; revisit by
     ! porting it into dnc_cfmm_far() itself if it's needed again.

     ! |P| outside the density pattern (exactly 0 by construction): a dense
     ! nbasis^2 scan, so done in the first cycle only, or every cycle with
     ! QUICK_CFMM_PCHECK=1 (a nonzero value)
     ncall = ncall + 1
     pcheck = 0
     call get_environment_variable('QUICK_CFMM_PCHECK', sval, status=stat)
     if (stat == 0) read(sval, *, iostat=stat) pcheck
     if (ncall == 1 .or. pcheck /= 0) then
        write(cpout,'(es10.3)') cfmm_pout(quick_qm_struct%dense)
     else
        cpout = '(not checked)'
     endif
     write(cnq,'(i0)') nqsum
#if defined CUDA || defined CUDA_MPIV || defined HIP || defined HIP_MPIV
     if (quick_method%bGPU) cnq = 'on the GPU'
#endif
     write(iOutFile,'(" CFMM: exact quartets ",a,", far-field J cpu s ",f8.3, &
          &" (this rank: ",i0," box and ",i0," atom interactions), max |P| outside the density pattern = ",a)') &
          trim(cnq), t1 - t0, cfmm_nint_node, cfmm_nint_atom, trim(adjustl(cpout))
     call cfmm_stats_print(iOutFile)
     if (cfmm_ladapt .and. ncall == 1) write(iOutFile,'(" CFMM: order per term (QUICK_CFMM_LADAPT): ",i0, &
          &" terms on this rank at ",f5.1," % of the full-order cost")') cfmm_nterm, &
          100.0d0*dble(cfmm_cost_used)/dble(max(cfmm_cost_full,1_8))
  end subroutine dnc_cfmm_end


  !-----------------------------------------------------------------
  ! The far-field J of this cycle, added straight into the Fock matrix
  ! (no nbasis x nbasis temporary); once per cycle. Called by
  ! dnc_cfmm_end, or earlier, while the GPU kernels run (QUICK_CFMM_OVERLAP).
  !
  ! CFMM Option A extension (2026-12-19, ideas/quick_dnc_100k_audit §16):
  ! under GPUUseCompactODirect, %o is never a real persistent operator
  ! (Hcore-only, dead work -- see Phase 5's own comments above), so
  ! cfmm_jfar cannot write into it the way it does for the dense path.
  ! Give it a throwaway, zeroed dense scratch instead (discarded right
  ! after use -- exactly the "transient scratch" design from the audit
  ! doc's §16 Track B.1/B.2 redesign), slice its local-fragment-block
  ! pairs into the same flat compact layout GPUCompactOSaveBuf already
  ! uses (ScatterFarFieldToCompact, inidivcon.f90, loops every fragment
  ! globally, same as GatherCompactO), reduce that slice across ranks on
  ! its own (each rank only computed its own atoms' far-field pairs,
  ! same as the dense path -- dnc_cfmm_end's own comment), then fold the
  ! now-fully-reduced result onto GPUCompactOSaveBuf. Excluded under
  ! QUICK_CFMM_OVERLAP=1 (GPUUseCompactODirect's own gate,
  ! quick_divcon_module.f90) -- that mode calls this subroutine before
  ! this cycle's near-field SET/ADD has happened yet, which this timing
  ! assumes already done.
  !-----------------------------------------------------------------
  subroutine dnc_cfmm_far()
     use quick_cfmm_module, only: cfmm_jfar, cfmm_lmax, cfmm_nterm, cfmm_cost_full, cfmm_cost_used
     use quick_divcon_module, only: GPUCFMMFarCompactBuf
     double precision :: t0, t1
     double precision, allocatable :: oFarScratch(:,:)
     if (.not. cfmm_prod .or. cfmm_far_done) return
     cfmm_nterm = 0
     cfmm_cost_full = 0
     cfmm_cost_used = 0
     call cpu_time(t0)
     if (GPUUseCompactODirect) then
        allocate(oFarScratch(nbasis,nbasis))
        oFarScratch = 0.0d0
        call cfmm_jfar(quick_qm_struct%dense, cfmm_lmax, oFarScratch, add=.true.)
        call ScatterFarFieldToCompact(oFarScratch, GPUCFMMFarCompactBuf, GPUFragOffset)
        deallocate(oFarScratch)
#ifdef MPIV
        if (bMPI) then
           call MPI_ALLREDUCE(MPI_IN_PLACE, GPUCFMMFarCompactBuf(1:GPUFragOffset(np)), GPUFragOffset(np), &
              mpi_double_precision, MPI_SUM, quick_comm, quick_mpi_error)
        endif
#endif
        GPUCompactOSaveBuf(1:GPUFragOffset(np)) = GPUCompactOSaveBuf(1:GPUFragOffset(np)) + &
           GPUCFMMFarCompactBuf(1:GPUFragOffset(np))
     else
        call cfmm_jfar(quick_qm_struct%dense, cfmm_lmax, quick_qm_struct%o, add=.true.)
     endif
     call cpu_time(t1)
     cfmm_tfar = t1 - t0
     cfmm_far_done = .true.
  end subroutine dnc_cfmm_far


  ! QUICK_CFMM_OVERLAP=1 (default 0): far field on the CPU while the GPU
  ! computes the near field. Closed shell, CFMM on.
  logical function dnc_cfmm_overlap() result(yes)
     integer :: stat, v
     character(len=16) :: sval
     yes = .false.
     if (.not. cfmm_prod) return
     call get_environment_variable('QUICK_CFMM_OVERLAP', sval, status=stat)
     if (stat /= 0) return
     v = 0
     read(sval, *, iostat=stat) v
     yes = (stat == 0 .and. v /= 0)
  end function dnc_cfmm_overlap


  !-----------------------------------------------------------------
  ! QUICK_CFMM on the GPU: the kernels read an atom-pair near mask (one
  ! bit per atom pair, uploaded once) and skip a quartet whose two home
  ! atoms (the atoms of the first shell of each pair) are far apart --
  ! exactly the quartets the CPU pair-list loop leaves out.
  !-----------------------------------------------------------------
  subroutine dnc_cfmm_gpu_mask(on)
#if defined CUDA || defined CUDA_MPIV || defined HIP || defined HIP_MPIV
     use quick_cfmm_module, only: cfmm_near_mask
#endif
     logical, intent(in) :: on
#if defined CUDA || defined CUDA_MPIV || defined HIP || defined HIP_MPIV
     integer, allocatable :: mask(:)
     integer :: nwords, ion

     if (.not. cfmm_prod) return
     ion = merge(1, 0, on)
     call gpu_set_cfmm(ion)
     if (on .and. ion == 0) then
        ! no mask on this GPU yet: upload it once
        call cfmm_near_mask(mask, nwords)
        call gpu_upload_cfmm_near(mask, nwords)
        deallocate(mask)
        ion = 1
        call gpu_set_cfmm(ion)
        if (ion == 0) then
           call PrtErr(iOutFile, 'QUICK_CFMM: the near mask could not be set on the GPU')
           call quick_exit(iOutFile, 1)
        endif
     endif
#else
     if (on) continue
#endif
  end subroutine dnc_cfmm_gpu_mask


  !-----------------------------------------------------------------
  ! QUICK_CFMM_CHECK: validate the multipole far field (CFMM stages 1-2).
  ! From the density of this cycle, builds the exact Coulomb matrix J
  ! (pair-list build with the exchange coefficient set to zero), the
  ! exact J of the near quartets only, and the far-field J from
  ! multipoles at several truncation orders, and prints how far the
  ! multipole far field is from the exact far field. Restores o and the
  ! exchange coefficient, so the SCF is not affected.
  !-----------------------------------------------------------------
  subroutine dnc_cfmm_check()
     use quick_cfmm_module, only: cfmm_setup, cfmm_report_setup, cfmm_jfar, cfmm_filter, &
          cfmm_nquart, cfmm_lmax, cfmm_sph, cfmm_hred
     use quick_basis_module, only: quick_basis
     use iso_fortran_env, only: int64
     integer :: stat, ierr, lt, i, j
     integer(int64) :: nq0, nq_all, nq_near
     double precision, allocatable :: o0(:,:), jex(:,:), jnear(:,:), jfex(:,:), jmp(:,:)
     double precision :: xsave, t0, t1, t2, t3, t4, ejfar, de, dmax, dout
     logical, allocatable :: infpat(:,:)
     logical, save :: reported = .false.
     integer, save :: ndone = 0
     integer :: nmax
     character(len=16) :: sval

     call get_environment_variable('QUICK_CFMM_CHECK', status=stat)
     if (.not.(stat == 0 .or. stat == -1)) return
     ! QUICK_CFMM_NCHECK: check only the first n SCF cycles (default: all)
     nmax = huge(1)
     call get_environment_variable('QUICK_CFMM_NCHECK', sval, status=stat)
     if (stat == 0) read(sval,*,iostat=stat) nmax
     if (ndone >= nmax) return
     ndone = ndone + 1
     ierr = 0
     call cfmm_setup(ierr)
     if (ierr /= 0) then
        write(iOutFile,'(" CFMM CHECK: setup failed (QUICK_CFMM_L must be 0..20; or no spherical basis, CFMM_SPH)")')
        return
     endif
     if (.not. reported) then
        call cfmm_report_setup(iOutFile)
        reported = .true.
     endif

     allocate(o0(nbasis,nbasis), jex(nbasis,nbasis), jnear(nbasis,nbasis), &
              jfex(nbasis,nbasis), jmp(nbasis,nbasis))
     o0 = quick_qm_struct%o
     xsave = quick_method%x_hybrid_coeff
     quick_method%x_hybrid_coeff = 0.0d0

     nq0 = cfmm_nquart
     call cpu_time(t0)
     call getCshellEriDCPairs(1, 1)
     call cpu_time(t1)
     nq_all = cfmm_nquart - nq0
     jex = quick_qm_struct%o - o0
     quick_qm_struct%o = o0

     cfmm_filter = .true.
     nq0 = cfmm_nquart
     call getCshellEriDCPairs(1, 1)
     call cpu_time(t2)
     nq_near = cfmm_nquart - nq0
     cfmm_filter = .false.
     jnear = quick_qm_struct%o - o0
     quick_qm_struct%o = o0
     quick_method%x_hybrid_coeff = xsave

     ! the digestion's lower triangle is authoritative (copySym copies it up)
     do j = 1, nbasis
        do i = 1, j-1
           jex(i,j) = jex(j,i)
           jnear(i,j) = jnear(j,i)
        enddo
     enddo
     jfex = jex - jnear
     ejfar = 0.5d0 * sum(quick_qm_struct%dense * jfex)

     ! Compare only on the Fock pattern, the blocks the subsystems read.
     ! Elsewhere plain DnC never computes J (no subsystem uses it), while
     ! the multipoles do; those elements are reported separately.
     call dnc_patterns_setup()
     allocate(infpat(nbasis,nbasis))
     do j = 1, nbasis
        do i = 1, nbasis
           infpat(i,j) = dnc_pattern_find(patF, patF%ao_atom(i), patF%ao_atom(j)) > 0
        enddo
     enddo

     write(iOutFile,'(" CFMM CHECK: quartets exact ",i0,", near ",i0," (",f6.2," % moved to the far field)", &
          &"   max |J| = ",es10.3,", max |J far| = ",es10.3,", E_J far = ",es12.5," Ha", &
          &"   cpu s: exact J ",f8.2,", near J ",f8.2,"   density = ",a)') &
          nq_all, nq_near, 100.0d0*dble(nq_all-nq_near)/dble(max(nq_all,1_int64)), &
          maxval(abs(jex)), maxval(abs(jfex)), ejfar, t1-t0, t2-t1, trim(merge('delta P','P      ',deltaO))
     do lt = 0, cfmm_lmax, 2
        call cpu_time(t3)
        call cfmm_jfar(quick_qm_struct%dense, lt, jmp)
        call cpu_time(t4)
        dmax = maxval(abs(jmp - jfex), mask=infpat)
        dout = maxval(abs(jmp - jfex), mask=.not.infpat)
        de = 0.5d0 * sum(quick_qm_struct%dense * (jmp - jfex))
        write(iOutFile,'(" CFMM CHECK:   L = ",i2,"   max |J far(multipole) - J far(exact)| = ",es10.3, &
             &" on the Fock pattern (",es9.2," on unused elements)   energy error = ",es11.3, &
             &" Ha (",es10.3," kcal/mol)   cpu s ",f8.3)') &
             lt, dmax, dout, de, de*627.5095d0, t4-t3
     enddo
     ! spherical stored moments: the same far field from the Cartesian moments
     if (cfmm_sph) then
        block
           double precision, allocatable :: jc(:,:), js(:,:)
           allocate(jc(nbasis,nbasis), js(nbasis,nbasis))
           call cfmm_jfar(quick_qm_struct%dense, cfmm_lmax, jc, cart=.true.)
           call cfmm_jfar(quick_qm_struct%dense, cfmm_lmax, js)
           write(iOutFile,'(" CFMM CHECK:   spherical vs Cartesian far field, L = ",i0,": max difference ",es10.3, &
                &" (max |J far| ",es10.3,")")') cfmm_lmax, maxval(abs(js - jc)), maxval(abs(jc))
           deallocate(jc, js)
        end block
     endif
     ! harmonic-reduced interactions: the same far field with the full ones
     if (cfmm_hred) then
        block
           double precision, allocatable :: jc(:,:), js(:,:)
           double precision :: tc0, tc1, ts0, ts1
           allocate(jc(nbasis,nbasis), js(nbasis,nbasis))
           cfmm_hred = .false.
           call cpu_time(tc0)
           call cfmm_jfar(quick_qm_struct%dense, cfmm_lmax, jc)
           call cpu_time(tc1)
           cfmm_hred = .true.
           call cpu_time(ts0)
           call cfmm_jfar(quick_qm_struct%dense, cfmm_lmax, js)
           call cpu_time(ts1)
           write(iOutFile,'(" CFMM CHECK:   harmonic-reduced vs full interactions, L = ",i0,": max difference ",es10.3, &
                &" (max |J far| ",es10.3,"); cpu s full ",f8.3,", reduced ",f8.3)') cfmm_lmax, maxval(abs(js - jc)), &
                maxval(abs(jc)), tc1 - tc0, ts1 - ts0
           deallocate(jc, js)
        end block
     endif
     ! where the largest difference sits (last order)
     block
        integer :: loc(2)
        loc = maxloc(abs(jmp - jfex), mask=infpat)
        write(iOutFile,'(" CFMM CHECK:   largest difference on the Fock pattern at (",i0,",",i0,"), atoms ",i0," and ",i0, &
             &": J far exact ",es12.4,", multipole ",es12.4,", J exact total ",es12.4,", P there ",es12.4)') &
             loc(1), loc(2), quick_basis%ncenter(loc(1)), quick_basis%ncenter(loc(2)), &
             jfex(loc(1),loc(2)), jmp(loc(1),loc(2)), jex(loc(1),loc(2)), quick_qm_struct%dense(loc(1),loc(2))
     end block
     deallocate(o0, jex, jnear, jfex, jmp, infpat)
  end subroutine dnc_cfmm_check

  end subroutine scf_operatordc
