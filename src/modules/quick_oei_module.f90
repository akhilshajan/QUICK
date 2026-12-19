#include "util.fh"
!---------------------------------------------------------------------!
! Created by Madu Manathunga on 03/24/2021                            !
!                                                                     !
! Previous contributors: Yipu Miao, Xio He, Alessandro Genoni,        !
!                         Ken Ayers & Ed Brothers                     !
!                                                                     !
! Copyright (C) 2021-2022 Merz lab                                    !
! Copyright (C) 2021-2022 Götz lab                                    !
!                                                                     !
! This Source Code Form is subject to the terms of the Mozilla Public !
! License, v. 2.0. If a copy of the MPL was not distributed with this !
! file, You can obtain one at http://mozilla.org/MPL/2.0/.            !
!_____________________________________________________________________!

!---------------------------------------------------------------------!
! This module contains all one electron integral (oei) & oei gradient !
! code.                                                               !
!---------------------------------------------------------------------!

module quick_oei_module

  implicit none
  private

  public :: get1eEnergy, get1e, attrashellopt, ekinetic, kineticO, attrashell
  public :: bCalc1e
  ! Exposed temporarily to verify a hypothesis for the §18.4 stage-1
  ! diagnostic's RESIDUEBASIS mismatch (ideas/quick_dnc_100k_audit): see
  ! BuildLocalOneElecDense's use of these in inidivcon.f90.
  public :: gapI, gapJ, gapVal, gapN

  logical :: bCalc1e = .false.

  ! TEMP DIAGNOSTIC (remove once the MPI reseed-scatter bug is found): saved
  ! copy of %o's trace right after the one-time build (already proven
  ! correct -- cycle 1 matches baseline bit-for-bit), to diff the MPI
  ! reseed scatter's reconstruction against on its first use (cycle 2).
  double precision :: diagMpiOTrRef = 0.0d0
  logical :: diagMpiOChecked = .false.

  ! Moved up from get1e's own local (save) declarations so BuildLocalOneElecDense
  ! (inidivcon.f90) can read them too -- see this module's public list above and
  ! get1e's gap-pair cache/restore comment, below, for what these hold. Module
  ! scope has the same persist-across-calls behavior the old local `save` gave,
  ! just visible outside get1e as well.
  logical, allocatable :: gapCovered(:,:)
  integer, allocatable :: gapI(:), gapJ(:)
  double precision, allocatable :: gapVal(:)
  integer :: gapN = 0

contains

#define OEI
#include "./include/attrashell.fh"
#undef OEI

  !------------------------------------------------
  ! get1eEnergy
  !------------------------------------------------
   subroutine get1eEnergy(deltaO)
      !------------------------------------------------
      ! This subroutine is to get 1e integral
      !------------------------------------------------
      use quick_calculated_module, only: quick_qm_struct
      use quick_method_module,only: quick_method
      use quick_timer_module, only:timer_begin, timer_end, timer_cumer
      use quick_basis_module, only: quick_basis, nbasis
      ! DCLOCAL phase 3 (oneElecO) (ideas/quick_dnc_100k_audit): reconstructs
      ! a *temporary* dense oneElecO from OneDCSub (same invOneEOverlap
      ! scatter as get1e's %o reseed), then reuses the existing
      ! sum2mat(dense, oneElecO) formula exactly as the non-skip path below.
      ! A Pdcsub-based fragment-local Tr(D.H) (this subroutine's earlier
      ! approach, mirroring fermiSCF's Tr(P.S)) is wrong here: %dense does
      ! not always hold the full density -- under deltaO ("DIIS ON THE
      ! DENSITY RESIDUAL") it holds only the density's incremental change,
      ! and E1e is deliberately not reset that cycle (see the deltaO check
      ! below) so it accumulates just that increment's contribution. Pdcsub
      ! is always the FULL fragment density (needed for Fermi-level
      ! search), never a residual, so a Pdcsub-based trace always added the
      ! full Tr(P.H) contribution regardless of deltaO -- compounding an
      ! extra full (and large) term on top of an already-correct E1e every
      ! deltaO cycle, which was exactly the ~5e4 Ha-per-cycle runaway this
      ! replaced. Reconstructing a real dense array keeps the original
      ! formula's exact semantics no matter what %dense holds; it is a
      ! transient workspace (deallocated on return), not a permanent cache.
      use quick_divcon_module, only: np, dcsubn, dcsub, OneDCSub, DCLogic, invOneEOverlap, &
          mpi_dc_fragn, mpi_dc_frag
#if defined(MPIV)
      use quick_mpi_module, only: bMPI, quick_comm_rank, quick_comm, quick_mpi_error
      use mpi
#endif

      implicit none

      logical, intent(in) :: deltaO
      double precision :: sum2mat
      logical :: dcLocalSkipOne
      integer :: itt, jtt, jtt2, ifrag, Iblockatom, Jblockatom, itemp, jtemp
      integer :: Kstart1, Kstart2, myrank

      ! CFMM allowed here (Phase 4 groundwork, ideas/quick_dnc_100k_audit):
      ! Hcore is kinetic + nuclear attraction, entirely one-electron physics
      ! -- CFMM only ever touches the two-electron far-field J, added later
      ! in dnc_cfmm_end. Nothing in this reconstruction reads or writes
      ! anything CFMM-related, confirmed by grep (no oneElecO reference
      ! anywhere in quick_cfmm_module.f90), so excluding cfmm here was
      ! conservative inheritance from Phase 1's gate list, not a real
      ! dependency.
      dcLocalSkipOne = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
          .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
          .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
          .not.quick_method%sadmo .and. &
          .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
          .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

     RECORD_TIME(timer_begin%tE)

     if(.not. deltaO) quick_qm_struct%E1e=0.0d0

     if (.not. dcLocalSkipOne) then
        quick_qm_struct%E1e=quick_qm_struct%E1e+sum2mat(quick_qm_struct%dense,quick_qm_struct%oneElecO,nbasis)
     else
        block
           double precision, allocatable :: tempOneE(:,:)
           allocate(tempOneE(nbasis,nbasis))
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
                       if(DCLogic(jtt,jtt2,ifrag).eq.0)then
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
           ! No reduce here, by design -- tempOneE is left as each rank's own
           ! PARTIAL (non-overlapping-fragment) reconstruction, exactly like
           ! %oneElecO in the non-skip formula just above: that array is only
           ! ever built as each rank's own partial slice too (get1e's
           ! one-time build, no consolidating reduce), so
           ! sum2mat(dense, oneElecO) there already yields a partial
           ! contribution per rank, which some later outer reduce on
           ! Eel/E1e is relied upon to sum into the correct total. An
           ! earlier version of this block internally reduced tempOneE to a
           ! complete, identical copy on every rank first, so that reduce
           ! then summed nranks complete copies instead of nranks
           ! complementary partial ones -- see quick_oei_module.f90's get1e
           ! %o reseed scatter above for the full writeup of that bug
           ! (Trp-cage cudampi -np 2, job 7497025).
           quick_qm_struct%E1e = quick_qm_struct%E1e + sum2mat(quick_qm_struct%dense, tempOneE, nbasis)
           deallocate(tempOneE)
        end block
     endif


     if (quick_method%unrst) then
       quick_qm_struct%E1e = quick_qm_struct%E1e+sum2mat(quick_qm_struct%denseb,quick_qm_struct%oneElecO,nbasis)
     endif

     quick_qm_struct%Eel=quick_qm_struct%E1e

     RECORD_TIME(timer_end%tE)
     timer_cumer%TE=timer_cumer%TE+timer_end%TE-timer_begin%TE

  end subroutine get1eEnergy

subroutine get1e(deltaO)
   use quick_basis_module, only: nbasis, jshell, quick_basis
   use quick_timer_module, only: timer_begin, timer_end, timer_cumer
   use quick_calculated_module, only: quick_qm_struct
   use quick_method_module, only: quick_method
   use quick_files_module, only: iOutFile
   ! DCLOCAL phase 3 (oneElecO) (ideas/quick_dnc_100k_audit): quick_divcon_module
   ! has no use statements of its own, so this introduces no cycle.
   use quick_divcon_module, only: np, dcsubn, dcsub, OneDCSub, DCLogic, invOneEOverlap, &
       mpi_dc_fragn, mpi_dc_frag, GPUUseCompactODirect
#if defined(GPU) || defined(MPIV_GPU)
   ! For the compact per-fragment operator gather below.
   use quick_divcon_module, only: GPUUseCompactO, GPUCompactOBuf, GPUFragOffset
#endif
#ifdef CEW
   use quick_cew_module, only : quick_cew, quick_cew_prescf
#endif
   use quick_mpi_module, only: master
#if defined(MPIV)
   use quick_basis_module, only: mpi_nbasis, mpi_nbasisn, mpi_jshell, mpi_jshelln
   use quick_mpi_module, only: bMPI, quick_comm_rank, MIN_1E_MPI_BASIS, quick_comm, quick_mpi_error
   use mpi
#endif

   implicit none

   integer :: Ibas, IIsh, JJsh, i

   double precision :: temp2d(nbasis,nbasis)
   double precision :: trhc
   logical, intent(in) :: deltaO

   ! DCLOCAL phase 3 (oneElecO) (ideas/quick_dnc_100k_audit): same gate as
   ! quick_calculated_module.f90's dcLocalSkipOne. %oneElecO is never
   ! allocated under this gate (allocate_quick_qm_struct) -- OneDCSub,
   ! extracted from the one-time %o build via Onedivided (inidivcon.f90),
   ! is the only cache, and the per-cycle %o reseed below scatters it back
   ! into dense %o instead of copying from %oneElecO.
   logical :: dcLocalSkipOne
   integer :: itt, jtt, jtt2, ifrag, Iblockatom, Jblockatom, itemp, jtemp
   integer :: Kstart1, Kstart2, myrank
   ! DCLOCAL phase 3 (oneElecO): the %o reseed's DCLogic==0 coverage is not
   ! exhaustive -- a pair of atoms with no fragment that covers both as
   ! "core" (no shared buffer) has no OneDCSub source at all, yet Hcore has
   ! no locality cutoff the way the density matrix does, so such a pair can
   ! have a small but genuinely nonzero value (confirmed empirically). The caller (scf_operatordc)
   ! unconditionally zeroes %o every cycle before calling get1e, so %o
   ! itself can't be relied on to still hold these values by the time the
   ! reseed runs -- cache them here, once, at the one-time dense build, and
   ! restore them after every reseed's reconstruction loop. Hcore doesn't
   ! depend on density, so a value cached here never goes stale.
   ! (gapCovered/gapI/gapJ/gapVal/gapN moved to this module's specification
   ! section, above -- same persistence, now also visible to BuildLocalOneElecDense.)
   integer :: gtt, gjtt, gjtt2, gIb, gJb, gi, gj, gn

   ! CFMM allowed here -- see get1eEnergy's dcLocalSkipOne comment above for
   ! why (Hcore is one-electron-only physics, orthogonal to CFMM's far-field
   ! J term; confirmed by grep, no oneElecO reference anywhere in
   ! quick_cfmm_module.f90).
   dcLocalSkipOne = quick_method%DivCon .and. quick_method%densdiis .and. quick_method%dcLocal .and. &
       .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
       .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
       .not.quick_method%sadmo .and. &
       .not.(quick_method%MFCC .and. quick_method%mfccpure) .and. &
       .not.quick_method%unrst .and. .not.quick_method%dipole .and. .not.quick_method%writeqmdata

   !------------------------------------------------
   ! This subroutine is to obtain Hcore, and store it
   ! to oneElecO so we don't need to calculate it repeatly for
   ! every scf cycle
   !------------------------------------------------


#ifdef MPIV
   if ((.not.bMPI).or.(nbasis.le.MIN_1E_MPI_BASIS)) then
#endif

     if (master) then
       RECORD_TIME(timer_begin%T1e)
       if(bCalc1e) then

         !=================================================================
         ! Step 1. evaluate 1e integrals
         !-----------------------------------------------------------------
         ! The first part is kinetic part
         ! O(I,J) =  F(I,J) = "KE(I,J)" + IJ
         !-----------------------------------------------------------------
         RECORD_TIME(timer_begin%T1eT)
         do Ibas=1,nbasis
            call kineticO(Ibas)
         enddo
         RECORD_TIME(timer_end%T1eT)


         !-----------------------------------------------------------------
         ! The second part is attraction part
         !-----------------------------------------------------------------
         RECORD_TIME(timer_begin%T1eV)

#if defined(GPU)
         if(.not. quick_method%hasF) then
           call gpu_get_oei(quick_qm_struct%o)

           ! With the compact per-fragment operator, gpu_get_oei leaves the
           ! attraction term in that buffer instead of folding it into o: a
           ! basis pair shared by several fragments sits in each of their
           ! blocks with the same value, so it has to be read back by
           ! assignment rather than summed, which is what GatherCompactO does.
           !
           ! This has to happen here and not in the caller. The lines just
           ! below cache o as oneElecO, and every later SCF cycle restores
           ! Hcore from that cache rather than recomputing it, so an attraction
           ! term gathered any later would be missing from the operator for the
           ! whole run -- silently, since the result is simply a Fock matrix
           ! with no nuclear attraction.
           if (GPUUseCompactO) then
              call gpu_download_compact_o(GPUCompactOBuf)
              call GatherCompactO(GPUCompactOBuf, GPUFragOffset)
           endif
         else

           do IIsh=1,jshell
              do JJsh=IIsh,jshell
                 call attrashell(IIsh,JJsh)
              enddo
           enddo
         endif
#else
         do IIsh=1,jshell
            do JJsh=IIsh,jshell
               call attrashell(IIsh,JJsh)
            enddo
         enddo
#endif

         RECORD_TIME(timer_end%T1eV)

         timer_cumer%T1eT=timer_cumer%T1eT+timer_end%T1eT-timer_begin%T1eT
         timer_cumer%T1eV=timer_cumer%T1eV+timer_end%T1eV-timer_begin%T1eV

#ifdef CEW
         if ( quick_cew%use_cew ) then

            RECORD_TIME(timer_begin%Tcew)

            call quick_cew_prescf()

            RECORD_TIME(timer_end%Tcew)

            timer_cumer%Tcew=timer_cumer%Tcew+timer_end%Tcew-timer_begin%Tcew

         end if
#endif

         call copySym(quick_qm_struct%o,nbasis)

         ! DCLOCAL phase 3 (oneElecO): under the skip gate, OneDCSub
         ! (extracted from %o, which holds the same values %oneElecO
         ! would) is the only cache -- %oneElecO is never allocated.
         if (.not. dcLocalSkipOne) then
            quick_qm_struct%oneElecO(:,:) = quick_qm_struct%o(:,:)
         else
            call Onedivided
         endif

         ! Hcore is kinetic energy plus nuclear attraction. The kinetic part is
         ! positive definite and the attraction is what makes a molecule bind,
         ! so the trace of the sum is negative for any real system -- strongly
         ! so, since the core functions sit deep. A non-negative trace means
         ! the attraction is absent or wrong, not that the molecule is unusual.
         !
         ! That is worth testing because the two halves are computed by
         ! different code on different hardware: the kinetic part always on the
         ! host, the attraction through gpu_get_oei on a GPU build and through
         ! attrashell otherwise. If the GPU path returns nothing, the operator
         ! silently becomes kinetic only -- positive definite, so every orbital
         ! energy comes out positive and the energy with it, which is a long way
         ! downstream from the cause.
         trhc = 0.0d0
         do i = 1, nbasis
            trhc = trhc + quick_qm_struct%o(i,i)
         enddo
         if (trhc .ge. 0.0d0) then
            call PrtWrn(iOutFile,'The one-electron matrix has a non-negative trace.')
            write(iOutFile,'("|          trace(Hcore) = ",es16.8," over ",i0," basis functions.")') &
                  trhc, nbasis
            write(iOutFile,'("|          Hcore is kinetic plus nuclear attraction, so this trace")')
            write(iOutFile,'("|          cannot be positive for a real molecule. The attraction")')
            write(iOutFile,'("|          term is missing or wrong; on a GPU build it comes from")')
            write(iOutFile,'("|          gpu_get_oei, on a CPU build from attrashell.")')
            write(iOutFile,'(a)')
            call flush(iOutFile)
         endif

         if (quick_method%debug) then
                write(iOutFile,*) "ONE ELECTRON MATRIX"
                write(iOutFile,'(" trace(Hcore) = ",es16.8)') trhc
                call PriSym(iOutFile,nbasis,quick_qm_struct%o,'f14.8')
         endif

         ! DCLOCALH1E diagnostic, Track B.2 Stage 1 (see
         ! ideas/quick_dnc_100k_audit): read-only, changes no SCF output.
         ! Runs once per job, right when oneElecO is cached -- see
         ! CheckLocalH1EStage1's header comment for why. Excluded under
         ! dcLocalSkipOne: it reads dense %oneElecO as ground truth, which
         ! is never allocated once the real skip is active.
         if (quick_method%dcLocalH1e .and. quick_method%DivCon .and. quick_method%densdiis .and. &
             .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
             .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
             .not. dcLocalSkipOne) then
            call CheckLocalH1EStage1
         endif

         ! DCLOCAL phase 3 (oneElecO): the %o reseed's DCLogic==0 coverage
         ! (same traversal it uses to scatter OneDCSub back) is not
         ! exhaustive -- a pair of atoms with no fragment that covers both
         ! as "core" (no shared buffer) has no OneDCSub source at all, yet
         ! Hcore has no locality cutoff the way the density matrix does, so
         ! such a pair can be genuinely nonzero here (confirmed empirically:
         ! ~3.5e-12 relative of sum(o**2) outside this coverage for Trp-cage
         ! RESIDUEBASIS). Cache
         ! those pairs' correct values here, once, at this one-time dense
         ! build -- the reseed below restores them after its reconstruction
         ! loop, since %o itself can't be trusted to still hold them (the
         ! caller, scf_operatordc, zeroes %o every cycle before calling
         ! get1e).
         if (dcLocalSkipOne) then
            if (.not. allocated(gapCovered)) allocate(gapCovered(nbasis,nbasis))
            gapCovered = .false.
            do gtt=1,np
               do gjtt=1,dcsubn(gtt)
                  gIb=dcsub(gtt,gjtt)
                  do gjtt2=1,dcsubn(gtt)
                     gJb=dcsub(gtt,gjtt2)
                     if (DCLogic(gjtt,gjtt2,gtt).eq.0) then
                        do gi=quick_basis%first_basis_function(gIb),quick_basis%last_basis_function(gIb)
                           do gj=quick_basis%first_basis_function(gJb),quick_basis%last_basis_function(gJb)
                              gapCovered(gi,gj) = .true.
                           enddo
                        enddo
                     endif
                  enddo
               enddo
            enddo
            gapN = count(.not. gapCovered)
            if (allocated(gapI)) deallocate(gapI, gapJ, gapVal)
            allocate(gapI(gapN), gapJ(gapN), gapVal(gapN))
            gn = 0
            do gi=1,nbasis
               do gj=1,nbasis
                  if (.not. gapCovered(gi,gj)) then
                     gn = gn + 1
                     gapI(gn) = gi
                     gapJ(gn) = gj
                     gapVal(gn) = quick_qm_struct%o(gi,gj)
                  endif
               enddo
            enddo
            deallocate(gapCovered)
         endif

         bCalc1e=.false.

       else
         if (.not. deltaO) then
            if (.not. dcLocalSkipOne) then
               quick_qm_struct%o(:,:)=quick_qm_struct%oneElecO(:,:)
            else
               ! Scatter OneDCSub back into dense %o, same itt/jtt/jtt2/
               ! DCLogic traversal as the density reassembly in
               ! dnc_scf.f90, but weighted by invOneEOverlap, not
               ! invDCOverlap -- OneDCSub is bit-identical across every
               ! covering fragment (unlike Pdcsub, which is genuinely
               ! fragment-local), so reconstructing it exactly needs a
               ! weight that sums to 1 over exactly the DCLogic==0
               ! occurrences summed here, which is what invOneEOverlap is
               ! built to do (BuildOneEWeight, inidivcon.f90) -- invDCOverlap
               ! is normalized for a different sum (density's own, which
               ! also includes core-buffer occurrences) and under-weights
               ! this one. This branch (unlike the MPI-distributed one
               ! below) only ever runs on master, covering every fragment
               ! itself -- no cross-rank distribution or reduction here.
               ! Plain overwrite, no weighting, no summation: OneDCSub is
               ! bit-identical across every covering fragment for a given
               ! (itemp,jtemp) (Onedivided just copies the same %o(itemp,jtemp)
               ! into each fragment's block, no arithmetic involved), so
               ! whichever fragment's block is read last writes the exact
               ! same value as every other -- no need to weight by
               ! invOneEOverlap and sum over occurrences at all. The old
               ! weighted-sum, while mathematically equal to this (weights
               ! summing to exactly 1 over the DCLogic==0 occurrences), added
               ! floating-point terms in a different order than baseline's
               ! plain dense copy (quick_qm_struct%o(:,:)=quick_qm_struct%oneElecO(:,:)
               ! above), introducing a ~1e-12-relative perturbation in %o.
               !
               ! Deliberately no zero-init here (unlike the density
               ! reassembly in dnc_scf.f90, which legitimately needs one):
               ! the DCLogic==0 coverage this loop scatters from is not
               ! exhaustive -- a pair of atoms with no fragment that covers
               ! both as "core" (no shared buffer) has no OneDCSub source at
               ! all, yet Hcore has no locality cutoff the way the density
               ! matrix does, so such a pair can have a small but genuinely
               ! nonzero value (confirmed: ~3.5e-12 relative of sum(o**2)
               ! sits outside this coverage). %o already holds the correct dense value for
               ! every pair, gaps included, from the one-time bCalc1e build
               ! above -- Hcore doesn't depend on density, so it never needs
               ! to change -- and this loop only overwrites the pairs it
               ! actually covers, so leaving the rest untouched preserves
               ! their only correct value instead of discarding it.
               !
               ! DCLOCAL (ideas/quick_dnc_100k_audit, 2026-12-18): skipped
               ! entirely under GPUUseCompactODirect -- this scatter exists
               ! only to feed Odivided's direct read of dense %o
               ! (dnc_scf.f90's "else" branch, used when GPUUseCompactO is
               ! false or any of the other GPUUseCompactODirect conditions
               ! fail -- DFT, CFMM, MPI, etc., all still routed through
               ! Odivided and genuinely need this). Once
               ! GPUUseCompactODirect is true, OdcsubFromCompact is called
               ! instead and reads OneDCSub(li,lj,ifrag) directly -- same
               ! data this loop would scatter, no reconstruction needed.
               if (.not. GPUUseCompactODirect) then
                  do itt=1,np
                     ifrag=itt
                     Kstart1=0
                     do jtt=1,dcsubn(itt)
                        Iblockatom=dcsub(itt,jtt)
                        do itemp=quick_basis%first_basis_function(Iblockatom),quick_basis%last_basis_function(Iblockatom)
                           Kstart2=0
                           do jtt2=1,dcsubn(itt)
                              Jblockatom=dcsub(itt,jtt2)
                              if(DCLogic(jtt,jtt2,ifrag).eq.0)then
                                 do jtemp=quick_basis%first_basis_function(Jblockatom),quick_basis%last_basis_function(Jblockatom)
                                    quick_qm_struct%o(itemp,jtemp) = &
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
                  ! Restore the pairs the reconstruction above has no source
                  ! for at all (see gapI/gapJ/gapVal's cache comment, above).
                  do gn=1,gapN
                     quick_qm_struct%o(gapI(gn),gapJ(gn)) = gapVal(gn)
                  enddo
               endif
            endif
         endif
       endif
       RECORD_TIME(timer_end%t1e)

       timer_cumer%T1e=timer_cumer%T1e+timer_end%T1e-timer_begin%T1e
       timer_cumer%TOp = timer_cumer%TOp+timer_end%T1e-timer_begin%T1e
       timer_cumer%TSCF = timer_cumer%TSCF+timer_end%T1e-timer_begin%T1e

     endif

#ifdef MPIV
   else
    RECORD_TIME(timer_begin%t1e)
    if(bCalc1e) then

      !------- MPI/ ALL NODES -------------------

      !=================================================================
      ! Step 1. evaluate 1e integrals
      ! This job is only done on master node since it won't cost much resource
      ! and parallel will even waste more than it saves
      !-----------------------------------------------------------------
      ! The first part is kinetic part
      ! O(I,J) =  F(I,J) = "KE(I,J)" + IJ
      !-----------------------------------------------------------------
      RECORD_TIME(timer_begin%T1eT)

      do i=1,mpi_nbasisn(quick_comm_rank)
         Ibas=mpi_nbasis(quick_comm_rank,i)
         call kineticO(Ibas)
      enddo
      RECORD_TIME(timer_end%T1eT)

      !-----------------------------------------------------------------
      ! The second part is attraction part
      !-----------------------------------------------------------------
      RECORD_TIME(timer_begin%T1eV)

#if defined(MPIV_GPU)
      if(.not. quick_method%hasF) then
        call gpu_get_oei(quick_qm_struct%o)

        ! Same as the serial branch above: with the compact per-fragment
        ! operator, gpu_get_oei leaves the attraction term in oCompact
        ! instead of folding it into o, so it has to be gathered back
        ! explicitly. This call was missing from this MPI-specific branch,
        ! which left quick_qm_struct%o kinetic-only (no nuclear attraction)
        ! for every MPI+GPU+compact-O run.
        if (GPUUseCompactO) then
           call gpu_download_compact_o(GPUCompactOBuf)
           call GatherCompactO(GPUCompactOBuf, GPUFragOffset)
        endif
      else
        do i=1,mpi_jshelln(quick_comm_rank)
           IIsh=mpi_jshell(quick_comm_rank,i)
           do JJsh=IIsh,jshell
              call attrashell(IIsh,JJsh)
           enddo
        enddo
      endif
#else
      do i=1,mpi_jshelln(quick_comm_rank)
         IIsh=mpi_jshell(quick_comm_rank,i)
         do JJsh=IIsh,jshell
            call attrashell(IIsh,JJsh)
         enddo
      enddo
#endif
      RECORD_TIME(timer_end%T1eV)

#ifdef CEW

         if ( quick_cew%use_cew ) then

            RECORD_TIME(timer_begin%Tcew)

            call quick_cew_prescf()

            RECORD_TIME(timer_end%Tcew)

            timer_cumer%Tcew=timer_cumer%Tcew+timer_end%Tcew-timer_begin%Tcew

         endif
#endif

      call copySym(quick_qm_struct%o,nbasis)

      ! DCLOCAL phase 3 (oneElecO): Onedivided needs %o fully consolidated
      ! across ranks -- it extracts OneDCSub by FRAGMENT
      ! (mpi_dc_fragn/mpi_dc_frag), a different partition from the one-time
      ! build's own basis-row/shell-pair split (mpi_nbasisn/mpi_jshelln, no
      ! reduce at this point), so a fragment this rank owns can need Hcore
      ! for basis indices this rank never computed in its own slice --
      ! without a reduce, Onedivided bakes an incomplete Hcore into
      ! OneDCSub, permanently, for any such fragment.
      !
      ! But %o is also the SAME variable scf_operatordc.f90 keeps using
      ! after this call returns: it adds each rank's own partial
      ! two-electron slice on top of whatever %o holds now, then reduces
      ! %o ONE more time (summing every rank's partial Hcore-plus-2e slice
      ! into the complete operator -- correct only because each rank's
      ! post-this-call %o is still a partial, non-overlapping contribution,
      ! the same assumption the non-skip %oneElecO=%o copy just below
      ! relies on). An earlier version of this fix left %o itself fully
      ! reduced (complete, identical on every rank) after this point, so
      ! that LATER reduce then summed nranks complete copies of Hcore
      ! instead of nranks complementary partial ones -- the same nranks-fold
      ! duplication bug as the regular per-cycle reseed scatter, just
      ! happening on cycle 1 instead of every delta-building cycle (Trp-cage
      ! cudampi -np 2, job 7497603: wrong from cycle 1, ~-58500 Ha instead
      ! of ~-7344).
      !
      ! So: reduce a throwaway COPY for Onedivided to read, and restore
      ! %o's original partial value right after, leaving every later use of
      ! %o in this cycle exactly as the non-skip path already requires.
      if (.not. dcLocalSkipOne) then
         quick_qm_struct%oneElecO(:,:) = quick_qm_struct%o(:,:)
      else
         block
            double precision, allocatable :: oPartial(:,:)
            allocate(oPartial(nbasis,nbasis))
            oPartial(:,:) = quick_qm_struct%o(:,:)
            call MPI_ALLREDUCE(MPI_IN_PLACE, quick_qm_struct%o, nbasis*nbasis, &
                  mpi_double_precision, MPI_SUM, quick_comm, quick_mpi_error)
            ! TEMP DIAGNOSTIC: %o here is the true, complete, reduced Hcore
            ! (already proven correct -- cycle 1's reported energy matches
            ! baseline bit-for-bit). Save its trace for the MPI reseed
            ! scatter to diff against on its first use.
            if (.not. diagMpiOChecked) then
               block
                  integer :: diagI
                  diagMpiOTrRef = 0.0d0
                  do diagI = 1, nbasis
                     diagMpiOTrRef = diagMpiOTrRef + quick_qm_struct%o(diagI,diagI)
                  enddo
               end block
            endif
            call Onedivided
            quick_qm_struct%o(:,:) = oPartial(:,:)
            deallocate(oPartial)
         end block
      endif

      ! Same check as the serial branch above: Hcore cannot have a non-negative
      ! trace for a real molecule, so this catches a missing attraction term
      ! here too, where the work was spread over ranks and gathered.
      trhc = 0.0d0
      do i = 1, nbasis
         trhc = trhc + quick_qm_struct%o(i,i)
      enddo
      if (trhc .ge. 0.0d0 .and. master) then
         call PrtWrn(iOutFile,'The one-electron matrix has a non-negative trace.')
         write(iOutFile,'("|          trace(Hcore) = ",es16.8," over ",i0," basis functions.")') &
               trhc, nbasis
         write(iOutFile,'("|          The nuclear attraction term is missing or wrong.")')
         write(iOutFile,'(a)')
         call flush(iOutFile)
      endif

      ! DCLOCALH1E diagnostic, Track B.2 Stage 1 (see
      ! ideas/quick_dnc_100k_audit): read-only, changes no SCF output. Same
      ! gate as the serial branch above -- see CheckLocalH1EStage1's header
      ! comment for why this runs once per job. Excluded under
      ! dcLocalSkipOne -- see the serial branch's comment above.
      if (quick_method%dcLocalH1e .and. quick_method%DivCon .and. quick_method%densdiis .and. &
          .not.quick_method%dcmp2only .and. .not.quick_method%MP2 .and. &
          .not.quick_method%grad .and. .not.quick_method%opt .and. .not.quick_method%freq .and. &
          .not. dcLocalSkipOne) then
         call CheckLocalH1EStage1
      endif

      bCalc1e=.false.
      !------- END MPI/ALL NODES ------------
     else
       if (.not. deltaO) then
          if (.not. dcLocalSkipOne) then
             quick_qm_struct%o(:,:)=quick_qm_struct%oneElecO(:,:)
          else
             ! True MPI distribution here (unlike the master-only branch
             ! above): every rank reaches this symmetrically (bCalc1e and
             ! deltaO are the same on every rank), so each rank scatters
             ! only its assigned fragments (mpi_dc_fragn/mpi_dc_frag) --
             ! left as a PARTIAL, non-overlapping-fragment contribution,
             ! not reduced here. The non-skip line just above (%o=%oneElecO)
             ! relies on the exact same pattern: %oneElecO itself is only
             ! ever built as each rank's own partial slice (get1e's one-time
             ! build partitions the kinetic/attraction work by
             ! mpi_nbasisn/mpi_jshelln with no consolidating reduce), and
             ! scf_operatordc.f90's single outer MPI_ALLREDUCE(%o) -- which
             ! runs once per cycle, after get1e AND the two-electron build --
             ! is what sums every rank's partial Hcore slice together with
             ! every rank's partial two-electron slice into the complete
             ! operator. An earlier version of this scatter did its own
             ! internal MPI_ALLREDUCE here, making %o complete and identical
             ! on every rank before that outer reduce ever ran -- which then
             ! summed nranks identical full copies of Hcore (nranks-fold
             ! duplication) instead of nranks complementary partial slices
             ! (sum = 1x), corrupting every fragment's operator and producing
             ! implausible per-subsystem orbital energies (Trp-cage cudampi
             ! -np 2, job 7497025: E stuck near -141869 Ha instead of
             ! -7344). Leaving this partial, like %oneElecO, is correct.
             quick_qm_struct%o(:,:) = 0.0d0
             myrank = quick_comm_rank
             do ifrag=1, mpi_dc_fragn(myrank)
                itt = mpi_dc_frag(myrank, ifrag)
                Kstart1=0
                do jtt=1,dcsubn(itt)
                   Iblockatom=dcsub(itt,jtt)
                   do itemp=quick_basis%first_basis_function(Iblockatom),quick_basis%last_basis_function(Iblockatom)
                      Kstart2=0
                      do jtt2=1,dcsubn(itt)
                         Jblockatom=dcsub(itt,jtt2)
                         if(DCLogic(jtt,jtt2,ifrag).eq.0)then
                            do jtemp=quick_basis%first_basis_function(Jblockatom),quick_basis%last_basis_function(Jblockatom)
                               quick_qm_struct%o(itemp,jtemp) = quick_qm_struct%o(itemp,jtemp) + &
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
             ! TEMP DIAGNOSTIC: compare this rank's own reconstruction,
             ! reduced into a throwaway copy (not the real %o, which must
             ! stay partial for scf_operatordc's own outer reduce), against
             ! the true Hcore trace saved right after the one-time build.
             if (.not. diagMpiOChecked) then
                block
                   double precision :: diagTempO(nbasis,nbasis), diagTr
                   integer :: diagI
                   diagTempO(:,:) = quick_qm_struct%o(:,:)
                   call MPI_ALLREDUCE(MPI_IN_PLACE, diagTempO, nbasis*nbasis, &
                         mpi_double_precision, MPI_SUM, quick_comm, quick_mpi_error)
                   diagTr = 0.0d0
                   do diagI = 1, nbasis
                      diagTr = diagTr + diagTempO(diagI,diagI)
                   enddo
                   write(*,'("[MPI-O-DIAG] rank=",i0," reseed trace=",es16.8," true trace=",es16.8," diff=",es16.8)') &
                         quick_comm_rank, diagTr, diagMpiOTrRef, diagTr-diagMpiOTrRef
                   call flush(6)
                end block
                diagMpiOChecked = .true.
             endif
          endif
       endif
     endif


     RECORD_TIME(timer_end%t1e)
     timer_cumer%T1e=timer_cumer%T1e+timer_end%T1e-timer_begin%T1e
     timer_cumer%T1eT=timer_cumer%T1eT+timer_end%T1eT-timer_begin%T1eT
     timer_cumer%T1eV=timer_cumer%T1eV+timer_end%T1eV-timer_begin%T1eV

   endif
#endif
end subroutine get1e


subroutine kineticO(IBAS)

   !------------------------------------------------
   ! This subroutine is to get 1e integral Operator
   !------------------------------------------------
   use quick_calculated_module, only: quick_qm_struct
   use quick_basis_module, only: quick_basis, itype, dcoeff, aexp, ncontract, nbasis
   use quick_method_module, only: quick_method
   use quick_overlap_module, only: gpt, opf
   use quick_molspec_module, only: xyz

   implicit none

   double precision :: ai, aj, F, OJI, xyzxi, xyzxj, xyzyi, xyzyj, xyzzi, xyzzj
   double precision :: Px, Py, Pz
   integer :: Icon, ix, iy, iz, Jbas, Jcon, jx, jy, jz

   integer Ibas
   integer g_count
   double precision g_table(200)
   double precision :: valopf

   ix = itype(1,Ibas)
   iy = itype(2,Ibas)
   iz = itype(3,Ibas)
   xyzxi = xyz(1,quick_basis%ncenter(Ibas))
   xyzyi = xyz(2,quick_basis%ncenter(Ibas))
   xyzzi = xyz(3,quick_basis%ncenter(Ibas))

   do Jbas=Ibas,nbasis

      jx = itype(1,Jbas)
      jy = itype(2,Jbas)
      jz = itype(3,Jbas)
      xyzxj = xyz(1,quick_basis%ncenter(Jbas))
      xyzyj = xyz(2,quick_basis%ncenter(Jbas))
      xyzzj = xyz(3,quick_basis%ncenter(Jbas))

      g_count = ix+iy+iz+jx+jy+jz+2

      OJI = 0.d0
      do Icon=1,ncontract(ibas)
         ai = aexp(Icon,Ibas)

         do Jcon=1,ncontract(jbas)
            F = dcoeff(Jcon,Jbas)*dcoeff(Icon,Ibas)
           aj = aexp(Jcon,Jbas)

           valopf = opf(ai, aj, dcoeff(Jcon,Jbas), dcoeff(Icon,Ibas), xyzxi, xyzyi, xyzzi, xyzxj, xyzyj, xyzzj)

           if(abs(valopf) .gt. quick_method%coreIntegralCutoff) then

             ! The first part is the kinetic energy.
             call gpt(aj,ai,xyzxj,xyzyj,xyzzj,xyzxi,xyzyi,xyzzi,Px,Py,Pz,g_count,g_table)

              OJI = OJI + F*ekinetic(aj,   ai, &
                  jx,   jy,   jz,&
                  ix,   iy,   iz, &
                  xyzxj,xyzyj,xyzzj,&
                  xyzxi,xyzyi,xyzzi,Px,Py,Pz,g_table)
           endif
         enddo
      enddo
      quick_qm_struct%o(Jbas,Ibas) = OJI
   enddo

end subroutine kineticO

double precision function ekinetic(a,b,i,j,k,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table)
   use quick_overlap_module, only: overlap_core
   implicit none
   double precision :: kinetic
   double precision :: a,b
   integer :: i,j,k,ii,jj,kk,g,g_count
   double precision :: Ax,Ay,Az,Bx,By,Bz
   double precision :: Px,Py,Pz

   double precision :: xi,xj,xk,g_table(200)

   ! The purpose of this subroutine is to calculate the kinetic energy
   ! of an electron  distributed between gtfs with orbital exponents a
   ! and b on A and B with angular momentums defined by i,j,k (a's x, y
   ! and z exponents, respectively) and ii,jj,and kk on B.

   ! The first step is to see if this function is zero due to symmetry.
   ! If it is not, reset kinetic to 0.

   kinetic = (1+(-1)**(i+ii))*(1+(-1)**(j+jj))*(1+(-1)**(k+kk)) &
         +(Ax-Bx)**2 + (Ay-By)**2 + (Az-Bz)**2
   if (kinetic .ne. 0.d0) then
      kinetic=0.d0

      ! Kinetic energy is the integral of an orbital times the second derivative
      ! over space of the other orbital.  For GTFs, this means that it is just a
      ! sum of various overlap integrals with the powers adjusted.

      xi = dble(i)
      xj = dble(j)
      xk = dble(k)

      kinetic = kinetic &
            +        (-1.d0+     xi)*xi  *overlap_core(a,b,i-2,j,k,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table) &
            - 2.d0*a*( 1.d0+2.d0*xi)     *overlap_core(a,b,i  ,j,k,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table) &
            + 4.d0*(a**2.d0)             *overlap_core(a,b,i+2,j,k,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table)
      kinetic = kinetic &
            +         (-1.d0+     xj)*xj *overlap_core(a,b,i,j-2,k,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table) &
            - 2.d0*a* ( 1.d0+2.d0*xj)    *overlap_core(a,b,i,j  ,k,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table) &
            + 4.d0*(a**2.d0)             *overlap_core(a,b,i,j+2,k,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table)
      kinetic = kinetic &
            +         (-1.d0+     xk)*xk *overlap_core(a,b,i,j,k-2,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table) &
            - 2.d0*a* ( 1.d0+2.d0*xk)    *overlap_core(a,b,i,j,k  ,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table) &
            + 4.d0*(a**2.d0)             *overlap_core(a,b,i,j,k+2,ii,jj,kk,Ax,Ay,Az,Bx,By,Bz,Px,Py,Pz,g_table)
   endif
   ekinetic = kinetic*(-0.5d0)  *exp(-((a*b*((Ax-Bx)**2.d0 + (Ay-By)**2.d0+(Az-Bz)**2.d0))/(a+b)))

   return
end function ekinetic

end module quick_oei_module
