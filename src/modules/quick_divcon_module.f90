!
!	quick_divcon_module.f90
!	new_quick
!
!	Created by Yipu Miao on 2/18/11.
!	Copyright 2011 University of Florida. All rights reserved.
!

#include "util.fh"

!  D&C module,  Div & Con varibles
module quick_divcon_module

    implicit none

    integer, dimension(:,:), allocatable :: DCCore,DCBuffer1,DCBuffer2,DCSub,wtospoint
    integer, dimension(:), allocatable :: DCCoren,DCBuffer1n,DCBuffer2n,DCSubn,nBasisDC, &
                                          nElecDCSub,selectNN,nElecMP2Sub,DCSubn1

    ! Reverse lookup, basis index -> (small, buffer-overlap-bounded) list of
    ! fragments containing it, with the LOCAL index within each such
    ! fragment's own ODCSub/PDCSub numbering. O(nbasis x BasisFragMaxOverlap):
    ! BasisFragMaxOverlap is bounded by how many fragments' buffer regions can
    ! overlap at one atom, not by np, so this does NOT grow quadratically with
    ! system size the way wtospoint (np x nbasis, used only by the DC-MP2
    ! path) would. Built once per geometry by BuildBasisFragMap (inidivcon.f90).
    integer, dimension(:,:), allocatable :: BasisFragList,BasisFragLocalIdx
    integer, dimension(:), allocatable :: BasisFragCount
    integer :: BasisFragMaxOverlap

    ! Parallel to BasisFragList: 1 if the atom owning this basis index is in
    ! THAT occurrence's fragment's DCBuffer1 (buffer-buffer) list, 0
    ! otherwise. Lets a density-compaction reader reconstruct DCLogic's
    ! exclusion rule (DCLogic(itt,jtt,jtt2)=1, i.e. excluded, exactly when
    ! BOTH atoms are in fragment itt's DCBuffer1 -- see its own construction,
    ! inidivcon.f90) from a pure per-(atom,fragment-occurrence) lookup, with
    ! no per-pair DCSub/DCLogic re-derivation -- the ideas/quick_dnc_100k_audit
    ! §18.4 stage-2 ("compact P") diagnostic's own read rule. Built alongside
    ! BasisFragList by BuildBasisFragMap (inidivcon.f90).
    integer, dimension(:,:), allocatable :: BasisFragBuffer1

    ! Prefix-sum offsets into the GPU's compact per-fragment-block O buffer
    ! (0-based: GPUFragOffset(0)=0, GPUFragOffset(itt)=GPUFragOffset(itt-1)+
    ! nBasisDC(itt)^2), dimensioned (0:np). Built once per geometry in
    ! inidivcon.f90 alongside BuildBasisFragMap, reused every SCF iteration
    ! by GatherCompactO (dnc_scf_operator.f90) without recomputing. Only
    ! meaningful for GPU, single-point DnC+DENSDIIS jobs -- see 9.14.
    integer, dimension(:), allocatable :: GPUFragOffset

    ! Whether the GPU build actually honored the compact-O request (false on
    ! a legacy-fixed-point-atomics or open-shell build -- see
    ! gpu_upload_fragmap_'s USE_LEGACY_ATOMICS/OSHELL guard in gpu.cu, which
    ! falls back to dense O on those builds). Read back once per geometry in
    ! inidivcon.f90 right after gpu_upload_fragmap; dnc_scf_operator.f90
    ! gates its GatherCompactO call on this, not on the upload request alone.
    logical :: GPUUseCompactO = .false.

    ! Host-side landing buffer for gpu_download_compact_o, sized
    ! GPUFragOffset(np) elements. Allocated once per geometry in
    ! inidivcon.f90 alongside GPUFragOffset, reused every SCF iteration by
    ! dnc_scf_operator.f90's gpu_download_compact_o + GatherCompactO calls.
    double precision, dimension(:), allocatable :: GPUCompactOBuf

    ! Persistent compact carry-forward of the two-electron term, same
    ! layout/size as GPUCompactOBuf (ideas/quick_dnc_100k_audit
    ! §18.7/§18.8, Option A continued: compact oSave). SET from
    ! GPUCompactOBuf on a full-rebuild (.not.deltaO) cycle, element-wise
    ! ADDed to on a deltaO cycle -- mirrors dense oSave's own SET/restore
    ! role for the 2e piece, but never materializes a dense (nbasis,
    ! nbasis) array. Validated read-only via CheckCompactOSaveStage1
    ! (inidivcon.f90) against the real dense %o on both RESIDUEBASIS and
    ! ATOMBASIS, through the entire deltaO transition, at machine
    ! precision. Allocated once per geometry in inidivcon.f90 alongside
    ! GPUFragOffset; maintained every cycle by dnc_scf_operator.f90 only
    ! when GPUUseCompactODirect is active (CFMM off, HF, non-MPI -- see
    ! that flag's own comment).
    double precision, dimension(:), allocatable :: GPUCompactOSaveBuf

    ! CFMM extension (2026-12-19, ideas/quick_dnc_100k_audit §16/"CFMM
    ! Option A"): cfmm_jfar's far-field J, sliced into this cycle's
    ! local-fragment-block pairs using the exact same flat layout as
    ! GPUCompactOSaveBuf (built by ScatterFarFieldToCompact,
    ! inidivcon.f90, from a throwaway dense scratch array cfmm_jfar
    ! writes into under GPUUseCompactODirect -- never the real %o).
    ! MPI-reduced on its own (each rank's far-field is only its own
    ! atoms' pairs, per dnc_cfmm_end's existing comment), THEN added
    ! element-wise onto the already-reduced GPUCompactOSaveBuf -- kept as
    ! its own buffer rather than added in-place so its own ALLREDUCE
    ! never re-reduces the near-field total already sitting in
    ! GPUCompactOSaveBuf (the same double-count bug class the %Eel
    ! reduction had). Allocated once per geometry alongside
    ! GPUCompactOSaveBuf.
    double precision, dimension(:), allocatable :: GPUCFMMFarCompactBuf

    ! Whether this cycle's compact carry-forward (GPUCompactOSaveBuf)
    ! should be used directly in place of the dense GatherCompactO
    ! fold -- i.e. whether the full stage-1 cutover (Odcsub extraction +
    ! energy trace + oSave baseline, all three dense-%o dependencies
    ! found this session) is active. Set once per cycle in
    ! dnc_scf_operator.f90 and read from dnc_scf.f90 (Odcsub vs
    ! OdcsubFromCompact) -- a single module flag shared by both call
    ! sites, not two independently-recomputed conditions (a
    ! gating-consistency bug this exact pattern fixed earlier this
    ! session). MPI extension (2026-12-19): no longer excluded under
    ! bMPI (dnc_scf_operator.f90's own ALLREDUCE on GPUCompactOSaveBuf,
    ! plus OdcsubFromCompact's rank-local fragment restriction, inidivcon.f90).
    ! CFMM extension (2026-12-19): no longer excluded under CFMM either,
    ! now that cfmm_jfar's far-field is folded into GPUCompactOSaveBuf
    ! via GPUCFMMFarCompactBuf above instead of requiring a persistent
    ! dense %o. Still excluded under DFT (never attempted) and the
    ! QUICK_CFMM_OVERLAP=1 opt-in performance mode (dnc_cfmm_overlap()
    ! below) -- that mode calls dnc_cfmm_far() EARLIER in the cycle,
    ! before GPUCompactOSaveBuf's own near-field SET/ADD for this cycle
    ! has happened, so folding the far-field in at that point would be
    ! overwritten or double-counted; not worth the added complexity for
    ! a niche, opt-in flag.
    logical :: GPUUseCompactODirect = .false.

    ! Phase 6 kernel-read cutover ("compactDense", ideas/quick_dnc_100k_audit
    ! §18.12/§18.17): host-side per-fragment-block buffer holding this
    ! cycle's PDCSub values in the exact same flat layout as GPUCompactOBuf
    ! (same GPUFragOffset prefix sums, reused as-is -- O and P share one
    ! compact layout, just a different reassembly rule, see §18.13). Filled
    ! from PDCSub every cycle by BuildCompactDenseBuf (inidivcon.f90),
    ! uploaded to the GPU by gpu_upload_compact_dense (gpu.cu) so the
    ! 2e-integral kernel's FOCK_COMPACT_READ_DENSE macro (gpu_get2e_subs.h)
    ! can reconstruct individual dense(row,col) values on demand instead of
    ! the kernel ever holding a dense (nbasis,nbasis) array. Allocated once
    ! per geometry in inidivcon.f90 alongside GPUFragOffset, only when
    ! GPUUseCompactDense is active.
    double precision, dimension(:), allocatable :: GPUCompactDenseBuf

    ! Whether the GPU build actually honored the compactDense request this
    ! geometry -- mirrors GPUUseCompactO's own role for compact-O. False on
    ! an open-shell build (the kernel macro only patches the closed-shell
    ! density reads so far) or whenever the prerequisite compact-O fragment
    ! map (GPUUseCompactO) itself isn't active, since compactDense reuses
    ! that same fragBasisList/fragOffset/fragNbasis GPU-side layout rather
    ! than uploading a second copy. Requires quick_method%dcLocal explicitly
    ! -- without DCLOCAL this stays .false. and every call site below is a
    ! no-op, leaving the original dense-%dense-on-GPU path exactly as it was.
    ! Serial/non-MPI only for now, matching BuildSparseDCOverlap's own scope
    ! (the sparse invDCOverlap structure this reuses is itself
    ! #ifndef MPIV-only). Set once per geometry in inidivcon.f90, read every
    ! cycle from dnc_scf_operator.f90.
    logical :: GPUUseCompactDense = .false.

    ! Whether PDCSub reflects a real fermiSCF reassembly yet this geometry.
    ! Reset .false. in inidivcon.f90 right after PDCSub is freshly zeroed
    ! (a new geometry's operator build runs BEFORE the first Fermi search,
    ! so PDCSub is still all-zero on that very first cycle -- see the
    ! Pdcsub=0.0d0 block's own comment on DNCCAPOP hitting the identical
    ! ordering issue for its cap-block read). Set .true. at the end of
    ! fermiSCF (dnc_scf.f90), right after Pdcsub is actually filled.
    ! BuildCompactDenseBuf would otherwise read all-zero PDCSub on cycle 1 --
    ! a much bigger blast radius than DNCCAPOP's narrow cap-row/column read,
    ! since every one of the kernel's six density reads is affected, not
    ! just a boundary correction. dnc_scf_operator.f90 passes this to
    ! gpu_upload_compact_dense every cycle so the kernel falls back to the
    ! dense read (which correctly holds the real initial guess) for exactly
    ! the one cycle PDCSub isn't trustworthy yet.
    logical :: PDCSubValid = .false.

    ! Phase 6 (§18.17 follow-up, 2026-12-18): PDCSub's own analog of
    ! quick_qm_struct%denseOld. %dense gets a delta transform under deltaO
    ! (dense -= denseOld) before the dense GPU upload, but PDCSub never did
    ! -- BuildCompactDenseBuf reading the FULL PDCSub every cycle once
    ! deltaO activates (jscf>=ncyc) diverged the SCF (job 7530020, fixed by
    ! excluding deltaO cycles outright, compactDenseCycleValid). This array
    ! lets compactDense cover those cycles too instead of falling back to
    ! dense: snapshotted PDCSubOld=PDCSub at the exact same point and same
    ! cadence denseOld=dense is (dnc_scf.f90:365, every cycle, guarded by
    ! GPUUseCompactDense), so it carries the identical one-cycle-lagged
    ! semantics. BuildCompactDenseBuf builds from (PDCSub-PDCSubOld) instead
    ! of PDCSub directly whenever deltaO is true -- valid because the
    ! reassembly formula (weighted sum over matching fragment blocks) is
    ! linear in PDCSub, so the delta of the reassembly equals the
    ! reassembly of the delta.
    double precision, dimension(:,:,:), allocatable :: PDCSubOld

    ! Phase 6 (§18.17 follow-up, 2026-12-18, root cause of PDCSubOld's wrong
    ! result): PDCSubOld alone wasn't enough -- the REAL reason reassembly
    ! (PDCSub) stops matching %dense once deltaO cycles are reached isn't
    ! PDCSubOld's snapshot timing (that part was right), it's that DENSDIIS
    ! (dnc_scf.f90) replaces %dense with a Pulay/Anderson-mixed combination
    ! of several *past* densities (dense = sum COEFF(I)*alloperator(:,:,I))
    ! every cycle once it has history, but never touches PDCSub -- PDCSub
    ! stays the raw, un-mixed fermiSCF output. From the cycle DIIS history
    ! first has >=2 entries onward, %dense and PDCSub are simply different
    ! densities; CheckCompactDenseStage1's exact-reassembly guarantee only
    ! ever held at the single, pre-mix moment it's checked. The old
    ! deltaO-exclusion version never noticed because it only ever read
    ! PDCSub at cycle 2, the one point they still coincided.
    ! Fix: give PDCSub the exact same per-cycle history and the exact same
    ! COEFF combination dense gets, mirroring alloperator one-for-one but
    ! per fragment block instead of per full matrix -- see dnc_scf.f90's
    ! DENSDIIS block for where alloperator(:,:,islot) gets the raw density
    ! and dense gets overwritten with the mixed combination; PDCSubHistory
    ! and PDCSub get the identical treatment right alongside it.
    double precision, dimension(:,:,:,:), allocatable :: PDCSubHistory

    integer, dimension(:,:), allocatable :: DCOverlap,DCConnect
    integer, dimension(:), allocatable :: kShellS,kShellF
    integer, dimension(:,:,:), allocatable :: DCLogic
    double precision, dimension(:,:), allocatable :: invDCOverlap
    ! DCLOCAL phase 3 (oneElecO) (ideas/quick_dnc_100k_audit): invDCOverlap
    ! is 1/DCOverlap, where DCOverlap counts a fragment's CORE-CORE *and*
    ! core-buffer occurrences of an atom pair -- the right normalization
    ! for density reassembly, which is defined as that weighted sum, not an
    ! identity being reconstructed. The %o reseed scatter below only sums
    ! DCLogic==0 (core-core) occurrences, a smaller count, so invDCOverlap
    ! under-weights it. oneElecO/Hcore, unlike density, has one true dense
    ! value (fixed at the one-time build), and every DCLogic==0 fragment's
    ! OneDCSub copy of it is identical -- so reconstructing it exactly needs
    ! weights that sum to 1 over exactly the DCLogic==0 occurrences summed,
    ! which is what this array holds (see BuildOneEWeight, inidivcon.f90).
    double precision, dimension(:,:), allocatable :: invOneEOverlap

    ! Sparse, CSR-like equivalent of invDCOverlap (ideas/quick_dnc_100k_audit
    ! §18.12, Phase 6 piece 1): per-atom neighbor list of every atom j with
    ! DCOverlap(i,j) > 0, built WITHOUT ever allocating the dense
    ! natomt x natomt invDCOverlap array (the Track A/§9.2 O(natom^2)
    ! problem this piece fixes). DCOverlapOffset(0:natomt) are 0-based
    ! prefix-sum offsets (same convention as GPUFragOffset); for atom i,
    ! its neighbors are DCOverlapNeighbor(DCOverlapOffset(i-1)+1 :
    ! DCOverlapOffset(i)) with matching weights in DCOverlapWeight at the
    ! same positions. Built alongside (not instead of) the existing dense
    ! DCOverlap/invDCOverlap -- diagnostic-validated against it
    ! (CheckSparseDCOverlapStage1, inidivcon.f90) before anything consumes
    ! it, per the project's standing diagnostic-first discipline. A
    ! 2026-12-18 attempt to drop the dense array entirely (§18.15) found
    ! that doing so exposes a pre-existing, unrelated memory-safety bug
    ! elsewhere -- reverted, so the dense array stays allocated for now;
    ! this sparse structure still real-wires all 4 CPU production
    ! consumers. Gated behind quick_method%dcLocal alone (2026-12-18:
    ! DCLOCAL/DCLOCALFOCK consolidated to one keyword for every gate added
    ! this session), built by BuildSparseDCOverlap (inidivcon.f90).
    integer, dimension(:), allocatable :: DCOverlapOffset, DCOverlapNeighbor
    double precision, dimension(:), allocatable :: DCOverlapWeight
    double precision, dimension(:,:,:), allocatable :: ODCSub,PDCSub,XDCSub,SMatrixDCSub, &
                                                       coDCSub,PDCSubtran,coDCSubtran,OneDCSub
    double precision, dimension(:,:), allocatable :: ODCSubtemp,VECtemp
    double precision, dimension(:,:,:), allocatable :: OBDCSub,PBDCSub,cobDCSub,PBDCSubtran, &
                                                       cobDCSubtran,OBDCSubtemp
    double precision, dimension(:,:), allocatable :: Vtemp,EVEC1temp,eValDCSub,eValbDCSub
    double precision, dimension(:), allocatable :: EVAL1temp,IDEGEN1temp
    logical, dimension(:,:), allocatable :: disDivMFCC
    logical, dimension(:), allocatable :: mp2Shell
    integer np,NNMax,npsaved

    integer,allocatable::selectC(:),charge(:),spin(:)
    integer,allocatable::selectN(:),selectCA(:),ccharge(:)
    character*200 cmdstr
    
    ! MPI
    integer,allocatable:: mpi_dc_fragn(:)   ! frag no. calculated this node
    integer,allocatable:: mpi_dc_frag(:,:)  ! frag series no. calcluated in this node
    integer,allocatable:: mpi_dc_nbasis(:)  ! basis set this node has
    
    
end module quick_divcon_module
