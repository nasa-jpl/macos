C***********************************************************************
C       Begin file traceutil_mod.F
C    +----------------------------------------------------------------+
C    |  Copyright (C) 1995-2008, California Institute of Technology.  |
C    |  U.S. Government Sponsorship Is Acknowledged.                  |
C    +----------------------------------------------------------------+
C***********************************************************************

	Module traceutil_mod
	use param_mod, only : mpts,mDrawRay,czero_
	use elt_mod, only : mPolySide,mRefRay,mPupRay

	Implicit none
	! Supporting variable IndRef, etc.
	Integer, parameter :: mLenslet        = 250,
     &                        mGradIndRaySegs = 256

     	! Support grating with variable rulewidth
	Integer, parameter :: nRuleWidth = 1000

        integer :: m_err_ray
        Save

        integer :: nHexLenlets,    ! hex lens array is hardwired,
     &             nRecLenlets     ! 51*51 rec lens array by default

        ! Supporting FZP grating models
        integer :: Dielectric,     ! dielectric lens (grating)
     &             Metal           ! metal lens (grating)

        Integer :: crnt_Elt,crnt_traced_ray,tAsphCoef,
     &    nValidRays,iDrawRay_global,pgplotDrawPlane,numGradInd,
     &    RayTgtElt
	Integer, dimension(:,:), allocatable :: opdRayMask,gradInd_kmax
!-->  opdValid(i,j) = 1 exactly where the last OPD wrote OPDMat (2026-10-10).
!     Under the chief-ray reference a valid ray whose path equals the
!     chief's reads EXACTLY 0, the value OPDMat holds where there is no
!     ray, so "nonzero" is not a validity test; consumers ask for this
!     (api opd_mask_get).  Unlike opdRayMask it follows iObsOpt.
	Integer, dimension(:,:), allocatable :: opdValid
!<--
        Real*8 :: RRayPosHis(3,mPupRay)
	Real*8, dimension(:), allocatable :: taperFactor
        Real*8 :: NewIndRef,PolyVtx3D(3,mPolySide),UDxDrawGrid(3),
     &            UDyDrawGrid(3),UDzDrawGrid(3),OPDRefRayLen
        Real*8, dimension(:), allocatable :: VarStrtIndRef,VarCurIndRef
	Real*8, dimension(:,:), allocatable :: CRIncidDir,CROutgoDir,
     &       CRIncidPosNom,CRIncidPos,CRIncidSurfN,CRXLoc,CRYLoc,CRNhat
	Real*8, dimension(:,:,:), allocatable :: PolyVtx3DSav,RayPosHist
!-->    3-D DRAW capture: global (x,y,z) of each draw-ray surface
!       crossing, filled by CTRACE alongside the projected DrawRay
!       (gated on iDrawRay_global>0, i.e. only during DRAW).  Shape
!       (3, mDrawElt, mDrawRay); allocated lazily by the DRAW handler.
!       Read back by macos_api_mod draw_rays3d_get (macos.draw_rays3d)
!       -- the general 3-D visualizer substrate (any Rx, any elt type).
	Real*8, dimension(:,:,:), allocatable :: Draw3DVec
!<--
        Real*8, dimension(:,:,:,:), allocatable :: gradIndRayPath
	  ! note that gradIndRayPath now only supports two gradInd elems
	  ! see allocate for gradIndRayPath below
        Logical, dimension(:,:), allocatable :: LRayOKHist
	Logical, dimension(:), allocatable :: Poly3DApVecL
        Logical :: LBWKnoPrint,LNewIndRef,ifSave3DApVec,ifSRT,
     &             LCalcWFElt,ifCtraceCalled,Rx_FEXCentrFlg,
     &             LShowDTime,LudDrawGrid,OPDRefRayLen_FLG,LRayTgtElt,
     &             ShowMetData_FLG,saveOPD_Flg,SaveRayPosHist_Flg,
     &             DumpRayPosHist_Flg,SaveVis3d_dat_Flg

        Integer, dimension(:), allocatable :: GratingMaterial
	Complex*16, dimension(:), allocatable :: rayTC ! transmission coefficient for rays

	Type LensletStr
          Integer :: Ltri,Rtri,Xtri,RecXtri,RecYtri
          Real*8 :: IndRef,Xctr,Yctr,NgbDist
        End Type LensletStr

        Logical, dimension(:), allocatable :: IsVarIndRefElt,
     &                                        IsGrinRefElt
	Logical :: LUseChfRayIfOK,IsOverDraw
!-->  OPD reference (Dave 2026-10-10, the manual's definition): the
!     CHIEF ray by default, the aperture mean the option.  Two levels:
!     LOpdRefChief is the SESSION option (OPDREF command), set once at
!     allocation by opd_ref_init_opts -- never in a per-load reset;
!     LUseChfRayIfOK is the value IN FORCE for the loaded deck, put
!     back to the session option at every load (ray_mod_init_vars) and
!     then overridden by the deck's UseChfRay4OPD= or by opd_ref_set.
!     iOpdRefSrc says who chose it, for the line every OPD run prints:
!     0 default, 1 Rx keyword, 2 OPDREF command, 3 opd_ref_set.
	Logical :: LOpdRefChief = .TRUE.
!-->  2026-12-28: RayPosHist with LRayOKHist (376 MB at model size 256)
!     and gradIndRayPath (109 MB) were set to zero at every load, about
!     0.1 s a load, though a trace writes them only when it saves the
!     ray history (SaveRayPosHist_Flg or SaveVis3d_dat_Flg) or draws a
!     gradient-index ray path.  Each flag says its arrays may hold
!     something other than their initial values; ray_mod_init_vars sets
!     the arrays only then.  A writer of these arrays sets the flag.
	Logical :: RayHistDirty = .TRUE., GradIndPathDirty = .TRUE.
!<--
	Integer :: iOpdRefSrc = 0, iOpdRefSesSrc = 0
!<--
        Type(LensletStr), dimension(:,:), allocatable :: LensletStrArray
        Integer, dimension(:), allocatable :: TotalLensletsArray,
     &                         HexLensletIdx,RecLensletIdx,iElt2iGradInd

	Type IndRefGridStr
	  Real*8, dimension(:,:), allocatable :: IndRefGrid
	  Real*8 :: width
	End Type IndRefGridStr
	Type(IndRefGridStr), dimension(:), allocatable :: IndRefGridArr

        Type GrinRefStr
          Integer :: modelType
          Real*8, dimension(10) :: modelCoef
	  Real*8 :: lensDepth,dt
          Real*8, dimension(:,:), allocatable :: raypt  ! ray points array
	End Type GrinRefStr
	Type(GrinRefStr), dimension(:), allocatable :: GrinRefArr

! >>>> ------------- used in MACOS SRT cmd -- but memory is never allocated -- FIX (ToDo)

	Type RayStateStr
          Integer :: rayId
          Real*8, dimension(:,:), allocatable :: InciPos,InciDir,
     &                                           InciSrfN
          Real*8, dimension(:), allocatable :: PrevIndRef,CurIndRef
        End Type RayStateStr
        Type(RayStateStr), target :: thisRay

! <<<< -------------

	Type ChfRayHistStr
          Logical :: keepHist
	  Integer :: tot_srfs
	  Integer, dimension(:), allocatable :: SrfId
	  Real*8, dimension(:,:), allocatable :: RayPosAtSrf,RayDirAtSrf
	End Type ChfRayHistStr
        Type(ChfRayHistStr) :: ChfRayHist

	Real*8 :: ruleWidthArr(nRuleWidth)

        contains

!-->  thisRay sized per trace to n elements, zeroed (SRTrace, and RAY in
!     the SMACOS build -- the api's srt_trace / ray_trace; B.2 2026-10-17)
        subroutine ThisRayAlloc(n)
          integer, intent(in) :: n
          if (allocated(thisRay%InciPos)) deallocate(thisRay%InciPos,
     &      thisRay%InciDir,thisRay%InciSrfN,thisRay%PrevIndRef,
     &      thisRay%CurIndRef)
          allocate(thisRay%InciPos(3,n),thisRay%InciDir(3,n),
     &      thisRay%InciSrfN(3,n),thisRay%PrevIndRef(n),
     &      thisRay%CurIndRef(n))
          thisRay%InciPos=0d0; thisRay%InciDir=0d0; thisRay%InciSrfN=0d0
          thisRay%PrevIndRef=0d0; thisRay%CurIndRef=0d0
        end subroutine ThisRayAlloc
!<--

        subroutine ray_mod_init(max_elt,max_ray)
          implicit none
          integer, intent(in) :: max_elt,max_ray

          integer :: i
!-->      2026-12-28: keep the arrays across a load (see below)
          logical :: keepArr
!<--
          ! ----------------------------------------- IndRefGridArr
          ! de-allocate allocations inside type definition
          if (allocated(IndRefGridArr)) then
            do concurrent (i=1:size(IndRefGridArr,1))
              if (allocated(IndRefGridArr(i)%IndRefGrid))
     &          deallocate(IndRefGridArr(i)%IndRefGrid)
            end do
          end if

          ! ----------------------------------------- GrinRefArr
          if (allocated(GrinRefArr)) then
            do concurrent (i=1:size(GrinRefArr,1))
              if (allocated(GrinRefArr(i)%raypt))
     &          deallocate(GrinRefArr(i)%raypt)
            end do
          end if

          ! -----------------------------------------

!-->      2026-12-28: keep the arrays across a load.  A load reaches
!         this routine through reinitialise_variables, and it freed and
!         allocated every array below again.  The largest, RayPosHist,
!         is 320 MB at model size 256; where the run-time hands such a
!         block back to the system (ifx on Linux) each load then cost
!         81,000 page faults and 0.3 to 0.5 s.  ray_mod_init_vars,
!         called at the end, sets every one of these arrays, so when
!         they are already allocated with the sizes asked for there is
!         nothing to free or allocate.  A new model size (macos_init_all)
!         changes max_ray, mpts or mDrawRay and takes the old path.
          keepArr = .FALSE.
          if (allocated(taperFactor)) then
            keepArr = size(taperFactor).eq.max_ray
     &        .and. ubound(RayPosHist,2).eq.max_ray
     &        .and. ubound(RayPosHist,3).eq.max_elt
     &        .and. ubound(CRIncidDir,2).eq.max_elt
     &        .and. size(opdValid,1).eq.mpts
     &        .and. size(LensletStrArray,1).eq.mLensLet
     &        .and. size(PolyVtx3DSav,2).eq.mPolySide
     &        .and. size(gradInd_kmax,1).eq.mDrawRay
          end if
          if (.not.keepArr) then
!<--
	  if (allocated(taperFactor)) then
            deallocate(taperFactor,CRIncidDir,CRIncidPosNom,CRIncidPos,
     &            CROutgoDir,CRIncidSurfN,CRXLoc,CRYLoc,CRNhat,
     &            VarStrtIndRef,VarCurIndRef,IndRefGridArr,GrinRefArr,
     &            IsVarIndRefElt,LensletStrArray,TotalLensletsArray,
     &            HexLensletIdx,RecLensletIdx,Poly3DApVecL,
     &            IsGrinRefElt,PolyVtx3DSav,RayPosHist,LRayOKHist,
     &            gradIndRayPath,opdRayMask,gradInd_kmax,iElt2iGradInd,
     &            opdValid,
     &            rayTC,GratingMaterial,stat=m_err_ray)
            if (m_err_ray /= 0)
     &        call macos_memory_failure
     &                 ('ray_mod_init: deallocate failed!')
          end if

          allocate(taperFactor(max_ray),CRIncidDir(3,max_elt),
     &           CROutgoDir(3,max_elt),CRIncidPosNom(3,max_elt),
     &           CRIncidPos(3,max_elt),CRIncidSurfN(3,max_elt),
     &           CRXLoc(3,max_elt),CRYLoc(3,max_elt),CRNhat(3,max_elt),
     &           VarStrtIndRef(max_ray),VarCurIndRef(max_ray),
     &           IndRefGridArr(max_elt),IsVarIndRefElt(0:max_elt),
     &           TotalLensletsArray(max_elt),Poly3DApVecL(max_elt),
     &           LensletStrArray(mLensLet,max_elt),GrinRefArr(max_elt),
     &           HexLensletIdx(mLensLet*3),RecLensletIdx(mLenslet*2),
     &		 PolyVtx3DSav(3,mPolySide,max_elt),
     &           RayPosHist(3,max_ray,0:max_elt),
     &           LRayOKHist(max_ray,0:max_elt),
     &           opdRayMask(mpts,mpts),opdValid(mpts,mpts),
     &           IsGrinRefElt(0:max_elt),gradInd_kmax(mDrawRay,2),
     &           gradIndRayPath(3,mGradIndRaySegs,mDrawRay,2),
     &           iElt2iGradInd(max_elt),rayTC(max_ray),
     &           GratingMaterial(max_elt),stat=m_err_ray)
	  if (m_err_ray /= 0)
     &        call macos_memory_failure
     &                   ('ray_mod_init: deallocate failed!')
!-->      2026-12-28: end of the block skipped when the arrays are kept
            RayHistDirty = .TRUE.        ! new arrays: not yet set
            GradIndPathDirty = .TRUE.
          end if
!<--

          ! ----------------------------------------- ChfRayHist
          if (allocated(ChfRayHist%SrfId)) then
            deallocate(ChfRayHist%SrfId,
     &                 ChfRayHist%RayPosAtSrf,
     &                 ChfRayHist%RayDirAtSrf,stat=m_err_ray)
            if (m_err_ray /= 0)
     &        call macos_memory_failure
     &                   ('ray_mod_init: deallocate failed!')
          end if

          ! initialisations
          call ray_mod_init_vars()

        End Subroutine ray_mod_init


!-->  Session options, set ONCE at allocation (initialise_all), before
!     ray_mod_init: a user option in ray_mod_init_vars is lost at every
!     load (the spcOption / glass-catalog trap).
        subroutine opd_ref_init_opts()
          implicit none
          LOpdRefChief  = .TRUE.
          iOpdRefSesSrc = 0
        end subroutine opd_ref_init_opts
!<--

        subroutine ray_mod_init_vars()
          implicit none
          integer :: i

          ! ----------------------------------------- ChfRayHist
          if (allocated(ChfRayHist%SrfId)) then
            deallocate(ChfRayHist%SrfId,
     &                 ChfRayHist%RayPosAtSrf,
     &                 ChfRayHist%RayDirAtSrf,stat=m_err_ray)
            if (m_err_ray /= 0)
     &        call macos_memory_failure
     &                   ('ray_mod_init: deallocate failed!')
          end if

          ChfRayHist = ChfRayHistStr(keepHist    = .FALSE.,
     &                               tot_srfs    = 0)

          ! ----------------------------------------- GrinRefArr
          if (allocated(GrinRefArr)) then
            do concurrent (i=1:size(GrinRefArr,1))
              if (allocated(GrinRefArr(i)%raypt))
     &          deallocate(GrinRefArr(i)%raypt)
            end do

            GrinRefArr(:) = GrinRefStr(modelType = 0,
     &                                 modelCoef = 0d0,
     &                                 lensDepth = 0d0,
     &                                 dt        = 0d0)
          end if

          ! ----------------------------------------- IndRefGridArr
          if (allocated(IndRefGridArr)) then
            do concurrent (i=1:size(IndRefGridArr,1))
              if (allocated(IndRefGridArr(i)%IndRefGrid))
     &          deallocate(IndRefGridArr(i)%IndRefGrid)
            end do

            IndRefGridArr(:) = IndRefGridStr(width = 0d0)
          end if
          ! -----------------------------------------


        ruleWidthArr(:) = 0d0   ! grating with variable rule width

        crnt_Elt                = 0
        crnt_traced_ray         = 0
        m_err_ray               = 0
        tAsphCoef               = 0
        nValidRays              = 0
        iDrawRay_global         = 0
        pgplotDrawPlane         = 0
        numGradInd              = 0
        RayTgtElt               = 0

        nHexLenlets             =   91     ! hex lens array is hardwired,
        nRecLenlets             = 2601     ! 51*51 rec lens array by default

        ! Supporting FZP grating models
        Dielectric              = 1        ! dielectric lens (grating)
        Metal                   = 2        ! metal lens (grating)


        RRayPosHis(:,:)         = 0d0

        NewIndRef               = 0d0
        PolyVtx3D(:,:)          = 0d0
        UDxDrawGrid(:)          = 0d0
        UDyDrawGrid(:)          = 0d0
        UDzDrawGrid(:)          = 0d0
        OPDRefRayLen            = 0d0

        LBWKnoPrint             = .FALSE.
        LNewIndRef              = .FALSE.
        ifSave3DApVec           = .FALSE.
        ifSRT                   = .FALSE.
        LCalcWFElt              = .FALSE.
        ifCtraceCalled          = .FALSE.
        Rx_FEXCentrFlg          = .TRUE.
        LShowDTime              = .TRUE.
        LudDrawGrid             = .FALSE.
        OPDRefRayLen_FLG        = .FALSE.
        LRayTgtElt              = .FALSE.
        ShowMetData_FLG         = .FALSE.
        saveOPD_Flg             = .FALSE.
        SaveRayPosHist_Flg      = .FALSE.
        DumpRayPosHist_Flg      = .FALSE.
        SaveVis3d_dat_Flg       = .FALSE.
        IsOverDraw              = .FALSE.
        LUseChfRayIfOK          = LOpdRefChief  ! the session option
        iOpdRefSrc              = iOpdRefSesSrc
        ! ------------------

        opdRayMask(:,:)         = 0
        opdValid(:,:)           = 0
        gradInd_kmax(:,:)       = 0
        GratingMaterial(:)      = 0

        PolyVtx3DSav(:,:,:)     = 0d0
!-->    2026-12-28: only when a trace wrote them (see RayHistDirty)
        if (RayHistDirty) RayPosHist(:,:,:) = 0d0
        if (GradIndPathDirty) gradIndRayPath(:,:,:,:) = 0d0
        GradIndPathDirty = .FALSE.
!<--

        TotalLensletsArray(:)   = 0
        HexLensletIdx(:)        = 0
        RecLensletIdx(:)        = 0
        iElt2iGradInd(:)        = 0

!-->    2026-12-28: with RayPosHist, only when a trace wrote them
        if (RayHistDirty) LRayOKHist(:,:) = .FALSE.
        RayHistDirty = .FALSE.
!<--
        Poly3DApVecL(:)         = .FALSE.

        IsVarIndRefElt(:)       = .FALSE.
        IsGrinRefElt(:)         = .FALSE.

        CRIncidDir(:,:)         = 0d0
        CROutgoDir(:,:)         = 0d0
        CRIncidPosNom(:,:)      = 0d0
        CRIncidPos(:,:)         = 0d0
        CRIncidSurfN(:,:)       = 0d0
        CRXLoc(:,:)             = 0d0
        CRYLoc(:,:)             = 0d0
        CRNhat(:,:)             = 0d0
        VarStrtIndRef           = 0d0
        VarCurIndRef            = 0d0
        rayTC(:)                = (0d0, 0d0)    ! transmission coefficient for rays

        taperFactor(:)          = 1d0           ! default: no tapering

        LensletStrArray(:,:) = LensletStr(Ltri    = 0,
     &                                    Rtri    = 0,
     &                                    Xtri    = 0,
     &                                    RecXtri = 0,
     &                                    RecYtri = 0,
     &                                    IndRef  = 0d0,
     &                                    Xctr    = 0d0,
     &                                    Yctr    = 0d0,
     &                                    NgbDist = 0d0)


        end Subroutine ray_mod_init_vars


#if 1
        ! For matlab/mex interface
        Subroutine SetIndRefGrid(iElt,gridData,width)
        Implicit none
        Save

        Integer :: iElt,nx,ny,i,j
        Real*8, dimension(:,:) :: gridData
        Real*8 :: width

        IsVarIndRefElt(iElt)=.TRUE.
        ny=size(gridData,1); nx=size(gridData,2)
        !print*,'SetIndRefGrid: nx,ny=',nx,ny

        ! allocate or re-allocate IndRefGridArr(iElt)%IndRefGrid
        !If (.NOT.allocated(IndRefGridArr(iElt)%IndRefGrid)) Then

        If (.NOT.allocated(IndRefGridArr(iElt)%IndRefGrid)
     &      .OR. (size(IndRefGridArr(iElt)%IndRefGrid,1)/=nx)
     &      .OR. (size(IndRefGridArr(iElt)%IndRefGrid,2)/=ny))
     &  Then
          if (allocated(IndRefGridArr(iElt)%IndRefGrid)) then
            deallocate(IndRefGridArr(iElt)%IndRefGrid)
          end if
          allocate(IndRefGridArr(iElt)%IndRefGrid(ny+1,nx+1))
        End If

        IndRefGridArr(iElt)%IndRefGrid=1d0
        IndRefGridArr(iElt)%IndRefGrid(1:ny,1:nx)=gridData(1:ny,1:nx)
        IndRefGridArr(iElt)%width=width
        End Subroutine SetIndRefGrid
#endif
	End Module traceutil_mod

