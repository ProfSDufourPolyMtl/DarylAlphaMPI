      module PorousMediaResiduMod
      use ErrorMod
      use BlasAddonsMod
      use ElementMod
      use QuadratureMod
      use NodalInterpolationMod
      implicit none 
!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: PMResiduWorkspace
      private
         double precision,dimension(:),pointer       :: RESIDU  =>NULL()
         double precision,dimension(:,:),pointer     :: VRESIDU =>NULL()
         double precision,dimension(:,:),pointer     :: DVRESIDU=>NULL() 
         
         logical  :: INITIALIZED = .false.
      end type PMResiduWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
!       private                                         :: FDDConvectionU
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(PMResiduWorkspace), intent(inout)    :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'PMResiduInitialize')
         return
      endif
      
! CORPS DE LA FONCTION 
      allocate(RW%RESIDU(MAXNBELDOF),stat=err)
      if(err==0) allocate(RW%VRESIDU(MAXNBELDOF,3),stat=err)
      if(err==0) allocate(RW%DVRESIDU(MAXNBELDOF,MAXQUAD),stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'PMResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine PMResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(PMResiduWorkspace), intent(inout)  :: RW
      integer, intent(out)                    :: err
      
! VERIFICATION 
      if(.not. RW%INITIALIZED)then 
         err = OK()
         return
      endif
      
! CORPS DE LA FONCTION 
      deallocate(RW%RESIDU)
      deallocate(RW%VRESIDU)
      deallocate(RW%DVRESIDU)
      
      nullify(RW%RESIDU)
      nullify(RW%VRESIDU)
      nullify(RW%DVRESIDU)
     
      RW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine PMResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMPressCont
     &  (
     &  RW, ED, U, PsiU, GradPsiU, nbPsiU, P, PhiP, nbPhiP, A1, A2, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(PMResiduWorkspace), intent(inout)            :: RW
      type(ElementData), intent(in)                     :: ED
      double precision, dimension(:), intent(in)        :: U
      double precision, dimension(:,:,:), intent(in)    :: PsiU
      double precision, dimension(:,:,:,:), intent(in)  :: GradPsiU
      integer, intent(in)                               :: nbPsiU
      double precision, dimension(:), intent(in)        :: P
      double precision, dimension(:,:), intent(in)      :: PhiP
      integer, intent(in)                               :: nbPhiP
      double precision, intent(in)                      :: A1
      double precision, intent(in)                      :: A2
      integer, intent(in)                               :: nbQuad
      double precision, dimension(:), intent(in)        :: weight
      double precision, intent(in)                      :: jac
      logical, intent(in)                               :: buildMat
      logical, intent(in)                               :: diff
      double precision, dimension(:,:), intent(inout)   :: elMat
      double precision, dimension(:), intent(inout)     :: elRHS
      integer, intent(out)                              :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: l            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0
      integer                                   :: UOffset      = 0 


! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)
      UOffset = getElVarOffset(ED,'U',err)

! CALCUL DU RW%RESIDU DE PRESSION ET DE CONTINUITE
      do l = 1, nbPhiP
        call DZEROS(nbPsiU, RW%RESIDU(1:nbPsiU))
! INTEGRATION
        do k = 1, nbQuad
! RW%RESIDU 
          RW%RESIDU(1:nbPsiU) =
     &    RW%RESIDU(1:nbPsiU) +
     &    PhiP(l,k)*(
     &    GradPsiU(1:nbPsiU,1,1,k)+GradPsiU(1:nbPsiU,2,2,k)+
     &    GradPsiU(1:nbPsiU,3,3,k)
     &    )*weight(k)
        enddo
        
        RW%RESIDU(1:nbPsiU) = 
     &  RW%RESIDU(1:nbPsiU)*ABS(jac)

        CINDEX = POffset + l
        FINDEX = UOffset + 1
        LINDEX = UOffset + nbPsiU
        
        if(buildMat) then
          elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
     &                                  - RW%RESIDU(1:nbPsiU)*A1
! SYMETRIE
          elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
     &                                  - RW%RESIDU(1:nbPsiU)*A2
        endif 

        elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        + RW%RESIDU(1:nbPsiU)*P(l)*A1
! SYMETRIE
        do n = 1, nbPsiU
          elRHS(CINDEX) = elRHS(CINDEX) + RW%RESIDU(n)*U(n)*A2
        enddo
      enddo

      err = OK()
      return
      end subroutine PMPressCont
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMMassU
     &  (
     &  RW, ED, U, PsiU, nbPsiU, PMDiffCoeffk, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(PMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:,:), intent(in)  :: PsiU
      integer, intent(in)                             :: nbPsiU
      double precision, dimension(:), intent(in)      :: PMDiffCoeffk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: UOffset      = 0 
      
! INITIALISATION
      UOffset = getElVarOffset(ED,'U',err)


! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPsiU
        call DZEROS(nbPsiU, RW%RESIDU(1:nbPsiU))
        do k = 1, nbQuad
          RW%RESIDU(1:nbPsiU) =
     &    RW%RESIDU(1:nbPsiU) +
     &    (1.0d0/PMDiffCoeffk(k))*(
     &    PsiU(n,1,k)*PsiU(1:nbPsiU,1,k)+
     &    PsiU(n,2,k)*PsiU(1:nbPsiU,2,k)+
     &    PsiU(n,3,k)*PsiU(1:nbPsiU,3,k)
     &    )*weight(k) 
        enddo 
        RW%RESIDU(1:nbPsiU)=RW%RESIDU(1:nbPsiU)*ABS(jac)*A

        CINDEX = UOffset + n
        FINDEX = UOffset + 1
        LINDEX = UOffset + nbPsiU

! AJOUT A LA MATRICE ELEMENTAIRE
        if(buildMat)then
          elMat(FINDEX:LINDEX,CINDEX) = 
     &    elMat(FINDEX:LINDEX,CINDEX) +
     &    RW%RESIDU(1:nbPsiU)
        endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) - 
     &  RW%RESIDU(1:nbPsiU)*U(n)
      enddo 

      err = OK()
      return
      end subroutine PMMassU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMMassP
     &  (
     &  RW, ED, P, PhiP, nbPhiP, PMReactCoeffk, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(PMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:), intent(in)    :: PhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:), intent(in)      :: PMReactCoeffk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0 
      
! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiP
        call DZEROS(nbPhiP, RW%RESIDU(1:nbPhiP))

        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiP) =
     &    RW%RESIDU(1:nbPhiP) +
     &    PMReactCoeffk(k)*PhiP(n,k)*weight(k)*PhiP(1:nbPhiP,k)     
        enddo 
        RW%RESIDU(1:nbPhiP)=RW%RESIDU(1:nbPhiP)*ABS(jac)*A

        CINDEX = POffset + n
        FINDEX = POffset + 1
        LINDEX = POffset + nbPhiP

! AJOUT A LA MATRICE ELEMENTAIRE
        if(buildMat)then
          elMat(FINDEX:LINDEX,CINDEX) = 
     &    elMat(FINDEX:LINDEX,CINDEX) -
     &    RW%RESIDU(1:nbPhiP)
        endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) +
     &  RW%RESIDU(1:nbPhiP)*P(n)
         
      enddo 

      err = OK()
      return
      end subroutine PMMassP
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMForce
     &  (
     &  RW, ED, PhiP, nbPhiP, Forcek, DForcek, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(PMResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiP
      integer, intent(in)                             :: nbPhiP
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      POffset = getElVarOffset(ED,'P',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 
     &         + ABS(Forcek(k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:nbPhiP) = 0.0d0

      do k = 1, nbQuad
        FINDEX = 1
        LINDEX = nbPhiP

        RW%RESIDU(FINDEX:LINDEX) = 
     &  RW%RESIDU(FINDEX:LINDEX) +
     &  Forcek(k)*weight(k)*PhiP(1:nbPhiP,k)
      enddo
      RW%RESIDU(1:nbPhiP) = RW%RESIDU(1:nbPhiP)*ABS(jac)*A

      FINDEX = POffset + 1
      LINDEX = POffset + nbPhiP
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                   - RW%RESIDU(1:nbPhiP)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
!       if(buildMat .and. diff)then 
! ! CALCUL DE L'INTEGRAL DE LA DERIVEE
! ! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
! !        FACILE A CODER COMME CA.
!         do n = 1, ELDOF
!           normInf = DNRMINF(nbQuad,DForcek(n,1:nbQuad))

!           if(normInf > 0.0d0)then
!             RW%RESIDU(1:nbPhiP) = 0.0d0
!             FINDEX = 1
!             LINDEX = nbPhiP
!             do k = 1, nbQuad
!               RW%RESIDU(FINDEX:LINDEX) = 
!      &        RW%RESIDU(FINDEX:LINDEX) +
!      &        DForcek(n,k)*PhiP(1:nbPhiP,k)*weight(k)
!             enddo 
            
!             RW%RESIDU(1:nbPhiP)  = RW%RESIDU(1:nbPhiP)*ABS(jac)*A
               
!             FINDEX = POffset + 1
!             LINDEX = POffset + nbPhiP
!             CINDEX = n
!             elMat(FINDEX:LINDEX,CINDEX) = 
!      &      elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPhiP)
!           endif
!         enddo 
!       endif 
      err = OK()
      return
      end subroutine PMForce
!======================================================================!
!                                                                      !
!======================================================================!

      end module PorousMediaResiduMod
