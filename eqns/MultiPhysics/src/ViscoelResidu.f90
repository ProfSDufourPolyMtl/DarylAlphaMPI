      module ViscoelResiduMod
      use ErrorMod
      use BlasAddonsMod
      use ElementMod
      use QuadratureMod
      use NodalInterpolationMod
      use SUPGParameterMod
      use ConstantMod
      implicit none 
!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: VEResiduWorkspace
      private
         double precision,dimension(:),pointer       :: RESIDU  =>NULL()
         double precision,dimension(:,:),pointer     :: VRESIDU =>NULL()
         double precision,dimension(:,:),pointer     :: DVRESIDU=>NULL()
         double precision,dimension(:,:),pointer     :: ETA     =>NULL()
         double precision,dimension(:,:,:),pointer   :: GRADETA =>NULL()
         double precision,dimension(:,:,:,:),pointer :: HESETA  =>NULL()
         double precision,dimension(:), pointer      :: TAU     =>NULL()
         
         logical  :: INITIALIZED = .false.
      end type VEResiduWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
!       private                                   :: TRDTransportF
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(VEResiduWorkspace), intent(inout)    :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'VEResiduInitialize')
         return
      endif
      
! CORPS DE LA FONCTION 
      allocate(RW%RESIDU(MAXNBELDOF),stat=err)
      if(err==0) allocate(RW%VRESIDU(MAXNBELDOF,3),stat=err)
      if(err==0) allocate(RW%DVRESIDU(MAXNBELDOF,MAXQUAD),stat=err)
      if(err==0) allocate(RW%ETA(MAXVARDOF,MAXQUAD),stat=err)
      if(err==0) allocate(RW%GRADETA(MAXVARDOF,3,MAXQUAD),stat=err)
      if(err==0) allocate(RW%HESETA(MAXVARDOF,3,3,MAXQUAD),stat=err)
      if(err==0) allocate(RW%TAU(MAXQUAD),stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'VEResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine VEResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(VEResiduWorkspace), intent(inout)    :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(.not. RW%INITIALIZED)then 
         err = OK()
         return
      endif
      
! CORPS DE LA FONCTION 
      deallocate(RW%RESIDU)
      deallocate(RW%VRESIDU)
      deallocate(RW%DVRESIDU)
      deallocate(RW%ETA)
      deallocate(RW%GRADETA)
      deallocate(RW%HESETA)
      deallocate(RW%TAU)
      
      nullify(RW%RESIDU)
      nullify(RW%VRESIDU)
      nullify(RW%DVRESIDU)
      nullify(RW%ETA)
      nullify(RW%GRADETA)
      nullify(RW%HESETA)
      nullify(RW%TAU)
     
      RW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine VEResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEConvecTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, GradPhiTij, nbPhiTij, 
     &  GradTijk, A, lambda, nbQuad, weight, jac, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) +
     &      (Uk(1,k)*GradPhiTij(n,1,k) + 
     &       Uk(2,k)*GradPhiTij(n,2,k) +
     &       Uk(3,k)*GradPhiTij(n,3,k) 
     &      )*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
         enddo

         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VEConvecTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VETimeMassTau
     &  (
     &  RW, ED, dTijdt, PhiTij, nbPhiTij, Cj, A, lambda, nbQuad, 
     &  weight, jac,buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: dTijdt
      double precision, dimension(:,:), intent(in)    :: PhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) =
     &      RW%RESIDU(1:nbPhiTij) +
     &      PhiTij(n,k)*lambda(k)*weight(k)*
     &      PhiTij(1:nbPhiTij,k)
         enddo 
         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(3,3,n)

      enddo

      err = OK()
      return
      end subroutine VETimeMassTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGConvecTau
     &  (
     &  RW, ED, PhiU, nbPhiU, UNI, Tij, GradPhiTij, nbPhiTij, Uk,  
     &  GradTijk, A, lambda, nbQuad, weight, jac, elDim, buildMat, diff,  
     &  elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      type(NodalInterp), intent(in)                   :: UNI
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      integer                                   :: UOffset

      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0
      double precision                          :: invdU        = 0.0d0

! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)

      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                      + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                      + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) + 
     &      RW%ETA(n,k)*lambda(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)*
     &      weight(k)
         enddo
         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)
      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       if(buildMat .and. diff)then
!          invdU = 1.0d0/CST_DU

!          do n = 1, 3*nbPhiU
!             call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! ! INTEGRATION
!             do k = 1, nbQuad

!                call VectShiftNI
!      &         (
!      &         UNI, CST_DU, Uk(1:3,k), n, k, UkpdUn, err
!      &         )

!                call VectShiftNI
!      &         (
!      &         UNI, -CST_DU, Uk(1:3,k), n, k, UkmdUn, err
!      &         )

!                RW%RESIDU(1:nbPhiTij) = 
!      &         RW%RESIDU(1:nbPhiTij) +
!      &         ((UkpdUn(1)*GradTijk(1,k) +
!      &           UkpdUn(2)*GradTijk(2,k) +
!      &           UkpdUn(3)*GradTijk(3,k)
!      &          )*
!      &          (UkpdUn(1)*GradPhiTij(1:nbPhiTij,1,k) + 
!      &           UkpdUn(2)*GradPhiTij(1:nbPhiTij,2,k) +
!      &           UkpdUn(3)*GradPhiTij(1:nbPhiTij,3,k)
!      &          )-
!      &          (UkmdUn(1)*GradTijk(1,k) +
!      &           UkmdUn(2)*GradTijk(2,k) +
!      &           UkmdUn(3)*GradTijk(3,k)
!      &          )*
!      &          (UkmdUn(1)*GradPhiTij(1:nbPhiTij,1,k) + 
!      &           UkmdUn(2)*GradPhiTij(1:nbPhiTij,2,k) +
!      &           UkmdUn(3)*GradPhiTij(1:nbPhiTij,3,k)
!      &          ))*lambda(k)*RW%TAU(k)*weight(k)*0.5d0*invdU
!             enddo
!             RW%RESIDU(1:nbPhiTij) = 
!      &      RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! ! COMPOSANTE T_11
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 1
!             LINDEX = TauOffset + nbPhiTij
!             CINDEX = TauOffset + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_12
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + nbPhiTij + 1
!             LINDEX = TauOffset + 2*nbPhiTij
!             CINDEX = TauOffset + nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_13
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 2*nbPhiTij + 1
!             LINDEX = TauOffset + 3*nbPhiTij
!             CINDEX = TauOffset + 2*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)


! ! COMPOSANTE T_22
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 3*nbPhiTij + 1
!             LINDEX = TauOffset + 4*nbPhiTij
!             CINDEX = TauOffset + 3*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_23
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 4*nbPhiTij + 1
!             LINDEX = TauOffset + 5*nbPhiTij
!             CINDEX = TauOffset + 4*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_33
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 5*nbPhiTij + 1
!             LINDEX = TauOffset + 6*nbPhiTij
!             CINDEX = TauOffset + 5*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

!          enddo 
!       endif 

      err = OK()
      return
      end subroutine VESUPGConvecTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGTimeMassTau
     &  (
     &  RW, ED, PhiU, nbPhiU, dTijdt, PhiTij, GradPhiTij, nbPhiTij, Uk, 
     &  dTijkdt, Cj, A, lambda, nbQuad, weight, jac, elDim, buildMat, 
     &  diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: dTijdt
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: dTijkdt
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)
      
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                   + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                   + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

         do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) =
     &    RW%RESIDU(1:nbPhiTij) +
     &    PhiTij(n,k)*lambda(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(3,3,n)

      enddo

! ! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
!       if(buildMat .and. diff)then
! ! CONSTRUCTION DU TERME DE SUPGMassF
!          do n = 1, nbPhiU
!             do i = 1, 3

! ! COMPOSANTE T_11
!               call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

!               do k = 1, nbQuad
!                   RW%RESIDU(1:nbPhiTij) =
!      &            RW%RESIDU(1:nbPhiTij) +
!      &            DTijkDt(1,1,k)*(PhiU(n,k)*GradPhiTij(1:nbPhiTij,i,k))*
!      &            RW%TAU(k)*weight(k)
!               enddo 
!               RW%RESIDU(1:nbPhiTij) = 
!      &        RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! ! AJOUT A LA MATRICE ELEMENTAIRE
!               FINDEX = TauOffset + 1
!               LINDEX = TauOffset + nbPhiTij
!               CINDEX = UOffset + n + (i-1)*nbPhiU

!               elMat(FINDEX:LINDEX, CINDEX) = 
!      &        elMat(FINDEX:LINDEX, CINDEX) +
!      &        RW%RESIDU(1:nbPhiTij)

! ! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
!                FINDEX = FOffset + 1
!                LINDEX = FOffset + nbPhiF
!                CINDEX = UOffset + n + (i-1)*nbPhiU

! ! AJOUT A LA MATRICE ELEMENTAIRE
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) +
!      &         RW%RESIDU(1:nbPhiF)


!             enddo 
!          enddo
!       endif

      err = OK()
      return
      end subroutine VESUPGTimeMassTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEForce
     &  (
     &  RW, ED, PhiTij, nbPhiTij, Forcek, A, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:), intent(in)  :: Forcek
!       double precision, dimension(:,:), intent(in)    :: DForcek
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! Composante T_11
      call DZEROS(nbPhiTij,RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(1,1,k)*weight(k)*PhiTij(1:nbPhiTij,k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 1
      LINDEX = TauOffset + nbPhiTij
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_12
      call DZEROS(nbPhiTij,RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(1,2,k)*weight(k)*PhiTij(1:nbPhiTij,k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + nbPhiTij + 1
      LINDEX = TauOffset + 2*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_13
      call DZEROS(nbPhiTij,RW%RESIDU(1:nbPhiTij)) 

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(1,3,k)*weight(k)*PhiTij(1:nbPhiTij,k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 2*nbPhiTij + 1
      LINDEX = TauOffset + 3*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_22
      call DZEROS(nbPhiTij,RW%RESIDU(1:nbPhiTij)) 

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(2,2,k)*weight(k)*PhiTij(1:nbPhiTij,k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 3*nbPhiTij + 1
      LINDEX = TauOffset + 4*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_23
      call DZEROS(nbPhiTij,RW%RESIDU(1:nbPhiTij)) 

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(2,3,k)*weight(k)*PhiTij(1:nbPhiTij,k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 4*nbPhiTij + 1
      LINDEX = TauOffset + 5*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_33
      call DZEROS(nbPhiTij,RW%RESIDU(1:nbPhiTij)) 

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(3,3,k)*weight(k)*PhiTij(1:nbPhiTij,k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 5*nbPhiTij + 1
      LINDEX = TauOffset + 6*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! !TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
!       if(buildMat .and. diff)then 
! ! CALCUL DE L'INTEGRAL DE LA DERIVEE
! ! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
! !        FACILE A CODER COMME CA.
!          do n = 1, ELDOF
!             normInf = DNRMINF(nbQuad,DForcek(n,1:nbQuad))
            
!             if(normInf > 0.0d0)then
!                RW%RESIDU(1:nbPhiF) = 0.0d0
               
!                do k = 1, nbQuad
!                   RW%RESIDU(1:nbPhiF) = 
!      &            RW%RESIDU(1:nbPhiF) +
!      &            DForcek(n,k)*PhiF(1:nbPhiF,k)*weight(k)
!                enddo 
!                RW%RESIDU(1:nbPhiF)  = RW%RESIDU(1:nbPhiF)*ABS(jac)*A
               
!                FINDEX = FOffset + 1
!                LINDEX = FOffset + nbPhiF
!                CINDEX = n
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPhiF)
!             endif
!          enddo 
!       endif 
      err = OK()
      return
      end subroutine VEForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGForce
     &  (
     &  RW, ED, PhiTij, GradPhiTij, nbPhiTij, PhiU, nbPhiU, Uk, Forcek, 
     &  A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Forcek
!       double precision, dimension(:,:), intent(in)    :: DForcek
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS     
      logical, intent(in)                             :: DG  
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      integer                                   :: UOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getVarNBELDOF(ED,'U1', err)
          
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif
      
      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                      + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                      + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! Composante T_11
      call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(1,1,k)*weight(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 1
      LINDEX = TauOffset + nbPhiTij
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_12
      call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(1,2,k)*weight(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + nbPhiTij + 1
      LINDEX = TauOffset + 2*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_13
      call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(1,3,k)*weight(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 2*nbPhiTij + 1
      LINDEX = TauOffset + 3*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_22
      call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(2,2,k)*weight(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 3*nbPhiTij + 1
      LINDEX = TauOffset + 4*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_23
      call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(2,3,k)*weight(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 4*nbPhiTij + 1
      LINDEX = TauOffset + 5*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)

! COMPOSANTE T_33
      call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiTij) = 
     &   RW%RESIDU(1:nbPhiTij) +
     &   Forcek(3,3,k)*weight(k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

      FINDEX = TauOffset + 5*nbPhiTij + 1
      LINDEX = TauOffset + 6*nbPhiTij

      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:nbPhiTij)
     
! !TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
!       if(buildMat .and. diff)then 
! ! CALCUL DE L'INTEGRAL DE LA DERIVEE
! ! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
! !        FACILE A CODER COMME CA.
!          do n = 1, ELDOF
!             normInf = DNRMINF(nbQuad,DForcek(n,1:nbQuad))
            
!             if(normInf > 0.0d0)then
!                RW%RESIDU(1:nbPhiF) = 0.0d0
               
!                do k = 1, nbQuad
!                   RW%RESIDU(1:nbPhiF) = 
!      &            RW%RESIDU(1:nbPhiF) +
!      &            DForcek(n,k)*weight(k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)
!                enddo 
!                RW%RESIDU(1:nbPhiF)  = RW%RESIDU(1:nbPhiF)*ABS(jac)*A
               
!                FINDEX = FOffset + 1
!                LINDEX = FOffset + nbPhiF
!                CINDEX = n
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPhiF)
!             endif
!          enddo 
         
! ! AUTRE MORCEAU
!          do n = 1, nbPhiU
!             do i = 1, 3
!                call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

!                do k = 1, nbQuad
!                   RW%RESIDU(1:nbPhiF) =
!      &            RW%RESIDU(1:nbPhiF) +
!      &            Forcek(k)*(PhiU(n,k)*GradPhiF(1:nbPhiF,i,k))*
!      &            RW%TAU(k)*weight(k)
!                enddo 
!                RW%RESIDU(1:nbPhiF) = 
!      &         RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! ! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
!                FINDEX = FOffset + 1
!                LINDEX = FOffset + nbPhiF
!                CINDEX = UOffset + n + (i-1)*nbPhiU

! ! AJOUT A LA MATRICE ELEMENTAIRE

!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) +
!      &         RW%RESIDU(1:nbPhiF)
!             enddo 
!          enddo         
!       endif 
      err = OK()
      return
      end subroutine VESUPGForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEMassTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, GradUk, Tij, PhiTij, GradPhiTij, 
     &  nbPhiTij, GradTijk, A, lambda, nbQuad, weight, jac, buildMat, 
     &  diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! ON CONSIDERE LA STRUCTURE MATRICIELLE SUIVANTE:
! | A_11 A_12 A_13   0    0    0  |   | T_11 |   | B_1 |
! | A_21 A_22 A_23 A_24 A_25   0  |   | T_12 |   | B_2 |
! | A_31 A_32 A_33   0  A_35 A_36 | * | T_13 | = | B_3 |
! |   0  A_42   0  A_44 A_45   0  |   | T_22 |   | B_4 |
! |   0  A_52 A_53 A_54 A_55 A_56 |   | T_23 |   | B_5 |
! |   0    0  A_63   0  A_65 A_66 |   | T_33 |   | B_6 |

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij

! COMPOSANTE T_11

! BLOC A_11
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(1,1,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_12
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(1,2,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_13
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(1,3,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + 2*nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_12

! BLOC A_21
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,1,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_22
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,1,k) +
     &     (-1.0d0)*GradUk(2,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_23
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_24
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_25
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_13

! BLOC A_31
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n 

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_32
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_33
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,1,k) +
     &     (-1.0d0)*GradUk(3,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_35
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_36
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_22

! BLOC A_42
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(2,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_44
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(2,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_45
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(2,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_23

! BLOC A_52
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_53
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_54
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_55
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,2,k) +
     &     (-1.0d0)*GradUk(3,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_56
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_33

! BLOC A_63
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(3,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_65
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(3,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_66
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(3,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*PhiTij(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VEMassTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGMassTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, GradUk, Tij, PhiTij, GradPhiTij, 
     &  nbPhiTij, GradTijk, A, lambda, nbQuad, weight, jac, elDim, 
     &  buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                   + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                   + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! ON CONSIDERE LA STRUCTURE MATRICIELLE SUIVANTE:
! | A_11 A_12 A_13   0    0    0  |   | T_11 |   | B_1 |
! | A_21 A_22 A_23 A_24 A_25   0  |   | T_12 |   | B_2 |
! | A_31 A_32 A_33   0  A_35 A_36 | * | T_13 | = | B_3 |
! |   0  A_42   0  A_44 A_45   0  |   | T_22 |   | B_4 |
! |   0  A_52 A_53 A_54 A_55 A_56 |   | T_23 |   | B_5 |
! |   0    0  A_63   0  A_65 A_66 |   | T_33 |   | B_6 |

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij

! COMPOSANTE T_11

! BLOC A_11
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(1,1,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*RW%TAU(k)*RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_12
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(1,2,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*RW%TAU(k)*RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_13
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(1,3,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*RW%TAU(k)*RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + 2*nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_12

! BLOC A_21
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,1,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*RW%TAU(k)*RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_22
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,1,k) +
     &     (-1.0d0)*GradUk(2,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_23
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,3,k)*PhiTij(n,k)
     &    )*lambda(k)*weight(k)*RW%TAU(k)*RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_24
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_25
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_13

! BLOC A_31
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n 

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_32
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_33
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,1,k) +
     &     (-1.0d0)*GradUk(3,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_35
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_36
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(1,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_22

! BLOC A_42
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(2,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_44
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(2,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_45
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(2,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_23

! BLOC A_52
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_53
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_54
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(3,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_55
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,2,k) +
     &     (-1.0d0)*GradUk(3,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_56
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-1.0d0)*GradUk(2,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_33

! BLOC A_63
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(3,1,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_65
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(3,2,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_66
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     (-2.0d0)*GradUk(3,3,k)
     &    )*PhiTij(n,k)*lambda(k)*weight(k)*RW%TAU(k)*
     &    RW%ETA(1:nbPhiTij,k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VESUPGMassTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VENumFluxTij
     &  (
     &  RW, ED, Tij, FaceDDL, PhiTij2D, nbPhiTij, FaceUk, inflowFace, A,  
     &  lambda2D, elNbFace, FaceNormal, nbQuad2D, weight2D, FaceJac2D,  
     &  elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENTS
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:,:), intent(in):: FaceDDL
      double precision, dimension(:,:,:), intent(in)  :: PhiTij2D
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:), intent(in)  :: FaceUk
      logical, dimension(:), intent(in)               :: inflowFace
      double precision, intent(in)                    :: A
      double precision, dimension(:,:), intent(in)    :: lambda2D
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err  

! VARIABLES
      integer                                     :: i 
      integer                                     :: n 
      integer                                     :: k 
      integer                                     :: LINDEX
      integer                                     :: CINDEX 
      integer                                     :: FINDEX 

      do n = 1, nbPhiTij
        do i = 1, elNbFace
   
          call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
     
          if(inflowFace(i))then
            do k = 1, nbQuad2D
!   INTEGRATION DE -(U*n)Phi_i*Phi_j
              RW%RESIDU(1:nbPhiTij) = 
     &          RW%RESIDU(1:nbPhiTij) -
     &          (
     &           FaceUk(1,k,i)*FaceNormal(i,1) +
     &           FaceUk(2,k,i)*FaceNormal(i,2) +
     &           FaceUk(3,k,i)*FaceNormal(i,3)
     &          )*weight2D(k)*lambda2D(i,k)*PhiTij2D(i,n,k)*
     &          PhiTij2D(i,1:nbPhiTij,k) 
            enddo

            RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*
     &                              abs(FaceJac2D(i))*A 

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 1
            LINDEX = nbPhiTij
            CINDEX = n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(1,1,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(1,1,n,i)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = nbPhiTij + 1
            LINDEX = 2*nbPhiTij
            CINDEX = nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(1,2,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(1,2,n,i)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 2*nbPhiTij + 1
            LINDEX = 3*nbPhiTij
            CINDEX = 2*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(1,3,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(1,3,n,i)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 3*nbPhiTij + 1
            LINDEX = 4*nbPhiTij
            CINDEX = 3*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(2,2,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(2,2,n,i)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 4*nbPhiTij + 1
            LINDEX = 5*nbPhiTij
            CINDEX = 4*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(2,3,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(2,3,n,i)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 5*nbPhiTij + 1
            LINDEX = 6*nbPhiTij
            CINDEX = 5*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(3,3,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(3,3,n,i)

          endif
        enddo      
      enddo

      err = OK()
      return

      end subroutine VENumFluxTij
!======================================================================!
!                                                                      !
!======================================================================!

!                      MODELES VISCOELASTIQUES                         !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEOldroyldBTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, GradPhiTij, nbPhiTij, 
     &  GradTijk, A, lambda, nbQuad, weight, jac, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) +
     &      PhiTij(n,k)*weight(k)*PhiTij(1:nbPhiTij,k)
         enddo

         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VEOldroyldBTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGOldroyldBTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, GradPhiTij, nbPhiTij, 
     &  GradTijk, A, lambda, nbQuad, weight, jac, elDim, buildMat, diff, 
     &  elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      double precision, dimension(:), intent(in)      :: lambda
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                   + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                   + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) +
     &      PhiTij(n,k)*RW%TAU(k)*weight(k)*RW%ETA(1:nbPhiTij,k)
         enddo

         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VESUPGOldroyldBTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEPTTTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, GradPhiTij, 
     &  nbPhiTij, GradTijk, A1, A2, lambda, eps, eta, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:), intent(in)  :: Tijk
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
      double precision, dimension(:), intent(in)      :: lambda
      double precision, dimension(:), intent(in)      :: eps
      double precision, dimension(:), intent(in)      :: eta
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      double precision                          :: ddum         = 0.0d0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            ddum = Tijk(1,1,k) + Tijk(2,2,k) + Tijk(3,3,k)
            ddum = exp(A2*lambda(k)*eps(k)*ddum/eta(k))
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) +
     &      ddum*PhiTij(n,k)*weight(k)*PhiTij(1:nbPhiTij,k)
         enddo

         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VEPTTTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGPTTTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, GradPhiTij, 
     &  nbPhiTij, GradTijk, A1, A2, lambda, eps, eta, nbQuad, weight, 
     &  jac, elDim, buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:), intent(in)  :: Tijk
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
      double precision, dimension(:), intent(in)      :: lambda
      double precision, dimension(:), intent(in)      :: eps
      double precision, dimension(:), intent(in)      :: eta
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      double precision                          :: ddum         = 0.0d0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                   + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                   + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            ddum = Tijk(1,1,k) + Tijk(2,2,k) + Tijk(3,3,k)
            ddum = exp(A2*lambda(k)*eps(k)*ddum/eta(k))
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) +
     &      ddum*PhiTij(n,k)*weight(k)*RW%TAU(k)*RW%ETA(1:nbPhiTij,k)
         enddo

         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VESUPGPTTTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEGiesekusTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, GradPhiTij, 
     &  nbPhiTij, GradTijk, A1, A2, lambda, alpha, eta, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:), intent(in)  :: Tijk
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
      double precision, dimension(:), intent(in)      :: lambda
      double precision, dimension(:), intent(in)      :: alpha
      double precision, dimension(:), intent(in)      :: eta
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! ON CONSIDERE LA STRUCTURE MATRICIELLE SUIVANTE:
! | A_11 A_12 A_13   0    0    0  |   | T_11 |   | B_1 |
! | A_21 A_22 A_23 A_24 A_25   0  |   | T_12 |   | B_2 |
! | A_31 A_32 A_33   0  A_35 A_36 | * | T_13 | = | B_3 |
! |   0  A_42   0  A_44 A_45   0  |   | T_22 |   | B_4 |
! |   0  A_52 A_53 A_54 A_55 A_56 |   | T_23 |   | B_5 |
! |   0    0  A_63   0  A_65 A_66 |   | T_33 |   | B_6 |

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij

! COMPOSANTE T_11

! BLOC A_11
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,1,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_12
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)**PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_13
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + 2*nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_12

! BLOC A_22
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,1,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_24
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_25
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_13

! BLOC A_33
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,1,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_35
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_36
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_22

! BLOC A_42
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_44
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_45
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_23

! BLOC A_53
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_55
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_56
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_33

! BLOC A_63
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_65
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_66
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(3,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*weight(k)*PhiTij(1:nbPhiTij,k)/eta(K)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VEGiesekusTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGGiesekusTau
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, Tijk, PhiTij, GradPhiTij, 
     &  nbPhiTij, GradTijk, A1, A2, lambda, alpha, eta, nbQuad, weight, 
     &  jac, elDim, buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:), intent(in)  :: Tijk
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
      double precision, dimension(:), intent(in)      :: lambda
      double precision, dimension(:), intent(in)      :: alpha
      double precision, dimension(:), intent(in)      :: eta
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                   + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                   + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! ON CONSIDERE LA STRUCTURE MATRICIELLE SUIVANTE:
! | A_11 A_12 A_13   0    0    0  |   | T_11 |   | B_1 |
! | A_21 A_22 A_23 A_24 A_25   0  |   | T_12 |   | B_2 |
! | A_31 A_32 A_33   0  A_35 A_36 | * | T_13 | = | B_3 |
! |   0  A_42   0  A_44 A_45   0  |   | T_22 |   | B_4 |
! |   0  A_52 A_53 A_54 A_55 A_56 |   | T_23 |   | B_5 |
! |   0    0  A_63   0  A_65 A_66 |   | T_33 |   | B_6 |

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij

! COMPOSANTE T_11

! BLOC A_11
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,1,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! BLOC A_12
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_13
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1
        LINDEX = TauOffset + nbPhiTij
        CINDEX = TauOffset + 2*nbPhiTij + n

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_12

! BLOC A_22
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,1,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_24
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_25
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + nbPhiTij
        LINDEX = TauOffset + 2*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_13

! BLOC A_33
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,1,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_35
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_36
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 2*nbPhiTij
        LINDEX = TauOffset + 3*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_22

! BLOC A_42
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! BLOC A_44
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 3*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! BLOC A_45
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 3*nbPhiTij
        LINDEX = TauOffset + 4*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_23

! BLOC A_53
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_55
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,2,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_56
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 4*nbPhiTij
        LINDEX = TauOffset + 5*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

! COMPOSANTE T_33

! BLOC A_63
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(1,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 2*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! BLOC A_65
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(2,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(k)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 4*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! BLOC A_66
        call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! INTEGRATION
        do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) = 
     &    RW%RESIDU(1:nbPhiTij) +
     &    (
     &     Tijk(3,3,k)*PhiTij(n,k)
     &    )*A2*lambda(k)*alpha(k)*RW%TAU(k)*weight(k)*
     &    RW%ETA(1:nbPhiTij,k)/eta(K)
        enddo

        RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A1

! AJOUT A LA MATRICE ELEMENTAIRE
        FINDEX = TauOffset + 1 + 5*nbPhiTij
        LINDEX = TauOffset + 6*nbPhiTij
        CINDEX = TauOffset + n + 5*nbPhiTij

        if(buildMat)then
          elMat(FINDEX:LINDEX, CINDEX) = 
     &    elMat(FINDEX:LINDEX, CINDEX) +
     &    RW%RESIDU(1:nbPhiTij)
        endif

        elRHS(FINDEX:LINDEX) = 
     &  elRHS(FINDEX:LINDEX) -
     &  RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VESUPGGiesekusTau
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine computeLogFormRHS
     &           (
     &            Sijk, Forcek, gradUk, lambdak, epsk, alphak, model, 
     &            nbQuad, A, err           
     &           )
! ARGUMENTS 
      double precision, dimension(:,:,:), intent(in)      :: Sijk
      double precision, dimension(:,:,:), intent(inout)   :: Forcek  
      double precision, dimension(:,:,:), intent(in)      :: gradUk
      double precision, dimension(:), intent(in)          :: lambdak 
      double precision, dimension(:), intent(in)          :: epsk
      double precision, dimension(:), intent(in)          :: alphak 
      character(len=*), intent(in)                        :: model 
      integer, intent(in)                                 :: nbQuad
      double precision, intent(in)                        :: A
      integer, intent(inout)                              :: err 
! VARIABLES 
      integer                                           :: i 
      integer                                           :: j
      integer                                           :: k 
      double precision, dimension(3)                    :: F1
      double precision, dimension(3,3)                  :: M1 
      double precision, dimension(3,3)                  :: M2 
      double precision, dimension(3,3)                  :: M3 
      double precision, dimension(3,3)                  :: MEVect
      double precision, dimension(3)                    :: EVal 
      double precision, dimension(10,10)                :: MW 
      double precision, parameter                       :: tol = 1.0d-15

      do k = 1, nbQuad

        if(lambdak(k)==0.0d0)then 

          do i = 1, 3
            call DZEROS(3, Forcek(i,1:3,k))     
          enddo 
          
        else

! CALCUL DES VALEURS PROPRES ET VECTEURS PROPRES 
          MEVect(1:3,1:3) = Sijk(1:3,1:3,k) 

          call DSYEV
     &       (
     &        'V', 'U', 3, MEVect(1:3,1:3), 3, EVal(1:3), 
     &         MW(1:10,1:10), 10, err
     &       )

! CALCUL L'EXPONENTIEL DES VALEURS PROPRES
          EVal(1) = exp(EVal(1))
          EVal(2) = exp(EVal(2))
          EVal(3) = exp(EVal(3))

! CALCUL DE R^t*L*R
          M1(1:3,1:3) = MEVect(1:3,1:3)
          M3(1:3,1:3) = gradUk(1:3,1:3,k)

! CALCUL DE M1*M3 = R^t*L
          call DGEMM
     &       (
     &        'T', 'N', 3, 3, 3, 1.0d0, M1, 3, M3, 3, 0.0d0, M2, 3
     &       )
! CALCUL DE M2*M1 = R^t*L*R 
          call DGEMM
     &       (
     &        'N', 'N', 3, 3, 3, 1.0d0, M2, 3, M1, 3, 0.0d0, M3, 3
     &       )

! CALCUL DE Omega*log(lambda)+log(lambda)*Omega^t 
! ET dot(lambda)*lambda^(-1)
          call compute_LogFormModel
     &       (
     &        F1, EVal, model, epsk(k), lambdak(k), alphak(k), A,
     &        err
     &       )

          do i = 1, 3 
            do j = 1, 3

              if(i/=j)then 
! CALCUL DE LA PARTIE NON DIAGONALE

                if(abs(EVal(i)-EVal(j))>tol)then
                  M1(i,j) = ( log(EVal(j)) - log(EVal(i)) )*
     &                  ( EVal(i)*M3(j,i) + EVal(j)*M3(i,j) )/
     &                  ( EVal(j) - EVal(i) )
                else
                  M1(i,j) = M3(i,j) + M3(j,i)
                endif
          
              else
 ! CALCUL DE LA PARTIE DIAGONALE

                M1(i,j) = 2.0d0*M3(i,i) + F1(i)/EVal(i)
  
              endif 
            enddo 
          enddo

! CALCUL DE R*M1*R^t 
          M2(1:3,1:3) = MEVect(1:3,1:3)
          call DGEMM
     &       (
     &        'N', 'N', 3, 3, 3, 1.0d0, M2, 3, M1, 3, 0.0d0, M3, 3
     &       )
          call DGEMM
     &       (
     &        'N', 'T', 3, 3, 3, 1.0d0, M3, 3, M2, 3, 0.0d0, M1, 3
     &       )

          Forcek(1:3,1:3,k) = M1(1:3,1:3)
      
        endif 

      enddo 

      err = OK()

      end subroutine computeLogFormRHS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine compute_LogFormModel
     &           (
     &            F1, V, model, eps, lambda, alpha, A, err
     &           )
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(inout)     :: F1
      double precision, dimension(:), intent(in)        :: V
      character(len=*), intent(in)                      :: model
      double precision, intent(in)                      :: eps
      double precision, intent(in)                      :: lambda
      double precision, intent(in)                      :: alpha
      double precision, intent(in)                      :: A 
      integer, intent(out)                              :: err

! VARIABLE
      double precision                                  :: trace

! COMPUTE MODEL
      select case(trim(model))
      case('MAXWELL')
        F1(1) = -A*(V(1) - 1.0d0)/(lambda)
        F1(2) = -A*(V(2) - 1.0d0)/(lambda)
        F1(3) = -A*(V(3) - 1.0d0)/(lambda)

      case('OLDROYD-B')
        F1(1) = -A*(V(1) - 1.0d0)/(lambda)
        F1(2) = -A*(V(2) - 1.0d0)/(lambda)
        F1(3) = -A*(V(3) - 1.0d0)/(lambda)
      case('PHAN-TIEN-TANNER')
        trace = V(1) + V(2) + V(3)
!         F1(1) = -( 1.0d0 + eps*(trace-3.0d0)/lambda )*(V(1) - 1.0d0)
!         F1(2) = -( 1.0d0 + eps*(trace-3.0d0)/lambda )*(V(2) - 1.0d0)
!         F1(3) = -( 1.0d0 + eps*(trace-3.0d0)/lambda )*(V(2) - 1.0d0)

        F1(1) = -A*( exp(eps*(trace-3.0d0))/(lambda) )*(V(1) - 1.0d0)
        F1(2) = -A*( exp(eps*(trace-3.0d0))/(lambda) )*(V(2) - 1.0d0)
        F1(3) = -A*( exp(eps*(trace-3.0d0))/(lambda) )*(V(2) - 1.0d0)

      case('GIESEKUS')
        F1(1) = 
     &     -A*( (1.0d0+alpha*(V(1)-1.0d0))/(lambda) )*(V(1) - 1.0d0)
        F1(2) = 
     &     -A*( (1.0d0+alpha*(V(2)-1.0d0))/(lambda) )*(V(2) - 1.0d0)
        F1(3) = 
     &     -A*( (1.0d0+alpha*(V(3)-1.0d0))/(lambda) )*(V(3) - 1.0d0)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'NSViscoelasticModel1')
      end select

      err = OK()
      return
      end subroutine compute_LogFormModel
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VEConvecTauLC
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, Tij, PhiTij, GradPhiTij, nbPhiTij, 
     &  GradTijk, A, nbQuad, weight, jac, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 


! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! CALCUL dU RW%RESIDU DU TERME DE CONVECTION U*Grad(Tij)*PhiTij
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) +
     &      (Uk(1,k)*GradPhiTij(n,1,k) + 
     &       Uk(2,k)*GradPhiTij(n,2,k) +
     &       Uk(3,k)*GradPhiTij(n,3,k) 
     &      )*weight(k)*PhiTij(1:nbPhiTij,k)
            
         enddo

         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A
      
! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)

      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       call TRDTransportF
!      &  (
!      &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
!      &  weight, jac, buildMat, diff, elMat, DG, err
!      &  )

      err = OK()
      return
      end subroutine VEConvecTauLC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VETimeMassTauLC
     &  (
     &  RW, ED, dTijdt, PhiTij, nbPhiTij, Cj, A, nbQuad, 
     &  weight, jac, buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: dTijdt
      double precision, dimension(:,:), intent(in)    :: PhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0

! INITIALISATION
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) =
     &      RW%RESIDU(1:nbPhiTij) +
     &      PhiTij(n,k)*weight(k)*
     &      PhiTij(1:nbPhiTij,k)
         enddo 
         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A
         
! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(3,3,n)

      enddo

      err = OK()
      return
      end subroutine VETimeMassTauLC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VENumFluxTijLC
     &  (
     &  RW, ED, Tij, FaceDDL, PhiTij2D, nbPhiTij, FaceUk, inflowFace, A,  
     &  lambda2D, elNbFace, FaceNormal, nbQuad2D, weight2D, FaceJac2D,  
     &  elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENTS
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:,:), intent(in):: FaceDDL
      double precision, dimension(:,:,:), intent(in)  :: PhiTij2D
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:,:), intent(in)  :: FaceUk
      logical, dimension(:), intent(in)               :: inflowFace
      double precision, intent(in)                    :: A
      double precision, dimension(:,:), intent(in)    :: lambda2D
      integer, intent(in)                             :: elNbFace
      double precision, dimension(:,:), intent(in)    :: FaceNormal
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      double precision, dimension(:), intent(in)      :: FaceJac2D
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      integer, intent(out)                            :: err  

! VARIABLES
      integer                                     :: i 
      integer                                     :: n 
      integer                                     :: k 
      integer                                     :: LINDEX
      integer                                     :: CINDEX 
      integer                                     :: FINDEX 

      do n = 1, nbPhiTij
        do i = 1, elNbFace
   
          call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
     
          if(inflowFace(i))then
            do k = 1, nbQuad2D
!   INTEGRATION DE -(U*n)Phi_i*Phi_j
              RW%RESIDU(1:nbPhiTij) = 
     &          RW%RESIDU(1:nbPhiTij) -
     &          (
     &           FaceUk(1,k,i)*FaceNormal(i,1) +
     &           FaceUk(2,k,i)*FaceNormal(i,2) +
     &           FaceUk(3,k,i)*FaceNormal(i,3)
     &          )*weight2D(k)*PhiTij2D(i,n,k)*
     &          PhiTij2D(i,1:nbPhiTij,k) 
            enddo

            RW%RESIDU(1:nbPhiTij) = RW%RESIDU(1:nbPhiTij)*
     &                              abs(FaceJac2D(i))*A 

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 1
            LINDEX = nbPhiTij
            CINDEX = n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(1,1,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(1,1,n,i)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = nbPhiTij + 1
            LINDEX = 2*nbPhiTij
            CINDEX = nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(1,2,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(1,2,n,i)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 2*nbPhiTij + 1
            LINDEX = 3*nbPhiTij
            CINDEX = 2*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(1,3,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(1,3,n,i)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 3*nbPhiTij + 1
            LINDEX = 4*nbPhiTij
            CINDEX = 3*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(2,2,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(2,2,n,i)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 4*nbPhiTij + 1
            LINDEX = 5*nbPhiTij
            CINDEX = 4*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(2,3,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(2,3,n,i)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = 5*nbPhiTij + 1
            LINDEX = 6*nbPhiTij
            CINDEX = 5*nbPhiTij + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &         elMat(FINDEX:LINDEX, CINDEX) +
     &         RW%RESIDU(1:nbPhiTij)

            elRHS(FINDEX:LINDEX) = 
     &         elRHS(FINDEX:LINDEX) -
     &         RW%RESIDU(1:nbPhiTij)*Tij(3,3,n) 
     &         + RW%RESIDU(1:nbPhiTij)*FaceDDL(3,3,n,i)

          endif
        enddo      
      enddo

      err = OK()
      return

      end subroutine VENumFluxTijLC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGConvecTauLC
     &  (
     &  RW, ED, PhiU, nbPhiU, UNI, Tij, GradPhiTij, nbPhiTij, Uk,  
     &  GradTijk, A, nbQuad, weight, jac, elDim, buildMat, diff,  
     &  elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      type(NodalInterp), intent(in)                   :: UNI
      double precision, dimension(:,:,:), intent(in)  :: Tij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:,:), intent(in):: GradTijk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      integer                                   :: UOffset

      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0
      double precision                          :: invdU        = 0.0d0

! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)

      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                      + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                      + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiTij) = 
     &      RW%RESIDU(1:nbPhiTij) + 
     &      RW%ETA(n,k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)*
     &      weight(k)
         enddo
         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*Tij(3,3,n)
      enddo

! ! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
!       if(buildMat .and. diff)then
!          invdU = 1.0d0/CST_DU

!          do n = 1, 3*nbPhiU
!             call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))
! ! INTEGRATION
!             do k = 1, nbQuad

!                call VectShiftNI
!      &         (
!      &         UNI, CST_DU, Uk(1:3,k), n, k, UkpdUn, err
!      &         )

!                call VectShiftNI
!      &         (
!      &         UNI, -CST_DU, Uk(1:3,k), n, k, UkmdUn, err
!      &         )

!                RW%RESIDU(1:nbPhiTij) = 
!      &         RW%RESIDU(1:nbPhiTij) +
!      &         ((UkpdUn(1)*GradTijk(1,k) +
!      &           UkpdUn(2)*GradTijk(2,k) +
!      &           UkpdUn(3)*GradTijk(3,k)
!      &          )*
!      &          (UkpdUn(1)*GradPhiTij(1:nbPhiTij,1,k) + 
!      &           UkpdUn(2)*GradPhiTij(1:nbPhiTij,2,k) +
!      &           UkpdUn(3)*GradPhiTij(1:nbPhiTij,3,k)
!      &          )-
!      &          (UkmdUn(1)*GradTijk(1,k) +
!      &           UkmdUn(2)*GradTijk(2,k) +
!      &           UkmdUn(3)*GradTijk(3,k)
!      &          )*
!      &          (UkmdUn(1)*GradPhiTij(1:nbPhiTij,1,k) + 
!      &           UkmdUn(2)*GradPhiTij(1:nbPhiTij,2,k) +
!      &           UkmdUn(3)*GradPhiTij(1:nbPhiTij,3,k)
!      &          ))*lambda(k)*RW%TAU(k)*weight(k)*0.5d0*invdU
!             enddo
!             RW%RESIDU(1:nbPhiTij) = 
!      &      RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! ! COMPOSANTE T_11
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 1
!             LINDEX = TauOffset + nbPhiTij
!             CINDEX = TauOffset + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_12
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + nbPhiTij + 1
!             LINDEX = TauOffset + 2*nbPhiTij
!             CINDEX = TauOffset + nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_13
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 2*nbPhiTij + 1
!             LINDEX = TauOffset + 3*nbPhiTij
!             CINDEX = TauOffset + 2*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)


! ! COMPOSANTE T_22
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 3*nbPhiTij + 1
!             LINDEX = TauOffset + 4*nbPhiTij
!             CINDEX = TauOffset + 3*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_23
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 4*nbPhiTij + 1
!             LINDEX = TauOffset + 5*nbPhiTij
!             CINDEX = TauOffset + 4*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

! ! COMPOSANTE T_33
! ! AJOUT A LA MATRICE ELEMENTAIRE
!             FINDEX = TauOffset + 5*nbPhiTij + 1
!             LINDEX = TauOffset + 6*nbPhiTij
!             CINDEX = TauOffset + 5*nbPhiTij + n

!             elMat(FINDEX:LINDEX, CINDEX) = 
!      &      elMat(FINDEX:LINDEX, CINDEX) +
!      &      RW%RESIDU(1:nbPhiTij)

!          enddo 
!       endif 

      err = OK()
      return
      end subroutine VESUPGConvecTauLC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VESUPGTimeMassTauLC
     &  (
     &  RW, ED, PhiU, nbPhiU, dTijdt, PhiTij, GradPhiTij, nbPhiTij, Uk, 
     &  dTijkdt, Cj, A, nbQuad, weight, jac, elDim, buildMat, 
     &  diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(VEResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: dTijdt
      double precision, dimension(:,:), intent(in)    :: PhiTij
      double precision, dimension(:,:,:), intent(in)  :: GradPhiTij
      integer, intent(in)                             :: nbPhiTij
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: dTijkdt
      double precision, intent(in)                    :: Cj
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      double precision, dimension(:), intent(in)      :: elDim
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      double precision, dimension(:), intent(inout)   :: elRHS
      logical, intent(in)                             :: DG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TauOffset    = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)
      
      if(DG)then
        TauOffset = 0
      else 
        TauOffset = getElVarOffset(ED,'T11',err)
      endif

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiTij,k) = Uk(1,k)*GradPhiTij(1:nbPhiTij,1,k) 
     &                   + Uk(2,k)*GradPhiTij(1:nbPhiTij,2,k)
     &                   + Uk(3,k)*GradPhiTij(1:nbPhiTij,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiTij
         call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

         do k = 1, nbQuad
          RW%RESIDU(1:nbPhiTij) =
     &    RW%RESIDU(1:nbPhiTij) +
     &    PhiTij(n,k)*RW%ETA(1:nbPhiTij,k)*RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiTij)=RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! COMPOSANTE T_11
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 1
         LINDEX = TauOffset + nbPhiTij
         CINDEX = TauOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,1,n)

! COMPOSANTE T_12
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + nbPhiTij + 1
         LINDEX = TauOffset + 2*nbPhiTij
         CINDEX = TauOffset + nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,2,n)

! COMPOSANTE T_13
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 2*nbPhiTij + 1
         LINDEX = TauOffset + 3*nbPhiTij
         CINDEX = TauOffset + 2*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(1,3,n)

! COMPOSANTE T_22
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 3*nbPhiTij + 1
         LINDEX = TauOffset + 4*nbPhiTij
         CINDEX = TauOffset + 3*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,2,n)

! COMPOSANTE T_23
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 4*nbPhiTij + 1
         LINDEX = TauOffset + 5*nbPhiTij
         CINDEX = TauOffset + 4*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(2,3,n)

! COMPOSANTE T_33
! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = TauOffset + 5*nbPhiTij + 1
         LINDEX = TauOffset + 6*nbPhiTij
         CINDEX = TauOffset + 5*nbPhiTij + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiTij)*Cj
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiTij)*dTijdt(3,3,n)

      enddo

! ! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
!       if(buildMat .and. diff)then
! ! CONSTRUCTION DU TERME DE SUPGMassF
!          do n = 1, nbPhiU
!             do i = 1, 3

! ! COMPOSANTE T_11
!               call DZEROS(nbPhiTij, RW%RESIDU(1:nbPhiTij))

!               do k = 1, nbQuad
!                   RW%RESIDU(1:nbPhiTij) =
!      &            RW%RESIDU(1:nbPhiTij) +
!      &            DTijkDt(1,1,k)*(PhiU(n,k)*GradPhiTij(1:nbPhiTij,i,k))*
!      &            RW%TAU(k)*weight(k)
!               enddo 
!               RW%RESIDU(1:nbPhiTij) = 
!      &        RW%RESIDU(1:nbPhiTij)*ABS(jac)*A

! ! AJOUT A LA MATRICE ELEMENTAIRE
!               FINDEX = TauOffset + 1
!               LINDEX = TauOffset + nbPhiTij
!               CINDEX = UOffset + n + (i-1)*nbPhiU

!               elMat(FINDEX:LINDEX, CINDEX) = 
!      &        elMat(FINDEX:LINDEX, CINDEX) +
!      &        RW%RESIDU(1:nbPhiTij)

! ! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
!                FINDEX = FOffset + 1
!                LINDEX = FOffset + nbPhiF
!                CINDEX = UOffset + n + (i-1)*nbPhiU

! ! AJOUT A LA MATRICE ELEMENTAIRE
!                elMat(FINDEX:LINDEX,CINDEX) = 
!      &         elMat(FINDEX:LINDEX,CINDEX) +
!      &         RW%RESIDU(1:nbPhiF)


!             enddo 
!          enddo
!       endif

      err = OK()
      return
      end subroutine VESUPGTimeMassTauLC
!======================================================================!
!                                                                      !
!======================================================================!
      end module ViscoelResiduMod