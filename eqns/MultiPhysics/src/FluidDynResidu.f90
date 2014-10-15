      module FluidDynResiduMod
      use ErrorMod
      use BlasAddonsMod
      use ElementMod
      use QuadratureMod
      use NodalInterpolationMod
      implicit none 
!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: FDResiduWorkspace
      private
         double precision,dimension(:),pointer       :: RESIDU  =>NULL()
         double precision,dimension(:,:),pointer     :: VRESIDU =>NULL()
         double precision,dimension(:,:),pointer     :: DVRESIDU=>NULL()
         double precision,dimension(:,:),pointer     :: ETA     =>NULL()
         double precision,dimension(:,:,:),pointer   :: GRADETA =>NULL()
         double precision,dimension(:,:,:,:),pointer :: HESETA  =>NULL()
         double precision,dimension(:), pointer      :: TAU     =>NULL()
         double precision,dimension(:,:,:), pointer  :: d       =>NULL() 
         double precision,dimension(:,:,:), pointer  :: dk      =>NULL() 
         
         logical  :: INITIALIZED = .false.
      end type FDResiduWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                         :: FDDConvectionU
      private                                         :: FDDViscous
      private                                         :: FDDLorentz
      private                                         :: FDDBoussinesq
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(FDResiduWorkspace), intent(inout)    :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'FDResiduInitialize')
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
      if(err==0) allocate(RW%d(3,3,MAXVARDOF), stat=err)
      if(err==0) allocate(RW%dk(3,3,MAXQUAD), stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'FDResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine FDResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(FDResiduWorkspace), intent(inout)  :: RW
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
      deallocate(RW%d)
      deallocate(RW%dk)
      
      nullify(RW%RESIDU)
      nullify(RW%VRESIDU)
      nullify(RW%DVRESIDU)
      nullify(RW%ETA)
      nullify(RW%GRADETA)
      nullify(RW%HESETA)
      nullify(RW%TAU)
      nullify(RW%d)
      nullify(RW%dk)
     
      RW%INITIALIZED = .false.
      err = OK()
      return 
      end subroutine FDResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDPressCont
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, P, PhiP, nbPhiP, A1, A2, 
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:), intent(in)    :: PhiP
      integer, intent(in)                             :: nbPhiP
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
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
      integer                                   :: l            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: POffset      = 0
      integer                                   :: UOffset      = 0 


! INITIALISATION
      POffset = getElVarOffset(ED,'P',err)
      UOffset = getElVarOffset(ED,'U1',err)

! CALCUL DU RW%RESIDU DE PRESSION ET DE CONTINUITE
      do l = 1, nbPhiP
         call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))
! INTEGRATION
         do i = 1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            do k = 1, nbQuad
! RW%RESIDU i
               RW%RESIDU(FINDEX:LINDEX) =
     &         RW%RESIDU(FINDEX:LINDEX) +
     &         PhiP(l,k)*GradPhiU(:,i,k)*weight(k)
            enddo
         enddo
         RW%RESIDU(1:3*nbPhiU) = 
     &   RW%RESIDU(1:3*nbPhiU)*ABS(jac)

         CINDEX = POffset + l
         FINDEX = UOffset + 1
         LINDEX = UOffset + 3*nbPhiU

         if(buildMat) then
            elMat(FINDEX:LINDEX,CINDEX) = elMat(FINDEX:LINDEX,CINDEX)
     &                                  - RW%RESIDU(1:3*nbPhiU)*A1
! SYMETRIE
            elMat(CINDEX,FINDEX:LINDEX) = elMat(CINDEX,FINDEX:LINDEX) 
     &                                  - RW%RESIDU(1:3*nbPhiU)*A2
         endif 

         elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                        + RW%RESIDU(1:3*nbPhiU)*P(l)*A1
! SYMETRIE
         do n = 1, 3*nbPhiU
            elRHS(CINDEX) = elRHS(CINDEX) + RW%RESIDU(n)*U(n)*A2
         enddo
      enddo

      err = OK()
      return
      end subroutine FDPressCont
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDConvectionU
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, FDrhok, A,  
     &  nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: FDrhok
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
      UOffset = getElVarOffset(ED,'U1',err)

! CALCUL dU RW%RESIDU DE CONVECTION EN U
! RW%RESIDU  (U.grad)PhiUn*PhiUm
      do n = 1, nbPhiU
         call DZEROS(nbPhiU,RW%RESIDU(1:nbPhiU))

         do k = 1, nbQuad
! RW%RESIDU
            RW%RESIDU(1:nbPhiU) = 
     &      RW%RESIDU(1:nbPhiU) + 
     &      ( Uk(1,k)*GradPhiU(n,1,k) +
     &        Uk(2,k)*GradPhiU(n,2,k) +
     &        Uk(3,k)*GradPhiU(n,3,k)
     &      )*weight(k)*FDrhok(k)*PhiU(:,k)
         enddo
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)*A

! AJOUT DANS LE SYSTEME ELEMENTAIRE
         do i = 1, 3
            CINDEX = UOffset + (i-1)*nbPhiU + n
            FINDEX = UOffset + (i-1)*nbPhiU + 1
            LINDEX = UOffset + (i-1)*nbPhiU + nbPhiU

            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiU)
            endif

            elRHS(FINDEX:LINDEX) =
     &      elRHS(FINDEX:LINDEX) -
     &      RW%RESIDU(1:nbPhiU)*U(CINDEX)
         enddo
      enddo


! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      call FDDConvectionU
     &  (
     &  RW, ED, PhiU, nbPhiU, GradUk, FDrhok, A, nbQuad, weight, jac,  
     &  buildMat, diff, elMat, err
     &  ) 

      err = OK()
      return
      end subroutine FDConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDDConvectionU
     &  (
     &  RW, ED, PhiU, nbPhiU, GradUk, FDrhok, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: UOffset      = 0

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif
      
! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX

! RW%RESIDU (gradj(Ui))PhiUn*PhiUm
      do n = 1, nbPhiU
         do i = 1, 3
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU, i))
         enddo 

! INTEGRATION
         do k = 1, nbQuad
! RW%RESIDU i 
            do j = 1, 3
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = (i-1)*nbPhiU + nbPhiU

                  RW%VRESIDU(FINDEX:LINDEX, j) =
     &            RW%VRESIDU(FINDEX:LINDEX, j) +
     &            FDrhok(k)*GradUk(i,j,k)*weight(k)*PhiU(n,k)*PhiU(:,k)
               enddo
            enddo 
         enddo
         RW%VRESIDU(1:3*nbPhiU,1:3) =
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)*A

         FINDEX = UOffset + 1
         LINDEX = UOffset + 3*nbPhiU
         do j = 1, 3
            CINDEX = UOffset + (j-1)*nbPhiU + n

            elMat(FINDEX:LINDEX, CINDEX) =
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%VRESIDU(1:3*nbPhiU, j)
         enddo
      enddo

      err = OK()
      return
      end subroutine FDDConvectionU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDViscous
     &  (
     &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, GammaUk, FDrhok, 
     &  FDmuk, dFDmuk, FDnuTk, dFDnuTk, A1, A2, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:,:), intent(in)  :: GradUk
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: FDmuk
      double precision, dimension(:,:), intent(in)    :: dFDmuk
      double precision, dimension(:), intent(in)      :: FDnuTk
      double precision, dimension(:,:), intent(in)    :: dFDnuTk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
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
      UOffset = getElVarOffset(ED,'U1',err)

! CONSTRUCTION dU TERME VISQUEUX
      do n = 1, nbPhiU
         do i=1, 3
            call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,i))
         enddo

         do k= 1, nbQuad
! A11
            RW%VRESIDU(1:nbPhiU,1) =
     &      RW%VRESIDU(1:nbPhiU,1) +
     &      (2.0d0*GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A21
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,1) =
     &      RW%VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A31
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,1) =
     &      RW%VRESIDU(FINDEX:LINDEX,1) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,1,k)*
     &      weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A12
            RW%VRESIDU(1:nbPhiU,2) =
     &      RW%VRESIDU(1:nbPhiU,2) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A22
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,2) =
     &      RW%VRESIDU(FINDEX:LINDEX,2) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &       2.0d0*GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A32
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,2) =
     &      RW%VRESIDU(FINDEX:LINDEX,2) +
     &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,2,k)*
     &      weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A13
            RW%VRESIDU(1:nbPhiU,3) =
     &      RW%VRESIDU(1:nbPhiU,3) +
     &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A23
            FINDEX = nbPhiU + 1
            LINDEX = nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,3) =
     &      RW%VRESIDU(FINDEX:LINDEX,3) +
     &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,3,k)*
     &      weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))

! A33
            FINDEX = 2*nbPhiU + 1
            LINDEX = 2*nbPhiU + nbPhiU

            RW%VRESIDU(FINDEX:LINDEX,3) =
     &      RW%VRESIDU(FINDEX:LINDEX,3) +
     &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
     &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
     &       2.0d0*GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
     &      )*weight(k)*(A1*FDmuk(k) + A2*FDrhok(k)*FDnuTk(k))
         enddo
         RW%VRESIDU(1:3*nbPhiU,1:3) =
     &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)
     
         FINDEX = UOffset + 1
         LINDEX = UOffset + 3*nbPhiU

         if(buildMat) then
            do i =1, 3
               CINDEX = UOffset + (i-1)*nbPhiU + n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) + 
     &         RW%VRESIDU(1:3*nbPhiU,i)
            enddo
         endif 

         do i =1, 3
            CINDEX = (i-1)*nbPhiU + n
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RW%VRESIDU(1:3*nbPhiU,i)*U(CINDEX)
        enddo
      enddo

! TERME A AJOUTER POUR LA DERIVEE NUMERIQUE
      call FDDViscous
     &  (
     &  RW, ED, GradPhiU, nbPhiU, GammaUk, FDrhok, dFDmuk, dFDnuTk, A1, 
     &  A2, nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine FDViscous
!======================================================================!
!                                                                      !
!======================================================================!
!       subroutine FDViscousViscoelasticAlpha
!      &  (
!      &  RW, ED, U, PhiU, GradPhiU, nbPhiU, Uk, GradUk, GammaUk, FDmuk, 
!      &  dFDmuk, nbQuad, weight, jac, etaV, buildMat, diff, elMat, 
!      &  elRHS, err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(FDResiduWorkspace), intent(inout)          :: RW
!       type(ElementData), intent(in)                   :: ED
!       double precision, dimension(:), intent(in)      :: U
!       double precision, dimension(:,:), intent(in)    :: PhiU
!       double precision, dimension(:,:,:), intent(in)  :: GradPhiU
!       integer, intent(in)                             :: nbPhiU
!       double precision, dimension(:,:), intent(in)    :: Uk
!       double precision, dimension(:,:,:), intent(in)  :: GradUk
!       double precision, dimension(:,:,:), intent(in)  :: GammaUk
!       double precision, dimension(:), intent(in)      :: FDmuk
!       double precision, dimension(:,:), intent(in)    :: dFDmuk
!       integer, intent(in)                             :: nbQuad
!       double precision, dimension(:), intent(in)      :: weight
!       double precision, intent(in)                    :: jac
!       double precision, dimension(:), intent(in)      :: etaV
!       logical, intent(in)                             :: buildMat
!       logical, intent(in)                             :: diff
!       double precision, dimension(:,:), intent(inout) :: elMat
!       double precision, dimension(:), intent(inout)   :: elRHS
!       integer, intent(out)                            :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       double precision                          :: alpha
! 
! ! ATTENTION : PAR DEFAUT, LE CHOIX DE ALPHA EST LA VISCOSITE ELASTIQUE 
! !             QUI SEMBLE LE PARAMETRE OPTIMAL POUR LA VITESSE DE 
! !             CONVERGENCE (GUENETTE ET FORTIN, 1994)
! 
! ! CONSTRUCTION dU TERME VISQUEUX
!       do n = 1, nbPhiU
!          do i=1, 3
!             call DZEROS(3*nbPhiU, RW%VRESIDU(1:3*nbPhiU,i))
!          enddo
! 
!          do k= 1, nbQuad
!             alpha = etaV(k)
! ! A11
!             RW%VRESIDU(1:nbPhiU,1) =
!      &      RW%VRESIDU(1:nbPhiU,1) +
!      &      (2.0d0*GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
!      &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
!      &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
!      &      )*weight(k)*alpha
! ! A21
!             FINDEX = nbPhiU + 1
!             LINDEX = nbPhiU + nbPhiU
! 
!             RW%VRESIDU(FINDEX:LINDEX,1) =
!      &      RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,1,k)*
!      &      weight(k)*alpha
! 
! ! A31
!             FINDEX = 2*nbPhiU + 1
!             LINDEX = 2*nbPhiU + nbPhiU
! 
!             RW%VRESIDU(FINDEX:LINDEX,1) =
!      &      RW%VRESIDU(FINDEX:LINDEX,1) +
!      &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,1,k)*
!      &      weight(k)*alpha
! 
! ! A12
!             RW%VRESIDU(1:nbPhiU,2) =
!      &      RW%VRESIDU(1:nbPhiU,2) +
!      &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,2,k)*
!      &      weight(k)*alpha
! 
! ! A22
!             FINDEX = nbPhiU + 1
!             LINDEX = nbPhiU + nbPhiU
! 
!             RW%VRESIDU(FINDEX:LINDEX,2) =
!      &      RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
!      &       2.0d0*GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
!      &             GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
!      &      )*weight(k)*alpha
! 
! ! A32
!             FINDEX = 2*nbPhiU + 1
!             LINDEX = 2*nbPhiU + nbPhiU
! 
!             RW%VRESIDU(FINDEX:LINDEX,2) =
!      &      RW%VRESIDU(FINDEX:LINDEX,2) +
!      &      GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,2,k)*
!      &      weight(k)*alpha
! 
! ! A13
!             RW%VRESIDU(1:nbPhiU,3) =
!      &      RW%VRESIDU(1:nbPhiU,3) +
!      &      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,3,k)*
!      &      weight(k)*alpha
! 
! ! A23
!             FINDEX = nbPhiU + 1
!             LINDEX = nbPhiU + nbPhiU
! 
!             RW%VRESIDU(FINDEX:LINDEX,3) =
!      &      RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,3,k)*
!      &      weight(k)*alpha
! 
! ! A33
!             FINDEX = 2*nbPhiU + 1
!             LINDEX = 2*nbPhiU + nbPhiU
! 
!             RW%VRESIDU(FINDEX:LINDEX,3) =
!      &      RW%VRESIDU(FINDEX:LINDEX,3) +
!      &      (      GradPhiU(n,1,k)*GradPhiU(1:nbPhiU,1,k)+
!      &             GradPhiU(n,2,k)*GradPhiU(1:nbPhiU,2,k)+
!      &       2.0d0*GradPhiU(n,3,k)*GradPhiU(1:nbPhiU,3,k)
!      &      )*weight(k)*alpha
!          enddo
!          RW%VRESIDU(1:3*nbPhiU,1:3) =
!      &   RW%VRESIDU(1:3*nbPhiU,1:3)*ABS(jac)
! 
!          if(buildMat) then
!             do i =1, 3
!                CINDEX = (i-1)*nbPhiU + n
!                elMat(1:3*nbPhiU,CINDEX) = 
!      &         elMat(1:3*nbPhiU,CINDEX) + 
!      &         RW%VRESIDU(1:3*nbPhiU,i)
!             enddo
!          endif 
! 
!          do i =1, 3
!             CINDEX = (i-1)*nbPhiU + n
!             elRHS(1:3*nbPhiU) = 
!      &      elRHS(1:3*nbPhiU) - 
!      &      RW%VRESIDU(1:3*nbPhiU,i)*U(CINDEX)
!         enddo
!       enddo
! 
! ! TERME A AJOUTER POUR LA DERIVEE NUMERIQUE
! !       call DViscousAlpha
! !      &  (
! !      &  RW, ED, GradPhiU, nbPhiU, GammaUk, dFDmuk, nbQuad, weight, jac,  
! !      &  etaV, buildMat, diff, elMat, err
! !      &  )
! 
!       err = OK()
!       return
!       end subroutine FDViscousViscoelasticAlpha
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine FDViscousViscoelastic
!      &  (
!      &  RW, ED, NITij, Tijk, nbPhiTij, PhiTij3D, U, PhiU,  
!      &  GradPhiU, nbPhiU, Uk, GradUk, GammaUk, A, nbQuad, weight, jac, 
!      &  etaV, lambdaV, buildMat, diff, elMat, elRHS, visForm, elNumbr, 
!      &  err
!      &  )
!       implicit none 
! ! ARGUMENT(S)
!       type(FDResiduWorkspace), intent(inout)            :: RW
!       type(ElementData), intent(inout)                  :: ED
!       type(NodalInterp), intent(in)                     :: NITij
!       double precision, dimension(:,:,:), intent(inout) :: Tijk
!       integer, intent(in)                               :: nbPhiTij
!       double precision, dimension(:,:), intent(in)      :: PhiTij3D
!       double precision, dimension(:), intent(in)        :: U
!       double precision, dimension(:,:), intent(in)      :: PhiU
!       double precision, dimension(:,:,:), intent(in)    :: GradPhiU
!       integer, intent(in)                               :: nbPhiU
!       double precision, dimension(:,:), intent(in)      :: Uk
!       double precision, dimension(:,:,:), intent(in)    :: GradUk
!       double precision, dimension(:,:,:), intent(in)    :: GammaUk
!       double precision, intent(in)                      :: A
!       integer, intent(in)                               :: nbQuad
!       double precision, dimension(:), intent(in)        :: weight
!       double precision, intent(in)                      :: jac
!       double precision, dimension(:), intent(in)        :: etaV
!       double precision, dimension(:), intent(in)        :: lambdaV
!       logical, intent(in)                               :: buildMat
!       logical, intent(in)                               :: diff
!       double precision, dimension(:,:), intent(inout)   :: elMat
!       double precision, dimension(:), intent(inout)     :: elRHS
!       character(len=*), intent(in)                      :: visForm
!       integer, dimension(:), intent(in)                 :: elNumbr
! !       double precision, dimension(:,:,:), intent(in)    :: visGammaUk
!       integer, intent(out)                              :: err 
! 
! ! VARIABLE(S)
!       integer                                   :: i            = 0
!       integer                                   :: j            = 0
!       integer                                   :: k            = 0
!       integer                                   :: n            = 0
!       integer                                   :: FINDEX       = 0
!       integer                                   :: LINDEX       = 0
!       integer                                   :: CINDEX       = 0
!       character(len=16)                         :: type     
!       logical                                   :: ISNAN
!       double precision                          :: alpha
! 
! ! ATTENTION : PAR DEFAUT, LE CHOIX DE ALPHA EST LA VISCOSITE ELASTIQUE 
! !             QUI SEMBLE LE PARAMETRE OPTIMAL POUR LA VITESSE DE 
! !             CONVERGENCE (GUENETTE ET FORTIN, 1994)
! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! ! PROJECTION DE GAMMA(U) : TENSEUR DU TAUX DE DEFORMATION
!       type = 'L2P'
!       if(trim(type) == 'L2P')then 
!         do i = 1, 3
!           do j = 1, 3
!             call L2Projection
!      &          (
!      &            nbQuad, weight, GammaUk(i,j,1:nbQuad), nbPhiTij,  
!      &            PhiTij3D, RW%d(i,j,1:nbPhiTij), err
!      &          )      
!           enddo
!         enddo
!       endif
! 
!       call TensInterpNI(NITij, RW%d, RW%dk, err)
! !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
! ! CHANGEMENT DE VARIABLE DANS LE CAS DE LA CONFORMATION EN LOG
!       if(trim(VisForm)=='LOG-CONFORMATION')then
!         call computeSij2Tij
!      &           (
!      &           ED, nbPhiTij, etaV, lambdaV, RW%d, Tijk, 
!      &           PhiTij3D, nbQuad,  weight, elNumbr, err
!      &           )
!         call TensInterpNI(NITij, RW%d, Tijk, err)
!       endif
! 
!            
!       call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))
! 
! ! CONSTRUCTION dU TERME VISQUEUX
!       do n = 1, nbPhiU
!             do k= 1, nbQuad 
!               alpha = etaV(k)
! 
! ! POUR U1
!               RW%RESIDU(n) = RW%RESIDU(n) +
!      &                     (
!      &    (A*Tijk(1,1,k)-2.0d0*alpha*RW%dk(1,1,k))*GradPhiU(n,1,k)+
!      &    (A*Tijk(1,2,k)-2.0d0*alpha*RW%dk(1,2,k))*GradPhiU(n,2,k)+
!      &    (A*Tijk(1,3,k)-2.0d0*alpha*RW%dk(1,3,k))*GradPhiU(n,3,k)
!      &                     )*weight(k)
! ! POUR U2
!               RW%RESIDU(n+nbPhiU) = RW%RESIDU(n+nbPhiU) +
!      &                     (
!      &    (A*Tijk(2,1,k)-2.0d0*alpha*RW%dk(2,1,k))*GradPhiU(n,1,k)+
!      &    (A*Tijk(2,2,k)-2.0d0*alpha*RW%dk(2,2,k))*GradPhiU(n,2,k)+
!      &    (A*Tijk(2,3,k)-2.0d0*alpha*RW%dk(2,3,k))*GradPhiU(n,3,k)
!      &                     )*weight(k)
! ! POUR U3
!               RW%RESIDU(n+2*nbPhiU) = RW%RESIDU(n+2*nbPhiU) +
!      &                     (
!      &    (A*Tijk(3,1,k)-2.0d0*alpha*RW%dk(3,1,k))*GradPhiU(n,1,k)+
!      &    (A*Tijk(3,2,k)-2.0d0*alpha*RW%dk(3,2,k))*GradPhiU(n,2,k)+
!      &    (A*Tijk(3,3,k)-2.0d0*alpha*RW%dk(3,3,k))*GradPhiU(n,3,k)
!      &                     )*weight(k)
!             enddo
! 
!        enddo
! 
!       RW%RESIDU(1:3*nbPhiU)          = RW%RESIDU(1:3*nbPhiU)*ABS(jac)
!       elRHS(1:3*nbPhiU) = elRHS(1:3*nbPhiU) + RW%RESIDU(1:3*nbPhiU)
! 
! ! TERME A AJOUTER POUR LA DERIVEE NUMERIQUE
! !       call DViscous
! !      &  (
! !      &  RW, ED, GradPhiU, nbPhiU, GammaUk, dFDmuk, nbQuad, weight, jac,  
! !      &  buildMat, diff, elMat, err
! !      &  )
! 
!       err = OK()
!       return
!       end subroutine FDViscousViscoelastic
!======================================================================!
!                                                                      !
      subroutine FDDViscous
     &  (
     &  RW, ED, GradPhiU, nbPhiU, GammaUk, FDrhok, dFDmuk, dFDnuTk, A1,
     &  A2, nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)        :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: GradPhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:,:), intent(in)    :: dFDmuk
      double precision, dimension(:,:), intent(in)    :: dFDnuTk
      double precision, intent(in)                    :: A1
      double precision, intent(in)                    :: A2
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0 
      integer                                   :: UOffset      = 0 

      double precision                          :: norm1

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! VERIFICATION DE DFDmuk
      norm1 = 0.0d0
      do n = 1, 3*nbPhiU
         do k = 1, nbQuad
            norm1 = norm1 + ABS(dFDmuk(n,k) + dFDnuTk(n,k))
         enddo 
      enddo 

      if(norm1 == 0.0d0)then 
         err = OK()
         return
      endif 

! INITIALISATION DE gammaUij*GradPhiU POUR TOUT LES 
! POINTS DE Gauss3D. NOTE: gammaUij(k) = gammaUji(k)
      UOffset = getElVarOffset(ED,'U1',err)


! INITIALISATION DE gammaUij*GradPhiU POUR TOUT LES 
! POINTS DE Gauss3D. NOTE: gammaUij(k) = gammaUji(k)
      do k = 1, nbQuad
         call DZEROS(3*nbPhiU, RW%DVRESIDU(1:3*nbPhiU,k))
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%DVRESIDU(FINDEX:LINDEX,k) = 
     &      GammaUk(1,i,k)*GradPhiU(1:nbPhiU,1,k) +
     &      GammaUk(2,i,k)*GradPhiU(1:nbPhiU,2,k) +
     &      GammaUk(3,i,k)*GradPhiU(1:nbPhiU,3,k)
         enddo
      enddo

! CONSTRUCTION DU TERME ADDITIONNEL POUR LA DERIVEE DU TERME VISQUEUX
      FINDEX = UOffset + 1
      LINDEX = UOffset + 3*nbPhiU
      
      do n = 1, 3*nbPhiU
         call DZEROS(3*nbPhiU, RW%RESIDU(1:3*nbPhiU))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:3*nbPhiU) = 
     &      RW%RESIDU(1:3*nbPhiU) +
     &      2.0d0*(A1*dFDmuk(n,k) + A2*FDrhok(k)*dFDnuTk(n,k))*
     &      weight(k)*RW%DVRESIDU(1:3*nbPhiU,k)
         enddo
         RW%RESIDU(1:3*nbPhiU) = 
     &   RW%RESIDU(1:3*nbPhiU)*ABS(jac)

! AJOUT A LA MATRICE ELEMENTAIRE
         CINDEX = UOffset + n
         
         elMat(FINDEX:LINDEX,CINDEX) = 
     &   elMat(FINDEX:LINDEX,CINDEX) + 
     &   RW%RESIDU(1:3*nbPhiU)
      enddo

      err = OK()
      return
      end subroutine FDDViscous
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDMassU
     &  (
     &  RW, ED, dUdt, PhiU, nbPhiU, Cj, FDrhok, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dUdt
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, intent(in)                    :: Cj
      double precision, dimension(:), intent(in)      :: FDrhok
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
      UOffset = getElVarOffset(ED,'U1',err)

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RW%RESIDU(1:nbPhiU))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiU) =
     &      RW%RESIDU(1:nbPhiU) +
     &      FDrhok(k)*PhiU(n,k)*weight(k)*PhiU(1:nbPhiU,k) 
         enddo 
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)*A

         do i = 1, 3
            CINDEX = UOffset + (i-1)*nbPhiU + n
            FINDEX = UOffset + (i-1)*nbPhiU + 1
            LINDEX = UOffset + (i-1)*nbPhiU + nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE
            if(buildMat)then
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiU)*Cj
            endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
            elRHS(FINDEX:LINDEX) = 
     &      elRHS(FINDEX:LINDEX) - 
     &      RW%RESIDU(1:nbPhiU)*dUdt(CINDEX)
         enddo
      enddo 

      err = OK()
      return
      end subroutine FDMassU
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDCoriolis
     &  (
     &  RW, ED, U, PhiU, nbPhiU, Omega, FDrhok, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: U
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: Omega
      double precision, dimension(:), intent(in)      :: FDrhok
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
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: UOffset      = 0 

! RETOUR RAPIDE
      if(MAXVAL(ABS(Omega)) == 0.0d0)then 
         err = OK()
         return
      endif
      
! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)

! CONSTRUCTION DU TERME DE MASSE
      do n = 1, nbPhiU
         call DZEROS(nbPhiU, RW%RESIDU(1:nbPhiU))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiU) =
     &      RW%RESIDU(1:nbPhiU) +
     &      FDrhok(k)*PhiU(n,k)*PhiU(1:nbPhiU,k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiU)=RW%RESIDU(1:nbPhiU)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            CINDEX = UOffset + n
            FINDEX = UOffset + nbPhiU + 1
            LINDEX = UOffset + nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)

            FINDEX = UOffset + 2*nbPhiU + 1
            LINDEX = UOffset + 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)

				CINDEX = UOffset + nbPhiU + n
				FINDEX = UOffset + 1
				LINDEX = UOffset + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)

				FINDEX = UOffset + 2*nbPhiU + 1
				LINDEX = UOffset + 2*nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)

				CINDEX = UOffset + 2*nbPhiU + n
				FINDEX = UOffset + 1
				LINDEX = UOffset + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)

				FINDEX = UOffset + nbPhiU + 1
				LINDEX = UOffset + nbPhiU + nbPhiU
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) -
     &      2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
			CINDEX = n
			FINDEX = UOffset + nbPhiU + 1
			LINDEX = UOffset + nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = UOffset + 2*nbPhiU + 1
			LINDEX = UOffset + 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			CINDEX = nbPhiU + n
			FINDEX = UOffset + 1
			LINDEX = UOffset + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(3)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = UOffset + 2*nbPhiU + 1
			LINDEX = UOffset + 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			CINDEX = 2*nbPhiU + n
			FINDEX = UOffset + 1
			LINDEX = UOffset + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   2.0d0*Omega(2)*RW%RESIDU(1:nbPhiU)*U(CINDEX)

			FINDEX = UOffset + 2*nbPhiU + 1
			LINDEX = UOffset + 2*nbPhiU + nbPhiU
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) + 
     &   2.0d0*Omega(1)*RW%RESIDU(1:nbPhiU)*U(CINDEX)
      enddo 

      err = OK()
      return
      end subroutine FDCoriolis
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDForce
     &  (
     &  RW, ED, PhiU, nbPhiU, Forcek, DForcek, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Forcek
      double precision, dimension(:,:,:), intent(in)  :: DForcek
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
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getElVarOffset(ED,'U1',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 
     &         + ABS(Forcek(1,k))
     &         + ABS(Forcek(2,k))
     &         + ABS(Forcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:3*nbPhiU) = 0.0d0

      do k = 1, nbQuad
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      Forcek(i,k)*weight(k)*PhiU(1:nbPhiU,k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
      
      FINDEX = UOffset + 1
      LINDEX = UOffset + 3*nbPhiU
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                   + RW%RESIDU(1:3*nbPhiU)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbQuad,DForcek(1,n,1:nbQuad))
            normInf = normInf + DNRMINF(nbQuad,DForcek(2,n,1:nbQuad))
            normInf = normInf + DNRMINF(nbQuad,DForcek(3,n,1:nbQuad))

            if(normInf > 0.0d0)then
               RW%RESIDU(1:3*nbPhiU) = 0.0d0
               do i = 1, 3
                  FINDEX = (i-1)*nbPhiU + 1
                  LINDEX = i*nbPhiU
                  do k = 1, nbQuad
                     RW%RESIDU(FINDEX:LINDEX) = 
     &               RW%RESIDU(FINDEX:LINDEX) +
     &               DForcek(i,n,k)*PhiU(1:nbPhiU,k)*weight(k)
                  enddo 
               enddo 
               RW%RESIDU(1:3*nbPhiU)  = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
               
               FINDEX = UOffset + 1
               LINDEX = UOffset + 3*nbPhiU
               CINDEX = n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:3*nbPhiU)
            endif
         enddo 
      endif 
      err = OK()
      return
      end subroutine FDForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDGravity
     &  (
     &  RW, ED, PhiU, nbPhiU, Gravityk, FDrhok, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Gravityk
      double precision, dimension(:), intent(in)      :: FDrhok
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
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getElVarOffset(ED,'U1',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 
     &         + ABS(Gravityk(1,k))
     &         + ABS(Gravityk(2,k))
     &         + ABS(Gravityk(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:3*nbPhiU) = 0.0d0

      do k = 1, nbQuad
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      FDRhok(k)*Gravityk(i,k)*weight(k)*PhiU(1:nbPhiU,k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
      
      FINDEX = UOffset + 1
      LINDEX = UOffset + 3*nbPhiU
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:3*nbPhiU)


      err = OK()
      return
      end subroutine FDGravity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDBoussinesq
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, Gravityk, Tk, BRefTemp,  
     &  FDrhok, FDalphak, A, nbQuad, weight, jac, buildMat, diff, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:), intent(in)      :: Tk
      double precision, dimension(:,:), intent(in)    :: Gravityk
      double precision, intent(in)                    :: BRefTemp
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: FDalphak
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
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getElVarOffset(ED,'U1',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 
     &         + ABS(Gravityk(1,k))
     &         + ABS(Gravityk(2,k))
     &         + ABS(Gravityk(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:3*nbPhiU) = 0.0d0

      do k = 1, nbQuad
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) -
     &      (Tk(k) - BRefTemp)*FDrhok(k)*FDalphak(k)*Gravityk(i,k)*
     &      weight(k)*PhiU(1:nbPhiU,k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
      
      FINDEX = UOffset + 1
      LINDEX = UOffset + 3*nbPhiU
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:3*nbPhiU)

! TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      call FDDBoussinesq
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, Gravityk, FDrhok,  
     &  FDalphak, A, nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )

      err = OK()
      return
      end subroutine FDBoussinesq
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDDBoussinesq
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiT, nbPhiT, Gravityk, FDrhok,  
     &  FDalphak, A, nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiT
      integer, intent(in)                             :: nbPhiT
      double precision, dimension(:,:), intent(in)    :: Gravityk
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, dimension(:), intent(in)      :: FDalphak
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: TOffset      = 0
      integer                                   :: UOffset      = 0

! VERIFICATION 
      if((.not. buildMat) .or. (.not. diff))then 
         err = OK()
         return
      endif

! INITIALISATION
      TOffset = getElVarOffset(ED,'T',err)
      UOffset = getElVarOffset(ED,'U1',err)

! CALCUL DU RW%RESIDU 
      FINDEX = TOffset + 1
      LINDEX = TOffset + nbPhiT

      do n = 1, nbPhiT
         call DZEROS(nbPhiT, RW%RESIDU(1:nbPhiT))
! INTEGRATION
         do k = 1, nbQuad
!RW%RESIDU i
            do i =1, 3
               RW%RESIDU(1:nbPhiT) = 
     &         RW%RESIDU(1:nbPhiT) +
     &      PhiT(n,k)*FDrhok(k)*FDalphak(k)*Gravityk(i,k)*
     &      weight(k)*PhiU(1:nbPhiU,k)
            enddo
         enddo
         RW%RESIDU(1:nbPhiT) = 
     &   RW%RESIDU(1:nbPhiT)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         do i = 1, 3
            CINDEX = (i-1)*nbPhiU + UOffset + n
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiT)
         enddo
      enddo

      err = OK()
      return
      end subroutine FDDBoussinesq
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDCapillaryForce
     &  (
     &  RW, ED, PhiU, nbPhiU, CapForcek, A, nbQuad, weight, jac, 
     &  buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: CapForcek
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
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getElVarOffset(ED,'U1',err)

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 
     &         + ABS(CapForcek(1,k))
     &         + ABS(CapForcek(2,k))
     &         + ABS(CapForcek(3,k))
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:3*nbPhiU) = 0.0d0

      do k = 1, nbQuad
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      CapForcek(i,k)*weight(k)*PhiU(1:nbPhiU,k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
      
      FINDEX = UOffset + 1
      LINDEX = UOffset + 3*nbPhiU
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:3*nbPhiU)


      err = OK()
      return
      end subroutine FDCapillaryForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDCentrifugal
     &  (
     &  RW, ED, PhiU, nbPhiU, Omega, FDrhok, A, nbQuad, Quad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: Omega
      double precision, dimension(:), intent(in)      :: FDrhok
      double precision, intent(in)                    :: A
      double precision, dimension(:,:), intent(in)    :: Quad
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
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf
      double precision, dimension(3)            :: Centrifugal

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getElVarOffset(ED,'U1',err)

! VERIFICATION
      if(MAXVAL(ABS(Omega)) == 0.0d0)then 
         err = OK()
         return
      endif
      
! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:3*nbPhiU) = 0.0d0

      do k = 1, nbQuad
! LE VECTEUR FORCE (Omega x(Omega x R))
         Centrifugal(1) = Omega(2)*(Omega(1)*Quad(2,k)  - 
     &                              Omega(2)*Quad(1,k)) -
     &                    Omega(3)*(Omega(3)*Quad(1,k)  - 
     &                              Omega(1)*Quad(3,k)) 

         Centrifugal(2) = Omega(3)*(Omega(2)*Quad(3,k)  - 
     &                              Omega(3)*Quad(2,k)) -
     &                    Omega(1)*(Omega(1)*Quad(2,k)  - 
     &                              Omega(2)*Quad(1,k))

         Centrifugal(3) = Omega(1)*(Omega(3)*Quad(1,k)  - 
     &                              Omega(1)*Quad(3,k)) -
     &                    Omega(2)*(Omega(2)*Quad(3,k)  - 
     &                              Omega(3)*Quad(2,k))
          
         do i =1, 3
            FINDEX = (i-1)*nbPhiU + 1
            LINDEX = (i-1)*nbPhiU + nbPhiU

            RW%RESIDU(FINDEX:LINDEX) = 
     &      RW%RESIDU(FINDEX:LINDEX) +
     &      Centrifugal(i)*weight(k)*PhiU(1:nbPhiU,k)*FDrhok(k)
         enddo
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
      
      FINDEX = UOffset + 1
      LINDEX = UOffset + 3*nbPhiU
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      - RW%RESIDU(1:3*nbPhiU)


      err = OK()
      return
      end subroutine FDCentrifugal
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDLorentz
     &  (
     &  RW, ED, PhiU, nbPhiU, PsiH, CurlPsiH, nbPsiH, Hk, CurlHk,  
     &  EMmuk, A, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:), intent(in)      :: EMmuk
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
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: UOffset      = 0   
      
! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)   
      
! CALCUL DU TERME DE FORCE DE LORENTZ
      RW%RESIDU(1:3*nbPhiU) = 0.0d0  
      
      do k = 1, nbQuad
         FINDEX = 1
         LINDEX = nbPhiU
         RW%RESIDU(FINDEX:LINDEX) = RW%RESIDU(FINDEX:LINDEX) 
     &   + (CurlHk(2,k)*Hk(3,k) - CurlHk(3,k)*Hk(2,k)) 
     &     *EMmuk(k)*weight(k)*PhiU(1:nbPhiU,k)
     
         FINDEX = nbPhiU + 1       
         LINDEX = nbPhiU + nbPhiU
         RW%RESIDU(FINDEX:LINDEX) = RW%RESIDU(FINDEX:LINDEX) 
     &   + (CurlHk(3,k)*Hk(1,k) - CurlHk(1,k)*Hk(3,k)) 
     &     *EMmuk(k)*weight(k)*PhiU(1:nbPhiU,k)
     
         FINDEX = 2*nbPhiU + 1       
         LINDEX = 2*nbPhiU + nbPhiU
         RW%RESIDU(FINDEX:LINDEX) = RW%RESIDU(FINDEX:LINDEX) 
     &   + (CurlHk(1,k)*Hk(2,k) - CurlHk(2,k)*Hk(1,k)) 
     &     *EMmuk(k)*weight(k)*PhiU(1:nbPhiU,k)
     
      enddo
      RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
      
      FINDEX = UOffset + 1
      LINDEX = UOffset + 3*nbPhiU
      elRHS(FINDEX:LINDEX) = elRHS(FINDEX:LINDEX) 
     &                     + RW%RESIDU(1:3*nbPhiU)
     
!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then      
         call FDDLorentz
     &   (
     &   RW, ED, PhiU, nbPhiU, PsiH, CurlPsiH, nbPsiH, Hk, CurlHk, 
     &   EMmuk, A, nbQuad, weight, jac, buildMat, diff, elMat, err
     &   )
      endif      
      
      err = OK()
      return
      end subroutine FDLorentz
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FDDLorentz
     &  (
     &  RW, ED, PhiU, nbPhiU, PsiH, CurlPsiH, nbPsiH, Hk, CurlHk, 
     &  EMmuk, A, nbQuad, weight, jac, buildMat, diff, elMat, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(FDResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:,:), intent(in)  :: PsiH
      double precision, dimension(:,:,:), intent(in)  :: CurlPsiH
      integer, intent(in)                             :: nbPsiH
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:,:), intent(in)    :: Hk
      double precision, dimension(:), intent(in)      :: EMmuk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      integer, intent(out)                            :: err
      
 ! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: HOffset      = 0
      integer                                   :: UOffset      = 0   
      
! INITIALISATION
      UOffset = getElVarOffset(ED,'U1',err)   
      HOffset = getElVarOffset(ED,'H',err)
      
! CALCUL DU TERME DE FORCE DE LORENTZ
      do n = 1, nbPsiH
         RW%RESIDU(1:3*nbPhiU) = 0.0d0  
         
         do k = 1, nbQuad
            FINDEX = 1
            LINDEX = nbPhiU
            RW%RESIDU(FINDEX:LINDEX) = RW%RESIDU(FINDEX:LINDEX) 
     &      + (CurlPsiH(n,2,k)*Hk(3,k) - CurlPsiH(n,3,k)*Hk(2,k)
     &      +  CurlHk(2,k)*PsiH(n,3,k) - CurlHk(3,k)*PsiH(n,2,k)) 
     &      * EMmuk(k)*weight(k)*PhiU(1:nbPhiU,k)
     
            FINDEX = nbPhiU + 1       
            LINDEX = nbPhiU + nbPhiU
            RW%RESIDU(FINDEX:LINDEX) = RW%RESIDU(FINDEX:LINDEX) 
     &      + (CurlPsiH(n,3,k)*Hk(1,k) - CurlPsiH(n,1,k)*Hk(3,k)
     &      +  CurlHk(3,k)*PsiH(n,1,k) - CurlHk(1,k)*PsiH(n,3,k)) 
     &      * EMmuk(k)*weight(k)*PhiU(1:nbPhiU,k)
     
            FINDEX = 2*nbPhiU + 1       
            LINDEX = 2*nbPhiU + nbPhiU
            RW%RESIDU(FINDEX:LINDEX) = RW%RESIDU(FINDEX:LINDEX) 
     &      + (CurlPsiH(n,1,k)*Hk(2,k) - CurlPsiH(n,2,k)*Hk(1,k)
     &      +  CurlHk(1,k)*PsiH(n,2,k) - CurlHk(2,k)*PsiH(n,1,k)) 
     &      * EMmuk(k)*weight(k)*PhiU(1:nbPhiU,k)
     
         enddo
         RW%RESIDU(1:3*nbPhiU) = RW%RESIDU(1:3*nbPhiU)*ABS(jac)*A
      
         FINDEX = UOffset + 1
         LINDEX = UOffset + 3*nbPhiU
         CINDEX = HOffset + n
         elMat(FINDEX:LINDEX, CINDEX) = elMat(FINDEX:LINDEX, CINDEX) 
     &                                + RW%RESIDU(1:3*nbPhiU)
      enddo
         
      err = OK()
      return
      end subroutine FDDLorentz
!======================================================================!
!                                                                      !
!======================================================================! 

      end module FluidDynResiduMod
