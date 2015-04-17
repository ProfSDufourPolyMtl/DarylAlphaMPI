      module TransportResiduMod
      use ErrorMod
      use BlasAddonsMod
      use ElementMod
      use QuadratureMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use SUPGParameterMod
      use ConstantMod
      implicit none 
!======================================================================!
! TABLEAUX DE L'ESPACE DE TRAVAIL I.E. LE "WORKSPACE"                  !
!======================================================================!
      type :: TRResiduWorkspace
      private
         double precision,dimension(:),pointer       :: RESIDU  =>NULL()
         double precision,dimension(:,:),pointer     :: VRESIDU =>NULL()
         double precision,dimension(:,:),pointer     :: DVRESIDU=>NULL()
         double precision,dimension(:,:),pointer     :: ETA     =>NULL()
         double precision,dimension(:,:,:),pointer   :: GRADETA =>NULL()
         double precision,dimension(:,:,:,:),pointer :: HESETA  =>NULL()
         double precision,dimension(:), pointer      :: TAU     =>NULL()
         
         logical  :: INITIALIZED = .false.
      end type TRResiduWorkspace
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: TRDTransportF
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRResiduInitialize(RW,err)
      implicit none 
! ARGUMENT
      type(TRResiduWorkspace), intent(inout)    :: RW
      integer, intent(out)                      :: err
      
! VERIFICATION 
      if(RW%INITIALIZED)then 
         err = FAILURE()
         call WriteErrMessage(err,'TRResiduInitialize')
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
         call WriteErrMessage(err,'TRResiduInitialize')
         return
      endif

      RW%INITIALIZED = .true.
      err = OK()
      return 
      end subroutine TRResiduInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRResiduFinalize(RW,err)
      implicit none 
! ARGUMENT
      type(TRResiduWorkspace), intent(inout)  :: RW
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
      end subroutine TRResiduFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, Uk, F, PhiF, GradPhiF, nbPhiF, GradFk, 
     &  id, A, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, DG,
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: GradFk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRTransportF')
         return
      endif      
      if(DG) FOffset = 0

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF) +
     &      (Uk(1,k)*GradPhiF(n,1,k) + 
     &       Uk(2,k)*GradPhiF(n,2,k) +
     &       Uk(3,k)*GradPhiF(n,3,k) 
     &      )*weight(k)*PhiF(1:nbPhiF,k)
         enddo

         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      call TRDTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
     &  weight, jac, buildMat, diff, elMat, DG, err
     &  )

      err = OK()
      return
      end subroutine TRTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRDTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, PhiF, nbPhiF, GradFk, id, A, nbQuad,  
     &  weight, jac, buildMat, diff, elMat, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: PhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: GradFk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: id
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: weight
      double precision, intent(in)                    :: jac
      logical, intent(in)                             :: buildMat
      logical, intent(in)                             :: diff
      double precision, dimension(:,:), intent(inout) :: elMat
      logical, intent(in)                             :: DG
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset      = 0

! VERIFICATION
      if((.not. buildMat) .or. (.not. diff))then
         err = OK()
         return
      endif

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRDTransportF')
         return
      endif
      UOffset = getElVarOffset(ED,'U1',err)
            
      if(DG) FOffset = 0

! CALCUL dU RW%RESIDU DE LA DERIVEE DE L'EQUATION DE TRANSPORT
! D(U*Gard(F)*PhiF)/dU
      FINDEX = FOffset + 1
      LINDEX = FOffset + nbPhiF

      do n = 1, nbPhiU
         call DZEROS(nbPhiF, RW%VRESIDU(1:nbPhiF,1))
         call DZEROS(nbPhiF, RW%VRESIDU(1:nbPhiF,2))
         call DZEROS(nbPhiF, RW%VRESIDU(1:nbPhiF,3))
! INTEGRATION
         do k = 1, nbQuad
!RW%RESIDU i
            do i =1, 3
               RW%VRESIDU(1:nbPhiF,i) = 
     &         RW%VRESIDU(1:nbPhiF,i) +
     &         GradFk(i,k)*PhiU(n,k)*weight(k)*
     &         PhiF(1:nbPhiF,k)
            enddo
         enddo
         RW%VRESIDU(1:nbPhiF,1:3) = 
     &   RW%VRESIDU(1:nbPhiF,1:3)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         do i = 1, 3
            CINDEX = UOffset + (i-1)*nbPhiU + n
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%VRESIDU(1:nbPhiF,i)
         enddo
      enddo

      err = OK()
      return
      end subroutine TRDTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRTimeMassF
     &  (
     &  RW, ED, dFdt, PhiF, nbPhiF, id, Cj, A, nbQuad, weight, jac,
     &  buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: PhiF
      integer, intent(in)                             :: nbPhiF
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRMassF')
         return
      endif
      
      if(DG) FOffset = 0

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*weight(k)*
     &      PhiF(1:nbPhiF,k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)*Cj
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*dFdt(n)
      enddo

      err = OK()
      return
      end subroutine TRTimeMassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRSUPGTransportF
     &  (
     &  RW, ED, PhiU, nbPhiU, UNI, F, GradPhiF, nbPhiF, id, Uk, GradFk, 
     &  A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, elRHS, 
     &  DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      type(NodalInterp), intent(in)                   :: UNI
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      integer, intent(in)                             :: id
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: GradFk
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset

      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0
      double precision                          :: invdU        = 0.0d0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRSUPGTransportF')
         return
      endif
      UOffset = getElVarOffset(ED,'U1',err)

      if(DG) FOffset = 0

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                      + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                      + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF) + 
     &      RW%ETA(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

! TERME ADDITIONNE POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
         invdU = 1.0d0/CST_DU

         do n = 1, 3*nbPhiU
            call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))
! INTEGRATION
            do k = 1, nbQuad

               call VectShiftNI
     &         (
     &         UNI, CST_DU, Uk(1:3,k), n, k, UkpdUn, err
     &         )

               call VectShiftNI
     &         (
     &         UNI, -CST_DU, Uk(1:3,k), n, k, UkmdUn, err
     &         )

               RW%RESIDU(1:nbPhiF) = 
     &         RW%RESIDU(1:nbPhiF) +
     &         ((UkpdUn(1)*GradFk(1,k) +
     &           UkpdUn(2)*GradFk(2,k) +
     &           UkpdUn(3)*GradFk(3,k)
     &          )*
     &          (UkpdUn(1)*GradPhiF(1:nbPhiF,1,k) + 
     &           UkpdUn(2)*GradPhiF(1:nbPhiF,2,k) +
     &           UkpdUn(3)*GradPhiF(1:nbPhiF,3,k)
     &          )-
     &          (UkmdUn(1)*GradFk(1,k) +
     &           UkmdUn(2)*GradFk(2,k) +
     &           UkmdUn(3)*GradFk(3,k)
     &          )*
     &          (UkmdUn(1)*GradPhiF(1:nbPhiF,1,k) + 
     &           UkmdUn(2)*GradPhiF(1:nbPhiF,2,k) +
     &           UkmdUn(3)*GradPhiF(1:nbPhiF,3,k)
     &          ))*RW%TAU(k)*weight(k)*0.5d0*invdU
            enddo
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
            FINDEX = FOffset + 1
            LINDEX = FOffset + nbPhiF
            CINDEX = UOffset + n

            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         enddo 
      endif 

      err = OK()
      return
      end subroutine TRSUPGTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRSUPGTimeMassF
     &  (
     &  RW, ED, PhiU, nbPhiU, dFdt, PhiF, GradPhiF, nbPhiF, Uk, dFkdt, 
     &  id, Cj, A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: dFkdt
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRSUPGMassF')
         return
      endif
      UOffset = getElVarOffset(ED,'U1',err)
      
      if(DG) FOffset = 0

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                   + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                   + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)*Cj
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*DFDT(n)
      enddo

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! CONSTRUCTION DU TERME DE SUPGMassF
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiF) =
     &            RW%RESIDU(1:nbPhiF) +
     &            DFkDt(k)*(PhiU(n,k)*GradPhiF(1:nbPhiF,i,k))*
     &            RW%TAU(k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiF) = 
     &         RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = FOffset + 1
               LINDEX = FOffset + nbPhiF
               CINDEX = UOffset + n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE

               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiF)
            enddo 
         enddo
      endif

      err = OK()
      return
      end subroutine TRSUPGTimeMassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRForce
     &  (
     &  RW, ED, PhiF, nbPhiF, id, Forcek, DForcek, A, nbQuad, weight, 
     &  jac, buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiF
      integer, intent(in)                             :: nbPhiF
      integer, intent(in)                             :: id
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
      logical, intent(in)                             :: DG 
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: CINDEX       = 0
      integer                                   :: FOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRSUPGMassF')
         return
      endif

      if(DG) FOffset = 0

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 + ABS(Forcek(k))    
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:nbPhiF) = 0.0d0

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiF) = 
     &   RW%RESIDU(1:nbPhiF) +
     &   Forcek(k)*weight(k)*PhiF(1:nbPhiF,k)
      enddo
      RW%RESIDU(1:nbPhiF) = RW%RESIDU(1:nbPhiF)*ABS(jac)*A
      
      FINDEX = FOffset + 1
      LINDEX = FOffset + nbPhiF
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:nbPhiF)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbQuad,DForcek(n,1:nbQuad))
            
            if(normInf > 0.0d0)then
               RW%RESIDU(1:nbPhiF) = 0.0d0
               
               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiF) = 
     &            RW%RESIDU(1:nbPhiF) +
     &            DForcek(n,k)*PhiF(1:nbPhiF,k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiF)  = RW%RESIDU(1:nbPhiF)*ABS(jac)*A
               
               FINDEX = FOffset + 1
               LINDEX = FOffset + nbPhiF
               CINDEX = n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPhiF)
            endif
         enddo 
      endif 
      err = OK()
      return
      end subroutine TRForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRSUPGForce
     &  (
     &  RW, ED, PhiF, GradPhiF, nbPhiF, id, PhiU, nbPhiU, Uk, Forcek, 
     &  DForcek, A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      integer, intent(in)                             :: id
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getVarNBELDOF(ED,'U1', err)
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRSUPGMassF')
         return
      endif
      
      if(DG) FOffset = 0

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 + ABS(Forcek(k))    
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif
      
      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                      + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                      + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:nbPhiF) = 0.0d0

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiF) = 
     &   RW%RESIDU(1:nbPhiF) +
     &   Forcek(k)*weight(k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiF) = RW%RESIDU(1:nbPhiF)*ABS(jac)*A
      
      FINDEX = FOffset + 1
      LINDEX = FOffset + nbPhiF
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:nbPhiF)

!TERME ADDITIONNEL POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then 
! CALCUL DE L'INTEGRAL DE LA DERIVEE
! NOTE : CE N'EST PAS OPTIMAL, MAIS C'EST PLUS "CLAIR" ET PLUS 
!        FACILE A CODER COMME CA.
         do n = 1, ELDOF
            normInf = DNRMINF(nbQuad,DForcek(n,1:nbQuad))
            
            if(normInf > 0.0d0)then
               RW%RESIDU(1:nbPhiF) = 0.0d0
               
               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiF) = 
     &            RW%RESIDU(1:nbPhiF) +
     &            DForcek(n,k)*weight(k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)
               enddo 
               RW%RESIDU(1:nbPhiF)  = RW%RESIDU(1:nbPhiF)*ABS(jac)*A
               
               FINDEX = FOffset + 1
               LINDEX = FOffset + nbPhiF
               CINDEX = n
               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) - RW%RESIDU(1:nbPhiF)
            endif
         enddo 
         
! AUTRE MORCEAU
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiF) =
     &            RW%RESIDU(1:nbPhiF) +
     &            Forcek(k)*(PhiU(n,k)*GradPhiF(1:nbPhiF,i,k))*
     &            RW%TAU(k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiF) = 
     &         RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = FOffset + 1
               LINDEX = FOffset + nbPhiF
               CINDEX = UOffset + n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE

               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiF)
            enddo 
         enddo         
      endif 
      err = OK()
      return
      end subroutine TRSUPGForce
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRMassF
     &  (
     &  RW, ED, F, PhiF, nbPhiF, id, A, nbQuad, weight, jac,
     &  buildMat, diff, elMat, elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: PhiF
      integer, intent(in)                             :: nbPhiF
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRMassF')
         return
      endif      

      if(DG) FOffset = 0

! CONSTRUCTION dU TERME DE MASSE
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*weight(k)*
     &      PhiF(1:nbPhiF,k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

      err = OK()
      return
      end subroutine TRMassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRSUPGMassF
     &  (
     &  RW, ED, PhiU, nbPhiU, F, PhiF, GradPhiF, nbPhiF, Uk, Fk, 
     &  id, A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiU
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: Fk
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRSUPGMassF')
         return
      endif
      UOffset = getElVarOffset(ED,'U1',err)
      
      if(DG) FOffset = 0

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                   + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                   + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

! TERMES SUPPLEMENTAIRES POUR LA DERIVEE DE GATEAUX
      if(buildMat .and. diff)then
! CONSTRUCTION DU TERME DE SUPGMassF
         do n = 1, nbPhiU
            do i = 1, 3
               call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

               do k = 1, nbQuad
                  RW%RESIDU(1:nbPhiF) =
     &            RW%RESIDU(1:nbPhiF) +
     &            Fk(k)*(PhiU(n,k)*GradPhiF(1:nbPhiF,i,k))*
     &            RW%TAU(k)*weight(k)
               enddo 
               RW%RESIDU(1:nbPhiF) = 
     &         RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
               FINDEX = FOffset + 1
               LINDEX = FOffset + nbPhiF
               CINDEX = UOffset + n + (i-1)*nbPhiU

! AJOUT A LA MATRICE ELEMENTAIRE

               elMat(FINDEX:LINDEX,CINDEX) = 
     &         elMat(FINDEX:LINDEX,CINDEX) +
     &         RW%RESIDU(1:nbPhiF)
            enddo 
         enddo
      endif

      err = OK()
      return
      end subroutine TRSUPGMassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TRNumFluxF
     &  (
     &  RW, ED, F, FaceDDL, PhiF2D, nbPhiF, FaceUk, inflowFace, A,  
     &  elNbFace, FaceNormal, nbQuad2D, weight2D, FaceJac2D, elMat, 
     &  elRHS, err
     &  )
      implicit none 
! ARGUMENTS
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: FaceDDL
      double precision, dimension(:,:,:), intent(in)  :: PhiF2D
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:,:), intent(in)  :: FaceUk
      logical, dimension(:), intent(in)               :: inflowFace
      double precision, intent(in)                    :: A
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

      do n = 1, nbPhiF
        do i = 1, elNbFace
   
          call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))
     
          if(inflowFace(i))then
            do k = 1, nbQuad2D
!   INTEGRATION DE -(U*n)Phi_i*Phi_j
              RW%RESIDU(1:nbPhiF) = 
     &          RW%RESIDU(1:nbPhiF) -
     &          (
     &           FaceUk(1,k,i)*FaceNormal(i,1) +
     &           FaceUk(2,k,i)*FaceNormal(i,2) +
     &           FaceUk(3,k,i)*FaceNormal(i,3)
     &          )*weight2D(k)*PhiF2D(i,n,k)*PhiF2D(i,1:nbPhiF,k) 
            enddo

            RW%RESIDU(1:nbPhiF) =RW%RESIDU(1:nbPhiF)*abs(FaceJac2D(i))*A 

            elMat(1:nbPhiF,n) = elMat(1:nbPhiF,n) + 
     &                            RW%RESIDU(1:nbPhiF)
            elRHS(1:nbPhiF)    = 
     &        elRHS(1:nbPhiF) - RW%RESIDU(1:nbPhiF)*F(n) 
     &        + RW%RESIDU(1:nbPhiF)*FaceDDL(n,i)
          endif
        enddo      
      enddo

      err = OK()
      return

      end subroutine TRNumFluxF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine slopeLimiter
     &           (
     &            RW, FNI, F, nbPhiF, FMAX, FMIN, nbQuad3D, 
     &            weight3D, err
     &           )
! SLOPE LIMITER DE SHU ET ZHANG 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(NodalInterp), intent(inout)                :: FNI
      double precision, dimension(:), intent(inout)   :: F 
      integer, intent(in)                             :: nbPhiF
      double precision, intent(in)                    :: FMAX 
      double precision, intent(in)                    :: FMIN 
      integer, intent(in)                             :: nbQuad3D
      double precision, dimension(:), intent(in)      :: weight3D                    
      integer,intent(inout)                           :: err

! VARIABLES
      integer                                         :: j
      integer                                         :: k 
      double precision                                :: alpha
      double precision                                :: Maxhat 
      double precision                                :: minhat
      double precision                                :: moy
      double precision                                :: ddum
      double precision, parameter                     :: tol = 1.0e-12

      alpha = 1.0d0 
      
! INITIALISATION
      call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))
      call InterpNI(FNI,F(1:nbPhiF),RW%DVRESIDU(1,1:nbQuad3D),err)

! BIEN REFLECHIR AU IF : c' est adapter pour min = 0 et max = 1 A AMELIORER.....
      Maxhat = maxval(RW%DVRESIDU(1,1:nbQuad3D))
      minhat = minval(RW%DVRESIDU(1,1:nbQuad3D))

! PETITE MODIFICATION DE L'ALGO DE SHU : ON CONSIDERE LES VALEURS AUX 
! NOEUDS DE CALCUL
      ddum = maxval(F(1:nbPhiF))
      if(ddum > Maxhat) Maxhat = ddum
      ddum = minval(F(1:nbPhiF))
      if(ddum < minhat) minhat = ddum
      if((Maxhat-FMAX)>tol .or. (FMIN - minhat)>tol)then
! CALCUL DE LA MOYENNE INTEGRALE
! ON LAISSE TOMBER LE JACOBIEN, CAR IL SE SIMPLIFIE
        RW%RESIDU(1:2) = 0.0d0
        do k = 1, nbQuad3D
          RW%RESIDU(1) = RW%RESIDU(1) + RW%DVRESIDU(1,k)*weight3D(k)
          RW%RESIDU(2) = RW%RESIDU(2) + weight3D(k)
        enddo
        moy = RW%RESIDU(1)/RW%RESIDU(2)

! CALCUL DE THETA
! 1er argument
        RW%RESIDU(1) = abs( (FMAX-moy) / (Maxhat-moy) )
! 2e argument
        RW%RESIDU(2) = abs( (FMIN-moy) / (minhat-moy) )
! 3e argument 
        RW%RESIDU(3) = 1.0d0
! THETA
        ddum = minval(RW%RESIDU(1:3))

! CORRECTION DES COEFFICIENTS
        do j = 1, nbPhiF
          F(j) = ddum*( F(j) - moy ) + moy
        enddo

      endif
      err = OK()
      return
      
      end subroutine slopeLimiter
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMTRTransportF
     &  (
     &  RW, ED, PsiU, nbPsiU, Uk, F, PhiF, GradPhiF, nbPhiF, GradFk, 
     &  id, A, nbQuad, weight, jac, buildMat, diff, elMat, elRHS, DG,
     &  err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: PsiU
      integer, intent(in)                             :: nbPsiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: GradFk
      double precision, intent(in)                    :: A
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'PMTRTransportF')
         return
      endif      
      if(DG) FOffset = 0

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF) +
     &      (Uk(1,k)*GradPhiF(n,1,k) + 
     &       Uk(2,k)*GradPhiF(n,2,k) +
     &       Uk(3,k)*GradPhiF(n,3,k) 
     &      )*weight(k)*PhiF(1:nbPhiF,k)
         enddo

         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

      err = OK()
      return
      end subroutine PMTRTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMTRSUPGTransportF
     &  (
     &  RW, ED, PsiU, nbPsiU, UVI, F, GradPhiF, nbPhiF, id, Uk, GradFk, 
     &  A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, elRHS, 
     &  DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: PsiU
      integer, intent(in)                             :: nbPsiU
      type(VectInterp), intent(in)                    :: UVI
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      integer, intent(in)                             :: id
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:,:), intent(in)    :: GradFk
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset

      double precision, dimension(3)            :: UkpdUn       = 0.0d0
      double precision, dimension(3)            :: UkmdUn       = 0.0d0
      double precision                          :: invdU        = 0.0d0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'PMTRSUPGTransportF')
         return
      endif
      UOffset = getElVarOffset(ED,'U1',err)

      if(DG) FOffset = 0

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                      + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                      + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CALCUL dU RW%RESIDU DE L'EQUATION DE TRANSPORT U*Gard(F)*PhiF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

! INTEGRATION
         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) = 
     &      RW%RESIDU(1:nbPhiF) + 
     &      RW%ETA(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! AJOUT A LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

         if(buildMat)then
            elMat(FINDEX:LINDEX, CINDEX) = 
     &      elMat(FINDEX:LINDEX, CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) -
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

      err = OK()
      return
      end subroutine PMTRSUPGTransportF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMTRSUPGTimeMassF
     &  (
     &  RW, ED, PsiU, nbPsiU, dFdt, PhiF, GradPhiF, nbPhiF, Uk, dFkdt, 
     &  id, Cj, A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: PsiU
      integer, intent(in)                             :: nbPsiU
      double precision, dimension(:), intent(in)      :: dFdt
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: dFkdt
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'PMTRSUPGMassF')
         return
      endif
      UOffset = getElVarOffset(ED,'U1',err)
      
      if(DG) FOffset = 0

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                   + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                   + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)*Cj
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*DFDT(n)
      enddo

      err = OK()
      return
      end subroutine PMTRSUPGTimeMassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMTRSUPGMassF
     &  (
     &  RW, ED, PsiU, nbPsiU, F, PhiF, GradPhiF, nbPhiF, Uk, Fk, 
     &  id, A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:,:), intent(in)  :: PsiU
      integer, intent(in)                             :: nbPsiU
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: Fk
      integer, intent(in)                             :: id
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset      = 0

! INITIALISATION
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'PMTRSUPGMassF')
         return
      endif
      UOffset = getElVarOffset(ED,'U1',err)
      
      if(DG) FOffset = 0

      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                   + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                   + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE SUPGMassF
      do n = 1, nbPhiF
         call DZEROS(nbPhiF, RW%RESIDU(1:nbPhiF))

         do k = 1, nbQuad
            RW%RESIDU(1:nbPhiF) =
     &      RW%RESIDU(1:nbPhiF) +
     &      PhiF(n,k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)*weight(k)
         enddo 
         RW%RESIDU(1:nbPhiF)=RW%RESIDU(1:nbPhiF)*ABS(jac)*A

! POSITIONNEMENT DANS LA MATRICE ELEMENTAIRE
         FINDEX = FOffset + 1
         LINDEX = FOffset + nbPhiF
         CINDEX = FOffset + n

! AJOUT A LA MATRICE ELEMENTAIRE
         if(buildMat)then
            elMat(FINDEX:LINDEX,CINDEX) = 
     &      elMat(FINDEX:LINDEX,CINDEX) +
     &      RW%RESIDU(1:nbPhiF)
         endif

! AJOUT AU MEMBRE DE DROITE ELEMENTAIRE
         elRHS(FINDEX:LINDEX) = 
     &   elRHS(FINDEX:LINDEX) - 
     &   RW%RESIDU(1:nbPhiF)*F(n)
      enddo

      err = OK()
      return
      end subroutine PMTRSUPGMassF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PMTRSUPGForce
     &  (
     &  RW, ED, PhiF, GradPhiF, nbPhiF, id, PsiU, nbPsiU, Uk, Forcek, 
     &  DForcek, A, nbQuad, weight, jac, elDim, buildMat, diff, elMat, 
     &  elRHS, DG, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TRResiduWorkspace), intent(inout)          :: RW
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: PhiF
      double precision, dimension(:,:,:), intent(in)  :: GradPhiF
      integer, intent(in)                             :: nbPhiF
      integer, intent(in)                             :: id
      double precision, dimension(:,:,:), intent(in)  :: PsiU
      integer, intent(in)                             :: nbPsiU
      double precision, dimension(:,:), intent(in)    :: Uk
      double precision, dimension(:), intent(in)      :: Forcek
      double precision, dimension(:,:), intent(in)    :: DForcek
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
      integer                                   :: FOffset      = 0
      integer                                   :: UOffset      = 0
      integer                                   :: ELDOF        = 0
      double precision                          :: norm1
      double precision                          :: normInf

! INITIALISATION
      ELDOF   = getVarNBELDOF(ED,'', err)
      UOffset = getVarNBELDOF(ED,'U1', err)
      if(id==1)then 
         FOffset = getElVarOffset(ED,'F1',err)
         
      elseif(id==2) then
         FOffset = getElVarOffset(ED,'F2',err)
         
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TRSUPGMassF')
         return
      endif
      
      if(DG) FOffset = 0

! VERIFICATION
      norm1 = 0.0d0
      do k = 1, nbQuad
         norm1 = norm1 + ABS(Forcek(k))    
      enddo
      if(norm1 == 0.0d0)then
         err = OK()
         return
      endif
      
      do k = 1, nbQuad
! PREPARATION DE UGradPhiU
         RW%ETA(1:nbPhiF,k) = Uk(1,k)*GradPhiF(1:nbPhiF,1,k) 
     &                      + Uk(2,k)*GradPhiF(1:nbPhiF,2,k)
     &                      + Uk(3,k)*GradPhiF(1:nbPhiF,3,k) 

! EVALUATION DE RW%TAU
         RW%TAU(k) = evalTau(Uk(1:3,k), elDim, 0.0d0,err)
      enddo 

! CONSTRUCTION dU TERME DE FORCE EXTERNE
      RW%RESIDU(1:nbPhiF) = 0.0d0

      do k = 1, nbQuad
         RW%RESIDU(1:nbPhiF) = 
     &   RW%RESIDU(1:nbPhiF) +
     &   Forcek(k)*weight(k)*RW%ETA(1:nbPhiF,k)*RW%TAU(k)
      enddo
      RW%RESIDU(1:nbPhiF) = RW%RESIDU(1:nbPhiF)*ABS(jac)*A
      
      FINDEX = FOffset + 1
      LINDEX = FOffset + nbPhiF
      elRHS(FINDEX:LINDEX)  = elRHS(FINDEX:LINDEX) 
     &                      + RW%RESIDU(1:nbPhiF)

      err = OK()
      return
      end subroutine PMTRSUPGForce
!======================================================================!
!                                                                      !
!======================================================================!
      end module TransportResiduMod