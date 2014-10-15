      module TurbulenceMod
      use IOStreamMod
      use ErrorMod
      use BlasAddonsMod
      use NodalInterpolationMod
      implicit none 
      
      integer, parameter                        :: MAXPARAM  = 8
      double precision, parameter, private      :: LIMINF    = 1.0d-16

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type :: TurbulenceData
      private
! DESCRIPTION DU MODELE 
      character(len=8)                          :: ModelType
      double precision, dimension(MAXPARAM)     :: ModelParam
      
! GESTION D'INITIALISATION 
      logical                                   :: INITIALIZED  =.false.
      end type TurbulenceData     
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: SmagVisc
      private                                   :: DSmagVisc
      private                                   :: WALEVisc
      private                                   :: DWALEVisc
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TurbulenceInitialize(TD, err)
      implicit none 
! ARGUMENTS
      type(TurbulenceData), intent(inout)       :: TD
      integer, intent(out)                      :: err

! INITIALISATION      
      TD%ModelType   = 'NONE'
      TD%ModelParam  = 1.0d0
      TD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine TurbulenceInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine TurbulenceSet(TD,ModelType,ModelParam,err)
      implicit none 
! ARGUMENT
      type(TurbulenceData), intent(inout)          :: TD
      character(len=*), intent(in)                 :: ModelType
      double precision, dimension(:), intent(in)   :: ModelParam
      integer, intent(out)                         :: err 
 
! VARIABLES
      character(len=CST_BUFFLEN)                :: from 
      
! INITIALISATION      
      from  = 'TurbulenceSet'
      
! VERIFICATION
      if(.not. TD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
! CORPS DE LA FONCTION      
      TD%ModelType  = trim(ModelType)
      TD%ModelParam = ModelParam(1:MAXPARAM)
         
      err = OK()
      return 
      end subroutine TurbulenceSet
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isTurbulenceInitialized(TD)
      implicit none
! ARGUMENTS
      type(TurbulenceData), intent(inout)             :: TD

      isTurbulenceInitialized = TD%INITIALIZED
      return
      end function isTurbulenceInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TurbulenceFinalize(TD, err)
      implicit none 
! ARGUMENTS
      type(TurbulenceData), intent(inout)             :: TD
      integer, intent(out)                            :: err 
      
! REINITIALISATION 
      TD%ModelType   = 'NONE'
      TD%ModelParam  = 0.0d0
      TD%INITIALIZED = .false.     

      err = OK()
      return
      end subroutine TurbulenceFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EddyViscosity(TD, n, GammaUk, OmegaUk, nuTurbk, err)
      implicit none 
! ARGUMENT(S)
      type(TurbulenceData), intent(in)                :: TD
      integer, intent(in)                             :: n
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:), intent(inout)   :: nuTurbk
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: CS
      double precision                          :: delta
      
! INITIALISATION
      CS    = TD%ModelParam(1)
      delta = TD%ModelParam(2)

! EVALUATION DE LA VISCOSITE TURBULENTE
      select case(trim(TD%ModelType))
      case('SMAGORINSKY') 
         call SmagVisc(n, CS, delta, GammaUk, nuTurbk, err)

      case('WALE') 
         call WALEVisc(n, CS, delta, GammaUk, OmegaUk, nuTurbk, err)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'EddyViscosity')
      end select

      return
      end subroutine EddyViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DEddyViscosity
     &  (
     &  TD, n, UNI, GammaUk, OmegaUk, dnuTurbk, dU, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TurbulenceData), intent(in)                :: TD
      integer, intent(in)                             :: n
      type(NodalInterp), intent(inout)                :: UNI     
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:,:), intent(inout) :: dnuTurbk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: CS
      double precision                          :: delta
      
! INITIALISATION
      CS    = TD%ModelParam(1)
      delta = TD%ModelParam(2)
      
! EVALUATION DE LA DERIVEE DE LA VISCOSITE TURBULENTE
      select case(trim(TD%ModelType))
      case('SMAGORINSKY')
         call DSmagVisc
     &   (
     &   n, CS, delta, UNI, GammaUk, dnuTurbk, dU, err
     &   )

      case('WALE')
         call DWALEVisc
     &   (
     &   n, CS, delta, UNI, GammaUk, OmegaUk, dnuTurbk, dU, err
     &   )

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DEddyViscosity')
      end select

      return
      end subroutine DEddyViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SmagVisc(n, CS, delta, GammaUk, nuTurbk, err)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: CS
      double precision, intent(in)                    :: delta
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(inout)   :: nuTurbk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: GammaUkNorm

! CALCUL DE LA VISCOSITE SELON LE MODELE DE SMAGORINSKY
      do k = 1, n
         GammaUkNorm = DFRONORM(3, GammaUk(1:3,1:3,k))
         nuTurbk(k) = (CS*delta)**2.0d0*GammaUkNorm
      enddo

      err = OK()
      return
      end subroutine SmagVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DSmagVisc
     &  (
     &  n, CS, delta, UNI, GammaUk, dnuTurbk, dU, err
     &  )
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: CS
      double precision, intent(in)                    :: delta      
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(inout) :: dnuTurbk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: GammaUkTDUnNorm
      double precision                          :: GammaUkMdUnNorm

      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU

! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiU = getNBNI(UNI)
      
! CALCUL DE LA DERIVEE DE LA VISCOSITE TURBULENTE
      do k = 1, n
         do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkTDUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, -dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkMdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
            dnuTurbk(i,k) = invDu*(CS*delta)**2.0d0*
     &                     (GammaUkTDUnNorm - GammaUkMdUnNorm)
         enddo 
      enddo

      err = OK()
      return
      end subroutine DSmagVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WALEVisc
     &  (
     &  nn, CS, delta, GammaUk, OmegaUk, nuTurbk, err
     &  )
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: nn
      double precision, intent(in)                    :: CS
      double precision, intent(in)                    :: delta
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:), intent(inout)   :: nuTurbk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: l
      integer                                   :: n
      integer                                   :: k
      double precision                          :: SijSij
      double precision                          :: WijWij
      double precision                          :: IVSW
      double precision                          :: SdijSdij
      double precision                          :: dtmp

! CALCUL DE LA VISCOSITE SELON LE MODELE DE SMAGORINSKY
      do k = 1, nn
         SijSij   = 0.0d0
         WijWij   = 0.0d0
         IVSW     = 0.0d0
         SdijSdij = 0.0d0


         do i = 1, 3
            do j = 1, 3
               SijSij = SijSij + GammaUk(i,j,k)*GammaUk(i,j,k)
               WijWij = WijWij + OmegaUk(i,j,k)*OmegaUk(i,j,k)

               do n = 1, 3
                  do l = 1, 3
                     IVSW = IVSW + GammaUk(i,n,k)*GammaUk(n,j,k)
     &                           * OmegaUk(j,l,k)*OmegaUk(l,i,k)
                  enddo
               enddo
            enddo 
         enddo

         SdijSdij = (SijSij*SijSij + WijWij*WijWij)/6.0d0 
     &            + 2.0d0*SijSij*WijWij/3.0d0 + 2.0d0*IVSW

         if(SdijSdij < 0.0d0) SdijSdij = 0.0d0
         
         if(SdijSdij>0.0d0 .or. SijSij>0.0d0)then
            nuTurbk(k) = (CS*delta)**2.0d0
     &                 * SdijSdij**(3.0d0/2.0d0)
     &                 / (SijSij**(5.0d0/2.0d0)
     &                 +  SdijSdij**(5.0d0/4.0d0))
         else
            nuTurbk(k) = 0.0d0
         endif         

      enddo

      err = OK()
      return
      end subroutine WALEVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DWALEVisc
     &  (
     &  nn, CS, delta, UNI, GammaUk, OmegaUk, dnuTurbk, dU, err
     &  )
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                             :: nn
      double precision, intent(in)                    :: CS
      double precision, intent(in)                    :: delta
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:,:), intent(in)  :: OmegaUk
      double precision, dimension(:,:), intent(inout) :: dnuTurbk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: m
      integer                                   :: k
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: l
      integer                                   :: n
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: nuTurbTDU
      double precision                          :: nuTurbMdU
      double precision                          :: SijSij
      double precision                          :: WijWij
      double precision                          :: IVSW
      double precision                          :: SdijSdij

      double precision, dimension(3,3)          :: GammaUkdUn
      double precision, dimension(3,3)          :: OmegaUkdUn
      
! NOTE : 
! Cw PEUT ETRE CALCULER A PARTIR DE Cs VOIR 
! NICOUD ET DUCROS 1999 
! Subgrid-Scale Stress Modelling Based on the 
! Square of the Velocity Gradient Tensor
! 
! DANS LE MEME ARTICLE ON DIT QUE LES MEILLEURS RESULTATS ONT ETE
! OBTENUS AVEC Cw = 0.5D0. ICI, ON SUPPOSE QUE CS = Cw.       

! INITIALISATION
      invDu = 0.5d0/dU
      
! RECCUPERATION DU NB DE FONCTIONS D'INTERPOLATIONS
      nbPhiU = getNBNI(UNI)

! CALCUL DE LA DERIVEE DE LA VISCOSITE TURBULENTE
      do k = 1, nn
         do m = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, dU, GammaUk(1:3,1:3,k), m, k, GammaUkdUn(1:3,1:3), err
     &      )

            call VectShiftBkNIOmega
     &      (
     &      UNI, dU, OmegaUk(1:3,1:3,k), m, k, OmegaUkdUn(1:3,1:3), err
     &      )

! VARIATION A DROITE DE LA VISCOSITE
            SijSij   = 0.0d0
            WijWij   = 0.0d0
            IVSW     = 0.0d0
            SdijSdij = 0.0d0

            do i = 1, 3
               do j = 1, 3
                  SijSij = SijSij+GammaUk(i,j,k)*GammaUk(i,j,k)
                  WijWij = WijWij+OmegaUk(i,j,k)*OmegaUk(i,j,k)

                  do n = 1, 3
                     do l = 1, 3
                        IVSW=IVSW+GammaUk(i,n,k)*GammaUk(n,j,k)
     &                           *OmegaUk(j,l,k)*OmegaUk(l,i,k)
                     enddo
                  enddo
               enddo 
            enddo

            SdijSdij = (SijSij*SijSij + WijWij*WijWij)/6.0d0 
     &                + 2.0d0*SijSij*WijWij/3.0d0 + 2.0d0*IVSW

            if(SdijSdij < 0.0d0) SdijSdij = 0.0d0

            if(SdijSdij>0.0d0 .or. SijSij>0.0d0)then
               nuTurbTDU = (CS*delta)**2.0d0
     &                   * SdijSdij**(3.0d0/2.0d0)
     &                   / (SijSij**(5.0d0/2.0d0) 
     &                   +  SdijSdij**(5.0d0/4.0d0))
            else
               nuTurbTDU = 0.0d0
            endif

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, -dU, GammaUk(1:3,1:3,k), m, k, GammaUkdUn(1:3,1:3), err
     &      )

            call VectShiftBkNIOmega
     &      (
     &      UNI, -dU, OmegaUk(1:3,1:3,k), m, k, OmegaUkdUn(1:3,1:3), err
     &      )


! VARIATION A GAUCHE DE LA VISCOSITE
            SijSij   = 0.0d0
            WijWij   = 0.0d0
            IVSW     = 0.0d0
            SdijSdij = 0.0d0

            do i = 1, 3
               do j = 1, 3
                  SijSij = SijSij+GammaUk(i,j,k)*GammaUk(i,j,k)
                  WijWij = WijWij+OmegaUk(i,j,k)*OmegaUk(i,j,k)

                  do n = 1, 3
                     do l = 1, 3
                        IVSW=IVSW+GammaUk(i,n,k)*GammaUk(n,j,k)
     &                           *OmegaUk(j,l,k)*OmegaUk(l,i,k)
                     enddo
                  enddo
               enddo 
            enddo

            SdijSdij = (SijSij*SijSij + WijWij*WijWij)/6.0d0 
     &                + 2.0d0*SijSij*WijWij/3.0d0 + 2.0d0*IVSW

            if(SdijSdij < 0.0d0) SdijSdij = 0.0d0

            if(SdijSdij>0.0d0 .or. SijSij>0.0d0)then
               nuTurbMdU = (CS*delta)**2.0d0
     &                   * SdijSdij**(3.0d0/2.0d0)
     &                   / (SijSij**(5.0d0/2.0d0) 
     &                   +  SdijSdij**(5.0d0/4.0d0))
            else
               nuTurbMdU = 0.0d0
            endif

! ON CALCULE LA DERIVEE DANS LA DIRECTION DESIREE
            dnuTurbk(m,k) = invDu*(nuTurbTDU - nuTurbMdU)
         enddo 
      enddo

      err = OK()
      return
      end subroutine DWALEVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine EddyThermalDiffusivity(TD,n,nuTurbk,aTurbk,err)
      implicit none 
! ARGUMENT(S)
      type(TurbulenceData), intent(in)                :: TD
      integer, intent(in)                             :: n
      double precision, dimension(:), intent(in)      :: nuTurbk
      double precision, dimension(:), intent(inout)   :: aTurbk
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: k
      double precision                          :: PrT
      
! INITIALISATION
      PrT    = TD%ModelParam(3)

! NOTE : 
! C'EST UN MODELE LE PLUS SIMPLE IL FAUDRA VOIR A IMPLEMENTER 
! UN MODELE PLUS COMPLET.
      do k = 1, n 
         aTurbk(k) = nuTurbk(k)/PrT
      enddo

      err = OK()
      return 
      end subroutine EddyThermalDiffusivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DEddyThermalDiffusivity(TD,n,UNI,dnuTurbk,daTurbk,err)
      implicit none 
! ARGUMENT(S)
      type(TurbulenceData), intent(in)                :: TD
      integer, intent(in)                             :: n
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:), intent(in)    :: dnuTurbk
      double precision, dimension(:,:), intent(inout) :: daTurbk
      integer, intent(out)                            :: err

! VARIABLE
      integer                                   :: k
      integer                                   :: l
      double precision                          :: PrT
      integer                                   :: nbPhiU
      
! INITIALISATION
      PrT = TD%ModelParam(3)
      nbPhiU = getNBNI(UNI)
      
! NOTE : 
! C'EST LE MODELE LE PLUS SIMPLE IL FAUDRA VOIR A IMPLEMENTER 
! UN MODELE PLUS COMPLET.
      do k = 1, n
         do l = 1, 3*nbPhiU
            daTurbk(l,k) = dnuTurbk(l,k)/PrT
         enddo
      enddo

      err = OK()
      return 
      end subroutine DEddyThermalDiffusivity
!======================================================================!
!                                                                      !
!======================================================================!
      end module TurbulenceMod