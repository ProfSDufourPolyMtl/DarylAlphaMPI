      module MultiphaseMod
      use ConstantMod
      use BlasAddonsMod
      implicit none 
!======================================================================!
! DONNEES GLOBALES PRIVEES DU MODULE                                   !
!======================================================================!
! LA STRUCTURE EST COIDEREE COMME ETANT UN SINGLETON
      character(len=16), parameter, private     :: PC    = 'LINEAR'
!       character(len=16), parameter, private     :: PC    = 'CUBIC'
!       character(len=16), parameter, private     :: PC    = 'SINUSOIDAL'

! STANDARD
      double precision, parameter, private      :: PCMIN = 0.0d0
      double precision, parameter, private      :: PCMAX = 1.0d0
      double precision, parameter, private      :: ISO   = 0.5d0
      double precision, parameter, private      :: PCM   = 0.5d0

! CENTREE
!       double precision, parameter, private      :: PCMIN = -0.5d0
!       double precision, parameter, private      :: PCMAX =  0.5d0
!       double precision, parameter, private      :: ISO   =  0.0d0
!       double precision, parameter, private      :: PCM   =  0.5d0

!  NOTE:
!  PCM = 0.5d0*(PCMAX-PCMIN)
!  ISO = 0.5d0*(PCMAX+PCMIN)
! ATTENTION, TOUTE MODIFICATION DE CES VALEURS EST UNE ACTION 
! RISQUEE. IL Y AURA DU FINE TUNING A FAIRE UN PEU PARTOUT... 

!======================================================================!
! INTERFACE / SURCHARGE                                                !
!======================================================================! 
      interface PseudoConcMerge
         module procedure PseudoConcMerge1, PseudoConcMerge2
      end interface PseudoConcMerge 

      contains
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function PseudoConcentration(ord,Dist,eps)
      implicit none 
! ARGUMENTS
      integer, intent(in)                       :: ord
      double precision, intent(in)              :: Dist
      double precision, intent(in)              :: eps

! NOTE : CETTE FONCTION EST CELLE QUI PERMET DE DEFINIR LA PSEUDO 
!        CONCENTRATION.  AU DEPART, SEULLE LA VERSION SINUSOIDALE 
!        ETAIT DISPONIBLE.  J'AI DECIDER DE METTRE CETTE FONCTION 
!        DANS LES MAINS DE L'UTILISATEUR.  JE CROIS QUE CETTE 
!        FACON DE FAIRE FACILITE L'ETUDE DES DIFFERENTES POSSIBILITES
!        ET L'INNOVATION.
!        
! IMPORTANT: IL EST DE VOTRE DEVOIR DE VEILLER A CE QUE CETTE FONCTION 
!            SOIT BIEN DENINIT.  VOUS DEVEZ FOURNIR LA VALEUR DE LA 
!            FONCTION AII QUE CELLE DES SES 2 PREMIERES DERIVEES.

! VARIABLE
      double precision                          :: Pi

! CORPS DE LA FONCTION 
      Pi = CST_PI

      select case(trim(PC))
      case('SINUSOIDAL')
         select case(ord)
! LA FONCTION
         case(0)
            if(Dist <= -eps)then 
              PseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
              PseudoConcentration = PCMAX
            else
               PseudoConcentration = 
     &         PCM*(Dist/eps + sin(Pi*Dist/eps)/Pi) + ISO
            endif

! SA DERIVEE PREMIERE
         case(1)
            if(Dist <= -eps .or. Dist >= eps)then 
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
     &         PCM*(1.0d0 + cos(Pi*Dist/eps))/eps
            endif

! SA DERIVEE SECONDE
         case(2)
            if(Dist <= -eps .or. Dist >= eps)then 
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
     &         -PCM*(Pi/(eps*eps))*sin(Pi*Dist/eps)
            endif
         end select

      case('CUBIC')
         select case(ord)
! LA FONCTION
         case(0)
            if(Dist <= -eps)then 
              PseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
              PseudoConcentration = PCMAX
            else
               PseudoConcentration = 
     &         PCM*((4.0d0*eps-2.0d0*Dist)*(Dist+eps)**2.0d0
     &          /(4.0d0*eps**3.0d0) - 1.0d0) + ISO
            endif

! SA DERIVEE PREMIERE
         case(1)
            if(Dist <= -eps .or. Dist >= eps)then 
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
     &         -PCM*1.5d0*(Dist+eps)*(Dist-eps)/eps**3.0d0
            endif

! SA DERIVEE SECONDE
         case(2)
            if(Dist <= -eps .or. Dist >= eps)then 
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 
     &         -PCM*3.0d0*Dist/eps**3.0d0
            endif
         end select

      case('LINEAR')
         select case(ord)
! LA FONCTION
         case(0)
            if(Dist <= -eps)then 
               PseudoConcentration = PCMIN
            elseif(Dist >= eps)then 
               PseudoConcentration = PCMAX
            else
               PseudoConcentration = PCM*(Dist/eps) + ISO
            endif

! SA DERIVEE PREMIERE
         case(1)
            if(Dist <= -eps .or. Dist >= eps)then 
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = PCM*(1.0d0/eps)
            endif

! SA DERIVEE SECONDE
         case(2)
            if(Dist <= -eps .or. Dist >= eps)then 
               PseudoConcentration = 0.0d0
            else
               PseudoConcentration = 0.0d0
            endif
         end select
      end select
      return
      end function PseudoConcentration
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getPseudoConcISO()
      implicit none 

      getPseudoConcISO = ISO
      return
      end function getPseudoConcISO
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function DeltaDirac()
      implicit none 

      DeltaDirac = 1.0d0/(PCMAX - PCMIN)
      return
      end function DeltaDirac
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PseudoConcNormalize(N,F)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: N
      double precision, dimension(:), intent(inout)   :: F

! CORPS DE LA FONCTION 
      call NORMALIZE(N,F,PCMIN,PCMAX)
      
      return
      end subroutine PseudoConcNormalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PseudoConcMerge1(N,F,NF,u)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: N
      double precision, dimension(:,:), intent(in)    :: F
      integer, intent(in)                             :: NF
      double precision, dimension(:,:), intent(inout) :: u

! VARIABLE 
      integer                                         :: i 
      integer                                         :: j 
      double precision                                :: ddum
      
! Soit F1: [PCMIN, PCMAX] -> [0, 1] et 
!      F2: [PCMIN, PCMAX] -> [0, 1] 

      do i = 1, N
         ddum = u(i,NF+1)
         do j = 1, NF
            ddum = ddum + (u(i,j) - u(i,NF+1))*F(i,j)
         enddo
         u(i,1) = ddum
      enddo 
      
      return 
      end subroutine PseudoConcMerge1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PseudoConcMerge2(N,M,F,NF,u)
      implicit none 
! ARGUMENTS
      integer, intent(in)                                :: N
      integer, intent(in)                                :: M
      double precision, dimension(:,:), intent(in)       :: F
      integer, intent(in)                                :: NF
      double precision, dimension(:,:,:), intent(inout)  :: u

! VARIABLE 
      integer                                         :: i 
      integer                                         :: j
      integer                                         :: k
      double precision                                :: ddum 
      
! Soit F1: [PCMIN, PCMAX] -> [0, 1] et 
!      F2: [PCMIN, PCMAX] -> [0, 1] 

      do k = 1, M
         do i = 1, N
            ddum = u(k,i,NF+1)
            do j = 1, NF
               ddum = ddum + (u(k,i,j) - u(k,i,NF+1))*F(i,j)
            enddo
            u(k,i,1) = ddum
         enddo 
      enddo

      return 
      end subroutine PseudoConcMerge2
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function Curvature(GradF, HesF, eps)
      implicit none 
! ARGUMENTS
      double precision, dimension(3), intent(in)            :: GradF
      double precision, dimension(3,3), intent(in)          :: HesF
      double precision                                      :: eps

! VARIABLE(S)
      integer                                   :: i 
      double precision                          :: normGradF
      double precision                          :: kappa
      double precision                          :: kappa0
      double precision                          :: kappa1
      double precision                          :: invNorm
      double precision                          :: kappaTh

! VIENT DE L'IMPLEMENTATION DE STEVEN DE CADYF.
      double precision, parameter               :: TheMagicOne = 1.0d0

! EVALUATION DE LA COURBURE
      kappa0    = 0.0d0
      kappa1    = 0.0d0
! C'EST LA PLUS GRANDE COURBURE QU'IL EST POSSIBLE DE DEFINIR AVEC LA 
! PSEUDO CONCENTRATION.
      kappaTh   = ABS(2.0d0/eps) 

      normGradF = GradF(1)*GradF(1) +
     &            GradF(2)*GradF(2) +
     &            GradF(3)*GradF(3) 

      normGradF = DSQRT(normGradF)

      if(normGradF >= TheMagicOne)then
         do i = 1, 3
            kappa0 = kappa0 + HesF(i,i)
            kappa1 = kappa1 + GradF(i)*
     &                       (GradF(1)*HesF(i,1) + 
     &                        GradF(2)*HesF(i,2) + 
     &                        GradF(3)*HesF(i,3))
         enddo
         invNorm = 1.0d0/normGradF

         kappa = kappa0 - kappa1*(invNorm**2.0d0)
         if(ABS(kappa) < epsilon(1.0d0)) kappa = 0.0d0
         kappa = kappa*invNorm

! SI ON DEPASSE LA COURBURE MAXIMALE, ON DEPASSE LE CADRE DU MODELE
! NOTE : LE DEPASSEMENT A TENDANCE A CE PRODUIRE DA LA COURBE 
! OU LA PSEUDO-CONCENTRATION DEVIENT 0 OU 1. C'EST POUR CETTE 
! RAISON QUE J'AI CHOISI 0.0D0.
         if(ABS(kappa) > kappaTh) kappa = 0.0d0 !sign(kappaTh, kappa)

         Curvature = -kappa
      else 
         Curvature = 0.0d0
      endif 

      return
      end function Curvature
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getPseudoConcPCMaxMin(FMAX, FMIN)
! ARGUMENTS
      double precision, intent(inout)        :: FMAX 
      double precision, intent(inout)        :: FMIN

      FMAX = PCMAX 
      FMIN = PCMIN 

      return
      end subroutine getPseudoConcPCMaxMin
!======================================================================!
!                                                                      !
!======================================================================!
      end module MultiphaseMod