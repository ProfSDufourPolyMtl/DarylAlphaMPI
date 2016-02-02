      module NodalInterpolationMod
      use ConstantMod
      use ErrorMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! DONNEES GLOBALES PRIVEES dG MOdGLE                                   !
!======================================================================!
      type :: NodalInterp
      private
      character(len=16)                            :: PhiType  = ''
      integer                                      :: nbPhi    = 0
      integer                                      :: PhiDeg   = 0
      integer                                      :: nbPoint  = 0
      integer                                      :: nbPoint0 = 0
      double precision, dimension(:,:), pointer    :: Phi      => NULL()       
      double precision, dimension(:,:,:), pointer  :: GradPhi  => NULL()
      double precision, dimension(:,:,:), pointer  :: BkGradPhi=> NULL()
      double precision, dimension(:,:,:,:), pointer:: HesPhi   => NULL()
      double precision, dimension(:,:,:,:), pointer:: BkHesPhi => NULL()

! GESTION DE L'INITIALISATION
      logical                                   :: INITIALIZED = .false.
      end type NodalInterp      
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: P0DISC
      private                                   :: P0DISCGrad
      private                                   :: P0DISCHes
      private                                   :: P1LAGR
      private                                   :: P1LAGRGrad
      private                                   :: P1LAGRHes
      private                                   :: P2LAGR
      private                                   :: P2LAGRGrad
      private                                   :: P2LAGRHes
      private                                   :: P1DISC
      private                                   :: P1DISCGrad
      private                                   :: P1DISCHes
      private                                   :: P1PLUS
      private                                   :: P1PLUSGrad
      private                                   :: P1PLUSHes
      private                                   :: P2PLUS
      private                                   :: P2PLUSGrad
      private                                   :: P2PLUSHes
      private                                   :: P1PLUSPLUS
      private                                   :: P1PLUSPLUSGrad
      private                                   :: P1PLUSPLUSHes
      private                                   :: P1BULLE
      private                                   :: P1BULLEGrad
      private                                   :: P1BULLEHes
      private                                   :: H2LAGR
      private                                   :: H2LAGRGrad
      private                                   :: H2LAGRHes
      private                                   :: getNbPhi
      private                                   :: getPhiDeg

      contains
      
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNbPhi(PhiType, err)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: PhiType
      integer, intent(out)                      :: err

! VARIABLE(S)
      err = OK()
      select case(trim(PhiType))
      case('P0DISC')
         getNbPhi = 1
         
      case('P1LAGR')
         getNbPhi = 4

      case('P1LAGRDG')
         getNbPhi = 4
         
      case('P2LAGR')
         getNbPhi = 10              
      
      case('P2LAGRDG')
         getNbPhi = 10
	 
      case('P1BULLE')
         getNbPhi = 5

      case('P1PLUS')
         getNbPhi = 8      

      case('P1PLUSPLUS')
         getNbPhi = 9

      case('P2PLUS')
         getNbPhi = 15

      case('P1DISC')
         getNbPhi = 4

      case('H2LAGR')
         getNbPhi = 10

      case default
         getNbPhi= 0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'getNbPhi')
      end select

      return
      end function getNbPhi
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getPhiDeg(PhiType, err)
      implicit none 
! ARGUMENT(S)
      character(len=*)                          :: PhiType
      integer, intent(out)                      :: err

! VARIABLE(S)
      err = OK()
      select case(trim(PhiType))
      case('P0DISC')
         getPhiDeg = 0
         
      case('P1LAGR')
         getPhiDeg = 1

      case('P1LAGRDG')
         getPhiDeg = 1
         
      case('P2LAGR')
         getPhiDeg = 2   

      case('P2LAGRDG')      
         getPhiDeg = 2     

      case('P1BULLE')
         getPhiDeg = 4

      case('P1PLUS')
         getPhiDeg = 3      

      case('P1PLUSPLUS')
         getPhiDeg = 4

      case('P2PLUS')
         getPhiDeg = 4

      case('P1DISC')
         getPhiDeg = 1

      case('H2LAGR')
         getPhiDeg = 2

      case default
         getPhiDeg= 0
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'getPhiDeg')
      end select

      return
      end function getPhiDeg      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P0DISC(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      Phi= 1.0d0

      err = OK()
      end subroutine P0DISC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P0DISCGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:), intent(out)          :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORD
      GradPhi= 0.0d0

      err = OK()
      return
      end subroutine P0DISCGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P0DISCHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err 

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! CALCUL dG HESSIEN 
      HesPhi= 0.0d0

      err = OK()
      return 
      end subroutine P0DISCHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1LAGR(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      Phi(1) = 1.0d0 - xi - eta - zeta
      Phi(2) = xi
      Phi(3) = eta
      Phi(4) = zeta

      err = OK()
      end subroutine P1LAGR
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1LAGRGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:), intent(out)          :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      GradPhi(1,1) = -1.0d0
      GradPhi(1,2) = -1.0d0
      GradPhi(1,3) = -1.0d0

      GradPhi(2,1) =  1.0d0
      GradPhi(2,2) =  0.0d0
      GradPhi(2,3) =  0.0d0

      GradPhi(3,1) =  0.0d0
      GradPhi(3,2) =  1.0d0
      GradPhi(3,3) =  0.0d0

      GradPhi(4,1) =  0.0d0
      GradPhi(4,2) =  0.0d0
      GradPhi(4,3) =  1.0d0 

      err = OK()
      return
      end subroutine P1LAGRGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1LAGRHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err 

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! CALCUL dG HESSIEN 
      HesPhi= 0.0d0

      err = OK()
      return 
      end subroutine P1LAGRHes     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P2LAGR(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      Phi(1)  = 1.0d0 - 3.0d0*(xi + eta + zeta)  +
     &          2.0d0*(xi**2.0d0 + eta**2.0d0 + zeta**2.0d0) + 
     &          4.0d0*(xi*eta + xi*zeta + eta*zeta)
      Phi(2)  = xi*(2.0d0*xi - 1.0d0)
      Phi(3)  = eta*(2.0d0*eta - 1.0d0)
      Phi(4)  = zeta*(2.0d0*zeta - 1.0d0)
      Phi(5)  = 4.0d0*(xi*(1.0d0 - xi - eta - zeta))
      Phi(6)  = 4.0d0*xi*eta
      Phi(7)  = 4.0d0*(eta*(1.0d0 - xi - eta - zeta))
      Phi(8)  = 4.0d0*(zeta*(1.0d0 - xi - eta - zeta))
      Phi(9)  = 4.0d0*xi*zeta
      Phi(10) = 4.0d0*eta*zeta

      err = OK()
      end subroutine P2LAGR
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P2LAGRGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:), intent(out)          :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      GradPhi(1,1)  = -3.0d0+4.0d0*(xi + eta + zeta)
      GradPhi(1,2)  = -3.0d0+4.0d0*(xi + eta + zeta)
      GradPhi(1,3)  = -3.0d0+4.0d0*(xi + eta + zeta)

      GradPhi(2,1)  =  4.0d0*xi - 1.0d0
      GradPhi(2,2)  =  0.0d0
      GradPhi(2,3)  =  0.0d0

      GradPhi(3,1)  =  0.0d0
      GradPhi(3,2)  =  4.0d0*eta - 1.0d0
      GradPhi(3,3)  =  0.0d0

      GradPhi(4,1)  =  0.0d0
      GradPhi(4,2)  =  0.0d0
      GradPhi(4,3)  =  4.0d0*zeta - 1.0d0

      GradPhi(5,1)  =  4.0d0*(1.0d0 - 2.0d0*xi - eta - zeta)
      GradPhi(5,2)  = -4.0d0*xi
      GradPhi(5,3)  = -4.0d0*xi

      GradPhi(6,1)  =  4.0d0*eta
      GradPhi(6,2)  =  4.0d0*xi
      GradPhi(6,3)  =  0.0d0

      GradPhi(7,1)  = -4.0d0*eta
      GradPhi(7,2)  =  4.0d0*(1.0d0 - 2.0d0*eta - xi - zeta)
      GradPhi(7,3)  = -4.0d0*eta

      GradPhi(8,1)  = -4.0d0*zeta
      GradPhi(8,2)  = -4.0d0*zeta
      GradPhi(8,3)  =  4.0d0*(1.0d0 - 2.0d0*zeta - xi - eta)

      GradPhi(9,1)  =  4.0d0*zeta
      GradPhi(9,2)  =  0.0d0
      GradPhi(9,3)  =  4.0d0*xi

      GradPhi(10,1) =  0.0d0
      GradPhi(10,2) =  4.0d0*zeta
      GradPhi(10,3) =  4.0d0*eta

      err = OK()
      return
      end subroutine P2LAGRGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P2LAGRHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err 

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! CALCUL dG HESSIEN 
      HesPhi= 0.0d0
      
      HesPhi(1,:,:)  =  4.0d0

      HesPhi(2,1,1)  =  4.0d0

      HesPhi(3,2,2)  =  4.0d0

      HesPhi(4,3,3)  =  4.0d0

      HesPhi(5,1,1)  = -8.0d0
      HesPhi(5,1,2)  = -4.0d0
      HesPhi(5,1,3)  = -4.0d0
      HesPhi(5,2,1)  = -4.0d0
      HesPhi(5,3,1)  = -4.0d0

      HesPhi(6,1,2)  =  4.0d0
      HesPhi(6,2,1)  =  4.0d0

      HesPhi(7,1,2)  = -4.0d0
      HesPhi(7,2,1)  = -4.0d0
      HesPhi(7,2,2)  = -8.0d0
      HesPhi(7,2,3)  = -4.0d0
      HesPhi(7,3,2)  = -4.0d0

      HesPhi(8,1,3)  = -4.0d0
      HesPhi(8,2,3)  = -4.0d0
      HesPhi(8,3,1)  = -4.0d0
      HesPhi(8,3,2)  = -4.0d0
      HesPhi(8,3,3)  = -8.0d0

      HesPhi(9,1,3)  =  4.0d0
      HesPhi(9,3,1)  =  4.0d0

      HesPhi(10,2,3) =  4.0d0
      HesPhi(10,3,2) =  4.0d0

      err = OK()
      return 
      end subroutine P2LAGRHes      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1BULLE(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err 

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0
      double precision                          :: beta         = 0.0d0


! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      Phi(1) = 1.0d0 - xi - eta - zeta
      Phi(2) = xi
      Phi(3) = eta
      Phi(4) = zeta
      Phi(5) = 256.0d0*xi*eta*zeta*(1.0d0 - xi - eta - zeta)

! CORRECTIONS
      Phi(1) = Phi(1) - 0.25d0*Phi(5)
      Phi(2) = Phi(2) - 0.25d0*Phi(5)
      Phi(3) = Phi(3) - 0.25d0*Phi(5)
      Phi(4) = Phi(4) - 0.25d0*Phi(5)

      err = OK()
      return
      end subroutine P1BULLE
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1BULLEGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:),intent(out)           :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0
      double precision                          :: beta         = 0.0d0


! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      GradPhi(1,1) = -1.0d0
      GradPhi(1,2) = -1.0d0
      GradPhi(1,3) = -1.0d0

      GradPhi(2,1) =  1.0d0
      GradPhi(2,2) =  0.0d0
      GradPhi(2,3) =  0.0d0

      GradPhi(3,1) =  0.0d0
      GradPhi(3,2) =  1.0d0
      GradPhi(3,3) =  0.0d0

      GradPhi(4,1) =  0.0d0
      GradPhi(4,2) =  0.0d0
      GradPhi(4,3) =  1.0d0

      GradPhi(5,1) = 256.0d0*eta*zeta*(1.0d0-2.0d0*xi-eta-zeta)
      GradPhi(5,2) = 256.0d0*xi*zeta*(1.0d0-xi-2.0d0*eta-zeta)
      GradPhi(5,3) = 256.0d0*xi*eta*(1.0d0-xi-eta-2.0d0*zeta)

! CORRECTIONS
      GradPhi(1,1:3) = GradPhi(1,1:3) - 0.25d0*GradPhi(5,1:3)
      GradPhi(2,1:3) = GradPhi(2,1:3) - 0.25d0*GradPhi(5,1:3)
      GradPhi(3,1:3) = GradPhi(3,1:3) - 0.25d0*GradPhi(5,1:3)
      GradPhi(4,1:3) = GradPhi(4,1:3) - 0.25d0*GradPhi(5,1:3)

      err = OK()
      return
      end subroutine P1BULLEGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1BULLEHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0
      double precision                          :: beta         = 0.0d0

! CALCUL dG HESSIEN DE LA BULLE AUX POINTS DE Point AVEC UNE DIFFERENCE
! CENTREE
      HesPhi= 0.0d0

      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      HesPhi(5,1,1) = -512.0d0*eta*zeta

      HesPhi(5,1,2) = 256.0d0*zeta*
     &               (1.0d0 - 2.0d0*xi - 2.0d0*eta - zeta)

      HesPhi(5,1,3) = 256.0d0*zeta*
     &               (1.0d0 - 2.0d0*xi - eta - 2.0d0*zeta)

      HesPhi(5,2,1) = HesPhi(5,1,2) ! PAR SYMETRIE 

      HesPhi(5,2,2) = -512.0d0*xi*zeta

      HesPhi(5,2,3) = 256.0d0*xi*
     &               (1.0d0 - xi - 2.0d0*eta - 2.0d0*zeta)

      HesPhi(5,3,1) = HesPhi(5,1,3) ! PAR SYMETRIE

      HesPhi(5,3,2) = HesPhi(5,2,3) ! PAR SYMETRIE

      HesPhi(5,3,3) = -512.0d0*xi*eta

! CORRECTIONS
      HesPhi(1,1:3,1:3) = HesPhi(1,1:3,1:3) - 
     &                    0.25d0*HesPhi(5,1:3,1:3)

      HesPhi(2,1:3,1:3) = HesPhi(2,1:3,1:3) - 
     &                    0.25d0*HesPhi(5,1:3,1:3)

      HesPhi(3,1:3,1:3) = HesPhi(3,1:3,1:3) - 
     &                    0.25d0*HesPhi(5,1:3,1:3)

      HesPhi(4,1:3,1:3) = HesPhi(4,1:3,1:3) - 
     &                    0.25d0*HesPhi(5,1:3,1:3)

      err = OK()
      return 
      end subroutine P1BULLEHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1DISC(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      Phi(1) = 1.0d0
      Phi(2) = xi   - 0.25d0
      Phi(3) = eta  - 0.25d0
      Phi(4) = zeta - 0.25d0

      err = OK()
      end subroutine P1DISC
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1DISCGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:), intent(out)          :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      GradPhi(1,1) =  0.0d0
      GradPhi(1,2) =  0.0d0
      GradPhi(1,3) =  0.0d0

      GradPhi(2,1) = 1.0d0
      GradPhi(2,2) = 0.0d0
      GradPhi(2,3) = 0.0d0

      GradPhi(3,1) = 0.0d0
      GradPhi(3,2) = 1.0d0
      GradPhi(3,3) = 0.0d0

      GradPhi(4,1) = 0.0d0
      GradPhi(4,2) = 0.0d0
      GradPhi(4,3) = 1.0d0 
      
      err = OK()
      return
      end subroutine P1DISCGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1DISCHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)

      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err 

! VARIABLE(S)

! CALCUL dG HESSIEN 
      HesPhi= 0.0d0

      err = OK()
      return 
      end subroutine P1DISCHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1PLUS(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err 

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0 

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      Phi(1) = 1.0d0 - xi - eta - zeta
      Phi(2) = xi
      Phi(3) = eta
      Phi(4) = zeta
      Phi(5) = Phi(1)*Phi(2)*Phi(3)
      Phi(6) = Phi(1)*Phi(2)*Phi(4)
      Phi(7) = Phi(2)*Phi(3)*Phi(4)
      Phi(8) = Phi(1)*Phi(3)*Phi(4)

! CORRECTIONS
      Phi(1) = Phi(1)-9.0d0*(Phi(5)+Phi(6)+Phi(8))
      Phi(2) = Phi(2)-9.0d0*(Phi(5)+Phi(6)+Phi(7))
      Phi(3) = Phi(3)-9.0d0*(Phi(5)+Phi(7)+Phi(8))
      Phi(4) = Phi(4)-9.0d0*(Phi(6)+Phi(7)+Phi(8))
      Phi(5) = 27.0d0*Phi(5)
      Phi(6) = 27.0d0*Phi(6)
      Phi(7) = 27.0d0*Phi(7)
      Phi(8) = 27.0d0*Phi(8)

      err = OK()
      return
      end subroutine P1PLUS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1PLUSGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:),intent(out)           :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      GradPhi(1,1) = -1.0d0
      GradPhi(1,2) = -1.0d0
      GradPhi(1,3) = -1.0d0

      GradPhi(2,1) =  1.0d0
      GradPhi(2,2) =  0.0d0
      GradPhi(2,3) =  0.0d0

      GradPhi(3,1) =  0.0d0
      GradPhi(3,2) =  1.0d0
      GradPhi(3,3) =  0.0d0

      GradPhi(4,1) =  0.0d0
      GradPhi(4,2) =  0.0d0
      GradPhi(4,3) =  1.0d0

      GradPhi(5,1) = eta*(1.0d0 - 2.0d0*xi - eta - zeta)
      GradPhi(5,2) =  xi*(1.0d0 -xi - 2.0d0*eta - zeta)
      GradPhi(5,3) = -xi*eta

      GradPhi(6,1) = zeta*(1.0d0 - 2.0d0*xi - eta - zeta)
      GradPhi(6,2) =  -xi*zeta
      GradPhi(6,3) =   xi*(1.0d0 - xi - eta - 2.0d0*zeta)

      GradPhi(7,1) =  eta*zeta
      GradPhi(7,2) =   xi*zeta
      GradPhi(7,3) =   xi*eta

      GradPhi(8,1) =  -eta*zeta
      GradPhi(8,2) =  zeta*(1.0d0 - xi - 2.0d0*eta - zeta)
      GradPhi(8,3) =   eta*(1.0d0 - xi - eta - 2.0d0*zeta)

! CORRECTIONS
      GradPhi(1,1:3) = GradPhi(1,1:3)
     &            - 9.0d0*(GradPhi(5,1:3)+GradPhi(6,1:3)+GradPhi(8,1:3))

      GradPhi(2,1:3) = GradPhi(2,1:3)
     &            - 9.0d0*(GradPhi(5,1:3)+GradPhi(6,1:3)+GradPhi(7,1:3))

      GradPhi(3,1:3) = GradPhi(3,1:3)
     &            - 9.0d0*(GradPhi(5,1:3)+GradPhi(7,1:3)+GradPhi(8,1:3))

      GradPhi(4,1:3) = GradPhi(4,1:3)
     &            - 9.0d0*(GradPhi(6,1:3)+GradPhi(7,1:3)+GradPhi(8,1:3))

      GradPhi(5,1:3) = 27.0d0*GradPhi(5,1:3)

      GradPhi(6,1:3) = 27.0d0*GradPhi(6,1:3)

      GradPhi(7,1:3) = 27.0d0*GradPhi(7,1:3)

      GradPhi(8,1:3) = 27.0d0*GradPhi(8,1:3)


      err = OK()
      return
      end subroutine P1PLUSGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1PLUSHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0 

! CALCUL dG HESSIEN DE LA BULLE AUX POINTS DE Point AVEC UNE DIFFERENCE
! CENTREE
      HesPhi= 0.0d0

      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      HesPhi(5,1,1) = -2.0d0*eta
      HesPhi(5,1,2) = -2.0d0*xi - 2.0d0*eta - zeta
      HesPhi(5,1,3) = -eta

      HesPhi(5,2,1) = HesPhi(5,1,2) ! PAR SYMETRIE 
      HesPhi(5,2,2) = -2.0d0*xi
      HesPhi(5,2,3) = -xi

      HesPhi(5,3,1) = HesPhi(5,1,3) ! PAR SYMETRIE
      HesPhi(5,3,2) = HesPhi(5,2,3) ! PAR SYMETRIE
      HesPhi(5,3,3) = 0.0d0

      HesPhi(6,1,1) = -2.0d0*zeta
      HesPhi(6,1,2) = -zeta
      HesPhi(6,1,3) = 1.0d0 - 2.0d0*xi - eta - 2.0d0*zeta

      HesPhi(6,2,1) = HesPhi(6,1,2) ! PAR SYMETRIE 
      HesPhi(6,2,2) = 0.0d0
      HesPhi(6,2,3) = -xi

      HesPhi(6,3,1) = HesPhi(6,1,3) ! PAR SYMETRIE
      HesPhi(6,3,2) = HesPhi(6,2,3) ! PAR SYMETRIE
      HesPhi(6,3,3) = -2.0d0*xi

      HesPhi(7,1,1) = 0.0d0
      HesPhi(7,1,2) = zeta
      HesPhi(7,1,3) = eta

      HesPhi(7,2,1) = HesPhi(7,1,2) ! PAR SYMETRIE 
      HesPhi(7,2,2) = 0.0d0
      HesPhi(7,2,3) = xi

      HesPhi(7,3,1) = HesPhi(7,1,3) ! PAR SYMETRIE
      HesPhi(7,3,2) = HesPhi(7,2,3) ! PAR SYMETRIE
      HesPhi(7,3,3) = 0.0d0

      HesPhi(8,1,1) = 0.0d0
      HesPhi(8,1,2) = -zeta
      HesPhi(8,1,3) = -eta

      HesPhi(8,2,1) = HesPhi(8,1,2) ! PAR SYMETRIE 
      HesPhi(8,2,2) = -2.0d0*zeta
      HesPhi(8,2,3) = 1.0d0 - xi - 2.0d0*eta - 2.0d0*zeta

      HesPhi(8,3,1) = HesPhi(8,1,3) ! PAR SYMETRIE
      HesPhi(8,3,2) = HesPhi(8,2,3) ! PAR SYMETRIE
      HesPhi(8,3,3) = -2.0d0*eta

! CORRECTIONS
      HesPhi(1,1:3,1:3) = HesPhi(1,1:3,1:3)
     &   - 9.0d0*(HesPhi(5,1:3,1:3)+HesPhi(6,1:3,1:3)+HesPhi(8,1:3,1:3))

      HesPhi(2,1:3,1:3) = HesPhi(2,1:3,1:3)
     &   - 9.0d0*(HesPhi(5,1:3,1:3)+HesPhi(6,1:3,1:3)+HesPhi(7,1:3,1:3))

      HesPhi(3,1:3,1:3) = HesPhi(3,1:3,1:3)
     &   - 9.0d0*(HesPhi(5,1:3,1:3)+HesPhi(7,1:3,1:3)+HesPhi(8,1:3,1:3))

      HesPhi(4,1:3,1:3) = HesPhi(4,1:3,1:3)
     &   - 9.0d0*(HesPhi(6,1:3,1:3)+HesPhi(7,1:3,1:3)+HesPhi(8,1:3,1:3))

      HesPhi(5,1:3,1:3) = 27.0d0*HesPhi(5,1:3,1:3)

      HesPhi(6,1:3,1:3) = 27.0d0*HesPhi(6,1:3,1:3)

      HesPhi(7,1:3,1:3) = 27.0d0*HesPhi(7,1:3,1:3)

      HesPhi(8,1:3,1:3) = 27.0d0*HesPhi(8,1:3,1:3)

      err = OK()
      return 
      end subroutine P1PLUSHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1PLUSPLUS(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err 

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      Phi(1) = 1.0d0 - xi - eta - zeta
      Phi(2) = xi
      Phi(3) = eta
      Phi(4) = zeta
      Phi(5) = Phi(1)*Phi(2)*Phi(3)
      Phi(6) = Phi(1)*Phi(2)*Phi(4)
      Phi(7) = Phi(2)*Phi(3)*Phi(4)
      Phi(8) = Phi(1)*Phi(3)*Phi(4)
      Phi(9) = Phi(1)*Phi(2)*Phi(3)*Phi(4)

! CORRECTIONS
      Phi(1) = Phi(1)-9.0d0*(Phi(5)+Phi(6)+Phi(8)) + 44.0d0*Phi(9)
      Phi(2) = Phi(2)-9.0d0*(Phi(5)+Phi(6)+Phi(7)) + 44.0d0*Phi(9)
      Phi(3) = Phi(3)-9.0d0*(Phi(5)+Phi(7)+Phi(8)) + 44.0d0*Phi(9)
      Phi(4) = Phi(4)-9.0d0*(Phi(6)+Phi(7)+Phi(8)) + 44.0d0*Phi(9)
      Phi(5) = 27.0d0*Phi(5) - 108d0*Phi(9) 
      Phi(6) = 27.0d0*Phi(6) - 108d0*Phi(9) 
      Phi(7) = 27.0d0*Phi(7) - 108d0*Phi(9) 
      Phi(8) = 27.0d0*Phi(8) - 108d0*Phi(9) 
      Phi(9) = 256.0d0*Phi(9)

      err = OK()
      return
      end subroutine P1PLUSPLUS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1PLUSPLUSGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:),intent(out)           :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      GradPhi(1,1) = -1.0d0
      GradPhi(1,2) = -1.0d0
      GradPhi(1,3) = -1.0d0

      GradPhi(2,1) =  1.0d0
      GradPhi(2,2) =  0.0d0
      GradPhi(2,3) =  0.0d0

      GradPhi(3,1) =  0.0d0
      GradPhi(3,2) =  1.0d0
      GradPhi(3,3) =  0.0d0

      GradPhi(4,1) =  0.0d0
      GradPhi(4,2) =  0.0d0
      GradPhi(4,3) =  1.0d0

      GradPhi(5,1) = eta*(1.0d0 - 2.0d0*xi - eta - zeta)
      GradPhi(5,2) =  xi*(1.0d0 -xi - 2.0d0*eta - zeta)
      GradPhi(5,3) = -xi*eta

      GradPhi(6,1) = zeta*(1.0d0 - 2.0d0*xi - eta - zeta)
      GradPhi(6,2) =  -xi*zeta
      GradPhi(6,3) =   xi*(1.0d0 - xi - eta - 2.0d0*zeta)

      GradPhi(7,1) =  eta*zeta
      GradPhi(7,2) =   xi*zeta
      GradPhi(7,3) =   xi*eta

      GradPhi(8,1) =  -eta*zeta
      GradPhi(8,2) =  zeta*(1.0d0 - xi - 2.0d0*eta - zeta)
      GradPhi(8,3) =   eta*(1.0d0 - xi - eta - 2.0d0*zeta)

      GradPhi(9,1) = eta*zeta*(1.0d0-2.0d0*xi-eta-zeta)
      GradPhi(9,2) =  xi*zeta*(1.0d0-xi-2.0d0*eta-zeta)
      GradPhi(9,3) =  xi*eta*(1.0d0-xi-eta-2.0d0*zeta)

! CORRECTIONS
      GradPhi(1,1:3) = GradPhi(1,1:3)
     &            - 9.0d0*(GradPhi(5,1:3)+GradPhi(6,1:3)+GradPhi(8,1:3))
     &            + 44.0d0*GradPhi(9,1:3)

      GradPhi(2,1:3) = GradPhi(2,1:3)
     &            - 9.0d0*(GradPhi(5,1:3)+GradPhi(6,1:3)+GradPhi(7,1:3))
     &            + 44.0d0*GradPhi(9,1:3)

      GradPhi(3,1:3) = GradPhi(3,1:3)
     &            - 9.0d0*(GradPhi(5,1:3)+GradPhi(7,1:3)+GradPhi(8,1:3))
     &            + 44.0d0*GradPhi(9,1:3)

      GradPhi(4,1:3) = GradPhi(4,1:3)
     &            - 9.0d0*(GradPhi(6,1:3)+GradPhi(7,1:3)+GradPhi(8,1:3))
     &            + 44.0d0*GradPhi(9,1:3)

      GradPhi(5,1:3) = 27.0d0*GradPhi(5,1:3) - 108.0d0*GradPhi(9,1:3)

      GradPhi(6,1:3) = 27.0d0*GradPhi(6,1:3) - 108.0d0*GradPhi(9,1:3)

      GradPhi(7,1:3) = 27.0d0*GradPhi(7,1:3) - 108.0d0*GradPhi(9,1:3)

      GradPhi(8,1:3) = 27.0d0*GradPhi(8,1:3) - 108.0d0*GradPhi(9,1:3)

      GradPhi(9,1:3) = 256.0d0*GradPhi(9,1:3)

      err = OK()
      return
      end subroutine P1PLUSPLUSGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1PLUSPLUSHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! CALCUL dG HESSIEN DE LA BULLE AUX POINTS DE Point AVEC UNE DIFFERENCE
! CENTREE
      HesPhi= 0.0d0

      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      HesPhi(5,1,1) = -2.0d0*eta
      HesPhi(5,1,2) = -2.0d0*xi - 2.0d0*eta - zeta
      HesPhi(5,1,3) = -eta

      HesPhi(5,2,1) = HesPhi(5,1,2) ! PAR SYMETRIE 
      HesPhi(5,2,2) = -2.0d0*xi
      HesPhi(5,2,3) = -xi

      HesPhi(5,3,1) = HesPhi(5,1,3) ! PAR SYMETRIE
      HesPhi(5,3,2) = HesPhi(5,2,3) ! PAR SYMETRIE
      HesPhi(5,3,3) = 0.0d0

      HesPhi(6,1,1) = -2.0d0*zeta
      HesPhi(6,1,2) = -zeta
      HesPhi(6,1,3) = 1.0d0 - 2.0d0*xi - eta - 2.0d0*zeta

      HesPhi(6,2,1) = HesPhi(6,1,2) ! PAR SYMETRIE 
      HesPhi(6,2,2) = 0.0d0
      HesPhi(6,2,3) = -xi

      HesPhi(6,3,1) = HesPhi(6,1,3) ! PAR SYMETRIE
      HesPhi(6,3,2) = HesPhi(6,2,3) ! PAR SYMETRIE
      HesPhi(6,3,3) = -2.0d0*xi

      HesPhi(7,1,1) = 0.0d0
      HesPhi(7,1,2) = zeta
      HesPhi(7,1,3) = eta

      HesPhi(7,2,1) = HesPhi(7,1,2) ! PAR SYMETRIE 
      HesPhi(7,2,2) = 0.0d0
      HesPhi(7,2,3) = xi

      HesPhi(7,3,1) = HesPhi(7,1,3) ! PAR SYMETRIE
      HesPhi(7,3,2) = HesPhi(7,2,3) ! PAR SYMETRIE
      HesPhi(7,3,3) = 0.0d0

      HesPhi(8,1,1) = 0.0d0
      HesPhi(8,1,2) = -zeta
      HesPhi(8,1,3) = -eta

      HesPhi(8,2,1) = HesPhi(8,1,2) ! PAR SYMETRIE 
      HesPhi(8,2,2) = -2.0d0*zeta
      HesPhi(8,2,3) = 1.0d0 - xi - 2.0d0*eta - 2.0d0*zeta

      HesPhi(8,3,1) = HesPhi(8,1,3) ! PAR SYMETRIE
      HesPhi(8,3,2) = HesPhi(8,2,3) ! PAR SYMETRIE
      HesPhi(8,3,3) = -2.0d0*eta


      HesPhi(9,1,1) = -2.0d0*eta*zeta
      HesPhi(9,1,2) = zeta*(1.0d0 - 2.0d0*xi - 2.0d0*eta - zeta)
      HesPhi(9,1,3) = zeta*(1.0d0 - 2.0d0*xi - eta - 2.0d0*zeta)

      HesPhi(9,2,1) = HesPhi(9,1,2) ! PAR SYMETRIE 
      HesPhi(9,2,2) = -2.0d0*xi*zeta
      HesPhi(9,2,3) = xi*(1.0d0 - xi - 2.0d0*eta - 2.0d0*zeta)

      HesPhi(9,3,1) = HesPhi(9,1,3) ! PAR SYMETRIE
      HesPhi(9,3,2) = HesPhi(9,2,3) ! PAR SYMETRIE
      HesPhi(9,3,3) = -2.0d0*xi*eta


! CORRECTIONS
      HesPhi(1,1:3,1:3) = HesPhi(1,1:3,1:3)
     &   - 9.0d0*(HesPhi(5,1:3,1:3)+HesPhi(6,1:3,1:3)+HesPhi(8,1:3,1:3))
     &   + 44.0d0*HesPhi(9,1:3,1:3)

      HesPhi(2,1:3,1:3) = HesPhi(2,1:3,1:3)
     &   - 9.0d0*(HesPhi(5,1:3,1:3)+HesPhi(6,1:3,1:3)+HesPhi(7,1:3,1:3))
     &   + 44.0d0*HesPhi(9,1:3,1:3)

      HesPhi(3,1:3,1:3) = HesPhi(3,1:3,1:3)
     &   - 9.0d0*(HesPhi(5,1:3,1:3)+HesPhi(7,1:3,1:3)+HesPhi(8,1:3,1:3))
     &   + 44.0d0*HesPhi(9,1:3,1:3)

      HesPhi(4,1:3,1:3) = HesPhi(4,1:3,1:3)
     &   - 9.0d0*(HesPhi(6,1:3,1:3)+HesPhi(7,1:3,1:3)+HesPhi(8,1:3,1:3))
     &   + 44.0d0*HesPhi(9,1:3,1:3)

      HesPhi(5,1:3,1:3) = 27.0d0*HesPhi(5,1:3,1:3) - 
     &                    108.0d0*HesPhi(9,1:3,1:3)

      HesPhi(6,1:3,1:3) = 27.0d0*HesPhi(6,1:3,1:3) -
     &                    108.0d0*HesPhi(9,1:3,1:3)

      HesPhi(7,1:3,1:3) = 27.0d0*HesPhi(7,1:3,1:3) -
     &                    108.0d0*HesPhi(9,1:3,1:3)

      HesPhi(8,1:3,1:3) = 27.0d0*HesPhi(8,1:3,1:3) -
     &                    108.0d0*HesPhi(9,1:3,1:3)

      HesPhi(9,1:3,1:3) = 256.0d0*HesPhi(9,1:3,1:3)

      err = OK()
      return 
      end subroutine P1PLUSPLUSHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P2PLUS(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err 

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0
 
! INITIALISATION DES FONCTIONS D'INTERPOLATION
      xi    = x(1)                                                 
      eta   = x(2)                                                 
      zeta  = x(3)                                                 

      phi(1) =    1.0d0 - xi - eta - zeta
      
      phi(2) =    xi
      
      phi(3) =    eta
      
      phi(4) =    zeta
      
      phi(15) =   256.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta
      
      phi(11) =   27.0d0*(1.0d0 - xi - eta - zeta)*xi*eta  - 
     &            108.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta
      
      phi(12) =   27.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta - 
     &            108.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta
      
      phi(13) =   27.0d0*xi*eta*zeta - 
     &            108.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta
      
      phi(14) =   27.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta - 
     &            108.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta
      
      phi(5) =    4.0d0*(1.0d0 - xi - eta - zeta)*xi - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*xi*eta + 
     &            32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta
      
      phi(6) =    4.0d0*xi*eta - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*xi*eta+ 
     &            32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta - 
     &            12.0d0*xi*eta*zeta
      
      phi(7) =    4.0d0*(1.0d0 - xi - eta - zeta)*eta - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*xi*eta+ 
     &            32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      phi(8) =    4.0d0*(1.0d0 - xi - eta - zeta)*zeta - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta + 
     &            32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      phi(9) =    4.0d0*xi*zeta - 
     &            12.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta +
     &            32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta - 
     &            12.0d0*xi*eta*zeta
      
      phi(10) =   4.0d0*eta*zeta - 12.0d0*xi*eta*zeta + 
     &            32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta -
     &            12.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      phi(1) =    1.0d0 - xi - eta - zeta - 
     &            2.0d0*(1.0d0 - xi - eta - zeta)*xi +
     &            3.0d0*(1.0d0 - xi - eta - zeta)*xi*eta - 
     &            4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta +
     &            3.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta - 
     &            2.0d0*(1.0d0 - xi - eta - zeta)*eta +
     &            3.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta - 
     &            2.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      phi(2) =    xi - 
     &            2.0d0*(1.0d0 - xi - eta - zeta)*xi + 
     &            3.0d0*(1.0d0 - xi - eta - zeta)*xi*eta -
     &            4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta + 
     &            3.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta -
     &            2.0d0*xi*eta + 
     &            3.0d0*xi*eta*zeta - 
     &            2.0d0*xi*zeta
      
      phi(3) =    eta - 
     &            2.0d0*xi*eta + 
     &            3.0d0*(1.0d0 - xi - eta - zeta)*xi*eta -
     &            4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta + 
     &            3.0d0*xi*eta*zeta - 
     &            2.0d0*(1.0d0 - xi - eta - zeta)*eta + 
     &            3.0d0*(1 - xi - eta - zeta)*eta*zeta -
     &            2.0d0*eta*zeta
      
      phi(4) =     zeta - 
     &            2.0d0*(1.0d0 - xi - eta - zeta)*zeta +
     &            3.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta - 
     &            4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta*zeta +
     &            3.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta - 
     &            2.0d0*xi*zeta + 
     &            3.0d0*xi*eta*zeta - 
     &            2.0d0*eta*zeta

      err = OK()
      return
      end subroutine P2PLUS
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P2PLUSGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:),intent(out)           :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! EVALUATION DES GRADIENTS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      GradPhi(1,1) =    -3.0d0 
     &                  + 4.0d0*xi 
     &                  + 4.0d0*eta 
     &                  + 4.0d0*zeta 
     &                  - 3.0d0*xi*eta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta 
     &                  - 3.0d0*xi*zeta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*zeta 
     &                  - 3.0d0*eta*zeta

      GradPhi(1,2) =    -3.0d0 
     &                  + 4.0d0*xi 
     &                  - 3.0d0*xi*eta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  - 3.0d0*xi*zeta 
     &                  + 4.0d0*eta 
     &                  + 4.0d0*zeta 
     &                  - 3.0d0*eta*zeta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      GradPhi(1,3) =    -3.0d0 
     &                  + 4.0d0*xi 
     &                  - 3.0d0*xi*eta 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  - 3.0d0*xi*zeta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*xi
     &                  + 4.0d0*eta 
     &                  - 3.0d0*eta*zeta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 4.0d0*zeta
      
      
      GradPhi(2,1) =    -1.0d0 
     &                  + 4.0d0*xi
     &                  - 3.0d0*xi*eta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta 
     &                  - 3.0d0*xi*zeta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*zeta 
     &                  + 3.0d0*eta*zeta
      
      GradPhi(2,2) =    -3.0d0*xi*eta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta
      
      GradPhi(2,3) =     4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  - 3.0d0*xi*zeta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      
      GradPhi(3,1) =    -3.0d0*xi*eta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      GradPhi(3,2) =    -1.0d0 
     &                  - 3.0d0*xi*eta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  + 3.0d0*xi*zeta 
     &                  + 4.0d0*eta 
     &                  - 3.0d0*eta*zeta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      GradPhi(3,3) =    4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  - 3.0d0*eta*zeta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      
      GradPhi(4,1) =    -3.0d0*xi*zeta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*zeta 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      GradPhi(4,2) =    4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  - 3.0d0*eta*zeta
     &                  + 3.0d0*(1 - xi - eta - zeta)*zeta
      
      GradPhi(4,3) =    -1.0d0 
     &                  + 4.0d0*zeta 
     &                  - 3.0d0*xi*zeta
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 4.0d0*xi*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  - 3.0d0*eta*zeta 
     &                  + 3.0d0*(1.0d0 - xi - eta - zeta)*eta
     &                  + 3.0d0*xi*eta
      
      
      GradPhi(5,1) =    -8.0d0*xi 
     &                  + 4.0d0 
     &                  - 4.0d0*eta 
     &                  - 4.0d0*zeta 
     &                  + 12.0d0*xi*eta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta 
     &                  + 12.0d0*xi*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      GradPhi(5,2) =    -4.0d0*xi 
     &                  + 12.0d0*xi*eta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  + 12.0d0*xi*zeta
      
      GradPhi(5,3) =    -4.0d0*xi 
     &                  + 12.0d0*xi*eta
     &                  - 32.0d0*xi*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  + 12.0d0*xi*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      
      GradPhi(6,1) =    4.0d0*eta 
     &                  + 12.0d0*xi*eta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta 
     &                  - 12.0d0*eta*zeta
      
      GradPhi(6,2) =    4.0d0*xi 
     &                  + 12.0d0*xi*eta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  - 12.0d0*xi*zeta
      
      GradPhi(6,3) =    -32.0d0*xi*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta
      
      
      GradPhi(7,1) =    -4.0d0* eta 
     &                  + 12.0d0*xi*eta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 32.0d0* xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta 
     &                  + 12.0d0*eta*zeta
      
      GradPhi(7,2) =    -8.0d0*eta 
     &                  + 4.0d0 
     &                  - 4.0d0*xi
     &                  - 4.0d0*zeta + 12.0d0*xi*eta 
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  + 12.0d0*eta*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      GradPhi(7,3) =    -4.0d0*eta 
     &                  + 12.0d0*xi*eta 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  + 12.0d0*eta*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      

      GradPhi(8,1) =    -4.0d0*zeta 
     &                  + 12.0d0*xi*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*zeta 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta 
     &                  + 12.0d0*eta*zeta
      
      GradPhi(8,2) =    -4.0d0*zeta 
     &                  + 12.0d0*xi*zeta
     &                  - 32.0d0*xi*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  + 12.0d0*eta*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      GradPhi(8,3) =    -8.0d0*zeta 
     &                  + 4.0d0 
     &                  - 4.0d0*xi 
     &                  - 4.0d0*eta 
     &                  + 12.0d0*xi*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  + 12.0d0*eta*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      
      GradPhi(9,1) =    4.0d0*zeta 
     &                  + 12.0d0*xi*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*zeta 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta 
     &                  - 12.0d0*eta*zeta
      
      GradPhi(9,2) =    -32.0d0*xi*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta
      
      GradPhi(9,3) =    4.0d0*xi 
     &                  + 12.0d0*xi*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  - 12.0d0*xi*eta
      
      

      GradPhi(10,1) =   -32.0d0*xi*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      GradPhi(10,2) =   4.0d0*zeta 
     &                  - 12.0d0*xi*zeta
     &                  - 32.0d0*xi*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta 
     &                  + 12.0d0*eta*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      GradPhi(10,3) =   4.0d0*eta 
     &                  - 12.0d0*xi*eta 
     &                  - 32.0d0*xi*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi*eta 
     &                  + 12.0d0*eta*zeta
     &                  - 12.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      
      GradPhi(11,1) =   -27.0d0*xi*eta 
     &                  + 27.0d0*(1.0d0 - xi - eta - zeta)*eta
     &                  + 108.0d0*xi*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      GradPhi(11,2) =   -27.0d0*xi*eta
     &                  + 27.0d0*(1 - xi - eta - zeta)*xi 
     &                  + 108.0d0*xi*eta*zeta
     &                  - 108.0d0*(1 - xi - eta - zeta)*xi*zeta
      
      GradPhi(11,3) =   -27.0d0*xi*eta 
     &                  + 108.0d0*xi*eta*zeta 
     &                  - 108.0d0*(1 - xi - eta - zeta)*xi*eta
      
      

      GradPhi(12,1) =   -27.0d0*xi*zeta 
     &                  + 27.0d0*(1.0d0 - xi - eta - zeta)*zeta 
     &                  + 108.0d0*xi*eta*zeta
     &                  - 108.0d0*(1 - xi - eta - zeta)*eta*zeta
      
      GradPhi(12,2) =   -27.0d0*xi*zeta 
     &                  + 108.0d0*xi*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta
      
      GradPhi(12,3) =   -27.0d0*xi*zeta 
     &                  + 27.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 108.0d0*xi*eta*zeta
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi*eta
      
      
      GradPhi(13,1) =   27.0d0*eta*zeta 
     &                  + 108.0d0*xi*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      GradPhi(13,2) =   27.0d0*xi*zeta 
     &                  + 108.0d0*xi*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta
      
      GradPhi(13,3) =   27.0d0*xi*eta 
     &                  + 108.0d0*xi*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi*eta
      
      
      GradPhi(14,1) =   -27.0d0*eta*zeta 
     &                  + 108.0d0*xi*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      GradPhi(14,2) =   -27.0d0*eta*zeta 
     &                  + 27.0d0*(1.0d0 - xi - eta - zeta)*zeta 
     &                  + 108.0d0*xi*eta*zeta
     &                  - 108.0d0*(1 - xi - eta - zeta)*xi*zeta
      
      GradPhi(14,3) =   -27.0d0*eta*zeta
     &                  + 27.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 108.0d0*xi*eta*zeta
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi*eta
      
      
      GradPhi(15,1) =   -256.0d0*xi*eta*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*eta*zeta
      
      GradPhi(15,2) =   -256.0d0*xi*eta*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*xi*zeta
      
      GradPhi(15,3) =   -256.0d0*xi*eta*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*xi*eta
 
      err = OK()
      return
      end subroutine P2PLUSGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P2PLUSHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:),intent(out)        :: HesPhi
      integer, intent(out)                                 :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! CALCUL DES HESSIENS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      HesPhi(1,1,1) =   4.0d0 
     &                  - 6.0d0*eta 
     &                  + 8.0d0*eta*zeta 
     &                  - 6.0d0*zeta
      
      HesPhi(1,1,2) =   7.0d0 
     &                  - 6.0d0*xi 
     &                  - 6.0d0*eta 
     &                  - 9.0d0*zeta
     &                  + 4.0d0*xi*zeta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(1,1,3) =   7.0d0 
     &                  - 9.0d0*eta
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 6.0d0*xi 
     &                  - 6.0d0*zeta 
      
      
      HesPhi(1,2,1) =   7.0d0
     &                  - 6.0d0*xi 
     &                  - 6.0d0*eta 
     &                  - 9.0d0*zeta 
     &                  + 4.0d0*xi*zeta 
     &                  + 4.0d0*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(1,2,2) =   -6.0d0*xi 
     &                  + 8.0d0*xi*zeta 
     &                  + 4.0d0 
     &                  - 6.0d0*zeta
      
      HesPhi(1,2,3) =   -9.0d0*xi
     &                  + 4.0d0*xi*eta
     &                  + 4.0d0*xi*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 7.0d0 
     &                  - 6.0d0*eta 
     &                  - 6.0d0*zeta 
      
      
      HesPhi(1,3,1) =   7.0d0 
     &                  - 9.0d0*eta 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 6.0d0*xi
     &                  - 6.0d0*zeta
      
      HesPhi(1,3,2) =   -9.0d0*xi 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*xi*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 7.0d0
     &                  - 6.0d0*eta 
     &                  - 6.0d0*zeta
      
      HesPhi(1,3,3) =   8.0d0*xi*eta 
     &                  - 6.0d0*xi 
     &                  - 6.0d0*eta 
     &                  + 4.0d0 
      
      
      HesPhi(2,1,1) =   4.0d0 
     &                  - 6.0d0*eta 
     &                  + 8.0d0*eta*zeta 
     &                  - 6.0d0*zeta
      
      HesPhi(2,1,2) =   -6.0d0*xi 
     &                  - 6.0d0*eta 
     &                  + 3.0d0 
     &                  - 3.0d0*zeta 
     &                  + 4.0d0*xi*zeta
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(2,1,3) =   -3.0d0*eta 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 6.0d0*xi 
     &                  - 6.0d0*zeta 
     &                  + 3.0d0 
      
      
      HesPhi(2,2,1) =   -6.0d0*xi 
     &                  - 6.0d0*eta 
     &                  + 3.0d0
     &                  - 3.0d0*zeta
     &                  + 4.0d0*xi*zeta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(2,2,2) =   -6.0d0*xi 
     &                  + 8.0d0*xi*zeta
      
      HesPhi(2,2,3) =   -3.0d0*xi 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*xi*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      
      HesPhi(2,3,1) =   -3.0d0*eta 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 6.0d0*xi
     &                  - 6.0d0*zeta 
     &                  + 3.0d0
      
      HesPhi(2,3,2) =   -3.0d0*xi 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*xi*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(2,3,3) =   8.0d0*xi*eta 
     &                  - 6.0d0*xi 
      
      
      
      
      HesPhi(3,1,1) =   -6.0d0*eta 
     &                  + 8.0d0*eta*zeta
      
      HesPhi(3,1,2) =   -6.0d0*xi 
     &                  - 6.0d0*eta 
     &                  + 3.0d0 
     &                  - 3.0d0*zeta
     &                  + 4.0d0*xi*zeta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(3,1,3) =   -3.0d0*eta 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(3,2,1) =   -6.0d0*xi
     &                  - 6.0d0*eta 
     &                  + 3.0d0 
     &                  - 3.0d0*zeta 
     &                  + 4.0d0*xi*zeta 
     &                  + 4.0d0*eta*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(3,2,2) =   -6.0d0*xi 
     &                  + 8.0d0*xi*zeta 
     &                  + 4.0d0 
     &                  - 6.0d0*zeta
      
      HesPhi(3,2,3) =   -3.0d0*xi
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*xi*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 6.0d0*eta 
     &                  - 6.0d0*zeta 
     &                  + 3.0d0 
      
      
      HesPhi(3,3,1) =   -3.0d0*eta 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(3,3,2) =   -3.0d0*xi
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*xi*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 6.0d0*eta 
     &                  - 6.0d0*zeta 
     &                  + 3.0d0
      
      HesPhi(3,3,3) =   8.0d0*xi*eta 
     &                  - 6.0d0*eta 
      
      
      
      
      
      HesPhi(4,1,1) =   -6.0d0*zeta 
     &                  + 8.0d0*eta*zeta
      
      HesPhi(4,1,2) =   -3.0d0*zeta 
     &                  + 4.0d0*xi*zeta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(4,1,3) =   -3.0d0*eta
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 6.0d0*xi 
     &                  - 6.0d0*zeta 
     &                  + 3.0d0 
      
      
      HesPhi(4,2,1) =   -3.0d0*zeta 
     &                  + 4.0d0*xi*zeta 
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(4,2,2) =   8.0d0*xi*zeta 
     &                  - 6.0d0*zeta
      
      HesPhi(4,2,3) =   -3.0d0*xi 
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*xi*zeta
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 6.0d0*eta - 6.0d0*zeta 
     &                  + 3.0d0 
      
      
      HesPhi(4,3,1) =   -3.0d0*eta 
     &                  + 4.0d0*xi*eta
     &                  + 4.0d0*eta*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  - 6.0d0*xi 
     &                  - 6.0d0*zeta 
     &                  + 3.0d0
      
      HesPhi(4,3,2) =   -3.0d0*xi
     &                  + 4.0d0*xi*eta 
     &                  + 4.0d0*xi*zeta 
     &                  - 4.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  - 6.0d0*eta - 6.0d0*zeta 
     &                  + 3.0d0
      
      HesPhi(4,3,3) =   8.0d0*xi*eta 
     &                  - 6.0d0*xi 
     &                  - 6.0d0*eta 
     &                  + 4.0d0 
      
      
      
      
      
      HesPhi(5,1,1) =   -8.0d0 
     &                  + 24.0d0*eta 
     &                  - 64.0d0*eta*zeta 
     &                  + 24.0d0*zeta
      
      HesPhi(5,1,2) =   -16.0d0
     &                  + 24.0d0*xi 
     &                  + 24.0d0*eta 
     &                  + 24.0d0*zeta 
     &                  - 32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(5,1,3) =   -16.0d0 
     &                  + 24.0d0*eta 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*zeta 
      
      
      HesPhi(5,2,1) =   -16.0d0 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*eta
     &                  + 24.0d0*zeta 
     &                  - 32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(5,2,2) =   24.0d0*xi 
     &                  - 64.0d0*xi*zeta
      
      HesPhi(5,2,3) =   24.0d0*xi 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
      
      
      HesPhi(5,3,1) =   -16.0d0 
     &                  + 24.0d0*eta
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*zeta
      
      HesPhi(5,3,2) =   24.0d0*xi 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(5,3,3) =   -64.0d0*xi*eta
     &                  + 24.0d0*xi 
      
      
      
      
      
      HesPhi(6,1,1) =   24.0d0*eta 
     &                  - 64.0d0*eta*zeta
      
      HesPhi(6,1,2) =   -8.0d0 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*eta
     &                  - 32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(6,1,3) =   -32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(6,2,1) =   -8.0d0 
     &                  + 24.0d0*xi
     &                  + 24.0d0*eta 
     &                  - 32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(6,2,2) =   24.0d0*xi 
     &                  - 64.0d0*xi*zeta
      
      HesPhi(6,2,3) =   -32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
      
      
      HesPhi(6,3,1) =   -32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(6,3,2) =   -32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(6,3,3) =   -64.0d0*xi*eta 
      
      
      
      
      
      HesPhi(7,1,1) =   24.0d0*eta 
     &                  - 64.0d0*eta*zeta
      
      HesPhi(7,1,2) =   -16.0d0 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*eta 
     &                  + 24.0d0*zeta 
     &                  - 32.0d0*xi*zeta
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(7,1,3) =   24.0d0*eta 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(7,2,1) =   -16.0d0
     &                  + 24.0d0*xi 
     &                  + 24.0d0*eta 
     &                  + 24.0d0*zeta 
     &                  - 32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(7,2,2) =   -8.0d0 
     &                  + 24.0d0*xi 
     &                  - 64.0d0*xi*zeta 
     &                  + 24.0d0*zeta
      
      HesPhi(7,2,3) =   -16.0d0
     &                  + 24.0d0*xi 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 24.0d0*eta
     &                  + 24.0d0*zeta 
      
      
      HesPhi(7,3,1) =   24.0d0*eta 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(7,3,2) =   -16.0d0 
     &                  + 24.0d0*xi
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 24.0d0*eta 
     &                  + 24.0d0*zeta
      
      HesPhi(7,3,3) =   -64.0d0*xi*eta 
     &                  + 24.0d0*eta 
     
      
      
      HesPhi(8,1,1) =   24.0d0*zeta 
     &                  - 64.0d0*eta*zeta
      
      HesPhi(8,1,2) =   24.0d0*zeta 
     &                  - 32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(8,1,3) =   -16.0d0
     &                  + 24.0d0*eta 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 24.0d0*xi
     &                  + 24.0d0*zeta 
      
      
      HesPhi(8,2,1) =   24.0d0*zeta 
     &                  - 32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(8,2,2) =   -64.0d0*xi*zeta 
     &                  + 24.0d0*zeta
      
      HesPhi(8,2,3) =   -16.0d0 
     &                  + 24.0d0*xi 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 24.0d0*eta 
     &                  + 24.0d0*zeta 
      
      
      HesPhi(8,3,1) =   -16.0d0 
     &                  + 24.0d0*eta
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*zeta
      
      HesPhi(8,3,2) =   -16.0d0 
     &                  + 24.0d0*xi 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 24.0d0*eta
     &                  + 24.0d0*zeta
      
      HesPhi(8,3,3) =   -8.0d0 
     &                  + 24.0d0*xi 
     &                  - 64.0d0*xi*eta 
     &                  + 24.0d0*eta 
      
      
      
      
      HesPhi(9,1,1) =   24.0d0*zeta 
     &                  - 64.0d0*eta*zeta
      
      HesPhi(9,1,2) =   -32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(9,1,3) =   -8.0d0 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*zeta 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      
      HesPhi(9,2,1) =   -32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(9,2,2) =   -64.0d0*xi*zeta
      
      HesPhi(9,2,3) =   -32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
      
      
      HesPhi(9,3,1) =   -8.0d0 
     &                  + 24.0d0*xi 
     &                  + 24.0d0*zeta - 32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(9,3,2) =   -32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(9,3,3) =   -64.0d0*xi*eta 
     &                  + 24.0d0*xi 
      
      
      
      
      
      HesPhi(10,1,1) =  -64.0d0*eta*zeta
      
      HesPhi(10,1,2) =  -32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(10,1,3) =  -32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(10,2,1) =  -32.0d0*xi*zeta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(10,2,2) =  -64.0d0*xi*zeta 
     &                  + 24.0d0*zeta
      
      HesPhi(10,2,3) =  -8.0d0 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 24.0d0*eta 
     &                  + 24.0d0*zeta
      
      
      HesPhi(10,3,1) =  -32.0d0*xi*eta 
     &                  - 32.0d0*eta*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(10,3,2) =  -8.0d0 
     &                  - 32.0d0*xi*eta 
     &                  - 32.0d0*xi*zeta 
     &                  + 32.0d0*(1.0d0 - xi - eta - zeta)*xi 
     &                  + 24.0d0*eta 
     &                  + 24.0d0*zeta
      
      HesPhi(10,3,3) =  -64.0d0*xi*eta 
     &                  + 24.0d0*eta 
      
      
      
      
      
      HesPhi(11,1,1) =  -54.0d0*eta 
     &                  + 216.0d0*eta*zeta
      
      HesPhi(11,1,2) =  -54.0d0*xi 
     &                  - 54.0d0*eta 
     &                  + 27.0d0
     &                  - 27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(11,1,3) =  -27.0d0*eta 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(11,2,1) =  -54.0d0*xi 
     &                  - 54.0d0*eta 
     &                  + 27.0d0 
     &                  - 27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(11,2,2) =  -54.0d0*xi 
     &                  + 216.0d0*xi*zeta
      
      HesPhi(11,2,3) =  -27.0d0*xi 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*xi*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi 
      
      
      HesPhi(11,3,1) =  -27.0d0*eta 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(11,3,2) =  -27.0d0*xi 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*xi*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(11,3,3) =  216.0d0*xi*eta
      
      
      
      HesPhi(12,1,1) =  -54.0d0*zeta 
     &                  + 216.0d0*eta*zeta
      
      HesPhi(12,1,2) =  -27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(12,1,3) =  -54.0d0*xi 
     &                  - 54.0d0*zeta 
     &                  + 27.0d0 
     &                  - 27.0d0*eta 
     &                  + 108.0d0*xi*eta + 108.0d0*eta*zeta
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(12,2,1) =  -27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(12,2,2) =  216.0d0*xi*zeta
      
      HesPhi(12,2,3) =  -27.0d0*xi 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*xi*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      
      HesPhi(12,3,1) =  -54.0d0*xi 
     &                  - 54.0d0*zeta + 27.0d0 
     &                  - 27.0d0*eta 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*eta*zeta
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(12,3,2) =  -27.0d0*xi 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*xi*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(12,3,3) =  -54.0d0*xi 
     &                  + 216.0d0*xi*eta 
      
      
      
      
      
      HesPhi(13,1,1) =  216.0d0*eta*zeta
      
      HesPhi(13,1,2) =  27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(13,1,3) =  27.0d0*eta 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(13,2,1) =  27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(13,2,2) =  216.0d0*xi*zeta
      
      HesPhi(13,2,3) =  27.0d0*xi 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*xi*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      
      HesPhi(13,3,1) =  27.0d0*eta 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(13,3,2) =  27.0d0*xi 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*xi*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(13,3,3) =  216.0d0*xi*eta
      
          
      
      HesPhi(14,1,1) =  216.0d0*eta*zeta
      
      HesPhi(14,1,2) =  -27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(14,1,3) =  -27.0d0*eta 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(14,2,1) =  -27.0d0*zeta 
     &                  + 108.0d0*xi*zeta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(14,2,2) =  -54.0d0*zeta 
     &                  + 216.0d0*xi*zeta
      
      HesPhi(14,2,3) =  -54.0d0*eta 
     &                  - 54.0d0*zeta 
     &                  + 27.0d0 
     &                  - 27.0d0*xi 
     &                  + 108.0d0*xi*eta
     &                  + 108.0d0*xi*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi 
      
      
      HesPhi(14,3,1) =  -27.0d0*eta 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*eta*zeta 
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(14,3,2) =  -54.0d0*eta
     &                  - 54.0d0*zeta 
     &                  + 27.0d0 
     &                  - 27.0d0*xi 
     &                  + 108.0d0*xi*eta 
     &                  + 108.0d0*xi*zeta
     &                  - 108.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(14,3,3) =  -54.0d0*eta 
     &                  + 216.0d0*xi*eta 
      
      
        
      HesPhi(15,1,1) =  -512.0d0*eta*zeta
      
      HesPhi(15,1,2) =  -256.0d0*xi*zeta 
     &                  - 256.0d0*eta*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(15,1,3) =  -256.0d0*xi*eta 
     &                  - 256.0d0*eta*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*eta 
      
      
      HesPhi(15,2,1) =  -256.0d0*xi*zeta 
     &                  - 256.0d0*eta*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*zeta
      
      HesPhi(15,2,2) =  -512.0d0*xi*zeta
      
      HesPhi(15,2,3) =  -256.0d0*xi*eta 
     &                  - 256.0d0*xi*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*xi 
      
      
      HesPhi(15,3,1) =  -256.0d0*xi*eta 
     &                  - 256.0d0*eta*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*eta
      
      HesPhi(15,3,2) =  -256.0d0*xi*eta 
     &                  - 256.0d0*xi*zeta 
     &                  + 256.0d0*(1.0d0 - xi - eta - zeta)*xi
      
      HesPhi(15,3,3) =  -512.0d0*xi*eta

      err = OK()
      return 
      end subroutine P2PLUSHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine H2LAGR(x, Phi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)              :: x
      double precision, dimension(:), intent(out)             :: Phi
      integer, intent(out)                                    :: err

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0

! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      Phi(1)  = 1.0d0 - xi - eta - zeta
      Phi(2)  = xi
      Phi(3)  = eta
      Phi(4)  = zeta
      Phi(5)  = 4.0d0*(xi*(1.0d0 - xi - eta - zeta))
      Phi(6)  = 4.0d0*xi*eta
      Phi(7)  = 4.0d0*(eta*(1.0d0 - xi - eta - zeta))
      Phi(8)  = 4.0d0*(zeta*(1.0d0 - xi - eta - zeta))
      Phi(9)  = 4.0d0*xi*zeta
      Phi(10) = 4.0d0*eta*zeta

! CORRECTIONS
      Phi(1) = Phi(1) - 0.5d0*(Phi(5) + Phi(7) + Phi(8))
      Phi(2) = Phi(2) - 0.5d0*(Phi(5) + Phi(6) + Phi(9))
      Phi(3) = Phi(3) - 0.5d0*(Phi(6) + Phi(7) + Phi(10))
      Phi(4) = Phi(4) - 0.5d0*(Phi(8) + Phi(9) + Phi(10))

      err = OK()
      end subroutine H2LAGR
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine H2LAGRGrad(x, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)            :: x
      double precision,dimension(:,:), intent(out)          :: GradPhi
      integer, intent(out)                                  :: err  

! VARIABLE(S)
      double precision                          :: xi           = 0.0d0
      double precision                          :: eta          = 0.0d0
      double precision                          :: zeta         = 0.0d0


! INITIALISATION DES FONCTIONS D'INTERPOLATION AUX POINTS COORDS
      xi   = x(1)
      eta  = x(2)
      zeta = x(3)

      GradPhi(1,1)  = -1.0d0
      GradPhi(1,2)  = -1.0d0
      GradPhi(1,3)  = -1.0d0

      GradPhi(2,1)  = 1.0d0
      GradPhi(2,2)  = 0.0d0
      GradPhi(2,3)  = 0.0d0

      GradPhi(3,1)  = 0.0d0
      GradPhi(3,2)  = 1.0d0
      GradPhi(3,3)  = 0.0d0

      GradPhi(4,1)  = 0.0d0
      GradPhi(4,2)  = 0.0d0
      GradPhi(4,3)  = 1.0d0

      GradPhi(5,1)  =  4.0d0*(1.0d0 - 2.0d0*xi - eta - zeta)
      GradPhi(5,2)  = -4.0d0*xi
      GradPhi(5,3)  = -4.0d0*xi

      GradPhi(6,1)  =  4.0d0*eta
      GradPhi(6,2)  =  4.0d0*xi
      GradPhi(6,3)  =  0.0d0

      GradPhi(7,1)  = -4.0d0*eta
      GradPhi(7,2)  =  4.0d0*(1.0d0 - 2.0d0*eta - xi - zeta)
      GradPhi(7,3)  = -4.0d0*eta

      GradPhi(8,1)  = -4.0d0*zeta
      GradPhi(8,2)  = -4.0d0*zeta
      GradPhi(8,3)  =  4.0d0*(1.0d0 - 2.0d0*zeta - xi - eta)

      GradPhi(9,1)  =  4.0d0*zeta
      GradPhi(9,2)  =  0.0d0
      GradPhi(9,3)  =  4.0d0*xi

      GradPhi(10,1) =  0.0d0
      GradPhi(10,2) =  4.0d0*zeta
      GradPhi(10,3) =  4.0d0*eta

! CORRECTIONS
      GradPhi(1,1:3) = GradPhi(1,1:3) - 
     &                 0.5d0*(GradPhi(5,1:3) + 
     &                 GradPhi(7,1:3) + GradPhi(8,1:3))

      GradPhi(2,1:3) = GradPhi(2,1:3) - 
     &                 0.5d0*(GradPhi(5,1:3) + 
     &                 GradPhi(6,1:3) + GradPhi(9,1:3))

      GradPhi(3,1:3) = GradPhi(3,1:3) - 
     &                 0.5d0*(GradPhi(6,1:3) + 
     &                 GradPhi(7,1:3) + GradPhi(10,1:3))

      GradPhi(4,1:3) = GradPhi(4,1:3) - 
     &                 0.5d0*(GradPhi(8,1:3) + 
     &                 GradPhi(9,1:3) + GradPhi(10,1:3))

      err = OK()
      return
      end subroutine H2LAGRGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine H2LAGRHes(x, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:), intent(in)           :: x
      double precision,dimension(:,:,:), intent(out)       :: HesPhi
      integer, intent(out)                                 :: err 

! VARIABLE(S)

! CALCUL dG HESSIEN 
      HesPhi= 0.0d0

      HesPhi(5,1,1)  = -8.0d0
      HesPhi(5,1,2)  = -4.0d0
      HesPhi(5,1,3)  = -4.0d0
      HesPhi(5,2,1)  = -4.0d0
      HesPhi(5,3,1)  = -4.0d0

      HesPhi(6,1,2)  =  4.0d0
      HesPhi(6,2,1)  =  4.0d0

      HesPhi(7,1,2)  = -4.0d0
      HesPhi(7,2,1)  = -4.0d0
      HesPhi(7,2,2)  = -8.0d0
      HesPhi(7,2,3)  = -4.0d0
      HesPhi(7,3,2)  = -4.0d0

      HesPhi(8,1,3)  = -4.0d0
      HesPhi(8,2,3)  = -4.0d0
      HesPhi(8,3,1)  = -4.0d0
      HesPhi(8,3,2)  = -4.0d0
      HesPhi(8,3,3)  = -8.0d0

      HesPhi(9,1,3)  =  4.0d0
      HesPhi(9,3,1)  =  4.0d0

      HesPhi(10,2,3) =  4.0d0
      HesPhi(10,3,2) =  4.0d0

! CORRECTIONS
      HesPhi(1,1:3,1:3) = HesPhi(1,1:3,1:3) - 
     &                    0.5d0*(HesPhi(5,1:3,1:3) + 
     &                           HesPhi(7,1:3,1:3) + 
     &                           HesPhi(8,1:3,1:3))

      HesPhi(2,1:3,1:3) = HesPhi(2,1:3,1:3) - 
     &                    0.5d0*(HesPhi(5,1:3,1:3) + 
     &                           HesPhi(6,1:3,1:3) + 
     &                           HesPhi(9,1:3,1:3))

      HesPhi(3,1:3,1:3) = HesPhi(3,1:3,1:3) - 
     &                    0.5d0*(HesPhi(6,1:3,1:3) + 
     &                           HesPhi(7,1:3,1:3) + 
     &                           HesPhi(10,1:3,1:3))

      HesPhi(4,1:3,1:3) = HesPhi(4,1:3,1:3) - 
     &                    0.5d0*(HesPhi(8,1:3,1:3) + 
     &                           HesPhi(9,1:3,1:3) + 
     &                           HesPhi(10,1:3,1:3))

      err = OK()
      return 
      end subroutine H2LAGRHes
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNbNI(NI)
      implicit none 
! ARGUMENT(S) 
      type(NodalInterp), intent(in)                   :: NI
      
      getNbNI = NI%nbPhi
      return 
      end function getNbNI
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNIDeg(NI)
      implicit none
! ARGUMENT(S) 
      type(NodalInterp), intent(inout)               :: NI
      
      getNIDeg = NI%PhiDeg
      return 
      end function   getNIDeg
!======================================================================!
!                                                                      !
!======================================================================!
      character(len=16) function getNIType(NI)
      implicit none 
! ARGUMENT(S) 
      type(NodalInterp), intent(inout)               :: NI
      
      getNIType = trim(NI%PhiType)
      return 
      end function   getNIType      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine newNI(NI, Point, nbPoint, PhiType, err)
      implicit none 
! ARGUMENT(S) 
      type(NodalInterp), intent(inout)                      :: NI
      double precision, dimension(:,:), intent(in)          :: Point
      integer, intent(in)                                   :: nbPoint
      character(len=*), intent(in)                          :: PhiType
      integer, intent(out)                                  :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''
      integer                                   :: nbPhi
      integer                                   :: nbPts
      
! IINITIALISATION
      from = 'newNI'

! VERIFICATION 
      if(nbPoint < 1)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from, 'nbPoint < 1')
         return
      endif
      
! ALLOCATION
      nbPhi = getNbPhi(PhiType,err)
      if(err /= OK()) return 
      
      nbPts = nbPoint
      if(nbPoint == 1) nbPts = nbPoint+1

      allocate(NI%Phi(nbPhi,nbPts), stat=err)
      if(err==0) allocate(NI%GradPhi(nbPhi,3,nbPts), stat=err)
      if(err==0) allocate(NI%BkGradPhi(nbPhi,3,nbPts), stat=err)
      if(err==0) allocate(NI%HesPhi(nbPhi,3,3,nbPts),stat=err)
      if(err==0) allocate(NI%BkHesPhi(nbPhi,3,3,nbPts),stat=err)      
      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, from)
         return
      endif

! INITIALISATION
      NI%PhiType   = trim(PhiType)
      NI%nbPhi     = nbPhi
      NI%nbPoint   = nbPoint
      NI%nbPoint0  = nbPoint
      NI%PhiDeg    = getPhiDeg(PhiType,err)

      NI%INITIALIZED = .true.
      call evalNI(NI, Point, nbPoint, err)
      call evalNIGrad(NI, Point, nbPoint, err)
      call evalNIHes(NI, Point, nbPoint, err)

      err = OK()
      return
      end subroutine newNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine restrictNInbPoint(NI, nbPoint, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)                      :: NI
      integer, intent(in)                                   :: nbPoint
      integer, intent(out)                                  :: err    
      
! VERIFICATION 
      if(nbPoint > NI%nbPoint0)then 
         err = DOMAIN_ERR()
         call 
     &   WriteErrMessage(err, 'restrictNInbPoint', 'nbPoint > nbPoint0')
         return
      endif
      
      NI%nbPoint = nbPoint
      err = OK()
      return 
      end subroutine restrictNInbPoint
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine resetNInbPoint(NI, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)                      :: NI
      integer, intent(out)                                  :: err    

!  REINITIALISATION     
      NI%nbPoint = NI%nbPoint0
      
      err = OK()
      return 
      end subroutine resetNInbPoint      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getNI(NI, Phi, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)                      :: NI
      double precision,dimension(:,:),pointer,intent(out)   :: Phi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'getNI'
      message = ''
      nullify(Phi)
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      Phi => NI%Phi
      
      err = OK()
      return
      end subroutine getNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getNIGrad(NI, GradPhi, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)                      :: NI
      double precision,dimension(:,:,:),pointer,intent(out) :: GradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'getNIGrad'
      message = ''
      nullify(GradPhi)
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      GradPhi => NI%GradPhi
      
      err = OK()
      return
      end subroutine getNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getNIHes(NI, HesPhi, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)                       :: NI
      double precision,dimension(:,:,:,:),pointer,intent(out):: HesPhi
      integer, intent(out)                                   :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'getNIHes'
      message = ''
      nullify(HesPhi)
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      HesPhi => NI%HesPhi
      
      err = OK()
      return
      end subroutine getNIHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getBkNIGrad(NI, BkGradPhi, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)                      :: NI
      double precision,dimension(:,:,:),pointer,intent(out) :: BkGradPhi
      integer, intent(out)                                  :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'getBkNIGrad'
      message = ''
      nullify(BkGradPhi)
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      BkGradPhi => NI%BkGradPhi
      
      err = OK()
      return
      end subroutine getBkNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getBkNIHes(NI, BkHesPhi, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)                       :: NI
      double precision,dimension(:,:,:,:),pointer,intent(out):: BkHesPhi
      integer, intent(out)                                   :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'getNIHes'
      message = ''
      nullify(BkHesPhi)
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif      
      
! ON PASSE LA TABLE 
      BkHesPhi => NI%BkHesPhi
      
      err = OK()
      return
      end subroutine getBkNIHes      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalBkNIGrad(NI, Bk, err)
      implicit none 
! ARGUMENTS
      type(NodalInterp), intent(inout)                      :: NI
      double precision, dimension(:,:)                      :: Bk
      integer, intent(out)                                  :: err      

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalBkNIGrad'
      message = ''
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non initialise.'
         call WriteErrMessage(err, from, message)
         return
      endif         

! CORPS DE LA FONCTION
      do k = 1, NI%nbPoint
         do i = 1, NI%nbPhi
            NI%BkGradPhi(i,:,k) = NI%GradPhi(i,1,k) * Bk(:,1) 
     &                          + NI%GradPhi(i,2,k) * Bk(:,2) 
     &                          + NI%GradPhi(i,3,k) * Bk(:,3)
         enddo
      enddo
      
      err = OK()
      return
      end subroutine evalBkNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalBkNIHes(NI, Bk, err)
      implicit none 
! ARGUMENTS
      type(NodalInterp), intent(inout)                      :: NI
      double precision, dimension(:,:), intent(in)          :: Bk
      integer, intent(out)                                  :: err      

! VARIABLE(S)
      integer                                   :: k            = 0
      integer                                   :: l
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalBkNIHes'
      message = ''
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif         

! CORPS DE LA FONCTION
      do k = 1, 3
         do l = 1, 3
            NI%BkHesPhi(:,1,1,:) = 
     &      NI%BkHesPhi(:,1,1,:) +
     &      Bk(1,k)*NI%HesPhi(:,k,l,:)*Bk(1,l)
         enddo
      enddo

      do k = 1, 3
         do l = 1, 3
            NI%BkHesPhi(:,2,1,:) = 
     &      NI%BkHesPhi(:,2,1,:) +
     &      Bk(1,k)*NI%HesPhi(:,k,l,:)*Bk(2,l)
         enddo
      enddo

      do k = 1, 3
         do l = 1, 3
            NI%BkHesPhi(:,3,1,:) = 
     &      NI%BkHesPhi(:,3,1,:) +
     &      Bk(1,k)*NI%HesPhi(:,k,l,:)*Bk(3,l)
         enddo
      enddo

      NI%BkHesPhi(:,1,2,:) = NI%BkHesPhi(:,2,1,:)

      do k = 1, 3
         do l = 1, 3
            NI%BkHesPhi(:,2,2,:) = 
     &      NI%BkHesPhi(:,2,2,:) +
     &      Bk(2,k)*NI%HesPhi(:,k,l,:)*Bk(2,l)
         enddo
      enddo

      do k = 1, 3
         do l = 1, 3
            NI%BkHesPhi(:,3,2,:) = 
     &      NI%BkHesPhi(:,3,2,:) +
     &      Bk(2,k)*NI%HesPhi(:,k,l,:)*Bk(3,l)
         enddo
      enddo

      NI%BkHesPhi(:,1,3,:) = NI%BkHesPhi(:,3,1,:)

      NI%BkHesPhi(:,2,3,:) = NI%BkHesPhi(:,3,2,:)

      do k = 1, 3
         do l = 1, 3
            NI%BkHesPhi(:,3,3,:) = 
     &      NI%BkHesPhi(:,3,3,:) +
     &      Bk(3,k)*NI%HesPhi(:,k,l,:)*Bk(3,l)
         enddo
      enddo
            
      err = OK()
      return
      end subroutine evalBkNIHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalBkNIAll(NI, Bk, err)
      implicit none 
! ARGUMENTS
      type(NodalInterp), intent(inout)                      :: NI
      double precision, dimension(:,:), intent(in)          :: Bk
      integer, intent(out)                                  :: err
      
! VARIABLE
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalBkNIAll'
      message = ''      
      
! EVALUATION 
      err = OK()
      call evalBkNIGrad(NI, Bk, err)
      if(err == 0) call evalBkNIHes(NI, Bk, err)
           
      return
      end subroutine evalBkNIAll
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalNI(NI, Point, nbPoint, err)
      implicit none 
! ARGUMENT(S)     
      type(NodalInterp), intent(inout)                      :: NI
      double precision, dimension(:,:), intent(in)          :: Point
      integer, intent(in)                                   :: nbPoint
      integer, intent(out)                                  :: err 
      
! VARIABLE
      integer                                   :: k            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalNI'
      message = ''
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non initialise.'
         call WriteErrMessage(err, from, message)
         return
      endif  
      
      if(nbPoint > NI%nbPoint .or. nbPoint < 1)then
         err = RANGE_ERR()
         message = 'Depassement de la capacite'
         call WriteErrMessage(err, from, message)
         return
      endif

! AIGUILLAGE VERS LA BONNE FONCTION D'INTERPOLATION
      select case(trim(NI%PhiType))
      case('P0DISC')
         do k = 1, nbPoint
            call P0DISC(Point(:,k), NI%Phi(:,k), err)
         enddo
         
      case('P1LAGR')
         do k = 1, nbPoint
            call P1LAGR(Point(:,k), NI%Phi(:,k), err)
         enddo
      
      case('P1LAGRDG')
         do k = 1, nbPoint
            call P1LAGR(Point(:,k), NI%Phi(:,k), err)
         enddo

      case('P2LAGR')
         do k = 1, nbPoint
            call P2LAGR(Point(:,k), NI%Phi(:,k), err)
         enddo
      
      case('P2LAGRDG')
         do k = 1, nbPoint
            call P2LAGR(Point(:,k), NI%Phi(:,k), err)
         enddo
         
      case('P1DISC')
         do k = 1, nbPoint
            call P1DISC(Point(:,k), NI%Phi(:,k), err)
         enddo

      case('P1BULLE')
         do k = 1, nbPoint
            call P1BULLE(Point(:,k), NI%Phi(:,k), err)
         enddo

      case('P1PLUS')
         do k = 1, nbPoint
            call P1PLUS(Point(:,k), NI%Phi(:,k), err)
         enddo

      case('P1PLUSPLUS')
         do k = 1, nbPoint
            call P1PLUSPLUS(Point(:,k), NI%Phi(:,k), err)
         enddo

      case('P2PLUS')
         do k = 1, nbPoint
            call P2PLUS(Point(:,k), NI%Phi(:,k), err)
         enddo

      case('H2LAGR')
         do k = 1, nbPoint
            call H2LAGR(Point(:,k), NI%Phi(:,k), err)
         enddo

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'evalNI')
         return
      end select
      err = OK()
      return
      end subroutine evalNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalNIGrad(NI, Point, nbPoint, err)
      implicit none 
! ARGUMENT(S)     
      type(NodalInterp), intent(inout)                        :: NI
      double precision, dimension(:,:), intent(in)            :: Point
      integer, intent(in)                                     :: nbPoint
      integer, intent(out)                                    :: err 

! VARIABLE
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalNIGrad'
      message = ''
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif  
      
      if(nbPoint > NI%nbPoint .or. nbPoint < 1)then
         err = RANGE_ERR()
         message = 'Depassement de la capacite'
         call WriteErrMessage(err, from, message)
         return
      endif

! AIGUILLAGE VERS LA BONNE FONCTION D'INTERPOLATION
      select case(trim(NI%PhiType))
      case('P0DISC')
         do k = 1, nbPoint
            call P0DISCGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo 
         
      case('P1LAGR')
         do k = 1, nbPoint
            call P1LAGRGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo 
      
      case('P1LAGRDG')
         do k = 1, nbPoint
            call P1LAGRGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo 

      case('P2LAGR')
         do k = 1, nbPoint
            call P2LAGRGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo 
         
      case('P2LAGRDG')
         do k = 1, nbPoint
            call P2LAGRGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo

      case('P1DISC')
         do k = 1, nbPoint
            call P1DISCGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo 

      case('P1BULLE')
         do k = 1, nbPoint
            call P1BULLEGrad(Point(:,k),NI%GradPhi(:,:,k), err)
         enddo

      case('P1PLUS')
         do k = 1, nbPoint
            call P1PLUSGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo

      case('P1PLUSPLUS')
         do k = 1, nbPoint
            call P1PLUSPLUSGrad(Point(:,k),NI%GradPhi(:,:,k), err)
         enddo

      case('P2PLUS')
         do k = 1, nbPoint
            call P2PLUSGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo

      case('H2LAGR')
         do k = 1, nbPoint
            call H2LAGRGrad(Point(:,k), NI%GradPhi(:,:,k), err)
         enddo

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'newGradPhi')
         return
      end select

      err = OK()
      return
      end subroutine evalNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalNIHes(NI, Point, nbPoint, err)
      implicit none 
! ARGUMENT(S)     
      type(NodalInterp), intent(inout)                        :: NI
      double precision, dimension(:,:), intent(in)            :: Point
      integer, intent(in)                                     :: nbPoint
      integer, intent(out)                                    :: err 
      
! VARIABLE
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalNIHes'
      message = ''
      
! VERIFICATION
      if(.not. NI%INITIALIZED)then
         err = FAILURE()
         message = 'Interpolant nodal non itialise.'
         call WriteErrMessage(err, from, message)
         return
      endif  
      
      if(nbPoint > NI%nbPoint .or. nbPoint < 1)then
         err = RANGE_ERR()
         message = 'Depassement de la capacite'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! AIGUILLAGE VERS LA BONNE FONCTION D'INTERPOLATION
      select case(trim(NI%PhiType))
      case('P0DISC')
         do k = 1, nbPoint
            call P0DISCHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo
         
      case('P1LAGR')
         do k = 1, nbPoint
            call P1LAGRHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('P1LAGRDG')
         do k = 1, nbPoint
            call P1LAGRHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo
         
      case('P2LAGR')
         do k = 1, nbPoint
            call P2LAGRHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('P2LAGRDG')
         do k = 1, nbPoint
            call P2LAGRHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('P1DISC')
         do k = 1, nbPoint
            call P1DISCHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('P1BULLE')
         do k = 1, nbPoint
            call P1BULLEHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('P1PLUS')
         do k = 1, nbPoint
            call P1PLUSHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('P1PLUSPLUS')
         do k = 1, nbPoint
            call P1PLUSPLUSHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('P2PLUS')
         do k = 1, nbPoint
            call P2PLUSHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case('H2LAGR')
         do k = 1, nbPoint
            call H2LAGRHes(Point(:,k), NI%HesPhi(:,:,:,k), err)
         enddo

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'newHesPhi')
         return
      end select
      
      err = OK()
      return
      end subroutine evalNIHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine evalNIAll(NI, Point, nbPoint, err)
      implicit none 
! ARGUMENT(S)     
      type(NodalInterp), intent(inout)                      :: NI
      double precision, dimension(:,:), intent(in)          :: Point
      integer, intent(in)                                   :: nbPoint
      integer, intent(out)                                  :: err 
      
! VARIABLE
      integer                                   :: k            = 0
      character(len=CST_BUFFLEN)                :: from         = ''
      character(len=CST_BUFFLEN)                :: message      = ''
      
! INITIALISATION
      from    = 'evalNIAll'
      message = ''      
      
! EVALUATION 
      err = OK()
      call evalNI(NI, Point, nbPoint, err)
      if(err == 0) call evalNIGrad(NI, Point, nbPoint, err)
      if(err == 0) call evalNIHes(NI, Point, nbPoint, err)
           
      return
      end subroutine evalNIAll
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine delNI(NI, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(inout)          :: NI
      integer, intent(out)                      :: err 

! DESALLOCATION ET REINITIALISATION
      NI%PhiType  = ''
      NI%nbPhi    = 0
      NI%PhiDeg   = 0
      NI%nbPoint  = 0
      NI%nbPoint0 = 0
     
      if(associated(NI%Phi))        deallocate(NI%Phi)
      if(associated(NI%GradPhi))    deallocate(NI%GradPhi)
      if(associated(NI%BkGradPhi))  deallocate(NI%BkGradPhi)
      if(associated(NI%HesPhi))     deallocate(NI%HesPhi)
      if(associated(NI%BkHesPhi))   deallocate(NI%BkHesPhi)
      
      nullify(NI%Phi)
      nullify(NI%GradPhi)
      nullify(NI%BkGradPhi)
      nullify(NI%HesPhi)
      nullify(NI%BkHesPhi)

      NI%INITIALIZED = .false.
      
      err = OK()
      return
      end subroutine delNI
!======================================================================!
!                                                                      !
!======================================================================!
!                                                                      !
!                 FONCTIONS D'INTERPOLATION NODALE                     ! 
!                                                                      !
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpNI(NI, C, G, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:), intent(out)     :: G
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i

! INITIALISATION
      G(1:NI%nbPoint) = 0.0d0

! CALCUL DE G
      do i = 1, NI%nbPhi
         G(1:NI%nbPoint) = G(1:NI%nbPoint) + C(i)*NI%Phi(i,1:NI%nbPoint) 
      enddo
 
      err = OK()
      return
      end subroutine InterpNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpNI2(NI, C, G, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:,:), intent(in)    :: C 
      double precision, dimension(:,:), intent(out)   :: G
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j

! evalNIUATION DE GRADIENT DE F AUX POINT DE GAUSS DESIRES
      G(1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, 3
         do j = 1, NI%nbPhi
            G(i,1:NI%nbPoint) = G(i,1:NI%nbPoint) 
     &                        + C(i,j)*NI%Phi(j,1:NI%nbPoint)
         enddo 
      enddo

      err = OK()
      return
      end subroutine InterpNI2
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpNI3(NI, C, G, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:,:,:), intent(in)  :: C 
      double precision, dimension(:,:,:), intent(out) :: G
      integer, intent(out)                            :: err

! VARIABLE 
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
 
! evalNIUATION dG HESSIEN
      G(1:3,1:3,1:NI%nbPoint) = 0.0d0
      
      do i = 1, 3
         do j = 1, 3
            do k = 1, NI%nbPhi
               G(i,j,1:NI%nbPoint) = G(i,j,1:NI%nbPoint) 
     &                             + C(i,j,k)*NI%Phi(k,1:NI%nbPoint)
            enddo 
         enddo
      enddo

      err = OK()
      return
      end subroutine InterpNI3
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpNI(NI, C, G, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:), intent(out)   :: G
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i

! INITIALISATION
      G(1:3,1:NI%nbPoint) = 0.0d0

! CALCUL DE U
      do i = 1, NI%nbPhi
         G(1,1:NI%nbPoint) = G(1,1:NI%nbPoint) 
     &                     + C(i           )*NI%Phi(i,1:NI%nbPoint)
         G(2,1:NI%nbPoint) = G(2,1:NI%nbPoint) 
     &                     + C(i+  NI%nbPhi)*NI%Phi(i,1:NI%nbPoint)
         G(3,1:NI%nbPoint) = G(3,1:NI%nbPoint) 
     &                     + C(i+2*NI%nbPhi)*NI%Phi(i,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine VectInterpNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TensInterpNI(NI, C, G, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:,:,:), intent(in)  :: C 
      double precision, dimension(:,:,:), intent(out) :: G
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i

! INITIALISATION
      G(1:3,1:3,1:NI%nbPoint) = 0.0d0

! CALCUL DE U
      do i = 1, NI%nbPhi
      ! PREMIERE LIGNE
         G(1,1,1:NI%nbPoint) = G(1,1,1:NI%nbPoint) 
     &                     + C(1,1,i)*NI%Phi(i,1:NI%nbPoint)
         G(1,2,1:NI%nbPoint) = G(1,2,1:NI%nbPoint) 
     &                     + C(1,2,i)*NI%Phi(i,1:NI%nbPoint)
         G(1,3,1:NI%nbPoint) = G(1,3,1:NI%nbPoint) 
     &                     + C(1,3,i)*NI%Phi(i,1:NI%nbPoint)
      ! DEUXIEME LIGNE
         G(2,1,1:NI%nbPoint) = G(2,1,1:NI%nbPoint) 
     &                     + C(2,1,i)*NI%Phi(i,1:NI%nbPoint)
         G(2,2,1:NI%nbPoint) = G(2,2,1:NI%nbPoint) 
     &                     + C(2,2,i)*NI%Phi(i,1:NI%nbPoint)
         G(2,3,1:NI%nbPoint) = G(2,3,1:NI%nbPoint) 
     &                     + C(2,3,i)*NI%Phi(i,1:NI%nbPoint)
      ! TROISIEME LIGNE
         G(3,1,1:NI%nbPoint) = G(3,1,1:NI%nbPoint) 
     &                     + C(3,1,i)*NI%Phi(i,1:NI%nbPoint)
         G(3,2,1:NI%nbPoint) = G(3,2,1:NI%nbPoint) 
     &                     + C(3,2,i)*NI%Phi(i,1:NI%nbPoint)
         G(3,3,1:NI%nbPoint) = G(3,3,1:NI%nbPoint) 
     &                     + C(3,3,i)*NI%Phi(i,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine TensInterpNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpNIGrad(NI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:), intent(out)   :: GradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i

! evalNIUATION DE GRADIENT DE F AUX POINT DE GAUSS DESIRES
      GradG(1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         GradG(1:3,1:NI%nbPoint) = GradG(1:3,1:NI%nbPoint) 
     &                           + C(i)*NI%GradPhi(i,1:3,1:NI%nbPoint)
      enddo 

      err = OK()
      return
      end subroutine InterpNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpNIGrad(NI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:,:), intent(out) :: GradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i

! CALCUL DE GradG
      GradG(1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         GradG(1,1:3,1:NI%nbPoint) = GradG(1,1:3,1:NI%nbPoint) +
     &   C(i         )*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(2,1:3,1:NI%nbPoint) = GradG(2,1:3,1:NI%nbPoint) + 
     &   C(i+NI%nbPhi  )*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(3,1:3,1:NI%nbPoint) = GradG(3,1:3,1:NI%nbPoint) + 
     &   C(i+2*NI%nbPhi)*NI%GradPhi(i,1:3,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine VectInterpNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TensInterpNIGrad(NI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                     :: NI
      double precision, dimension(:,:,:), intent(in)    :: C 
      double precision, dimension(:,:,:,:), intent(out) :: GradG
      integer, intent(out)                              :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: k 
      integer                                   :: l 

! CALCUL DE GradG
      do i = 1, 3
         do j = 1, 3
            do k = 1, 3
               do l = 1, NI%nbPoint
                  GradG(i,j,k,l) = 0.0d0 
!                   call DZEROS(NI%nbPoint, GradG(i,j,k,l))
               enddo
            enddo 
         enddo
      enddo
!       GradG(1:3,1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
      ! PREMIERE LIGNE
         GradG(1,1,1:3,1:NI%nbPoint) = GradG(1,1,1:3,1:NI%nbPoint) +
     &   C(1,1,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(1,2,1:3,1:NI%nbPoint) = GradG(1,2,1:3,1:NI%nbPoint) + 
     &   C(1,2,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(1,3,1:3,1:NI%nbPoint) = GradG(1,3,1:3,1:NI%nbPoint) + 
     &   C(1,3,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)
      ! DEUXIEME LIGNE
         GradG(2,1,1:3,1:NI%nbPoint) = GradG(2,1,1:3,1:NI%nbPoint) +
     &   C(2,1,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(2,2,1:3,1:NI%nbPoint) = GradG(2,2,1:3,1:NI%nbPoint) + 
     &   C(2,2,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(2,3,1:3,1:NI%nbPoint) = GradG(2,3,1:3,1:NI%nbPoint) + 
     &   C(2,3,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)
      ! TROISIEME LIGNE
         GradG(3,1,1:3,1:NI%nbPoint) = GradG(3,1,1:3,1:NI%nbPoint) +
     &   C(3,1,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(3,2,1:3,1:NI%nbPoint) = GradG(3,2,1:3,1:NI%nbPoint) + 
     &   C(3,2,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)

         GradG(3,3,1:3,1:NI%nbPoint) = GradG(3,3,1:3,1:NI%nbPoint) + 
     &   C(3,3,i)*NI%GradPhi(i,1:3,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine TensInterpNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpNIHes(NI, C, HesG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:,:), intent(out) :: HesG
      integer, intent(out)                            :: err

! VARIABLE 
      integer                                   :: i
      
! evalNIUATION dG HESSIEN
      HesG(1:3,1:3,1:NI%nbPoint) = 0.0d0
      do i = 1, NI%nbPhi
         HesG(1:3,1:3,1:NI%nbPoint) = HesG(1:3,1:3,1:NI%nbPoint) + 
     &   C(i)*NI%HesPhi(i,1:3,1:3,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine InterpNIHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpNIGamma(NI, C, Gamma, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:,:), intent(out) :: Gamma
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! CALCUL dG TENSEUR DE DEFORMATION AU POINT DE GAUSS K
      Gamma(1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         Gamma(1,1,1:NI%nbPoint) = 
     &   Gamma(1,1,1:NI%nbPoint) + 
     &   NI%GradPhi(i,1,1:NI%nbPoint)*C(i)

         Gamma(1,2,1:NI%nbPoint) = 
     &   Gamma(1,2,1:NI%nbPoint) + 
     &   0.5d0*(NI%GradPhi(i,2,1:NI%nbPoint)*C(i       ) +
     &          NI%GradPhi(i,1,1:NI%nbPoint)*C(i+NI%nbPhi))

         Gamma(1,3,1:NI%nbPoint) = 
     &   Gamma(1,3,1:NI%nbPoint) + 
     &   0.5d0*(NI%GradPhi(i,3,1:NI%nbPoint)*C(i         ) +
     &          NI%GradPhi(i,1,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         Gamma(2,2,1:NI%nbPoint) = 
     &   Gamma(2,2,1:NI%nbPoint) +
     &   NI%GradPhi(i,2,1:NI%nbPoint)*C(i+NI%nbPhi)

         Gamma(2,3,1:NI%nbPoint) = 
     &   Gamma(2,3,1:NI%nbPoint) +
     &   0.5d0*(NI%GradPhi(i,3,1:NI%nbPoint)*C(i+NI%nbPhi  ) +
     &          NI%GradPhi(i,2,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         Gamma(3,3,1:NI%nbPoint) = 
     &   Gamma(3,3,1:NI%nbPoint) +
     &   NI%GradPhi(i,3,1:NI%nbPoint)*C(i+2*NI%nbPhi)
      enddo 

! PAR SYMETRIE
      Gamma(2,1,1:NI%nbPoint) = Gamma(1,2,1:NI%nbPoint)
      Gamma(3,1,1:NI%nbPoint) = Gamma(1,3,1:NI%nbPoint)
      Gamma(3,2,1:NI%nbPoint) = Gamma(2,3,1:NI%nbPoint)

      err = OK()
      return
      end subroutine VectInterpNIGamma
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpNIOmega(NI, C, Omega, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:,:), intent(out) :: Omega
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! CALCUL dG TENSEUR DE DEFORMATION AU POINT DE GAUSS K
      Omega(1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         Omega(1,2,1:NI%nbPoint) = 
     &   Omega(1,2,1:NI%nbPoint) + 
     &   0.5d0*(NI%GradPhi(i,2,1:NI%nbPoint)*C(i       ) -
     &          NI%GradPhi(i,1,1:NI%nbPoint)*C(i+NI%nbPhi))

         Omega(1,3,1:NI%nbPoint) = 
     &   Omega(1,3,1:NI%nbPoint) + 
     &   0.5d0*(NI%GradPhi(i,3,1:NI%nbPoint)*C(i         ) -
     &          NI%GradPhi(i,1,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         Omega(2,3,1:NI%nbPoint) = 
     &   Omega(2,3,1:NI%nbPoint) +
     &   0.5d0*(NI%GradPhi(i,3,1:NI%nbPoint)*C(i+NI%nbPhi  ) -
     &          NI%GradPhi(i,2,1:NI%nbPoint)*C(i+2*NI%nbPhi))
      enddo 

! PAR ANTI-SYMETRIE
      Omega(2,1,1:NI%nbPoint) = -Omega(1,2,1:NI%nbPoint)
      Omega(3,1,1:NI%nbPoint) = -Omega(1,3,1:NI%nbPoint)
      Omega(3,2,1:NI%nbPoint) = -Omega(2,3,1:NI%nbPoint)

      err = OK()
      return
      end subroutine VectInterpNIOmega
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpNICurl(NI, C, CurlG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:), intent(out)   :: CurlG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! CALCUL dG ROTATIONNEL POINT DE GAUSS K
      CurlG(1:3,1:NI%nbPoint) = 0.0d0
      do i = 1, NI%nbPhi
         CurlG(1,1:NI%nbPoint) = 
     &   CurlG(1,1:NI%nbPoint) +
     &   (NI%GradPhi(i,2,1:NI%nbPoint)*C(i+2*NI%nbPhi) -
     &    NI%GradPhi(i,3,1:NI%nbPoint)*C(i+NI%nbPhi  ))
     
         CurlG(2,1:NI%nbPoint) = 
     &   CurlG(2,1:NI%nbPoint) + 
     &   (NI%GradPhi(i,3,1:NI%nbPoint)*C(i         ) -
     &    NI%GradPhi(i,1,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         CurlG(3,1:NI%nbPoint) = 
     &   CurlG(3,1:NI%nbPoint) + 
     &   (NI%GradPhi(i,1,1:NI%nbPoint)*C(i+NI%nbPhi) -
     &    NI%GradPhi(i,2,1:NI%nbPoint)*C(i       ))      
      enddo 

      err = OK()
      return
      end subroutine VectInterpNICurl      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpNIDivGrad(NI, C, DivGradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:), intent(out)     :: DivGradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i 
      
! evalNIUATION DE GRADIENT DE F AUX POINT DE GAUSS DESIRES
      DivGradG(1:NI%nbPoint) = 0.0d0
      
      do i = 1, NI%nbPhi
         DivGradG(1:NI%nbPoint) = 
     &   DivGradG(1:NI%nbPoint) + 
     &   (NI%HesPhi(i,1,1,1:NI%nbPoint) + 
     &    NI%HesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%HesPhi(i,3,3,1:NI%nbPoint))*C(i)
      enddo 

      err = OK()
      return
      end subroutine InterpNIDivGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpNIDivGrad(NI, C, DivGradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:), intent(out)   :: DivGradG
      integer, intent(out)                            :: err


! VARIABLE(S)
      integer                                   :: i
      
! CALCUL DE LA DIVERGENCE dG TENSEUR DE DEFORMATION 
      DivGradG(1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         DivGradG(1,1:NI%nbPoint) = 
     &   DivGradG(1,1:NI%nbPoint) +
     &   (NI%HesPhi(i,1,1,1:NI%nbPoint) +
     &    NI%HesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%HesPhi(i,3,3,1:NI%nbPoint))*C(i) 

         DivGradG(2,1:NI%nbPoint) = 
     &   DivGradG(2,1:NI%nbPoint) +
     &   (NI%HesPhi(i,1,1,1:NI%nbPoint) +
     &    NI%HesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%HesPhi(i,3,3,1:NI%nbPoint))*C(NI%nbPhi + i)

         DivGradG(3,1:NI%nbPoint) = 
     &   DivGradG(3,1:NI%nbPoint) +
     &   (NI%HesPhi(i,1,1,1:NI%nbPoint) +
     &    NI%HesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%HesPhi(i,3,3,1:NI%nbPoint))*C(2*NI%nbPhi + i)
      enddo 

      err = OK()
      return
      end subroutine VectInterpNIDivGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpNIDivGamma(NI, C, DivGamma, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:), intent(out)   :: DivGamma
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      
! CALCUL DE LA DIVERGENCE dG TENSEUR DE DEFORMATION 
      DivGamma(1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         DivGamma(1,1:NI%nbPoint) = 
     &   DivGamma(1,1:NI%nbPoint) +
     &   (      NI%HesPhi(i,1,1,1:NI%nbPoint) +
     &    0.5d0*NI%HesPhi(i,2,2,1:NI%nbPoint) +
     &    0.5d0*NI%HesPhi(i,3,3,1:NI%nbPoint))*C(i) +
     &   NI%HesPhi(i,2,1,1:NI%nbPoint)*C(NI%nbPhi + i)*0.5d0 +
     &   NI%HesPhi(i,3,1,1:NI%nbPoint)*C(2*NI%nbPhi + i)*0.5d0

         DivGamma(2,1:NI%nbPoint) = 
     &   DivGamma(2,1:NI%nbPoint) +
     &   (0.5d0*NI%HesPhi(i,1,1,1:NI%nbPoint) +
     &          NI%HesPhi(i,2,2,1:NI%nbPoint) +
     &    0.5d0*NI%HesPhi(i,3,3,1:NI%nbPoint))*C(NI%nbPhi + i) +
     &   NI%HesPhi(i,1,2,1:NI%nbPoint)*C(i)*0.5d0 +
     &   NI%HesPhi(i,3,2,1:NI%nbPoint)*C(2*NI%nbPhi + i)*0.5d0

         DivGamma(3,1:NI%nbPoint) = 
     &   DivGamma(3,1:NI%nbPoint) +
     &   (0.5d0*NI%HesPhi(i,1,1,1:NI%nbPoint) +
     &    0.5d0*NI%HesPhi(i,2,2,1:NI%nbPoint) +
     &          NI%HesPhi(i,3,3,1:NI%nbPoint))*C(2*NI%nbPhi + i) +
     &   NI%HesPhi(i,1,3,1:NI%nbPoint)*C(i)*0.5d0 +
     &   NI%HesPhi(i,2,3,1:NI%nbPoint)*C(NI%nbPhi + i)*0.5d0
      enddo 

      err = OK()
      return
      end subroutine VectInterpNIDivGamma
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftNI(NI, dG, G, n, k, GdG, err)
      implicit none 
! ARGGMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, intent(in)                    :: G
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, intent(out)                   :: GdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftNI')
         return
      endif  
      
! TRANSLATION DE G
! CHOIX DE LA COMPOSANTE A VARIER 
      GdG = G + dG*NI%Phi(n,k)

      err = OK()
      return
      end subroutine ShiftNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftNI2(NI, dG, G, n, k, GdG, err)
      implicit none 
! ARGGMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: dG
      double precision, dimension(:), intent(in)      :: G
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: GdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftNI2')
         return
      endif  
      
! CALCGL DE LA VARIATION DG GRADIENT
      GdG(1:3) = G(1:3) + NI%Phi(n,k)*dG(1:3)

      err = OK()
      return
      end subroutine ShiftNI2
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftNI3(NI, dG, G, n, k, GdG, err)
      implicit none 
! ARGGMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:,:), intent(in)    :: dG
      double precision, dimension(:,:), intent(in)    :: G
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: GdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftNI3')
         return
      endif  
      
! CALCGL DE LA VARIATION DG GRADIENT
      GdG(1:3,1:3) = G(1:3,1:3) + NI%Phi(n,k)*dG(1:3,1:3)

      err = OK()
      return
      end subroutine ShiftNI3      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftNIGrad(NI, dG, GradG, n, k, GradGdG, err)
      implicit none 
! ARGGMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:), intent(in)      :: GradG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: GradGdG
      integer, intent(out)                            :: err  

! VERIFICATION 
      if(n <=0 .or. n > NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftNIGrad')
         return
      endif        
      
! CALCGL DE LA VARIATION DG GRADIENT
      GradGdG(1:3) = GradG(1:3) + NI%GradPhi(n,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftNIHes(NI, dG, HesG, n, k, HesGdG, err)
      implicit none 
! ARGGMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: HesG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: HesGdG
      integer, intent(out)                            :: err 

! VERIFICATION 
      if(n <=0 .or. n > NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftNIHes')
         return
      endif      
      
! CALCGL DE LA VARIATION DG GRADIENT
      HesGdG(1:3,1:3) = HesG(1:3,1:3) + NI%HesPhi(n,1:3,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftNIHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectShiftNI(NI, dG, G, n, k, GdG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI      
      double precision, intent(in)                    :: dG
      double precision, dimension(:), intent(in)      :: G
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: GdG
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: nMod         = 0

! VERIFICATION 
      if(n <=0 .or. n > 3*NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftNIGdG')
         return
      endif

! INITIALISATION
      nMod = mod(n,NI%nbPhi)
      if(nMod == 0) then
         nMod = NI%nbPhi
      endif

! TRANSLATION DE U
! CHOIX DE LA COMPOSANTE A VARIER 
      if(n <= NI%nbPhi) then
         GdG(2) = G(2)
         GdG(3) = G(3)
         GdG(1) = G(1) + dG*NI%Phi(n,k)

      elseif(n <= 2*NI%nbPhi) then
         GdG(1) = G(1)
         GdG(3) = G(3)
         GdG(2) = G(2) + dG*NI%Phi(n,k)

      else
         GdG(1) = G(1)
         GdG(2) = G(2)
         GdG(3) = G(3) + dG*NI%Phi(n,k)
      endif

      err = OK()
      return
      end subroutine VectShiftNI
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectShiftNIGrad(NI, dG, GradG, n, k, GradGdG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: GradG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: GradGdG
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: nMod         = 0

! VERIFICATION 
      if(n <=0 .or. n > 3*NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'VectShiftNIGrad')
         return
      endif

! INITIALISATION
      nMod = mod(n,NI%nbPhi)
      if(nMod == 0) then
         nMod = NI%nbPhi
      endif

! CALCUL DE LA VARIATION dG GRADIENT
      if(n <= NI%nbPhi) then
         GradGdG(1,1:3) = GradG(1,1:3)+NI%GradPhi(nMod,1:3,k)*dG
         GradGdG(2,1:3) = GradG(2,1:3)
         GradGdG(3,1:3) = GradG(3,1:3)

      elseif(n <= 2*NI%nbPhi) then
         GradGdG(1,1:3) = GradG(1,1:3)
         GradGdG(2,1:3) = GradG(2,1:3)+NI%GradPhi(nMod,1:3,k)*dG
         GradGdG(3,1:3) = GradG(3,1:3)

      else
         GradGdG(1,1:3) = GradG(1,1:3)
         GradGdG(2,1:3) = GradG(2,1:3)
         GradGdG(3,1:3) = GradG(3,1:3)+NI%GradPhi(nMod,1:3,k)*dG
      endif

      err = OK()
      return
      end subroutine VectShiftNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectShiftNIGamma(NI, dG, Gamma, n, k, GammadG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: Gamma
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: GammadG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nMod         = 0

      double precision                          :: dG1          = 0.0d0
      double precision                          :: dG2          = 0.0d0
      double precision                          :: dG3          = 0.0d0

! VERIFICATION
      if(n <=0 .or. n > 3*NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'VectShiftNIGamma')
         return
      endif

! INITIALISATION
      dG1 = 0.0d0
      dG2 = 0.0d0
      dG3 = 0.0d0

      nMod = mod(n,NI%nbPhi)
      if(nMod == 0) then
         nMod = NI%nbPhi
      endif

! CALCUL DE LA VARIATION dG TENSEUR DE DEFORMATION 
      if(n <= NI%nbPhi) then
         dG1 = dG
      elseif(n <= 2*NI%nbPhi) then
         dG2 = dG
      else
         dG3 = dG
      endif

      GammadG(1,1) = Gamma(1,1)              + 
     &                NI%GradPhi(nMod,1,k)*dG1

      GammadG(1,2) = Gamma(1,2)                   + 
     &                0.5d0*(NI%GradPhi(nMod,2,k)*dG1 +
     &                       NI%GradPhi(nMod,1,k)*dG2)

      GammadG(1,3) = Gamma(1,3)                   + 
     &                0.5d0*(NI%GradPhi(nMod,3,k)*dG1 +
     &                       NI%GradPhi(nMod,1,k)*dG3)

      GammadG(2,1) = GammadG(1,2)

      GammadG(2,2) = Gamma(2,2)              + 
     &                NI%GradPhi(nMod,2,k)*dG2

      GammadG(2,3) = Gamma(2,3)                   +
     &                0.5d0*(NI%GradPhi(nMod,3,k)*dG2 +
     &                       NI%GradPhi(nMod,2,k)*dG3)

      GammadG(3,1) = GammadG(1,3)

      GammadG(3,2) = GammadG(2,3)

      GammadG(3,3) = Gamma(3,3)              + 
     &                NI%GradPhi(nMod,3,k)*dG3

      err = OK()
      return
      end subroutine VectShiftNIGamma
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectShiftNIOmega(NI, dG, Omega, n, k, OmegadG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: Omega
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: OmegadG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nMod         = 0

      double precision                          :: dG1          = 0.0d0
      double precision                          :: dG2          = 0.0d0
      double precision                          :: dG3          = 0.0d0

! VERIFICATION
      if(n <=0 .or. n > 3*NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'VectShiftNIOmega')
         return
      endif

! INITIALISATION
      dG1 = 0.0d0
      dG2 = 0.0d0
      dG3 = 0.0d0

      nMod = mod(n,NI%nbPhi)
      if(nMod == 0) then
         nMod = NI%nbPhi
      endif

! CALCUL DE LA VARIATION dG TENSEUR DE DEFORMATION 
      if(n <= NI%nbPhi) then
         dG1 = dG
      elseif(n <= 2*NI%nbPhi) then
         dG2 = dG
      else
         dG3 = dG
      endif

      OmegadG(1,2) = Omega(1,2)                   + 
     &                0.5d0*(NI%GradPhi(nMod,2,k)*dG1 -
     &                       NI%GradPhi(nMod,1,k)*dG2)

      OmegadG(1,3) = Omega(1,3)                   + 
     &                0.5d0*(NI%GradPhi(nMod,3,k)*dG1 -
     &                       NI%GradPhi(nMod,1,k)*dG3)

      OmegadG(2,3) = Omega(2,3)                   +
     &                0.5d0*(NI%GradPhi(nMod,3,k)*dG2 -
     &                       NI%GradPhi(nMod,2,k)*dG3)

      OmegadG(2,1) = -OmegadG(1,2)

      OmegadG(3,1) = -OmegadG(1,3)

      OmegadG(3,2) = -OmegadG(2,3)

      err = OK()
      return
      end subroutine VectShiftNIOmega
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpBkNIGrad(NI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:), intent(out)   :: GradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! evalNIUATION DE GRADIENT DE F AUX POINT DE GAUSS DESIRES
      GradG(1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         GradG(1:3,1:NI%nbPoint) = GradG(1:3,1:NI%nbPoint) + 
     &   C(i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)
      enddo 

      err = OK()
      return
      end subroutine InterpBkNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpBkNIGrad(NI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:,:), intent(out) :: GradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
     
! CALCUL DE GradG
      GradG(1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         GradG(1,1:3,1:NI%nbPoint) = 
     &   GradG(1,1:3,1:NI%nbPoint) + 
     &   C(i         )*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(2,1:3,1:NI%nbPoint) = 
     &   GradG(2,1:3,1:NI%nbPoint) + 
     &   C(i+NI%nbPhi  )*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(3,1:3,1:NI%nbPoint) = 
     &   GradG(3,1:3,1:NI%nbPoint) + 
     &   C(i+2*NI%nbPhi)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine VectInterpBkNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TensInterpBkNIGrad(NI, C, GradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                     :: NI
      double precision, dimension(:,:,:), intent(in)    :: C 
      double precision, dimension(:,:,:,:), intent(out) :: GradG
      integer, intent(out)                              :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: k 
      integer                                   :: l 

! CALCUL DE GradG
      do i = 1, 3
         do j = 1, 3
            do k = 1, 3
               do l = 1, NI%nbPoint
                  GradG(i,j,k,l) = 0.0d0 
!                   call DZEROS(NI%nbPoint, GradG(i,j,k,l))
               enddo
            enddo 
         enddo
      enddo
!       GradG(1:3,1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
      ! PREMIERE LIGNE
         GradG(1,1,1:3,1:NI%nbPoint) = GradG(1,1,1:3,1:NI%nbPoint) +
     &   C(1,1,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(1,2,1:3,1:NI%nbPoint) = GradG(1,2,1:3,1:NI%nbPoint) + 
     &   C(1,2,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(1,3,1:3,1:NI%nbPoint) = GradG(1,3,1:3,1:NI%nbPoint) + 
     &   C(1,3,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)
      ! DEUXIEME LIGNE
         GradG(2,1,1:3,1:NI%nbPoint) = GradG(2,1,1:3,1:NI%nbPoint) +
     &   C(2,1,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(2,2,1:3,1:NI%nbPoint) = GradG(2,2,1:3,1:NI%nbPoint) + 
     &   C(2,2,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(2,3,1:3,1:NI%nbPoint) = GradG(2,3,1:3,1:NI%nbPoint) + 
     &   C(2,3,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)
      ! TROISIEME LIGNE
         GradG(3,1,1:3,1:NI%nbPoint) = GradG(3,1,1:3,1:NI%nbPoint) +
     &   C(3,1,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(3,2,1:3,1:NI%nbPoint) = GradG(3,2,1:3,1:NI%nbPoint) + 
     &   C(3,2,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)

         GradG(3,3,1:3,1:NI%nbPoint) = GradG(3,3,1:3,1:NI%nbPoint) + 
     &   C(3,3,i)*NI%BkGradPhi(i,1:3,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine TensInterpBkNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpBkNIHes(NI, C, HesG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C 
      double precision, dimension(:,:,:), intent(out) :: HesG
      integer, intent(out)                            :: err

! VARIABLE 
      integer                                   :: i
      
! evalNIUATION dG HESSIEN
      HesG(1:3,1:3,1:NI%nbPoint) = 0.0d0
      do i = 1, NI%nbPhi
         HesG(1:3,1:3,1:NI%nbPoint) = HesG(1:3,1:3,1:NI%nbPoint) + 
     &   C(i)*NI%BkHesPhi(i,1:3,1:3,1:NI%nbPoint)
      enddo

      err = OK()
      return
      end subroutine InterpBkNIHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpBkNIGamma(NI, C, Gamma, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:,:), intent(out) :: Gamma
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! CALCUL dG TENSEUR DE DEFORMATION AU POINT DE GAUSS K
      Gamma(1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         Gamma(1,1,1:NI%nbPoint) = 
     &   Gamma(1,1,1:NI%nbPoint) + 
     &   NI%BkGradPhi(i,1,1:NI%nbPoint)*C(i)

         Gamma(1,2,1:NI%nbPoint) = 
     &   Gamma(1,2,1:NI%nbPoint) + 
     &   0.5d0*(NI%BkGradPhi(i,2,1:NI%nbPoint)*C(i       ) +
     &          NI%BkGradPhi(i,1,1:NI%nbPoint)*C(i+NI%nbPhi))

         Gamma(1,3,1:NI%nbPoint) = 
     &   Gamma(1,3,1:NI%nbPoint) + 
     &   0.5d0*(NI%BkGradPhi(i,3,1:NI%nbPoint)*C(i         ) +
     &          NI%BkGradPhi(i,1,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         Gamma(2,2,1:NI%nbPoint) = 
     &   Gamma(2,2,1:NI%nbPoint) +
     &   NI%BkGradPhi(i,2,1:NI%nbPoint)*C(i+NI%nbPhi)

         Gamma(2,3,1:NI%nbPoint) = 
     &   Gamma(2,3,1:NI%nbPoint) +
     &   0.5d0*(NI%BkGradPhi(i,3,1:NI%nbPoint)*C(i+NI%nbPhi  ) +
     &          NI%BkGradPhi(i,2,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         Gamma(3,3,1:NI%nbPoint) = 
     &   Gamma(3,3,1:NI%nbPoint) +
     &   NI%BkGradPhi(i,3,1:NI%nbPoint)*C(i+2*NI%nbPhi)
      enddo 

! PAR SYMETRIE
      Gamma(2,1,1:NI%nbPoint) = Gamma(1,2,1:NI%nbPoint)
      Gamma(3,1,1:NI%nbPoint) = Gamma(1,3,1:NI%nbPoint)
      Gamma(3,2,1:NI%nbPoint) = Gamma(2,3,1:NI%nbPoint)

      err = OK()
      return
      end subroutine VectInterpBkNIGamma
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpBkNIOmega(NI, C, Omega, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:,:), intent(out) :: Omega
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! CALCUL dG TENSEUR DE DEFORMATION AU POINT DE GAUSS K
      Omega(1:3,1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         Omega(1,2,1:NI%nbPoint) = 
     &   Omega(1,2,1:NI%nbPoint) + 
     &   0.5d0*(NI%BkGradPhi(i,2,1:NI%nbPoint)*C(i       ) -
     &          NI%BkGradPhi(i,1,1:NI%nbPoint)*C(i+NI%nbPhi))

         Omega(1,3,1:NI%nbPoint) = 
     &   Omega(1,3,1:NI%nbPoint) + 
     &   0.5d0*(NI%BkGradPhi(i,3,1:NI%nbPoint)*C(i         ) -
     &          NI%BkGradPhi(i,1,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         Omega(2,3,1:NI%nbPoint) = 
     &   Omega(2,3,1:NI%nbPoint) +
     &   0.5d0*(NI%BkGradPhi(i,3,1:NI%nbPoint)*C(i+NI%nbPhi  ) -
     &          NI%BkGradPhi(i,2,1:NI%nbPoint)*C(i+2*NI%nbPhi))
      enddo 

! PAR ANTI-SYMETRIE
      Omega(2,1,1:NI%nbPoint) = -Omega(1,2,1:NI%nbPoint)
      Omega(3,1,1:NI%nbPoint) = -Omega(1,3,1:NI%nbPoint)
      Omega(3,2,1:NI%nbPoint) = -Omega(2,3,1:NI%nbPoint)

      err = OK()
      return
      end subroutine VectInterpBkNIOmega
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpBkNICurl(NI, C, CurlG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:), intent(out)   :: CurlG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      
! CALCUL dG ROTATIONNEL POINT DE GAUSS K
      CurlG(1:3,1:NI%nbPoint) = 0.0d0
      do i = 1, NI%nbPhi
         CurlG(1,1:NI%nbPoint) = 
     &   CurlG(1,1:NI%nbPoint) +
     &   (NI%BkGradPhi(i,2,1:NI%nbPoint)*C(i+2*NI%nbPhi) -
     &    NI%BkGradPhi(i,3,1:NI%nbPoint)*C(i+NI%nbPhi  ))
     
         CurlG(2,1:NI%nbPoint) = 
     &   CurlG(2,1:NI%nbPoint) + 
     &   (NI%BkGradPhi(i,3,1:NI%nbPoint)*C(i         ) -
     &    NI%BkGradPhi(i,1,1:NI%nbPoint)*C(i+2*NI%nbPhi))

         CurlG(3,1:NI%nbPoint) = 
     &   CurlG(3,1:NI%nbPoint) + 
     &   (NI%BkGradPhi(i,1,1:NI%nbPoint)*C(i+NI%nbPhi) -
     &    NI%BkGradPhi(i,2,1:NI%nbPoint)*C(i       ))      
      enddo 

      err = OK()
      return
      end subroutine VectInterpBkNICurl      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine InterpBkNIDivGrad(NI, C, DivGradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:), intent(out)     :: DivGradG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i 
      
! evalNIUATION DE GRADIENT DE F AUX POINT DE GAUSS DESIRES
      DivGradG(1:NI%nbPoint) = 0.0d0
      
      do i = 1, NI%nbPhi
         DivGradG(1:NI%nbPoint) = 
     &   DivGradG(1:NI%nbPoint) + 
     &   (NI%BkHesPhi(i,1,1,1:NI%nbPoint) + 
     &    NI%BkHesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%BkHesPhi(i,3,3,1:NI%nbPoint))*C(i)
      enddo 

      err = OK()
      return
      end subroutine InterpBkNIDivGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpBkNIDivGrad(NI, C, DivGradG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:), intent(out)   :: DivGradG
      integer, intent(out)                            :: err


! VARIABLE(S)
      integer                                   :: i
      
! CALCUL DE LA DIVERGENCE dG TENSEUR DE DEFORMATION 
      DivGradG(1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         DivGradG(1,1:NI%nbPoint) = 
     &   DivGradG(1,1:NI%nbPoint) +
     &   (NI%BkHesPhi(i,1,1,1:NI%nbPoint) +
     &    NI%BkHesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%BkHesPhi(i,3,3,1:NI%nbPoint))*C(i) 

         DivGradG(2,1:NI%nbPoint) = 
     &   DivGradG(2,1:NI%nbPoint) +
     &   (NI%BkHesPhi(i,1,1,1:NI%nbPoint) +
     &    NI%BkHesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%BkHesPhi(i,3,3,1:NI%nbPoint))*C(NI%nbPhi + i)

         DivGradG(3,1:NI%nbPoint) = 
     &   DivGradG(3,1:NI%nbPoint) +
     &   (NI%BkHesPhi(i,1,1,1:NI%nbPoint) +
     &    NI%BkHesPhi(i,2,2,1:NI%nbPoint) +
     &    NI%BkHesPhi(i,3,3,1:NI%nbPoint))*C(2*NI%nbPhi + i)
      enddo 

      err = OK()
      return
      end subroutine VectInterpBkNIDivGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectInterpBkNIDivGamma(NI, C, DivGamma, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, dimension(:), intent(in)      :: C
      double precision, dimension(:,:), intent(out)   :: DivGamma
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      
! CALCUL DE LA DIVERGENCE dG TENSEUR DE DEFORMATION 
      DivGamma(1:3,1:NI%nbPoint) = 0.0d0

      do i = 1, NI%nbPhi
         DivGamma(1,1:NI%nbPoint) = 
     &   DivGamma(1,1:NI%nbPoint) +
     &   (      NI%BkHesPhi(i,1,1,1:NI%nbPoint) +
     &    0.5d0*NI%BkHesPhi(i,2,2,1:NI%nbPoint) +
     &    0.5d0*NI%BkHesPhi(i,3,3,1:NI%nbPoint))*C(i) +
     &   NI%BkHesPhi(i,2,1,1:NI%nbPoint)*C(NI%nbPhi + i)*0.5d0 +
     &   NI%BkHesPhi(i,3,1,1:NI%nbPoint)*C(2*NI%nbPhi + i)*0.5d0

         DivGamma(2,1:NI%nbPoint) = 
     &   DivGamma(2,1:NI%nbPoint) +
     &   (0.5d0*NI%BkHesPhi(i,1,1,1:NI%nbPoint) +
     &          NI%BkHesPhi(i,2,2,1:NI%nbPoint) +
     &    0.5d0*NI%BkHesPhi(i,3,3,1:NI%nbPoint))*C(NI%nbPhi + i) +
     &   NI%BkHesPhi(i,1,2,1:NI%nbPoint)*C(i)*0.5d0 +
     &   NI%BkHesPhi(i,3,2,1:NI%nbPoint)*C(2*NI%nbPhi + i)*0.5d0

         DivGamma(3,1:NI%nbPoint) = 
     &   DivGamma(3,1:NI%nbPoint) +
     &   (0.5d0*NI%BkHesPhi(i,1,1,1:NI%nbPoint) +
     &    0.5d0*NI%BkHesPhi(i,2,2,1:NI%nbPoint) +
     &          NI%BkHesPhi(i,3,3,1:NI%nbPoint))*C(2*NI%nbPhi + i) +
     &   NI%BkHesPhi(i,1,3,1:NI%nbPoint)*C(i)*0.5d0 +
     &   NI%BkHesPhi(i,2,3,1:NI%nbPoint)*C(NI%nbPhi + i)*0.5d0
      enddo 

      err = OK()
      return
      end subroutine VectInterpBkNIDivGamma    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftBkNIGrad(NI, dG, GradG, n, k, GradGdG, err)
      implicit none 
! ARGGMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:), intent(in)      :: GradG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:), intent(out)     :: GradGdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftBkNIGrad')
         return
      endif
      
! CALCGL DE LA VARIATION DG GRADIENT
      GradGdG(1:3) = GradG(1:3) + NI%BkGradPhi(n,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftBkNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ShiftBkNIHes(NI, dG, HesG, n, k, HesGdG, err)
      implicit none 
! ARGGMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: HesG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: HesGdG
      integer, intent(out)                            :: err 
      
! VERIFICATION 
      if(n <=0 .or. n > NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'ShiftBkNIHes')
         return
      endif
      
! CALCGL DE LA VARIATION DG GRADIENT
      HesGdG(1:3,1:3) = HesG(1:3,1:3) + NI%BkHesPhi(n,1:3,1:3,k)*dG

      err = OK()
      return
      end subroutine ShiftBkNIHes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectShiftBkNIGrad(NI, dg, GradG, n, k, GradGdG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: GradG
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: GradGdG
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: nMod         = 0
      
! VERIFICATION 
      if(n <=0 .or. n > 3*NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'VectShiftBkNIGrad')
         return
      endif

! INITIALISATION
      nMod = mod(n,NI%nbPhi)
      if(nMod == 0) then
         nMod = NI%nbPhi
      endif

! CALCUL DE LA VARIATION dG GRADIENT
      if(n <= NI%nbPhi) then
         GradGdG(1,1:3) = GradG(1,1:3)+NI%BkGradPhi(nMod,1:3,k)*dG
         GradGdG(2,1:3) = GradG(2,1:3)
         GradGdG(3,1:3) = GradG(3,1:3)

      elseif(n <= 2*NI%nbPhi) then
         GradGdG(1,1:3) = GradG(1,1:3)
         GradGdG(2,1:3) = GradG(2,1:3)+NI%BkGradPhi(nMod,1:3,k)*dG
         GradGdG(3,1:3) = GradG(3,1:3)

      else
         GradGdG(1,1:3) = GradG(1,1:3)
         GradGdG(2,1:3) = GradG(2,1:3)
         GradGdG(3,1:3) = GradG(3,1:3)+NI%BkGradPhi(nMod,1:3,k)*dG
      endif

      err = OK()
      return
      end subroutine VectShiftBkNIGrad
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectShiftBkNIGamma(NI, dG, Gamma, n, k, GammadG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: Gamma
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: GammadG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nMod         = 0

      double precision                          :: dG1          = 0.0d0
      double precision                          :: dG2          = 0.0d0
      double precision                          :: dG3          = 0.0d0

! VERIFICATION
      if(n <=0 .or. n > 3*NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'VectShiftBkNIGamma')
         return
      endif

! INITIALISATION
      dG1 = 0.0d0
      dG2 = 0.0d0
      dG3 = 0.0d0

      nMod = mod(n,NI%nbPhi)
      if(nMod == 0) then
         nMod = NI%nbPhi
      endif

! CALCUL DE LA VARIATION dG TENSEUR DE DEFORMATION 
      if(n <= NI%nbPhi) then
         dG1 = dG
      elseif(n <= 2*NI%nbPhi) then
         dG2 = dG
      else
         dG3 = dG
      endif

      GammadG(1,1) = Gamma(1,1)              + 
     &                NI%BkGradPhi(nMod,1,k)*dG1

      GammadG(1,2) = Gamma(1,2)                   + 
     &                0.5d0*(NI%BkGradPhi(nMod,2,k)*dG1 +
     &                       NI%BkGradPhi(nMod,1,k)*dG2)

      GammadG(1,3) = Gamma(1,3)                   + 
     &                0.5d0*(NI%BkGradPhi(nMod,3,k)*dG1 +
     &                       NI%BkGradPhi(nMod,1,k)*dG3)

      GammadG(2,1) = GammadG(1,2)

      GammadG(2,2) = Gamma(2,2)              + 
     &                NI%BkGradPhi(nMod,2,k)*dG2

      GammadG(2,3) = Gamma(2,3)                   +
     &                0.5d0*(NI%BkGradPhi(nMod,3,k)*dG2 +
     &                       NI%BkGradPhi(nMod,2,k)*dG3)

      GammadG(3,1) = GammadG(1,3)

      GammadG(3,2) = GammadG(2,3)

      GammadG(3,3) = Gamma(3,3)              + 
     &                NI%BkGradPhi(nMod,3,k)*dG3

      err = OK()
      return
      end subroutine VectShiftBkNIGamma
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VectShiftBkNIOmega(NI, dG, Omega, n, k, OmegadG, err)
      implicit none 
! ARGUMENT(S)
      type(NodalInterp), intent(in)                   :: NI
      double precision, intent(in)                    :: dG
      double precision, dimension(:,:), intent(in)    :: Omega
      integer, intent(in)                             :: n
      integer, intent(in)                             :: k
      double precision, dimension(:,:), intent(out)   :: OmegadG
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nMod         = 0

      double precision                          :: dG1          = 0.0d0
      double precision                          :: dG2          = 0.0d0
      double precision                          :: dG3          = 0.0d0

! VERIFICATION
      if(n <=0 .or. n > 3*NI%nbPhi)then 
         err = FAILURE()
         call WriteErrMessage(err,'VectShiftBkNIOmega')
         return
      endif

! INITIALISATION
      dG1 = 0.0d0
      dG2 = 0.0d0
      dG3 = 0.0d0

      nMod = mod(n,NI%nbPhi)
      if(nMod == 0) then
         nMod = NI%nbPhi
      endif

! CALCUL DE LA VARIATION dG TENSEUR DE DEFORMATION 
      if(n <= NI%nbPhi) then
         dG1 = dG
      elseif(n <= 2*NI%nbPhi) then
         dG2 = dG
      else
         dG3 = dG
      endif

      OmegadG(1,2) = Omega(1,2)                   + 
     &                0.5d0*(NI%BkGradPhi(nMod,2,k)*dG1 -
     &                       NI%BkGradPhi(nMod,1,k)*dG2)

      OmegadG(1,3) = Omega(1,3)                   + 
     &                0.5d0*(NI%BkGradPhi(nMod,3,k)*dG1 -
     &                       NI%BkGradPhi(nMod,1,k)*dG3)

      OmegadG(2,3) = Omega(2,3)                   +
     &                0.5d0*(NI%BkGradPhi(nMod,3,k)*dG2 -
     &                       NI%BkGradPhi(nMod,2,k)*dG3)

      OmegadG(2,1) = -OmegadG(1,2)

      OmegadG(3,1) = -OmegadG(1,3)

      OmegadG(3,2) = -OmegadG(2,3)

      err = OK()
      return
      end subroutine VectShiftBkNIOmega
!======================================================================!
!                                                                      !
!======================================================================!
      end module NodalInterpolationMod
