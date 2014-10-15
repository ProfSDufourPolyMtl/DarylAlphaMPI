      module FittingMod
      use IOStreamMod
      use ErrorMod
      use BlasAddonsMod 
      use HSL_MA57_DOUBLE
      use HSL_ZD11_double, Only : ZD11_type
      implicit none 

!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type :: RegressionData
      private
      integer                                   :: deg         = 1

      double precision, dimension(:,:), pointer :: APt         => NULL()
      integer                                   :: APtRowDim   = 0
      integer                                   :: APtColDim   = 0
      type( ZD11_TYPE )                         :: A         ! = APtAP

      double precision, dimension(:), pointer   :: zeta        => NULL()
      double precision, dimension(:,:), pointer :: GradZeta    => NULL()
      double precision,dimension(:,:,:),pointer :: HesZeta     => NULL()
      double precision, dimension(:), pointer   :: Coef       => NULL()

      type( MA57_FACTORS )                      :: factors  
      type( MA57_CONTROL )                      :: control  
      type( MA57_AINFO )                        :: ainfo    
      type( MA57_FINFO )                        :: finfo    
      type( MA57_SINFO )                        :: sinfo    

      logical                                   :: INITIALIZED  =.false.
      end type RegressionData

!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: RegressionSolve0
      private                                   :: RegressionSolve1
      private                                   :: RegressionSolve2
      private                                   :: RegressionMultiSolve0
      private                                   :: RegressionMultiSolve1
      private                                   :: RegressionMultiSolve2

!======================================================================!
! LES INTERFACES (POLYMORPHISME)                                       !
!======================================================================!
! NOTE : SI VOUS VOULEZ LES ETENDRE, FAITES ATTENTION AUX PROTOTYPES.
      interface RegressionSolve
         module procedure RegressionSolve00, 
     &                    RegressionSolve0, 
     &                    RegressionSolve1, 
     &                    RegressionSolve2,
     &                    RegressionMultiSolve0,
     &                    RegressionMultiSolve1,
     &                    RegressionMultiSolve2
      end interface RegressionSolve

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionInitialize(RD, deg, P, nbP, err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      integer, intent(in)                             :: deg
      double precision, dimension(:,:), intent(in)    :: P
      integer, intent(in)                             :: nbP
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: n

! VERIFICATION
      if(RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionInitialize')
         return
      endif

! VERIFICATION
      if(nbP < getRegressionBaseDim(deg))then
         err = DIMENSION_ERR()
         call WriteErrMessage(err ,'RegressionInitialize')
         return
      endif

! INITIALISATION
! A = APtAP EST SYMETRIQUE DEFINIE POSITIVE (QUAND LES CHOSES SONT BIEN
! FAITES).  POUR MA57 ON A BESOIN D'EMMAGASINER SEULEMENT LA PARTIE 
! TRIANGULAIRE INFERIEURE.
      RD%deg  = deg

      RD%A%m  = getRegressionBaseDim(deg)
      RD%A%n  = RD%A%m
      RD%A%ne = (RD%A%m + 1)*RD%A%m/2

      RD%APtRowDim = RD%A%m
      RD%APtColDim = nbP

! ALLOCATION
      allocate(RD%APt(RD%APtRowDim,RD%APtColDim), stat=err)
      if(err==0) allocate(RD%A%Val(RD%A%ne), stat=err)
      if(err==0) allocate(RD%A%Col(RD%A%ne), stat=err)
      if(err==0) allocate(RD%A%Row(RD%A%ne), stat=err)
      if(err==0) allocate(RD%zeta(RD%A%m), stat=err)
      if(err==0) allocate(RD%GradZeta(RD%A%m,3), stat=err)
      if(err==0) allocate(RD%HesZeta(RD%A%m,3,3), stat=err)
      if(err==0) allocate(RD%Coef(RD%A%m), stat=err)

      if(err /= 0) then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'RegressionInitialize')
         return
      endif

! MISE A ZERO
      RD%APt = 0.0d0
      call DZEROS(RD%A%ne, RD%A%Val)

! CONSTRUCTION DES MATRICES DU SYSTEME DES MOINDRES CARRES 
      do k = 1, nbP
         call RegressionBase(RD%deg, P(:,k), RD%zeta)
         do i = 1, RD%A%m
            do j = 1, i
               n = (i*(i-1)/2 + j)
               RD%A%Val(n) = RD%A%Val(n) + RD%zeta(i)*RD%zeta(j)
               RD%A%Row(n) = i
               RD%A%Col(n) = j
            enddo 
         enddo 

         RD%APt(1:RD%APtRowDim,k) = RD%zeta(1:RD%APtRowDim)
      enddo 


! FACTORISATION DE A AVEC MA57
      call MA57_INITIALIZE(RD%factors, RD%control)

      RD%control%sp       = IOS_STDOUT
      RD%control%ldiag    = 2
      RD%control%ordering = 4

      call MA57_ANALYSE(RD%A,RD%factors,RD%control,RD%ainfo)
      err = RD%ainfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionInitialize')
         return
      endif

      call MA57_FACTORIZE(RD%A,RD%factors,RD%control,RD%finfo)
      err = RD%finfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionInitialize')
         return
      endif

! ACTIVATION
      RD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine RegressionInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionSolve00(RD, F, FGradFHesF, err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:), intent(out)     :: FGradFHesF
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionSolve00')
         return
      endif

! RESOLUTION DU SYSTEME DES MOINDRES CARRES
! Coef = APt*F
      call dgemv
     &  ( 
     &  'N', RD%APtRowDim, RD%APtColDim, 1.0d0, RD%APt, 
     &  RD%APtRowDim, F, 1, 0.0d0, RD%Coef, 1 
     &  )

! Coef = (APtAp^-1)*APt*F
      call MA57_SOLVE(RD%A,RD%factors,RD%Coef,RD%control,RD%sinfo)
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionSolve00')
         return
      endif

! COPIE DU RESULTAT
      FGradFHesF = RD%Coef

      err = OK()
      return
      end subroutine RegressionSolve00
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionSolve0(RD, F, Nj, FNj, err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:), intent(in)      :: Nj
      double precision, intent(out)                   :: FNj
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i 

! VERIFICATION
      if(.not. RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionSolve0')
         return
      endif

! RESOLUTION DU SYSTEME DES MOINDRES CARRES
! Coef = APt*F
      call dgemv
     &  ( 
     &  'N', RD%APtRowDim, RD%APtColDim, 1.0d0, RD%APt, 
     &  RD%APtRowDim, F, 1, 0.0d0, RD%Coef, 1 
     &  )

! Coef = (APtAp^-1)*APt*F
      call MA57_SOLVE(RD%A,RD%factors,RD%Coef,RD%control,RD%sinfo)
      err = RD%sinfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionSolve0')
         return
      endif

! EVALUATION DE FNj
      call RegressionBase(RD%deg, Nj, RD%zeta)

      FNj = 0.0d0
      do i = 1, RD%A%m
         FNj = FNj + RD%Coef(i)*RD%zeta(i)
      enddo 

      err = OK()
      return
      end subroutine RegressionSolve0
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionMultiSolve0(RD, F, Nj, nbNj, FNj, err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: Nj
      integer, intent(in)                             :: nbNj
      double precision, dimension(:), intent(out)     :: FNj
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i 
      integer                                         :: k

! VERIFICATION
      if(.not. RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionMultiSolve0')
         return
      endif

! RESOLUTION DU SYSTEME DES MOINDRES CARRES
! Coef = APt*F
      call dgemv
     &  ( 
     &  'N', RD%APtRowDim, RD%APtColDim, 1.0d0, RD%APt, 
     &  RD%APtRowDim, F, 1, 0.0d0, RD%Coef, 1 
     &  )

! Coef = (APtAp^-1)*APt*F
      call MA57_SOLVE(RD%A,RD%factors,RD%Coef,RD%control,RD%sinfo)
      err = RD%sinfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionMultiSolve0')
         return
      endif

! EVALUATION DES FNj
      FNj = 0.0d0
      do k = 1, nbNj
         call RegressionBase(RD%deg, Nj(:,k), RD%zeta)

         do i = 1, RD%A%m
            FNj(k) = FNj(k) + RD%Coef(i)*RD%zeta(i)
         enddo 
      enddo

      err = OK()
      return
      end subroutine RegressionMultiSolve0
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionSolve1(RD, F, Nj, FNj, GradFNj, err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:), intent(in)      :: Nj
      double precision, intent(out)                   :: FNj
      double precision, dimension(:), intent(out)     :: GradFNj
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i 

! VERIFICATION
      if(.not. RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionSolve1')
         return
      endif

! RESOLUTION DU SYSTEME DES MOINDRES CARRES
! Coef = APt*F
      call dgemv
     &  ( 
     &  'N', RD%APtRowDim, RD%APtColDim, 1.0d0, RD%APt, 
     &  RD%APtRowDim, F, 1, 0.0d0, RD%Coef, 1 
     &  )

      call MA57_SOLVE(RD%A,RD%factors,RD%Coef,RD%control,RD%sinfo)
      err = RD%sinfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionSolve1')
         return
      endif

! EVALUATION DE FNj ET GradFNj
! Coef = (APtAp^-1)*APt*F
      call RegressionBase(RD%deg, Nj, RD%zeta)
      call RegressionGradBase(RD%deg, Nj, RD%GradZeta)

      FNj     = 0.0d0
      GradFNj = 0.0d0
      do i = 1, RD%A%m
         FNj     = FNj     + RD%Coef(i)*RD%zeta(i)
         GradFNj = GradFNj + RD%Coef(i)*RD%GradZeta(i,:)
      enddo 

      err = OK()
      return
      end subroutine RegressionSolve1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionMultiSolve1(RD,F,Nj,nbNj,FNj,GradFNj,err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: Nj
      integer, intent(in)                             :: nbNj
      double precision, dimension(:), intent(out)     :: FNj
      double precision, dimension(:,:), intent(out)   :: GradFNj
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i 
      integer                                         :: k

! VERIFICATION
      if(.not. RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionMultiSolve1')
         return
      endif

! RESOLUTION DU SYSTEME DES MOINDRES CARRES
! Coef = APt*F
      call dgemv
     &  ( 
     &  'N', RD%APtRowDim, RD%APtColDim, 1.0d0, RD%APt, 
     &  RD%APtRowDim, F, 1, 0.0d0, RD%Coef, 1 
     &  )

      call MA57_SOLVE(RD%A,RD%factors,RD%Coef,RD%control,RD%sinfo)
      err = RD%sinfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionMultiSolve1')
         return
      endif

! EVALUATION DE FNj ET GradFNj
! Coef = (APtAp^-1)*APt*F
      FNj     = 0.0d0
      GradFNj = 0.0d0

      do k = 1, nbNj
         call RegressionBase(RD%deg, Nj(:,k), RD%zeta)
         call RegressionGradBase(RD%deg, Nj(:,k), RD%GradZeta)

         do i = 1, RD%A%m
            FNj(k)       = FNj(k)       + RD%Coef(i)*RD%zeta(i)
            GradFNj(:,k) = GradFNj(:,k) + RD%Coef(i)*RD%GradZeta(i,:)
         enddo 
      enddo

      err = OK()
      return
      end subroutine RegressionMultiSolve1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionSolve2(RD, F, Nj, FNj, GradFNj, HesFNj, err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:), intent(in)      :: Nj
      double precision, intent(out)                   :: FNj
      double precision, dimension(:), intent(out)     :: GradFNj
      double precision, dimension(:,:), intent(out)   :: HesFNj
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i 

! VERIFICATION
      if(.not. RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionSolve2')
         return
      endif

! RESOLUTION DU SYSTEME DES MOINDRES CARRES
! Coef = APt*F
      call dgemv
     &  ( 
     &  'N', RD%APtRowDim, RD%APtColDim, 1.0d0, RD%APt,
     &  RD%APtRowDim, F, 1, 0.0d0, RD%Coef, 1 
     &  )

      call MA57_SOLVE(RD%A,RD%factors,RD%Coef,RD%control,RD%sinfo)
      err = RD%sinfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionSolve2')
         return
      endif

! EVALUATION DE FNj, GradFNj ET HesFNj
! Coef = (APtAp^-1)*APt*F
      call RegressionBase(RD%deg, Nj, RD%zeta)
      call RegressionGradBase(RD%deg, Nj, RD%GradZeta)
      call RegressionHesBase(RD%deg, Nj, RD%HesZeta)

      FNj     = 0.0d0
      GradFNj = 0.0d0
      HesFNj  = 0.0d0

      do i = 1, RD%A%m
         FNj     = FNj     + RD%Coef(i)*RD%zeta(i)
         GradFNj = GradFNj + RD%Coef(i)*RD%GradZeta(i,:)
         HesFNj  = HesFNj  + RD%Coef(i)*RD%HesZeta(i,:,:)
      enddo 

      err = OK()
      return
      end subroutine RegressionSolve2
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionMultiSolve2
     &  (
     &  RD, F, Nj, nbNj, FNj, GradFNj, HesFNj, err
     &  )
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      double precision, dimension(:), intent(in)      :: F
      double precision, dimension(:,:), intent(in)    :: Nj
      integer, intent(in)                             :: nbNj
      double precision, dimension(:), intent(out)     :: FNj
      double precision, dimension(:,:), intent(out)   :: GradFNj
      double precision, dimension(:,:,:), intent(out) :: HesFNj
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: i 
      integer                                         :: k

! VERIFICATION
      if(.not. RD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err ,'RegressionMultiSolve2')
         return
      endif

! RESOLUTION DU SYSTEME DES MOINDRES CARRES
! Coef = APt*F
      call dgemv
     &  ( 
     &  'N', RD%APtRowDim, RD%APtColDim, 1.0d0, RD%APt,
     &  RD%APtRowDim, F, 1, 0.0d0, RD%Coef, 1 
     &  )

      call MA57_SOLVE(RD%A,RD%factors,RD%Coef,RD%control,RD%sinfo)
      err = RD%sinfo%flag
      if(err /= 0)then
         err = FAILURE()
         call WriteErrMessage(err, 'RegressionMultiSolve2')
         return
      endif

! EVALUATION DE FNj, GradFNj ET HesFNj
! Coef = (APtAp^-1)*APt*F
      FNj     = 0.0d0
      GradFNj = 0.0d0
      HesFNj  = 0.0d0

      do k = 1, nbNj
         call RegressionBase(RD%deg, Nj(:,k), RD%zeta)
         call RegressionGradBase(RD%deg, Nj(:,k), RD%GradZeta)
         call RegressionHesBase(RD%deg, Nj(:,k), RD%HesZeta)

         do i = 1, RD%A%m
            FNj(k)        = FNj(k)       + RD%Coef(i)*RD%zeta(i)
            GradFNj(:,k)  = GradFNj(:,k) + RD%Coef(i)*RD%GradZeta(i,:)
            HesFNj(:,:,k) = HesFNj(:,:,k)+ RD%Coef(i)*RD%HesZeta(i,:,:)
         enddo 
      enddo

      err = OK()
      return
      end subroutine RegressionMultiSolve2
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionBase(deg, P, zeta)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: deg
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:), intent(out)     :: zeta

! EVALUATION DES FONCTION DE BASE AU POINT P
      select case(deg)
      case(1)
         zeta(1) = 1.0d0
         zeta(2) = P(1)
         zeta(3) = P(2)
         zeta(4) = P(3)

      case(2)
         zeta(1)  = 1.0d0
         zeta(2)  = P(1)
         zeta(3)  = P(2)
         zeta(4)  = P(3)
         zeta(5)  = P(1)*P(1)*0.5d0
         zeta(6)  = P(2)*P(2)*0.5d0
         zeta(7)  = P(3)*P(3)*0.5d0
         zeta(8)  = P(1)*P(2)
         zeta(9)  = P(1)*P(3)
         zeta(10) = P(2)*P(3)
      end select

      return
      end subroutine RegressionBase
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionGradBase(deg, P, GradZeta)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: deg
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:), intent(out)   :: GradZeta

! EVALUATION DES FONCTION DE Grad AU POINT P
      select case(deg)
      case(1)
         GradZeta(1,1) = 0.0d0
         GradZeta(1,2) = 0.0d0
         GradZeta(1,3) = 0.0d0

         GradZeta(2,1) = 1.0d0
         GradZeta(2,2) = 0.0d0
         GradZeta(2,3) = 0.0d0

         GradZeta(3,1) = 0.0d0
         GradZeta(3,2) = 1.0d0
         GradZeta(3,3) = 0.0d0

         GradZeta(4,1) = 0.0d0
         GradZeta(4,2) = 0.0d0
         GradZeta(4,3) = 1.0d0
         
      case(2)
         GradZeta(1,1)  = 0.0d0
         GradZeta(1,2)  = 0.0d0
         GradZeta(1,3)  = 0.0d0

         GradZeta(2,1)  = 1.0d0
         GradZeta(2,2)  = 0.0d0
         GradZeta(2,3)  = 0.0d0

         GradZeta(3,1)  = 0.0d0
         GradZeta(3,2)  = 1.0d0
         GradZeta(3,3)  = 0.0d0

         GradZeta(4,1)  = 0.0d0
         GradZeta(4,2)  = 0.0d0
         GradZeta(4,3)  = 1.0d0

         GradZeta(5,1)  = P(1)
         GradZeta(5,2)  = 0.0d0
         GradZeta(5,3)  = 0.0d0

         GradZeta(6,1)  = 0.0d0
         GradZeta(6,2)  = P(2)
         GradZeta(6,3)  = 0.0d0

         GradZeta(7,1)  = 0.0d0
         GradZeta(7,2)  = 0.0d0
         GradZeta(7,3)  = P(3)

         GradZeta(8,1)  = P(2)
         GradZeta(8,2)  = P(1)
         GradZeta(8,3)  = 0.0d0

         GradZeta(9,1)  = P(3)
         GradZeta(9,2)  = 0.0d0
         GradZeta(9,3)  = P(1)

         GradZeta(10,1) = 0.0d0
         GradZeta(10,2) = P(3)
         GradZeta(10,3) = P(2)
      end select

      return
      end subroutine RegressionGradBase
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionHesBase(deg, P, HesZeta)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: deg
      double precision, dimension(:), intent(in)      :: P
      double precision, dimension(:,:,:), intent(out) :: HesZeta

! EVALUATION DES FONCTION DE Hes AU POINT P
      select case(deg)
      case(1)
         HesZeta = 0.0d0

      case(2)
         HesZeta         = 0.0d0

         HesZeta(5,1,1)  = 1.0d0
         HesZeta(6,2,2)  = 1.0d0
         HesZeta(7,3,3)  = 1.0d0
         HesZeta(8,1,2)  = 1.0d0
         HesZeta(8,2,1)  = 1.0d0
         HesZeta(9,1,3)  = 1.0d0
         HesZeta(9,3,1)  = 1.0d0
         HesZeta(10,2,3) = 1.0d0
         HesZeta(10,3,2) = 1.0d0
      end select

      return
      end subroutine RegressionHesBase
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getRegressionBaseDim(deg)
      implicit none 
! ARGUMENTS
      integer, intent(in)                       :: deg
      
! INITIALISATION
      getRegressionBaseDim = 0
      if(deg == 1) getRegressionBaseDim = 4
      if(deg == 2) getRegressionBaseDim = 10

      return
      end function getRegressionBaseDim
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RegressionFinalize(RD, err)
      implicit none
! ARGUMENTS
      type(RegressionData), intent(inout)             :: RD
      integer, intent(out)                            :: err

! ON TERMINE MA57
      call MA57_FINALIZE(RD%factors,RD%control,err)

! DESALLOCATION 
      if(allocated(RD%A%Val))     deallocate(RD%A%Val)
      if(associated(RD%A%Row))    deallocate(RD%A%Row)
      if(associated(RD%A%Col))    deallocate(RD%A%Col)
      if(associated(RD%APt))      deallocate(RD%APt)
      if(associated(RD%zeta))     deallocate(RD%zeta)
      if(associated(RD%GradZeta)) deallocate(RD%GradZeta)
      if(associated(RD%HesZeta))  deallocate(RD%HesZeta)
      if(associated(RD%Coef))    deallocate(RD%Coef)

      nullify(RD%A%Row)
      nullify(RD%A%Col)
      nullify(RD%APt)
      nullify(RD%zeta)
      nullify(RD%GradZeta)
      nullify(RD%HesZeta)
      nullify(RD%Coef)

      RD%deg  = 1

      RD%A%m  = 0
      RD%A%n  = 0
      RD%A%ne = 0

      RD%APtRowDim = 0
      RD%APtColDim = 0

! DESACTIVATION
      RD%INITIALIZED = .false.

      err = OK()
      return
      end subroutine RegressionFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      end module FittingMod