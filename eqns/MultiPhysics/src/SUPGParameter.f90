      module SUPGParameterMod
      use IOStreamMod
      use ErrorMod
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
      character(len=8), parameter, private      :: TAUTYPE = 'OPTIMAL'
!      character(len=8), parameter, private      :: TAUTYPE = 'SHAKIB'
!      character(len=8), parameter, private      :: TAUTYPE = 'SHAKIB2'
!      character(len=8), parameter, private      :: TAUTYPE = 'DBLASYMP'
!      character(len=8), parameter, private      :: TAUTYPE = 'CRITIC'

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!      
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function evalTau(G, elDim, K, err)
      implicit none
! ARGUMENT(S)

      double precision, dimension(:), intent(in)      :: G
      double precision, dimension(:), intent(in)      :: elDim
      double precision, intent(in)                    :: K
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: he
      double precision                          :: NRMG
      double precision                          :: omega

! CALCUL DE TAU
      NRMG = G(1)*G(1) + G(2)*G(2) + G(3)*G(3)
      NRMG = DSQRT(NRMG)

      if(NRMG < 1.0d-6)then
         evalTau = 0.0d0
         return
      endif

      he = 
     &   elDim(1)*G(1) * elDim(1)*G(1) +
     &   elDim(2)*G(2) * elDim(2)*G(2) +
     &   elDim(3)*G(3) * elDim(3)*G(3)
      he = DSQRT(he)/NRMG

      omega   = evalOmega(he, NRMG, K)
      evalTau = he*omega/(2.0d0*NRMG)

      err = OK()
      return
      end function evalTau
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function evalDelta(G, elDim, K, err)
      implicit none
! ARGUMENT(S)
      double precision, dimension(:), intent(in)      :: G
      double precision, dimension(:), intent(in)      :: elDim
      double precision, intent(in)                    :: K
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: he
      double precision                          :: NRMG
      double precision                          :: omega

! CALCUL DE DELTA
      NRMG = G(1)*G(1) + G(2)*G(2) + G(3)*G(3)
      NRMG = DSQRT(NRMG)

      if(NRMG < 1.0d-6)then
         evalDelta = 0.0d0
         return
      endif

      he = 
     &   elDim(1)*G(1) * elDim(1)*G(1) +
     &   elDim(2)*G(2) * elDim(2)*G(2) +
     &   elDim(3)*G(3) * elDim(3)*G(3)
      he = DSQRT(he)/NRMG
      
      omega     = evalOmega(he, NRMG, K)
      evalDelta = 0.5d0*he*NRMG*omega

      err = OK()
      return
      end function evalDelta
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function evalOmega(he, NRMG, K)
      implicit none 
! ARGUMENT(S)
      double precision, intent(in)              :: he
      double precision, intent(in)              :: NRMG
      double precision, intent(in)              :: K

! VARIABLE(S)
      double precision                          :: Pe

! EXCEPTION
      if(abs(K) < 1.0d-12)then
         evalOmega = 1.0d0
         return
      endif

! CALCUL DU NOMBRE DE PECLET
!       Pe    = NRMG*he/(2.0d0*K)

! OPTIMAL
      select case(trim(TAUTYPE))
      case('OPTIMAL')
         Pe    = NRMG*he/(2.0d0*K)
         evalOmega = 1.0d0/tanh(Pe)-1.0d0/Pe

! SHAKIB
      case('SHAKIB')
         Pe    = NRMG*he/(2.0d0*K)
         evalOmega = 1.0d0/sqrt(1.0d0+1.0d0/Pe**2.0d0)

! SHAKIB
      case('SHAKIB2')
         Pe    = NRMG*he/(2.0d0*K)
         evalOmega = 1.0d0/sqrt(1.0d0+9.0d0/Pe**2.0d0)

! DOUBLEMENT ASYMPTOTIQUE
      case('DBLASYMP')
         Pe    = NRMG*he/(2.0d0*K)
         if(0.0d0<=Pe .and. Pe<1.0d0)then
            evalOmega = Pe
         else
            evalOmega = 1.0d0
         endif

! CRITIQUE
      case('CRITIC')
         Pe    = NRMG*he/(2.0d0*K)
         if(0.0d0<=Pe .and. Pe<=1.0d0)then
            evalOmega = 0.0d0
         else
            evalOmega = 1.0d0-1.0d0/Pe
         endif

      case default
         call WriteErrMessage(INVALID_ARG_ERR(), 'evalOmega')
      end select

      return
      end function evalOmega
!======================================================================!
!                                                                      !
!======================================================================!           
      end module SUPGParameterMod