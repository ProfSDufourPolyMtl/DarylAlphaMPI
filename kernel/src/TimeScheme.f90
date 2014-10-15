      module TimeSchemeMod
      use ErrorMod
      use MPI_BlasAddonsMod
      use TypeExtensionMod
      implicit none 
! NOTE :
!       L'OPTION TSDMEM EST UN RECODAGE EN FORTRAN 90 DE L'ALGORITHME 
!       TSD DE SUNDIALS QUI EST UN RECODAGE EN C DE L'ALGORITHME EN 
!       FORTRAN 77 (PLEIN DE GOTO CACA) DE PETZOLD TSDMEM. BREF, C'EST 
!       LA COPIE D'UNE COPIE => BOUM!!! 
!       
! REMARQUE :
!       JE NE METTRAI PAS PLEIN DE REFERENCES QUI N'EN FINISSENT PLUS.
!       J'UTILISERAI SEULEMEMNT LE PREFIX TSDMEM OU TSD. 
!       
!       DARTH FORTRAN
! 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
      integer, parameter, private               :: CONVERGE   = 100
      integer, parameter, private               :: GOON       = 101
      integer, parameter, private               :: DIVERGE    = 102
      integer, parameter, private               :: RAISE      = 103
      integer, parameter, private               :: LOWER      = 104
      integer, parameter, private               :: MAINTAIN   = 105
      integer, parameter, private               :: UNSET      = 106
      
      integer, parameter, private               :: MAXORDER   = 5
      integer, parameter                        :: MAXNBSOL   = 8
      integer, parameter, private               :: MAXFAILURE = 10
      integer, parameter, private               :: MAXINTSTEP = 500

      
      double precision, dimension(7,6), private, parameter  :: BDFCj = 
     & reshape([
     & 1.0d0, -1.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0, 0.0d0,
     & 
     & 2.0d0/3.0d0, -4.0d0/3.0d0, 1.0d0/3.0d0, 0.0d0, 0.0d0, 0.0d0, 
     & 0.0d0, 
     & 
     & 6.0d0/11.0d0, -18.0d0/11.0d0, 9.0d0/11.0d0, -2.0d0/11.0d0, 
     & 0.0d0, 0.0d0, 0.0d0,
     & 
     & 12.0d0/25.0d0, -48.0d0/25.0d0, 36.0d0/25.0d0, -16.0d0/25.0d0,
     & 3.0d0/25.0d0, 0.0d0, 0.0d0,
     & 
     &  60.0d0/137.0d0, -300.0d0/137.0d0, 300.0d0/137.0d0, 
     & -200.0d0/137.0d0, 75.0d0/137.0d0, -12.0d0/137.0d0, 0.0d0, 
     & 
     &  60.0d0/147.0d0, -360.0d0/147.0d0, 450.0d0/147.0d0,
     & -400.0d0/147.0d0, 225.0d0/147.0d0, -72.0d0/147.0d0, 
     &  10.0d0/147.0d0],
     & [7,6])
     
      double precision, dimension(7), parameter, private :: factorial =
     &   (/1.0d0, 2.0d0, 6.0d0, 24.0d0, 120.0d0, 720.0d0, 5040.0d0/)

!======================================================================!
!                                                                      !
!======================================================================!
! LA STRUCTURE EST CONSIDEREE COMME ETANT UN SINGLETON
      type :: TimeSchemeData
      private 
      character(len=8)                          :: Scheme       = 'BDF'
      integer                                   :: Order        = 1
      integer                                   :: OrderBackup  = 1
      double precision                          :: dt           = 0.1d0
      logical                                   :: adapt        =.false.
      integer                                   :: nbEqns       = 0
      
! ADAPTATION EN TEMPS ET EN ORDRE PETZOLD ET AL. (CLONE ALTERE DE IDA)
      double precision                          :: dt0         = 0.0d0
      double precision                          :: dtNew       = 0.0d0
      double precision                          :: dtOld       = 0.0d0
      double precision                          :: dtMin       = 0.0d0
      double precision                          :: dtMax       = 0.0d0
      double precision                          :: dtRatio     = 0.0d0
      
      double precision,dimension(:),pointer     :: t           => NULL()
      double precision                          :: tdt0        = 0.0d0
      
      double precision                          :: ck          = 0.0d0
      double precision                          :: cj          = 0.0d0
      double precision                          :: cjLast      = 0.0d0
      double precision                          :: cjOld       = 0.0d0
      double precision                          :: cjRatio     = 0.0d0

      double precision                          :: rtol        = 1.0d0
      double precision                          :: atol        = 1.0d-6

      double precision, dimension(:), pointer   :: weight      => NULL()
      double precision, dimension(:), pointer   :: userWeight  => NULL()
      type(DoublePointer), dimension(:),pointer :: tmp         => NULL()
      double precision, dimension(:), pointer   :: y0          => NULL()
      double precision, dimension(:), pointer   :: yp0         => NULL()
      
      type(DoublePointer), dimension(:), pointer:: phi         => NULL()
      integer                                   :: nbPhi
      
      double precision, dimension(:), pointer   :: error       => NULL()
      double precision, dimension(:), pointer   :: terror      => NULL()
      double precision                          :: errNrm      = 0.0d0

      integer                                   :: OrderOld    = 0 
      integer                                   :: OrderNew    = 0 
      
      integer                                   :: phase       = 0
      integer                                   :: nbFixedStep = 0 
      integer                                   :: nbIntStep   = 0 
      integer                                   :: nbError     = 0 
      integer                                   :: MaxNbError  = 10
      
      logical                                   :: WithRestart = .true.
      
! APPROXIMATION DE LA DERIVEE
      logical                                   :: diffApp     = .false.
      integer                                   :: diffAppStep = 3
           

! GESTION D'INITIALISATION
      logical                                   :: INITIALIZED =.false.
      end type TimeSchemeData

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TSDGetPredict(TSD, G)
      implicit none 
      type(TimeSchemeData), intent(in)                :: TSD
      double precision, dimension(:), intent(inout)   :: G
      
      G(1:TSD%nbEqns) = TSD%y0
      
      end subroutine
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeInitialize
     &  (
     &  TSD, scheme, order, adapt, WithRestart, dt, ratio0, dtRtol, 
     &  dtAtol, N, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)                :: TSD
      character(len=*), intent(in)                       :: scheme
      integer, intent(in)                                :: order
      logical, intent(in)                                :: adapt
      logical, intent(in)                                :: WithRestart
      double precision, intent(in)                       :: dt
      double precision, intent(in)                       :: ratio0
      double precision, intent(in)                       :: dtRtol
      double precision, intent(in)                       :: dtAtol
      integer, intent(in)                                :: N
      integer, intent(out)                               :: err
      
      
! VARIABLES
      integer                                   :: i

! VERIFICATION 
      if(TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeIntInitialize')
         return
      endif

      if(dt <= 0.0d0) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'TimeSchemeInitialize')
         return
      endif

! ALLOCATIONS 
      allocate(TSD%t(MAXNBSOL),stat=err) 
      if(err==0) allocate(TSD%error(MAXNBSOL),stat=err) 
      if(err==0) allocate(TSD%terror(MAXNBSOL),stat=err) 
      if(err==0) allocate(TSD%weight(N), stat=err)
      if(err==0) allocate(TSD%userWeight(N),stat=err)
      if(err==0) allocate(TSD%y0(N),stat=err)
      if(err==0) allocate(TSD%yp0(N),stat=err)
      
      if(err==0) allocate(TSD%tmp(2))
      do i = 1, 2
         if(err==0) allocate(TSD%tmp(i)%DP(N),stat=err)
      enddo
      
      if(err==0) allocate(TSD%phi(MAXNBSOL))
      do i = 1, MAXNBSOL
         if(err==0) allocate(TSD%phi(i)%DP(N),stat=err)
         TSD%phi(i)%DP = 0.0d0
      enddo 
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'TimeSchemeInitialize')
         return
      endif
      
! INITIALISATION
      TSD%Scheme     = trim(Scheme)
      TSD%order      = order
      TSD%adapt      = adapt
      TSD%t          = 0.0d0
      TSD%dt         = dt
      TSD%dt0        = dt
      TSD%nbEqns     = N
      TSD%userWeight = 1.0d0   
      TSD%dtRatio    = 1.0d0
      TSD%dtMax      = dt
      TSD%dtMin      = 8.0d0*epsilon(1.0d0)*TSD%dtMax*10.0d0
      TSD%Order      = 1
      TSD%OrderOld   = 0
      TSD%cj         = 1.0d0
      TSD%cjRatio    = 1.0d0
      
      TSD%nbFixedStep= 0
      TSD%nbIntStep  = 0  
      TSD%nbError    = 0
      TSD%phase      = 0
      TSD%dtRatio    = ratio0
      TSD%RTol       = dtRtol
      TSD%Atol       = dtAtol
      TSD%WithRestart= WithRestart
! SAUVEGARDE
      TSD%OrderBackup  = Order

! EN BDF, IL FAUT PARTIR A L'ORDRE 1
      if(trim(Scheme) == 'BDF')then 
         TSD%order = 1
         if(adapt) TSD%dt = TSD%dt*TSD%dtRatio
      endif
      
      TSD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine TimeSchemeInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeSetup(TSD,G,t,err)
      implicit none
! ARGUMENTS
      type(TimeSchemeData), intent(inout)          :: TSD
      type(DoublePointer), dimension(:),intent(in) :: G
      double precision, dimension(:), intent(in)   :: t
      integer, intent(out)                         :: err 
      
! VARIABLES
      integer                                   :: i 
      
! COPIE DE G DANS PHI ET DE T 
      do i = 1, MAXNBSOL
         call DCOPY(TSD%nbEqns, G(i)%DP, 1, TSD%phi(i)%DP, 1)
         TSD%t(i)  = t(i)
      enddo
      
      if(TSD%t(1) <= 0.0d0)then 
         TSD%tdt0 = TSD%dt0 
      else
         i = ceiling(TSD%t(1)/TSD%dt0)
         TSD%tdt0 = i*TSD%dt0 
      endif 

      TSD%nbPhi = TSD%Order 

! CONSTRUCTION DES TABLES DES DIFFERENCES DIVISEES
      if(TSD%adapt) call TSDDivDiffInit(TSD, err)
         
! EVALUATION DES "PREDICTIONS"         
      call TimeSchemePredict(TSD,err)
            
      err = OK()
      return 
      end subroutine TimeSchemeSetup      
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isTimeSchemeInitialized(TSD)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD

      isTimeSchemeInitialized = TSD%INITIALIZED
      return
      end function isTimeSchemeInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeFinalize(TSD, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      
! VERIFICATION
      if(.not. TSD%INITIALIZED) then
         err = OK()
         return
      endif 
      
      deallocate(TSD%t)
      nullify(TSD%t)
      
      deallocate(TSD%error)
      nullify(TSD%error)
      
      deallocate(TSD%terror)
      nullify(TSD%terror)
      
      deallocate(TSD%weight)
      nullify(TSD%weight)
      
      deallocate(TSD%userWeight)
      nullify(TSD%userWeight)
      
      deallocate(TSD%y0)
      nullify(TSD%y0)
      
      deallocate(TSD%yp0)
      nullify(TSD%yp0)
      
      do i = 1, 2
         deallocate(TSD%tmp(i)%DP)
         nullify(TSD%tmp(i)%DP)
      enddo
      deallocate(TSD%tmp)
      nullify(TSD%tmp)
      
      do i = 1, MAXNBSOL
         deallocate(TSD%phi(i)%DP)
         nullify(TSD%phi(i)%DP)
      enddo 
      deallocate(TSD%phi)
      nullify(TSD%phi)
      
      TSD%INITIALIZED = .false.
      err = OK()
      return
      end subroutine TimeSchemeFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeUpdate
     &   (
     &   TSD, G, t, restart, NewtonFailure, COMM_WGT, COMM_PART, err
     &   )
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)             :: TSD
      double precision, dimension(:), intent(in)      :: G
      double precision, intent(in)                    :: t
      logical, intent(out)                            :: restart
      logical, intent(in)                             :: NewtonFailure
      integer, dimension(:), intent(inout)            :: COMM_WGT
      integer, dimension(:), intent(inout)            :: COMM_PART
      integer, intent(out)                            :: err 
! VARIABLES
      integer                                   :: i
      double precision, dimension(:), pointer   :: ptr => NULL()

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeSchemeUpdate1')
         return
      endif
      
      restart = .false.    
      select case(trim(TSD%scheme))
      case('BDF')
         if(TSD%adapt)then
            if(NewtonFailure)then 
               TSD%nbFixedStep = 0
               call TSDAdapt(TSD, t, restart, NewtonFailure, err)
               
            else
               
               if(TSD%dtOld == TSD%dt .or. TSD%OrderOld == TSD%Order)
     &         TSD%nbFixedStep = 0
     
               TSD%nbFixedStep = MIN(TSD%nbFixedStep+1,TSD%Order+2)
                        
               call TSDErrorEstimate(TSD,G,t,COMM_WGT,COMM_PART,err)
               
               call TSDAdapt(TSD, t, restart, NewtonFailure, err)
            
               if(.not. restart) call TSDDivDiffAdd(TSD, G, t, err)
            endif
                        
         else
            TSD%nbPhi = MIN(TSD%nbPhi+1,MAXNBSOL)
            ptr => TSD%phi(TSD%nbPhi)%DP

            do i = TSD%nbPhi,2,-1
               TSD%t(i) = TSD%t(i-1)
               TSD%phi(i)%DP => TSD%phi(i-1)%DP
            enddo
            
            TSD%phi(1)%DP => ptr 
            nullify(ptr)   
            
            call DCOPY(TSD%nbEqns,G,1,TSD%phi(1)%DP,1)
            TSD%t(1) = TSD%t(1) + TSD%dt
            
            TSD%Order  = MIN(TSD%Order+1, TSD%OrderBackup)
         endif
         
         call TimeSchemePredict(TSD, err)
         
      case default
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err,'TimeSchemeUpdate')
         return
      end select   
      
      err = OK()
      return
      end subroutine TimeSchemeUpdate   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TSDSetWeight(TSD,G,err)
      implicit none 
! ARGUMENTS
      type(TimeSchemeData), intent(inout)       :: TSD
      double precision, dimension(:)            :: G
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i 
      
      do i = 1, TSD%nbEqns
         TSD%Weight(i)=TSD%userWeight(i)/(TSD%RTol*ABS(G(i)) + TSD%ATol)
!          TSD%Weight(i)=1.0d0
      enddo

      err = OK()
      return
      end subroutine TSDSetWeight  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeSetWeight(TSD,Weight,err)
      implicit none 
! ARGUMENTS
      type(TimeSchemeData), intent(inout)          :: TSD
      double precision, dimension(:), intent(in)   :: Weight
      integer, intent(out)                         :: err 
      
 
! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'TimeSchemeUpdate1')
         return
      endif
      
! COPIE DE WEIGHT DANS USERWEIGHT
      call DCOPY(TSD%nbEqns, weight, 1, TSD%userWeight, 1)
      
      err = OK()
      return 
      end subroutine TimeSchemeSetWeight
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemePredict(TSD, err)
      implicit none 
! ARGUMENTS
      type(TimeSchemeData), intent(inout)                :: TSD
      integer, intent(out)                               :: err 
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: k
      double precision                          :: dt
      double precision                          :: ddum 
      double precision                          :: sdt
      
! EVALUATION DU POLYNOME DE NEWTON A T = Tn+1 = Tn + dt
      call DCOPY(TSD%nbEqns, TSD%phi(1)%DP, 1, TSD%y0, 1)
      call DZEROS(TSD%nbEqns,TSD%yp0)
      dt = 1.0d0
      
      if(TSD%adapt)then
! BOUCLE DE CONSTRUCTION DE L'APPROXIMATION DE LA DERIVEE
         TSD%diffApp = .false.
         do i = 1, TSD%diffAppStep
            TSD%diffApp = TSD%diffApp .or.  (TSD%t(i) < 0.0d0)
         enddo
         
         if(TSD%diffApp) then
            call DAXPY
     &      (
     &      TSD%nbEqns,BDFCj(2,TSD%Order),TSD%phi(1)%DP,1,TSD%yp0,1
     &      )
         else
      
            do i = 1, TSD%Order
! PREDICTION DE LA CORRECTION 
               dt = dt*(TSD%t(1) + TSD%dt - TSD%t(i))         
               call DAXPY(TSD%nbEqns,dt,TSD%phi(i+1)%DP,1,TSD%y0,1)

! PREDICTION DE SA DERIVEE
               sdt = 0.0d0
               do j = 1, i
                  ddum = 1.0d0
                  do k = 1, i
                     if(k/=j) ddum = ddum*(TSD%t(1) + TSD%dt - TSD%t(k))
                  enddo 
                  sdt = sdt + ddum
               enddo
               call DAXPY(TSD%nbEqns,sdt,TSD%phi(i+1)%DP,1,TSD%yp0,1)
            enddo
         endif
      else
         do i = 1, TSD%Order
            call DAXPY
     &      (
     &      TSD%nbEqns,BDFCj(i+1,TSD%Order),TSD%phi(i)%DP,1,TSD%yp0,1
     &      )
         enddo
      endif
           
      err = OK()
      return 
      end subroutine TimeSchemePredict   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TSDDivDiffInit(TSD, err)
      implicit none 
! ARGUMENTS
      type(TimeSchemeData), intent(inout)             :: TSD
      integer, intent(out)                            :: err 
      
! VARIABLES
      integer                                         :: i
      integer                                         :: j 
      double precision                                :: invDt
      

! INITIALISATION DE LA TABLES DES DIFFERENCES DIVISEES
      TSD%nbPhi = TSD%order + 1
      
! COMPLETION DE LA TABLE DES DIFFERENCES DIVISEES
      do i = 1, TSD%order
         do j = TSD%order+1, i+1, -1
            call 
     &      DAXPY(TSD%nbEqns,-1.0d0,TSD%phi(j-1)%DP,1,TSD%phi(j)%DP,1)
            invDt = 1.0d0/(TSD%t(j)-TSD%t(j-i))
            call DSCAL(TSD%nbEqns,invDt,TSD%phi(j)%DP,1)
         enddo
      enddo  
         
      err = OK()
      return
      end subroutine TSDDivDiffInit
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TSDDivDiffAdd(TSD, G, t, err)
      implicit none 
! ARGUMENTS
      type(TimeSchemeData), intent(inout)          :: TSD
      double precision, dimension(:), intent(in)   :: G
      double precision, intent(in)                 :: t
      integer, intent(out)                         :: err 
      
! VARIABLES
      integer                                   :: i
      double precision                          :: invDt
      double precision                          :: tmp1
      double precision                          :: tmp2
      double precision, dimension(:), pointer   :: Ptr => NULL()
         
! ICI, ON AJOUTE AU DESSUS, POUR TOUJOURS AVOIR DES DIFFERENCES
! DIVISEES DE LA FORME [Yn,...,Yn-k].

!       call DCOPY(TSD%nbEqns,TSD%phi(1)%DP,1,TSD%tmp(1)%DP,1)
      ptr           => TSD%tmp(1)%DP
      TSD%tmp(1)%DP => TSD%phi(1)%DP
      TSD%phi(1)%DP => ptr 

      call DCOPY(TSD%nbEqns,G,1,TSD%phi(1)%DP,1)

      TSD%nbPhi = MIN(TSD%nbPhi + 1, MAXNBSOL)
      
      tmp1     = TSD%t(1)
      TSD%t(1) = t
      
      do i = 2, TSD%nbPhi         
!          call DCOPY(TSD%nbEqns,TSD%phi(i)%DP,1,TSD%tmp(2)%DP,1)
!          call DCOPY(TSD%nbEqns,TSD%tmp(1)%DP,1,TSD%phi(i)%DP,1) 
! SAUVEGARDE DU CONTENU DE 
         ptr           => TSD%phi(i)%DP
         TSD%phi(i)%DP => TSD%tmp(1)%DP
         TSD%tmp(1)%DP => ptr 
                     
         call DAXPY(TSD%nbEqns,-1.0d0,TSD%phi(i-1)%DP,1,TSD%phi(i)%DP,1)   
         
         invdt    = 1.0d0/(tmp1-t)
         call DSCAL(TSD%nbEqns,invDt,TSD%phi(i)%DP,1)
         
         tmp2     = TSD%t(i)
         TSD%t(i) = tmp1
         tmp1     = tmp2       
      enddo
      
      nullify(ptr)
         
      err = OK()
      return
      end subroutine TSDDivDiffAdd 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TSDErrorEstimate(TSD, G, t, COMM_WGT, COMM_PART, err)
      implicit none 
! ARGUMENTS
      type(TimeSchemeData), intent(inout)          :: TSD
      double precision, dimension(:), intent(in)   :: G
      double precision, intent(in)                 :: t
      integer, dimension(:), intent(inout)         :: COMM_WGT
      integer, dimension(:), intent(inout)         :: COMM_PART
      integer, intent(out)                         :: err 
      
! VARIABLES
      integer                                   :: i
      double precision                          :: invDt
      double precision                          :: dtmp
      double precision                          :: dt 
         
         
         
! ICI, ON AJOUTE AU DESSUS, POUR TOUJOURS AVOIR DES DIFFERENCES
! DIVISEES DE LA FORME [Yn,...,Yn-k].
      call TSDSetWeight(TSD,G,err)
      
! CALCUL DES ESTIMATIONS D'ERREURS      
      call DCOPY(TSD%nbEqns,G,1,TSD%tmp(1)%DP,1)
            
      TSD%error(1)  = MPI_WRMSNRM
     &               (
     &               TSD%nbEqns, TSD%tmp(1)%DP, TSD%Weight, 
     &               COMM_WGT, COMM_PART
     &               )
      TSD%terror(1) = TSD%error(1)
      
      dt = 1.0d0
      do i = 1, TSD%order + 2                     
         call DAXPY(TSD%nbEqns,-1.0d0,TSD%phi(i)%DP,1,TSD%tmp(1)%DP,1)
         
         dtmp  = TSD%t(1)-TSD%t(i)+TSD%dt 
         invdt = 1.0d0/dtmp
         dt = dt*dtmp
                  
         call DSCAL(TSD%nbEqns,invDt,TSD%tmp(1)%DP,1)         
         TSD%error(i+1) = MPI_WRMSNRM
     &                  (
     &                  TSD%nbEqns, TSD%tmp(1)%DP, TSD%Weight,
     &                  COMM_WGT, COMM_PART
     &                  )
         
         if(i == TSD%order + 1) TSD%errNrm = dt*TSD%error(i+1)
         
         TSD%terror(i+1) = factorial(i)*TSD%dt**(1.0d0*i)*TSD%error(i+1)
         TSD%error(i+1)  = TSD%terror(i+1)/(i+1)
      enddo
      
!       call DCOPY(TSD%nbEqns,G,1,TSD%tmp(1)%DP,1)
!       call DAXPY(TSD%nbEqns,-1.0d0,TSD%y0,1,TSD%tmp(1)%DP,1)
!       TSD%errNrm = WRMSNRM(TSD%nbEqns,TSD%tmp(1)%DP,TSD%Weight)

      return
      end subroutine TSDErrorEstimate     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TSDAdapt(TSD, t, restart, NewtonFailure, err)
      implicit none 
! ARGUMENTS
      type(TimeSchemeData), intent(inout)    :: TSD
      double precision, intent(in)           :: t 
      logical, intent(out)                   :: restart
      logical, intent(in)                    :: NewtonFailure
      integer, intent(out)                   :: err 
      
! VARIABLES
      integer                                :: kdiff
      integer                                :: k 
      integer                                :: i 
      integer                                :: idum
      double precision                       :: alphas
      double precision                       :: alpha0
      double precision                       :: alphak
      double precision                       :: errNew
      integer                                :: action
      double precision                       :: delta 
      integer                                :: rank
      
! ACQUISITION DU RANG DU PROCESSUS
      call MPI_Comm_Rank(MPI_COMM_WORLD,rank,err)
           
! ! CORPS DE LA FONCTION 
! CHOIX DE L'ORDRE
      k            = TSD%Order
      TSD%OrderNew = k
      restart      = .false.
      
      alpha0 = 0.0d0
      alphas = 0.0d0
      do i = 1, k 
        alphas = alphas - 1.0d0/i
        alpha0 = alpha0 - TSD%dt/(t-TSD%t(k))
      enddo
      alphak = TSD%dt/(t-TSD%t(k+1))
      
      TSD%ck = ABS(alphak + alphas - alpha0)
      TSD%ck = MAX(TSD%ck,alphak)
      
      delta  = TSD%tdt0 - t
      if(delta <= TSD%dtMin)then
         TSD%tdt0 = TSD%tdt0 + TSD%dt0
         delta = TSD%dtMax
      endif
      
      if(TSD%Order > 1)then 
         if(TSD%Order > 2)then 
            if(MAX(TSD%terror(k+1),TSD%terror(k))< TSD%terror(k+2))
     &      TSD%OrderNew = k-1
         else
            if(TSD%terror(k+1)< 0.5d0*TSD%terror(k+2))
     &      TSD%OrderNew = k-1
         endif
      endif   
      
! BYPASS
      TSD%diffApp = .false.
      do i = 1, TSD%diffAppStep
         TSD%diffApp = TSD%diffApp .or.  (TSD%t(i) < 0.0d0)
      enddo 
      
      if(TSD%diffApp)then 
         TSD%nbIntStep = TSD%nbIntStep + 1         
         TSD%dtNew     = TSD%dt         
         if(delta <= TSD%dtNew)then 
            TSD%dt = delta            
         else
            TSD%dt = TSD%dtNew
         endif
         TSD%Order = 1
         
         if(rank==0)then
            WRITE(*,*) 
            WRITE(*,'(a)') "Adaptation du pas de temps et de l'ordre"
            WRITE(*,'(a,e13.6)') "ck||Y-Y0|| = ", TSD%ck*TSD%errNrm 
            WRITE(*,'(a,e13.6)') "dt         = ", TSD%dt
   !          WRITE(*,'(a,e13.6)') "ck         = ", TSD%ck
            WRITE(*,'(a,i0)')    "ordre      =  ", TSD%order
         endif
         err = OK()
         return
      endif   
      
      
      if(TSD%Order == 1 .and. TSD%nbIntStep < MAXORDER .and. 
     &  (.not. TSD%WithRestart))then 
         TSD%nbIntStep = TSD%nbIntStep + 1
         
         TSD%dtNew     = TSD%dt         
         if(delta <= TSD%dtNew)then 
            TSD%dt = delta            
         else
            TSD%dt = TSD%dtNew
         endif
         
         if(rank==0)then
            WRITE(*,*) 
            WRITE(*,'(a)') "Adaptation du pas de temps et de l'ordre"
            WRITE(*,'(a,e13.6)') "ck||Y-Y0|| = ", TSD%ck*TSD%errNrm 
            WRITE(*,'(a,e13.6)') "dt         = ", TSD%dt
   !          WRITE(*,'(a,e13.6)') "ck         = ", TSD%ck
            WRITE(*,'(a,i0)')    "ordre      =  ", TSD%order
         endif
         
         err = OK()
         return
      endif
      
! ANALYSE D'ERREUR ET DECISION SUR LE PAS DE TEMPS ET L'ORDRE
      if(TSD%ck*TSD%errNrm > 1.0d0 .and. .not. NewtonFailure)then
         TSD%phase   = 1
         TSD%nbError = TSD%nbError + 1
         
         errNew = TSD%error(k+1)
         if(k == TSD%OrderNew) errNew = TSD%error(k+2)
         
         TSD%Order   = TSD%OrderNew
         TSD%dtRatio =(2.0d0*errNew + 1.0d-4)**(-1.0d0/(TSD%Order+1))
         TSD%dtRatio = MAX(0.25d0,MIN(0.9d0,0.9d0*TSD%dtRatio))
         TSD%dtNew  = TSD%dtRatio*TSD%dt
         
         if(delta <= TSD%dtNew)then 
            TSD%dt = delta            
         else
            TSD%dt = TSD%dtNew
         endif
         
      elseif(TSD%ck*TSD%errNrm > 1.0d0 .or. NewtonFailure)then 
         TSD%phase   = 1
         TSD%nbError = TSD%nbError + 1         
         restart     = .true.
         restart     = restart .and. TSD%WithRestart
         
         if(TSD%nbError == 1)then 
            errNew = TSD%error(k+1)
            if(k == TSD%OrderNew) errNew = TSD%error(k+2)
            
            TSD%Order   = TSD%OrderNew
            TSD%dtRatio =(2.0d0*errNew + 1.0d-4)**(-1.0d0/(TSD%Order+1))
            TSD%dtRatio = MAX(0.25d0,MIN(0.9d0,0.9d0*TSD%dtRatio))
            TSD%dtNew  = TSD%dtRatio*TSD%dt
            
         elseif(TSD%nbError == 2)then             
            TSD%Order   = TSD%OrderNew
            TSD%dtRatio = 0.25d0
            TSD%dtNew   = TSD%dtRatio*TSD%dt
            
            
         elseif(TSD%nbError < TSD%MaxNbError)then             
            TSD%Order   = 1
            TSD%dtRatio = 0.25d0
            TSD%dtNew   = TSD%dtRatio*TSD%dt
            
         else
            err     = FAILURE()
            restart = .false.
            call WriteErrMessage(err,'TSDAdapt','Trop d''erreurs')
            return
         endif
         
         if(delta <= TSD%dtNew)then 
            TSD%dt = delta            
         else
            TSD%dt = TSD%dtNew
         endif
      
      else
         TSD%nbIntStep = TSD%nbIntStep + 1
         kdiff         = TSD%Order - TSD%OrderOld
         TSD%OrderOld  = TSD%Order 
         TSD%dtOld     = TSD%dt
         TSD%nbError   = 0
         
         if(TSD%Order == k-1 .or. k == MAXORDER) TSD%Phase = 1
         
!          if(TSD%Phase == 0 .and. TSD%nbIntStep > 1)then 
         if(TSD%Phase == 0)then 
            TSD%Order = MIN(TSD%Order + 1, MAXORDER)
            TSD%dtNew = 2.0d0*TSD%dt
            TSD%dtNew = MIN(TSD%dtNew, TSD%dtMax)

            if(delta <= TSD%dtNew)then 
               TSD%dt = delta            
            else
               TSD%dt = TSD%dtNew
            endif
         else
            action = UNSET
            
            if(TSD%OrderNew == k-1)then 
               action = LOWER
               
            elseif(k == MAXORDER)then 
               action = MAINTAIN
               
            elseif(k+1 >= TSD%nbFixedStep .or. kdiff == 1)then 
               action = MAINTAIN
            endif
            
            if(k==1 .and. action == UNSET)then 
               if(TSD%terror(k+3) >= 0.5d0*TSD%terror(k+2))then 
                  action = MAINTAIN
               else
                  action = RAISE
               endif 
            else
               idum = MIN(TSD%terror(k+2),TSD%terror(k+3))
               if(TSD%terror(k+1) <= idum)then 
                  action = LOWER
               elseif(TSD%terror(k+3) > TSD%terror(k+2))then
                  action = MAINTAIN
               else 
                  action = RAISE
               endif
            endif              

         
! ON FAIT CE QUI A ETE DECIDE
! AJUSTEMENT DE L'ORDRE
            select case(action)
            case(RAISE)
               TSD%Order = MIN(TSD%Order + 1, MAXORDER)
               errNew    = TSD%error(TSD%Order+1)
               
            case(LOWER)
               TSD%Order = MAX(TSD%Order - 1, 1)
               errNew    = TSD%error(TSD%Order+1)
               
            case default 
               errNew    = TSD%error(TSD%Order+1)
            end select
         
! AJUSTEMENT DU PAS DE TEMPS
            TSD%dtNew   = TSD%dt
            TSD%dtRatio =(2.0d0*errNew + 1.0d-4)**(-1.0d0/(TSD%Order+1))
            
            if(TSD%dtRatio >= 2.0d0)then 
               TSD%dtNew = 2.0d0*TSD%dt
               
            elseif(TSD%dtRatio < 1.0d0)then
               TSD%dtRatio = MAX(0.5d0,MIN(0.9d0,TSD%dtRatio))
               TSD%dtNew   = TSD%dtRatio*TSD%dt
            endif
            
            if(delta <= TSD%dtNew)then 
               TSD%dt = delta            
            else
               TSD%dt = TSD%dtNew
            endif
            
         endif
      endif
      
      if(rank==0)then
         WRITE(*,*) 
         WRITE(*,'(a)') "Adaptation du pas de temps et de l'ordre"
         WRITE(*,'(a,e13.6)') "ck||Y-Y0|| = ", TSD%ck*TSD%errNrm 
         WRITE(*,'(a,e13.6)') "dt         = ", TSD%dt
   !       WRITE(*,'(a,e13.6)') "ck         = ", TSD%ck
         WRITE(*,'(a,i0)')    "ordre      =  ", TSD%order
      endif
                  
      err = OK()
      end subroutine TSDAdapt
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeSchemeDiff(TSD,G,dGdt,cj,err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)             :: TSD
      type(DoublePointer), dimension(:), intent(inout):: G
      double precision, dimension(:), intent(out)     :: dGdt
      double precision, intent(out)                   :: cj
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: k
      integer                                         :: i
      
! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         cj     = 0.0d0
         err    = FAILURE()
         call WriteErrMessage(err,'TimeSchemeDiff')
         return
      endif

! APPLICATION DU SHEMA D'INTEGRATION EN TEMPS
      select case(trim(TSD%Scheme))         
      case('BDF')
         if(TSD%adapt)then 
            cj = 1.0d0/(TSD%dt*BDFCj(1,TSD%Order))
            
            call DCOPY(TSD%nbEqns, G(1)%DP, 1, DGDT, 1)
            call DAXPY(TSD%nbEqns,-1.0d0,TSD%y0,1,DGDT,1)
            call DSCAL(TSD%nbEqns, cj, DGDT, 1)
            call DAXPY(TSD%nbEqns,1.0d0,TSD%yp0,1,DGDT,1)  
            
         else
            cj = 1.0d0/(TSD%dt*BDFCj(1,TSD%Order))
            
            call DCOPY(TSD%nbEqns, G(1)%DP, 1, DGDT, 1)
            call DAXPY(TSD%nbEqns,1.0d0,TSD%yp0,1,DGDT,1)   
            call DSCAL(TSD%nbEqns, cj, DGDT, 1)
         endif

         err   = OK()   

      case default 
         cj   = 0.0d0
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err,'TimeSchemeDiff')
      end select

      err = OK()
      return
      end subroutine TimeSchemeDiff
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getTimeStep(TSD, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(in)          :: TSD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         getTimeStep  = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'getTimeStep')
         return
      endif

      getTimeStep = TSD%dt

      err = OK()
      return 
      end function getTimeStep
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine setTimeStep(TSD, dt, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD
      double precision, intent(in)              :: dt
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'setTimeStep')
         return
      endif

      if(dt <= 0.0d0) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'setTimeStep')
         return
      endif

      TSD%dt = dt

      err = OK()
      return 
      end subroutine setTimeStep
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getTime(TSD, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. TSD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'setTimeStep')
         return
      endif


      getTime = TSD%t(1) + TSD%dt

      err = OK()
      return 
      end function getTime      
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       integer function getTimeSchemeOrder(TSD, err)
!       implicit none 
! ! ARGUMENT(S)
!       type(TimeSchemeData), intent(inout)       :: TSD
!       integer, intent(out)                      :: err
! 
! ! VERIFICATION
!       if(.not. TSD%INITIALIZED)then
!          getTimeSchemeOrder = 0
!          err = FAILURE()
!          call WriteErrMessage(err,'setTimeStep')
!          return
!       endif
! 
! 
!       getTimeSchemeOrder = TSD%Order
! 
!       err = OK()
!       return 
!       end function getTimeSchemeOrder 
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine setTimeSchemeOrder(TSD, order, err)
!       implicit none 
! ! ARGUMENT(S)
!       type(TimeSchemeData), intent(inout)       :: TSD
!       integer, intent(in)                       :: order  
!       integer, intent(out)                      :: err
! 
! ! VERIFICATION
!       if(.not. TSD%INITIALIZED)then
!          err = FAILURE()
!          call WriteErrMessage(err,'setTimeStep')
!          return
!       endif
! 
!       if(order <= 0) then
!          err = DOMAIN_ERR()
!          call WriteErrMessage(err, 'setTimeStep')
!          return
!       endif
! 
!       TSD%Order = Order
! 
!       err = OK()
!       return 
!       end subroutine setTimeSchemeOrder
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine forceTimeSchemeOrder(TSD, err)
      implicit none 
! ARGUMENT(S)
      type(TimeSchemeData), intent(inout)       :: TSD
      integer, intent(out)                      :: err

! VERIFICATION
      TSD%Order = TSD%OrderBackup

      err = OK()
      return 
      end subroutine forceTimeSchemeOrder
!======================================================================!
!                                                                      !
!======================================================================!      
      end module TimeSchemeMod      
      