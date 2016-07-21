      module PhysicsMod
      use ErrorMod
      use BlasAddonsMod
      use ConstantMod
      use VectorialInterpolationMod
      
      implicit none 
      integer, parameter                        :: MAXPARAM  = 16
      double precision, parameter, private      :: LIMINF    = 1.0d-16

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: PhysicalQuantity
      character(len=32)                         :: PQType
      double precision, dimension(MAXPARAM)     :: PQParam
      end type PhysicalQuantity
!======================================================================!
!                                                                      !
!======================================================================!
      type :: PhysicsData
      private
! DONNEES PHYSIQUES DU PROBLEME
      integer                                         :: nbFluid   = 0 
      integer                                         :: nbDomain  = 0
      
! MECANIQUE DES FLUIDES (NAVIER-STOKES)
! VISCOSITE
      type(PhysicalQuantity), dimension(:,:), pointer :: FD_MU  =>NULL()

! DENSITE
      type(PhysicalQuantity), dimension(:,:), pointer :: FD_RHO =>NULL()
      
! TENSION SUPERFICIELLE
      type(PhysicalQuantity), dimension(:,:), pointer ::FD_GAMMA=>NULL()

! COEFFICIENT DE DILATATION THERMIQUE
      type(PhysicalQuantity), dimension(:,:), pointer ::FD_ALPHA=>NULL()

! VISCOSITE ELASTIQUE
      type(PhysicalQuantity), dimension(:,:),pointer ::FD_ETA   =>NULL()

! TEMPS DE RELAXATION
      type(PhysicalQuantity), dimension(:,:),pointer ::FD_LAMBDA=>NULL()

! COEFFICIENT ADIMENSIONNEL MODELE PTT
      type(PhysicalQuantity), dimension(:,:),pointer ::FD_EPS   =>NULL()

! COEFFICIENT ADIMENSIONNEL MODELE GIESEKUS
      type(PhysicalQuantity), dimension(:,:),pointer ::FD_VALPHA=>NULL()
      
! ENERGIE/CHALEUR (FOURIER)
! CHALEUR SPECIFIQUE
      type(PhysicalQuantity), dimension(:,:), pointer :: HT_CV  =>NULL()

! CONDUCTIVITE THERMIQUE
      type(PhysicalQuantity), dimension(:,:), pointer :: HT_CK  =>NULL()
      
      
! ELECTRO-MAGNETISME (MAXWELL)
! PERMEABILITE
      type(PhysicalQuantity), dimension(:,:), pointer :: EM_MU => NULL()
      type(PhysicalQuantity), dimension(:,:), pointer :: EM_RHO=> NULL()
      
! MILIEUX POREUX
! Coefficient de diffusion
      type(PhysicalQuantity), dimension(:,:), pointer :: PM_A  => NULL()
      type(PhysicalQuantity), dimension(:,:), pointer :: PM_C  => NULL()
      


! GESTION D'INITIALISATION 
      logical                                   :: INITIALIZED  =.false.
      end type PhysicsData
!======================================================================!
! FONCTIO PRIVEES                                                      !
!======================================================================!
      private                                   :: NORM2
      private                                   :: PowerLawVisc
      private                                   :: DPowerLawVisc
      private                                   :: CarrYasVisc
      private                                   :: DCarrYasVisc
      private                                   :: PowerLawRes
      private                                   :: DPowerLawRes
      contains
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PhysicsInitialize(PD, nbFluid, nbDomain, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)          :: PD
      integer, intent(in)                       :: nbFluid
      integer, intent(in)                       :: nbDomain
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: Fluid
      integer                                   :: Domain
      
! VERIFICATION
      if(nbDomain <= 0 .or. nbFluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'PhysicsInitialize')
         return
      endif
      
! CORPS DE LA FONCTION      
! ALLOCATION 
      allocate(PD%FD_MU(nbFluid,nbDomain), stat=err)
      if(err==0) allocate(PD%FD_RHO(nbFluid,nbDomain), stat=err)  
      if(err==0) allocate(PD%FD_GAMMA(nbFluid,nbDomain), stat=err)
      if(err==0) allocate(PD%FD_ALPHA(nbFluid,nbDomain), stat=err)

      if(err==0) allocate(PD%FD_ETA(nbFluid,nbDomain), stat=err)  
      if(err==0) allocate(PD%FD_LAMBDA(nbFluid,nbDomain), stat=err) 
      if(err==0) allocate(PD%FD_EPS(nbFluid,nbDomain), stat=err)
      if(err==0) allocate(PD%FD_VALPHA(nbFluid,nbDomain), stat=err)
      
      if(err==0) allocate(PD%HT_CV(nbFluid,nbDomain), stat=err)
      if(err==0) allocate(PD%HT_CK(nbFluid,nbDomain), stat=err)
      
      if(err==0) allocate(PD%EM_MU(nbFluid,nbDomain), stat=err)
      if(err==0) allocate(PD%EM_RHO(nbFluid,nbDomain), stat=err)
      
      if(err==0) allocate(PD%PM_A(nbFluid,nbDomain), stat=err)
      if(err==0) allocate(PD%PM_C(nbFluid,nbDomain), stat=err)
      
      if(err /=0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'PhysicsInitialize')
         return
      endif
      PD%nbDomain = nbDomain
      PD%nbFluid  = nbFluid
      
! INITIALISATION
      do Domain = 1, PD%nbDomain
         do Fluid = 1, PD%nbFluid
         
            PD%FD_MU(Fluid,Domain)%PQType                   = 'CONSTANT'
            PD%FD_MU(Fluid,Domain)%PQParam(1:MAXPARAM)      = 1.0d0
            
            PD%FD_RHO(Fluid,Domain)%PQType                  = 'CONSTANT'
            PD%FD_RHO(Fluid,Domain)%PQParam(1:MAXPARAM)     = 1.0d0
            
            PD%FD_GAMMA(Fluid,Domain)%PQType                = 'CONSTANT'
            PD%FD_GAMMA(Fluid,Domain)%PQParam(1:MAXPARAM)   = 1.0d0

            PD%FD_ALPHA(Fluid,Domain)%PQType                = 'CONSTANT'
            PD%FD_ALPHA(Fluid,Domain)%PQParam(1:MAXPARAM)   = 1.0d0
         
            PD%FD_ETA(Fluid,Domain)%PQType                  = 'CONSTANT'
            PD%FD_ETA(Fluid,Domain)%PQParam(1:MAXPARAM)     = 1.0d0
            
            PD%FD_LAMBDA(Fluid,Domain)%PQType               = 'CONSTANT'
            PD%FD_LAMBDA(Fluid,Domain)%PQParam(1:MAXPARAM)  = 1.0d0
            
            PD%FD_EPS(Fluid,Domain)%PQType                  = 'CONSTANT'
            PD%FD_EPS(Fluid,Domain)%PQParam(1:MAXPARAM)     = 1.0d0

            PD%FD_VALPHA(Fluid,Domain)%PQType               = 'CONSTANT'
            PD%FD_VALPHA(Fluid,Domain)%PQParam(1:MAXPARAM)  = 1.0d0
              
              
            PD%HT_CV(Fluid,Domain)%PQType                   = 'CONSTANT'
            PD%HT_CV(Fluid,Domain)%PQParam(1:MAXPARAM)      = 1.0d0
            
            PD%HT_CK(Fluid,Domain)%PQType                   = 'CONSTANT'
            PD%HT_CK(Fluid,Domain)%PQParam(1:MAXPARAM)      = 1.0d0
            
            
            PD%EM_MU(Fluid,Domain)%PQType                   = 'CONSTANT'
            PD%EM_MU(Fluid,Domain)%PQParam(1:MAXPARAM)      = 1.0d0
            
            PD%EM_RHO(Fluid,Domain)%PQType                  = 'CONSTANT'
            PD%EM_RHO(Fluid,Domain)%PQParam(1:MAXPARAM)     = 1.0d0
            
            
            PD%PM_A(Fluid,Domain)%PQType                    = 'CONSTANT'
            PD%PM_A(Fluid,Domain)%PQParam(1:MAXPARAM)       = 1.0d0
            
            PD%PM_C(Fluid,Domain)%PQType                    = 'CONSTANT'
            PD%PM_C(Fluid,Domain)%PQParam(1:MAXPARAM)       = 1.0d0
         enddo
      enddo 
      PD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine PhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine PhysicsSet(PD,name,Fluid,Domain,PQType,PQParam,err)
      implicit none 
! ARGUMENT
      type(PhysicsData), intent(inout)          :: PD
      character(len=*), intent(in)              :: name
      integer, intent(in)                       :: Fluid
      integer, intent(in)                       :: Domain
      character(len=*), intent(in)              :: PQType
      double precision, dimension(:), intent(in):: PQParam
      integer, intent(out)                      :: err                     
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'PhysicsSet'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

! CORPS DE LA FONCTION      
      select case(trim(name))
! LA VISCOSITE      
      case('FD_MU')         
         PD%FD_MU(Fluid,Domain)%PQType       = trim(PQType)
         PD%FD_MU(Fluid,Domain)%PQParam      = PQParam(1:MAXPARAM)
   
! LA DENSITE
      case('FD_RHO')
         PD%FD_RHO(Fluid,Domain)%PQType      = trim(PQType)
         PD%FD_RHO(Fluid,Domain)%PQParam     = PQParam(1:MAXPARAM)
         
! COEFFICIENT DE TENSION SUPERFICIELLE
      case('FD_GAMMA')
         PD%FD_GAMMA(Fluid,Domain)%PQType    = trim(PQType)
         PD%FD_GAMMA(Fluid,Domain)%PQParam   = PQParam(1:MAXPARAM)

! COEFFICIENT DE DILATATION THERMIQUE
      case('FD_ALPHA')
         PD%FD_ALPHA(Fluid,Domain)%PQType    = trim(PQType)
         PD%FD_ALPHA(Fluid,Domain)%PQParam   = PQParam(1:MAXPARAM)

! LA VISCOSITE ELASTIQUE
      case('FD_ETA')         
         PD%FD_ETA(Fluid,Domain)%PQType      = trim(PQType)
         PD%FD_ETA(Fluid,Domain)%PQParam     = PQParam(1:MAXPARAM)
   
! LE TEMPS DE RELAXATION
      case('FD_LAMBDA')
         PD%FD_LAMBDA(Fluid,Domain)%PQType   = trim(PQType)
         PD%FD_LAMBDA(Fluid,Domain)%PQParam  = PQParam(1:MAXPARAM)
         
! COEFFICIENT ADIMENSIONNEL MODELE PTT
      case('FD_EPS')
         PD%FD_EPS(Fluid,Domain)%PQType      = trim(PQType)
         PD%FD_EPS(Fluid,Domain)%PQParam     = PQParam(1:MAXPARAM)

! COEFFICIENT ADIMENSIONNEL MODELE GIESEKUS
      case('FD_VALPHA')
         PD%FD_VALPHA(Fluid,Domain)%PQType   = trim(PQType)
         PD%FD_VALPHA(Fluid,Domain)%PQParam  = PQParam(1:MAXPARAM)
      
! CHALEUR SPECIFIQUE
      case('HT_CV')         
         PD%HT_CV(Fluid,Domain)%PQType       = trim(PQType)
         PD%HT_CV(Fluid,Domain)%PQParam      = PQParam(1:MAXPARAM)
   
! CONDUCTIVITE THERMIQUE
      case('HT_CK')
         PD%HT_CK(Fluid,Domain)%PQType       = trim(PQType)
         PD%HT_CK(Fluid,Domain)%PQParam      = PQParam(1:MAXPARAM)
             
! LA PERMEABILITE
      case('EM_MU')         
         PD%EM_MU(Fluid,Domain)%PQType       = trim(PQType)
         PD%EM_MU(Fluid,Domain)%PQParam      = PQParam(1:MAXPARAM)
   
! LA RESISTIVITE
      case('EM_RHO')
         PD%EM_RHO(Fluid,Domain)%PQType      = trim(PQType)
         PD%EM_RHO(Fluid,Domain)%PQParam     = PQParam(1:MAXPARAM)
   
! LE COEFFICIENT DE DIFFUSION
      case('PM_A')
         PD%PM_A(Fluid,Domain)%PQType      = trim(PQType)
         PD%PM_A(Fluid,Domain)%PQParam     = PQParam(1:MAXPARAM)
   
! LE COEFFICIENT DE REACTION
      case('PM_C')
         PD%PM_C(Fluid,Domain)%PQType      = trim(PQType)
         PD%PM_C(Fluid,Domain)%PQParam     = PQParam(1:MAXPARAM)

         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'PhysicsSet')
      end select
         
      err = OK()
      return 
      end subroutine PhysicsSet
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isPhysicsInitialized(PD)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)              :: PD

      isPhysicsInitialized = PD%INITIALIZED
      return
      end function isPhysicsInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PhysicsFinalize(PD, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)              :: PD
      integer, intent(out)                            :: err 
      
! FINALISATION      
      deallocate(PD%FD_MU)
      deallocate(PD%FD_RHO)   
      deallocate(PD%FD_GAMMA)
      deallocate(PD%FD_ALPHA)     
      deallocate(PD%FD_ETA)
      deallocate(PD%FD_LAMBDA)   
      deallocate(PD%FD_EPS)
      deallocate(PD%FD_VALPHA)
      deallocate(PD%HT_CV)
      deallocate(PD%HT_CK)
      deallocate(PD%EM_MU)
      deallocate(PD%EM_RHO)
      deallocate(PD%PM_A)
      deallocate(PD%PM_C)
      
      nullify(PD%FD_MU)
      nullify(PD%FD_RHO) 
      nullify(PD%FD_GAMMA)
      nullify(PD%FD_ALPHA)
      nullify(PD%FD_ETA)
      nullify(PD%FD_LAMBDA) 
      nullify(PD%FD_EPS)
      nullify(PD%FD_VALPHA)
      nullify(PD%HT_CV)
      nullify(PD%HT_CK)
      nullify(PD%EM_MU)
      nullify(PD%EM_RHO)
      nullify(PD%PM_A)
      nullify(PD%PM_C)
      
      PD%nbDomain = 0
      PD%nbFluid  = 0
      
      PD%INITIALIZED = .false.     

      err = OK()
      return
      end subroutine PhysicsFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Viscosity(PD, n, Fluid, Domain, GammaUk, muk, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(out)     :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      double precision                          :: eta0
      double precision                          :: etaInf
      double precision                          :: lambda
      double precision                          :: r
      double precision                          :: s
      integer                                   :: k     
      character(len=CST_BUFFLEN)                :: from 
      

! INITIALISATION      
      from  = 'Viscosity'
      
! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif      

! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%FD_MU(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            muk(k) = PD%FD_MU(Fluid,Domain)%PQParam(1)
         enddo
         err = OK()

      case('CARREAU-YASUDA')
         eta0   = PD%FD_MU(Fluid,Domain)%PQParam(1)
         etaInf = PD%FD_MU(Fluid,Domain)%PQParam(2)
         lambda = PD%FD_MU(Fluid,Domain)%PQParam(3)
         r      = PD%FD_MU(Fluid,Domain)%PQParam(4)
         s      = PD%FD_MU(Fluid,Domain)%PQParam(5)
            
         call CarrYasVisc
     &   (
     &   n, eta0, etaInf, lambda, r, s, GammaUk, muk, err
     &   )

      case('POWER_LAW')
         eta0 = PD%FD_MU(Fluid,Domain)%PQParam(1)
         r    = PD%FD_MU(Fluid,Domain)%PQParam(2)
         
         call PowerLawVisc(n, eta0, r, GammaUk, muk, err)

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
        return
      end select

      return
      end subroutine Viscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DViscosity
     &  (
     &  PD, n, Fluid, Domain, UNI, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err
      
! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: nbPhiU
      double precision                          :: eta0
      double precision                          :: etaInf
      double precision                          :: lambda
      double precision                          :: r
      double precision                          :: s
      integer                                   :: k     
      character(len=CST_BUFFLEN)                :: from 
      

! INITIALISATION      
      from  = 'DViscosity'
      
! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA VISCOSITE
      select case(trim(PD%FD_MU(Fluid,Domain)%PQType))
      case('CONSTANT')
         nbPhiU = getNbNI(UNI)
         dmuk(1:3*nbPhiU,1:n) = 0.0d0
         
         err = OK()

      case('CARREAU-YASUDA')
         eta0   = PD%FD_MU(Fluid,Domain)%PQParam(1)
         etaInf = PD%FD_MU(Fluid,Domain)%PQParam(2)
         lambda = PD%FD_MU(Fluid,Domain)%PQParam(3)
         r      = PD%FD_MU(Fluid,Domain)%PQParam(4)
         s      = PD%FD_MU(Fluid,Domain)%PQParam(5)
            
         call DCarrYasVisc
     &   (
     &   n, eta0, etaInf, lambda, r, s,  UNI, GammaUk, dmuk, dU, err
     &   )

      case('POWER_LAW')
         eta0 = PD%FD_MU(Fluid,Domain)%PQParam(1)
         r    = PD%FD_MU(Fluid,Domain)%PQParam(2)
         
         call DPowerLawVisc(n, eta0, r, UNI, GammaUk, dmuk, dU, err)

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DViscosity')
         return
      end select

      return
      end subroutine DViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawVisc(n, eta0, r, GammaUk, muk, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: eta0
      double precision, intent(in)                    :: r
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(out)     :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: GammaUkNorm

! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         GammaUkNorm = DFRONORM(3, GammaUk(1:3,1:3,k))

         if(GammaUkNorm < LIMINF) GammaUkNorm = LIMINF

         if(r == 1.0d0) then
            muk(k)=eta0
         else
            muk(k)=eta0*GammaUkNorm**(r-1.0d0)
         endif
      enddo 

      err = OK()
      return
      end subroutine PowerLawVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DPowerLawVisc(n, eta0, r, UNI, GammaUk, dmuk, dU, err)
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: eta0
      double precision, intent(in)                    :: r
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: GammaUkPdUnNorm
      double precision                          :: GammaUkMdUnNorm
      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU
      
! RECCUPERATION DU NB DE FONCTIO D'INTERPOLATIO
      nbPhiU = getNbNI(UNI)
      
! CALCUL DE LA DERIVEE DE LA VISCOSITE DE LA LOI DE PUISSANCE
      if(r == 1.0d0) then
         err = OK()
         return
      endif

      do k = 1, n
         do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkPdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, -dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkMdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

            if(GammaUkPdUnNorm < LIMINF) GammaUkPdUnNorm =  LIMINF
            if(GammaUkMdUnNorm < LIMINF) GammaUkMdUnNorm =  LIMINF

! ON CALCULE LA DERIVEE DA LA DIRECTION DESIREE
            dmuk(i,k) = 
     &      eta0*invDu*
     &     (GammaUkPdUnNorm**(r-1.0d0) - GammaUkMdUnNorm**(r-1.0d0))
         enddo 
      enddo 

      err = OK()
      return
      end subroutine DPowerLawVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CarrYasVisc
     &  (
     &  n, eta0, etaInf, lambda, r, s, GammaUk, muk, err
     &  )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: eta0
      double precision, intent(in)                    :: etaInf
      double precision, intent(in)                    :: lambda
      double precision, intent(in)                    :: r
      double precision, intent(in)                    :: s
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:), intent(out)     :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: GammaUkNorm

! CALCUL DE LA VISCOSITE SELON LE MODELE DE CARREAU-YASUDA
      do k = 1, n
         GammaUkNorm = DFRONORM(3, GammaUk(1:3,1:3,k))

         if(GammaUkNorm < LIMINF) GammaUkNorm = LIMINF

         if(r == 1.0d0) then
            muk(k) = eta0
         else
            muk(k) = 
     &      etaInf + (eta0 - etaInf)*
     &      (1.0d0+ (lambda*GammaUkNorm)**s)**((r-1.0d0)/s)
         endif
      enddo

      err = OK()
      return
      end subroutine CarrYasVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DCarrYasVisc
     &  (
     &  n, eta0, etaInf, lambda, r, s, UNI, GammaUk, dmuk, dU, err
     &  )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: eta0
      double precision, intent(in)                    :: etaInf
      double precision, intent(in)                    :: lambda
      double precision, intent(in)                    :: r
      double precision, intent(in)                    :: s
      type(NodalInterp), intent(inout)                :: UNI
      double precision, dimension(:,:,:), intent(in)  :: GammaUk
      double precision, dimension(:,:), intent(out)   :: dmuk
      double precision, intent(in)                    :: dU
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiU
      double precision                          :: invDu
      double precision                          :: GammaUkPdUnNorm
      double precision                          :: GammaUkMdUnNorm
      double precision, dimension(3,3)          :: GammaUkdUn

! INITIALISATION
      invDu = 0.5d0/dU
      
! RECUPERATION DU NOMBRE DE FONCTIO D'INTERPOLATION
      nbPhiU = getNbNI(UNI)

! CALCUL DE LA DERIVEE DE LA VISCOSITE DE LA LOI DE CARREAU-YASUDA
      if(r == 1.0d0) then
         err = OK()
         return
      endif

      do k = 1, n
          do i = 1, 3*nbPhiU
! ON SHIFT A DROITE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )     
            GammaUkPdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

! ON SHIFT A GAUCHE DE dU 
            call VectShiftBkNIGamma
     &      (
     &      UNI, -dU, GammaUk(1:3,1:3,k), i, k, GammaUkdUn(1:3,1:3), err
     &      )
            GammaUkMdUnNorm = DFRONORM(3, GammaUkdUn(1:3,1:3))

            if(GammaUkPdUnNorm < LIMINF) GammaUkPdUnNorm = LIMINF
            if(GammaUkMdUnNorm < LIMINF) GammaUkMdUnNorm = LIMINF

! ON CALCULE LA DERIVEE DA LA DIRECTION DESIREE
            dmuk(i,k) = 
     &      (eta0-etaInf)*invDu*
     &      ((1.0d0+(lambda*GammaUkPdUnNorm)**s)**((r-1.0d0)/s)
     &     - (1.0d0+(lambda*GammaUkMdUnNorm)**s)**((r-1.0d0)/s))
         enddo 
      enddo

      err = OK()
      return
      end subroutine DCarrYasVisc
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Density(PD, n, Fluid, Domain, rhok, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: rhok
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Density'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%FD_RHO(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            rhok(k) = PD%FD_RHO(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine Density
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SurfaceTension(PD, n, Fluid, Domain, gammak, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: gammak
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'SurfaceTension'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%FD_GAMMA(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            gammak(k) = PD%FD_GAMMA(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine SurfaceTension
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ThermalExpansion(PD, n, Fluid, Domain, alphak, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: alphak
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'ThermalExpansion'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DILATATION THERMIQUE AU POINT DE GAUSS DESIRE
      select case(trim(PD%FD_ALPHA(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            alphak(k) = PD%FD_ALPHA(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine ThermalExpansion
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SpecificHeat(PD, n, Fluid, Domain, Cvk, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: Cvk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'SpecificHeat'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%HT_CV(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            Cvk(k) = PD%HT_CV(Fluid,Domain)%PQParam(1)
         enddo
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine SpecificHeat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ThermalConductivity(PD, n, Fluid, Domain, Ckk, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: Ckk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'ThermalConductivity'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%HT_CV(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            Ckk(k) = PD%HT_CK(Fluid,Domain)%PQParam(1)
         enddo
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select
      
      err = OK()
      return 
      end subroutine ThermalConductivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Permeability(PD, n, Fluid, Domain, muk, err)
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: muk
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k   
      double precision                          :: mu0
      double precision                          :: muMax
      double precision                          :: mean
      double precision                          :: stddev
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Permeability'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
            
! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%EM_MU(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            muk(k) = PD%EM_MU(Fluid,Domain)%PQParam(1)         
         enddo
         err = OK()
         
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'Permeability')
        return
      end select

      return
      end subroutine Permeability
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Resistivity
     &           (
     &            PD, n, Fluid, Domain, CurlHk, rhok, Tk, Hk, muk, err
     &           )
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      integer, intent(in)                             :: n
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(out)     :: rhok
      double precision, dimension(:), intent(in)      :: Tk 
      double precision, dimension(:,:), intent(in)    :: Hk 
      double precision, dimension(:), intent(in)      :: muk 
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: k 
      double precision                          :: E0
      double precision                          :: Jc
      double precision                          :: r
      double precision                          :: rhoMin
      double precision                          :: rhoMax
      double precision                          :: Tc
      double precision                          :: T0 
      double precision                          :: r0
      double precision                          :: r1
      double precision                          :: B0  
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Resistivity'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA VISCOSITE 
      select case(trim(PD%EM_RHO(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            rhok(k) = PD%EM_RHO(Fluid,Domain)%PQParam(1)           
         enddo
         err = OK()
         
      case('POWER_LAW')
         E0     = PD%EM_RHO(Fluid,Domain)%PQParam(1)
         Jc     = PD%EM_RHO(Fluid,Domain)%PQParam(2)
         r      = PD%EM_RHO(Fluid,Domain)%PQParam(3)
         rhoMin = PD%EM_RHO(Fluid,Domain)%PQParam(4)
         rhoMax = PD%EM_RHO(Fluid,Domain)%PQParam(5)
         
         call PowerLawRes
     &   (
     &   n, E0, Jc, r, rhoMin, rhoMax, CurlHk, rhok, err
     &   )

      case('POWER_LAW_E_J_T')
         E0     = PD%EM_RHO(Fluid,Domain)%PQParam(1)
         Jc     = PD%EM_RHO(Fluid,Domain)%PQParam(2)
         r      = PD%EM_RHO(Fluid,Domain)%PQParam(3)
         rhoMin = PD%EM_RHO(Fluid,Domain)%PQParam(4)
         rhoMax = PD%EM_RHO(Fluid,Domain)%PQParam(5) 
         Tc     = PD%EM_RHO(Fluid,Domain)%PQParam(6)
         T0     = PD%EM_RHO(Fluid,Domain)%PQParam(7) 
         
         call PowerLawResEJT
     &   (
     &   n, E0, Jc, r, rhoMin, rhoMax, CurlHk, rhok, Tk, Tc, T0,
     &   err
     &   )

      case('POWER_LAW_E_J_B_T')
         E0     = PD%EM_RHO(Fluid,Domain)%PQParam(1)
         Jc     = PD%EM_RHO(Fluid,Domain)%PQParam(2)
         r0     = PD%EM_RHO(Fluid,Domain)%PQParam(3)
         rhoMin = PD%EM_RHO(Fluid,Domain)%PQParam(4)
         rhoMax = PD%EM_RHO(Fluid,Domain)%PQParam(5) 
         Tc     = PD%EM_RHO(Fluid,Domain)%PQParam(6)
         T0     = PD%EM_RHO(Fluid,Domain)%PQParam(7) 
         r1     = PD%EM_RHO(Fluid,Domain)%PQParam(8)
         B0     = PD%EM_RHO(Fluid,Domain)%PQParam(9) 
         
         call PowerLawResEJBT
     &   (
     &   n, E0, Jc, r0, rhoMin, rhoMax, CurlHk, rhok, Tk, Tc, T0,
     &   B0, r1, Hk, muk, err
     &   )

      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
        return
      end select

      return
      end subroutine Resistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DResistivity
     &   (
     &   PD, n, Fluid, Domain, HVI, CurlHk, drhok, dU, err
     &   )
      implicit none 
! ARGUMENTS
      type(PhysicsData), intent(inout)                   :: PD
      integer                                            :: Fluid
      integer, intent(in)                                :: Domain
      integer, intent(in)                                :: n
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: CurlHk
      double precision, dimension(:,:), intent(out)      :: drhok
      double precision, intent(in)                       :: dU
      integer, intent(out)                               :: err
      
! VARIABLES
      double precision                          :: E0
      double precision                          :: Jc
      double precision                          :: r
      integer                                   :: nbPsiH
      double precision                          :: rhoMin
      double precision                          :: rhoMax
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Permeability'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA VISCOSITE
      select case(trim(PD%EM_RHO(Fluid,Domain)%PQType))
      case('CONSTANT')
         nbPsiH = getNbVI(HVI)
         drhok(1:nbPsiH,1:n) = 0.0d0
         err = OK()
         
      case('POWER_LAW')
         E0     = PD%EM_RHO(Fluid,Domain)%PQParam(1)
         Jc     = PD%EM_RHO(Fluid,Domain)%PQParam(2)
         r      = PD%EM_RHO(Fluid,Domain)%PQParam(3)
         rhoMin = PD%EM_RHO(Fluid,Domain)%PQParam(4)
         rhoMax = PD%EM_RHO(Fluid,Domain)%PQParam(5)
         
         call DPowerLawRes
     &   (
     &   n, E0, Jc, r, rhoMin, rhoMax, HVI, CurlHk, drhok, err
     &   )

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DResistivity')
         return
      end select

      return
      end subroutine DResistivity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawRes
     &   (
     &   n, E0, Jc, r, rhoMIn, rhoMax, CurlHk, rhok, err
     &   )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: E0
      double precision, intent(in)                    :: Jc
      double precision, intent(in)                    :: r
      double precision, intent(in)                    :: rhoMin
      double precision, intent(in)                    :: rhoMax
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(out)     :: rhok
      integer, intent(out)                            :: err
      

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: rho
      double precision                          :: CurlHNorm

! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         CurlHNorm = NORM2(CurlHk(1:3,k))
         rho       = (CurlHNorm/abs(Jc))**(r-1.0d0)
         rho       = E0*rho/abs(Jc)         
         if(rho < rhoMin) rho = rhoMin
         if(rho > rhoMax) rho = rhoMax
              
         rhok(k) = rho
      enddo 
      

      err = OK()
      return
      end subroutine PowerLawRes
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawResEJT
     &   (
     &   n, E0, Jc, r, rhoMIn, rhoMax, CurlHk, rhok, Tk, Tc, T0, err
     &   )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: E0
      double precision, intent(in)                    :: Jc
      double precision, intent(in)                    :: r
      double precision, intent(in)                    :: rhoMin
      double precision, intent(in)                    :: rhoMax
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(out)     :: rhok
      double precision, dimension(:), intent(in)      :: Tk 
      double precision, intent(in)                    :: Tc 
      double precision, intent(in)                    :: T0 
      integer, intent(out)                            :: err
      

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: rho
      double precision                          :: CurlHNorm
      double precision                          :: nT 
      double precision                          :: JcT 

! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         CurlHNorm = NORM2(CurlHk(1:3,k))
         nT        = r*T0/Tk(k)
         JcT       = abs(Jc)*(1.0d0-Tk(k)/Tc)/(1.0d0-T0/Tc)
         rho       = (CurlHNorm)**(nT-1.0d0)
         rho       = E0*rho/(JcT**nT)         
         if(rho < rhoMin) rho = rhoMin
         if(rho > rhoMax) rho = rhoMax
              
         rhok(k) = rho
      enddo 
      

      err = OK()
      return
      end subroutine PowerLawResEJT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PowerLawResEJBT
     &   (
     &   n, E0, Jc, r0, rhoMIn, rhoMax, CurlHk, rhok, Tk, Tc, T0, r1, 
     &   B0, Hk, muk, err
     &   )
      implicit none 
! ARGUMENTS
      integer, intent(in)                             :: n
      double precision, intent(in)                    :: E0
      double precision, intent(in)                    :: Jc
      double precision, intent(in)                    :: r0
      double precision, intent(in)                    :: rhoMin
      double precision, intent(in)                    :: rhoMax
      double precision, dimension(:,:), intent(in)    :: CurlHk
      double precision, dimension(:), intent(out)     :: rhok
      double precision, dimension(:), intent(in)      :: Tk 
      double precision, intent(in)                    :: Tc 
      double precision, intent(in)                    :: T0
      double precision, intent(in)                    :: r1 
      double precision, intent(in)                    :: B0 
      double precision, dimension(:,:), intent(in)    :: Hk 
      double precision, dimension(:), intent(in)      :: muk     
      integer, intent(out)                            :: err
      

! VARIABLE(S)
      integer                                   :: k
      double precision                          :: rho
      double precision                          :: CurlHNorm
      double precision                          :: nBT 
      double precision                          :: JcBT 
      double precision                          :: BNorm 

! CALCUL DE LA VISCOSITE SELON LA LOI DE PUISSANCE
      do k = 1, n
         BNorm     = NORM2(Hk(1:3,k)*muk(k))
         CurlHNorm = NORM2(CurlHk(1:3,k))
         nBT       = (r1+(r0-r1)/(1.0d0+BNorm/B0))*T0/Tk(k)
         JcBT      = abs(Jc)*(1.0d0-Tk(k)/Tc)/
     &                       ((1.0d0-T0/Tc)*1.0d0+Bnorm/B0)
         rho       = (CurlHNorm)**(nBT-1.0d0)
         rho       = E0*rho/(JcBT**nBT)         
         if(rho < rhoMin) rho = rhoMin
         if(rho > rhoMax) rho = rhoMax
              
         rhok(k) = rho
      enddo 
      

      err = OK()
      return
      end subroutine PowerLawResEJBT
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DPowerLawRes
     &   (
     &   n, E0, Jc, r, rhoMIn, rhoMax, HVI, CurlHk, drhok, err
     &   )
      implicit none 
! ARGUMENTS
      integer, intent(in)                                :: n
      double precision, intent(in)                       :: E0
      double precision, intent(in)                       :: Jc
      double precision, intent(in)                       :: r
      double precision, intent(in)                       :: rhoMin
      double precision, intent(in)                       :: rhoMax
      type(VectInterp), intent(in)                       :: HVI
      double precision, dimension(:,:), intent(in)       :: CurlHk
      double precision, dimension(:,:), intent(out)      :: drhok
      integer, intent(out)                               :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: nbPhiH
      double precision                          :: invDu
      double precision                          :: CurlHkPdUnNorm
      double precision                          :: CurlHkMdUnNorm
      double precision, dimension(3)            :: CurlHkdUn
      double precision                          :: drho
      double precision                          :: rhoM
      double precision                          :: rhoP

! INITIALISATION
      invDu  = 0.5d0/CST_DU
      
! RECCUPERATION DU NB DE FONCTIO D'INTERPOLATIO
      nbPhiH = getNbVI(HVI)

      do k = 1, n
         do i = 1, nbPhiH
! ON SHIFT A DROITE DE dU 
            call ShiftBkVICurl
     &      (
     &      HVI, CST_DU, CurlHk(1:3,k), i, k, CurlHkdUn(1:3), err
     &      )
            CurlHkPdUnNorm = NORM2(CurlHkdUn)

! ON SHIFT A GAUCHE DE dU 
            call ShiftBkVICurl
     &      (
     &      HVI, -CST_DU, CurlHk(1:3,k), i, k, CurlHkdUn(1:3), err
     &      )
            CurlHkMdUnNorm = NORM2(CurlHkdUn)

! ON CALCULE LA DERIVEE DA LA DIRECTION DESIREE
            rhoM = (CurlHkMdUnNorm/abs(Jc))**(r-1.0d0)
            rhoM = E0*rhoM/abs(Jc)
            if(rhoM < rhoMin) rhoM = rhoMin
            if(rhoM > rhoMax) rhoM = rhoMax
                       
            rhoP = (CurlHkPdUnNorm/abs(Jc))**(r-1.0d0)
            rhoP = E0*rhoP/abs(Jc)
            if(rhoP < rhoMin) rhoP = rhoMin
            if(rhoP > rhoMax) rhoP = rhoMax
            
            drho = (rhoP - rhoM)*invDu          
            drhok(i,k) = drho 
         enddo 
      enddo 

      err = OK()
      return
      end subroutine DPowerLawRes
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function NORM2(V)
      implicit none 
! ARGUMENT
      double precision, dimension(3)         :: V
      
      NORM2 = DSQRT(V(1)*V(1) + V(2)*V(2) + V(3)*V(3))
      return 
      end function NORM2
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ElasticViscosity(PD, n, Fluid, Domain, etak, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: etak
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Elastic viscosity'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%FD_ETA(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            etak(k) = PD%FD_ETA(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine ElasticViscosity
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TimeRelaxation(PD, n, Fluid, Domain, lambdak, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: lambdak
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Time relaxation'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%FD_LAMBDA(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            lambdak(k) = PD%FD_LAMBDA(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine TimeRelaxation
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PTTCoefficient(PD, n, Fluid, Domain, epsk, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: epsk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'PTT coefficient'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%FD_EPS(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            epsk(k) = PD%FD_EPS(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine PTTCoefficient
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GiesekusCoefficient(PD, n, Fluid, Domain, valphak, err)
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: valphak
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Giesekus coefficient'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%FD_VALPHA(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            valphak(k) = PD%FD_VALPHA(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine GiesekusCoefficient
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DiffusionCoefficient
     &           (
     &            PD, n, Fluid, Domain, diffCoeffk, err
     &           )
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: diffCoeffk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Diffusion coefficient'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%PM_A(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            diffCoeffk(k) = PD%PM_A(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine DiffusionCoefficient
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReactionCoefficient
     &           (
     &            PD, n, Fluid, Domain, reactCoeffk, err
     &           )
      implicit none
! ARGUMENTS
      type(PhysicsData), intent(inout)                :: PD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: Fluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: reactCoeffk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from  = 'Reaction coefficient'

! VERIFICATION
      if(.not. PD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid <= 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > PD%nbDomain .or. Fluid > PD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. PD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! EVALUATION DE LA DENSITE AU POINT DE GAUSS DESIRE
      select case(trim(PD%PM_C(Fluid,Domain)%PQType))
      case('CONSTANT')
         do k = 1, n
            reactCoeffk(k) = PD%PM_C(Fluid,Domain)%PQParam(1)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine ReactionCoefficient
!======================================================================!
!                                                                      !
!======================================================================!
      end module PhysicsMod