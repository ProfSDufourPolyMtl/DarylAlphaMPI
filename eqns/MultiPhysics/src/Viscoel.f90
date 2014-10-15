      module ViscoelMod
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
      type, private :: ModelData
      character(len=32)                         :: MDType
      double precision, dimension(MAXPARAM)     :: MDParam
      end type ModelData
!======================================================================!
!                                                                      !
!======================================================================!
      type :: ViscoelData
      private
! DONNEES POUR LA VISCOELASTICITE
      integer                                         :: nbFluid   = 0 
      integer                                         :: nbDomain  = 0
      
! MECANIQUE DES FLUIDES (NAVIER-STOKES)
      type(ModelData), dimension(:,:), pointer        :: FD_VEL =>NULL()

! GESTION D'INITIALISATION 
      logical                                   :: INITIALIZED  =.false.
      end type ViscoelData     
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ViscoelInitialize(VD, nbFluid, nbDomain, err)
      implicit none 
! ARGUMENTS
      type(ViscoelData), intent(inout)          :: VD
      integer, intent(in)                       :: nbFluid
      integer, intent(in)                       :: nbDomain
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: Domain 
      integer                                   :: Fluid
      
! VERIFICATION
      if(nbDomain <= 0 .or. nbFluid < 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'ViscoelInitialize')
         return
      endif
      
! CORPS DE LA FONCTION      
! ALLOCATION 
      allocate(VD%FD_VEL(nbFluid+1,nbDomain), stat=err)
      if(err /=0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'ViscoelInitialize')
         return
      endif
      
      VD%nbDomain = nbDomain
      VD%nbFluid  = nbFluid
      
! INITIALISATION
      do Domain = 1, VD%nbDomain
         do Fluid = 1, VD%nbFluid+1
         
            VD%FD_VEL(Fluid,Domain)%MDType                  = 'CONSTANT'
            VD%FD_VEL(Fluid,Domain)%MDParam(1:MAXPARAM)     = 1.0d0
         enddo
      enddo 
      VD%INITIALIZED = .true.

      err = OK()
      return
      end subroutine ViscoelInitialize 
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine ViscoelSet(VD,iFluid,Domain,MDType,MDParam,err)
      implicit none 
! ARGUMENT
      type(ViscoelData), intent(inout)          :: VD
      integer, intent(in)                       :: iFluid
      integer, intent(in)                       :: Domain
      character(len=*), intent(in)              :: MDType
      double precision, dimension(:), intent(in):: MDParam
      integer, intent(out)                      :: err                     
      
! VARIABLES
      integer                                   :: Fluid
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      Fluid = iFluid
      from  = 'ViscoelSet'

! VERIFICATION
      if(.not. VD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid < 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > VD%nbDomain .or. Fluid > VD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. VD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! CORRECTION
      if(Fluid == 0 ) Fluid = Fluid + 1

! CORPS DE LA FONCTION      
      VD%FD_VEL(Fluid,Domain)%MDType      = trim(MDType)
      VD%FD_VEL(Fluid,Domain)%MDParam     = MDParam(1:MAXPARAM)
         
      err = OK()
      return 
      end subroutine ViscoelSet      
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isViscoelInitialized(VD)
      implicit none
! ARGUMENTS
      type(ViscoelData), intent(inout)              :: VD

      isViscoelInitialized = VD%INITIALIZED
      return
      end function isViscoelInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ViscoelFinalize(VD, err)
      implicit none 
! ARGUMENTS
      type(ViscoelData), intent(inout)              :: VD
      integer, intent(out)                            :: err 
      
! FINALISATION      
      deallocate(VD%FD_VEL)      
      nullify(VD%FD_VEL)     
      
      VD%nbDomain = 0
      VD%nbFluid  = 0
      
      VD%INITIALIZED = .false.     

      err = OK()
      return
      end subroutine ViscoelFinalize      
!======================================================================!
!                                                                      !
!======================================================================!  
! VISCOELASTICITE
      subroutine Viscoelasticity
     &  (
     &  VD, n, iFluid, Domain, etaVk, lambdaVk, epsVk, alphaVk, err
     &  )
      implicit none
! ARGUMENTS
      type(ViscoelData), intent(inout)                :: VD
      integer, intent(in)                             :: n
      integer, intent(in)                             :: iFluid
      integer, intent(in)                             :: Domain
      double precision, dimension(:), intent(out)     :: etaVk
      double precision, dimension(:), intent(out)     :: lambdaVk
      double precision, dimension(:), intent(out)     :: epsVk
      double precision, dimension(:), intent(out)     :: alphaVk
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: k
      integer                                   :: Fluid
      character(len=CST_BUFFLEN)                :: from 
      

! INITIALISATION      
      from  = 'Viscoelasticity'
      Fluid = iFluid
      
! VERIFICATION
      if(.not. VD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Domain <= 0 .or. Fluid < 0)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif

      if(Domain > VD%nbDomain .or. Fluid > VD%nbFluid)then 
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
      if(Fluid <= 0 .and. VD%nbFluid > 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, from)
         return
      endif
      
! CORRECTION
      if(Fluid == 0 ) Fluid = Fluid + 1   

! EVALUATION DE LA VISCOELASTICITE AU POINT DE GAUSS DESIRE
      select case(trim(VD%FD_VEL(Fluid,Domain)%MDType))
      case('CONSTANT')
         do k = 1, n
            etaVk(k)    = VD%FD_VEL(Fluid,Domain)%MDParam(1)
            lambdaVk(k) = VD%FD_VEL(Fluid,Domain)%MDParam(2)
            epsVk(k)    = VD%FD_VEL(Fluid,Domain)%MDParam(3)
            alphaVk(k)  = VD%FD_VEL(Fluid,Domain)%MDParam(4)
         enddo 
         err = OK()

      case default 
         err  = INVALID_ARG_ERR()
         call WriteErrMessage(err, from)
         return
      end select

      err = OK()
      return 
      end subroutine Viscoelasticity
!======================================================================!
!                                                                      !
!======================================================================! 
      end module ViscoelMod