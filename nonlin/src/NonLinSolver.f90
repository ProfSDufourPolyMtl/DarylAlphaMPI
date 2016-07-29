#include "../../rules.inc"
      module NonLinSolverMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use MPI_BlasAddonsMod
      use ElementMod
      use MPI_LinearSolverMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod

      use GlobalEquationsMod
      use PhysicsMod
      use DataIOMod
      use TurbulenceMod
      use ViscoelMod
      use MPI
      

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! CONSTANTES/VARIABLES                                                 !
!======================================================================!
      double precision, parameter, private      :: DIVTOL      = 1.0d20
      integer, parameter, private               :: CONVERGENCE = 100
      integer, parameter, private               :: DIVERGENCE  = 101
      integer, parameter, private               :: GOON        = 102
      integer, parameter, private               :: STATIONARY  = 103
      integer, parameter, private               :: DGDIM       = 128

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!   
      type :: NLSData
      private   
! NOYAUX (TRONC COMMUN)      
      type(ElementData), pointer                :: ED          => NULL()
      type(MeshData), pointer                   :: MD          => NULL()
      type(QuadratureData), pointer             :: QD          => NULL()
      type(PhysicsData), pointer                :: PD          => NULL()
      type(TurbulenceData), pointer             :: TD          => NULL()
      type(ViscoelData), pointer                :: VD          => NULL()
      type(TimeSchemeData), pointer             :: TSD         => NULL()   
      type(MultiPhysicsData), pointer           :: MP          => NULL()
   
! REDEMARRAGE 
      logical                                   :: RESTART      =.false.

! DONNEES DU PROBLEME
! DONNEES POUR L'INTEGRATION TEMPORELLE
      double precision                          :: time         = 0.0d0
      double precision                          :: EndTime      = 0.0d0
      double precision                          :: dt           = 0.0d0
      logical                                   :: unsteady     =.false.
      integer                                   :: timeStep     = 0
      integer                                   :: maxTimeStep  = 0
      
! DONNEES DU SOLVER
! INTERRUPTEURS
      logical                                   :: buildMat  =.false.
      logical                                   :: diff      =.false.
      
! DONNEES POUR LA RESOLUTION 
! LINEAIRE
      logical                                   :: krylov    =.false.
      logical                                   :: pkrylov   =.false.
      character(len=16)                         :: solver    = ''
      logical                                   :: LPrecond  =.false.
      character(len=8)                          :: LPType    =''
      logical                                   :: RPrecond  =.false.
      character(len=8)                          :: RPType    =''
      integer                                   :: Maxfil    = 0
      integer                                   :: ProjDim   = 0
      double precision                          :: aTol      = 0.0d0
      double precision                          :: maxTol    = 0.0d0

! NON-LINEAIRE
      integer                                   :: maxPicard = 0
      integer                                   :: maxNewton = 0
      double precision                          :: SolTol    = 0.0d0
      double precision                          :: resTol    = 0.0d0    
      
! SYSTEME GLOBAL
      integer                                   :: nbUnknown   = 0
      type(Matrix)                              :: AMat
      type(Matrix)                              :: PMat
      
      integer                                   :: nbDOF       = 0
      double precision                          :: SOLCj       = 1.0d0
      type(DoublePointer),dimension(:),pointer  :: SOL         => NULL()
      double precision, dimension(:),pointer    :: t           => NULL()
      double precision, dimension(:), pointer   :: dSOLdt      => NULL()
      double precision, dimension(:), pointer   :: dSOL        => NULL()
      double precision, dimension(:), pointer   :: RHS         => NULL()

! REORDONNEMENT DES INDICES
      logical                                   :: reordering   =.false. 
      integer, dimension(:), pointer            :: PERM        => NULL()
      character(len=8)                          :: ALGO         = ''

! DG SOLVEUR
      logical                                   :: Galerkin     =.false.
      logical                                   :: DG           =.false.
      double precision                          :: DGResNRMP    = 0.0d0
      double precision                          :: DGdSNRMP     = 0.0d0
      double precision                          :: DGdSNRMINF   = 0.0d0
      double precision                          :: DGSOLNRMP    = 0.0d0 
      double precision                          :: DGSOLTol     = 0.0d0
      double precision                          :: DGresTol     = 0.0d0 
      integer                                   :: DGMaxIter    = 0
      integer                                   :: nbElement    = 0 
      integer, dimension(2)                     :: DGindElCheck 
      logical, dimension(:), pointer            :: DGElCheck   => NULL()
      integer, dimension(:), pointer            :: DGelRenum   => NULL()
      double precision, dimension(:), pointer   :: DGShareDDL  => NULL()
      
! COMMUNICATION 
      integer                                   :: NB_SHARE    = 0 
      integer, dimension(:), pointer            :: WEIGHT      => NULL()
      integer, dimension(:), pointer            :: SHARE_PART  => NULL()
      
      integer, dimension(:), pointer            :: EXPAND      => NULL()
      integer, dimension(:), pointer            :: RESTRICT    => NULL()
      
!       integer                                   :: DBUF_LEN    =  0
      double precision, dimension(:), pointer   :: DSEND_BUF   => NULL()
      double precision, dimension(:), pointer   :: DRECV_BUF   => NULL()
      
      integer                                   :: GLBNBDOF    =  0 


! GESTION DE L'INITIALISATION
      logical                                   :: INITIALIZED = .false.
      
! TEST 
      logical                                   :: WithRestart  =.false.
      logical                                   :: WRMS         =.false.
      double precision                          :: dtRtol       = 1.0d-3
      double precision                          :: dtAtol       = 1.0d-3
      
      end type NLSData

!======================================================================!
! LISTE DES FONCTIONS PRIVEES                                          !
!======================================================================!
      private                                   :: NLSAssembly
      private                                   :: StatusOfConvergence
      private                                   :: NLSNonLinearSolve
      private                                   :: NLSSolveUnsteady
      private                                   :: NLSSolutionInitialize
      private                                   :: NLSSolutionUpdate
      private                                   :: NLSTimeStepInitialize
      private                                   :: NLSTimeStepUpdate
      private                                   :: NLSWriteSolution

      contains
      
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine NLSInitialize(NLS, err)
      implicit none 
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err
      
! ARGUMENTS
      logical                                      :: Stokes
      character(len=8)                             :: FDElType
      logical                                      :: FDConvection
      logical                                      :: FDViscoel
      character(len=16)                            :: FDViscoelModel
      character(len=16)                            :: FDViscoelForm
      logical                                      :: FDGravity
      logical                                      :: FDBoussinesq
      double precision                             :: FDBoussRefTemp
      logical                                      :: FDCentrifugal
      logical                                      :: FDCoriolis
      logical                                      :: FDCapForce
      logical                                      :: FDLorentz
      logical                                      :: FDExtForce

      logical                                      :: FDVESUPG
      logical                                      :: FDVEDG 
      logical                                      :: isDVESS 
      double precision                             :: DVESSParam
      character(len=8)                             :: VEElType
      character(len=16)                            :: ProjType 
      logical                                      :: StabLC 
      character(len=16)                            :: ProjTypeLC
      double precision                             :: StabLCParam
      logical                                      :: isConfLog
      
      logical                                      :: Heat
      character(len=8)                             :: HTElType
      logical                                      :: HTConvection
      logical                                      :: HTViscDiss
      logical                                      :: HTJoule
      logical                                      :: HTExtForce
      
      logical                                      :: Transport
      character(len=8)                             :: TRElType
      logical                                      :: TRExtForce
      logical                                      :: TRMasse 
      logical                                      :: TRSUPG
      logical                                      :: TRDG
      logical                                      :: TRDGSL
      character(len=16)                            :: TRDGSLType
      double precision                             :: TReps
      double precision                             :: TRFDIFFTOL
      character(len=8)                             :: TRrecovery
      integer                                      :: TRnbFluid
      
      logical                                      :: Maxwell
      character(len=8)                             :: EMElType
      logical                                      :: EMOhm 
      logical                                      :: EMExtForce
      logical                                      :: EMMixed
      logical                                      :: EMRegul
      double precision                             :: EMeps
      logical                                      :: EMDG 
      character(len=8)                             :: EMDGElType 

      logical                                      :: Darcy 
      character(len=8)                             :: PMElType 
      logical                                      :: PMExtForce
      
      logical                                      :: Turbulence
      character(len=16)                            :: TurbViscModel
      double precision                             :: TurbViscCS 
      double precision                             :: TurbViscDelta 
      
      logical                                      :: Unsteady
      character(len=4)                             :: TimeScheme
      integer                                      :: maxTimeStep
      integer                                      :: order
      logical                                      :: adapt
      double precision                             :: dtMax      
      double precision                             :: dtMin
      double precision                             :: dtRtol
      double precision                             :: dtAtol
      
      character(len=16)                            :: solver
      logical                                      :: krylov
      logical                                      :: pkrylov
      logical                                      :: LPrecond
      character(len=8)                             :: LPType
      logical                                      :: RPrecond
      character(len=8)                             :: RPType
      logical                                      :: Reordering
      integer                                      :: Maxfil
      double precision                             :: maxTol
      double precision                             :: atol
                 
      integer                                      :: maxPicard
      integer                                      :: maxNewton
      double precision                             :: SolTol
      double precision                             :: resTol
     
      double precision                             :: DGSolTol
      double precision                             :: DGresTol 
      integer                                      :: DGmaxIter
      
      integer                                      :: PrecDeg
      double precision, dimension(45)              :: Adim
      logical, dimension(25)                       :: OptVar
      
      integer                                      :: nbElTag
      double precision                             :: ddum
      integer                                      :: idum 
      logical                                      :: ldum 
      integer                                      :: i
      integer                                      :: ProjDim
      integer                                      :: rank
  
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: from    = ''
      character(len=CST_BUFFLEN)                :: message = ''

      from = 'NLSInitialize'
      
! ACQUISITION DU RANG DU PROCESSUS
      call MPI_Comm_Rank(MPI_COMM_WORLD,rank,err)

! VERIFICATION 
      if(NLS%INITIALIZED)then
         err = FAILURE()
         message = 'module deja initialise'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      if(rank==0)then
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
         write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
         write(IOS_STDOUT,'(a)') 
     &   '|                INITIALISATION DU SOLVEUR                  |'
         write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
         write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
         write(IOS_STDOUT,'(a)') 
     &   "| Lecture du fichier data                                   |"
      endif
     
! ACQUISITION DES DONNEES DU PROBLEME A RESOUDRE
      call ReadDataFile
     &  (
     &  Stokes, FDElType, FDConvection, FDViscoel, FDViscoelModel, 
     &  FDViscoelForm, FDGravity, FDBoussinesq, FDBoussRefTemp, 
     &  FDCentrifugal, FDCoriolis, 
     &  FDCapForce, FDLorentz, FDExtForce,
     &  FDVESUPG, FDVEDG, isDVESS, DVESSParam, VEElType,  
     &  StabLC, StabLCParam, Heat, HTElType, HTConvection,
     &  HTViscDiss, HTJoule, HTExtForce, Transport, TRElType, 
     &  TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL, TRDGSLType, TReps, 
     &  TRFDIFFTOL, TRrecovery, TRnbFluid, Maxwell, EMElType, EMOhm,  
     &  EMExtForce, EMMixed, EMRegul, EMeps, EMDG, EMDGElType, Darcy, 
     &  PMElType, PMExtForce, Turbulence, TurbViscModel, 
     &  TurbViscCS, TurbViscDelta, Unsteady, TimeScheme, maxTimeStep, 
     &  order, adapt, dtMax, dtMin, dtRtol, dtAtol, solver, krylov, 
     &  pkrylov, LPrecond, LPType, RPrecond, RPType, reordering, Maxfil, 
     &  maxtol, atol, MaxPicard, MaxNewton, SolTol, ResTol, DGSolTol, 
     &  DGResTol, DGmaxIter, PrecDeg, Adim, OptVar, err
     &  )
! ALLOCATION ET INITIALISATION DES MODULES
      if(rank==0)then
       write(IOS_STDOUT,'(a)') 
     &   "| Initialisation des modules internes                       |"
      endif
           
! ACQUISITION DE DONNEES PROVENANT DE DIFFERENTS MODULES
! MODULE DE QUADRATURE
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en espace                                |"
      endif
     
      allocate(NLS%QD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      call QuadratureInitialize(NLS%QD, precdeg, err)
      if(err /= 0) stop 
      
! MODULE ELEMENT 
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Element de reference                                 |"
      endif
      allocate(NLS%ED, stat=err)      
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      isConfLog = .false.
      if(FDViscoelForm=='LOG-CONFORMATION') isConfLog = .true.

      call ElementInitialize
     &  (
     &  NLS%ED, Stokes, FDElType, FDViscoel, FDVEDG, VEElType, 
     &  isConfLog, Heat, HTElType, Transport, TRDG, TRnbFluid, 
     &  TRElType, Maxwell, EMElType, EMMixed, EMDG, EMDGElType, 
     &  Darcy, PMElType, err
     &  )
      if(err /= 0) stop
      
! MODULE DE MAILLAGE
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Maillage                                             |"
      endif
     
      allocate(NLS%MD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      NLS%DG = .false.
      if(FDViscoel .or. Transport .or. Maxwell)then 
        if(TRDG .or. FDVEDG .or. EMDG) NLS%DG = .true.
      endif 

      call meshInitialize(NLS%MD, NLS%ED, NLS%QD, NLS%DG, err)
      if(err /= 0) stop
      
! MODULE DE LA PHYSIQUE
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Proprietes physiques                                 |"
      endif
     
      allocate(NLS%PD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
     
      nbElTag = getMeshNbElTag(NLS%MD,err)
      call PhysicsInitialize(NLS%PD, TRnbFluid, nbElTag, err)
      if(err /= 0) stop        

! MODULE DE TURBULENCE
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Turbulence                                           |"
      endif
     
      allocate(NLS%TD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      call TurbulenceInitialize(NLS%TD, err)
      if(err /= 0) stop
      
! MODULE DE VISCOELASTICITE
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Viscoelasticite                                      |"
      endif
     
      allocate(NLS%VD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      call ViscoelInitialize(NLS%VD, TRnbFluid, nbElTag, err)
      if(err /= 0) stop
      
! MODULE D'INTEGRATION EN TEMPS
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Integration en temps                                 |"
      endif
     
      allocate(NLS%TSD, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      idum = getMeshNbDOF(NLS%MD, err) 
      ddum = 1.0d-8/dtMax
      if(dtMin > 0.0d0) ddum = dtMin/dtMax
      
      call TimeSchemeInitialize
     &   (
     &   NLS%TSD, TimeScheme, order, adapt, adapt, dtMax, ddum, dtRtol, 
     &   dtAtol, idum, err
     &   )          
      if(err /= 0) stop        
      
      
! MODULE MULTI-PHYSIQUE
      if(rank==0)then
         write(IOS_STDOUT,'(a)') 
     &   "|    - Multi-physiques                                      |" 
      endif
      
      allocate(NLS%MP, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      call MultiPhysicsInitialize
     &  (
     &  NLS%MP, NLS%ED, NLS%MD, NLS%PD, NLS%TD, NLS%VD, NLS%QD, NLS%TSD,  
     & 
     &  Stokes, 
     &  FDConvection, FDViscoel, FDGravity, FDCentrifugal, FDCoriolis, 
     &  FDCapForce, FDLorentz, FDExtForce, FDBoussinesq, FDBoussRefTemp,  
     &  FDVESUPG, FDVEDG, isDVESS, DVESSParam, FDViscoelModel,   
     &  isConfLog, StabLC, StabLCParam,
     &  
     &  Heat, 
     &  HTConvection, HTViscDiss, HTJoule, HTExtForce, 
     &  
     &  Transport,
     &  TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL, TRDGSLType, TReps,  
     &  TRFDIFFTOL, TRrecovery, TRnbFluid,
     &  
     &  Maxwell, 
     &  EMOhm, EMExtForce, EMMixed, EMRegul, EMeps, EMDG, 
     &
     &  Darcy, PMExtForce, 
     &  
     &  Unsteady, Turbulence, TurbViscModel, TurbViscCS, TurbViscDelta, 
     &  Adim, OptVar, PrecDeg, ProjDim, err
     &  )
      if(err /= 0) stop

! COPIE DES DONNES 
      NLS%unsteady       = unsteady
      NLS%solver         = solver
      NLS%krylov         = krylov
      NLS%pkrylov        = pkrylov
      NLS%LPrecond       = LPrecond
      NLS%LPType         = LPType
      NLS%RPrecond       = RPrecond
      NLS%RPType         = RPType
      NLS%Reordering     = Reordering
      NLS%Maxfil         = Maxfil
      NLS%atol           = atol
      NLS%maxTol         = maxTol
      NLS%maxPicard      = maxPicard
      NLS%maxNewton      = maxNewton
      NLS%SolTol         = SolTol
      NLS%resTol         = resTol
      NLS%EndTime        = maxTimeStep*dtMax
      NLS%maxTimeStep    = maxTimeStep + 1
      NLS%ProjDim        = 0
      NLS%time           = 0.0d0  
      NLS%dtRtol         = dtRtol
      NLS%dtAtol         = dtAtol
      NLS%DGSOLTol       = DGSolTol
      NLS%DGResTol       = DGResTol 
      NLS%DGMaxIter      = DGMaxIter
      NLS%Galerkin       = .false.
      NLS%DGResNRMP      = 0.0d0       
      NLS%DGdSNRMP       = 0.0d0
      NLS%DGdSNRMINF     = 0.0d0
      ldum = (Maxwell .and. .not. EMDG)
      if(Stokes .or. Heat .or. TRSUPG .or. Darcy .or. ldum ) 
     &                   NLS%Galerkin = .true.
      if(.not. NLS%Galerkin)then          
         NLS%SolTol = NLS%DGSOLTol
         NLS%resTol = NLS%DGResTol
      endif
      NLS%nbElement = getMeshNbElement(NLS%MD, err)
      idum = getMeshNbDdlDGShare(NLS%MD, err)
      if(err==0) allocate(NLS%DGElCheck(NLS%nbElement), stat=err)
      if(err==0) allocate(NLS%DGElRenum(NLS%nbElement), stat=err)
      if(err==0) allocate(NLS%DGShareDDL(idum), stat=err)

! CORRECTIONS 
      NLS%WRMS = adapt .and. unsteady 
      NLS%WithRestart = NLS%WRMS
      if(adapt .and. unsteady) NLS%maxTimeStep = 1000000000
      if(NLS%pkrylov)          NLS%ProjDim     = ProjDim

! ALLOCATION DES COMPOSANTES DU SYSTEME LINEAIRE GLOBAL    
      NLS%nbDOF     = getMeshNbDOF(NLS%MD, err)
      NLS%nbUnknown = getMeshVarNbUnknown(NLS%MD,'', err)

! ON EN ALLOUE PLUS QUE NECESSAIRE, MAIS CA SIMPLIFIE LA GESTION.
      if(err==0) allocate(NLS%t(MAXNBSOL), stat=err)
      if(err==0) allocate(NLS%SOL(MAXNBSOL),stat=err)
      do i = 1, MAXNBSOL
         if(err == 0) allocate(NLS%SOL(i)%DP(NLS%nbDOF), stat=err)
      enddo 
      if(err == 0) allocate(NLS%dSOLdt(NLS%nbDOF), stat=err)
      if(err == 0) allocate(NLS%dSOL(NLS%nbDOF), stat=err)   
      if(err == 0) allocate(NLS%RHS(NLS%nbUnknown), stat=err)
      if(err == 0) allocate(NLS%PERM(NLS%nbUnknown), stat=err)

      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! REDUCTION DE LA LARGEUR DE BANDE 
      do i = 1, NLS%nbUnknown 
         NLS%PERM(i)  = i
      enddo  
      NLS%INITIALIZED  =.true.  
      
! ECRITUDE DE LA PARTIE STATIQUE DE LA SORTIE GENERIQUE DE DARYL
      call WriteSolutionData(NLS%MD,'./sol/iter',err)
      if(rank==0)then      
         write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture du fichier Daryl.log                        |'    
! ECRIRE LES DONNEES ET LES STATS DANS LE FICHIER DARYL.LOG
         call WriteDataLog
     &  (
     &  NLS%MD, Stokes, FDElType, FDConvection, FDViscoel, 
     &  FDViscoelModel, FDViscoelForm, FDGravity, FDBoussinesq, 
     &  FDBoussRefTemp, FDCentrifugal,  
     &  FDCoriolis, FDCapForce, FDLorentz, FDExtForce, Heat, HTElType, 
     &  HTConvection, HTViscDiss, HTJoule, HTExtForce, Transport, 
     &  TRElType, TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL, TRDGSLType, 
     &  TReps, TRFDIFFTOL, TRrecovery, TRnbFluid, Maxwell, EMElType, 
     &  EMOhm, EMExtForce, EMMixed, EMRegul, EMeps, Darcy, PMElType,
     &  PMExtForce, Turbulence, TurbViscModel, Unsteady, TimeScheme, 
     &  maxTimeStep, order, adapt, dtMax, dtMin, dtRtol, dtAtol, solver, 
     &  krylov, pkrylov, LPrecond, LPType, RPrecond, RPType, reordering, 
     &  Maxfil, maxtol, atol, MaxPicard, MaxNewton, SolTol, ResTol,
     &  DGSolTol, DGResTol, DGmaxIter, PrecDeg, Adim, OptVar, err
     &  )
     
         write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
         write(IOS_STDOUT,'(a)') 
     &   '|___________________________________________________________|'
      endif
      
! DONNEES ET BUFFER DE COMMUNICATION 
      call getMeshCommTbl
     &   (
     &   NLS%MD, NLS%WEIGHT, NLS%SHARE_PART, NLS%NB_SHARE, err
     &   )
     
      call getMeshExpand(NLS%MD,NLS%EXPAND,err)
      call getMeshRestrict(NLS%MD,NLS%RESTRICT,err)
      
! ON EN ALLOUE PLUS QUE NECESSAIRE, MAIS CA SIMPLIFIE LA GESTION.
      if(NLS%DG)then
        idum = getMeshNbDdlDGShare(NLS%MD, err)
        NLS%NB_SHARE = max(NLS%NB_SHARE,idum)
      endif 

      allocate(NLS%DSEND_BUF(NLS%NB_SHARE), stat=err)
      if(err==0) allocate(NLS%DRECV_BUF(NLS%NB_SHARE),stat=err)
     
      NLS%GLBNBDOF = getMeshGlbNbDOF(NLS%MD, err)      

      err = OK()
      return
      end subroutine NLSInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isNLSInitialized(NLS)
      implicit none 
! ARGUMENT
      type(NLSData), intent(in)                 :: NLS
      
      isNLSInitialized = NLS%INITIALIZED
      return 
      end function isNLSInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSFinalize(NLS, err)
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 
      
! VARIABLES 
      integer                                   :: i 
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION 
      from    = 'NLSFinalize'
      message = ''
      
! APPEL DES DESTRUCTEURS DES MODULES
      call MultiPhysicsFinalize(NLS%MP,err)
      call TimeSchemeFinalize(NLS%TSD,err)
      call ViscoelFinalize(NLS%VD,err)
      call TurbulenceFinalize(NLS%TD,err)
      call PhysicsFinalize(NLS%PD,err)
      call QuadratureFinalize(NLS%QD,err)
      call MeshFinalize(NLS%MD,err)
      call ElementFinalize(NLS%ED,err)

! DESALLOCATION LOCALE
      if(associated(NLS%QD))        deallocate(NLS%QD)
      if(associated(NLS%TSD))       deallocate(NLS%TSD)
      if(associated(NLS%MP))        deallocate(NLS%MP)
      if(associated(NLS%PD))        deallocate(NLS%PD)
      if(associated(NLS%TD))        deallocate(NLS%TD)
      if(associated(NLS%VD))        deallocate(NLS%VD)
      if(associated(NLS%MD))        deallocate(NLS%MD)
      if(associated(NLS%ED))        deallocate(NLS%ED)
      if(associated(NLS%dSOLdt))    deallocate(NLS%dSOLdt)
      if(associated(NLS%dSOL))      deallocate(NLS%dSOL)
      if(associated(NLS%RHS))       deallocate(NLS%RHS)
      if(associated(NLS%PERM))      deallocate(NLS%PERM)
      
      nullify(NLS%QD)
      nullify(NLS%TSD)
      nullify(NLS%MP)
      nullify(NLS%PD)
      nullify(NLS%TD)
      nullify(NLS%VD)
      nullify(NLS%MD)
      nullify(NLS%ED)
      nullify(NLS%dSOLdt)
      nullify(NLS%dSOL)
      nullify(NLS%RHS)
      nullify(NLS%PERM)
      
      deallocate(NLS%DGElCheck); nullify(NLS%DGElCheck)
      deallocate(NLS%DGElRenum); nullify(NLS%DGElRenum)
      deallocate(NLS%DGShareDDL); nullify(NLS%DGShareDDL)

      do i = 1, MAXNBSOL
         deallocate(NLS%SOL(i)%DP)
         nullify(NLS%SOL(i)%DP)
      enddo
      deallocate(NLS%SOL)
      deallocate(NLS%t)
      nullify(NLS%SOL)
      nullify(NLS%t)

      call delMat(NLS%AMat,err)
      call delMat(NLS%PMat,err)     
      
      
! DONNEES ET BUFFER DE COMMUNICATION 
      nullify(NLS%SHARE_PART)
      nullify(NLS%WEIGHT)
      nullify(NLS%EXPAND)
      nullify(NLS%RESTRICT)
      
      deallocate(NLS%DSEND_BUF)
      deallocate(NLS%DRECV_BUF)
      nullify(NLS%DSEND_BUF)
      nullify(NLS%DRECV_BUF)      
      
      NLS%INITIALIZED = .false.
      
      err = OK()
      return
      end subroutine NLSFinalize     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSAssembly(NLS,err)
      implicit none 
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: k
      integer                                   :: l 
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      integer                                   :: rank 
      character(len=CST_BUFFLEN)                :: char1 
      
! INITIALISATION
      from = 'NLSAssembly'
      message = ''

      
! ACQUISITION DU RANG DU PROCESSUS ! debug
      call MPI_Comm_Rank(MPI_COMM_WORLD,rank,err)

! CALCUL DE LA DERIVEE
      if(NLS%unsteady) call TimeSchemeDiff
     &   (
     &   NLS%TSD, NLS%SOL, NLS%dSOLdt, NLS%SOLCj, err
     &   )
     
! REMISE A ZERO DE LA MATRICE GLOBALE
      call DZEROS(NLS%nbUnknown,NLS%RHS)

      if(NLS%buildMat) then
         call zerosMat(NLS%AMat)
         
         if(NLS%pkrylov)then
            call zerosMat(NLS%PMat)
         endif
      endif    
      
! APPEL A L'ASSEMBLAGE
      call Assembly
     &  (
     &  NLS%MP, NLS%time, NLS%SOL(1)%DP, NLS%dSOLdt, NLS%SOLCj, 
     &  NLS%pkrylov, NLS%diff, NLS%buildMat, NLS%PERM, NLS%AMat, 
     &  NLS%PMat, NLS%dSOL, NLS%RHS, err
     &  )

      err = OK()
      return
      end subroutine NLSAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolve(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLE(S)
      double precision                          :: ti
      double precision                          :: tf
      integer                                   :: MatDim
      character(len=8)                          :: cdum
      double precision                          :: ddum
      integer                                   :: idum
      double precision                          :: tdum
      
! IMPRESSION
      integer                                   :: rank
      integer                                   :: i

! VERIFICATION
      if(.not. NLS%INITIALIZED ) then
         err = FAILURE()
         call WriteErrMessage(err,'NLSSolve')
         return
      endif

! LANCEMENT DE LA SIMULATION
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      
      if(rank==0)then
         write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
         write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
         write(IOS_STDOUT,'(a)') 
     &   '|                        RESOLUTION                         |'
         write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
      endif
     
! INITIALISATION
!       write(IOS_STDOUT,'(a)') 
!      &   "  -Solution initiale"
      call NLSSolutionInitialize(NLS,err)

      if(NLS%Galerkin)then 
! REDUCTION DE LA LARGEUR DE BANDE
        if(NLS%reordering)then              
!          write(IOS_STDOUT,'(a)') 
!      &   "  -Reordonnement des indices"
! OPTION DE RENUMEROTATION A LA COMPILATION
#ifdef HSL_
          NLS%ALGO = 'SLOAN'
!          NLS%ALGO = 'RCM'
#else
          NLS%ALGO = 'METIS'
#endif

          cdum = 'DCRS'
          if(trim(NLS%ALGO) /= 'METIS') cdum = 'DCCS'
           
! ALLOCATION DES MATRICES TEMPORAIRES
          if(NLS%pkrylov) then
            MatDim = NLS%nbUnknown - NLS%ProjDim
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

            MatDim = NLS%nbUnknown
            if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
          else
            MatDim = NLS%nbUnknown
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
          endif
         
! IL FAUT MALHEUREUSEMENT ASSEMBLER 2 FOIS...         
          call NLSAssembly(NLS, err)         
     
! RENUMEROTATION
          call cpu_time(time=tdum)
          if(IOS_STATISTICS) call MPI_REDUCE
     &    (
     &    tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &    )
     
          call ReduceBandwidth(NLS%AMat, NLS%ALGO, NLS%PERM, err)
          if(err /= 0) then 
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolve')
            return
          endif
          
          call cpu_time(time=tdum)
          if(IOS_STATISTICS) call MPI_REDUCE
     &    (
     &    tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &    )
          if(IOS_STATISTICS .and. rank==0)then 
            call runtime('Reordonnement des indices', ti, tf)
          endif
          

! DESALLOCATION
          call delMat(NLS%AMat, err)
          call delMat(NLS%PMat, err)
        endif

        cdum = 'DCRS'
        if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
        if(NLS%pkrylov) then
          MatDim = NLS%nbUnknown - NLS%ProjDim
          if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

          MatDim = NLS%nbUnknown
          if(err==0) call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
        else
          MatDim = NLS%nbUnknown
          if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
        endif
      endif

! RESOLUTION
      if(NLS%timeStep == 0) then 
         call NLSWriteSolution(NLS, './sol/iter', err)

         NLS%timeStep = 1
         NLS%time     = getTime(NLS%TSD,err)
!       else
!          call NLSWriteSolution(NLS, './sol/iter_rst', err)
      endif

      if(NLS%unsteady) then
         call NLSSolveUnsteady(NLS, err)
         if(err /= OK()) return

      else
         if(rank==0) write(IOS_STDOUT,*)

         call cpu_time(time=tdum)
         if(IOS_STATISTICS) call MPI_REDUCE
     &   (
     &   tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, idum
     &   )
         call NLSNonLinearSolve(NLS, err)
         
         call cpu_time(time=tdum)
         if(IOS_STATISTICS) call MPI_REDUCE
     &   (
     &   tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, idum
     &   )
         if(IOS_STATISTICS .and. rank==0) 
     &   call runtime('Resolution  non-lineaire', ti, tf)

         if( err == CONVERGENCE .or. err == STATIONARY) then
            call NLSWriteSolution(NLS, './sol/iter', err)

         else
            call NLSWriteSolution(NLS, './sol/error', err)
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolve')
            return
         endif

         if(rank==0) write(IOS_STDOUT,*)
      endif 

      err = OK()
      return
      end subroutine NLSSolve;
!======================================================================!
!                                                                      !
!======================================================================!     
      integer function StatusOfConvergence
     &  (
     &   NLS, SNRMP, DSNRMP, DSNRMINF, ResNRMP, Res0NRMP, iterNb, 
     &   maxIter
     &  )
      implicit none
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      double precision, intent(in)              :: SNRMP
      double precision, intent(in)              :: DSNRMP
      double precision, intent(in)              :: DSNRMINF
      double precision, intent(in)              :: ResNRMP
      double precision, intent(in)              :: Res0NRMP
      integer, intent(in)                       :: iterNb
      integer, intent(in)                       :: maxIter

! FONCTIONS
      logical                                   :: ISNAN
      double precision                          :: ResTol
      double precision                          :: SolTol
      integer                                   :: rank
      integer                                   :: err
      
! EVALUATION DES TOLERENCES
      ResTol = NLS%ResTol
!       *(Res0NRMP + 1.0d0)
      SolTol = NLS%SolTol*(SNRMP  + 1.0d0)
      
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)

! VERIFICATION DE L'ETAT DE CONVERGENCE
      if (DSNRMP <= SolTol .and. ResNRMP <= ResTol .and. 
     &   iterNb <= maxIter)then
     
         if(rank==0)then
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,'(a)') 
     &   '               CONVERGENCE DES ITERATIONS :-)                '
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
         endif

         StatusOfConvergence = CONVERGENCE
         return
      endif 

      SolTol = DSNRMP
      if(SNRMP > 1.0d-12) SolTol = SolTol/SNRMP
      
      if( SolTol >= DIVTOL .or. ResNRMP >= DIVTOL .or.
     &    ISNAN(SolTol) .or. ISNAN(ResNRMP)) then
     
         if(rank==0)then 
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,'(a)') 
     &   '               DIVERGENCE DES ITERATIONS :-(                 '
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
         endif

         StatusOfConvergence = DIVERGENCE
         return
      endif 

      StatusOfConvergence = GOON
      return 
      end function StatusOfConvergence
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSNonLinearSolve(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: iterNb
      integer                                   :: SOC 
      integer                                   :: SOC1 
      integer                                   :: iterNbTot
      integer                                   :: maxNbIterTot

      double precision                          :: SNRMP
      double precision                          :: dSNRMP
      double precision                          :: dSNRMWRMS
      double precision                          :: dSNRMINF 
      double precision                          :: errRel
      double precision                          :: ResNRMP
      double precision                          :: Res0NRMP
      double precision                          :: resRel
      double precision                          :: ti
      double precision                          :: tf
      double precision                          :: tdum

      integer                                   :: m
      integer                                   :: RESTART
      integer                                   :: rank
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      integer                                   :: a
      character(len=CST_BUFFLEN)                :: name 
      double precision, parameter               :: P = 2.0d0
! FONCTION(S)
      double precision                          :: DNRM2
      external                                  :: DNRM2

! INITIALISATION
1000  format
     &  (
     &  'iter     ||duk||      ||duk||/||uk||  ||RHS||      ||duk||inf'
     &  )
1002  format
     &  (
     &  'iter     ||duk||      ||duk||/||uk||  ||RHS||      ||duk||WRMS'
     &  )
1001  format(i0,t8,e12.4,1x,e12.4,4x,e12.4,1x,e12.4)

      from    = 'NLSNonLinearSolve'
      message = ''

!======================================================================!
!                          INITIALISATION                              !
!======================================================================!
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err) 
      
      if(rank==0)then 
        write(IOS_STDOUT,'(a)') 'Initialisation'
        write(IOS_STDOUT,'(a)') '--------------'
      endif

      iterNb      = 0
      NLS%buildMat = .true.

      if(NLS%maxPicard > 0) then 
        NLS%diff = .false.
      else
        NLS%diff = .true.
      endif

      if(NLS%Galerkin)then
! ASSEMBLAGE INITIAL
        call DZEROS(NLS%nbDOF, NLS%dSOL)
        call cpu_time(time=tdum)
        if(IOS_STATISTICS) call MPI_REDUCE
     &   (
     &   tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &   )

        call NLSAssembly(NLS, err)
        if(err /= OK())then
          err = FAILURE()
          call WriteErrMessage(err, from, 'Assemblage')
          return
        endif
        
        call cpu_time(time=tdum)
        if(IOS_STATISTICS) call MPI_REDUCE
     &   (
     &   tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &   )
        if(IOS_STATISTICS .and. rank==0) 
     &  call runtime('Assemblage', ti, tf)
      endif

! COMMUNICATION  
      call MPI_DVECT_SYNCH
     &   (
     &   NLS%RHS, NLS%nbUnknown, NLS%SHARE_PART, NLS%NB_SHARE, 
     &   NLS%DSEND_BUF, NLS%DRECV_BUF, MPI_SUM, err 
     &   )
      
! INITIALISATION DES POIDS
      do a = 1, NLS%nbUnknown
        SNRMP = ABS(NLS%SOL(1)%DP(a))
        NLS%SOL(3)%DP(a) = NLS%dtRtol*(SNRMP) + NLS%dtAtol
        NLS%SOL(3)%DP(a) = 1.0d0/NLS%SOL(3)%DP(a)
      enddo      

! INITIALISATION DE LA RENUMEROTATION DES ELEMENTS 
      if(NLS%DG)then
        call DGElRenumInit
     &       (
     &        NLS%MD, NLS%ED, NLS%DGindElCheck, NLS%DGElCheck, 
     &        NLS%DGElRenum, err
     &       )
      endif

      if(NLS%Galerkin)then
! CALCUL DES ERREURS ABSOLUES ET RELATIVE INITIALES 
        dSNRMP   = 0.0d0
        dSNRMINF = 0.0d0
        dSNRMWRMS= 1.0d0
        SNRMP    = 0.0d0 
        ResNRMP  = MPI_DNRMP
     &              (
     &              NLS%nbUnknown,NLS%RHS,P,NLS%WEIGHT,NLS%SHARE_PART
     &              )

        if(NLS%DG)then
          ResNRMP       = (NLS%DGResNRMP**P+ResNRMP**P)**(1.0D0/P)
          NLS%DGResNRMP = 0.0d0        
          dSNRMP        = (NLS%DGdSNRMP**P+dSNRMP**P)**(1.0D0/P)
          NLS%DGdSNRMP  = 0.0d0
          if(dSNRMINF<NLS%DGdSNRMINF) dSNRMINF = NLS%DGdSNRMINF
          NLS%DGdSNRMINF = 0.0d0
          SNRMP         = (NLS%DGSOLNRMP**P+SNRMP**P)**(1.0d0/P)
          NLS%DGSOLNRMP = 0.0d0 
        endif

        Res0NRMP = ResNRMP
        SNRMP    = MPI_DNRMP
     &              (
     &              NLS%nbUnknown, NLS%SOL(1)%DP, P, NLS%WEIGHT, 
     &              NLS%SHARE_PART
     &              )

        resRel = ResNRMP
        if(Res0NRMP > 1.0d-12) resRel = resRel/Res0NRMP

        errRel = dSNRMP
        if(SNRMP > 1.0d-12) errRel = dSNRMP/SNRMP
         
        if(.not. NLS%WRMS)then  
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
          if(rank==0)then 
            write(IOS_STDOUT,1000)
            write(IOS_STDOUT,1001) 
     &         iterNb,dSNRMP,errRel,ResNRMP,dSNRMINF
          endif
         
          SOC1 = StatusOfConvergence 
     &      (
     &      NLS, SNRMP, dSNRMP, dSNRMINF, ResNRMP, Res0NRMP, iterNb, 
     &      NLS%maxPicard + NLS%maxNewton
     &      )
     
        else         
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
          if(rank==0)then
            write(IOS_STDOUT,1002)
            write(IOS_STDOUT,1001) 
     &       iterNb,dSNRMP,errRel,ResNRMP,dSNRMWRMS
          endif
           
          SOC1 = StatusOfConvergence   
     &      (
     &      NLS, 0.0d0, dSNRMWRMS, dSNRMINF, ResNRMP, Res0NRMP, iterNb, 
     &      NLS%maxPicard + NLS%maxNewton
     &      )
        endif

        if(SOC1 == CONVERGENCE)then   
          err = STATIONARY
          return
        elseif(SOC1 /= GOON) then
          err = DIVERGENCE
          return
        endif

        maxNbIterTot = NLS%maxPicard + NLS%maxNewton

      elseif(NLS%DG)then
         SOC1 = GOON 
         maxNbIterTot = 1
         NLS%ResTol = NLS%DGResTol 
         NLS%SolTol = NLS%DGSolTol
      endif

      iterNbTot = 0

      do while(SOC1 == GOON .and. iterNbTot < maxNbIterTot) 
!======================================================================!
!                          BOUCLE DE PICARD                            !
!======================================================================!
        if(NLS%Galerkin) then !NLS%maxPicard > 0 .and. 
          SOC = GOON 
          iterNb = 0
          if(rank==0)then 
            write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
         write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
         write(IOS_STDOUT,'(a)') 
     &   '|                    SOLVEUR ELLIPTIQUE                     |'
         write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,'(a)') 'Iterations de Picard'
            write(IOS_STDOUT,'(a)') '--------------------'
            if(.not. NLS%WRMS)then 
              write(IOS_STDOUT,1000)
            else
              write(IOS_STDOUT,1002)
            endif
          endif

         
          do while(SOC == GOON .and. iterNb < NLS%maxPicard)
! RESOLUTION DU SYSTEME GLOBAL
            call DZEROS(NLS%nbDOF, NLS%dSol)
            
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &         (
     &         tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &         )

            call MPI_LinSolve
     &         (
     &         NLS%AMat, NLS%dSOL, NLS%RHS, NLS%aTol, NLS%maxTol, 
     &         NLS%LPrecond, NLS%LPType, NLS%RPrecond, NLS%RPType, 
     &         NLS%Maxfil, NLS%solver, NLS%WEIGHT, NLS%SHARE_PART, 
     &         NLS%NB_SHARE, NLS%EXPAND, NLS%RESTRICT, err
     &         )

            if(err /= OK())then
              err = FAILURE()
              call WriteErrMessage(err, from, 'linsolve')
              return
            endif

            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &         (
     &         tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &         )
            if(IOS_STATISTICS .and. rank==0) 
     &           call runtime('Resolution lineaire', ti, tf)

! MISE-A-JOUR DE LA SOLUTION
            call NLSSolutionUpdate(NLS,err)
            

! A LA DERNIERE ITERATION PREPARE LA BOUCLE DE NEWTON SI NECESSAIRE
            if(iterNb == NLS%maxPicard-1 .and. NLS%maxNewton > 0)then 
              NLS%diff = .true.
            endif 

! ASSEMBLAGE
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &            (
     &         tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &            )
            call NLSAssembly(NLS, err)
            if(err /= OK())then
              err = FAILURE()
              call WriteErrMessage(err, from, 'Assemblage')
              return
            endif
               
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &            (
     &         tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &            )
            if(IOS_STATISTICS .and. rank==0) 
     &            call runtime('Assemblage', ti, tf)
               
! COMMUNICATION         
            call MPI_DVECT_SYNCH
     &            (
     &         NLS%RHS, NLS%nbUnknown, NLS%SHARE_PART, NLS%NB_SHARE, 
     &         NLS%DSEND_BUF, NLS%DRECV_BUF, MPI_SUM, err 
     &            )

! CALCUL DES ERREURS ABSOLUES ET RELATIVE          
            dSNRMP   = MPI_DNRMP
     &                    (
     &                    NLS%nbUnknown, NLS%dSOL, P, NLS%WEIGHT, 
     &                    NLS%SHARE_PART
     &                    )
            dSNRMINF = MPI_DNRMINF(NLS%nbUnknown, NLS%dSOL)
            dSNRMWRMS= MPI_WRMSNRM
     &                 (
     &                  NLS%nbUnknown,NLS%dSol,NLS%SOL(3)%DP, 
     &                  NLS%WEIGHT, NLS%SHARE_PART
     &                 )
            SNRMP    = MPI_DNRMP
     &                 (
     &                  NLS%nbUnknown, NLS%SOL(1)%DP, P, NLS%WEIGHT,
     &                  NLS%SHARE_PART
     &                 )
            ResNRMP  = MPI_DNRMP
     &                 (
     &                  NLS%nbUnknown, NLS%RHS, P, NLS%WEIGHT, 
     &                  NLS%SHARE_PART
     &                 )

            resRel = ResNRMP
            if(Res0NRMP > 1.0d-12) resRel = resRel/Res0NRMP
            errRel = dSNRMP
            if(SNRMP > 1.0d-12) errRel = dSNRMP/SNRMP
         
            iterNb = iterNb + 1
               
            if(.not. NLS%WRMS)then    
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
              if(rank==0)then
                write(IOS_STDOUT,1001) 
     &               iterNb,dSNRMP,errRel,ResNRMP,dSNRMINF
              endif
         
              SOC = StatusOfConvergence
     &            (
     &            NLS, SNRMP, dSNRMP, dSNRMINF, ResNRMP, Res0NRMP,  
     &            iterNb, NLS%maxPicard
     &            )
            else
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
              if(rank==0)then
                write(IOS_STDOUT,1001)
     &              iterNb,dSNRMP,errRel,ResNRMP,dSNRMWRMS
              endif
               
              SOC = StatusOfConvergence
     &            (
     &            NLS, 0.0d0, dSNRMWRMS, dSNRMINF, ResNRMP, Res0NRMP, 
     &            iterNb, NLS%maxPicard
     &            )
            endif 
          enddo
        endif
!======================================================================!
!                          BOUCLE DE NEWTON                            !
!======================================================================!
        if(NLS%maxNewton > 0 .and. SOC == GOON .and. NLS%Galerkin) then 
          iterNb     = 0
          NLS%diff    = .true.
          NLS%buildMat= .true.

          if(rank==0)then
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,'(a)') '  Iterations de Newton'
            write(IOS_STDOUT,'(a)') '  --------------------'
            if(.not. NLS%WRMS)then 
               write(IOS_STDOUT,1000)
            else
               write(IOS_STDOUT,1002)
            endif
          endif

          do while(SOC == GOON .and. iterNb < NLS%maxNewton)

! RESOLUTION DU SYSTEME GLOBAL
            call DZEROS(NLS%nbDOF, NLS%dSol)
            
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &         (
     &         tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &         )

            call MPI_LinSolve
     &      (
     &      NLS%AMat, NLS%dSOL, NLS%RHS, NLS%aTol, NLS%maxTol, 
     &      NLS%LPrecond, NLS%LPType, NLS%RPrecond, NLS%RPType, 
     &      NLS%Maxfil, NLS%solver, NLS%WEIGHT, NLS%SHARE_PART, 
     &      NLS%NB_SHARE, NLS%EXPAND, NLS%RESTRICT, err
     &      )
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, from, 'linsolve')
               return
            endif
            
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &         (
     &         tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &         )

            if(IOS_STATISTICS .and. rank==0) 
     &      call runtime('Resolution lineaire', ti, tf)

! MISE-A-JOUR DE LA SOLUTION
            call NLSSolutionUpdate(NLS,err)

! ASSEMBLAGE DU SYSTEME GLOBALE POUR UK
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &        (
     &        tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &        )
     
            call NLSAssembly(NLS, err)
            if(err /= OK())then
              err = FAILURE()
              call WriteErrMessage(err, from, 'Assemblage')
              return
            endif
            
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &        (
     &        tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &        )
            if(IOS_STATISTICS .and. rank==0) 
     &        call runtime('Assemblage', ti, tf)
            
! COMMUNICATION  
            call MPI_DVECT_SYNCH
     &        (
     &        NLS%RHS, NLS%nbUnknown, NLS%SHARE_PART, NLS%NB_SHARE, 
     &        NLS%DSEND_BUF, NLS%DRECV_BUF, MPI_SUM, err 
     &        )

! CALCUL DES ERREURS ABSOLUES ET RELATIVE
            dSNRMP   = MPI_DNRMP
     &                 (
     &                 NLS%nbUnknown, NLS%dSOL, P, NLS%WEIGHT, 
     &                 NLS%SHARE_PART
     &                 )
            dSNRMINF = MPI_DNRMINF(NLS%nbUnknown, NLS%dSOL)
            dSNRMWRMS= MPI_WRMSNRM
     &                 (
     &                 NLS%nbUnknown,NLS%dSol,NLS%SOL(3)%DP, 
     &                 NLS%WEIGHT, NLS%SHARE_PART
     &                 )
            SNRMP    = MPI_DNRMP
     &                 (
     &                 NLS%nbUnknown, NLS%SOL(1)%DP, P, NLS%WEIGHT,
     &                 NLS%SHARE_PART
     &                 )
            ResNRMP  = MPI_DNRMP
     &                 (
     &                 NLS%nbUnknown, NLS%RHS, P, NLS%WEIGHT, 
     &                 NLS%SHARE_PART
     &                 )

            resRel = ResNRMP

            if(Res0NRMP > 1.0d-12) resRel = resRel/Res0NRMP

            errRel = dSNRMP
            if(SNRMP > 1.0d-12) errRel = dSNRMP/SNRMP
            
            iterNb = iterNb + 1
               
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
            if(.not. NLS%WRMS)then
              if(rank==0)then
                write(IOS_STDOUT,1001) 
     &            iterNb,dSNRMP,errRel,ResNRMP,dSNRMINF
              endif
         
              SOC = StatusOfConvergence
     &           (
     &         NLS, SNRMP, dSNRMP, dSNRMINF, ResNRMP, Res0NRMP, iterNb, 
     &         NLS%maxNewton
     &            )            
            else
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
              if(rank==0)then
                write(IOS_STDOUT,1001)
     &            iterNb,dSNRMP,errRel,ResNRMP,dSNRMWRMS
              endif
               
              SOC = StatusOfConvergence
     &          (
     &          NLS, 0.0d0, dSNRMWRMS, dSNRMINF, ResNRMP, Res0NRMP, 
     &          iterNb, NLS%maxNewton
     &          )
            endif   
          enddo
        endif

! SOLVEUR DG
        if(NLS%DG)then
          call DGSOLVER
     &           (
     &           NLS, NLS%SOL(1)%DP, NLS%dSOL, NLS%dSOLdt, NLS%SOLcj, 
     &           NLS%nbElement, NLS%time, NLS%diff, NLS%DGResNRMP,  
     &           NLS%DGdSNRMP, NLS%DGdSNRMINF, NLS%DGSOLNRMP, P, SOC, 
     &           err
     &           )

          if(err /= OK())then
            err = FAILURE()
            call WriteErrMessage(err, from, 'DG solveur')
            return
          endif

! VERIFICATION DE L'ETAT DE CONVERGENCE
          if(SOC /= GOON .and. SOC /= CONVERGENCE) then
            err = DIVERGENCE
            return
          endif
        endif

! ICI SOC1
! CALCUL DES ERREURS ABSOLUES ET RELATIVE
        dSNRMP   = 0.0d0 
        dSNRMINF = 0.0d0
        dSNRMWRMS= 0.0d0 
        SNRMP    = 0.0d0 
        ResNRMP  = 0.0d0 
        if(NLS%Galerkin)then 
! ASSEMBLAGE POUR S'ASSURER DE LA CONVERGENCE DE LA NORME DU RESIDU
         call cpu_time(time=tdum)
         if(IOS_STATISTICS) call MPI_REDUCE
     &   (
     &   tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &   )
        
         call NLSAssembly(NLS, err)
         if(err /= OK())then
           err = FAILURE()
           call WriteErrMessage(err, from, 'Assemblage')
           return
         endif
        
         call cpu_time(time=tdum)
         if(IOS_STATISTICS) call MPI_REDUCE
     &   (
     &   tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &   )
         if(IOS_STATISTICS .and. rank==0) 
     &   call runtime('Assemblage', ti, tf)
       
      
! COMMUNICATION  
         call MPI_DVECT_SYNCH
     &   (
     &   NLS%RHS, NLS%nbUnknown, NLS%SHARE_PART, NLS%NB_SHARE, 
     &   NLS%DSEND_BUF, NLS%DRECV_BUF, MPI_SUM, err 
     &   )
         dSNRMP   = MPI_DNRMP
     &                 (
     &                 NLS%nbUnknown, NLS%dSOL, P, NLS%WEIGHT, 
     &                 NLS%SHARE_PART
     &                 )
         dSNRMINF = MPI_DNRMINF(NLS%nbUnknown, NLS%dSOL)
         dSNRMWRMS= MPI_WRMSNRM
     &                 (
     &                 NLS%nbUnknown,NLS%dSol,NLS%SOL(3)%DP, 
     &                 NLS%WEIGHT, NLS%SHARE_PART
     &                 )
         SNRMP    = MPI_DNRMP
     &                 (
     &                 NLS%nbUnknown, NLS%SOL(1)%DP, P, NLS%WEIGHT,
     &                 NLS%SHARE_PART
     &                 )
         ResNRMP  = MPI_DNRMP
     &                 (
     &                 NLS%nbUnknown, NLS%RHS, P, NLS%WEIGHT, 
     &                 NLS%SHARE_PART
     &                 )
        endif
        if(NLS%DG)then
          ResNRMP = (NLS%DGResNRMP**P+ResNRMP**P)**(1.0D0/P)
          dSNRMP  = (NLS%DGdSNRMP**P+dSNRMP**P)**(1.0D0/P)
          SNRMP   = (NLS%DGSOLNRMP**P+SNRMP**P)**(1.0d0/P)
               
          if(dSNRMINF<NLS%DGdSNRMINF) dSNRMINF = NLS%DGdSNRMINF
          NLS%DGResNRMP   = 0.0d0
          NLS%DGdSNRMP    = 0.0d0
          NLS%DGdSNRMINF  = 0.0d0
        endif

        resRel = ResNRMP

        if(Res0NRMP > 1.0d-12) resRel = resRel/Res0NRMP

        errRel = dSNRMP
        if(SNRMP > 1.0d-12) errRel = dSNRMP/SNRMP

        iterNbTot = iterNbTot + 1
               
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
        if(.not. NLS%WRMS)then
          if(rank==0)then
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,'(a)') 
     &   '                          SOLVEUR'
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,1001) 
     &            iterNbTot,dSNRMP,errRel,ResNRMP,dSNRMINF
          endif
         
          SOC1 = StatusOfConvergence
     &         (
     &         NLS, SNRMP, dSNRMP, dSNRMINF, ResNRMP, Res0NRMP,  
     &         iterNbTot, maxNbIterTot
     &         )            
        else
! ECRITURE DES ERREURS ABSOLUES INITIALES ET DE L'ERREUR RELATIVE
          if(rank==0)then
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,'(a)') 
     &   '                          SOLVEUR'
            write(IOS_STDOUT,'(a)')
     &   '============================================================='
            write(IOS_STDOUT,*)
            write(IOS_STDOUT,1001)
     &            iterNbTot,dSNRMP,errRel,ResNRMP,dSNRMWRMS
          endif
               
          SOC1 = StatusOfConvergence
     &         (
     &         NLS, 0.0d0, dSNRMWRMS, dSNRMINF, ResNRMP, Res0NRMP,  
     &         iterNbTot, maxNbIterTot 
     &         ) 
        endif

! VERIFICATION DE L'ETAT DE CONVERGENCE
        if(SOC1 == CONVERGENCE)then
          err = CONVERGENCE
          return
        elseif(SOC1 /= GOON) then
          err = DIVERGENCE
          return
        endif
      enddo
      if(rank==0)then
         write(IOS_STDOUT,'(a)')
     &   '============================================================='
         write(IOS_STDOUT,'(a)') 
     &   "               MAXIMUM D'ITERATIONS ATTEINT :-O              "
         write(IOS_STDOUT,'(a)')
     &   '============================================================='
      endif

      err = DIVERGENCE
      return
      end subroutine NLSNonLinearSolve
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolveUnsteady(NLS, err)
      implicit none 
! ARGUMENT(S)
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err

! VARIABLES
      double precision                          :: ti, tf
      double precision                          :: dt
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
      DOUBLE PRECISION, DIMENSION(6)            :: XI,YI,W
      INTEGER                                   :: I, J, N
      double precision                          :: en
      double precision                          :: yn
      double precision                          :: time
      double precision                          :: ddum
      logical                                   :: restart
      logical                                   :: NewtonFailure 
      integer                                   :: rank
      integer                                   :: idum
      double precision                          :: tdum

      from = 'NLSNLSSolveUnsteady'
      message = ''
      
! INITIALISATION
      if(.not. NLS%RESTART) call NLSTimeStepInitialize(NLS, err)
      time = getTime(NLS%TSD, err)
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)

! BOUCLE TRANSITOIRE
      do while (err == OK() .and. 
     &          NLS%timeStep <= NLS%maxTimeStep .and. 
     &          time <=  NLS%EndTime + 1.0d-4*getTimeStep(NLS%TSD, err))
         if(.not. NLS%RESTART)then

            if(rank==0)then
               write(IOS_STDOUT,*)
               write(IOS_STDOUT,*)
               write(IOS_STDOUT,'(a)')
     &   '============================================================='
               write(IOS_STDOUT,'(a,i0)')
     &      'PAS DE TEMPS :  ', NLS%timeStep
               write(IOS_STDOUT,'(a,e11.4)')
     &      'TEMPS        : ', time
               write(IOS_STDOUT,'(a)') 
     &   '============================================================='
            endif
! RESOLUTION 
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, idum
     &      )
     
            call NLSNonLinearSolve(NLS, err)
            
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, idum
     &      )
            if(IOS_STATISTICS .and. rank==0) 
     &      call runtime('Resolution  non-lineaire', ti, tf)      
     
         else
            err = CONVERGENCE
         endif
         
         if(err == CONVERGENCE) then
! TEMPORAIRE 
            NewtonFailure = .false.
            
! CALCUL DU DEPLACEMENT DE F
            if(.not. NLS%RESTART)then
! ECRITURE DE LA SOLUTION
               call NLSWriteSolution(NLS, './sol/iter', err)

! APPEL DE LA MISE A JOUR 
               call NLSTimeStepUpdate(NLS, restart, NewtonFailure, err)               
            else
               NLS%RESTART = .false.
               restart     = .false.
            endif

! COPIE OU REINITIALISATION DE LA SOLUTION
            if(.not. restart)then 
               NLS%timeStep = NLS%timeStep + 1
               time         = getTime(NLS%TSD, err)
               call DCOPY(NLS%nbDOF,NLS%SOL(1)%DP,1,NLS%SOL(2)%DP,1)
            else
               call DCOPY(NLS%nbDOF,NLS%SOL(2)%DP,1,NLS%SOL(1)%DP,1)
            end if

            err = OK()

! SI ON A ATTEINT L'ETAT STATIONNAIRE
         elseif(err == STATIONARY)then
            if(NLS%timeStep > 1 .and. rank==0)then 
               write(IOS_STDOUT,'(a)')
     &         "Etat stationnaire atteint, fin des iterations."
            endif

            call NLSWriteSolution(NLS, './sol/iter', err)
            err = OK()
            return
            
         elseif(NLS%WithRestart)then 
! APPEL DE LA MISE A JOUR 
            NewtonFailure = .true.
            call NLSTimeStepUpdate(NLS, restart, NewtonFailure, err)

! REINITIALISATION DE LA SOLUTION 
            call DCOPY(NLS%nbDOF,NLS%SOL(2)%DP,1,NLS%SOL(1)%DP,1)
         else
! ECRITURE DE LA SOLUTION ERRONEE
            call NLSWriteSolution(NLS, './sol/error', err)
            
            err = FAILURE()
            call WriteErrMessage(err,'NLSSolveUnsteady')
            return
         endif 
      enddo

      return
      end subroutine NLSSolveUnsteady
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolutionInitialize(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: i
      double precision                          :: dt
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSSolutionInitialize'
      message = ''
      
! AIGUILLAGE 
      dt = getTimeStep(NLS%TSD,err)
      
      call SolutionInitialize
     &  (
     &  NLS%MP, NLS%maxTimeStep, NLS%timeStep, NLS%t, dt, NLS%SOL, 
     &  NLS%RESTART, err
     &  )
     
      if(NLS%RESTART)then 
        call setTimeStep(NLS%TSD, dt, err)
      endif 

      if(NLS%RESTART) call forceTimeSchemeOrder(NLS%TSD, err)
      
      call TimeSchemeSetup(NLS%TSD,NLS%SOL,NLS%t,err)

      NLS%time = getTime(NLS%TSD,err)
               
      err = OK()
      return
      end subroutine NLSSolutionInitialize     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSSolutionUpdate(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSSolutionUpdate'
      message = ''
      
! AJOUT DE LA CORRECTION 
      call DAPERMXPY(NLS%nbUnknown,1.d0,NLS%PERM,NLS%dSOL,NLS%SOL(1)%DP)
      
      call SolutionUpdate(NLS%MP, NLS%SOL(1)%DP, err)
         
      err = OK()
      return
      end subroutine NLSSolutionUpdate      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSTimeStepInitialize(NLS,err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSTimeStepInitialize'
      message = ''
         
      call TimeStepInitialize
     &   (
     &   NLS%MP, NLS%SOL, NLS%dSOLdt, NLS%SOLCj, err
     &   )
      if(err /= 0) return

         
      err = OK()
      return
      end subroutine NLSTimeStepInitialize       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NLSTimeStepUpdate(NLS,restart,NewtonFailure, err)
      implicit none
! ARGUMENTS
      type(NLSData), intent(inout)              :: NLS
      logical, intent(out)                      :: restart
      logical, intent(in)                       :: NewtonFailure
      integer, intent(out)                      :: err 

! VARIABLES
      character(len=8)                          :: cdum
      integer                                   :: MatDim  
      logical                                   :: reallocMat
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'NLSTimeStepUpdate'
      message = ''

! MISES A JOUR DES SOLUTIONS
! INITIALISATION DE SOL 
      call TimeSchemeUpdate
     &   (
     &   NLS%TSD, NLS%SOL(1)%DP, NLS%time, restart, NewtonFailure, 
     &   NLS%WEIGHT, NLS%SHARE_PART, err
     &   )
      if(restart)then 
         err = OK()
         return
      endif
      
      NLS%time = getTime(NLS%TSD,err)
          

      call TimeStepUpdate
     &   (
     &   NLS%MP, NLS%time, NLS%SOL, NLS%dSOLdt, reallocMat, err
     &   )

! REALLOCATION DES MATRICES SI NECESSAIRES
      if(reallocMat)then 
         cdum = 'DCRS'
         if(trim(NLS%solver)=='UMF') cdum = 'DCCS'
         if(NLS%pkrylov) then
            call delMat(NLS%AMat,err)
         
            MatDim = NLS%nbUnknown - NLS%ProjDim
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)

            MatDim = NLS%nbUnknown
            if(NLS%pkrylov)then
               call delMat(NLS%PMat,err)
               if(err==0) 
     &         call newMat(NLS%PMat,MatDim,MatDim,1,cdum,err)
            endif

         else
            MatDim = NLS%nbUnknown
            call delMat(NLS%AMat,err)
            if(err==0) call newMat(NLS%AMat,MatDim,MatDim,1,cdum,err)
         endif        
      endif 
      if(err /= 0) return

         
      err = OK()
      return
      end subroutine NLSTimeStepUpdate         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine NLSWriteSolution(NLS, filename, err)
      implicit none 
! ARGUMENTS
      type(NLSData)                             :: NLS
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from    = 'NLSWriteSolution'
      message = ''

!     DEBUG
!       call computeError(NLS%MP, NLS%DSEND_BUF, NLS%DRECV_BUF, 
!      &               NLS%SOL(1)%DP, err)

      call WriteSolution
     &   (
     &   NLS%MP, trim(filename), NLS%maxTimeStep, NLS%timeStep, 
     &   NLS%time, NLS%SOL(1)%DP, err
     &   )
      if(err /= 0) return
         
      err = OK()
      return 
      end subroutine NLSWriteSolution
!======================================================================!
! MEING : A MODIFIER POUR LE //                                        !
!======================================================================!
      subroutine DGSOLVER
     &           (
     &           NLS, SOL, dSOL, dSOLdt, SOLcj, nbElement, time, diff, 
     &           ResNRMP, dSOLNRMP, dSOLNRMINF, SOLNRMP, P, SOC, err
     &           )
      implicit none 
! ARGUMENTS
      type(NLSData) , intent(inout)                   :: NLS
      double precision, dimension(:), intent(inout)   :: SOL
      double precision, dimension(:), intent(inout)   :: dSOL
      double precision, dimension(:), intent(inout)   :: dSOLdt
      double precision, intent(inout)                 :: SOLcj 
      integer, intent(in)                             :: nbElement
      double precision, intent(in)                    :: time
      logical, intent(in)                             :: diff
      double precision, intent(inout)                 :: ResNRMP
      double precision, intent(inout)                 :: dSolNRMP
      double precision, intent(inout)                 :: dSolNRMINF
      double precision, intent(inout)                 :: SOLNRMP
      double precision, intent(in)                    :: P
      integer, intent(inout)                          :: SOC  
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: k
      integer                                   :: e
      integer                                   :: iterNb
      integer                                   :: rank 
      integer                                   :: nbProc 
!       double precision                          :: SOLNRMP   
      double precision                          :: errRel   
      character(len=5)                          :: var
      character(len=CST_BUFFLEN)                :: from
      integer                                   :: nbDOF
      double precision, parameter               :: tol = 1.0d-8
      integer, parameter                        :: nbIterRef = 10
      integer                                   :: MATDIM
      integer                                   :: idum
      integer, dimension(4)                     :: RENUM
      logical                                   :: GOON
      logical                                   :: message

! FORMAT D'AFFICHAGE
1000  format
     &  (
     &  'iter     ||duk||      ||duk||/||uk||  ||RHS||      ||duk||inf'
     &  )
1001  format(2x,'GD',1x,i0,t8,e12.4,1x,e12.4,4x,e12.4,1x,e12.4)     
      
      message = .true. 

! ACQUISITION DU RANG DU PROCESSUS ET DU NOMBRE DE PROCESSEUR 
      call MPI_Comm_Rank(MPI_COMM_WORLD, rank, err)
      call MPI_COMM_SIZE(MPI_COMM_WORLD, nbProc, err)

! INITIALISATION
      from = 'NSEDGSOLVER'   
      if(rank==0)then
        write(IOS_STDOUT,*)
         write(IOS_STDOUT,'(a)')
     &   ' ___________________________________________________________ '
         write(IOS_STDOUT,'(a)') 
     &   '|                                                           |'
         write(IOS_STDOUT,'(a)') 
     &   '|                        DG SOLVEUR                         |'
         write(IOS_STDOUT,'(a)')
     &   '|___________________________________________________________|'
        write(IOS_STDOUT,*)
        write(IOS_STDOUT,1000)
      endif

! RESOLUTION DE DG SUR LES ELEMENTS
      iterNb     = 0
      dSOLNRMP   = 1.0d0
      dSOLNRMINF = 1.0d0
      SOLNRMP    = 1.0d0
      ResNRMP    = 1.0d0
      errRel     = 1.0d0
      GOON       = .true.

      do while
     &             (
     &             GOON
     &             .and. iterNb < NLS%DGMaxIter 
     &             ) 
                  dSOLNRMP   = 0.0d0
                  dSOLNRMINF = 0.0d0
                  SOLNRMP    = 0.0d0
                  ResNRMP  = 0.0d0

! MIS-A-JOUR DE LA DERIVEE EN TEMPS
         if(NLS%unsteady) call TimeSchemeDiff
     &                  (
     &                  NLS%TSD, NLS%SOL, dSOLdt, SOLcj, err
     &                  )

! COMMUNICATION DES DDLS COMMUNS 
         call DG_FILL_COMM_DDL
     &        (
     &         NLS%MD, NLS%DSEND_BUF, NLS%DRECV_BUF, NLS%DGShareDDL, 
     &         SOL, err
     &        )

         call DG_INIT_COMPUTE_AC_LOSSES(NLS%MP, err)

         do k = 1, nbElement

! VERIFICATION RENUMEROTATION
            call DGElRenumCheck
     &           (
     &               k, nbElement, NLS%DGindElCheck,  
     &               NLS%DGElCheck, NLS%DGElRenum, err
     &            )
            e = NLS%DGElRenum(k)

! ASSEMBLAGE ET RESOLUTION DES SYSTEMES ELEMENTAIRES 
            call DGElSolveur
     &           (
     &            NLS%MP, e, time, SOL, dSOLdt,  
     &            SOLCj, RENUM, ResNRMP, dSOLNRMP, SOLNRMP, dSOLNRMINF, 
     &            P, NLS%DGShareDDL, err
     &           ) 

! REMPLISSAGE DE LA RENUMEROTATION
            do i = 1, 4
               if(RENUM(i) /= 0)then
                  call DGElRenumFill
     &                 (
     &                   NLS%MD, RENUM(i), NLS%DGindElCheck, 
     &                   NLS%DGElCheck, NLS%DGElRenum, err
     &                  )
               endif
            enddo
         enddo

! MIS-A-JOUR DES NORMES
          iterNb = iterNb + 1
          if(SOLNRMP==0.0d0) SOLNRMP = 1.0d0

! COMMUNICATION DES NORMES
          idum = nbProc + 1 
! LE RESIDU 
          call DZEROS(idum, NLS%DSEND_BUF) 
          ResNRMP = ResNRMP**P 
          NLS%DSEND_BUF(rank+1) = ResNRMP 

          call MPI_ALLREDUCE
     &         (
     &          NLS%DSEND_BUF, NLS%DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
          ResNRMP = 0.0d0 
          do i = 1, idum 
            ResNRMP = ResNRMP + NLS%DRECV_BUF(i)
          enddo 
          ResNRMP = ResNRMP**(1/P)

! LA CORRECTION 
! NORME P
          call DZEROS(idum, NLS%DSEND_BUF) 
          dSolNRMP = dSolNRMP**P 
          NLS%DSEND_BUF(rank+1) = dSolNRMP 
          call MPI_ALLREDUCE
     &         (
     &          NLS%DSEND_BUF, NLS%DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
          dSolNRMP = 0.0d0 
          do i = 1, idum 
            dSolNRMP = dSolNRMP + NLS%DRECV_BUF(i)
          enddo 
          dSolNRMP = dSolNRMP**(1/P)
! NORME INFINI
          call DZEROS(idum, NLS%DSEND_BUF)  
          NLS%DSEND_BUF(rank+1) = dSOLNRMINF 
          call MPI_ALLREDUCE
     &         (
     &          NLS%DSEND_BUF, NLS%DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
          dSOLNRMINF = 0.0d0 
          do i = 1, idum 
            if(dSOLNRMINF>NLS%DRECV_BUF(i)) dSOLNRMINF=NLS%DRECV_BUF(i)
          enddo 

! LA SOLUTION 
          call DZEROS(idum, NLS%DSEND_BUF) 
          SOLNRMP = SOLNRMP**P 
          NLS%DSEND_BUF(rank+1) = SOLNRMP 
          call MPI_ALLREDUCE
     &         (
     &          NLS%DSEND_BUF, NLS%DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
          SOLNRMP = 0.0d0 
          do i = 1, idum 
            SOLNRMP = SOLNRMP + NLS%DRECV_BUF(i)
          enddo 
          SOLNRMP = SOLNRMP**(1/P)

          errRel = dSOLNRMP/SOLNRMP
        
          if(dSOLNRMP < NLS%DGSolTol*(SOLNRMP  + 1.0d0) 
     &                             .and. ResNRMP < NLS%DGResTol)then
            GOON = .false.
          endif

! AFFICHAGE
         if(rank==0) write(IOS_STDOUT,1001) 
     &              iterNb, dSOLNRMP, errRel, ResNRMP, dSOLNRMINF

      enddo

      call DGElRenumReSet
     &     (
     &      NLS%DGindElCheck, NLS%DGElCheck, NLS%DGElRenum, err
     &     )

      if(message .and. rank == 0)then
        write(IOS_STDOUT,'(a)') '     DG SOLVER DONE'
        write(IOS_STDOUT,'(a)') '-------------------------'
        write(IOS_STDOUT,'(a)') '-------------------------'
        write(IOS_STDOUT,1000)      
        write(IOS_STDOUT,1001) 
     &              iterNb, dSOLNRMP, errRel, ResNRMP,dSOLNRMINF
        write(IOS_STDOUT,*)
        write(IOS_STDOUT,*)
        write(IOS_STDOUT,'(a)') '-------------------------'
      endif

      SOC = StatusOfConvergence
     &         (
     &         NLS, SOLNRMP, dSOLNRMP, dSOLNRMINF, ResNRMP, 0.0d0,  
     &         iterNb, NLS%DGMaxIter
     &         ) 
      
      err = OK()
      return
      end subroutine DGSOLVER     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine DGElRenumInit
     &           (
     &            MD, ED, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)             :: MD
      type(ElementData), intent(inout)          :: ED
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(:),pointer             :: inflowTag
      integer                                   :: nbInflowTag
      integer, dimension(:,:),pointer           :: TagFace
      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: nbElement
      integer                                   :: numEl
      integer                                   :: nbElFace

! ACQUISITION DES INFORMATIONS NECESSAIRES
      call getMeshTagFace(MD, TagFace, err)
      nbElement = getMeshNbElement(MD, err)
      nbElFace = getElNbFace(ED, err)

! ACQUISITION DES TAGS DE INFLOW
      nbInflowTag = getnbInflowTag(err)

      allocate(inflowTag(nbInflowTag+1), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DGElRenumInit')
         return
      endif
      call getInflowTag(inflowTag, nbInflowTag, err)
! INITIALISATION 
      call IZEROS(nbElement,DGelRenum)
! ON TROUVE LES ELEMENTS QUI ONT LE TAG INFLOW 
      k = 1
      do e = 1, nbElement
         DGElCheck(e) = .false.
         do j = 1, nbElFace
            do i = 1, nbInflowTag
              if(
     &          (TagFace(e,j) == inflowTag(i)).and.(.not. DGElCheck(e))
     &          )then 
                DGelRenum(k) = e
                DGElCheck(e) = .true.
                k = k+1
              endif
            enddo  
         enddo
      enddo

      DGindElCheck(1) = k -1
      DGindElCheck(2) = 0

      if(associated(inflowTag)) deallocate(inflowTag)
      nullify(inflowTag)
      nullify(TagFace)

      err = OK()
      return
      end subroutine DGElRenumInit
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGElRenumFill
     &           (
     &            MD, Element, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: Element
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: k
      integer                                   :: nbElement

      nbElement = getMeshNbElement(MD, err)

      k         = DGindElCheck(2)

      if(.not. DGElCheck(Element))then

        DGindElCheck(2) = DGindElCheck(2) + 1
        DGElCheck(Element)    = .true.
        k             = DGindElCheck(2) + DGindElCheck(1)
        DGElRenum(k)  = Element
      endif


      if(k>nbElement)then
         write(IOS_STDOUT,'(i0)') k
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err, 'DGElRenumFill')
         return
      endif


      err = OK()
      return
      end subroutine DGElRenumFill
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGElRenumCheck
     &           (
     &            i, nbElement, DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      integer, intent(in)                       :: i
      integer, intent(in)                       :: nbElement
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: j
      integer                                   :: k


! VERIFICATION QU'IL Y A BEL ET BIEN UN ELEMENT QUI RECOIT DU INFLOW.
! SI IL N Y EN A PAS (EX. ZONE DE RECIRCULATION), ON REPERE LES 
! ELEMENTS NON PARCOURUS ET ON LES AJOUTE A LA LISTE.
      if(DGElRenum(i)==0)then
        j = i
        k = 1
        do 
          if(.not. DGElCheck(k))then
            DGElRenum(j) = k
            DGElCheck(k) = .true.
            DGindElCheck(2) = DGindElCheck(2) + 1
            j = j + 1
          endif

          k = k + 1
          if( (DGindElCheck(2)+DGindElCheck(1)) == nbElement)then
           EXIT
          endif
          if(k > nbElement)then
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err, 'DGElRenumCheck')
            return
          endif
        enddo
      endif

      err = OK()
      return
      end subroutine DGElRenumCheck
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGElRenumReSet
     &           (
     &            DGindElCheck, DGElCheck, DGElRenum, err
     &           )
      implicit none 
! ARGUMENTS
      integer, dimension(:), intent(inout)      :: DGindElCheck
      logical, dimension(:), intent(inout)      :: DGElCheck
      integer, dimension(:), intent(inout)      :: DGElRenum
      integer, intent(out)                      :: err 

! VARIABLES
      integer                                   :: j
      integer                                   :: k
      integer                                   :: nbElement


! ON REINITIALISE LES TABLES SANS TOUCHER AU INFLOW TAG DU DEPART 
      nbElement = DGindElCheck(1) + DGindElCheck(2)
      DGindElCheck(2) = 0 
      do k = 1, nbElement
        j = DGElRenum(k) 
        if(k<=DGindElCheck(1))then
          DGElCheck(j) = .true.
        else
          DGElCheck(j) = .false.
          DGElRenum(k) = 0
        endif
      enddo

      err = OK()
      return
      end subroutine DGElRenumReSet
!======================================================================!
!                                                                      !
!======================================================================!  
      end module NonLinSolverMod   
     