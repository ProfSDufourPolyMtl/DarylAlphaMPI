      module GlobalEquationsMod
      ! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use ErrorMod
      use IOStreamMod
      use BlasAddonsMod
      use ElementMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use MatrixMod
      use MeshMod
      use QuadratureMod
      use TimeSchemeMod
      use TransformMod
      use UserDefineMod
      use ServiceFunctionMod
      use FluidDynResiduMod
      use HeatResiduMod
      use LocalEquationsMod
      use MultiphaseMod
      use PhysicsMod
      use TransportResiduMod
      use TurbulenceMod
      use ViscoelMod
      use DerivativeRecoveryMod
      use TypeExtensionMod
      use ViscoelResiduMod
      use MPI_LinearSolverMod
      use MPI
      
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
! CONSTANTE CONTENANT LE NOMBRE MAXIMAL DE DEGRE DE LIBERTE LOCAL.
      integer, parameter, private                      :: TRLEVEL   = 2
      integer, parameter, private                      :: MAXOPTVAR = 25
      character(len=16),dimension(25),private,parameter:: OptVarName=
     & (/'NS_MU           ',
     &   'NS_NU_T         ',
     &   'NS_RHO          ',
     &   'GAMMA_U_12      ',
     &   'GAMMA_U_13      ',
     &   'GAMMA_U_23      ',
     &   'CURL_U_1        ',
     &   'CURL_U_2        ',
     &   'CURL_U_3        ',
     &   'DIV_U           ',
     &   'HT_CV           ',
     &   'HT_CK           ',
     &   'HT_A_T          ',
     &   'CURVATURE       ',
     &   'CAP_FORCE_1     ',
     &   'CAP_FORCE_2     ',
     &   'CAP_FORCE_3     ',
     &   'EM_MU           ',
     &   'EM_RHO          ',
     &   'CURL_H_1        ',
     &   'CURL_H_2        ',
     &   'CURL_H_3        ',
     &   'DIV_H           ',
     &   'ETA             ',
     &   'LAMBDA          '/) 
!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!      
      type, private :: SharedData
! COMMUTATEUR D'EQUATION 
      logical                                   :: Stokes       =.false.
      logical                                   :: Transport    =.false.
      logical                                   :: Heat         =.false.
      logical                                   :: Maxwell      =.false. 
      logical                                   :: Unsteady     =.false.
      logical                                   :: Turbulence   =.false.
      logical                                   :: Viscoel      =.false.
      logical                                   :: Darcy        =.false.
      
! POUR LE MULTIPHASE
      integer                                   :: nbFluid      = 0
      
! ELEMENT DE REFERENCE
      type(ElementData), pointer                :: ED           =>NULL()

! MAILLLAGE 
      type(MeshData), pointer                   :: MD           =>NULL()

! PROPRIETES PHYSIQUES
      type(PhysicsData), pointer                :: PD           =>NULL()
      
! LA TURBULENCE
      type(TurbulenceData), pointer             :: TD           =>NULL()
      
! LA VISCOELASTICITE
      type(ViscoelData), pointer                :: VD           =>NULL()

! QUADRATURE
      type(QuadratureData), pointer             :: QD           =>NULL()

! TEMPS
      type(TimeSchemeData), pointer             :: TSD          =>NULL() 
       
! SYSTEME LOCAL
      double precision,dimension(:,:),pointer   :: elMat        =>NULL()
      double precision, dimension(:), pointer   :: elRHS        =>NULL()
      integer, dimension(:), pointer            :: elNumbr      =>NULL()
      double precision,dimension(:,:),pointer   :: elVert       =>NULL()
      integer, dimension(:), pointer            :: elVertInd    =>NULL()
      double precision, dimension(:), pointer   :: elEdgeSign   =>NULL()
      double precision, dimension(:), pointer   :: elFaceSign   =>NULL()
      double precision, dimension(3)            :: elDim        = 0.0d0
      double precision, dimension(3,3)          :: Bk           = 0.0d0
            
! ADIMENSIONALISATION
      double precision, dimension(45)           :: Adim         = 1.0d0
      
! IMPRESSION      
      logical, dimension(25)                    :: OptVar       =.false. 
      
! INTERPOLANTS
      type(NodalInterp)                         :: P1NI
      double precision,dimension(:,:),pointer   :: PhiP1        =>NULL()
      integer                                   :: nbPhiP1      = 0
      
! CONNECTION A LA QUADRATURE 3D
      integer                                   :: nbQuad3D     = 0
      double precision, dimension(:,:), pointer :: Quad3D       =>NULL()
      double precision, dimension(:), pointer   :: Weight3D     =>NULL()
      double precision                          :: absJac3D     = 0

! CONNECTION A LA QUADRATURE 2D
      integer                                   :: nbQuad2D     = 0
      double precision, dimension(:,:), pointer :: Quad2D       =>NULL()
      double precision, dimension(:), pointer   :: Weight2D     =>NULL()
      double precision                          :: absJac2D     = 0

! CONNECTION A LA QUADRATURE 1D
      integer                                   :: nbQuad1D     = 0
      double precision, dimension(:,:), pointer :: Quad1D       =>NULL()
      double precision, dimension(:), pointer   :: Weight1D     =>NULL()
      double precision                          :: absJac1D     = 0

! INFORMATIONS SUR LES FACES NECESSAIRE A DG 
      logical                                   :: isDGP2
      double precision,dimension(:,:,:),pointer :: FaceElCoord  =>NULL()
      integer                                   :: nbFaceNod
      integer                                   :: elNbFace 
      double precision, dimension(:,:,:),pointer:: FaceQuad2D   =>NULL()
      double precision, dimension(:,:), pointer :: FaceNormal   =>NULL()
      double precision, dimension(:), pointer   :: FaceJac2D    =>NULL()
      logical, dimension(:), pointer            :: BndFace      =>NULL()
      logical, dimension(:), pointer            :: InflowFace   =>NULL()
      double precision, dimension(:,:),pointer  :: FaceDW       =>NULL()
      integer, dimension(:,:), pointer          :: FaceIW       =>NULL()
      double precision,dimension(:,:,:,:),pointer::FaceDDLNeighb=>NULL()
      logical, dimension(:,:), pointer          :: isVarFaceInt =>NULL()
      
! POINTS DE Quad SUR L'ELEMENT COURANT 
      double precision, dimension(:,:), pointer :: Quad3DK      =>NULL()
      
! COMMUNICATIONS
      double precision, dimension(:), pointer   :: DSEND_BUF    =>NULL()
      double precision, dimension(:), pointer   :: DRECV_BUF    =>NULL()
      integer                                   :: DBUF_LEN     = 0 
      
! INFORMATIONS
      double precision                          :: debit        = 0.0d0 
      double precision                          :: current      = 0.0d0 
      double precision                          :: ACLoss       = 0.0d0
      double precision                          :: mass         = 0.0d0
      double precision, dimension(3)            :: vols         = 0.0d0
      
      end type SharedData
!======================================================================!
!                                                                      !
!======================================================================!          
      type, private :: FluidDynData
! COMMUTATEUR DE CONFIGURATION 
      logical                                      :: Convection=.false.
      logical                                      :: Viscoel   =.false.
      logical                                      :: Gravity   =.false.
      logical                                      ::Centrifugal=.false.
      logical                                      :: Coriolis  =.false.
      logical                                      :: CapForce  =.false.
      logical                                      :: Lorentz   =.false.
      logical                                      :: ExtForce  =.false.
      logical                                      :: Boussinesq=.false.
      logical                                      ::ViscoElSUPG=.false.
      logical                                      :: ViscoelDG =.false.
      logical                                      :: isConfLog =.false. 
      
! ESPACE DE TRAVAIL 
      type(FDResiduWorkspace)                      :: RW
      type(VEResiduWorkspace)                      :: VRW
      
! CHAMP DE VITESSE
! INTERPOLANT
      type(NodalInterp)                            :: UNI     
      type(NodalInterp)                            :: UNI2D  
      integer                                      :: nbPhiU    = 0
      double precision, dimension(:,:), pointer    :: PhiU      =>NULL()
      double precision, dimension(:,:,:), pointer  :: GradPhiU  =>NULL()
      double precision, dimension(:,:,:), pointer  ::BkGradPhiU =>NULL()
      double precision,dimension(:,:,:,:),pointer  ::HesPhiU    =>NULL()
      double precision,dimension(:,:,:,:),pointer  ::BkHesPhiU  =>NULL()
      
! COEFFICIENTS
      double precision,dimension(:),pointer        :: U         =>NULL()
      double precision,dimension(:),pointer        :: dUdt      =>NULL()

! QUANTITES INTERPOLEES
      double precision,dimension(:,:),pointer      :: Uk        =>NULL()
      double precision,dimension(:,:),pointer      :: DUkDt     =>NULL()
      double precision,dimension(:,:,:),pointer    :: GradUk    =>NULL()
      double precision,dimension(:,:,:),pointer    :: GammaUk   =>NULL()
      double precision,dimension(:,:,:),pointer    :: OmegaUk   =>NULL()
      double precision,dimension(:,:),pointer      :: DivGammaUk=>NULL()
      double precision, dimension(:,:,:), pointer  :: FaceUk    =>NULL()

! PRESSION
! INTERPOLANT
      type(NodalInterp)                            :: PNI 
      integer                                      :: nbPhiP   = 0
      double precision, dimension(:,:), pointer    :: PhiP     => NULL()
      double precision, dimension(:,:,:), pointer  :: GradPhiP => NULL()
      double precision, dimension(:,:,:), pointer  ::BkGradPhiP=> NULL()
      
! COEFFICIENTS
      double precision,dimension(:),pointer        :: P         =>NULL()
      
! QUANTITES INTERPOLEES
      double precision,dimension(:,:),pointer      :: GradPk    =>NULL()


! VISCOELASTICITE 
! INTERPOLANT
      type(NodalInterp)                           :: TijNI 
      type(NodalInterp)                           :: TijNI2D
      integer                                     :: nbPhiTij   = 0
      double precision, dimension(:,:), pointer   :: PhiTij     =>NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiTij =>NULL()      
      double precision, dimension(:,:,:), pointer ::BkGradPhiTij=>NULL()
      double precision, dimension(:,:,:), pointer :: PhiTij2D   =>NULL()

! COEFFICIENTS 
      double precision, dimension(:,:,:), pointer :: Tij        =>NULL()
      double precision, dimension(:,:,:), pointer :: dTijdt     =>NULL()
      double precision, dimension(:,:,:), pointer :: d          =>NULL()
      double precision, dimension(:,:,:), pointer :: TijHat     =>NULL() 
      double precision, dimension(:), pointer     :: TijStar    =>NULL()
      double precision, dimension(:,:,:), pointer :: Sij        =>NULL() 
      double precision, dimension(:,:,:), pointer :: dSijdt     =>NULL()

! QUANTITES INTERPOLEES
      double precision, dimension(:,:,:),pointer  :: Tijk       =>NULL()
      double precision, dimension(:,:,:),pointer  :: dTijkdt    =>NULL()
      double precision, dimension(:,:,:,:),pointer:: GradTijk   =>NULL()
      double precision, dimension(:), pointer     :: dStar      =>NULL()
      double precision, dimension(:,:,:),pointer  :: dk         =>NULL()
      double precision, dimension(:,:,:), pointer :: VEForcek   =>NULL()
      double precision, dimension(:,:,:), pointer :: TijHatk    =>NULL()
      double precision, dimension(:,:,:,:),pointer:: GradTijHatk=>NULL()
      double precision, dimension(:,:,:),pointer  :: Sijk       =>NULL()
      double precision, dimension(:,:,:),pointer  :: dSijkdt    =>NULL()
      double precision, dimension(:,:,:,:),pointer:: GradSijk   =>NULL()



! VARIABLES ET PARAMETRES
      double precision,dimension(:,:),pointer      :: muk       =>NULL()
      double precision,dimension(:,:,:),pointer    :: dmuk      =>NULL()
      double precision,dimension(:,:),pointer      :: rhok      =>NULL()
      double precision,dimension(:,:),pointer      :: gammak    =>NULL()
      double precision,dimension(:,:),pointer      :: alphak    =>NULL()
      double precision                             :: BRefTemp  = 0.0d0

! VISCOELASTICITE
      double precision,dimension(:,:),pointer      :: etak      =>NULL()
      double precision,dimension(:,:,:),pointer    :: etak2D    =>NULL()
      double precision,dimension(:,:),pointer      :: lambdak   =>NULL()
      double precision,dimension(:,:,:),pointer    :: lambdak2D =>NULL()
      double precision,dimension(:,:), pointer     ::lambdaCoeff=>NULL()
      double precision,dimension(:,:),pointer      :: epsk      =>NULL()
      double precision,dimension(:,:),pointer      :: valphak   =>NULL()
      logical                                      :: isDVESS 
      double precision                             :: DVESSParam
      character(len=16)                            :: VEModel
      logical                                      :: StabLC
      double precision                             :: StabLCParam
      type(Matrix)                                 :: P1Mat   
      double precision, dimension(:), pointer      :: P1RHS     =>NULL() 
      double precision, dimension(:), pointer      :: P1Sol     =>NULL()
      logical                                      :: isBuildP1Mat
      
! TURBULENCE
      double precision,dimension(:),pointer        :: nuTurbk   =>NULL()
      double precision,dimension(:,:),pointer      :: dnuTurbk  =>NULL()
                
! TERMES DE FORCES (SOURCES)  
      double precision,dimension(:,:),pointer      :: Gravityk  =>NULL()
       
      integer                                      :: nbKappa   = 0
      double precision, dimension(:,:), pointer    :: kappa     =>NULL()     
      double precision,dimension(:,:,:),pointer::CapForceGeoCoef=>NULL()
      double precision,dimension(:,:,:),pointer::CapForceLocCoef=>NULL()
      double precision, dimension(:,:,:), pointer  ::CapForcek  =>NULL()
      
      double precision,dimension(:,:),pointer      :: ExtForcek =>NULL()
      double precision,dimension(:,:,:),pointer    :: DExtForcek=>NULL()

      end type FluidDynData
!======================================================================!
!                                                                      !
!======================================================================!      
      type, private :: HeatData
! COMMUTATEUR DE CONFIGURATION 
      logical                                      :: Convection=.false.
      logical                                      :: ViscDiss  =.false.
      logical                                      :: Joule     =.false.
      logical                                      :: ExtForce  =.false.
      
! ESPACE DE TRAVAIL 
      type(HTResiduWorkspace)                      :: RW
      
! INTERPOLANT
      type(NodalInterp)                            :: TNI 
      integer                                      :: nbPhiT    = 0
      double precision, dimension(:,:), pointer    :: PhiT      =>NULL()
      double precision, dimension(:,:,:), pointer  :: GradPhiT  =>NULL()
      double precision, dimension(:,:,:), pointer  :: BkGradPhiT=>NULL()
      double precision,dimension(:,:,:,:),pointer  :: HesPhiT   =>NULL()
      double precision,dimension(:,:,:,:),pointer  :: BkHesPhiT =>NULL()

! COEFICIENTS
      double precision,dimension(:),pointer        :: T         =>NULL()     
      double precision,dimension(:),pointer        :: dTdt      =>NULL()

! QUANTITES INTERPOLEES
      double precision,dimension(:),pointer        :: Tk        =>NULL()
      double precision,dimension(:),pointer        :: dTkdt     =>NULL()
      double precision,dimension(:,:),pointer      :: GradTk    =>NULL()
      double precision,dimension(:),pointer        :: DivGradTk =>NULL()

! PROPRIETES PHYSIQUES
      double precision,dimension(:,:),pointer      :: Cvk       =>NULL()
      double precision,dimension(:,:),pointer      :: Ckk       =>NULL()

! TURBULENCE
      double precision,dimension(:),pointer        :: aTurbk    =>NULL()
      double precision,dimension(:,:),pointer      :: daTurbk   =>NULL()
      
! TERMES DE FORCES (SOURCES)  
      double precision,dimension(:),pointer        :: ExtForcek =>NULL()
      double precision,dimension(:,:),pointer      :: DExtForcek=>NULL()   
      end type HeatData
!======================================================================!
!                                                                      !
!======================================================================!         
      type, private :: TransportData
! COMMUTATEUR DE CONFIGURATION 
      logical                                      :: ExtForce  =.false.
      logical                                      :: Masse     =.false.
      
! STABILISATION / GALERKIN DISCONTINU
      logical                                      :: SUPG      =.false.
      logical                                      :: DG        =.false.
      logical                                      :: DGSL      =.false.
      character(len=16)                            :: DGSLType
            
! ESPACE DE TRAVAIL 
      type(TRResiduWorkspace)                      :: RW
      
! INTERPOLANT
      type(NodalInterp)                            :: FNI 
      type(NodalInterp)                            :: FNI2D 
      integer                                      :: nbPhiF    = 0
      double precision, dimension(:,:), pointer    :: PhiF      =>NULL()
      double precision, dimension(:,:,:), pointer  :: GradPhiF  =>NULL()
      double precision, dimension(:,:,:), pointer  :: BkGradPhiF=>NULL()
      double precision,dimension(:,:,:,:),pointer  :: HesPhiF   =>NULL()
      double precision,dimension(:,:,:,:),pointer  :: BkHesPhiF =>NULL()
      double precision, dimension(:,:,:), pointer  :: PhiF2D    =>NULL()
      
! COEFICIENTS
      double precision,dimension(:,:),pointer      :: F         =>NULL()     
      double precision,dimension(:,:),pointer      :: dFdt      =>NULL()

! COEFFICIENTS DE QUANTITES RECONSTRUITES
      character(len=8)                             :: Recovery  = ''
      double precision,dimension(:,:),pointer      :: FHat      =>NULL()
      double precision,dimension(:,:,:),pointer    :: GradFHat  =>NULL()
      double precision,dimension(:,:,:,:),pointer  :: HesFHat   =>NULL()

! QUANTITES INTERPOLEES
      double precision,dimension(:,:),pointer      :: Fk        =>NULL()
      double precision,dimension(:,:),pointer      :: FHatk     =>NULL()
      double precision,dimension(:,:),pointer      :: dFkdt     =>NULL()
      double precision,dimension(:,:,:),pointer    :: GradFk    =>NULL()
      double precision,dimension(:,:,:,:),pointer  :: HesFk     =>NULL()
      
! MISE-A-JOURS DE LA PSEUDO-CONCENTRATION
      integer                                      :: maxIsoCoord= 0
      integer                                      :: nbIsoCoord = 0
      double precision, dimension(:), pointer      :: signedDist=>NULL()
      double precision, dimension(:,:), pointer    :: IsoCoord  =>NULL() 
      
      double precision                             :: eps       = 0.1d0
      double precision                             :: FDIFFTOL  = 0.0d0
      double precision, dimension(:), pointer      :: SOLSTAR   =>NULL()
      integer                                      :: NBSOLSTAR = 0
      
! TERMES DE FORCES (SOURCES)  
      double precision,dimension(:),pointer        :: ExtForcek =>NULL()
      double precision,dimension(:,:),pointer      :: DExtForcek=>NULL()
      end type TransportData
!======================================================================!
!                                                                      !
!======================================================================!       
      type, private :: ElectroMagData
! COMMUTATEUR DE CONFIGURATION 
      logical                                      :: Ohm       =.false.
      logical                                      :: ExtForce  =.false.      

! STABILISATION / GALERKIN DISCONTINU
      logical                                      :: isDG      =.false.
      logical                                      :: Mixed     =.false.
      logical                                      :: Regul     =.false.
      double precision                             :: eps       = 0.0d0

! ESPACE DE TRAVAIL 
      type(EMResiduWorkspace)                      :: RW
      
! LE CHAMP MAGNETIQUE
! INTERPOLANT
      type(VectInterp)                             :: HVI    
      type(VectInterp)                             :: HVI2D      
      integer                                      :: nbPsiH    = 0
      double precision, dimension(:,:,:), pointer  :: PsiH      =>NULL()
      double precision, dimension(:,:,:), pointer  :: BkPsiH    =>NULL()  
      double precision, dimension(:,:,:), pointer  :: CurlPsiH  =>NULL()
      double precision, dimension(:,:,:), pointer  :: BkCurlPsiH=>NULL()
      double precision,dimension(:,:,:,:),pointer  :: GradPsiH  =>NULL()
      double precision,dimension(:,:,:,:),pointer  :: BkGradPsiH=>NULL()
      double precision, dimension(:,:,:,:),pointer :: PsiH2D    =>NULL()

! COEFFICIENTS
      double precision,dimension(:), pointer       :: H         =>NULL()               
      double precision,dimension(:), pointer       :: dHdt      =>NULL()
      
! QUANTITES INTERPOLEES
      double precision,dimension(:,:), pointer     :: Hk        =>NULL()
      double precision,dimension(:,:), pointer     :: dHkdt     =>NULL()
      double precision,dimension(:,:,:), pointer   :: GradHk    =>NULL()
      double precision,dimension(:,:), pointer     :: CurlHk    =>NULL()

! LES MULTIPLICATEURS DE LAGRANGE
! INTERPOLANT
      type(NodalInterp)                            :: LNI      
      integer                                      :: nbPhiL    = 0
      double precision, dimension(:,:), pointer    :: PhiL      =>NULL()
      double precision, dimension(:,:,:), pointer  :: GradPhiL  =>NULL()
      double precision,dimension(:,:,:),pointer    :: BkGradPhiL=>NULL()

! COEFFICIENTS 
      double precision, dimension(:), pointer      :: L         =>NULL()

! POUR GALERKIN DISCONTINUE
! CHAMP MAGNETIQUE 
! INTERPOLANT
      type(NodalInterp)                           :: HNI 
      type(NodalInterp)                           :: HNI2D
      integer                                     :: nbPhiH     = 0
      double precision, dimension(:,:), pointer   :: PhiH       =>NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiH   =>NULL()      
      double precision, dimension(:,:,:), pointer ::BkGradPhiH  =>NULL()
      double precision, dimension(:,:,:), pointer :: PhiH2D     =>NULL()

! CHAMP ELECTRIQUE  
! INTERPOLANT
      type(NodalInterp)                           :: ENI 
      type(NodalInterp)                           :: ENI2D
      integer                                     :: nbPhiE     = 0
      double precision, dimension(:,:), pointer   :: PhiE       =>NULL()
      double precision, dimension(:,:,:), pointer :: GradPhiE   =>NULL()      
      double precision, dimension(:,:,:), pointer ::BkGradPhiE  =>NULL()
      double precision, dimension(:,:,:), pointer :: PhiE2D     =>NULL()

! INTERPOLANT
      type(VectInterp)                             :: EVI      
      type(VectInterp)                             :: EVI2D        
      integer                                      :: nbPsiE    = 0
      double precision, dimension(:,:,:), pointer  :: PsiE      =>NULL()
      double precision, dimension(:,:,:), pointer  :: BkPsiE    =>NULL()  
      double precision, dimension(:,:,:), pointer  :: CurlPsiE  =>NULL()
      double precision, dimension(:,:,:), pointer  :: BkCurlPsiE=>NULL()
      double precision,dimension(:,:,:,:),pointer  :: GradPsiE  =>NULL()
      double precision,dimension(:,:,:,:),pointer  :: BkGradPsiE=>NULL()
      double precision, dimension(:,:,:,:),pointer :: PsiE2D    =>NULL()

! COEFFICIENTS 
      double precision, dimension(:), pointer     :: E          =>NULL()
      double precision, dimension(:), pointer     :: dEdt       =>NULL()

! QUANTITES INTERPOLEES
      double precision, dimension(:,:),pointer    :: Ek         =>NULL()
      double precision, dimension(:,:),pointer    :: dEkdt      =>NULL()
      double precision, dimension(:,:,:),pointer  :: GradEk     =>NULL()
               
! PROPRIETES PHYSIQUES      
      double precision,dimension(:,:), pointer     :: muk       =>NULL()     
      double precision,dimension(:,:), pointer     :: rhok      =>NULL()       
      double precision,dimension(:,:,:), pointer   :: drhok     =>NULL()
      double precision,dimension(:,:,:), pointer   :: muk2D     =>NULL()
      double precision,dimension(:,:,:), pointer   :: rhok2D    =>NULL()
      double precision,dimension(:,:,:), pointer   :: rhokStar2D=>NULL()
 
! TERMES DE FORCES (SOURCES) 
      double precision,dimension(:,:),pointer      :: ExtForcek =>NULL()
      double precision,dimension(:,:,:),pointer    :: DExtForcek=>NULL()
      end type ElectroMagData
!======================================================================!
!                                                                      !
!======================================================================!          
      type, private :: PorousMediaData
! COMMUTATEUR DE CONFIGURATION 
      logical                              :: ExtForce         = .false.
! ESPACE DE TRAVAIL 
      type(PMResiduWorkspace)                      :: RW
      
! CHAMP DE VITESSE
! INTERPOLANT
      type(VectInterp)                             :: UVI     
      integer                                      :: nbPsiU    = 0
      double precision, dimension(:,:,:), pointer  :: PsiU      =>NULL()
      double precision, dimension(:,:,:), pointer  :: BkPsiU    =>NULL()
      double precision, dimension(:,:,:,:), pointer:: GradPsiU  =>NULL()
      double precision, dimension(:,:,:,:), pointer::BkGradPsiU =>NULL()    

      type(VectInterp)                             :: UVI2D 

! COEFFICIENTS
      double precision,dimension(:),pointer        :: U         =>NULL()

! QUANTITES INTERPOLEES
      double precision,dimension(:,:),pointer      :: Uk        =>NULL()
      double precision,dimension(:,:,:),pointer    :: GradUk    =>NULL()
      double precision, dimension(:,:,:), pointer  :: FaceUk    =>NULL()

! PRESSION
! INTERPOLANT
      type(NodalInterp)                            :: PNI 
      integer                                      :: nbPhiP   = 0
      double precision, dimension(:,:), pointer    :: PhiP     => NULL()
      double precision, dimension(:,:,:), pointer  :: GradPhiP => NULL()
      double precision, dimension(:,:,:), pointer  ::BkGradPhiP=> NULL()
      
! COEFFICIENTS
      double precision,dimension(:),pointer        :: P         =>NULL()
      
! QUANTITES INTERPOLEES
      double precision,dimension(:,:),pointer      :: GradPk    =>NULL()

! VARIABLES ET PARAMETRES
      double precision,dimension(:,:),pointer   :: DiffCoeffk  => NULL()
      double precision,dimension(:,:,:),pointer :: dDiffCoeffk => NULL()
      double precision,dimension(:,:),pointer   :: ReactCoeffk => NULL()
      double precision,dimension(:,:,:),pointer :: dReactCoeffk=> NULL()

! TERMES DE FORCES (SOURCES)        
      double precision,dimension(:),pointer     :: Forcek       =>NULL()
      double precision,dimension(:,:),pointer   :: DForcek      =>NULL()

      end type PorousMediaData
!======================================================================!
!                                                                      !
!======================================================================!           
      type :: MultiPhysicsData
      private
 
      type(SharedData)                             :: SD
      type(FluidDynData)                           :: FD
      type(HeatData)                               :: HT
      type(TransportData)                          :: TR
      type(ElectroMagData)                         :: EM
      type(PorousMediaData)                        :: PM
      
! GESTION D'INITIALISATION
      logical                                      ::INITIALIZED=.false.

      end type MultiPhysicsData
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
      subroutine SharedInitialize
     &  (
     &  SD, ED, MD, PD, TD, VD, QD, TSD, Stokes, Heat, Transport,  
     &  Maxwell, Darcy, Unsteady, Turbulence, TurbViscMod, TurbViscCS, 
     &  TurbViscDelta, nbFluid, Adim, OptVar, PrecDeg, ProjDim, VEModel,
     &  Viscoel, err
     &  )
      implicit none 
! ARGUMENTS
      type(SharedData), intent(inout)           :: SD
      type(ElementData), pointer                :: ED
      type(MeshData), pointer                   :: MD
      type(PhysicsData), pointer                :: PD
      type(TurbulenceData), pointer             :: TD
      type(ViscoelData), pointer                :: VD
      type(QuadratureData), pointer             :: QD
      type(TimeSchemeData), pointer             :: TSD
      logical, intent(in)                       :: Stokes
      logical, intent(in)                       :: Heat
      logical, intent(in)                       :: Transport 
      logical, intent(in)                       :: Maxwell
      logical, intent(in)                       :: Darcy 
      logical, intent(in)                       :: Unsteady
      logical, intent(in)                       :: Turbulence
      character(len=*), intent(in)              :: TurbViscMod
      double precision, intent(in)              :: TurbViscCS
      double precision, intent(in)              :: TurbViscDelta
      integer, intent(in)                       :: nbFluid
      double precision, dimension(:), intent(in):: Adim
      logical, dimension(:), intent(in)         :: OptVar
      integer, intent(in)                       :: PrecDeg
      integer, intent(out)                      :: ProjDim
      character(len=*), intent(in)              :: VEModel
      logical, intent(in)                       :: Viscoel
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: ElTag
      integer                                   :: nbElement
      logical, dimension(:), pointer            :: tocheck     => NULL()
      
      character(len=16)                         :: PQType
      double precision, dimension(16)           :: PQParam
      
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: idum
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message 
      
! INITIALISATION 
      from    = 'SharedInitialize'
      message = ''
     
! CONNECTION AU MODULES NECESSAIRES
      SD%ED    => ED
      SD%MD    => MD
      SD%PD    => PD
      SD%QD    => QD
      SD%TD    => TD
      SD%VD    => VD
      SD%TSD   => TSD
      
! INITIALISATION DES MATERIAUX/FLUID
      nbElement = getMeshNbElement(MD,err)
      i = getMeshNbElTag(MD,err)
      allocate(tocheck(i), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      tocheck = .true.
      
      do i = 1, nbElement
         ElTag   = getMeshElTag(MD,i,err)
         if(tocheck(ElTag))then
            tocheck(ElTag) = .false.
! LA VISCOSITE
            do j = 1, nbFluid
              call PhysicalQuantity('FD_MU',j,ElTag,PQType,PQParam)
              if(trim(VEModel)=='MAXWELL' .and. Viscoel) PQParam = 0.0d0
              call PhysicsSet(PD,'FD_MU',j,ElTag,PQType,PQParam,err)
               
! LA DENSITE
              call PhysicalQuantity('FD_RHO',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'FD_RHO',j,ElTag,PQType,PQParam,err)   
            
! COEFFICIENT DE TENSION SUPERFICIELLE
              call PhysicalQuantity('FD_GAMMA',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'FD_GAMMA',j,ElTag,PQType,PQParam,err)

! COEFFICIENT DE DILATATION THERMIQUE
              call PhysicalQuantity('FD_ALPHA',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'FD_ALPHA',j,ElTag,PQType,PQParam,err)

! LA VISCOSITE ELASTIQUE
              call PhysicalQuantity('FD_ETA',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'FD_ETA',j,ElTag,PQType,PQParam,err)

! LA TEMPS DE RELAXATION
              call PhysicalQuantity('FD_LAMBDA',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'FD_LAMBDA',j,ElTag,PQType,PQParam,err)

! COEFFICIENT ADIMENSIONNEL MODELE PTT
              call PhysicalQuantity('FD_EPS',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'FD_EPS',j,ElTag,PQType,PQParam,err)

! COEFFICIENT ADIMENSIONNEL MODELE GIESEKUS
              call PhysicalQuantity('FD_VALPHA',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'FD_VALPHA',j,ElTag,PQType,PQParam,err)
            
! CHALEUR SPECIFIQUE
              call PhysicalQuantity('HT_CV',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'HT_CV',j,ElTag,PQType,PQParam,err) 
            
! CONDUCTIVITE THERMIQUE
              call PhysicalQuantity('HT_CK',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'HT_CK',j,ElTag,PQType,PQParam,err) 
               
! LA PERMEABILITE
              call PhysicalQuantity('EM_MU',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'EM_MU',j,ElTag,PQType,PQParam,err)
               
! LA RESISTIVITE
              call PhysicalQuantity('EM_RHO',j,ElTag,PQType,PQParam)
              call PhysicsSet(PD,'EM_RHO',j,ElTag,PQType,PQParam,err)
               
! LE COEFFICIENT DE DIFFUSION
               call PhysicalQuantity('PM_A',j,ElTag,PQType,PQParam)
               call PhysicsSet(PD,'PM_A',j,ElTag,PQType,PQParam,err)
               
! LE COEFFICIENT DE REACTION
               call PhysicalQuantity('PM_C',j,ElTag,PQType,PQParam)
               call PhysicsSet(PD,'PM_C',j,ElTag,PQType,PQParam,err)
            enddo
         endif
      enddo 
      
      deallocate(tocheck)
      nullify(tocheck)
      
! INITIALISATION DE LA TURBULENCE
      PQParam    = 0.0d0
      PQParam(1) = TurbViscCS
      PQParam(2) = TurbViscDelta 
      call TurbulenceSet(TD,TurbViscMod,PQParam,err)
      
! INITIALISATION DE LA VISCOELASTICITE
!       call ViscoelSet(VD,iFluid,Domain,MDType,MDParam,err)
      
! COMMUTATEUR D'EQUATION
      SD%Stokes      = Stokes
      SD%Transport   = Transport
      SD%Heat        = Heat
      SD%Maxwell     = Maxwell
      SD%Unsteady    = Unsteady
      SD%Turbulence  = Turbulence
      SD%Darcy       = Darcy 
      
! POUR LE MULTIPHASE
      SD%NbFluid     = NbFluid
      
! SYSTEME ELEMENTAIRE
      allocate(SD%elMat(MAXNBELDOF,MAXNBELDOF), stat=err)
      if(err==0) allocate(SD%elRHS(MAXNBELDOF), stat=err)
      if(err==0) allocate(SD%elVertInd(MAXNBELDOF), stat=err)
      if(err==0) allocate(SD%elVert(3,MAXNBELDOF), stat=err)
      if(err==0) allocate(SD%elNumbr(MAXNBELDOF), stat=err)
      if(err==0) allocate(SD%elEdgeSign(MAXNBELDOF),stat=err)
      if(err==0) allocate(SD%elFaceSign(MAXNBELDOF), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! COMMUNICATIONS
      SD%DBUF_LEN = 4*getMeshGlbNbElement(SD%MD, err)
      idum        = getMeshGlbNbDOF(SD%MD, err)
      SD%DBUF_LEN = MAX(SD%DBUF_LEN, idum)    
      
      if(err==0) allocate(SD%DSEND_BUF(SD%DBUF_LEN), stat=err)
      if(err==0) allocate(SD%DRECV_BUF(SD%DBUF_LEN), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! ADIMENSIONALISATION
      SD%Adim   = Adim
      SD%OptVar = OptVar

! VARIABLES OPTIONNELLES
      do i = 1, MAXOPTVAR
         if(SD%OptVar(i))then 
            call AddMeshOptional(SD%MD, trim(OptVarName(i)), err)
         endif
      enddo
           
! CONNECTION AUX TABLES DE QUADRATURES ET ALLOCATION NECESSAIRE
      SD%nbQuad3D = getQuadNbPoint(SD%QD, 3, err)
      call getQuadPoint(SD%QD, 3, SD%Quad3D,err)
      call getQuadWeight(SD%QD, 3, SD%Weight3D,err)

      SD%nbQuad2D = getQuadNbPoint(SD%QD, 2, err)
      call getQuadPoint(SD%QD, 2, SD%Quad2D,err)
      call getQuadWeight(SD%QD, 2, SD%Weight2D,err)     

      SD%nbQuad1D = getQuadNbPoint(SD%QD, 1, err)
      call getQuadPoint(SD%QD, 1, SD%Quad1D,err)
      call getQuadWeight(SD%QD, 1, SD%Weight1D,err)    
      
      if(err==0) allocate(SD%Quad3DK(3,MAXQUAD), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! TABLES POUR LES FACES (DG)
      SD%elNbFace = getElNbFace(SD%ED, err)
      SD%nbFaceNod = 3
      SD%isDGP2 = getMeshIsP2DG(SD%MD, err)
      if(SD%isDGP2) SD%nbFaceNod = 6
      if(err==0) 
     &         allocate(SD%FaceElCoord(SD%elNbFace,3,MAXELVAR),stat=err)
      if(err==0) allocate(SD%FaceQuad2D(SD%elNbFace,3,MAXQUAD),stat=err)
      if(err==0) allocate(SD%FaceNormal(SD%elNbFace,3), stat=err)
      if(err==0) allocate(SD%FaceJac2D(SD%elNbFace), stat=err)
      if(err==0) allocate(SD%BndFace(SD%elNbFace), stat=err)
      if(err==0) allocate(SD%InflowFace(SD%elNbFace), stat=err)
      if(err==0) allocate(SD%FaceDW(MAXQUAD,MAXQUAD), stat=err)
      if(err==0) allocate(SD%FaceIW(MAXQUAD,MAXQUAD), stat=err)
      if(err==0) 
     &  allocate(SD%FaceDDLNeighb(3,3,MAXNBELDOF,SD%elNbFace), stat=err)
      if(err==0) 
     &  allocate(SD%isVarFaceInt(MAXELVAR,SD%elNbFace), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! INTERPOLANT LINEAIRE LIBRE
      call newNI(SD%P1NI,SD%Quad3D,SD%nbQuad3D,'P1LAGR',err)
      SD%nbPhiP1 = getNbNI(SD%P1NI)
      
! TAILLE DE LA PROJECTION 
      ProjDim = 0
      if(Stokes) ProjDim = getMeshVarNbUnknown(SD%MD,'P',err)
      
      err = OK()
      return 
      end subroutine SharedInitialize
!======================================================================!
!                                                                      !
!======================================================================!   
      subroutine SharedFinalize(SD, err)
      implicit none 
! ARGUMENTS
      type(SharedData), intent(inout)              :: SD
      integer, intent(out)                         :: err 
      
! DESALLOCATION ET DECONNECTION 
      nullify(SD%ED)
      nullify(SD%MD)
      nullify(SD%PD)
      nullify(SD%TD)
      nullify(SD%VD)
      nullify(SD%QD)
      nullify(SD%TSD)
      nullify(SD%Quad3D)
      nullify(SD%Quad2D)
      nullify(SD%Quad1D)
      nullify(SD%Weight3D)
      nullify(SD%Weight2D)
      nullify(SD%Weight1D) 
      nullify(SD%PhiP1)
      
      deallocate(SD%elMAt);            nullify(SD%elMat)
      deallocate(SD%elRHS);            nullify(SD%elRHS)
      deallocate(SD%elVert);           nullify(SD%elVert)
      deallocate(SD%elVertInd);        nullify(SD%elVertInd)
      deallocate(SD%elNumbr);          nullify(SD%elNumbr)
      deallocate(SD%elEdgeSign);       nullify(SD%elEdgeSign)
      deallocate(SD%elFaceSign);       nullify(SD%elFaceSign)
      deallocate(SD%Quad3DK);          nullify(SD%Quad3DK)
      deallocate(SD%FaceElCoord);      nullify(SD%FaceElCoord)
      deallocate(SD%FaceQuad2D);       nullify(SD%FaceQuad2D)
      deallocate(SD%FaceNormal);       nullify(SD%FaceNormal)
      deallocate(SD%FaceJac2D);        nullify(SD%FaceJac2D)
      deallocate(SD%BndFace);          nullify(SD%BndFace)
      deallocate(SD%InflowFace);       nullify(SD%InflowFace)
      deallocate(SD%FaceDW);           nullify(SD%FaceDW)
      deallocate(SD%FaceIW);           nullify(SD%FaceIW)
      deallocate(SD%FaceDDLNeighb);    nullify(SD%FaceDDLNeighb)
      deallocate(SD%isVarFaceInt);     nullify(SD%isVarFaceInt)
      deallocate(SD%DSEND_BUF);        nullify(SD%DSEND_BUF)
      deallocate(SD%DRECV_BUF);        nullify(SD%DRECV_BUF)

      
      call delNI(SD%P1NI,err)
      
      err = OK()
      return 
      end subroutine SharedFinalize
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine FluidDynInitialize
     &  (
     &  FD, SD, Convection, Viscoel, Gravity, Centrifugal, Coriolis,
     &  CapForce, Lorentz, ExtForce, Boussinesq, BRefTemp, VESUPG, VEDG,
     &  isDVESS, DVESSParam, VEModel, isConfLog, StabLC, StabLCParam, 
     &  err
     &  )
      implicit none 
! ARGUMENTS
      type(FluidDynData), intent(inout)            :: FD
      type(SharedData), intent(in)                 :: SD
      logical, intent(in)                          :: Convection
      logical, intent(in)                          :: Viscoel
      logical, intent(in)                          :: Gravity
      logical, intent(in)                          :: Centrifugal
      logical, intent(in)                          :: Coriolis
      logical, intent(in)                          :: CapForce
      logical, intent(in)                          :: Lorentz
      logical, intent(in)                          :: ExtForce
      logical, intent(in)                          :: Boussinesq
      double precision, intent(in)                 :: BRefTemp
      logical, intent(in)                          :: VESUPG
      logical, intent(in)                          :: VEDG 
      logical, intent(in)                          :: isDVESS 
      double precision, intent(in)                 :: DVESSParam
      character(len=*), intent(in)                 :: VEModel
      logical, intent(in)                          :: isConfLog
      logical, intent(in)                          :: StabLC
      double precision, intent(in)                 :: StabLCParam
      integer, intent(out)                         :: err 
      
      
! VARIABLES
      integer                                      :: idum
      integer                                      :: nbGeoNode
      integer                                      :: elNbFace
      character(len=CST_BUFFLEN)                   :: from 
      character(len=CST_BUFFLEN)                   :: message 
      character(len=CST_BUFFLEN)                   :: PhiType

      from    = 'FluidDynInitialize'
      message = ''
! INITIALISATION
      FD%Convection    = Convection
      FD%Viscoel       = Viscoel
      FD%Gravity       = Gravity
      FD%Centrifugal   = Centrifugal
      FD%Coriolis      = Coriolis
      FD%CapForce      = CapForce
      FD%Lorentz       = Lorentz
      FD%ExtForce      = ExtForce
      FD%Boussinesq    = Boussinesq
      FD%BRefTemp      = BRefTemp
      FD%ViscoelSUPG   = VESUPG
      FD%ViscoelDG     = VEDG
      FD%isDVESS       = isDVESS 
      FD%DVESSParam    = DVESSParam
      FD%VEModel       = VEModel
      FD%StabLC        = StabLC
      FD%StabLCParam   = StabLCParam
      FD%isConfLog     = isConfLog

! ESPACE DE TRAVAIL 
      call FDResiduInitialize(FD%RW,err)
      call VEResiduInitialize(FD%VRW,err)
      
! CHAMP DE VITESSE
! INTERPOLANT
      FD%nbPhiU = 0
      if(getVarDOF(SD%ED, 'U1', err)>0)then
         PhiType = getVarInterpType(SD%ED,'U1',err)
         call newNI(FD%UNI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         FD%nbPhiU = getNbNI(FD%UNI)
         call newNI(FD%UNI2D, SD%Quad3D, SD%nbQuad2D, PhiType, err)
      endif
      
! COEFFICIENTS      
      allocate(FD%U(MAXNBELDOF), stat=err)
      if(err==0) allocate(FD%dUdt(MAXNBELDOF), stat=err) 

! QUANTITES INTERPOLEES      
      if(err==0) allocate(FD%Uk(3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%dUkdt(3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%GradUk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%GammaUk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%OmegaUk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%DivGammaUk(3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%FaceUk(3,MAXQUAD,SD%elNbFace), stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! PRESSION
! INTERPOLANT
      FD%nbPhiP = 0
      if(getVarDOF(SD%ED, 'P', err)>0)then
         PhiType = getVarInterpType(SD%ED,'P',err)
         call newNI(FD%PNI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         FD%nbPhiP = getNbNI(FD%PNI)
      endif

! COEFFICIENTS
      allocate(FD%P(MAXNBELDOF), stat=err)
      
! QUANTITES INTERPOLEES
      if(err==0) allocate(FD%GradPk(3,MAXQUAD), stat=err)

! VISCOELASTICITE 
      nbGeoNode    = getMeshNbGeoNode(SD%MD, err)
! INTERPOLANT
      FD%nbPhiTij = 0
      if(getVarDOF(SD%ED,'T11', err)>0)then 
        PhiType = getVarInterpType(SD%ED, 'T11', err)
        call newNI(FD%TijNI, SD%Quad3D, SD%nbQuad3D, PhiType, err)
        call newNI(FD%TijNI2D, SD%Quad3D, SD%nbQuad2D, PhiType, err)
        FD%nbPhiTij = getNbNI(FD%TijNI)
        if(err==0) 
     &    call newMat(FD%P1Mat,nbGeonode,nbGeonode,1,'DCRS',err)
        if(err==0) allocate(FD%P1RHS(6*nbGeonode), stat=err)
        if(err==0) allocate(FD%P1Sol(nbGeonode), stat=err)
        FD%isBuildP1Mat = .true.
      endif

! COEFFICIENTS 
      if(err==0) allocate(FD%Tij(3,3,MAXNBELDOF), stat=err)
      if(err==0) allocate(FD%dTijdt(3,3,MAXNBELDOF), stat=err)
      if(err==0) allocate(FD%d(3,3,MAXNBELDOF), stat=err)
      if(err==0) allocate(FD%TijHat(3,3,MAXNBELDOF), stat=err)
      if(err==0) allocate(FD%TijStar(6*nbGeonode), stat=err)
      if(err==0) allocate(FD%Sij(3,3,MAXNBELDOF), stat=err) 
      if(err==0) allocate(FD%dSijdt(3,3,MAXNBELDOF), stat=err)

! QUANTITES INTERPOLEES
      if(err==0) allocate(FD%Tijk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%dTijkdt(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%GradTijk(3,3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%dStar(6*nbGeonode), stat=err)
      if(err==0) allocate(FD%dk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%VEForcek(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%Sijk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%dSijkdt(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%GradSijk(3,3,3,MAXQUAD), stat=err)
      if(err==0) 
     &    allocate(FD%PhiTij2D(SD%elNbFace,MAXNBELDOF,MAXQUAD),stat=err)
      if(err==0) allocate(FD%TijHatk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%GradTijHatk(3,3,3,MAXQUAD), stat=err)


! PROPRIETES PHYSIQUES    
      idum = SD%nbFluid
      if(err==0) allocate(FD%muk(MAXQUAD,idum), stat=err)
      if(err==0) allocate(FD%rhok(MAXQUAD,idum), stat=err)
      if(err==0) allocate(FD%gammak(MAXQUAD,idum), stat=err)
      if(err==0) allocate(FD%alphak(MAXQUAD,idum), stat=err)
      if(err==0) allocate(FD%dmuk(MAXNBELDOF,MAXQUAD,idum), stat=err)
      if(err==0) allocate(FD%etak(MAXQUAD,idum), stat=err)
      if(err==0) 
     &        allocate(FD%etak2D(SD%elNbFace,MAXQUAD,idum),stat=err)
      if(err==0) allocate(FD%lambdak(MAXQUAD,idum), stat=err)
      if(err==0) 
     &        allocate(FD%lambdak2D(SD%elNbFace,MAXQUAD,idum),stat=err)
      if(err==0) allocate(FD%epsk(MAXQUAD,idum), stat=err)
      if(err==0) allocate(FD%valphak(MAXQUAD,idum), stat=err)
      if(err==0) allocate(FD%lambdaCoeff(MAXNBELDOF,idum), stat=err)
      
! TURBULENCE
      if(err==0) allocate(FD%nuTurbk(MAXQUAD), stat=err)
      if(err==0) allocate(FD%DnuTurbk(MAXNBELDOF, MAXQUAD), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      FD%nuTurbk  = 0.0d0
      FD%DnuTurbk = 0.0d0
            
! TERMES DE FORCES (SOURCES) 
      idum = MAX(SD%nbFluid, 1)
      allocate(FD%Gravityk(3,MAXQUAD), stat=err)
      
      if(err==0) allocate(FD%CapForcek(3,MAXQUAD,idum), stat=err)
      
      if(err==0) allocate(FD%ExtForcek(3,MAXQUAD), stat=err)
      if(err==0) allocate(FD%DExtForcek(3,MAXNBELDOF,MAXQUAD), stat=err)

      FD%nbKappa = getMeshNbGeoNode(SD%MD, err)
      if(err==0) allocate(FD%kappa(FD%nbKappa,idum), stat=err)
      if(err==0) 
     &   allocate(FD%CapForceGeoCoef(3,FD%nbKappa,idum), stat=err)
      if(err==0) 
     &   allocate(FD%CapForceLocCoef(3,MAXNBELDOF,idum), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      err = OK()
      return 
      end subroutine FluidDynInitialize
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine FluidDynFinalize(FD, SD, err)
      implicit none 
! ARGUMENTS
      type(FluidDynData), intent(inout)            :: FD
      type(SharedData), intent(in)                 :: SD
      integer, intent(out)                         :: err 
      
! DESALLOCATION ET DECONNECTION 
! ESPACE DE TRAVAIL 
      call FDResiduFinalize(FD%RW,err)
      call VEResiduFinalize(FD%VRW,err)
      
! CHAMP DE VITESSE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'U1', err)>0)then
         call delNI(FD%UNI, err)
         call delNI(FD%UNI2D, err)
      endif
      
! COEFFICIENTS      
      deallocate(FD%U);                nullify(FD%U)
      deallocate(FD%dUdt);             nullify(FD%dUdt)

! QUANTITES INTERPOLEES      
      deallocate(FD%Uk);               nullify(FD%Uk)
      deallocate(FD%dUkdt);            nullify(FD%dUkdt)
      deallocate(FD%GradUk);           nullify(FD%GradUk)
      deallocate(FD%GammaUk);          nullify(FD%GammaUk)
      deallocate(FD%OmegaUk);          nullify(FD%OmegaUk)
      deallocate(FD%DivGammaUk);       nullify(FD%DivGammaUk)
      deallocate(FD%FaceUk);           nullify(FD%FaceUk)

! PRESSION
! INTERPOLANT
      if(getVarDOF(SD%ED, 'P', err)>0)then
         call delNI(FD%PNI, err)
      endif

! COEFFICIENTS
      deallocate(FD%P);                nullify(FD%P)
      
! QUANTITES INTERPOLEES
      deallocate(FD%GradPk);           nullify(FD%GradPk)
      
! VISCOELASTICTE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'T11', err)>0)then
         call delNI(FD%TijNI, err)
         call delNI(FD%TijNI2D, err)
         call delMat(FD%P1Mat,err)
         deallocate(FD%P1RHS);     nullify(FD%P1RHS)
         deallocate(FD%P1Sol);     nullify(FD%P1Sol)
      endif

! COEFFICIENTS
      deallocate(FD%Tij);          nullify(FD%Tij)
      deallocate(FD%dTijdt);       nullify(FD%dTijdt)
      deallocate(FD%d);            nullify(FD%d)
      deallocate(FD%TijHat);       nullify(FD%TijHat)
      deallocate(FD%TijStar);      nullify(FD%TijStar)
      deallocate(FD%Sij);          nullify(FD%Sij)
      deallocate(FD%dSijdt);       nullify(FD%dSijdt)

      
! QUANTITES INTERPOLEES
      deallocate(FD%Tijk);         nullify(FD%Tijk)
      deallocate(FD%dTijkdt);      nullify(FD%dTijkdt)
      deallocate(FD%GradTijk);     nullify(FD%GradTijk)
      deallocate(FD%dStar);        nullify(FD%dStar)
      deallocate(FD%dk);           nullify(FD%dk)
      deallocate(FD%VEForcek);     nullify(FD%VEForcek)
      deallocate(FD%PhiTij2D);     nullify(FD%PhiTij2D)
      deallocate(FD%TijHatk);      nullify(FD%TijHatk)
      deallocate(FD%GradTijHatk);  nullify(FD%GradTijHatk)
      deallocate(FD%Sijk);         nullify(FD%Sijk) 
      deallocate(FD%dSijkdt);      nullify(FD%dSijkdt)
      deallocate(FD%GradSijk);     nullify(FD%GradSijk)

! PROPRIETES PHYSIQUES
      deallocate(FD%muk);              nullify(FD%muk)
      deallocate(FD%rhok);             nullify(FD%rhok)
      deallocate(FD%gammak);           nullify(FD%gammak)
      deallocate(FD%alphak);           nullify(FD%alphak)
      deallocate(FD%dmuk);             nullify(FD%dmuk)
      deallocate(FD%etak);             nullify(FD%etak)
      deallocate(FD%etak2D);           nullify(FD%etak2D)
      deallocate(FD%lambdak);          nullify(FD%lambdak)
      deallocate(FD%lambdak2D);        nullify(FD%lambdak2D)
      deallocate(FD%epsk);             nullify(FD%epsk)
      deallocate(FD%valphak);          nullify(FD%valphak)
      deallocate(FD%lambdaCoeff);      nullify(FD%lambdaCoeff)
      
! TURBULENCE
      deallocate(FD%nuTurbk);          nullify(FD%nuTurbk)
      deallocate(FD%DnuTurbk);         nullify(FD%DnuTurbk)
            
! TERMES DE FORCES (SOURCES)  
      deallocate(FD%Gravityk);         nullify(FD%Gravityk)
      
      deallocate(FD%CapForcek);        nullify(FD%CapForcek)
      
      deallocate(FD%ExtForcek);        nullify(FD%ExtForcek)
      deallocate(FD%DExtForcek);       nullify(FD%DExtForcek)

      deallocate(FD%kappa);            nullify(FD%kappa)    
      deallocate(FD%CapForceGeoCoef);  nullify(FD%CapForceGeoCoef)
      deallocate(FD%CapForceLocCoef);  nullify(FD%CapForceLocCoef)
      
      err = OK()
      return 
      end subroutine FluidDynFinalize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine HeatInitialize
     &  (
     &  HT, SD, Convection, ViscDiss, Joule, ExtForce, err
     &  )
      implicit none 
! ARGUMENTS
      type(HeatData), intent(inout)                :: HT
      type(SharedData), intent(in)                 :: SD
      logical, intent(in)                          :: Convection
      logical, intent(in)                          :: ViscDiss
      logical, intent(in)                          :: Joule
      logical, intent(in)                          :: ExtForce
      integer, intent(out)                         :: err 
           
! VARIABLES
      integer                                      :: idum
      character(len=CST_BUFFLEN)                   :: from 
      character(len=CST_BUFFLEN)                   :: message 
      character(len=CST_BUFFLEN)                   :: PhiType
     
      from    = 'HeatInitialize'
      message = ''
! INITIALISATION
      HT%Convection  = Convection
      HT%ViscDiss    = ViscDiss
      HT%Joule       = Joule
      HT%ExtForce    = ExtForce 
      
! ESPACE DE TRAVAIL 
      call HTResiduInitialize(HT%RW,err)
      
! CHAMP DE VITESSE
! INTERPOLANT
      HT%nbPhiT = 0
      if(getVarDOF(SD%ED, 'T', err)>0)then
         PhiType = getVarInterpType(SD%ED,'T',err)
         call newNI(HT%TNI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         HT%nbPhiT = getNbNI(HT%TNI)
      endif
      
! COEFFICIENTS      
      allocate(HT%T(MAXNBELDOF), stat=err)
      if(err==0) allocate(HT%dTdt(MAXNBELDOF), stat=err) 

! QUANTITES INTERPOLEES      
      if(err==0) allocate(HT%Tk(MAXQUAD), stat=err)
      if(err==0) allocate(HT%dTkdt(MAXQUAD), stat=err)
      if(err==0) allocate(HT%GradTk(3,MAXQUAD), stat=err)
      if(err==0) allocate(HT%DivGradTk(MAXQUAD), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif     

! PROPRIETES PHYSIQUES
      idum = SD%nbFluid
      if(err==0) allocate(HT%cvk(MAXQUAD,idum), stat=err)
      if(err==0) allocate(HT%ckk(MAXQUAD,idum), stat=err)    

! TURBULENCE
      if(err==0) allocate(HT%aTurbk(MAXQUAD), stat=err)
      if(err==0) allocate(HT%DaTurbk(MAXNBELDOF, MAXQUAD), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      HT%aTurbk  = 0.0d0
      HT%DaTurbk = 0.0d0
      
! TERMES DE FORCES (SOURCES)  
      allocate(HT%ExtForcek(MAXQUAD), stat=err)
      if(err==0) allocate(HT%DExtForcek(MAXNBELDOF,MAXQUAD), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      err = OK()
      return 
      end subroutine HeatInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine HeatFinalize(HT, SD, err)
      implicit none 
! ARGUMENTS
      type(HeatData), intent(inout)                :: HT
      type(SharedData), intent(in)                 :: SD
      integer, intent(out)                         :: err 

! DESALLOCATION ET DECONNECTION
! ESPACE DE TRAVAIL 
      call HTResiduFinalize(HT%RW,err)
      
! CHAMP DE VITESSE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'T', err)>0)then
         call delNI(HT%TNI, err)
      endif
      
! COEFFICIENTS      
      deallocate(HT%T);             nullify(HT%T)
      deallocate(HT%dTdt);          nullify(HT%dTdt) 

! QUANTITES INTERPOLEES      
      deallocate(HT%Tk);            nullify(HT%Tk)
      deallocate(HT%dTkdt);         nullify(HT%dTkdt)
      deallocate(HT%GradTk);        nullify(HT%GradTk)
      deallocate(HT%DivGradTk);     nullify(HT%DivGradTk)
      
! PROPRIETES PHYSIQUES
      deallocate(HT%cvk);           nullify(HT%cvk)
      deallocate(HT%ckk);           nullify(HT%ckk)    

! TURBULENCE
      deallocate(HT%aTurbk);        nullify(HT%aTurbk)
      deallocate(HT%DaTurbk);       nullify(HT%DaTurbk)
            
! TERMES DE FORCES (SOURCES)  
      deallocate(HT%ExtForcek);     nullify(HT%ExtForcek)
      deallocate(HT%DExtForcek);    nullify(HT%DExtForcek)
      
      err = OK()
      return 
      end subroutine HeatFinalize
!======================================================================!
!                                                                      !
!======================================================================!         
      subroutine TransportInitialize
     &  (
     &  TR, SD, ExtForce, Masse, SUPG, DG, DGSL, DGSLType, eps, 
     &  FDIFFTOL, recovery, err
     &  )
      implicit none 
! ARGUMENTS
      type(TransportData), intent(inout)           :: TR
      type(SharedData), intent(in)                 :: SD
      logical, intent(in)                          :: ExtForce
      logical, intent(in)                          :: Masse 
      logical, intent(in)                          :: SUPG
      logical, intent(in)                          :: DG 
      logical, intent(in)                          :: DGSL 
      character(len=*), intent(in)                 :: DGSLType 
      double precision, intent(in)                 :: eps
      double precision, intent(in)                 :: FDIFFTOL
      character(len=*), intent(in)                 :: recovery
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                      :: idum
      integer                                      :: nbGeoNode
      character(len=CST_BUFFLEN)                   :: from 
      character(len=CST_BUFFLEN)                   :: message 
      character(len=CST_BUFFLEN)                   :: PhiType
     
      from    = 'TransportInitialize'
      message = ''
! INITIALISATION
      TR%ExtForce = ExtForce
      TR%Masse    = Masse 
      TR%SUPG     = SUPG
      TR%DG       = DG
      TR%DGSL     = DGSL
      TR%DGSLType = trim(DGSLType)
      
! ESPACE DE TRAVAIL 
      call TRResiduInitialize(TR%RW,err)

! INTERPOLANT
      TR%nbPhiF = 0
      if(getVarDOF(SD%ED, 'F1', err)>0)then
        PhiType = getVarInterpType(SD%ED,'F1',err)
        call newNI(TR%FNI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
        call newNI(TR%FNI2D, SD%Quad3D, SD%nbQuad2D, PhiType, err)
        TR%nbPhiF = getNbNI(TR%FNI)
      endif

! COEFFICIENTS
      idum  = MAX(SD%nbFluid-1,1)
      allocate(TR%F(MAXNBELDOF,idum), stat=err)
      if(err==0) allocate(TR%dFdt(MAXNBELDOF,idum), stat=err) 
      
! COEFFICIENTS DE QUANTITES RECONSTRUITES
      TR%Recovery  = trim(recovery)
      nbGeoNode    = getMeshNbGeoNode(SD%MD, err)
 
      if(err==0) allocate(TR%FHat(MAXNBELDOF,idum), stat=err)
      if(err==0) allocate(TR%GradFHat(3,nbGeoNode,idum), stat=err)
      if(err==0) allocate(TR%HesFHat(3,3,nbGeoNode,idum), stat=err)

! QUANTITES INTERPOLEES
      if(err==0) allocate(TR%Fk(MAXQUAD,idum), stat=err)
      if(err==0) allocate(TR%dFkdT(MAXQUAD,idum), stat=err)
      if(err==0) allocate(TR%FHatk(MAXQUAD,idum), stat=err)
      if(err==0) allocate(TR%GradFk(3,MAXQUAD,idum), stat=err)
      if(err==0) allocate(TR%HesFk(3,3,MAXQUAD,idum), stat=err)
      if(err==0) 
     &      allocate(TR%PhiF2D(SD%elNbFace,MAXNBELDOF,MAXQUAD),stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! MISE-A-JOURS DE LA PSEUDO-CONCENTRATION
      TR%maxIsoCoord = getMeshNbDOF(SD%MD, err)/3
      if(err==0) allocate(TR%ISOCoord(3,TR%maxIsoCoord), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      idum = getMeshNbNode(SD%MD,err)
      if(err==0) allocate(TR%SignedDist(idum), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      TR%eps      = eps
      TR%FDIFFTOL = FDIFFTOL

      TR%NbSolStar = getMeshNbDOF(SD%MD, err)
      if(err==0) allocate(TR%SOLSTAR(TR%NbSolStar), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! TERMES DE FORCES (SOURCES)  
      allocate(TR%ExtForcek(MAXQUAD), stat=err)
      if(err==0) allocate(TR%DExtForcek(MAXNBELDOF,MAXQUAD), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      err = OK()
      return
      end subroutine TransportInitialize
!======================================================================!
!                                                                      !
!======================================================================!         
      subroutine TransportFinalize(TR, SD, err)
      implicit none 
! ARGUMENTS
      type(TransportData), intent(inout)           :: TR
      type(SharedData), intent(in)                 :: SD
      integer, intent(out)                         :: err
      
! DESALLOCATION ET DECONNECTION
! ESPACE DE TRAVAIL 
      call TRResiduFinalize(TR%RW,err)
      
! INTERPOLANT
      if(getVarDOF(SD%ED, 'F1', err)>0)then
         call delNI(TR%FNI, err)
         call delNI(TR%FNI2D, err)
      endif
      
! COEFICIENTS
      deallocate(TR%F);            nullify(TR%F)
      deallocate(TR%dFdt);         nullify(TR%dFdt)    

! COEFFICIENTS DE QUANTITES RECONSTRUITES     
      deallocate(TR%FHat);         nullify(TR%FHat)
      deallocate(TR%GradFHat);     nullify(TR%GradFHat)
      deallocate(TR%HesFHat);      nullify(TR%HesFHat)
      
! QUANTITES INTERPOLEES
      deallocate(TR%Fk);           nullify(TR%Fk)
      deallocate(TR%dFkdT);        nullify(TR%dFkdT)
      deallocate(TR%FHatk);        nullify(TR%FHatk)
      deallocate(TR%GradFk);       nullify(TR%GradFk)
      deallocate(TR%HesFk);        nullify(TR%HesFk)
      deallocate(TR%PhiF2D);       nullify(TR%PhiF2D)

! MISE-A-JOURS DE LA PSEUDO-CONCENTRATION
      deallocate(TR%ISOCoord);      nullify(TR%ISOCoord)
      deallocate(TR%SignedDist);    nullify(TR%SignedDist)
      deallocate(TR%SOLSTAR);       nullify(TR%SOLSTAR)
          
! TERMES DE FORCES (SOURCES)
      deallocate(TR%ExtForcek);     nullify(TR%ExtForcek)
      deallocate(TR%DExtForcek);    nullify(TR%DExtForcek)
      
      err = OK()
      return
      end subroutine TransportFinalize
!======================================================================!
!                                                                      !
!======================================================================!       
      subroutine ElectroMagInitialize
     &  (
     &  EM, SD, Ohm, ExtForce, Mixed, Regul, eps, isDG, err
     &  )
      implicit none 
! ARGUMENTS
      type(ElectroMagData), intent(inout)          :: EM
      type(SharedData), intent(in)                 :: SD
      logical, intent(in)                          :: Ohm 
      logical, intent(in)                          :: ExtForce
      logical, intent(in)                          :: Mixed
      logical, intent(in)                          :: Regul
      double precision, intent(in)                 :: eps
      logical, intent(in)                          :: isDG 
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                      :: idum
      character(len=CST_BUFFLEN)                   :: from 
      character(len=CST_BUFFLEN)                   :: message 
      character(len=CST_BUFFLEN)                   :: PhiType
     
      from    = 'ElectroMagInitialize'
      message = ''

! INITIALISATION
      EM%Ohm      = Ohm
      EM%ExtForce = ExtForce
      EM%Mixed    = Mixed
      EM%Regul    = Regul
      EM%eps      = eps
      EM%isDG     = isDG 
      
! ESPACE DE TRAVAIL 
      call EMResiduInitialize(EM%RW,err)
     
! LE CHAMP MAGNETIQUE
! INTERPOLANT
      EM%nbPsiH = 0
      if(getVarDOF(SD%ED, 'H', err)>0)then
         PhiType = getVarInterpType(SD%ED,'H',err)
         call newVI(EM%HVI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         call newVI(EM%HVI2D,SD%Quad3D,SD%nbQuad2D,PhiType,err)
         EM%nbPsiH = getNbVI(EM%HVI)
      endif

! COEFFICIENTS
      allocate(EM%H(MAXNBELDOF),stat=err)
      if(err==0) allocate(EM%dHdT(MAXNBELDOF),stat=err)
      
! QUANTITES INTERPOLEES     
      if(err==0) allocate(EM%Hk(3,MAXQUAD),stat=err)
      if(err==0) allocate(EM%dHkdt(3,MAXQUAD),stat=err)
      if(err==0) allocate(EM%GradHk(3,3,MAXQUAD),stat=err)
      if(err==0) allocate(EM%CurlHk(3,MAXQUAD),stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! LES MULTIPLICATEURS DE LAGRANGE
! INTERPOLANT
      EM%nbPhiL = 0
      if(getVarDOF(SD%ED, 'L', err)>0)then
         PhiType = getVarInterpType(SD%ED,'L',err)
         call newNI(EM%LNI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         EM%nbPhiL = getNbNI(EM%LNI)
      endif

! COEFFICIENTS 
      allocate(EM%L(MAXNBELDOF),stat=err)

! POUR GALERKIN DISCONTINUE
! CHAMP MAGNETIQUE
! INTERPOLANT
      EM%nbPhiH = 0
      if(getVarDOF(SD%ED, 'H1', err)>0)then
         PhiType = getVarInterpType(SD%ED,'H1',err)
         call newNI(EM%HNI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         EM%nbPhiH = getNbNI(EM%HNI)
         call newNI(EM%HNI2D, SD%Quad3D, SD%nbQuad2D, PhiType, err)
      endif
      
! COEFFICIENTS     
      if(err==0) 
     &      allocate(EM%PhiH2D(SD%elNbFace,MAXNBELDOF,MAXQUAD),stat=err)
      if(err==0) 
     &    allocate(EM%PsiH2D(SD%elNbFace,MAXNBELDOF,3,MAXQUAD),stat=err)

! CHAMP ELECTRIQUE
! INTERPOLANT
      EM%nbPhiE = 0
      if(getVarDOF(SD%ED, 'E1', err)>0)then
         PhiType = getVarInterpType(SD%ED,'E1',err)
         call newNI(EM%ENI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         EM%nbPhiE = getNbNI(EM%ENI)
         call newNI(EM%ENI2D, SD%Quad3D, SD%nbQuad2D, PhiType, err)
      endif

! INTERPOLANT
      EM%nbPsiE = 0
      if(getVarDOF(SD%ED, 'E', err)>0)then
         PhiType = getVarInterpType(SD%ED,'E',err)
         call newVI(EM%EVI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         call newVI(EM%EVI2D, SD%Quad3D,SD%nbQuad2D,PhiType,err)
         EM%nbPsiE = getNbVI(EM%EVI)
      endif

      
! COEFFICIENTS      
      allocate(EM%E(MAXNBELDOF), stat=err)
      if(err==0) allocate(EM%dEdt(MAXNBELDOF), stat=err) 

      if(err==0) 
     &      allocate(EM%PhiE2D(SD%elNbFace,MAXNBELDOF,MAXQUAD),stat=err)
      if(err==0) 
     &    allocate(EM%PsiE2D(SD%elNbFace,MAXNBELDOF,3,MAXQUAD),stat=err)

! QUANTITES INTERPOLEES      
      if(err==0) allocate(EM%Ek(3,MAXQUAD), stat=err)
      if(err==0) allocate(EM%dEkdt(3,MAXQUAD), stat=err)
      if(err==0) allocate(EM%GradEk(3,3,MAXQUAD), stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

               
! PROPRIETES PHYSIQUES  
      idum = SD%nbFluid + 1
      if(err==0) allocate(EM%muk(MAXQUAD,idum), stat=err)
      if(err==0) allocate(EM%rhok(MAXQUAD,idum), stat=err)
      if(err==0) allocate(EM%drhok(MAXNBELDOF,MAXQUAD,idum), stat=err)
      if(err==0) 
     &        allocate(EM%muk2D(SD%elNbFace,MAXQUAD,idum),stat=err)
      if(err==0) 
     &        allocate(EM%rhok2D(SD%elNbFace,MAXQUAD,idum),stat=err)
      if(err==0) 
     &        allocate(EM%rhokStar2D(SD%elNbFace,MAXQUAD,idum),stat=err)
      
! TERMES DE FORCES (SOURCES) 
      if(err==0) allocate(EM%ExtForcek(3,MAXQUAD), stat=err)
      if(err==0) allocate(EM%DExtForcek(3,MAXNBELDOF,MAXQUAD), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
      
      err = OK()
      return 
      end subroutine ElectroMagInitialize
!======================================================================!
!                                                                      !
!======================================================================!       
      subroutine ElectroMagFinalize(EM, SD, err)
      implicit none 
! ARGUMENTS
      type(ElectroMagData), intent(inout)          :: EM
      type(SharedData), intent(in)                 :: SD
      integer, intent(out)                         :: err
      
! DESALLOCATION ET DECONNECTION
! ESPACE DE TRAVAIL 
      call EMResiduFinalize(EM%RW,err)
     
! LE CHAMP MAGNETIQUE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'H', err)>0)then
         call delVI(EM%HVI, err)
         call delVI(EM%HVI2D, err)
      endif
      
! COEFFICIENTS
      deallocate(EM%H);             nullify(EM%H)
      deallocate(EM%dHdT);          nullify(EM%dHdt)
      
! QUANTITES INTERPOLEES     
      deallocate(EM%Hk);            nullify(EM%Hk)
      deallocate(EM%dHkdt);         nullify(EM%dHkdt)
      deallocate(EM%GradHk);        nullify(EM%GradHk)
      deallocate(EM%CurlHk);        nullify(EM%CurlHk)
      
! LES MULTIPLICATEURS DE LAGRANGE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'L', err)>0)then
         call delNI(EM%LNI, err)
      endif

! COEFFICIENTS 
      deallocate(EM%L);             nullify(EM%L)

! GALERKIN DISCONTINUE     
! LE CHAMP MAGNETIQUE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'H1', err)>0)then
        call delNI(EM%HNI, err)
        call delNI(EM%HNI2D, err)
      endif
      
      deallocate(EM%PhiH2D);        nullify(EM%PhiH2D)
      deallocate(EM%PsiH2D);        nullify(EM%PsiH2D)  

! LE CHAMP ELECTRIQUE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'E1', err)>0)then
        call delNI(EM%ENI, err)
        call delNI(EM%ENI2D, err)
      endif
     
! INTERPOLANT
      if(getVarDOF(SD%ED, 'E', err)>0)then
         call delVI(EM%EVI, err)
         call delVI(EM%EVI2D, err)
      endif
      
! COEFFICIENTS
      deallocate(EM%E);             nullify(EM%E)
      deallocate(EM%dEdt);          nullify(EM%dEdt)
      
! QUANTITES INTERPOLEES     
      deallocate(EM%Ek);            nullify(EM%Ek)
      deallocate(EM%dEkdt);         nullify(EM%dEkdt)
      deallocate(EM%GradEk);        nullify(EM%GradEk)
      deallocate(EM%PhiE2D);        nullify(EM%PhiE2D)
      deallocate(EM%PsiE2D);        nullify(EM%PsiE2D)
               
! PROPRIETES PHYSIQUES  
      deallocate(EM%muk);           nullify(EM%muk)
      deallocate(EM%rhok);          nullify(EM%rhok)
      deallocate(EM%drhok);         nullify(EM%drhok)
      deallocate(EM%muk2D);         nullify(EM%muk2D)
      deallocate(EM%rhok2D);        nullify(EM%rhok2D)

      deallocate(EM%rhokStar2D);    nullify(EM%rhokStar2D)
      
! TERMES DE FORCES (SOURCES) 
      deallocate(EM%ExtForcek);     nullify(EM%ExtForcek)
      deallocate(EM%DExtForcek);    nullify(EM%DExtForcek)
      
      err = OK()
      return 
      end subroutine ElectroMagFinalize
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine PorousMediaInitialize(PM, SD, ExtForce, err)
      implicit none 
! ARGUMENTS
      type(PorousMediaData), intent(inout)         :: PM
      type(SharedData), intent(inout)              :: SD
      logical, intent(in)                          :: ExtForce
      integer, intent(out)                         :: err 
      

! VARIABLES
      integer                                      :: idum
      character(len=CST_BUFFLEN)                   :: from 
      character(len=CST_BUFFLEN)                   :: message 
      character(len=CST_BUFFLEN)                   :: PhiType

      from    = 'PorousMediaInitialize'
      message = ''
! INITIALISATION
      PM%ExtForce     = ExtForce

! ESPACE DE TRAVAIL 
      call PMResiduInitialize(PM%RW,err)
      
! CHAMP DE VITESSE
! INTERPOLANT
      PM%nbPsiU = 0
      if(getVarDOF(SD%ED, 'U', err)>0)then
         PhiType = getVarInterpType(SD%ED,'U',err)
         call newVI(PM%UVI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         PM%nbPsiU = getNbVI(PM%UVI)
         call newVI(PM%UVI2D, SD%Quad3D, SD%nbQuad2D, PhiType, err)
      endif
      
! COEFFICIENTS      
      allocate(PM%U(MAXNBELDOF), stat=err)

! QUANTITES INTERPOLEES      
      if(err==0) allocate(PM%Uk(3,MAXQUAD), stat=err)
      if(err==0) allocate(PM%GradUk(3,3,MAXQUAD), stat=err)
      if(err==0) allocate(PM%FaceUk(3,MAXQUAD,SD%elNbFace), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

! PRESSION
! INTERPOLANT
      PM%nbPhiP = 0
      if(getVarDOF(SD%ED, 'P', err)>0)then
         PhiType = getVarInterpType(SD%ED,'P',err)
         call newNI(PM%PNI, SD%Quad3D,SD%nbQuad3D,PhiType,err)
         PM%nbPhiP = getNbNI(PM%PNI)
      endif

! COEFFICIENTS
      allocate(PM%P(MAXNBELDOF), stat=err)
      
! QUANTITES INTERPOLEES
      if(err==0) allocate(PM%GradPk(3,MAXQUAD), stat=err)

! PROPRIETES PHYSIQUES    
      idum = SD%nbFluid
      if(err==0) allocate(PM%DiffCoeffk(MAXQUAD,idum), stat=err)
      if(err==0) 
     &       allocate(PM%dDiffCoeffk(MAXNBELDOF,MAXQUAD,idum), stat=err)
      if(err==0) allocate(PM%ReactCoeffk(MAXQUAD,idum), stat=err)
      if(err==0) 
     &      allocate(PM%dReactCoeffk(MAXNBELDOF,MAXQUAD,idum), stat=err)
      
      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif
            
! TERMES DE FORCES (SOURCES) 
      idum = MAX(SD%nbFluid, 1)

      allocate(PM%Forcek(MAXQUAD), stat=err)
      if(err==0) allocate(PM%DForcek(MAXNBELDOF,MAXQUAD), stat=err)

      if(err /= 0) then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err, from, message)
         return
      endif

      err = OK()
      return 
      end subroutine PorousMediaInitialize
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine PorousMediaFinalize(PM, SD, err)
      implicit none 
! ARGUMENTS
      type(PorousMediaData), intent(inout)         :: PM
      type(SharedData), intent(in)                 :: SD
      integer, intent(out)                         :: err 
      
! DESALLOCATION ET DECONNECTION 
! ESPACE DE TRAVAIL 
      call PMResiduFinalize(PM%RW,err)
      
! CHAMP DE VITESSE
! INTERPOLANT
      if(getVarDOF(SD%ED, 'U', err)>0)then
        call delVI(PM%UVI, err)
        call delVI(PM%UVI2D, err)
      endif
      
! COEFFICIENTS      
      deallocate(PM%U);                nullify(PM%U)

! QUANTITES INTERPOLEES      
      deallocate(PM%Uk);               nullify(PM%Uk)
      deallocate(PM%GradUk);           nullify(PM%GradUk)
      deallocate(PM%FaceUk);           nullify(PM%FaceUk)
! PRESSION
! INTERPOLANT
      if(getVarDOF(SD%ED, 'P', err)>0)then
         call delNI(PM%PNI, err)
      endif

! COEFFICIENTS
      deallocate(PM%P);                nullify(PM%P)
      
! QUANTITES INTERPOLEES
      deallocate(PM%GradPk);           nullify(PM%GradPk)
      
! PROPRIETES PHYSIQUES
      deallocate(PM%DiffCoeffk);       nullify(PM%DiffCoeffk)
      deallocate(PM%dDiffCoeffk);      nullify(PM%dDiffCoeffk)
      deallocate(PM%ReactCoeffk);      nullify(PM%ReactCoeffk)
      deallocate(PM%dReactCoeffk);     nullify(PM%dReactCoeffk)
            
! TERMES DE FORCES (SOURCES)  
      deallocate(PM%Forcek);        nullify(PM%Forcek)
      deallocate(PM%DForcek);       nullify(PM%DForcek)
      
      err = OK()
      return 
      end subroutine PorousMediaFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MultiPhysicsInitialize
     &  (
     &  MP, ED, MD, PD, TD, VD, QD, TSD,  
     & 
     &  Stokes, 
     &  FDConvection, FDViscoel, FDGravity, FDCentrifugal, FDCoriolis, 
     &  FDCapForce, FDLorentz, FDExtForce, FDBoussinesq, FDBoussRefTemp,
     &  FDVESUPG, FDVEDG, isDVESS, DVESSParam, FDVEModel, isConfLog,
     &  StabLC, StabLCParam,
     &  
     &  Heat, 
     &  HTConvection, HTViscDiss, HTJoule, HTExtForce, 
     &  
     &  Transport,
     &  TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL, TRDGSLType, TReps, 
     &  TRFDIFFTOL, TRrecovery, nbFluid,
     &  
     &  Maxwell, 
     &  EMOhm, EMExtForce, EMMixed, EMRegul, EMeps, EMDG,
     &  
     &  Darcy, PMExtForce, 
     &
     &  Unsteady, Turbulence, TurbViscMod, TurbViscCS, TurbViscDelta, 
     &  Adim, OptVar, PrecDeg, ProjDim, err
     &  )
      implicit none 
! ARGUMENTS
      type(MultiPhysicsData), intent(inout)        :: MP
      type(ElementData), pointer                   :: ED
      type(MeshData), pointer                      :: MD
      type(PhysicsData), pointer                   :: PD
      type(TurbulenceData), pointer                :: TD  
      type(ViscoelData), pointer                   :: VD
      type(QuadratureData), pointer                :: QD
      type(TimeSchemeData), pointer                :: TSD

      logical, intent(in)                          :: Stokes
      logical, intent(in)                          :: FDConvection
      logical, intent(in)                          :: FDViscoel
      logical, intent(in)                          :: FDGravity
      logical, intent(in)                          :: FDCentrifugal
      logical, intent(in)                          :: FDCoriolis
      logical, intent(in)                          :: FDCapForce
      logical, intent(in)                          :: FDLorentz
      logical, intent(in)                          :: FDExtForce
      logical, intent(in)                          :: FDBoussinesq
      double precision, intent(in)                 :: FDBoussRefTemp
      logical, intent(in)                          :: FDVESUPG
      logical, intent(in)                          :: FDVEDG 
      logical, intent(in)                          :: isDVESS 
      double precision, intent(in)                 :: DVESSParam
      character(len=*), intent(in)                 :: FDVEModel
      logical, intent(in)                          :: isConfLog
      logical, intent(in)                          :: StabLC
      double precision, intent(in)                 :: StabLCParam
      
      logical, intent(in)                          :: Heat
      logical, intent(in)                          :: HTConvection
      logical, intent(in)                          :: HTViscDiss
      logical, intent(in)                          :: HTJoule
      logical, intent(in)                          :: HTExtForce
      
      logical, intent(in)                          :: Transport
      logical, intent(in)                          :: TRExtForce
      logical, intent(in)                          :: TRMasse
      logical, intent(in)                          :: TRSUPG
      logical, intent(in)                          :: TRDG 
      logical, intent(in)                          :: TRDGSL 
      character(len=*), intent(in)                 :: TRDGSLType
      double precision, intent(in)                 :: TReps
      double precision, intent(in)                 :: TRFDIFFTOL
      character(len=*), intent(in)                 :: TRrecovery
      integer, intent(in)                          :: nbFluid
      
      logical, intent(in)                          :: Maxwell
      logical, intent(in)                          :: EMOhm 
      logical, intent(in)                          :: EMExtForce
      logical, intent(in)                          :: EMMixed
      logical, intent(in)                          :: EMRegul
      double precision, intent(in)                 :: EMeps
      logical, intent(in)                          :: EMDG 

      logical, intent(in)                          :: Darcy 
      logical, intent(in)                          :: PMExtForce
      
      logical, intent(in)                          :: Unsteady
      logical, intent(in)                          :: Turbulence
      character(len=*), intent(in)                 :: TurbViscMod
      double precision, intent(in)                 :: TurbViscCS
      double precision, intent(in)                 :: TurbViscDelta
      double precision, dimension(:), intent(in)   :: Adim
      logical, dimension(:), intent(in)            :: OptVar
      integer, intent(in)                          :: PrecDeg
      integer, intent(out)                         :: ProjDim
      integer, intent(out)                         :: err
     
     
! INITIALISATION 
      call SharedInitialize
     &  (
     &  MP%SD, ED, MD, PD, TD, VD, QD, TSD, Stokes, Heat, Transport, 
     &  Maxwell, Darcy, Unsteady, Turbulence, TurbViscMod, TurbViscCS, 
     &  TurbViscDelta, nbFluid, Adim, OptVar, PrecDeg, ProjDim, 
     &  FDVEModel, FDViscoel, err
     &  )

      call FluidDynInitialize
     &  (
     &  MP%FD, MP%SD, FDConvection, FDViscoel, FDGravity, FDCentrifugal,  
     &  FDCoriolis, FDCapForce, FDLorentz, FDExtForce, FDBoussinesq, 
     &  FDBoussRefTemp, FDVESUPG, FDVEDG, isDVESS, DVESSParam, 
     &  FDVEModel, isConfLog, StabLC, StabLCParam, err
     &  )
      if(err /= 0) return

      call HeatInitialize
     &  (
     &  MP%HT, MP%SD, HTConvection, HTViscDiss, HTJoule, HTExtForce, err
     &  )
      if(err /= 0) return

      call TransportInitialize
     &  (
     &  MP%TR, MP%SD, TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL,   
     &  TRDGSLType, TReps, TRFDIFFTOL, TRrecovery, err
     &  )
      if(err /= 0) return

      call ElectroMagInitialize
     &  (
     &  MP%EM, MP%SD, EMOhm, EMExtForce, EMMixed, EMRegul, EMeps, EMDG,
     &  err
     &  )

      if(err /= 0) return

      call PorousMediaInitialize(MP%PM, MP%SD, PMExtForce, err)
      if(err /= 0) return

! GESTION D'INITIALISATION
      MP%INITIALIZED = .true.

      err = OK()
      return 
      end subroutine MultiPhysicsInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMultiPhysicsInitialize(MP)
      implicit none
! ARGUMENT(S)
      type(MultiPhysicsData), intent(in)           :: MP

      isMultiPhysicsInitialize = MP%INITIALIZED
      return
      end function isMultiPhysicsInitialize     
!======================================================================!
!                                                                      !
!======================================================================!        
      subroutine MultiPhysicsFinalize(MP, err)
      implicit none 
! ARGUMENTS
      type(MultiPhysicsData), intent(inout)        :: MP
      integer, intent(out)                         :: err
         
! INITIALISATION
      call FluidDynFinalize(MP%FD, MP%SD,err)
      if(err /= 0) return
     
      call HeatFinalize(MP%HT, MP%SD,err)
      if(err /= 0) return
     
      call TransportFinalize(MP%TR, MP%SD,err)
      if(err /= 0) return
     
      call ElectroMagFinalize(MP%EM, MP%SD,err)
      if(err /= 0) return

      call PorousMediaFinalize(MP%PM, MP%SD, err)
      if(err /= 0) return
      
      call SharedFinalize(MP%SD, err)
      if(err /= 0) return
      
! GESTION D'INITIALISATION
      MP%INITIALIZED = .false.

      err = OK()
      return 
      end subroutine MultiPhysicsFinalize 
!======================================================================!
!                                                                      !
!======================================================================!
! 
!                 GESTION DE LA PSEUDO-CONCENTRATION                   !
! 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfUpdate(TR, SD, FID, SOL, mode, err, lbypass)
      implicit none 
! ARGUMENT(S)
      type(TransportData), intent(inout)           :: TR
      type(SharedData), intent(inout)              :: SD    
      double precision, dimension(:), intent(inout):: SOL
      integer, intent(in)                          :: mode
      integer, intent(in)                          :: FID
      integer, intent(out)                         :: err
      logical, optional, intent(in)                :: lbypass

! VARIABLE(S)
      integer                                   :: FnbDOF
      integer                                   :: nbNode
      integer, dimension(:), pointer            :: FNumbr     =>NULL()
      double precision, dimension(:,:), pointer :: Coord      =>NULL()
      integer                                   :: nbUnknown
      integer                                   :: i 
      integer                                   :: D
      double precision                          :: z
      double precision                          :: iso
      logical                                   :: bypass
      double precision                          :: Fi
      double precision                          :: FDIFF
      double precision                          :: ti, tf
      character(len=2)                          :: var
      integer                                   :: rank
      double precision                          :: tdum 

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''       
      
! INITIALISATION
      from = 'FreeSurfUpdate'
      
      if(FID==1)then 
         Var = 'F1'
      elseif(FID==2) then
         Var = 'F2'  
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,from)
         return
      endif
      
      call cpu_time(time=tdum)
      if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &      )
! VERIFICATIONS
      if(mode < 0 .or. mode >1)then
         err = DOMAIN_ERR()
         message = 'mode < 0 ou mode >1'
         call WriteErrMessage(err,from, message)
         return
      endif 
! CONTOUNEMENT DE LA STRUCTURE DE CONTROLE DE LA MISE-A-JOUR
      bypass = .false.
      if(present(lbypass)) bypass = lbypass
! ON RECCUPERE LA TABLE NUMER DE LA PSEUDO-CONCENTRATION
      call getMeshVarNumbr(SD%MD, var, FNumbr, err)

      FnbDOF  = getMeshVarNbDOF(SD%MD, var, err)

! ON VERIFIE SI LA VARIABLE EST DISCONTINUE AU SENS DE DG
      if(isMeshVarDisc(SD%MD,Var,err))then
        allocate(coord(3,FnbDOF),stat=err)
        call getMeshDCoord(SD%MD, coord, Var, err) 
! on prend pour acquis qu il y a autant de noeud que de DOF
            nbNode = FnbDOF 
      else
        call getMeshCoord(SD%MD, coord, err)
        nbNode   = getMeshNbNode(SD%MD, err)
      endif
      
      iso = getPseudoConcISO()
! ON FAIT APPEL ANN POUR FAIRE LE TRAVAIL 
      call signed_dist
     &   (
     &   TR%nbIsoCoord, TR%IsoCoord, nbNode, coord, TR%SignedDist, err
     &   )
      if(err /= 0)then 
         err = FAILURE()
         call WriteErrMessage(err,from ,'signed_dist')
         return
      endif

! ENFIN L'INITIALISATION DE F, EN PRENANT SOIN DE NE PAS ECRASER
! LES CONDITIONS LIMITES ET INITIALES.
      nbUnknown = getMeshVarNbUnknown(SD%MD,'',err)

! ANALYSE DE LA DEFORMATIONDE F
! L'ARGUMENT mode PERMET DE GERER LA MISE-A-JOUR DES CONDITIONS INITIALES
      FDIFF = 0.0d0
      do i = 1, FnbDOF
            Fi                = SOL(FNumbr(i))
            z                 = Fi - iso
            z                 = sign(TR%SignedDist(i), z)
            TR%SignedDist(i)  = PseudoConcentration(0,z,TR%eps)
            FDIFF             = MAX(FDIFF, ABS(Fi - TR%SignedDist(i)))
      enddo
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      if((.not. bypass) .and. (rank==0))then
         WRITE(IOS_STDOUT,'(a,E12.4)') "Diffusion de F      : ", FDIFF
      endif

! POSSIBILITE DE CHANGER LA TOLERANCE DYNAMIQUEMENT
      if((FDIFF > TR%FDIFFTOL) .or. bypass)then
         if((.not. bypass) .and. (rank==0))
     &      WRITE(IOS_STDOUT,'(A)') "Mise-a-jour de F"
     
         do i = 1, FnbDOF
            if(mode*FNumbr(i) <= nbUnknown)then
               SOL(FNumbr(i)) = TR%SignedDist(i)
            endif
         enddo
      endif

      call cpu_time(time=tdum)
      if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &      )
      if(IOS_STATISTICS .and. rank==0) 
     &  call runtime('Mise a jour de la surface libre', ti,tf)

      if(isMeshVarDisc(SD%MD,Var,err))then
            if(associated(coord)) deallocate(coord)
            nullify(coord)
      endif

      return
      end subroutine FreeSurfUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfInitialize(TR, SD, FID, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(TransportData), intent(inout)           :: TR
      type(SharedData), intent(inout)              :: SD 
      integer, intent(in)                          :: FID
      double precision, dimension(:), intent(in)   :: SOL
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: FnbDOF
      integer                                   :: nbNode
      integer, dimension(:), pointer            :: FNumbr     =>NULL()
      double precision, dimension(:,:), pointer :: Coord      =>NULL()
      integer                                   :: i 
      integer                                   :: j
      double precision                          :: z
      double precision                          :: iso
      double precision                          :: ti, tf
      character(len=2)                          :: var
      integer                                   :: rank
      double precision                          :: tdum

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = '' 
      
! INITIALISATION
      from = 'FreeSurfInitialize'
      
      if(FID==1)then 
         Var = 'F1'   
      elseif(FID==2) then
         Var = 'F2'      
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,from)
         return
      endif
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      
      call cpu_time(time=tdum)
      if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &      )
! ON RECCUPERE LA TABLE NUMER DE LA PSEUDO-CONCENTRATION
      call getMeshVarNumbr(SD%MD, var, FNumbr, err)
      FnbDOF   = getMeshVarNbDOF(SD%MD, var, err)

! ON VERIFIE SI LA VARIABLE EST DISCONTINUE AU SENS DE DG
      if(isMeshVarDisc(SD%MD,var,err))then
            allocate(coord(3,FnbDOF),stat=err)
            call getMeshDCoord(SD%MD, coord, Var, err) 
! on prend pour acquis qu il y a autant de noeud que de DOF             
            nbNode = FnbDOF 
      else
        call getMeshCoord(SD%MD, coord, err)
        nbNode   = getMeshNbNode(SD%MD, err)
      endif

      iso = getPseudoConcISO()

! ON FAIT APPEL ANN POUR FAIRE LE TRAVAIL 
      call signed_dist
     &   (
     &   TR%nbIsoCoord, TR%IsoCoord, nbNode, coord, TR%SignedDist, err
     &   )
      if(err /= 0)then 
         err = FAILURE()
         call WriteErrMessage(err,from ,'signed_dist')
         return
      endif

! ANALYSE DE LA DEFORMATIONDE F
! L'ARGUMENT mode PERMET DE GERER LA MISE-A-JOUR DES CONDITIONS INITIALES
      do i = 1, FnbDOF
         j = FNumbr(i)
         z = SOL(j) - iso
         z = sign(TR%SignedDist(i), z)
         TR%SOLSTAR(j) = PseudoConcentration(0,z,TR%eps)
      enddo
          
      call cpu_time(time=tdum)
      if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &      )
      if(IOS_STATISTICS  .and. rank==0) 
     &  call runtime('Initialisation de la surface libre', ti,tf)


      if(isMeshVarDisc(SD%MD,Var,err))then
            if(associated(coord)) deallocate(coord)
            nullify(coord)
      endif

      err = OK()
      return
      end subroutine FreeSurfInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FreeSurfLocalize(TR, SD, FID, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(TransportData), intent(inout)           :: TR
      type(SharedData), intent(inout)              :: SD 
      integer, intent(in)                          :: FID
      double precision, dimension(:), intent(in)   :: SOL
      integer                                      :: err

! CONSTANTE(S)
      integer, parameter                        :: ISOFILE   = 19
      integer, parameter                        :: NODEFILE  = 23
      integer, parameter                        :: SCRATCHFILE = 22

! VARIABLE(S)
      character(len=16)                         :: ISOFilename  = ""

      type(NodalInterp)                         :: FtNI

      integer                                   :: LBND
      integer                                   :: UBND

      double precision, dimension(:,:), pointer :: SCoord     =>NULL()
      integer                                   :: nbSNode
      integer, dimension(:,:), pointer          :: SConnect   =>NULL()
      integer                                   :: nbSElement 

      integer, dimension(:,:), pointer          :: elGraph
      integer                                   :: elNbEdge

      double precision, dimension(3)            :: ISOCoord

      integer                                   :: nbElement
      integer                                   :: nbNode

      type(EdgeGraph)                           :: G
      integer                                   :: nbEdge

      integer                                   :: e
      integer                                   :: k 
      integer                                   :: n 
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: v1
      integer                                   :: v2

      character(len=16)                         :: FPhiType

      double precision, dimension(3,2)          :: xt
      double precision, dimension(3)            :: dxtdt
      double precision                          :: t
      double precision                          :: tol
      double precision,dimension(2)             :: Ft
      double precision,dimension(2)             :: Fv1
      double precision,dimension(2)             :: Fv2
      double precision, dimension(3,2)          :: GradF
      double precision                          :: dFtdt
      double precision                          :: ISO

      logical                                   :: ISOSUP
      logical                                   :: ISOINF
      double precision, dimension(3)            :: ddum
      double precision                          :: ti, tf
      double precision                          :: dist
      character(len=2)                          :: Var
      
! POUR LES COMMUNICATIONS
      double precision, dimension(:,:), pointer :: GLB_ISO     => NULL()
      integer, dimension(:), pointer            :: OFFSET      => NULL()
      integer, dimension(:), pointer            :: NB_ISO      => NULL()
      integer                                   :: GLB_NB_ISO  = 0
      integer                                   :: rank
      integer                                   :: nbProc 
      integer                                   :: idum 
      double precision                          :: tdum
      
! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = '' 
      
! GESTION DU DEPASSEMENT DE MAXISOCOORD
      double precision, dimension(:,:), pointer :: ptrTmp       =>NULL()
      
! INITIALISATION
      from = 'FreeSurfLocalize'
      
      if(FID==1)then 
         Var = 'F1'   
      elseif(FID==2) then
         Var = 'F2'      
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,from)
         return
      endif
      
      call cpu_time(time=tdum)
      if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &      )
! RECCUPERATION DE DONNEES SUR L'ELEMENT DE REFERENCE
      elNbEdge = getElNbEdge(SD%ED, err)
      call getElEdgeGraph(SD%ED, elGraph, err)

      FPhiType = getNIType(TR%FNI)

      iso = getPseudoConcISO()
      
! RECUPERATION DE DONNEE DU MAILLAGE 
      nbNode = getMeshNbNode(SD%MD, err)

! RAFFINEMENT DE L'ELEMENT DE REFERENCE
! ATTENTION : LE LEVEL DOIT ETRE 1 OU 2. SINON BOUM!!!!!
! IL FAUDRA AUGMENTER LA CAPACITE DE TR%ISOCOORD...
      call RefineElement
     &  (
     &  SD%ED, TRLEVEL, SCoord, nbSNode, SConnect, nbSElement, err
     &  )
      if(err /= 0) return
! CONSTRUCTION DU GRAPHE DU RAFFINEMENT
      call NewEdgeGraph(G, nbSNode, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
         return
      endif

      do e = 1, nbSElement
         do i = 1, elNbEdge
            v1 = SConnect(elGraph(1,i),e)
            v2 = SConnect(elGraph(2,i),e)

            call addEdge(G, v1, v2, err)
         enddo
      enddo

      nbEdge = getGraphNbEdge(G)

! FONCTIONS D'INTERPOLATION
      call newNI(FtNI, SCoord(:,:), 1, FPhiType, err)


      TR%nbISOCoord = 0
      tol = 1.0d1*epsilon(1.0d0)

! CALCUL DES POINTS TELS QUE F - ISO = 0.0D0
! HYPOTHESES:
!            1) F EST CONTINUE SUR CHAQUE ELEMENT.
!            2) EPS > TAILLE DES ELEMENTS PRES DE L'INTERFACE.
!            3) SI F /= CTE SUR UNE ARRETE (V1,V2) ET QU'IL EXISTE X SUR
!               CELLE-CI TEL QUE F(X) - 1/2 = 0, ALORS CE 0 EST UNIQUE 
!               ET DE MULTIPLICITE 1.
!

! PARCOURS DE TOUS LES ELEMENTS
      nbElement = getMeshNbElement(SD%MD, err)
      do e = 1, nbElement
! ON VA CHERCHER LA NUMEROTATION LOCALE DE L'ELEMENT COURANT
         call getMeshElNumbr(SD%MD,e,SD%elNumbr, err)

! ON VA CHERCHER LES SOMMETS DE L'ELEMENT COURANT
         call getMeshElVertex(SD%MD,e,SD%elVert,err)

! POUR L'UTILISATION DU THEOREME DE LA VALEUR INTERMEDIAIRE
         ISOSUP = .false.
         ISOINF = .false.

! ACQUISITION DES COEFFICIENTS D'INTERPOLATION LOCAUX DE F
         call getElVarRange(SD%ED, var, LBND, UBND, err)
         do i = LBND, UBND
            j = SD%elNumbr(i)
            k = i - LBND + 1
            TR%F(k,FID) = SOL(j)


! POUR L'UTILISATION DU THEOREME DE LA VALEUR INTERMEDIAIRE
            if(TR%F(k,FID) <= ISO + tol) ISOINF = .true.
            if(TR%F(k,FID) >= ISO - tol) ISOSUP = .true.
         enddo

! SI ON NE PEUT PAS UTILISER LE THEOREME DE LA VALEUR INTERMEDIAIRE
! POUR GARANTIR LA PRESENCE D'UN ZERO, ON REJETTE L'ELEMENT.
         if(ISOINF .and. ISOSUP)then
! INITIALISATION DU PARCOURS DU GRAPHE DU RAFFINEMENT
            call POPEdgeInit(G,err)
            FPhiType = getNIType(TR%FNI)
! LE PARCOURS PROPREMENT DIT
            do k = 1, nbEdge
               call POPEdge(G,v1,v2,err)
! SOMMET 1
               xt(:,1) = SCoord(:,v1)

               call evalNI(FtNI, xt, 1, err)
               call InterpNI(FtNI, TR%F(:,FID),Fv1,err)
               Fv1(1) = Fv1(1) - iso

               if(ABS(Fv1(1)) <= tol)then
                  call El2ElK(SCoord(:,v1), SD%elVert, ISOCoord,err)

                  if(TR%nbISOCoord >= TR%maxIsoCoord) then 
                     allocate(ptrTmp(3,TR%maxIsoCoord+nbNode),stat=err)
                     if(err/=0)then
                        message = 'memoire insuffisante'
                        call WriteErrMessage(err,from, message)
                        return
                     endif
                     do i = 1, TR%maxIsoCoord
                        ptrTmp(:,i) = TR%IsoCoord(:,i)
                     enddo
                     deallocate(TR%IsoCoord)
                     TR%IsoCoord => ptrTmp
                     TR%maxIsoCoord = TR%maxIsoCoord+nbNode
                     nullify(ptrTmp)
                  endif 
 
! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT. 
                  dist = 1.0d0
                  i = 0
                  do while(dist > tol .and. i < TR%nbIsoCoord)
                     i = i + 1 
                     ddum(1) = abs(TR%IsoCoord(1,i)-ISOCoord(1))
                     if(ddum(1)<=tol)then
                        ddum(2:3)=abs(TR%IsoCoord(2:3,i)-ISOCoord(2:3))
                        dist = min(dist,maxval(ddum))
                     endif
                  enddo 
                  if(dist > tol)then
                     TR%nbISOCoord = TR%nbISOCoord + 1
                     TR%IsoCoord(1:3, TR%nbISOCoord) =
     &               (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                  endif
               endif 

! SOMMET 2
               xt(:,1) = SCoord(:,v2)
               call evalNI(FtNI, xt, 1, err)
               call InterpNI(FtNI, TR%F(:,FID),Fv2,err)
               Fv2(1) = Fv2(1) - iso

               if(ABS(Fv2(1)) <= tol)then
                  call El2ElK(SCoord(:,v2), SD%elVert, ISOCoord,err)

                  if(TR%nbISOCoord >= TR%maxIsoCoord) then 
                     allocate(ptrTmp(3,TR%maxIsoCoord+nbNode),stat=err)
                     if(err/=0)then
                        message = 'memoire insuffisante'
                        call WriteErrMessage(err,from, message)
                        return
                     endif
                     do i = 1, TR%maxIsoCoord
                        ptrTmp(:,i) = TR%IsoCoord(:,i)
                     enddo
                     deallocate(TR%IsoCoord)
                     TR%IsoCoord => ptrTmp
                     TR%maxIsoCoord = TR%maxIsoCoord+nbNode
                     nullify(ptrTmp)
                  endif
                  
! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT.
                  dist = 1.0d0
                  i = 0
                  do while(dist > tol .and. i < TR%nbIsoCoord)
                     i = i + 1 
                     ddum(1) = abs(TR%IsoCoord(1,i)-ISOCoord(1))
                     if(ddum(1)<=tol)then
                        ddum(2:3)=abs(TR%IsoCoord(2:3,i)-ISOCoord(2:3))
                        dist = min(dist,maxval(ddum))
                     endif
                  enddo 
                  if(dist > tol)then
                     TR%nbISOCoord = TR%nbISOCoord + 1
                     TR%IsoCoord(1:3, TR%nbISOCoord) =
     &               (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                  endif
               endif 

! ON UTILISE LE THEOREME DE LA VALEUR INTERMEDIAIRE.
               if(MIN(Fv1(1),Fv2(1))< tol .and. 
     &                          MAX(Fv1(1),Fv2(1))>tol)then
! MINI NEWTON
! INITIALISATION
                  n       = 0
                  t       = 0.5d0
                  xt(:,1) = (1.0d0-t)*SCoord(:,v1) + SCoord(:,v2)*t
                  dxtdt   = SCoord(:,v2) - SCoord(:,v1)

! EVALUATION DE Ft = F(xt) = F(t*v2 + (1-t)*v1)
                  call evalNI(FtNI, xt, 1, err)
                  call InterpNI(FtNI, TR%F(:,FID), Ft,err) 
                  Ft(1) = Ft(1) - ISO

                  do while(ABS(Ft(1)) > tol .and. n <= 10 .and. 
     &                     0.0d0 < t     .and. t < 1.0d0    )
                     n = n + 1

! EVALUATION DE GradF = (dFdx, dFdy, dFdz)^T
                     call EvalNIGrad(FtNI, xt, 1, err)
                     call InterpNIGrad(FtNI, TR%F(:,FID), GradF, err)

! EVALUATION DE dFtdt = <GradF, dxtdt> 
                     dFtdt = GradF(1,1)*dxtdt(1) +
     &                       GradF(2,1)*dxtdt(2) +
     &                       GradF(3,1)*dxtdt(3)

! PRECAUTION 
                     if(ABS(dFtdt) < 1.0d1*epsilon(1.0d0))then
                        dFtdt = sign(1.0d-8,dFtdt)
                     endif

! MISE-A-JOURS DE t 
                     t = t - Ft(1)/dFtdt

! MISE-A-JOURS DE xt
                     xt(:,1) = (1.0d0-t)*SCoord(:,v1) + SCoord(:,v2)*t

! EVALUATION DE Ft
                     call EvalNI(FtNI, xt, 1, err)
                     call InterpNI(FtNI, TR%F(:,FID),Ft,err)
                     Ft(1) = Ft(1) - iso
                  enddo

                  if(ABS(Ft(1)) <= tol .and. t > 0.0d0 .and. 
     &                         t < 1.0d0)then
                     call El2ElK(xt(:,1), SD%elVert, ISOCoord, err)

                     if(TR%nbISOCoord >= TR%maxIsoCoord) then 
                        allocate
     &                  (ptrTmp(3,TR%maxIsoCoord+nbNode),stat=err)
                        if(err/=0)then
                           message = 'memoire insuffisante'
                           call WriteErrMessage(err,from, message)
                           return
                        endif
                        do i = 1, TR%maxIsoCoord
                           ptrTmp(:,i) = TR%IsoCoord(:,i)
                        enddo
                        deallocate(TR%IsoCoord)
                        TR%IsoCoord => ptrTmp
                        TR%maxIsoCoord = TR%maxIsoCoord+nbNode
                        nullify(ptrTmp)
                     endif

! GESTION DES DOUBLONS, C'EST LOURD, MAIS JE N'AI PAS MIEUX POUR LE MOMENT. 
                     dist = 1.0d0
                     i = 0
                     do while(dist > tol .and. i < TR%nbIsoCoord)
                        i = i + 1 
                        ddum(1) = abs(TR%IsoCoord(1,i)-ISOCoord(1))
                        if(ddum(1)<=tol)then
                           ddum(2:3)=
     &                     abs(TR%IsoCoord(2:3,i)-ISOCoord(2:3))
                           dist = min(dist,maxval(ddum))
                        endif
                     enddo 
                     if(dist > tol)then
                        TR%nbISOCoord = TR%nbISOCoord + 1
                        TR%IsoCoord(1:3, TR%nbISOCoord) =
     &                  (/ISOCoord(1), ISOCoord(2), ISOCoord(3)/)
                     endif
                  endif
               endif
            enddo
         endif
      enddo     
      
! COMMUNICATION 
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      call MPI_COMM_SIZE(MPI_COMM_WORLD,nbProc,err)
      
      allocate(NB_ISO(nbProc),stat=err)
      if(err == 0) allocate(OFFSET(nbProc),stat=err)
      if(err/=0)then
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
         return
      endif
      
      call MPI_ALLGATHER
     &   (
     &   TR%nbISOCoord, 1, MPI_INT, NB_ISO, 1, MPI_INT, MPI_COMM_WORLD, 
     &   err
     &   )
     
! CALCUL DE LA TAILL DES COMMUNICARIONS ET DES "OFFSETS"
      GLB_NB_ISO = 0
      OFFSET(1)  = 0
      do i = 1, nbProc
         GLB_NB_ISO        = GLB_NB_ISO  + NB_ISO(i)
         NB_ISO(i)         = 3*NB_ISO(i)
         if(i>1) OFFSET(i) = OFFSET(i-1) + NB_ISO(i-1)
      enddo

! ALLOCATION DE LA TABLE ISOCOORD GLOBALE
      allocate(GLB_ISO(3,GLB_NB_ISO),stat=err)  
      if(err/=0)then
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
         return
      endif

      call MPI_ALLGATHERV
     &   (
     &   TR%IsoCoord, 3*TR%nbISOCoord, MPI_DOUBLE, GLB_ISO, NB_ISO, 
     &   OFFSET, MPI_DOUBLE, MPI_COMM_WORLD, err
     &   ) 

     
      deallocate(TR%IsoCoord)
      TR%IsoCoord => GLB_ISO
      nullify(GLB_ISO)
      
      TR%nbIsoCoord  = GLB_NB_ISO
      TR%maxIsoCoord = TR%nbIsoCoord
      
      call cpu_time(time=tdum)
      if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &      )
      if(IOS_STATISTICS .and. rank==0) 
     &  call runtime('Localisation de la surface libre', ti,tf)
     
! DESALLOCATION
      call delNI(FtNI,err)

      call delEdgeGraph(G,err)

      deallocate(SCoord)
      nullify(SCoord)

      deallocate(SConnect)
      nullify(SConnect)

      return
      end subroutine FreeSurfLocalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CapForceLinFitting(FD, TR, SD, FID, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(FluidDynData), intent(inout)            :: FD
      type(TransportData), intent(inout)           :: TR
      type(SharedData), intent(inout)              :: SD 
      integer, intent(in)                          :: FID
      double precision, dimension(:), intent(in)   :: SOL
      integer                                      :: err

! VARIABLE 
      double precision, dimension(:), pointer   :: Curv      => NULL()
      double precision, dimension(:,:), pointer :: SamplePt  => NULL()
      integer                                   :: nbElement
      integer                                   :: nbGeoNode
      integer                                   :: elNbVert
      integer                                   :: i
      integer                                   :: k
      integer                                   :: e
      double precision                          :: FBary
      double precision, dimension(3)            :: GradF
      double precision, dimension(3,3)          :: HesF
      type(NodalInterp)                         :: CurvNI
      double precision, dimension(:,:), pointer :: Phi
      integer                                   :: nbPhi
      character(len=16)                         :: PhiType
      double precision, dimension(3,2)          :: points
      double precision                          :: ISO
      integer                                   :: FnbDOF
      integer, dimension(:), pointer            :: FNumbr     =>NULL()
      double precision, dimension(4)            :: CC
      character(len=2)                          :: Var
      

! GESTION DES ERREURS
      character(len=CST_BUFFLEN)                :: message      = ''
      character(len=CST_BUFFLEN)                :: from         = ''  
      
! INITIALISATION
      from = 'CapForceLinFitting'
      
      if(FID==1)then 
         Var = 'F1'   
      elseif(FID==2) then
         Var = 'F2'      
      else
         err = DOMAIN_ERR()
         call WriteErrMessage(err,from)
         return
      endif
      
! CONSTRUCTION DE F
      call FreeSurfLocalize(TR, SD, FID, SOL, err)

      call FreeSurfInitialize(TR, SD, FID, SOL, err)
      
! SI IL N'Y A PAS DE TENSION SUPERFICIELLE
      if(.not. FD%CapForce)then
         err = OK()
         return
      endif

! RECCUPERATION DES INFOS NECESSAIRES
      nbElement = getMeshNbElement(SD%MD,err)
      nbGeoNode = getMeshNbGeoNode(SD%MD,err)
      elNbVert  = getElNbVert(SD%ED,err)
      PhiType   = getNIType(TR%FNI)
      ISO       = getPseudoConcISO()

! ON RECCUPERE LA TABLE NUMER DE LA PSEUDO-CONCENTRATION
      call getMeshVarNumbr(SD%MD, var, FNumbr, err)
      FnbDOF  = getMeshVarNbDOF(SD%MD, var, err)

! ALLOCATION 
      if(err==0) allocate(Curv(nbElement), stat=err)
      if(err==0) allocate(SamplePt(3,nbElement),stat=err)
      if(err /= OK())then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
      endif

! RECONSTRUCTION DES DERIVEES A PARTIR DE F
      call LinearDerivativeRecovery
     & (
     & SD%QD, SD%MD,SD%ED,var,TR%recovery,TR%SOLSTAR, 
     & TR%GradFHat(:,:,FID), TR%HesFHat(:,:,:,FID), err
     & )

! ON PASSE EN LINEAIRE
! EVALUATION DE PHI AU BARYCENTRE DE L'ELEMENT DE REFERENCE
      points(:,1) = getElBarycenter(SD%ED, err)
      if(err==OK()) call NewNI(CurvNI,points,1,'P1LAGR',err)
      if(err /= OK())then 
         err = MEMORY_ERR()
         message = 'memoire insuffisante'
         call WriteErrMessage(err,from, message)
      endif
      

! REGRESSION LINEAIRE DE LA COURBURE
      do e = 1, nbElement
         call getMeshElVertInd(SD%MD, e, SD%elVertInd, err)
         GradF = 0.0d0
         HesF  = 0.0d0
         
! POINT D'ECHANTILLONNAGE SUR L'ELEMENT DE REFERENCE      
!          call ConvexCombination(4,CC)
!          points(1:3,1) = (/0.0d0,0.0d0,0.0d0/)*CC(1)
!      &                 + (/1.0d0,0.0d0,0.0d0/)*CC(2)
!      &                 + (/0.0d0,1.0d0,0.0d0/)*CC(3)
!      &                 + (/0.0d0,0.0d0,1.0d0/)*CC(4)         

! PREPARATION DE L'INTERPOLANT     
         call evalNI(CurvNI, points, 1, err)
         call getNI(CurvNI, Phi, err)
         nbPhi = getNbNI(CurvNI)
         
! EVALUATION DES DERIVEES AU BARYCENTRE (A LA MAIN)
         do i = 1, nbPhi
            k = SD%elVertInd(i)
            GradF = GradF + TR%GradFHat(:,k,FID)*Phi(i,1)
            HesF  = HesF  + TR%HesFHat(:,:,k,FID)*Phi(i,1)
         enddo

         Curv(e) = Curvature(GradF, HesF, TR%eps)

! POINT D'ECHANTILLONNAGE SUR L'ELEMENT COURANT
         call getMeshElVertex(SD%MD, e, SD%elVert, err)
         call El2ElK(points(:,1), SD%elVert, SamplePt(:,e), err)   
      enddo 

      call LinearRegression
     &   (
     &   SD%MD,SD%ED,Curv,SamplePt,FD%kappa(:,FID),err
     &   )

! EVALUATION DE LA FORCE CAPILLAIRE 
! NOTE : SEULEMENT GAMMA CONSTANT EST GERE
      call SurfaceTension(SD%PD,SD%nbQuad3D,FID,1,FD%gammak(:,FID),err)
      do i = 1, nbGeoNode
         FD%CapForceGeoCoef(1:3,i,FID) = 
     &   FD%gammak(1,FID)*FD%kappa(i,FID)*
     &   TR%GradFHat(1:3,i,FID)*DeltaDirac()
      enddo

! LIBERATION DE LA MEMOIRE
      deallocate(Curv)
      nullify(Curv)

      deallocate(SamplePt)
      nullify(SamplePt)

      call delNI(CurvNI,err)
      
      err = OK()
      return
      end subroutine CapForceLinFitting       
!======================================================================!
!                                                                      !
!======================================================================!

!                     SOUS ASSEMBLAGES DIVERS                          !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DirCndAssembly
     &  (
     &  SD, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)              :: SD
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat      
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0

      integer, dimension(:), pointer            :: DNumbr      => NULL()
      integer                                   :: DnbDOF 

      integer, dimension(:), pointer            :: U1numbr     => NULL()
      integer                                   :: U1nbDOF 

      integer, dimension(:), pointer            :: U2numbr     => NULL()
      integer                                   :: U2nbDOF 

      integer, dimension(:), pointer            :: U3numbr     => NULL()
      integer                                   :: U3nbDOF 
      
      double precision, dimension(:,:), pointer :: DirCndCoord => NULL()
      double precision, dimension(:,:), pointer :: DirCndNormal=> NULL()
      integer, dimension(:), pointer            :: DirCndTag   => NULL()
      integer, dimension(:), pointer            :: DirCndNodeNb=> NULL()

      integer                                   :: AMatDim     = 0

      integer                                   :: idum
      integer                                   :: tag
      integer                                   :: nodeNb
      double precision                          :: Q
      double precision, dimension(3)            :: Nx
      double precision, dimension(3)            :: x
      logical                                   :: LOZ


! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE FluidEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(SD%MD,'',err)
      AMatDim = getColDim(AMat)

      DnbDOF = getMeshVarNbDOF(SD%MD, 'D', err)
      call getMeshVarNumbr(SD%MD, 'D', DNumbr, err)

      U1nbDOF = getMeshVarNbDOF(SD%MD, 'U1', err)
      call getMeshVarNumbr(SD%MD, 'U1', U1numbr, err)

      U2nbDOF = getMeshVarNbDOF(SD%MD, 'U2', err)
      call getMeshVarNumbr(SD%MD, 'U2', U2numbr, err)

      U3nbDOF = getMeshVarNbDOF(SD%MD, 'U3', err)
      call getMeshVarNumbr(SD%MD, 'U3', U3numbr, err)
      
      call getMeshDirCndCoord(SD%MD, DirCndCoord, err)
      call getMeshDirCndNormal(SD%MD, DirCndNormal, err)
      call getMeshDirCndTag(SD%MD, DirCndTag, err)
      call getMeshDirCndNodeNb(SD%MD, DirCndNodeNb, err)

! ASSEMBLAGE
      do i = 1, DnbDOF
         x      = DirCndCoord(1:3,i)
         tag    = DirCndTag(i)
         NodeNb = DirCndNodeNb(i)
         Nx     = DirCndNormal(1:3,i)
         
! AQCUISITION DES PARAMETRES DE LA CONTRAINTE
         Q = DirectionalCondition(tag, x, time, Nx, idum)

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = DNumbr(i)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Q

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         LOZ = .true.  ! POUR LA DETECTION DES LIGNES DE ZEROS

! COMPOSANTE U
         numj = U1numbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(1)/=0.0D0) LOZ = .false.
            
            if(buildMat)then
               call addMat(AMat, pnumi, pnumj, nx(1), err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, nx(1), err)
               if(err /= OK()) stop
            endif 

            RHS(pnumj) = RHS(pnumj) - SOL(numi)*nx(1)
         endif

         RHS(pnumi) = RHS(pnumi) - SOL(numj)*nx(1)

! COMPOSANTE V
         numj = U2numbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(2)/=0.0D0) LOZ = .false.
            
            if(buildMat)then
               call addMat(AMat, pnumi, pnumj, nx(2), err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, nx(2), err)
               if(err /= OK()) stop
            endif

            RHS(pnumj) = RHS(pnumj) - SOL(numi)*nx(2)            
         endif
         RHS(pnumi) = RHS(pnumi) - SOL(numj)*nx(2)

! COMPOSANTE W
         numj = U3numbr(nodeNb)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)

            if(nx(3)/=0.0D0) LOZ = .false.
            
            if(buildMat)then
               call addMat(AMat, pnumi, pnumj, nx(3), err)
               if(err /= OK()) stop
               
               call addMat(AMat, pnumj, pnumi, nx(3), err)
               if(err /= OK()) stop
            endif

            RHS(pnumj) = RHS(pnumj) - SOL(numi)*nx(3)            
         endif
         RHS(pnumi) = RHS(pnumi) - SOL(numj)*nx(3)         

         if(LOZ)then
            if(buildMat)then
               call addMat(AMat, pnumi, pnumi, 1.0d0, err)
               if(err /= OK()) stop
            endif
            
            RHS(pnumi) = 0.0d0
         endif
      enddo 
      
      nullify(DirCndCoord)
      nullify(DirCndNodeNb)
      nullify(DirCndTag)
      nullify(DirCndNormal)

      err = OK()
      return
      end subroutine DirCndAssembly   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FrictionAssembly
     &  (
     &  SD, FD, TR, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)              :: SD
      type(FluidDynData), intent(inout)            :: FD
      type(TransportData), intent(inout)           :: TR
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat      
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0
      integer                                   :: m            = 0
      integer                                   :: idum
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0
      
      integer, dimension(5)                     :: FData       = 0
      
      integer, dimension(16)                    :: U1ElNumbr     
      integer, dimension(16)                    :: U2ElNumbr     
      integer, dimension(16)                    :: U3ElNumbr    
      
      integer                                   :: FnbData
      integer,dimension(:),pointer              :: FrictionData =>NULL()
      integer,dimension(:),pointer              :: FrictionDOF  =>NULL()
      
      type(NodalInterp)                         :: FNI
      type(NodalInterp)                         :: UNI
      
      
      double precision, dimension(:,:), pointer :: PhiU        => NULL()
      double precision, dimension(:), pointer   :: PhiUPhiU    => NULL()
      integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
      double precision, dimension(3,3)          :: triaVert
      double precision, dimension(3,4)          :: tetraVert
      double precision                          :: AreaJac
      integer                                   :: AMatDim     = 0

      integer                                   :: flag
      integer                                   :: tag
      integer                                   :: e
      integer                                   :: elTag
      integer                                   :: nbPhiU
      double precision, dimension(3,3)          :: base
      double precision, dimension(3)            :: x
      double precision                          :: invAlpha
      double precision                          :: beta
      double precision                          :: gamma
      double precision                          :: Friction
      character(len=16)                         :: FPhiType
      character(len=16)                         :: UPhiType
      character(len=2)                          :: var


! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE IDEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(SD%MD,'',err)
      AMatDim = getColDim(AMat)

      FnbData = getMeshFrictionNbData(SD%MD, err)

      call getMeshCoord(SD%MD, Coord, err)
      call getMeshSurfElTag(SD%MD, SurfElTag, err)
      
      call getMeshFrictionData(SD%MD, FrictionData, err)
      call getMeshFrictionDOF(SD%MD, FrictionDOF, err)
      
      allocate(Quad2D3D(3,SD%nbQuad2D), stat=err)
      
      UPhiType = getNIType(FD%UNI)
      call newNI(UNI, Quad2D3D, SD%nbQuad2D, UPhiType, err)
      nbPhiU = getNbNi(UNI)
      
      if(getVarDOF(SD%ED,'F1',err)>0)then
         FPhiType = getNIType(TR%FNI)    
         call newNI(FNI, Quad2D3D, SD%nbQuad2D, FPhiType, err)
      endif
      
      if(err == 0) allocate(PhiUPhiU(nbPhiU), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DebitAssembly')
         return
      endif
      
! ASSEMBLAGE
      do n = 1, FnbData
         FData = SurfElTag(1:5,FrictionData(n))
         triaVert(:,1) = Coord(:,FData(1))
         triaVert(:,2) = Coord(:,FData(2))
         triaVert(:,3) = Coord(:,FData(3))
         e    = FData(4)
         tag  = FData(5)
         m    = FrictionDOF(n)
         
! ON VA CHERCHER LES SOMMETS DE L'ELEMENT COURANT
         call getMeshElVertex(SD%MD,e,SD%elVert,err)
         call getMeshElNumbr(SD%MD,e,SD%elNumbr, err)
         
         call getMeshVarElNumbr(SD%MD,e,'U1',U1ElNumbr, err)
         call getMeshVarElNumbr(SD%MD,e,'U2',U2ElNumbr, err)
         call getMeshVarElNumbr(SD%MD,e,'U3',U3ElNumbr, err)
         
! PREPARATION DE L'INTEGRATION
         tetraVert = SD%elVert(1:3,1:4)
         AreaJac   = AreaJacobian(triaVert)
         x         = (tetraVert(1:3,1) 
     &             +  tetraVert(1:3,2)
     &             +  tetraVert(1:3,3))/3.0d0

! TRANSFERE DES POINTS DE GAUSS DU TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   SD%Quad2D, SD%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &   )

! LA VITESSE
         call evalNI(UNI, Quad2D3D, SD%nbQuad2D, err)
         call getNI(UNI, PhiU, err)
         
! LA OU LES PSEUDO-CONCENTRATION(S)         
         if(getVarDOF(SD%ED,'F1',err)>0)then
            call evalNI(FNI, Quad2D3D, SD%nbQuad2D, err)
! LES COEFFICIENTS
            do i = 1, MAX(SD%nbFluid - 1,1)
               var = 'F1'
               if(i == 2) var = 'F2'

               call getElVarCoef
     &              (
     &              SD%ED,var,SD%elNumbr,TR%SOLSTAR,TR%Fhat(:,i),err
     &              )
               call InterpNI(FNI, TR%Fhat(:,i),TR%FHatk(:,i),err)
            enddo
         endif
  
! PROPRIETES PHYSIQUES
         ElTag = getMeshElTag(SD%MD,e,err)       
         do i = 1, SD%nbFluid
            call Density(SD%PD,SD%nbQuad2D,i,ElTag,FD%rhok(:,i),err)
         enddo
         
         if(SD%nbFluid > 1)then
            idum = SD%nbFluid - 1
            call PseudoConcMerge(SD%nbQuad2D, TR%FHatk, idum, FD%rhok)
         endif

! AQCUISITION DES PARAMETRES DE LA CONTRAINTE
         call FrictionCondition
     &        (
     &        tag, x, time, base, invAlpha, beta, gamma, flag
     &        )
         
! INTEGRATION         
         PhiUPhiU = 0.0d0
         do k = 1, SD%nbQuad2D
            PhiUPhiU(1:nbPhiU) = PhiUPhiU(1:nbPhiU)
     &                         + PhiU(m,k)*PhiU(1:nbPhiU,k)
     &                         * SD%Weight2D(k)*FD%rhok(k,1)
         enddo
         PhiUPhiU(1:nbPhiU) = PhiUPhiU(1:nbPhiU)*AreaJac   
         
! IMPOSITION DES CONDITIONS DE FRICTION         
! COMPOSANTE U
         numj = U1ElNumbr(m)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)
            
! FONCTIONS TESTS DE U1            
            do i = 1, nbPhiU
               numi = U1ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,1)*base(1,1)
     &                     +  beta    *base(2,1)*base(2,1)
     &                     +  gamma   *base(3,1)*base(3,1))*PhiUPhiU(i)
                  
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
               
! FONCTIONS TESTS DE U2               
               numi = U2ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,1)*base(1,2)
     &                     +  beta    *base(2,1)*base(2,2)
     &                     +  gamma   *base(3,1)*base(3,2))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
               
! FONCTIONS TESTS DE U3               
               numi = U3ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,1)*base(1,3)
     &                     +  beta    *base(2,1)*base(2,3)
     &                     +  gamma   *base(3,1)*base(3,3))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
            enddo
         endif
 
! COMPOSANTE V
         numj = U2ElNumbr(m)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)
            
! FONCTIONS TESTS DE U1            
            do i = 1, nbPhiU
               numi = U1ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,2)*base(1,1)
     &                     +  beta    *base(2,2)*base(2,1)
     &                     +  gamma   *base(3,2)*base(3,1))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
               
! FONCTIONS TESTS DE U2               
               numi = U2ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,2)*base(1,2)
     &                     +  beta    *base(2,2)*base(2,2)
     &                     +  gamma   *base(3,2)*base(3,2))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
               
! FONCTIONS TESTS DE U3               
               numi = U3ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,2)*base(1,3)
     &                     +  beta    *base(2,2)*base(2,3)
     &                     +  gamma   *base(3,2)*base(3,3))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
            enddo
         endif

! COMPOSANTE W
         numj = U3ElNumbr(m)
         if(numj <= AMatDim)then
            pnumj = PERM(numj)
            
! FONCTIONS TESTS DE U1            
            do i = 1, nbPhiU
               numi = U1ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,3)*base(1,1)
     &                     +  beta    *base(2,3)*base(2,1)
     &                     +  gamma   *base(3,3)*base(3,1))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
               
! FONCTIONS TESTS DE U2               
               numi = U2ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,3)*base(1,2)
     &                     +  beta    *base(2,3)*base(2,2)
     &                     +  gamma   *base(3,3)*base(3,2))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
               
! FONCTIONS TESTS DE U3               
               numi = U3ElNumbr(i)
               if(numi <= AMatDim)then 
                  pnumi = PERM(numi)

                  friction = (invAlpha*base(1,3)*base(1,3)
     &                     +  beta    *base(2,3)*base(2,3)
     &                     +  gamma   *base(3,3)*base(3,3))*PhiUPhiU(i)
! AJOUT A LA MATRICE
                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, friction, err)
                     if(err /= OK()) stop
                  endif 
                  RHS(pnumi) = RHS(pnumi) - SOL(numj)*friction
               endif
            enddo
         endif
      enddo 
      
      nullify(FrictionData)
      nullify(FrictionDOF)
      
      deallocate(Quad2D3D)
      nullify(Quad2D3D)

      deallocate(PhiUPhiU)
      nullify(PhiUPhiU)
      
      call delNI(UNI,err)
      if(getVarDOF(SD%ED,'F1',err)>0) call delNI(FNI,err)
      
      err = OK()
      return
      end subroutine FrictionAssembly
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DebitAssembly
     &  (
     &  SD, FD, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)              :: SD
      type(FluidDynData), intent(inout)            :: FD
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat      
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: e            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0
      integer                                   :: idum

      integer, dimension(5)                     :: QData       = 0
      integer, dimension(:), pointer            :: QNumbr      => NULL()
      integer, dimension(:), pointer            :: QFlag       => NULL()
      integer                                   :: QNbNode     = 0 
      integer                                   :: QNbData     = 0

      integer                                   :: AMatDim     = 0
      
      integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
      integer, dimension(:), pointer            :: QDataList   => NULL()

      double precision, dimension(:,:), pointer :: PhiU        => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
      double precision, dimension(:,:), pointer :: NxPhiU      => NULL()
      double precision, dimension(3,3)          :: triaVert
      double precision, dimension(3,4)          :: tetraVert
      double precision                          :: AreaJac
      character(len=16)                         :: UPhiType
      integer                                   :: degU
      integer                                   :: nbPhiU
      integer                                   :: tag
      integer                                   :: flag
      double precision                          :: Qx
      double precision, dimension(16)           :: Q
      double precision, dimension(3)            :: Nx

      type(NodalInterp)                         :: UNI2D
      
      integer, dimension(:), pointer            :: WEIGHT
      integer, dimension(:), pointer            :: SHARE_PART
      integer                                   :: NB_SHARE
      
! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE FluidEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(SD%MD,'',err)
      AMatDim    = getColDim(AMat)
      QNbNode    = getMeshVarNbDOF(SD%MD, 'Q', err)
      QNbData    = GetMeshDebitNbData(SD%MD)

      call getMeshVarNumbr(SD%MD, 'Q', QNumbr, err)
      call getMeshCoord(SD%MD, Coord, err)
      
      call getMeshSurfElTag(SD%MD, SurfElTag, err)
      call getMeshDebitData(SD%MD, QDataList, err)
      call getMeshDebitFlag(SD%MD, QFlag, err)

! ALLOCATION
      UPhiType = getNIType(FD%UNI)
      nbPhiU   = getNbNi(FD%UNI)

      allocate(Quad2D3D(3,SD%nbQuad2D), stat=err)
      if(err == 0) call newNI(UNI2D,Quad2D3D,SD%nbQuad2D,UPhiType, err) 

      if(err == 0) allocate(NxPhiU(nbPhiU,3), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DebitAssembly')
         return
      endif
      
! TABLE DE COMMUNICATIONS
      call getMeshCommTbl
     &   (
     &   SD%MD, WEIGHT, SHARE_PART, NB_SHARE, err
     &   )

      Q      = 0.0d0
      
      do m = 1, QNbData
! LECTURE DES DONNEES 
         QData = SurfElTag(1:5,QDataList(m))
         triaVert(:,1) = Coord(:,QData(1))
         triaVert(:,2) = Coord(:,QData(2))
         triaVert(:,3) = Coord(:,QData(3))
         e    = QData(4)
         tag  = QData(5)
         flag = QFlag(m)

! RECCUPERATION DES INFORMATIONS DE L'ELEMENT E
         call getMeshElNumbr(SD%MD, e, SD%elNumbr, err)
         call getMeshElVertex(SD%MD, e, SD%elVert, err)

! PREPARATION DE L'INTEGRATION
         tetraVert = SD%elVert(1:3,1:4)
         AreaJac   = AreaJacobian(triaVert)

! TRANSFERE DES POINTS DE GAUSS DU TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   SD%Quad2D, SD%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &   )

         call evalNI(UNI2D, Quad2D3D, SD%nbQuad2D, err)
         call getNI(UNI2D, PhiU, err)

         Qx = Debit(tag, time, Nx, idum)
         Q(flag) = Qx

! INTEGRATION
         NxPhiU = 0.0d0
         do k = 1, SD%nbQuad2D
            NxPhiU(1:nbPhiU,1) = NxPhiU(1:nbPhiU,1)
     &                         + Nx(1)*PhiU(1:nbPhiU,k)*SD%Weight2D(k)

            NxPhiU(1:nbPhiU,2) = NxPhiU(1:nbPhiU,2)
     &                         + Nx(2)*PhiU(1:nbPhiU,k)*SD%Weight2D(k)

            NxPhiU(1:nbPhiU,3) = NxPhiU(1:nbPhiU,3)
     &                         + Nx(3)*PhiU(1:nbPhiU,k)*SD%Weight2D(k)
         enddo
         NxPhiU(1:nbPhiU,:) = NxPhiU(1:nbPhiU,:)*AreaJac 

! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = QNumbr(flag)
         pnumi = PERM(numi)

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         do n = 1, nbPhiU
            do i = 1, 3
               numj  = SD%elNumbr((i-1)*nbPhiU + n)

               if(numj <= AMatDim)then
                  pnumj = PERM(numj)

                  if(buildMat)then
                     call addMat(AMat, pnumi, pnumj, NxPhiU(n,i), err)
                     if(err /= OK()) stop
                     
                     call addMat(AMat, pnumj, pnumi, NxPhiU(n,i), err)
                     if(err /= OK()) stop
                  endif

                  RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxPhiU(n,i)
               endif
               RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxPhiU(n,i)
            enddo
         enddo         
      enddo 
      
      SD%debit = 0.0d0
      do m = 1, QNbNode
! IMPOSITION DES DEBITS
         numi  = QNumbr(m)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Q(m)/WEIGHT(pnumi)
         SD%debit   = SD%debit   + Q(m)/WEIGHT(pnumi)
      enddo

      deallocate(Quad2D3D)
      nullify(Quad2D3D)

      deallocate(NxPhiU)
      nullify(NxPhiU)

      call delNI(UNI2D, err)

      err = OK()
      return
      end subroutine DebitAssembly       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CurrentAssembly
     &  (
     &  SD, EM, time, SOL, buildMat, PERM, AMat, PMat, RHS, err)
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)              :: SD
      type(ElectroMagData), intent(inout)          :: EM
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i            = 0
      integer                                   :: idum         = 0 
      integer                                   :: e            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: pnumi        = 0
      integer                                   :: pnumj        = 0

      integer, dimension(5)                     :: Fluidata       = 0
      integer, dimension(:), pointer            :: INumbr      => NULL()
      integer                                   :: INbNode     = 0 
      integer                                   :: INbData     = 0
      integer                                   :: elNbEdge    = 0

      integer                                   :: AMatDim     = 0
      
      integer, dimension(:,:), pointer          :: SurfElTag   => NULL()
      integer, dimension(:), pointer            :: IDataList   => NULL()
      integer, dimension(:), pointer            :: IFlag       => NULL()

      type(VectInterp)                          :: HVI
      double precision,dimension(:,:,:),pointer :: BkCurlPsiH  => NULL()
      double precision, dimension(:,:), pointer :: Coord       => NULL()
      double precision, dimension(:,:), pointer :: Quad2D3D    => NULL()
      double precision, dimension(:), pointer   :: NxCurlH     => NULL()
      double precision, dimension(3,3)          :: triaVert
      double precision, dimension(3,4)          :: tetraVert
      double precision                          :: AreaJac
      double precision                          :: jac
      character(len=16)                         :: HPsiType
      integer                                   :: nbPsiH
      integer                                   :: tag
      integer                                   :: flag
      double precision                          :: Ix
      double precision, dimension(16)           :: Ic
      double precision, dimension(3)            :: Nx
      
      integer, dimension(:), pointer            :: WEIGHT
      integer, dimension(:), pointer            :: SHARE_PART
      integer                                   :: NB_SHARE

! CE N'EST PAS SUPER SEXY, MAIS C'EST LA MEILLEURE FluidEE QUE J'AI POUR 
! LE MOMENT.

! AJOUT DES TERMES LIES AUX MULTIPLICATEURS DE LAGRANGE DANS LA MATRICE 
! GLOBALE.

! RECCUPERATION DE DONNEES DU MAILLAGE
!       nbUnknown  = getMeshVarNbUnknown(SD%MD,'',err)
      AMatDim    = getColDim(AMat)
      INbNode    = getMeshVarNbDOF(SD%MD, 'I', err)
      INbData    = GetMeshCurrentNbData(SD%MD)

      call getMeshVarNumbr(SD%MD, 'I', INumbr, err)
      call getMeshCoord(SD%MD, Coord, err)
      
      call getMeshSurfElTag(SD%MD, SurfElTag, err)
      call getMeshCurrentData(SD%MD, IDataList, err)
      call getMeshCurrentFlag(SD%MD, IFlag, err)

! ALLOCATION
      HPsiType = getVarInterpType(SD%ED,'H',err)

      allocate(Quad2D3D(3,SD%nbQuad2D), stat=err)
      if(err==0) call newVI(HVI, Quad2D3D, SD%nbQuad2D, HPsiType, err)
      nbPsiH = getNbVI(HVI)
      
      if(err == 0) allocate(NxCurlH(nbPsiH), stat=err)
      if(err/=0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'CurrentAssembly')
         return
      endif
      
! TABLE DE COMMUNICATIONS
      call getMeshCommTbl
     &   (
     &   SD%MD, WEIGHT, SHARE_PART, NB_SHARE, err
     &   )
     
      Ic      = 0.0d0

      do m = 1, INbData
! LECTURE DES DONNEES 
         Fluidata = SurfElTag(1:5,IDataList(m))
         triaVert(:,1) = Coord(:,Fluidata(1))
         triaVert(:,2) = Coord(:,Fluidata(2))
         triaVert(:,3) = Coord(:,Fluidata(3))
         e    = Fluidata(4)
         tag  = Fluidata(5)
         flag = IFlag(m)

! RECCUPERATION DES INFORMATIONS DE L'ELEMENT E
         call getMeshElNumbr(SD%MD, e, SD%elNumbr, err)
         call getMeshElVertex(SD%MD, e, SD%elVert, err)
!          call getMeshElVertInd(SD%MD,e,SD%elVertInd,err)
         call getMeshElPeriodicVertInd(SD%MD,e,SD%elVertInd,err)
         
! LA MATRICE DE TRANSFORMATION DES DERIVEES
         call BkMat(SD%elVert, SD%Bk, jac, err)
! PREPARATION DE L'INTEGRATIONO
         tetraVert = SD%elVert(1:3,1:4)
         AreaJac   = AreaJacobian(triaVert)

! TRANSFERE DES POINTS DE Quad DU TRIANGLE DE REFERENCE DANS LE 
! TETRAEDRE DE REFERENCE ET EVALUATION DES FONCTIONS TESTS EN CES 
! POINTS.
         call coord2DCoord3D
     &   (
     &   SD%Quad2D, SD%nbQuad2D, triaVert, tetraVert, Quad2D3D, err
     &   )
         call evalVICurl(HVI, Quad2D3D, SD%nbQuad2D, err)
         
! TRANSFORMATION DES INTERPOLANTS
         elNbEdge = getElNbEdge(SD%ED, err)
         SD%elEdgeSign(1:elNbEdge) = EdgeVectSign(SD%ED,SD%elVertInd)
     
         call evalBkVICurl(EM%HVI, SD%Bk, SD%elEdgeSign, err)
         call getBkVICurl(EM%HVI, BkCurlPsiH, err)        
         
         Ix = Current(tag, time, Nx, idum)
         Ic(flag) = Ix
! INTEGRATION
         NxCurlH = 0.0d0
         do k = 1, SD%nbQuad2D
            NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)
     &                        + (Nx(1)*BkCurlPsiH(1:nbPsiH,1,k)
     &                        +  Nx(2)*BkCurlPsiH(1:nbPsiH,2,k)
     &                        +  Nx(3)*BkCurlPsiH(1:nbPsiH,3,k))
     &                        * SD%Weight2D(k)
         enddo
         NxCurlH(1:nbPsiH) = NxCurlH(1:nbPsiH)*AreaJac
                  
! IMPOSITION DES CONDITIONS DIRECTIONNELLES
         numi  = INumbr(flag)
         pnumi = PERM(numi)

! AJOUT DE KDU ET KDUT AU SYSTEME GLOBAL
         do n = 1, nbPsiH
            numj  = SD%elNumbr(n)

            if(numj <= AMatDim)then
               pnumj = PERM(numj)
               
               if(buildMat)then
                  call addMat(AMat, pnumi, pnumj, NxCurlH(n), err)
                  if(err /= OK()) stop
                  
                  call addMat(AMat, pnumj, pnumi, NxCurlH(n), err)
                  if(err /= OK()) stop
               endif 

               RHS(pnumj) = RHS(pnumj) - SOL(numi)*NxCurlH(n)
            endif
            RHS(pnumi) = RHS(pnumi) - SOL(numj)*NxCurlH(n)
         enddo 
      enddo 

      SD%current = 0.0d0
      do m = 1, INbNode
! IMPOSITION DES COURRANTS
         numi  = INumbr(m)
         pnumi = PERM(numi)
         RHS(pnumi) = RHS(pnumi) + Ic(m)/WEIGHT(pnumi)
         SD%current = SD%current + Ic(m)/WEIGHT(pnumi)
      enddo

      deallocate(Quad2D3D)
      nullify(Quad2D3D)

      deallocate(NxCurlH)
      nullify(NxCurlH)

      call delVI(HVI, err)

      err = OK()

      return
      end subroutine CurrentAssembly             
!======================================================================!
!                                                                      !
!======================================================================!

!                     DEFINITION DES PROBLEMES                         !

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine AssemblySetup
     &  (
     &  SD, FD, HT, TR, EM, PM, e, time, SOL, dSOLdt, SOLCj, diff, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)              :: SD
      type(FluidDynData), intent(inout)            :: FD
      type(HeatData), intent(inout)                :: HT
      type(TransportData), intent(inout)           :: TR
      type(ElectroMagData), intent(inout)          :: EM
      type(PorousMediaData), intent(inout)         :: PM
      integer, intent(in)                          :: e
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision                             :: SOLCj
      logical, intent(in)                          :: diff
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: n
      integer                                   :: k
      integer                                   :: p
      integer                                   :: idum
      integer                                   :: LBND, UBND
      integer                                   :: ELDOF
      double precision                          :: jac
      double precision,dimension(3)             :: vddum
      integer                                   :: elNbVert
      integer                                   :: elNbEdge
      integer                                   :: elNbFace 
      double precision, dimension(:,:), pointer :: elCoord
      character(len=2)                          :: var
      integer                                   :: elTag      
      integer, dimension(:,:), pointer          :: elFaceGraph  =>NULL()
      integer, dimension(6,4)                 :: FaceNod 
      integer, dimension(4), parameter        :: NodExclu  = (/4,3,1,2/)
      double precision                        :: ddum
      integer                                 :: ind
      integer                                 :: nbGeonode

! PREPARATION DES DONNEES DE  POUR LES CALCULS SUR LE E-IEME ELEMENT

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE)

! ON VA CHERCHER LA NUMEROTATION LOCALE
      elNbVert = getElNbVert(SD%ED,err)
      elNbEdge = getElNbEdge(SD%ED,err)
      elNbFace = getElNbFace(SD%ED,err)
      call getMeshElNumbr(SD%MD,e,SD%elNumbr, err)
      call getMeshElVertex(SD%MD,e,SD%elVert,err)
      call getMeshElVertInd(SD%MD,e,SD%elVertInd,err)
      call getElCoord(SD%ED,elCoord,err)

      ELDOF  = getVarNBELDOF(SD%ED,'',err)

! INFORMATION SUR LE MAILLAGE
      nbGeoNode = getMeshNbGeoNode(SD%MD, err)
        
! CALCULE DE LA TAILLE DE L'ELEMENT E
      call elDimension(SD%ED, SD%elVert, SD%elDim, err)
        
! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call BkMat(SD%elVert, SD%Bk, jac, err)

! POUR L'INTEGRATION NUMERIQUE
      SD%absJac3D = abs(jac)
      
! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call coord2CoordK
     &  ( 
     &  SD%Quad3D, SD%nbQuad3D, SD%elVert, SD%Quad3DK, err
     &  )

!                     PREPARATION DES VARIABLES
!----------------------------------------------------------------------!
!                       LE CHAMP DE VITESSE
      if(getVarDOF(SD%ED, 'U1', err)>0)then
! LES COEFFICIENTS 
         i = 1
         j = FD%nbPhiU
         call getElVarCoef(SD%ED,'U1',SD%elNumbr,SOL,FD%U(i:j),err)
         
         i =   FD%nbPhiU + 1
         j = 2*FD%nbPhiU
         call getElVarCoef(SD%ED,'U2',SD%elNumbr,SOL,FD%U(i:j),err)
         
         i = 2*FD%nbPhiU + 1
         j = 3*FD%nbPhiU
         call getElVarCoef(SD%ED,'U3',SD%elNumbr,SOL,FD%U(i:j),err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(FD%UNI, SD%Bk, err)
         call evalBkNIHes(FD%UNI, SD%Bk, err)
         call getNI(FD%UNI, FD%PhiU, err)
         call getBkNIGrad(FD%UNI, FD%BkGradPhiU, err)
         call getBKNIHes(FD%UNI, FD%BkHesPhiU, err)

! CAS TRANSITOIRE
         if(SD%Unsteady)then
            i = 1
            j = FD%nbPhiU
            call getElVarCoef
     &      (
     &      SD%ED, 'U1', SD%elNumbr, dSOLdt, FD%DUDT(i:j), err
     &      )
         
            i =   FD%nbPhiU + 1
            j = 2*FD%nbPhiU
            call getElVarCoef
     &      (
     &      SD%ED, 'U2', SD%elNumbr, dSOLdt, FD%DUDT(i:j), err
     &      )
         
            i = 2*FD%nbPhiU + 1
            j = 3*FD%nbPhiU
            call getElVarCoef
     &      (
     &      SD%ED, 'U3', SD%elNumbr, dSOLdt, FD%DUDT(i:j), err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call VectInterpNI(FD%UNI, FD%dUdt, FD%dUkdt,err)
         endif
      
! INTERPOLATION DE U EN TOUT POINT DE GAUSS
         call VectInterpNI(FD%UNI, FD%U, FD%Uk, err)

! INTERPOLATION DE GRADU EN TOUT POINT DE GAUSS
         call VectInterpBkNIGrad(FD%UNI, FD%U,FD%GradUk,err)

! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
         call VectInterpBkNIGamma(FD%UNI, FD%U, FD%GammaUk,err)

! INTERPOLATION DE OMEGA EN TOUT POINT DE GAUSS
         call VectInterpBkNIOmega(FD%UNI, FD%U, FD%OmegaUk,err)

! INTERPOLATION DE DIVGAMMA
         call VectInterpBkNIdivGamma(FD%UNI, FD%U, FD%DivGammaUk,err)
         
      elseif((SD%Heat .and. HT%Convection) .or. SD%Transport)then
! ON DEMANDE LA VITESSE DE L'UTILISATEUR
         call UserDefVar
     &        (
     &        'U1', SD%nbQuad3D, SD%Quad3DK, time, FD%Uk(1,:)
     &        )
     
         call UserDefVar
     &        (
     &        'U2', SD%nbQuad3D, SD%Quad3DK, time, FD%Uk(2,:)
     &        )
     
         call UserDefVar
     &        (
     &        'U3', SD%nbQuad3D, SD%Quad3DK, time, FD%Uk(3,:)
     &        )
      endif 
      
      if(getVarDOF(SD%ED, 'U', err)>0)then
! L'ORIENTATION DES FACES
        call getElFaceGraph(SD%ED, elFaceGraph,err)
        SD%elFaceSign(1:elNbFace) = 
     &            FaceVectSign(SD%ED,SD%elVertInd,elFaceGraph,elNbFace)

! LES COEFFICIENTS 
        i = 1
        j = PM%nbPsiU
        call getElVarCoef(SD%ED,'U',SD%elNumbr,SOL,PM%U(i:j),err)
         
! TRANSFORMATION DES INTERPOLANTS
        call evalBkVI(PM%UVI, SD%Bk, SD%elFaceSign, err)
        call evalBkVIGrad(PM%UVI, SD%Bk, SD%elFaceSign, err)

        call getBkVI(PM%UVI, PM%BkPsiU, err)
        call getBkVIGrad(PM%UVI, PM%BkGradPsiU, err)

! INTERPOLATION DE h EN TOUT POINT DE Quad
        call InterpBkVI(PM%UVI, PM%U, PM%Uk, err)

! INTERPOLATION DE h EN TOUT POINT DE Quad
        call InterpBkVIGrad(PM%UVI, PM%U, PM%GradUk, err)

      endif
      
!----------------------------------------------------------------------!
!                       LA TEMPERATURE 

      if(getVarDOF(SD%ED,'T',err)>0)then
! LES COEFFICIENTS 
         call getElVarCoef(SD%ED,'T',SD%elNumbr,SOL,HT%T,err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(HT%TNI, SD%Bk, err)
         call evalBkNIHes(HT%TNI, SD%Bk, err)
         
         call getNI(HT%TNI, HT%PhiT, err)
         call getBkNIGrad(HT%TNI, HT%BkGradPhiT, err)
         call getBKNIHes(HT%TNI, HT%BkHesPhiT, err)

! CAS TRANSITOIRE
         if(SD%Unsteady)then
            call getElVarCoef
     &      (
     &      SD%ED,'T',SD%elNumbr,dSOLdt,HT%DTDT,err
     &      )


! INTERPOLATION DE LA DERIVEE 
            call InterpNI(HT%TNI,HT%dTdt,HT%dTkdt,err)
         endif

! INTERPOLATION DE LA TEMPERATURE
         call InterpNI(HT%TNI, HT%T, HT%Tk, err)

! INTERPOLATION DU GRADIENT DE TEMPERATURE
         call InterpBkNIGrad(HT%TNI, HT%T, HT%GradTk, err)

! INTERPOLATION DU LAPLACIEN 
         call InterpBkNIdivGrad(HT%TNI,HT%T,HT%DivGradTk,err)
      endif

!----------------------------------------------------------------------!
!                       LA PSEUDO-CONCENTRATION
!       if(SD%nbFluid > 1)then
      if(getVarDOF(SD%ED,'F1',err)>0)then
! LES COEFFICIENTS
         do i = 1, MAX(SD%nbFluid - 1,1)
            var = 'F1'
            if(i == 2) var = 'F2'

            call getElVarCoef(SD%ED,var,SD%elNumbr,SOL,TR%F(:,i),err)

            call 
     &   getElVarCoef(SD%ED,var,SD%elNumbr,TR%SOLSTAR,TR%Fhat(:,i),err)

! TRANSFORMATION DES INTERPOLANTS
            if(i==1)then 
               call evalBkNIGrad(TR%FNI, SD%Bk, err)
               call evalBkNIHes(TR%FNI, SD%Bk, err)
               call getNI(TR%FNI, TR%PhiF, err)
               call getBkNIGrad(TR%FNI, TR%BkGradPhiF, err)
               call getBKNIHes(TR%FNI, TR%BkHesPhiF, err)
            endif

! CAS TRANSITOIRE
            if(SD%Unsteady)then
               call getElVarCoef
     &         (
     &         SD%ED,var,SD%elNumbr,dSOLdt,TR%DFDT(:,i),err
     &         )
            
! INTERPOLATION DE LA DERIVEE 
               call InterpNI(TR%FNI,TR%dFdt(:,i),TR%dFkdt(:,i),err)
            endif

! INTERPOLATION DE LA PSEUDO CONCENTRATION
            call InterpNI(TR%FNI,TR%F(:,i),TR%Fk(:,i),err)
            call InterpNI(TR%FNI,TR%FHat(:,i),TR%FHatk(:,i),err)

! INTERPOLATION DU GRADIENT DE LA PSEUDO CONCENTRATION
            if(FD%CapForce)then
! LES COEFFICIENTS D'INTERPOLATION 
               do j = 1, elNbVert
                  k = SD%elVertInd(j)
                  FD%CapForceLocCoef(:,j,i) = FD%CapForceGeoCoef(:,k,i)
               enddo 

! CALCUL DE LA FORCE CAPILLAIRE
               call InterpNI2
     &         (
     &         SD%P1NI,FD%CapForceLocCoef(:,:,i),FD%CapForcek(:,:,i),err
     &         )
            endif

! INTERPOLATION DU GRADIENT DE LA PSEUDO CONCENTRATION
            call InterpBkNIGrad(TR%FNI, TR%F(:,i), TR%GradFk(:,:,i),err)

! INTERPOLATION DU HESSIEN DE LA PSEUDO CONCENTRATION
            call InterpBkNIHes(TR%FNI,TR%F(:,i),TR%HesFk(:,:,:,i), err)

! NORMALISATION DE F AFIN D'EVITER DES PROPRIETES NON-PHYSIQUE.
! E.G. : DENSITE ET/OU VISCOSITE NEGATIVE
!          call PseudoConcNormalize(%nbQuad3D, %Fk)
         enddo 
      endif

!----------------------------------------------------------------------!
!                        LA PRESSION
      if(getVarDOF(SD%ED,'P',err)>0)then
        if(SD%Stokes)then
! LES COEFFICIENTS
          call getElVarCoef(SD%ED,'P',SD%elNumbr,SOL,FD%P,err)
            
! TRANSFORMATION DES DERIVEES
          call evalBkNIGrad(FD%PNI, SD%Bk, err)
          call getNI(FD%PNI, FD%PhiP, err)
          call getBkNIGrad(FD%PNI, FD%BkGradPhiP, err)

! INTERPOLATION DU GRADIENT DE PRESSION
          call InterpBkNIGrad(FD%PNI, FD%P, FD%GradPk, err)

        elseif(SD%Darcy)then
! LES COEFFICIENTS
          call getElVarCoef(SD%ED,'P',SD%elNumbr,SOL,PM%P,err)
            
! TRANSFORMATION DES DERIVEES
          call evalBkNIGrad(PM%PNI, SD%Bk, err)
          call getNI(PM%PNI, PM%PhiP, err)
          call getBkNIGrad(PM%PNI, PM%BkGradPhiP, err)

! INTERPOLATION DU GRADIENT DE PRESSION
          call InterpBkNIGrad(PM%PNI, PM%P, PM%GradPk, err)

        endif 
        
      endif
      
!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (VECTORIEL)
      if(getVarDOF(SD%ED, 'H', err) > 0)then  
! L'ORIENTATION DES ARRETES
         SD%elEdgeSign(1:elNbEdge) = EdgeVectSign(SD%ED,SD%elVertInd)
         
! LES COEFFICIENTS 
         call getElVarCoef(SD%ED,'H',SD%elNumbr,SOL,EM%H,err)
         
! TRANSFORMATION DES INTERPOLANTS
         call evalBkVI(EM%HVI, SD%Bk, SD%elEdgeSign, err)
         call evalBkVIGrad(EM%HVI, SD%Bk, SD%elEdgeSign, err)
         call evalBkVICurl(EM%HVI, SD%Bk, SD%elEdgeSign, err)

         call getBkVI(EM%HVI, EM%BkPsiH, err)
         call getBkVIGrad(EM%HVI, EM%BkGradPsiH, err)
         call getBkVICurl(EM%HVI, EM%BkCurlPsiH, err)

! CAS TRANSITOIRE
         if(SD%unsteady)then
            call getElVarCoef
     &      (
     &      SD%ED,'H',SD%elNumbr,dSOLdt,EM%DHDT,err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call InterpBkVI(EM%HVI,EM%dHdt,EM%dHkdt,err)
         endif

! INTERPOLATION DE h EN TOUT POINT DE Quad
         call InterpBkVI(EM%HVI, EM%H, EM%Hk, err)
         
! INTERPOLATION DE h EN TOUT POINT DE Quad
         call InterpBkVIGrad(EM%HVI, EM%H, EM%GradHk, err)

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call InterpBkVICurl(EM%HVI,EM%H,EM%CurlHk,err)
      endif

!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (NODAL)
      if(getVarDOF(SD%ED, 'H1', err) > 0)then  
         
! LES COEFFICIENTS 
! LES COEFFICIENTS 
        i = 1
        j = EM%nbPhiH
        call getElVarCoef(SD%ED,'H1',SD%elNumbr,SOL,EM%H(i:j),err)
         
        i = EM%nbPhiH + 1
        j = 2*EM%nbPhiH
        call getElVarCoef(SD%ED,'H2',SD%elNumbr,SOL,EM%H(i:j),err)
          
        i = 2*EM%nbPhiH + 1
        j = 3*EM%nbPhiH
        call getElVarCoef(SD%ED,'H3',SD%elNumbr,SOL,EM%H(i:j),err) 

! TRANSFORMATION DES INTERPOLANTS
        call evalBkNIGrad(EM%HNI, SD%Bk, err)
        call getNI(EM%HNI, EM%PhiH, err)
        call getBkNIGrad(EM%HNI, EM%BkGradPhiH, err)
        
! INTERPOLATION DE B ET E EN TOUT POINT DE GAUSS
        call VectInterpNI(EM%HNI, EM%H, EM%Hk, err)

! INTERPOLATION DE GradB ET GradE EN TOUT POINT DE GAUSS
        call VectInterpBkNIGrad(EM%HNI, EM%H, EM%GradHk,err)

! INTERPOLATION DE CurlB EN TOUT POINT DE GAUSS 
        call VectInterpBkNICurl(EM%HNI, EM%H, EM%CurlHk,err)

      endif

!----------------------------------------------------------------------!
!                           VISCOELASTICTE
      if(getVarDOF(SD%ED, 'T11', err) > 0)then  
        
        FD%nbPhiTij = getNbNI(FD%TijNI)

! LES COEFFICIENTS 
        i = 1
        j = FD%nbPhiTij
        call getElVarCoef(
     &                     SD%ED, 'T11', SD%elNumbr, SOL,
     &                     FD%Tij(1,1,i:j), err
     &                    )
         
        call getElVarCoef(
     &                     SD%ED, 'T12',  SD%elNumbr, SOL,
     &                     FD%Tij(1,2,i:j),err
     &                    )
         
        call getElVarCoef(
     &                     SD%ED, 'T13', SD%elNumbr, SOL,
     &                     FD%Tij(1,3,i:j),err
     &                    )

        call getElVarCoef(
     &                     SD%ED, 'T22', SD%elNumbr, SOL, 
     &                     FD%Tij(2,2,i:j),err
     &                    )

        call getElVarCoef(
     &                     SD%ED, 'T23', SD%elNumbr, SOL, 
     &                     FD%Tij(2,3,i:j),err
     &                    )

        call getElVarCoef(
     &                     SD%ED, 'T33', SD%elNumbr, SOL,
     &                     FD%Tij(3,3,i:j),err
     &                    )

! PAR SYMETRIE
        FD%Tij(2,1,i:j) = FD%Tij(1,2,i:j)
        FD%Tij(3,1,i:j) = FD%Tij(1,3,i:j)
        FD%Tij(3,2,i:j) = FD%Tij(2,3,i:j)

! TRANSFORMATION DES INTERPOLANTS
        call evalBkNIGrad(FD%TijNI, SD%Bk, err)
        call getNI(FD%TijNI, FD%PhiTij, err)
        call getBkNIGrad(FD%TijNI, FD%BkGradPhiTij, err)

! INTERPOLATION DE Tij EN TOUT POINT DE GAUSS
        call TensInterpNI(FD%TijNI, FD%Tij, FD%Tijk, err)

! ! INTERPOLATION DU GRADIENT DE Tij EN TOUT POINT DE GAUSS
        call TensInterpBkNIGrad(FD%TijNI, FD%Tij, FD%GradTijk, err)

! TijHat
        if(FD%StabLC)then 
          do i = 1, elNbVert
! POUR T11Hat 
            idum = SD%elVertInd(i)
            FD%TijHat(1,1,i) = FD%TijStar(idum)

! POUR T12Hat
            idum = nbGeonode + SD%elVertInd(i)
            FD%TijHat(1,2,i) = FD%TijStar(idum)
            FD%TijHat(2,1,i) = FD%TijHat(1,2,i)

! POUR T13Hat 
            idum = 2*nbGeonode + SD%elVertInd(i)
            FD%TijHat(1,3,i) = FD%TijStar(idum)
            FD%TijHat(3,1,i) = FD%TijHat(1,3,i)

! POUR T22Hat 
            idum = 3*nbGeonode + SD%elVertInd(i)
            FD%TijHat(2,2,i) = FD%TijStar(idum)

! POUR T23Hat 
            idum = 4*nbGeoNode + SD%elVertInd(i)
            FD%TijHat(2,3,i) = FD%TijStar(idum)
            FD%TijHat(3,2,i) = FD%TijHat(2,3,i)

! POUR T33Hat 
            idum = 5*nbGeoNode + SD%elVertInd(i)
            FD%TijHat(3,3,i) = FD%TijStar(idum)


          enddo 

! INTERPOLATION DE TijHat EN TOUT POINT DE GAUSS
          call TensInterpNI(SD%P1NI, FD%TijHat, FD%TijHatk, err)

        endif

! CAS TRANSITOIRE
        if(SD%unsteady)then
          i = 1
          j = FD%nbPhiTij
          call getElVarCoef(
     &                      SD%ED, 'T11', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(1,1,i:j), err
     &                     )
         
          call getElVarCoef(
     &                      SD%ED, 'T12', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(1,2,i:j),err
     &                     )
         
          call getElVarCoef(
     &                      SD%ED, 'T13', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(1,3,i:j),err
     &                     )

          call getElVarCoef(
     &                      SD%ED, 'T22', SD%elNumbr, dSOLdt, 
     &                      FD%dTijdt(2,2,i:j),err
     &                     )

          call getElVarCoef(
     &                      SD%ED, 'T23', SD%elNumbr, dSOLdt, 
     &                      FD%dTijdt(2,3,i:j),err
     &                     )

          call getElVarCoef(
     &                      SD%ED, 'T33', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(3,3,i:j),err
     &                     )

! PAR SYMETRIE
          FD%dTijdt(2,1,i:j) = FD%dTijdt(1,2,i:j)
          FD%dTijdt(3,1,i:j) = FD%dTijdt(1,3,i:j)
          FD%dTijdt(3,2,i:j) = FD%dTijdt(2,3,i:j)

! INTERPOLATION DE LA DERIVEE 
          call TensInterpNI(FD%TijNI, FD%dTijdt, FD%dTijkdt, err)
        endif

      endif
!----------------------------------------------------------------------!
!                   LES MULTIPLICATEURS DE LAGRANGE
      if(getVarDOF(SD%ED, 'L', err) > 0)then  
! LES COEFFICIENTS 
         call getElVarCoef(SD%ED,'L',SD%elNumbr,SOL,EM%L,err)

! TRANSFORMATION DES INTERPOLANTS
         call getNI(EM%LNI, EM%PhiL, err)
         call evalBkNIGrad(EM%LNI, SD%Bk, err)
         call getBkNIGrad(EM%LNI, EM%BkGradPhiL, err)
      endif    

!----------------------------------------------------------------------!
!                       PRORIETES PHYSIQUES 
! RECUPERATION DU TAG DE L'ELEMENT COURANT
      ElTag = getMeshElTag(SD%MD,e,err)
            
      do i = 1, SD%nbFluid
! EQUATION DE STOKES 
         if(SD%Stokes .or. SD%Heat)then 
            call Density
     &      (
     &      SD%PD, SD%nbQuad3D, i, ElTag, FD%rhok(:,i), err
     &      )
         endif

         if(FD%Boussinesq)then 
            call ThermalExpansion
     &      (
     &      SD%PD, SD%nbQuad3D, i, ElTag, FD%alphak(:,i), err
     &      )
         endif         
      
         if(SD%Stokes)then 
            call Viscosity 
     &      (
     &      SD%PD, SD%nbQuad3D, i, ElTag, FD%GammaUk, FD%muk(:,i), err
     &      )
                 
            if(FD%CapForce)then 
               call Viscosity
     &         (
     &         SD%PD, SD%nbQuad3D, i, ElTag, FD%GammaUk, FD%muk(:,i),err
     &         )
            endif

            if(FD%Viscoel)then
              call ElasticViscosity
     &         (
     &         SD%PD, SD%nbQuad3D, i, ElTag, FD%etak(:,i),err
     &         )
              call TimeRelaxation
     &         (
     &         SD%PD, SD%nbQuad3D, i, ElTag, FD%lambdak(:,i),err
     &         )
              call PTTCoefficient
     &         (
     &         SD%PD, SD%nbQuad3D, i, ElTag, FD%epsk(:,i),err
     &         )
              call GiesekusCoefficient
     &         (
     &         SD%PD, SD%nbQuad3D, i, ElTag, FD%valphak(:,i),err
     &         )
            endif
      
            if(diff)then
               call DViscosity
     &         (
     &         SD%PD, SD%nbQuad3D, i, ElTag, FD%UNI, FD%GammaUk, 
     &         FD%dmuk(:,:,i), CST_DU, err
     &         )
            endif   
         endif 

! EQUATION DE LA CHALEUR
         if(SD%Heat)then
            call SpecificHeat
     &      (
     &      SD%PD, SD%nbQuad3D, i, ElTag, HT%Cvk(:,i), err
     &      )
     
            call ThermalConductivity
     &      (
     &      SD%PD, SD%nbQuad3D, i, ElTag, HT%Ckk(:,i), err
     &      )
         endif
         
! EQUATIONS DE MAXWELL
         if(SD%Maxwell)then 
            call Permeability
     &      (
     &      SD%PD, SD%nbQuad3D, i, ElTag, EM%muk(:,i), err
     &      )
     
            call Resistivity
     &      (
     &      SD%PD, SD%nbQuad3D, i, ElTag, EM%CurlHk, EM%rhok(:,i), 
     &      HT%Tk, EM%Hk, EM%muk(:,i),  err
     &      )
      
            if(diff)then
               call DResistivity
     &         (
     &         SD%PD, SD%nbQuad3D, i, ElTag, EM%HVI, EM%CurlHk, 
     &         EM%drhok(:,:,i), CST_DU, err
     &         )
            endif 
         endif

! EQUATION DES MILIEUX POREUX
         if(SD%Darcy)then 
            call DiffusionCoefficient
     &           (
     &           SD%PD, SD%nbQuad3D, i, ElTag, PM%DiffCoeffk(:,i), err
     &           )

            call ReactionCoefficient
     &           (
     &           SD%PD, SD%nbQuad3D, i, ElTag, PM%ReactCoeffk(:,i), err
     &           )
         endif 
      enddo  
 
! PRISE EN COMPTE DE LA PSEUDO CONCENTRATION
      if(SD%nbFluid > 1)then
         idum = SD%nbFluid - 1
! EQUATION DE STOKES
         if(SD%Stokes .or. SD%Heat)then 
            call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%rhok)
         endif 

         if(FD%Boussinesq)then 
            call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%alphak)
         endif
         
         if(SD%Stokes)then 
            call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%muk)
            
            if(diff)then 
               call PseudoConcMerge
     &         (
     &         3*FD%nbPhiU, SD%nbQuad3D, TR%FHatk, idum, FD%dmuk
     &         )
            endif  

            if(FD%Viscoel)then 
              call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%etak) 
              call PseudoConcMerge
     &             (
     &              SD%nbQuad3D, TR%FHatk, idum, FD%lambdak
     &             ) 
              call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%epsk) 
              call PseudoConcMerge
     &             (
     &              SD%nbQuad3D, TR%FHatk, idum, FD%valphak
     &             )

            endif
         endif

! EQUATION DE LA CHALEUR 
         if(SD%Heat)then 
            call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, HT%Cvk)
            call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, HT%Ckk)
         endif 
            
! EQUATION DE MAXWELL 
         if(SD%Maxwell)then
            call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, EM%muk)
            call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, EM%rhok)
            
            if(diff)then 
               call PseudoConcMerge
     &         (
     &         EM%nbPsiH, SD%nbQuad3D, TR%FHatk, idum, EM%drhok
     &         )
            endif 
         endif

! EQUATION DES MILIEUX POREUX
         if(SD%Darcy)then 
            call PseudoConcMerge
     &           (
     &            SD%nbQuad3D, TR%FHatk, idum, PM%DiffCoeffk
     &           )
            call PseudoConcMerge
     &           (
     &            SD%nbQuad3D, TR%FHatk, idum, PM%ReactCoeffk
     &           )
         endif 
      endif
      
! LA TURBULENCE
      if(SD%Turbulence)then 
         if(SD%Stokes .or. SD%Heat)then 
            call EddyViscosity
     &      (
     &      SD%TD, SD%nbQuad3D, FD%GammaUk, FD%OmegaUk, FD%nuTurbk, err
     &      )
     
            if(diff)then 
               call DEddyViscosity
     &         (
     &         SD%TD, SD%nbQuad3D, FD%UNI, FD%GammaUk, FD%OmegaUk, 
     &         FD%dnuTurbk, CST_DU, err
     &         )
            endif
         endif
         
         if(SD%Heat)then 
            call EddyThermalDiffusivity
     &      (
     &      SD%TD, SD%nbQuad3D, FD%nuTurbk, HT%aTurbk, err
     &      )
     
            if(diff)then 
               call DEddyThermalDiffusivity
     &         (
     &         SD%TD, SD%nbQuad3D, FD%UNI, FD%dnuTurbk, HT%daTurbk, err
     &         )
            endif 
         endif
      endif 
      
!----------------------------------------------------------------------!
! LES TERMES DE FORCES DEFINIES PAR L UTILISATEUR 
! ELAVUATION DE LA FORCE EN TOUT POINT DE GAUSS     

      if(SD%Stokes .and. FD%ExtForce)then 
         call StokesExtForce
     &   (
     &   SD%nbQuad3D, SD%Quad3DK, time, FD%ExtForcek
     &   )
         if(diff) FD%DExtForcek(1:3,1:ELDOF,1:SD%nbQuad3D) = 0.0d0
      endif 
      
      if(SD%Stokes .and. FD%Gravity)then 
         vddum = Gravity(time)
         
         do i = 1, SD%nbQuad3D
            FD%Gravityk(1:3,i) = vddum
         enddo

      endif  

      if(SD%Stokes .and. FD%Viscoel .and. FD%isDVESS)then
! PROJECTION DU TENSEUR DU TAUX DE DEFORMATION
        do i = 1, elNbVert
! POUR COMPOSANTE (1,1)
          idum = SD%elVertInd(i)
          FD%d(1,1,i) = FD%dStar(idum)
! POUR COMPOSANTE (1,2)
          idum = nbGeonode + SD%elVertInd(i)
          FD%d(1,2,i) = FD%dStar(idum)
          FD%d(2,1,i) = FD%d(1,2,i)
! POUR COMPOSANTE (1,3) 
          idum = 2*nbGeonode + SD%elVertInd(i)
          FD%d(1,3,i) = FD%dStar(idum)
          FD%d(3,1,i) = FD%d(1,3,i)
! POUR COMPOSANTE (2,2) 
          idum = 3*nbGeonode + SD%elVertInd(i)
          FD%d(2,2,i) = FD%dStar(idum)
! POUR COMPOSANTE (2,3) 
          idum = 4*nbGeoNode + SD%elVertInd(i)
          FD%d(2,3,i) = FD%dStar(idum)
          FD%d(3,2,i) = FD%d(2,3,i)
! POUR COMPOSANTE (3,3) 
          idum = 5*nbGeoNode + SD%elVertInd(i)
          FD%d(3,3,i) = FD%dStar(idum)
        enddo 
! INTERPOLATION DE TijHat EN TOUT POINT DE GAUSS
        call TensInterpNI(SD%P1NI, FD%d, FD%dk, err)
        do i = 1, 3
          do j = 1, 3
            do k = 1, SD%nbQuad3D
              FD%VEForcek(i,j,k) = 2.0d0*FD%etak(k,1)*FD%GammaUk(i,j,k)
            enddo
            if(FD%StabLC)then
              do k = 1, SD%nbQuad3D
                FD%VEForcek(i,j,k) = FD%VEForcek(i,j,k) + 
     &                                 FD%StabLCParam*FD%TijHatk(i,j,k)
              enddo
            endif

          enddo
        enddo

      endif
       
      if(SD%Heat .and. HT%ExtForce)then 
         call HeatExtForce
     &   (
     &   SD%nbQuad3D, SD%Quad3DK, time, HT%ExtForcek
     &   )
         if(diff) HT%DExtForcek(1:ELDOF,1:SD%nbQuad3D) = 0.0d0
      endif
      
      if(SD%Transport .and. TR%ExtForce)then 
         call TransportExtForce
     &   (
     &   SD%nbQuad3D, SD%Quad3DK, time, TR%ExtForcek
     &   )
         if(diff) TR%DExtForcek(1:ELDOF,1:SD%nbQuad3D) = 0.0d0
      endif
      
      if(SD%Maxwell .and. EM%ExtForce)then 
         call MaxwellExtForce
     &   (
     &   SD%nbQuad3D, SD%Quad3DK, time, EM%ExtForcek
     &   )
         if(diff) EM%DExtForcek(1:3,1:ELDOF,1:SD%nbQuad3D) = 0.0d0
      endif       
      
      if(SD%Darcy .and. PM%ExtForce)then 
        call DarcyExtForce
     &   (
     &   SD%nbQuad3D, SD%Quad3DK, time, PM%Forcek
     &   )
        if(diff) PM%DForcek(1:ELDOF,1:SD%nbQuad3D) = 0.0d0   
      endif    
          
      err = OK()
      return
      end subroutine AssemblySetup      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ComputeLocalSystem
     &  (
     &  SD, FD, HT, TR, EM, PM, time, SOL, dSOLdt, SOLCj, buildMat, 
     &  diff, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)              :: SD
      type(FluidDynData), intent(inout)            :: FD
      type(HeatData), intent(inout)                :: HT
      type(TransportData), intent(inout)           :: TR
      type(ElectroMagData), intent(inout)          :: EM
      type(PorousMediaData), intent(inout)         :: PM
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(in)   :: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision                             :: SOLCj
      logical, intent(in)                          :: buildMat
      logical, intent(in)                          :: diff
      integer, intent(out)                         :: err
      
! VARIABLE
      integer                                      :: ELDOF
      logical                                      :: ldum
      integer                                      :: idum 
      integer                                      :: i
      integer                                      :: j
      integer                                      :: k 
      integer                                      :: l
      double precision, dimension(5)               :: maxC 
      double precision, dimension(5)               :: maxL  
      
! REMISE A ZERO DE LA MATRICE ET DU MEMBRE DE DROITE ELEMENTAIRE  
      ELDOF = getVarNBELDOF(SD%ED,'',err)
      
      do i = 1, ELDOF
         call DZEROS(ELDOF, SD%elMat(1:ELDOF,i))
      enddo
      call DZEROS(ELDOF, SD%elRHS)

! CONSTRUCTION DU SYSTEME ELEMENTAIRE
! LES EQUATIONS DE NAVIER-STOKES
      if(SD%Stokes)then 
         idum = MAX(SD%nbFluid - 1, 1)
         call NavierStokes
     &   (
     &   FD%RW, SD%ED, FD%U, FD%dUdt, FD%PhiU, FD%BkGradPhiU, FD%nbPhiU,  
     &   FD%Uk, FD%dUkDt, FD%GradUk, FD%GammaUk, FD%P, FD%PhiP, 
     &   FD%BkGradPhiP, FD%nbPhiP, EM%BkPsiH, EM%BkCurlPsiH, EM%nbPsiH, 
     &   EM%Hk, EM%CurlHk, FD%muk(:,1), FD%dmuk(:,:,1), FD%nuTurbk, 
     &   FD%dnuTurbk, FD%rhok(:,1), EM%muk(:,1), EM%rhok(:,1), 
     &   EM%drhok(:,:,1), FD%convection, SD%unsteady, SOLCj, time,
     &   FD%Boussinesq, HT%Tk, HT%PhiT, HT%nbPhiT, FD%BRefTemp, 
     &   FD%alphak(:,1), FD%Tijk, FD%GradTijk, FD%dk, FD%ExtForce,
     &   FD%ExtForcek, FD%DExtForcek, FD%gravity, FD%Gravityk, 
     &   FD%centrifugal, FD%CapForce, FD%CapForcek, idum, FD%coriolis,
     &   FD%lorentz, FD%Viscoel, FD%isDVESS, SD%Adim, FD%DVESSParam, 
     &   SD%nbQuad3D, SD%Quad3DK, SD%Weight3D, SD%absJac3D, SD%elDim,  
     &   buildmat, diff, SD%elMat, SD%elRHS, err
     &   )

        if(FD%ViscoEl .and. .not. FD%ViscoelDG)then 
          call Viscoelastic 
     &    (
     &    FD%VRW, SD%ED, FD%Tij, FD%dTijdt, SD%FaceDDLNeighb, FD%PhiTij, 
     &    FD%PhiTij2D, SD%inflowFace, FD%BkGradPhiTij, FD%nbPhiTij, 
     &    FD%Tijk, FD%dTijkdt, FD%GradTijk, FD%PhiU, FD%BkGradPhiU,
     &    FD%nbPhiU, FD%Uk, FD%GradUk, FD%FaceUk, FD%UNI, SD%unsteady, 
     &    SOLCj, time, FD%VEForcek, FD%ViscoElSUPG, FD%ViscoElDG, 
     &    SD%Adim, FD%lambdak(:,1), FD%lambdak2D(:,:,1), FD%etak(:,1), 
     &    FD%epsk(:,1), FD%valphak(:,1), SD%nbQuad3D, SD%Weight3D, 
     &    SD%absJac3D, SD%elDim, SD%elNbFace, SD%FaceNormal, 
     &    SD%nbQuad2D, SD%Weight2D, SD%FaceJac2D, buildmat, diff, 
     &    SD%elMat, SD%elRHS, FD%VEModel, FD%StabLC, FD%StabLCParam, err
     &   )
        endif

      endif
      
! L'EQUATION DE LA CHALEUR 
      if(SD%Heat)then 
         ldum = diff .and. SD%Stokes
         call Heat
     &   (
     &   HT%RW, SD%ED, HT%T, HT%dTdt, HT%PhiT, HT%BkGradPhiT, HT%nbPhiT, 
     &   HT%GradTk, FD%PhiU, FD%BkGradPhiU, FD%nbPhiU, FD%Uk, 
     &   FD%GammaUk, EM%BkCurlPsiH, EM%nbPsiH, EM%CurlHk, FD%rhok(:,1), 
     &   FD%muk(:,1), FD%dmuk(:,:,1), HT%Cvk(:,1), HT%Ckk(:,1), 
     &   HT%aTurbk, HT%daTurbk, HT%convection, SD%unsteady, SOLCj, time, 
     &   HT%ViscDiss, HT%Joule, EM%rhok(:,1), EM%drhok(:,:,1), 
     &   HT%ExtForce, HT%ExtForcek, HT%DExtForcek, SD%Adim, SD%nbQuad3D, 
     &   SD%Weight3D, SD%absJac3D, buildmat, ldum, SD%elMat, SD%elRHS, 
     &   err
     &   )
      endif 
      
! EQUATION DE TRANSPORT 
      if(SD%Transport .and. .not. TR%DG)then 
         ldum = diff .and. SD%Stokes
         idum = MAX(SD%nbFluid - 1, 1)
         
         do i = 1, idum
          if(.not. SD%Darcy)then 
            call Transport
     &      (
     &      TR%RW, SD%ED, TR%F(:,i), TR%dFdt(:,i), 
     &      SD%FaceDDLNeighb(1,1,:,:),
     &      TR%PhiF, TR%PhiF2D, SD%InflowFace, TR%BkGradPhiF, TR%nbPhiF, 
     &      TR%Fk(:,i), TR%dFkdt(:,i), TR%GradFk(:,:,i), i, FD%PhiU,
     &      FD%BkGradPhiU, FD%nbPhiU, FD%Uk, FD%FaceUk, FD%UNI,
     &      SD%unsteady, SOLCj, time, TR%ExtForce, TR%ExtForcek, 
     &      TR%DExtForcek, TR%Masse, TR%SUPG, TR%DG, SD%Adim,
     &      SD%nbQuad3D, SD%Weight3D, SD%absJac3D, SD%elDim, 
     &      SD%elNbFace, SD%FaceNormal, SD%nbQuad2D, SD%Weight2D, 
     &      SD%FaceJac2D, buildmat, diff, SD%elMat, SD%elRHS, err
     &      )
          elseif(SD%Darcy)then 
            call PMTransport
     &      (
     &      TR%RW, SD%ED, TR%F(:,i), TR%dFdt(:,i), 
     &      SD%FaceDDLNeighb(1,1,:,:), 
     &      TR%PhiF, TR%PhiF2D, SD%InflowFace, TR%BkGradPhiF, TR%nbPhiF, 
     &      TR%Fk(:,i), TR%dFkdt(:,i), TR%GradFk(:,:,i), i, PM%PsiU,
     &      PM%BkGradPsiU, PM%nbPsiU, PM%Uk, PM%FaceUk, PM%UVI,
     &      SD%unsteady, SOLCj, time, TR%ExtForce, TR%ExtForcek, 
     &      TR%DExtForcek, TR%Masse, TR%SUPG, TR%DG, SD%Adim,
     &      SD%nbQuad3D, SD%Weight3D, SD%absJac3D, SD%elDim, 
     &      SD%elNbFace, SD%FaceNormal, SD%nbQuad2D, SD%Weight2D, 
     &      SD%FaceJac2D, buildmat, diff, SD%elMat, SD%elRHS, err
     &      )

          endif
         enddo
      endif
         
! EQUATION DE MAXWELL
      if(SD%Maxwell .and. .not. EM%isDG)then
         call EddyCurrent
     &   (
     &   EM%RW, SD%ED, EM%H, EM%dHdt, EM%BkPsiH, EM%BkCurlPsiH, 
     &   EM%BkGradPsiH, EM%nbPsiH, EM%Hk, EM%dHkdt, EM%CurlHk, 
     &   EM%GradHk, EM%L, EM%BkGradPhiL, EM%nbPhiL, FD%PhiU, 
     &   FD%BkGradPhiU, FD%nbPhiU, FD%Uk, FD%GradUk, EM%muk(:,1), 
     &   EM%rhok(:,1), EM%drhok(:,:,1), EM%Regul, EM%eps, EM%mixed, 
     &   SD%unsteady, SOLCj, time, EM%Ohm, EM%ExtForce, EM%ExtForcek,  
     &   EM%DExtForcek, SD%Adim, SD%nbQuad3D, SD%Weight3D, SD%absJac3D, 
     &   buildmat, diff, SD%elMat, SD%elRHS, err
     &   )
      endif

! EQUATION MILIEUX POREUX
      if(SD%Darcy)then 
        call PorousMedia
     &  (
     &   PM%RW, SD%ED, PM%U, PM%BkPsiU, PM%nbPsiU, PM%Uk, PM%BkGradPsiU, 
     &   PM%P, PM%PhiP, PM%nbPhiP, PM%ExtForce, PM%Forcek, PM%DForcek, 
     &   PM%DiffCoeffk(:,1), PM%ReactCoeffk(:,1), SD%Adim, SD%nbQuad3D,
     &   SD%Weight3D, SD%absJac3D, buildmat, diff, SD%elMat, SD%elRHS, 
     &   err
     &  )
      endif
      
      err = OK()
      return
      end subroutine ComputeLocalSystem      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Assembly
     &  (
     &  MP, time, SOL, dSOLdt, SOLCj, pkrylov, diff, buildMat, PERM, 
     &  AMat, PMat, dSOL, RHS, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(MultiPhysicsData), intent(inout)        :: MP
      double precision, intent(in)                 :: time
      double precision, dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(in)   :: dSOLdt
      double precision, intent(in)                 :: SOLCj
      logical, intent(in)                          :: pkrylov
      logical, intent(in)                          :: diff
      logical, intent(in)                          :: buildMat
      integer, dimension(:), intent(in)            :: PERM
      type(Matrix), intent(inout)                  :: AMat
      type(Matrix), intent(inout)                  :: PMat
      double precision, dimension(:), intent(inout):: dSOL
      double precision, dimension(:), intent(inout):: RHS
      integer, intent(out)                         :: err

! VARIABLES(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: e            = 0
      integer                                   :: m            = 0
      integer                                   :: n            = 0
      integer                                   :: k            = 0
      integer                                   :: numi         = 0
      integer                                   :: numj         = 0
      integer                                   :: nbGeonode    = 0 

! POUR LA CONDENSATION STATIQUE
      integer                                   :: AELDOF
      integer                                   :: BELDOF
      integer                                   :: ELDOF
      integer                                   :: AMatDim
      integer                                   :: PMatDim
      integer                                   :: nbUnknown
      integer                                   :: nbElement

!       double precision                          :: ti, tf
      integer                                   :: LBND, UBND


      integer                                   :: II
      integer                                   :: JJ
      double precision, dimension(2)            :: MF
      double precision                          :: ISO

      double precision, dimension(4)            :: RV
      integer                                   :: NN
      double precision                          :: P1


      call INIT_RANDOM_SEED()

! ACQUISITION D'INFORMATION 
! MODULE MESH
      nbElement   = getMeshNbElement(MP%SD%MD, err)
      AMatDim     = getColDim(AMat)
      PMatDim     = 0
      
      if(pkrylov) PMatDim = getColDim(PMat)
      nbUnknown   = MAX(AMatDim, PMatDim)

! MODULE ELEMENT
      ELDOF  = getVarNBELDOF(MP%SD%ED,'',err)
      BELDOF = 0
      if(MP%SD%Stokes .and. .not. MP%SD%Maxwell)
     &   BELDOF = getVarNBELDOF(MP%SD%ED,'P',err)
     
      if(MP%SD%Maxwell.and. .not. MP%SD%Stokes .and. .not. MP%EM%isDG)
     &   BELDOF = getVarNBELDOF(MP%SD%ED,'L',err)
      
      AELDOF = ELDOF - BELDOF

! INITIALISATION
! LA MASSE 
      MP%SD%mass = 0.0d0

! LES VOLUMES
      MP%SD%vols = 0.0d0
      
! LA PERTE AC
      MP%SD%ACLoss = 0.0d0

      ISO = getPseudoConcISO()

! STABILISATION
      if(MP%FD%Viscoel)then          
        if(MP%FD%isDVESS)then

          if(MP%FD%isBuildP1Mat)then
            call BuildProjectionGlbP1Mat
     &           (
     &            MP%SD, MP%SD%MD, MP%SD%ED, MP%FD%P1Mat, err
     &           )
            MP%FD%isBuildP1Mat = .false.
          endif 
          call GammaUProjectionGlbP1
     &           (
     &            MP%SD, MP%SD%MD, MP%SD%ED, MP%FD, SOL, 
     &            MP%FD%dStar, MP%FD%P1Mat, MP%FD%P1RHS, 
     &            MP%FD%P1Sol, err
     &           )

        endif

        if(MP%FD%StabLC)then 
          if(MP%FD%isBuildP1Mat)then
            call BuildProjectionGlbP1Mat
     &           (
     &            MP%SD, MP%SD%MD, MP%SD%ED, MP%FD%P1Mat, err
     &           )
              MP%FD%isBuildP1Mat = .false.
          endif 
          call TijProjectionGlbP1
     &           (
     &            MP%SD, MP%SD%MD, MP%SD%ED, MP%FD, SOL, 
     &            MP%FD%P1Mat, MP%FD%P1RHS, MP%FD%P1Sol, 
     &            MP%FD%TijStar, err
     &           )

        endif
      endif

! ASSEMBLAGE
      do e = 1, nbElement
! INITIALISATION DES DONNES LOCALES
         call AssemblySetup
     &   (
     &   MP%SD, MP%FD, MP%HT, MP%TR, MP%EM, MP%PM, e, time, SOL, dSOLdt, 
     &   SOLCj, diff, err
     &   )
         if(MP%SD%nbFluid > 1)then
! CALCUL DE LA MASSE
            do k = 1, MP%SD%nbQuad3D  
               MP%SD%mass = MP%SD%mass 
     &         + MP%FD%rhok(k,1)*MP%SD%Weight3D(k)*MP%SD%absJac3D

! CALCUL DE LA PERTE AC
               do i = 1, 3
                  MP%SD%ACLOSS = MP%SD%ACLOSS
     &                         + MP%EM%rhok(k,1)*MP%EM%CurlHk(i,k)
     &                         * MP%EM%CurlHk(i,k)*MP%SD%weight3D(k)
     &                         * MP%SD%absJac3D
               enddo
            enddo

! CALCUL DES VOLUMES A BRAS AVEC UN ALGORITHME D'INTEGRATION DE TYPE
! MONTE-CARLO. ON PEUT AMELIORER L'INTEGRALE EN AUGMENTANT NN.
            NN = 1024
            MF = 0.0d0
            MP%SD%vols(MP%SD%nbFluid) = MP%SD%vols(MP%SD%nbFluid)
     &                                + MP%SD%absJac3D/6.0d0
            
            do j = 1, MP%SD%nbFluid-1
               do i = 1, MP%TR%nbPhiF
                  if(MP%TR%F(i,j) > ISO) MF(j) = MF(j) + 1.0d0
               enddo
               
               if(MF(j) < 1.0d0*MP%TR%nbPhiF .and. MF(j) > 0.0d0)then
                  do i = 1, NN 
                     call RANDOM_NUMBER(RV(2:4))
                     call DQSORT(RV,2,4)
      
                     RV(1)   = 0.0d0
                     RV(1:3) = RV(2:4)-RV(1:3)
                     RV(4)   = 1.0d0-RV(4)
      
                     P1 = sum(MP%TR%F(1:4,j)*RV(1:4))
                     if(P1 > ISO) MF(j) = MF(j)+1.0d0
                  enddo
                  MF(j) = MF(j)/(NN+MP%TR%nbPhiF)
               else
                  MF(j) = MF(j)/MP%TR%nbPhiF
               endif
! VOLUME F > 0.5 APPROX
               MP%SD%vols(j) = MP%SD%vols(j) 
     &                       + MF(j)*MP%SD%absJac3D/6.0d0
               
! VOLUME F < 0.5 APPROX               
               MP%SD%vols(MP%SD%nbFluid) = MP%SD%vols(MP%SD%nbFluid) 
     &                                   - MF(j)*MP%SD%absJac3D/6.0d0
            enddo  
         endif      

! CONSTRUCTION DU SYSTEME ELEMENTAIRE
         call ComputeLocalSystem
     &   (
     &   MP%SD, MP%FD, MP%HT, MP%TR, MP%EM, MP%PM, time, SOL, dSOLdt, 
     &   SOLCj, buildMat, diff, err
     &   )

! ON ASSEMBLE LE TOUT
! ASSEMBLAGE POUR LES METHODES PROJETEES
         if(buildMat .and. pkrylov) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, ELDOF
               numi = MP%SD%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MP%SD%elRHS(m)
                  do n = 1, AELDOF
                     numj = MP%SD%elNumbr(n)
                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        if(m <= AELDOF) then
                           call addMat
     &                     (
     &                     AMat, numi, numj, MP%SD%elMat(m,n), err
     &                     )
                        else
                           call addMat
     &                     (
     &                     PMat, numi, numj, MP%SD%elMat(m,n), err
     &                     )
                        endif
                        if(err/=OK()) STOP
                     endif 
                  enddo
               endif
            enddo

! ASSEMBLAGE POUR LES METHODES DIRECTES ET ITERATIVES NON-PROJETEES
         elseif(buildMat) then
! ON ASSEMBLE QUE LES TERMES QUI NE SONT PAS DES ZEROS LOGIQUES
            do m = 1, ELDOF
               numi = MP%SD%elNumbr(m)

               if(numi <= nbUnknown) then 
                  numi = PERM(numi)

                  RHS(numi) = RHS(numi) + MP%SD%elRHS(m)
                  do n = 1, ELDOF
                     numj = MP%SD%elNumbr(n)

                     if(numj <= nbUnknown) then
                        numj = PERM(numj)
                        call addMat
     &                  (
     &                  AMat, numi, numj, MP%SD%elMat(m,n), err
     &                  )
                        if(err /= OK()) STOP
                     endif 
                  enddo
               endif
            enddo

         else
! ICI ON ASSEMBLE SEULEMENT LE MEMBRE DE DROITE
            do m = 1, ELDOF
               numi = MP%SD%elNumbr(m)
               if(numi <= nbUnknown) then 
                  numi = PERM(numi)
                  RHS(numi) = RHS(numi) + MP%SD%elRHS(m)
               endif
            enddo
         endif
      enddo

! PROJECTION POUR LES METHODES PROJETEES
      if(buildMat)then
         if(pkrylov) then
            do i = 1, AMatDim
               call addMat(PMat, i, i, 1.0d0, err)
               if(err/=OK()) STOP
            enddo

            if(isMatStorage(AMat,'DCRS')  .or. 
     &         isMatStorage(AMat,'DCCS')) then
               do i = 1, AMatDim
                  call addMat(AMat, i, i, 0.0d0, err)
                  if(err/=OK()) STOP
               enddo
            endif

            if(isMatStorage(PMat,'DCRS')  .or. 
     &         isMatStorage(PMat,'DCCS')) then
               do i = AMatDim+1, PMatDim
                  call addMat(PMat, i, i, 0.0d0, err)
                  if(err/=OK()) STOP
               enddo
            endif
! POUR L'UTILISATION DE PRECONDITIONNEURS POUR LES METHODES ITERATIVES
         elseif(isMatStorage(AMat,'DCRS')   .or.
     &         isMatStorage(AMat,'DCCS')) then

            do i = 1, AMatDim
               call addMat(AMat, i, i, 0.0d0, err)
               if(err/=OK()) STOP
            enddo
         endif
      endif

! ASSEMBLAGE DES CONTRAINTES 
! CONTRAITES DE DIRICHET DIRECTIONELLES
      if(isDirCnd(MP%SD%MD))then
         call DirCndAssembly
     &   (
     &   MP%SD, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &   )
      endif
      
! CONTRAITES DE FRICTION
      if(isFriction(MP%SD%MD))then
         call FrictionAssembly
     &   (
     &   MP%SD, MP%FD, MP%TR, time, SOL, buildMat, PERM, AMat, PMat, 
     &   RHS, err
     &   )
      endif

! CONTRAITES DE DEBITS
      if(isDebit(MP%SD%MD))then
         call DebitAssembly
     &   (
     &   MP%SD, MP%FD, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &   )
      endif
      
CONTRAITES DE COURRANTS
      if(isCurrent(MP%SD%MD))then
         call CurrentAssembly
     &   (
     &   MP%SD, MP%EM, time, SOL, buildMat, PERM, AMat, PMat, RHS, err
     &   )
      endif      

      err = OK()
      return
      end subroutine Assembly  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ProjectOptVar(RHS, LLTProjMat, ProjVar, PsiVert, err)
      implicit none
! ARGUMENTS
      double precision, dimension(:), intent(inout)      :: RHS
      double precision, dimension(:), intent(inout)      :: LLTProjMat
      double precision, dimension(:), intent(inout)      :: ProjVar
      double precision, dimension(:,:), intent(inout)    :: PsiVert
      integer, intent(inout)                             :: err

! VARIABLE
      integer                                            :: i
      double precision, dimension(4)                     :: Coeff

            
! PROJECTION            
      call DLLTSOLVE(4, LLTProjMat, Coeff, RHS, err)
            
! ECRITURE            
      do i = 1,4
         ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &              + Coeff(2)*PsiVert(2,i)
     &              + Coeff(3)*PsiVert(3,i)
     &              + Coeff(4)*PsiVert(4,i)
      enddo

      err = OK()
               
      end subroutine ProjectOptVar
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine OptVarSetup(MP, e, SOL, err)
! ARGUMENTS
      type(MultiPhysicsData), intent(inout)                 :: MP
      integer, intent(in)                                   :: e
      double precision, dimension(:), intent(in)            :: SOL
      integer                                               :: err

! VARIABLES
      integer                                               :: i 
      integer                                               :: j
      integer                                               :: elnbEdge
      integer                                               :: elNbVert
      integer                                               :: elTag
      character(len=2)                                      :: var
      double precision                                      :: jac
      integer                                               :: nbF

! ON VA CHERCHER LA NUMEROTATION LOCALE
      call getMeshElNumbr(MP%SD%MD,e,MP%SD%elNumbr, err)
      call getMeshElVertex(MP%SD%MD,e,MP%SD%elVert,err)
      call getMeshElVertInd(MP%SD%MD,e,MP%SD%elVertInd,err) 
      
      elNbVert  = getElNbVert(MP%SD%ED,err)
      elNbEdge  = getElNbEdge(MP%SD%ED,err)

! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call BkMat(MP%SD%elVert, MP%SD%Bk, jac, err)
            
! RECUPERATION DU MATERIAUX
      ElTag = getMeshElTag(MP%SD%MD, e, err)

      nbF = MP%SD%nbFluid - 1

!----------------------------------------------------------------------!
!                       LE CHAMP DE VITESSE
      if(getVarDOF(MP%SD%ED, 'U1', err) > 0)then
! LES COEFFICIENTS 
         i = 1
         j = MP%FD%nbPhiU
         call getElVarCoef
     &        (
     &        MP%SD%ED,'U1',MP%SD%elNumbr,SOL,MP%FD%U(i:j),err
     &        )
               
         i =   MP%FD%nbPhiU + 1
         j = 2*MP%FD%nbPhiU
         call getElVarCoef
     &        (
     &        MP%SD%ED,'U2',MP%SD%elNumbr,SOL,MP%FD%U(i:j),err
     &        )
               
         i = 2*MP%FD%nbPhiU + 1
         j = 3*MP%FD%nbPhiU
         call getElVarCoef
     &        (
     &        MP%SD%ED,'U3',MP%SD%elNumbr,SOL,MP%FD%U(i:j),err
     &        )

! TRANSFORMATION DES DERIVEES 
         call evalBkNIGrad(MP%FD%UNI, MP%SD%Bk, err)
         call getBkNIGrad(MP%FD%UNI, MP%FD%BkGradPhiU, err)

! INTERPOLATION DE GRADU EN TOUT POINT DE Quad
         call VectInterpNIGrad
     &        (
     &        MP%FD%UNI, MP%FD%U, MP%FD%GradUk, err
     &        )

! INTERPOLATION DE GAMMAU EN TOUT POINT DE Quad
         call VectInterpNIGamma
     &        (
     &        MP%FD%UNI, MP%FD%U, MP%FD%GammaUk,err
     &        )

! INTERPOLATION DE OMEGA EN TOUT POINT DE Quad
         call VectInterpNIOmega
     &        (
     &        MP%FD%UNI, MP%FD%U, MP%FD%OmegaUk, err
     &        )
      endif
            
!----------------------------------------------------------------------!
!                       LE CHAMP MAGNETIQUE (VECTORIEL)
      if(getVarDOF(MP%SD%ED, 'H', err) > 0)then      
! L'ORIENTATION DES ARRETES
         MP%SD%elEdgeSign(1:elNbEdge) = 
     &   EdgeVectSign(MP%SD%ED,MP%SD%elVertInd)
     
! LES COEFFICIENTS 
         call getElVarCoef
     &        (
     &        MP%SD%ED,'H',MP%SD%elNumbr,SOL,MP%EM%H,err
     &        )

! TRANSFORMATION DES INTERPOLANTS
         call evalBkVI(MP%EM%HVI, MP%SD%Bk, MP%SD%elEdgeSign, err)
         call evalBkVICurl
     &        (
     &        MP%EM%HVI, MP%SD%Bk, MP%SD%elEdgeSign, err
     &        )

         MP%EM%nbPsiH = getNbVI(MP%EM%HVI)

! INTERPOLATION DE H EN TOUT POINT DE Quad
         call InterpBkVI(MP%EM%HVI, MP%EM%H, MP%EM%Hk, err)
               
! INTERPOLATION DE GRADH EN TOUT POINT DE Quad
         call InterpBkVIGrad(MP%EM%HVI,MP%EM%H,MP%EM%GradHk,err)

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call InterpBkVICurl(MP%EM%HVI,MP%EM%H,MP%EM%CurlHk,err)
      endif
!----------------------------------------------------------------------!
!                       LA PSEUDO-CONCENTRATION

      if(MP%SD%nbFluid > 1)then
! LES COEFFICIENTS
         do i = 1, MP%SD%nbFluid - 1
            var = 'F1'
            if(i == 2) var = 'F2'
                  
            call getElVarCoef
     &           (
     &           MP%SD%ED,var,MP%SD%elNumbr,MP%TR%SOLSTAR,
     &           MP%TR%Fhat(:,i),err
     &           )

! INTERPOLATION DE LA PSEUDO CONCENTRATION
            call InterpNI
     &           (
     &           MP%TR%FNI,MP%TR%FHat(:,i),MP%TR%FHatk(:,i),err
     &           )
         enddo
      endif 

!----------------------------------------------------------------------!
!                  LE CHAMP MAGNETIQUE (FORME MIXTE)
      if(getVarDOF(MP%SD%ED, 'H1', err)>0 .and. MP%EM%isDG)then 
! LES COEFFICIENTS 
        i = 1
        j = MP%EM%nbPhiH
        call getElVarCoef
     &       (
     &        MP%SD%ED,'H1',MP%SD%elNumbr,SOL,MP%EM%H(i:j),err
     &       )
        i = MP%EM%nbPhiH + 1
        j = 2*MP%EM%nbPhiH
        call getElVarCoef
     &       (
     &        MP%SD%ED,'H2',MP%SD%elNumbr,SOL,MP%EM%H(i:j),err
     &        )
        i = 2*MP%EM%nbPhiH + 1
        j = 3*MP%EM%nbPhiH
        call getElVarCoef
     &       (
     &        MP%SD%ED,'H3',MP%SD%elNumbr,SOL,MP%EM%H(i:j),err
     &       ) 

! TRANSFORMATION DES INTERPOLANTS
        call evalBkNIGrad(MP%EM%HNI, MP%SD%Bk, err)
        call getNI(MP%EM%HNI, MP%EM%PhiH, err)
        call getBkNIGrad(MP%EM%HNI, MP%EM%BkGradPhiH, err)
        
! INTERPOLATION DE B ET E EN TOUT POINT DE GAUSS
        call VectInterpNI(MP%EM%HNI, MP%EM%H, MP%EM%Hk, err)

! INTERPOLATION DE GradB ET GradE EN TOUT POINT DE GAUSS
        call VectInterpBkNIGrad(MP%EM%HNI, MP%EM%H, MP%EM%GradHk,err)

! INTERPOLATION DE CurlB EN TOUT POINT DE GAUSS 
        call VectInterpBkNICurl(MP%EM%HNI, MP%EM%H, MP%EM%CurlHk,err)

! RECUPERATION DU MATERIAUX
        ElTag = getMeshElTag(MP%SD%MD, e, err)
! MULTIFLUIDE 
        do i = 1, MP%SD%nbFluid
          call Permeability
     &         (
     &          MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%EM%muk(:,i), 
     &          err
     &         )

        enddo 
               
        if(nbF > 0)then
          call PseudoConcMerge
     &         (
     &          MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%EM%muk
     &         )
        endif

      endif

 
      err = OK()
      return         
      end subroutine OptVarSetup
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteOptVar
     &   (
     &   rank, nbDOF, DSEND_BUF, DRECV_BUF, err
     &   )
      implicit none
! ARGUMENTS
      integer, intent(in)                                :: rank
      integer, intent(in)                                :: nbDOF
      double precision, dimension(:), intent(inout)      :: DSEND_BUF
      double precision, dimension(:), intent(inout)      :: DRECV_BUF
      integer                                            :: err

! VARIABLE
      integer                                            :: i

! COMMUNICATION
      call MPI_REDUCE
     &     (
     &     DSEND_BUF, DRECV_BUF, nbDOF, MPI_DOUBLE, MPI_SUM, 0, 
     &     MPI_COMM_WORLD, err
     &     )

! ECRITURE
      if(rank==0)then
        do i = 1, nbDOF
          if(abs(DRECV_BUF(i))<=1.0d-20)then
            write(IOS_SOL,'(E23.16)') 0.0D0
          else
            write(IOS_SOL,'(E23.16)') DRECV_BUF(i)
          endif
        enddo
      endif

      
      err = OK()
      return
      end subroutine WriteOptVar
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine WriteSolution
     &  (
     &  MP, filename, maxTimeStep, iterNb, time, SOL, err, restart
     &  )
      implicit none 
! ARGUMENT(S)
      type(MultiPhysicsData), intent(inout)           :: MP
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(in)                             :: iterNb
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(in)      :: SOL
      integer, intent(out)                            :: err
      logical, optional                               :: restart
      

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: k 
      integer                                   :: e
      integer                                   :: elTag
      character(len=2)                          :: var
      integer                                   :: nbElement
      integer                                   :: elNbVert
      double precision, dimension(:,:), pointer :: elcoord      =>NULL()
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      integer                                   :: nbOfZero     = 0
      integer                                   :: nbz
      integer                                   :: nbDOF
      integer                                   :: nbOpt
      integer                                   :: nbOptDOF
      double precision                          :: dt
      double precision, dimension(:,:), pointer :: Psi          =>NULL()
      integer                                   :: nbPsi
      double precision                          :: jac
      integer                                   :: idum
      integer                                   :: nbF
      integer                                   :: elnbEdge    
      
! ATTENTION ICI J'UTILISE LE FAIT QUE JE SAIS QUE P1DISC A 4 FONCTIONS
! D'INTERPOLATION. CE N'EST PAS PROPRE COMME FACON DE FAIRE, MAIS CA 
! EVITE D'ALLOUER.
      double precision, dimension(10)           :: ProjMat
      double precision, dimension(4)            :: ProjVar
      double precision, dimension(4)            :: RHS
      double precision, dimension(4,4)          :: PsiVert
      double precision, dimension(4)            :: Coeff
      double precision                          :: a,b,c
      type(NodalInterp)                         :: PsiNI
      integer                                   :: FINDEX
      integer                                   :: LINDEX
      integer                                   :: elGlb
      
! VARIABLE POUR LES COMMUNICATIONS
      integer                                   :: rank
      integer                                   :: GLBNBDOF
      integer, dimension(:), pointer            :: EPART       =>NULL()
      integer, dimension(:), pointer            :: EPERM       =>NULL()
      integer, dimension(:), pointer            :: EXPAND      =>NULL()
      integer, dimension(:), pointer            :: SHARE_PART  =>NULL()
      integer, dimension(:), pointer            :: WEIGHT      =>NULL()  
      integer                                   :: NB_SHARE
      integer                                   :: GLBnbOptDOF
      integer                                   :: GLBnbElement
      integer                                   :: shift
      double precision                          :: mass
      double precision, dimension(3)            :: vols
      double precision                          :: Debit  
      double precision                          :: current
      double precision                          :: ACLOSS
      
! COMMUNICATION
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)      
      call getMeshExpand(MP%SD%MD,EXPAND,err)
      call getMeshPartition(MP%SD%MD, EPART, EPERM, err)
      call getMeshCommTbl(MP%SD%MD, WEIGHT, SHARE_PART, NB_SHARE, err)
      
! AUTRE DONNEES IMPORTANTES
      nbDOF        = getMeshNbDOF(MP%SD%MD, err)
      GLBnbElement = getMeshGlbNbElement(MP%SD%MD, err)            
      GLBNBDOF     = getMeshGlbNbDOF(MP%SD%MD, err)
      GLBnbOptDOF  = getMeshGlbnbOptDOF(MP%SD%MD, err)
   
      call MPI_DVECT_WGT_EXPAND_REDUCE
     &  (
     &  SOL, nbDOF, EXPAND, WEIGHT, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,  
     &  GLBNBDOF, MPI_SUM, 0, err 
     &  )  
      
! ALLOCATION
      call newNI(PsiNI, MP%SD%Quad3D, MP%SD%nbQuad3D,'P1DISC',err)
      call getNI(PSiNI,Psi,err)
      
! INITIALISATION
      call getElCoord(MP%SD%ED,elCoord,err)
      PsiVert(1,1:4)   = 1.0d0
      PsiVert(2:4,1:4) = elCoord(1:3,1:4) - 0.25d0 
      
! ATTRIBUTION DU NOM DE FICHIER
      if(rank==0)then 
         filename_ext = trim(filename)
         nbOfZero = FLOOR(LOG10(1.0d0*maxTimeStep))
         
         if(iterNb >= 0) then 
            filename_ext = trim(filename_ext)//'_'
         else 
            filename_ext = trim(filename_ext)//'_err_'
         endif
   
         if(iterNb == 0)then
            nbz = 0
         else
            nbz = FLOOR(LOG10(1.0d0*abs(iterNb)))
         endif

         if(nbOfZero /= 0 .and.  nbz < nbOfZero)then
            do i = 1, nbOfZero - nbz
               filename_ext = trim(filename_ext)//'0'
            enddo
         endif

! GESTION DU REDEMARRAGE
         idum = iterNb
         if(present(restart))then
            if(restart) idum = mod(iterNb,2)
         endif      
         filename_ext = trim(filename_ext)//trim(itoaF95(abs(idum))) 
         filename_ext = trim(filename_ext)//'.sol'
      
! ECRITURE DU FICHIER DE REDEMARRAGE
         if(present(restart))then 
            if(restart)then 
               write(IOS_STDOUT,'(a)') 
     &         "Ecriture de la solution de redemarrage"
            else
               write(IOS_STDOUT,'(a)') "Ecriture de la solution"
            endif
         else
            write(IOS_STDOUT,'(a)') "Ecriture de la solution"
         endif

         open(unit=IOS_SOL, file=trim(filename_ext), action='write')
         write(IOS_SOL, '(i0)')      iterNb

! LES DDLS
         write(IOS_SOL, '(i0)') GLBNBDOF
           
! GESTION DU REDEMARRAGE
         if(present(restart))then
            if(restart) GLBnbOptDOF = 0
         endif
         write(IOS_SOL, '(i0)') GLBnbOptDOF

! LES VARIABLES ESSENTIELLES 
         if(GLBNBDOF > 0) then 
            do i = 1, GLBNBDOF
              if(abs(MP%SD%DRECV_BUF(i))<=1.0d-20)then
                write(IOS_SOL,'(E24.17)') 0.0d0 
              else  
                write(IOS_SOL,'(E24.17)') MP%SD%DRECV_BUF(i) 
              endif
            enddo
         endif
      endif

! LES VARIABLES OPTIONNELLES
! GESTION DU REDEMARRAGE
      nbOpt = getMeshNbOptional(MP%SD%MD)
      if(present(restart))then
         if(restart) nbOpt = 0
      endif

      if(nbOpt > 0)then
! CONSTRUCTION DE LA MATRICE DE PROJECTION
         a       =  1.0d0/6.0d0
         b       =  1.0d0/160.d0
         c       = -1.0d0/480.0d0
        
         ProjMat = (/a, 0.0d0, b, 0.0d0, c, b, 0.0d0, c, c, b/)
         call DLLTFACTORIZE(4,ProjMat,err)
         
! RECUPERATION DE DONNEES         
         elNbVert  = getElNbVert(MP%SD%ED,err)
         elNbEdge  = getElNbEdge(MP%SD%ED,err)
         nbElement = getMeshNbElement(MP%SD%MD, err)

! PROJECTION ET ECRITURE DES VARIABLES OPTIONNELLES
! LA VISCOSITE
         nbF = MP%SD%nbFluid - 1
         if(MP%SD%OptVar(1))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call Viscosity
     &           (
     &           MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%FD%GammaUk, 
     &           MP%FD%muk(:,i), err
     &           )
               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &           (
     &           MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%FD%muk
     &           )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%FD%muk(k,1)*Psi(1:4,k)
     &                     * MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF, 
     &           err
     &           )               
         endif 
            
! LA VISCOSITE TURBULENTE 
         if(MP%SD%OptVar(2))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
               
               call EddyViscosity
     &         (
     &         MP%SD%TD, MP%SD%nbQuad3D, MP%FD%GammaUk, MP%FD%OmegaUk, 
     &         MP%FD%nuTurbk, err
     &         )
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%FD%nuTurbk(k)*Psi(1:4,k)
     &                      *MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )                          
         endif 
             
! LA DENSITE            
         if(MP%SD%OptVar(3))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call Density
     &           (
     &           MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%FD%rhok(:,i), 
     &           err
     &           )
               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &            (
     &            MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%FD%rhok
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%FD%rhok(k,1)*Psi(1:4,k)
     &                     * MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif             
                   
!  LE TEUR DU TAUX DES DEFORMATIONS COMPOSANTE 12
         if(MP%SD%OptVar(4))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(MP%FD%gradUk(1,2,k)+MP%FD%gradUk(2,1,k))
     &          *  Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif

!  LE TEUR DU TAUX DES DEFORMATIONS COMPOSANTE 13
         if(MP%SD%OptVar(5))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(MP%FD%gradUk(1,3,k)+MP%FD%gradUk(3,1,k))
     &          *  Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
               
! LE TEUR DU TAUX DES DEFORMATIONS COMPOSANTE 23  
         if(MP%SD%OptVar(6))then
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + 0.5d0*(MP%FD%gradUk(2,3,k)+MP%FD%gradUk(3,2,k))
     &          *  Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )                                     
         endif  
            
! LA VORTICITE COMPOSANTE 1 
         if(MP%SD%OptVar(7))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + (MP%FD%gradUk(3,2,k)-MP%FD%gradUk(2,3,k))
     &          *  Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
               
! LA VORTICITE COMPOSANTE 2   
         if(MP%SD%OptVar(8))then
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err) 
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + (MP%FD%gradUk(1,3,k)-MP%FD%gradUk(3,1,k))
     &          *  Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
               
! LA VORTICITE COMPOSANTE 3 
         if(MP%SD%OptVar(9))then
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + (MP%FD%gradUk(2,1,k)-MP%FD%gradUk(1,2,k))
     &          *  Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
            
!  LA DIVERGENCE U
         if(MP%SD%OptVar(10))then   
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          +(MP%FD%gradUk(1,1,k)
     &          + MP%FD%gradUk(2,2,k)
     &          + MP%FD%gradUk(3,3,k))
     &          * Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif

! CONDUCTIVITE THERMIQUE
         if(MP%SD%OptVar(11))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call ThermalConductivity
     &           (
     &           MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%HT%cvk(:,i), 
     &           err
     &           )
               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &                (
     &                MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%HT%cvk
     &                )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%HT%cvk(k,1)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
            
! CHALEUR SPECIFIQUE
         if(MP%SD%OptVar(12))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call SpecificHeat
     &           (
     &           MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%HT%ckk(:,i), 
     &           err
     &           )
               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &                (
     &                MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%HT%ckk)
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%HT%ckk(k,1)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
            
! LA DIFFUSIVITE THERMIQUE TURBULENTE 
         if(MP%SD%OptVar(13))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
               call EddyViscosity
     &         (
     &         MP%SD%TD, MP%SD%nbQuad3D, MP%FD%GammaUk, MP%FD%OmegaUk, 
     &         MP%FD%nuTurbk, err
     &         )

! DIFFUSIVITE THERMIQUE TURBULENTE
               call EddyThermalDiffusivity
     &         (  
     &         MP%SD%TD, MP%SD%nbQuad3D, MP%FD%nuTurbk, MP%HT%aTurbk, 
     &         err
     &         )
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%HT%aTurbk(k)*Psi(1:4,k)
     &                      *MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
         
! LA COURBURE
         if(MP%SD%OptVar(14))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
! INTERPOLATION DE LA COURBURE (J'UTILISE LA PREMIERE COMPOSANTE DU
! VECTEUR POUR FAIRE CA. CA EVITE D'ALLOUER....) 
               do i = 1, elNbVert
                  k = MP%SD%elVertInd(i)
                  MP%FD%CapForceLocCoef(1,i,1) = 0.0d0 
                  
                  do j = 1, MP%SD%nbFluid - 1
                     MP%FD%CapForceLocCoef(1,i,1) = 
     &               MP%FD%CapForceLocCoef(1,i,1) + MP%FD%kappa(k,j)
                  enddo 
               enddo 

! CALCUL DE LA COURBURE
               call InterpNI
     &         (
     &         MP%SD%P1NI,MP%FD%CapForceLocCoef(1,:,1),
     &         MP%FD%CapForcek(1,:,1),err
     &         )        

! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MP%FD%CapForcek(1,k,1)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif

! LA FORCE CAPILLAIRE COMPOSANTE
! COMPOSANTE 1
         if(MP%SD%OptVar(15))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
               
! INTERPOLATION DE LA FORCE CAPILLAIRE
               MP%FD%CapForceLocCoef(:,:,1) = 0.0d0
               do i = 1, elNbVert
                  k = MP%SD%elVertInd(i)
                  do j = 1, MP%SD%nbFluid - 1
                     MP%FD%CapForceLocCoef(:,i,1) = 
     &               MP%FD%CapForceLocCoef(:,i,1) 
     &             + MP%FD%CapForceGeoCoef(:,k,j)
                  enddo
               enddo 

! CALCUL DE LA FORCE CAPILLAIRE
               call InterpNI2
     &         (
     &         MP%SD%P1NI,MP%FD%CapForceLocCoef(:,:,1),
     &         MP%FD%CapForcek(:,:,1),err
     &         )
                  
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &            + MP%FD%CapForcek(1,k,1)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do j = 1,4
                  ProjVar(j) = Coeff(1)*PsiVert(1,j)
     &                       + Coeff(2)*PsiVert(2,j)
     &                       + Coeff(3)*PsiVert(3,j)
     &                       + Coeff(4)*PsiVert(4,j)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
               
! COMPOSANTE 2
         if(MP%SD%OptVar(16))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
               
! INTERPOLATION DE LA FORCE CAPILLAIRE
               MP%FD%CapForceLocCoef(:,:,1) = 0.0d0
               do i = 1, elNbVert
                  k = MP%SD%elVertInd(i)
                  do j = 1, MP%SD%nbFluid - 1
                     MP%FD%CapForceLocCoef(:,i,1) = 
     &               MP%FD%CapForceLocCoef(:,i,1) 
     &             + MP%FD%CapForceGeoCoef(:,k,j)
                  enddo
               enddo 

! CALCUL DE LA FORCE CAPILLAIRE
               call InterpNI2
     &         (
     &         MP%SD%P1NI,MP%FD%CapForceLocCoef(:,:,1),
     &         MP%FD%CapForcek(:,:,1),err
     &         )
                  
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &            + MP%FD%CapForcek(2,k,1)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do j = 1,4
                  ProjVar(j) = Coeff(1)*PsiVert(1,j)
     &                       + Coeff(2)*PsiVert(2,j)
     &                       + Coeff(3)*PsiVert(3,j)
     &                       + Coeff(4)*PsiVert(4,j)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
               
! COMPOSANTE 3
         if(MP%SD%OptVar(17))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
               
! INTERPOLATION DE LA FORCE CAPILLAIRE
               MP%FD%CapForceLocCoef(:,:,1) = 0.0d0
               do i = 1, elNbVert
                  k = MP%SD%elVertInd(i)
                  do j = 1, MP%SD%nbFluid - 1
                     MP%FD%CapForceLocCoef(:,i,1) = 
     &               MP%FD%CapForceLocCoef(:,i,1) 
     &             + MP%FD%CapForceGeoCoef(:,k,j)
                  enddo
               enddo 

! CALCUL DE LA FORCE CAPILLAIRE
               call InterpNI2
     &         (
     &         MP%SD%P1NI,MP%FD%CapForceLocCoef(:,:,1),
     &         MP%FD%CapForcek(:,:,1),err
     &         )
                  
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &            + MP%FD%CapForcek(3,k,1)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do j = 1,4
                  ProjVar(j) = Coeff(1)*PsiVert(1,j)
     &                       + Coeff(2)*PsiVert(2,j)
     &                       + Coeff(3)*PsiVert(3,j)
     &                       + Coeff(4)*PsiVert(4,j)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
            

! LA PERMEABILITE
         if(MP%SD%OptVar(18))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call Permeability
     &            (
     &            MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%EM%muk(:,i), 
     &            err
     &            )

               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &           (
     &           MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%EM%muk
     &           )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%EM%muk(k,1)*Psi(1:4,k)
     &                     * MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif

             
! LA DENSITE            
         if(MP%SD%OptVar(19))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err)
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call Resistivity
     &            (
     &            MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%EM%CurlHk, 
     &            MP%EM%rhok(:,i), MP%HT%Tk, MP%EM%Hk, MP%EM%muk(:,i),
     &            err
     &            )
               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &            (
     &            MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%EM%rhok
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%EM%rhok(k,1)*Psi(1:4,k)
     &                     * MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
                       
! LA DENSITE DE COURANT COMPOSANTE 1
         if(MP%SD%OptVar(20))then 
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MP%EM%CurlHk(1,k)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
               
! LA DENSITE DE COURANT COMPOSANTE 2  
         if(MP%SD%OptVar(21))then
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MP%EM%CurlHk(2,k)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
               
! LA DENSITE DE COURANT COMPOSANTE 3   
         if(MP%SD%OptVar(22))then
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          + MP%EM%CurlHk(3,k)*Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif
            
!  LA DIVERGENCE H
         if(MP%SD%OptVar(23))then   
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
               call  OptVarSetup(MP, e, SOL, err)
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &          +(MP%EM%gradHk(1,1,k)
     &          + MP%EM%gradHk(2,2,k)
     &          + MP%EM%gradHk(3,3,k))
     &          * Psi(1:4,k)*MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
            
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif

! LA VISCOSITE ELASTIQUE            
         if(MP%SD%OptVar(24))then   
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err) 
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call ElasticViscosity
     &           (
     &           MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%FD%etak(:,i), 
     &           err
     &           )
               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &            (
     &            MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%FD%etak
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%FD%etak(k,1)*Psi(1:4,k)
     &                     * MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif               

! LE TEMPS DE RELAXATION            
         if(MP%SD%OptVar(25))then   
            call DZEROS(4*GLBnbElement, MP%SD%DSEND_BUF)
            do e = 1, nbElement
! RECUPERATION DU MATERIAUX
               ElTag = getMeshElTag(MP%SD%MD, e, err)

               call  OptVarSetup(MP, e, SOL, err) 
! MULTIFLUIDE 
               do i = 1, MP%SD%nbFluid
                  call TimeRelaxation
     &           (
     &           MP%SD%PD, MP%SD%nbQuad3D, i, ElTag, MP%FD%lambdak(:,i), 
     &           err
     &           )
               enddo 
               
               if(nbF > 0)then
                  call PseudoConcMerge
     &            (
     &            MP%SD%nbQuad3D, MP%TR%FHatk, nbF, MP%FD%lambdak
     &            )
               endif
            
! INTEGRATION
               RHS = 0.0d0
               do k = 1,MP%SD%nbQuad3D
                  RHS(1:4) = RHS(1:4) 
     &                     + MP%FD%lambdak(k,1)*Psi(1:4,k)
     &                     * MP%SD%Weight3D(k)
               enddo
            
! PROJECTION            
               call DLLTSOLVE(4, ProjMat, Coeff, RHS, err)
               
! ECRITURE            
               do i = 1,4
                  ProjVar(i) = Coeff(1)*PsiVert(1,i)
     &                       + Coeff(2)*PsiVert(2,i)
     &                       + Coeff(3)*PsiVert(3,i)
     &                       + Coeff(4)*PsiVert(4,i)
               enddo
               
! AJOUT AU BUFFER D'ENVOI
               idum   = EPART(rank+1) - 1 + e
               elGlb  = EPERM(idum)
               FINDEX = 4*(elGlb-1) + 1
               LINDEX = 4*(elGlb-1) + 4
               MP%SD%DSEND_BUF(FINDEX:LINDEX) = ProjVar(1:4)            
            enddo
          
            call WriteOptVar 
     &           (
     &           rank, 4*GLBnbElement, MP%SD%DSEND_BUF, MP%SD%DRECV_BUF,
     &           err
     &           )              
         endif                           
      endif    
      
! LE MAITRE ECRIT
! COMMUNICATION
      call MPI_REDUCE
     &     (
     &     MP%SD%mass, mass, 1, MPI_DOUBLE, MPI_SUM, 0, 
     &     MPI_COMM_WORLD, err
     &     )
     
      call MPI_REDUCE
     &     (
     &     MP%SD%vols, vols, 3, MPI_DOUBLE, MPI_SUM, 0, 
     &     MPI_COMM_WORLD, err
     &     )
     
      if(.not. isDebit(MP%SD%MD)) MP%SD%debit = 0.0d0
      call MPI_REDUCE
     &     (
     &     MP%SD%debit, Debit, 1, MPI_DOUBLE, MPI_SUM, 0, 
     &     MPI_COMM_WORLD, err
     &     )

      if(.not. MP%SD%Maxwell) MP%SD%ACLOSS = 0.0d0
      call MPI_REDUCE
     &     (
     &     MP%SD%ACLOSS, acloss, 1, MPI_DOUBLE, MPI_SUM, 0, 
     &     MPI_COMM_WORLD, err
     &     )
     
      if(.not. isCurrent(MP%SD%MD)) MP%SD%current = 0.0d0
      call MPI_REDUCE
     &     (
     &     MP%SD%current, Current, 1, MPI_DOUBLE, MPI_SUM, 0, 
     &     MPI_COMM_WORLD, err
     &     )

! AUTRES DONNEES NECESSAIRES AU REDEMARRAGE (NON LUES PAR LE POSTPROC)  
! RECUPERATION DES PAS DE TEMPS COURANTS  
      if(rank==0)then
         dt = getTimeStep(MP%SD%TSD, err)

         write(IOS_SOL, '(E24.17)')  time
         write(IOS_SOL, '(E24.17)')  dt
         write(IOS_SOL, '(E24.17)')  mass
         write(IOS_SOL, '(3E24.17)') vols
         write(IOS_SOL, '(E24.17)')  Debit
         write(IOS_SOL, '(E24.17)')  Current
         write(IOS_SOL, '(E24.17)')  ACLOSS

         close(IOS_SOL)
         
         CALL SYSTEM('gzip -9 -f '//trim(filename_ext))

! ECRITURE DE LA MASSE ET DU VOLUME 
         open
     &   (
     &   unit=IOS_MASS,file=trim(IOS_MASSFILE),action='write',
     &   position='append'
     &   )
         write(IOS_MASS, '(E23.16,1x,E23.16)') time, mass
         close(IOS_MASS)
      
         open
     &   (
     &   unit=IOS_VOL,file=trim(IOS_VOLFILE),action='write',
     &   position='append'
     &   )
         write(IOS_VOL, '(E23.16,1x,3E23.16)') time, vols
         close(IOS_VOL)

         open
     &   (
     &   unit=IOS_ACL,file=trim(IOS_ACLFILE),action='write',
     &   position='append'
     &   )
         write(IOS_ACL, '(E23.16,1x,3E23.16)') time, ACLOSS
         close(IOS_ACL)
      endif
      
      call delNI(PsiNI,err)

! CETTE BARRIERE PERMET DE S'ASSURER DE L'IMPRESSION DU FICHIER SI CA 
! NE CONVERGE PAS
      call MPI_BARRIER(MPI_COMM_WORLD,err)
      
      err = OK()
      return 
      end subroutine WriteSolution      
!======================================================================!
! A RENDRE //                                                          !
!======================================================================!
      subroutine ReadSolution
     &  (
     &  MP, filename, maxTimeStep, timeStep, t, dt, SOL, RESTART, 
     &  err
     &  )
! ARGUMENT(S)
      type(MultiPhysicsData), intent(inout)           :: MP
      character(len=*), intent(in)                    :: filename
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: timeStep
      double precision, dimension(:), intent(inout)   :: t
      double precision, intent(inout)                 :: dt
      type(DoublePointer), dimension(:), intent(inout):: SOL
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: rank
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: iterNb
      integer                                   :: nbUnknown
      integer                                   :: nbDOF
      integer                                   :: LocNbDOF
      integer                                   :: nbOptDOF
      double precision                          :: mass
      double precision, dimension(3)            :: vols
      double precision                          :: Debit
      double precision                          :: ACLOSS 
      double precision                          :: current
      integer                                   :: idum
      integer                                   :: nbz
      integer                                   :: nbOfZero
      double precision                          :: ddum
      integer, dimension(:),pointer             :: EXPAND
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message

! INITIALISATION
      timeStep = 0
      from     = 'ReadSolution'
      message  = ''
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)  
! CHARGEMENT DE LA SOLUTION INITIALE OU DE REDEMARRAGE
      open(unit=IOS_SOL, file=trim(filename), action='read')
      read(IOS_SOL,*) iterNb
      
! VERIFICATION 
      restart = .false.
      if(iterNb < 0) then
        timeStep = 0
        close(IOS_SOL)
        err = OK()
        return
      endif
        
      call getMeshExpand(MP%SD%MD, EXPAND, err)

      read(IOS_SOL,*) nbDOF
      read(IOS_SOL,*) nbOptDOF

! VERIFICATION 
      if(nbDOF /= getMeshGlbNbDOF(MP%SD%MD,err))then 
        err = FAILURE()
        call WriteErrMessage(err, from,'file nbDOF /= nbDOF')
        return
      endif

      if(rank==0)then 
! LECTURE DES DONNEES     
        do i = 1, nbDOF
           read(IOS_SOL,*) MP%SD%DSEND_BUF(i)!SOL(1)%DP(i)
        enddo  
! LECTURE DE DONNEES OPTIONNELLES
        do i = 1,nbOptDOF
           read(IOS_SOL,*) ddum
        enddo
      
! LECTURE DES AUTRES DONNEES NECESSAIRES AU REDEMARRAGE
        read(IOS_SOL,*) t(1)
        read(IOS_SOL,*) dt
        read(IOS_SOL,*) mass
        read(IOS_SOL,*) vols
        read(IOS_SOL,*) Debit
        read(IOS_SOL,*) Current
        read(IOS_SOL,*) ACLoss

        close(IOS_SOL) 
      

      else

        close(IOS_SOL)

      endif
! COMMUNICATION DES DONNEES 
      call MPI_BARRIER(MPI_COMM_WORLD,err)
      call MPI_BCAST
     &     (
     &     t(1), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD, err 
     &     )
      call MPI_BCAST
     &     (
     &     dt, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD, err 
     &     )
      call MPI_BCAST
     &     (
     &     MP%SD%DSEND_BUF, nbDOF, MPI_DOUBLE, 0, MPI_COMM_WORLD, err
     &     )
! ON VA CHERCHER LES DDLS RELIES AU PROC
      LocNbDOF = getMeshNbDOF(MP%SD%MD, err)
      do i = 1, LocNbDOF
        SOL(1)%DP(i) = MP%SD%DSEND_BUF(EXPAND(i))
      enddo 

! FICHIER DE SOLUTION ITINIAL (ON PEUT ARRETER ICI)
      if(iterNb == 0)then
        timeStep = 0
        err = OK()
        return
      endif

! C'EST UN FICHIER DE REDEMARRAGE      
      if(iterNb > 1 .and. MP%SD%unsteady)then

! COMMUNICATION DES DONNEES 
        call MPI_BARRIER(MPI_COMM_WORLD,err)
        call MPI_BCAST
     &     (
     &     iterNb, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, err 
     &     ) 
        call MPI_BCAST
     &     (
     &     mass, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD, err 
     &     )
        call MPI_BCAST
     &     (
     &     vols, 3, MPI_DOUBLE, 0, MPI_COMM_WORLD, err 
     &     )
        call MPI_BCAST
     &     (
     &     Debit, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD, err 
     &     )
        call MPI_BCAST
     &     (
     &     Current, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD, err 
     &     )
        call MPI_BCAST
     &     (
     &     ACLOSS, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD, err 
     &     )

        timeStep       = iterNb
        MP%SD%mass     = mass
        MP%SD%vols     = vols
        MP%SD%Debit    = Debit   
        MP%SD%Current  = Current
        MP%SD%ACLOSS   = ACLOSS
         
! C'EST UN FICHIER DE REDEMARRAGE
        restart = .true.
           
        idum = iterNb 

        do i = 2, MAXNBSOL
          idum = idum - 1
          if(rank==0)then
            call ReadRestartSOL
     &           (
     &            MP,idum,maxTimeStep,t(i),MP%SD%DSEND_BUF,err
     &           )!SOL(i)%DP,err) 
          endif 
! COMMUNICATION DE LA SOLUTION
          call MPI_BARRIER(MPI_COMM_WORLD,err)
          call MPI_BCAST
     &     (
     &     MP%SD%DSEND_BUF, nbDOF, MPI_DOUBLE, 0, MPI_COMM_WORLD, err
     &     )
! ON VA CHERCHER LES DDLS RELIES AU PROC
          do j = 1, LocNbDOF
            SOL(i)%DP(j) = MP%SD%DSEND_BUF(EXPAND(j))
          enddo 
        enddo
! COMMUNICATION DES DONNEES 
        call MPI_BARRIER(MPI_COMM_WORLD,err)
        call MPI_BCAST
     &     (
     & t(2:MAXNBSOL), (MAXNBSOL-1), MPI_DOUBLE, 0, MPI_COMM_WORLD, err
     &     )

      else
        err = FAILURE()
        message = 'Un redemarrage necessite au moins 2 fichiers *.sol.'
        call WriteErrMessage(err, from, message)
      endif
      
      nullify(EXPAND)

      err = OK()
      return
      end subroutine ReadSolution
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine ReadRestartSOL(MP, iterNb, maxTimeStep, t,SOL, err)
      implicit none
! ARGUMENTS
      type(MultiPhysicsData), intent(inout)           :: MP
      integer, intent(in)                             :: iterNb
      integer, intent(in)                             :: maxTimeStep
      double precision, intent(inout)                 :: t
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i  
      integer                                   :: idum
      double precision                          :: ddum
      integer                                   :: nbDOF
      integer                                   :: nbOptDOF
      integer                                   :: nbz
      integer                                   :: nbOfZero
      character(len=CST_BUFFLEN)                :: filename_ext = ''
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message

! INITIALISATION
      from     = 'ReadSolution'
      message  = ''      
      
! IDENTIFICATION DU PROCHAIN FICHIER A CONSULTER    
      nbOfZero = FLOOR(LOG10(1.0d0*maxTimeStep))
      filename_ext = 'iter_'
      nbz = 0
      if(iterNb/=0) nbz = FLOOR(LOG10(1.0d0*abs(iterNb)))

      if(nbOfZero /= 0 .and.  nbz < nbOfZero)then
         do i = 1, nbOfZero - nbz
            filename_ext = trim(filename_ext)//'0'
         enddo
      endif

      idum = iterNb 
      if(idum < 0) idum = 0 
            
      filename_ext = trim(filename_ext)//trim(itoaF95(abs(idum))) 
      filename_ext = trim(filename_ext)//'.sol'

! CHARGEMENT DE LA SOLUTION INITIALE OU DE REDEMARRAGE
      open(unit=IOS_SOL, file=trim(filename_ext), action='read')
      read(IOS_SOL,*) idum
      read(IOS_SOL,*) nbDOF
      read(IOS_SOL,*) nbOptDOF
      
! VERIFICATION 
      if(nbDOF /= getMeshGlbNbDOF(MP%SD%MD,err))then 
         err = FAILURE()
         call WriteErrMessage(err,from,'file nbDOF /= nbDOF')
         return
      endif  
         
! LECTURE DES DONNEES     
      do i = 1, nbDOF
         read(IOS_SOL,*) SOL(i)
      enddo      
         
! LECTURE DE DONNEES OPTIONNELLES
      do i = 1,nbOptDOF
         read(IOS_SOL,*) ddum
      enddo
      
! LECTURE DES AUTRES DONNEES NECESSAIRES AU REDEMARRAGE
      read(IOS_SOL,*) t
      
      close(IOS_SOL) 
      end subroutine ReadRestartSOL      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SolutionInitialize
     &  (
     &  MP, maxTimeStep, iterNb, t, dt, SOL, RESTART, err
     &  )
      implicit none     
! ARGUMENT(S)
      type(MultiPhysicsData), intent(inout)           :: MP
      integer, intent(in)                             :: maxTimeStep
      integer, intent(inout)                          :: iterNb
      double precision, dimension(:), intent(inout)   :: t
      double precision, intent(inout)                 :: dt
      type(DoublePointer), dimension(:), intent(inout):: SOL
      logical, intent(inout)                          :: RESTART
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: i
      integer                                         :: nbDOF
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''

      character(len=16)                               :: filename
      integer                                         :: c
      integer                                         :: rank
      double precision                                :: tdum 
      
! INITIALISATION
      from = 'SolutionInitialize'
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)

! CHARGEMENT DE LA SOLUITON INITIALE  
      call SetInitialSolution(MP%SD%MD, SOL(1)%DP, err)

      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage(err,from, message)
         return
      endif  

! ON VERIFIE S'IL Y EN A UNE FOURINE DAN UN FICHIER ET ON ECRASE 
      call ReadSolution
     &  (
     &  MP, 'Daryl.sol', maxTimeStep, iterNb, t, dt, SOL, RESTART, 
     &  err
     &  )     
      if(err /= 0) then
         err = FAILURE()
         message = 'ReadSolution'
         call WriteErrMessage(err,from, message)
         return
      endif 
      
      if(.not. RESTART)then      
! IMPOSITION DES CONDITIONS FRONTIERES
         t(1)  = 0.0d0
         call BoundaryCondition(MP, t(1), SOL(1)%DP, err)
         if(err /= 0) then
            err = FAILURE()
            message = 'SetInitialSolution'
            call WriteErrMessage(err,from, message)
            return
         endif
         
         t(1) = -dt
         do i = 2, MAXNBSOL
            t(i) = t(i-1) - dt
            call BoundaryCondition(MP, t(i-1), SOL(i)%DP, err)
         enddo
      endif
      
! INITIALISATION DE LA PSEUDO-CONCENTRATION
      if(MP%SD%nbFluid > 1)then
! ON FORCE LA MISE-A-JOUR INITIALE
         do i = 1,MP%SD%nbFluid -1
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &      )
            
            call FreeSurfLocalize(MP%TR,MP%SD,i,SOL(1)%DP,err)
            if(.not. RESTART) then 
               call FreeSurfUpdate(MP%TR,MP%SD,i,SOL(1)%DP,0,err,.true.)
            else
               call FreeSurfUpdate(MP%TR,MP%SD,i,SOL(1)%DP,1,err,.true.)
            endif

            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &      )
            if(IOS_STATISTICS  .and. rank==0)then
               call runtime('Initialisation de F', ti, tf) 
            endif 
            
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &      )
            
            call CapForceLinFitting(MP%FD,MP%TR,MP%SD,i,SOL(1)%DP,err)
            if(err /= OK()) then 
               err = FAILURE()
               call WriteErrMessage(err, from, 'Force capillaire')
               return
            endif

            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &      )
            if(IOS_STATISTICS .and. rank==0)then
               call runtime('Reconstruction des derivees', ti, tf)     
            endif
         enddo
      endif
          
      err = OK()
      return
      end subroutine SolutionInitialize
!======================================================================!
!                                                                      !
!======================================================================!            
      subroutine BoundaryCondition(MP, time, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(MultiPhysicsData), intent(inout)           :: MP
      double precision, intent(in)                    :: time
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      
! INITIALISATION
      from = 'BoundaryCondition'
      
! IMPOSITION DES CONDITION DE DIRICHLET
      call DirichletUpdate(MP%SD%MD, SOL, time, err)
      if(err /= 0) then 
         err = FAILURE()
         message = 'DirichletUpdate'
         call WriteErrMessage(err,from, message)
         return
      endif
      
      err = OK()
      return
      end subroutine BoundaryCondition     
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine SolutionUpdate(MP, SOL, err)
      implicit none     
! ARGUMENT(S)
      type(MultiPhysicsData), intent(inout)           :: MP
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

 ! VARIABLES
      integer                                         :: i
      double precision                                :: ti, tf
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message = ''
      integer                                         :: rank
      double precision                                :: tdum
      
! INITIALISATION
      from = 'SolutionUpdate'
      
! ON EFFECTUE LES MISE A JOURS NECESSAIRE
! RECONSTRUCTION DES DERIVEES DE LA PSEUDO-CONCENTRATION SI NECESSAIRE
      if(MP%SD%nbFluid > 1)then
         call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
         
         do i = 1 , MP%SD%nbFluid - 1
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &      )
     
            call CapForceLinFitting(MP%FD,MP%TR,MP%SD,i,SOL,err)
            if(err /= OK()) then 
               err = FAILURE()
               call WriteErrMessage(err, from, 'Force capillaire')
               return
            endif

            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &      )
            if(IOS_STATISTICS .and. rank==0) 
     &      call runtime('Reconstruction des derivees', ti, tf)
         enddo
      endif   
      
      err = OK()
      return
      end subroutine SolutionUpdate   
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine TimeStepInitialize(MP, SOL, dSOLdt, SOLCj, err)
      implicit none 
! ARGUMENTS
      type(MultiPhysicsData), intent(inout)           :: MP
      type(DoublePointer), dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout)   :: dSOLdt
      double precision                                :: SOLCj
      integer, intent(out)                            :: err

! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
      
! INITIALISATION
      from = 'TimeStepInitialize'      
      

      err = OK()
      return
      end subroutine  TimeStepInitialize         
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine TimeStepUpdate
     &   (
     &   MP,time,SOL,dSOLdt,realloc,err
     &   )
      implicit none 
! ARGUMENTS
      type(MultiPhysicsData), intent(inout)           :: MP
      double precision, intent(in)                    :: time
      type(DoublePointer), dimension(:), intent(inout):: SOL
      double precision, dimension(:), intent(inout)   :: dSOLdt
      logical, intent(out)                            :: realloc
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i
      double precision                          :: ti, tf
      double precision                          :: tdum
      integer                                   :: rank
      
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message = ''     
      
! INITIALISATION
      from = 'TimeStepUpdate'    
      
! MISE A JOURS DE LA PSEUDO-CONCENTRATION
      if(MP%SD%nbFluid > 1)then
         call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
         
         do i = 1, MP%SD%nbFluid - 1
         
            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, ti, 1, MPI_DOUBLE, MPI_MIN, 0, MPI_COMM_WORLD, err
     &      )
     
! ON FORCE LA MISE-A-JOUR INITIALE     
            call FreeSurfLocalize(MP%TR,MP%SD,i,SOL(1)%DP,err)
            call FreeSurfUpdate(MP%TR,MP%SD,i,SOL(1)%DP,1,err)

            call cpu_time(time=tdum)
            if(IOS_STATISTICS) call MPI_REDUCE
     &      (
     &      tdum, tf, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD, err
     &      )
            if(IOS_STATISTICS .and. rank==0) 
     &         call runtime('Initialisation de F', ti, tf) 
         enddo
      endif      

! MISE-A-JOURS DES DOMAINES FICTIFS
      realloc = .false.
! RETOUR RAPIDE
      if(time <= 0.0d0) then 
         err = OK()
         return
      endif
      
! MISE A JOUR  DES CONDITIONS FRONTIERES
      call BoundaryCondition(MP, time, SOL(1)%DP, err)
      if(err /= 0) then
         err = FAILURE()
         message = 'SetInitialSolution'
         call WriteErrMessage(err,from, message)
         return
      endif   

      err = OK()
      return
      end subroutine  TimeStepUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGElSolveur
     &           (
     &            MP, e, time, SOL, dSOLdt, SOLCj, RENUM,  
     &            ResNRMP, dSOLNRMP, SOLNRMP, dSOLNRMINF, P, ShareDDL,
     &            err
     &           ) 
      implicit none
! ARGUMENTS 
      type(MultiPhysicsData), pointer                  :: MP 
      integer                                          :: e 
      double precision, intent(in)                     :: time
      double precision, dimension(:), intent(inout)    :: SOL
      double precision, dimension(:), intent(in)       :: dSOLdt
      double precision                                 :: SOLCj
      integer, dimension(:), intent(inout)             :: RENUM 
      double precision, intent(inout)                  :: ResNRMP
      double precision, intent(inout)                  :: dSOLNRMP
      double precision, intent(inout)                  :: SOLNRMP 
      double precision, intent(inout)                  :: dSOLNRMINF 
      double precision, intent(in)                     :: P 
      double precision, dimension(:), intent(in)       :: ShareDDL  
      integer, intent(inout)                           :: err 

! VARIABLES
      integer                                 :: elNbVert 
      integer                                 :: elNbEdge
      integer                                 :: elNbFaceVert
      integer                                 :: idum 
      integer                                 :: ind 
      integer                                 :: idum1 
      integer                                 :: idum2 
      integer                                 :: idum3 
      integer                                 :: i 
      integer                                 :: j 
      integer                                 :: k 
      integer                                 :: l 
      integer                                 :: n 
      integer                                 :: r 
      integer                                 :: s
      integer                                 :: eA
      integer                                 :: flag 
      integer                                 :: elTag
      integer                                 :: nbInflowTag
      integer                                 :: nbGeonode
      integer, dimension(16)                  :: inflowTag
      integer, dimension(6,4)                 :: FaceNod 
      integer, dimension(4), parameter        :: NodExclu  = (/4,3,1,2/)
      integer, dimension(4,3)                 :: Face2Edge
      double precision, dimension(3)          :: vect 
      double precision, dimension(3)          :: coord
      double precision, dimension(3)          :: dtmp
      integer, dimension(:,:,:), pointer      :: Neighbor  => NULL()  
      integer, dimension(:,:), pointer        :: TagFace   => NULL()        
      integer, dimension(:,:), pointer        ::elFaceGraph=> NULL()
      integer, dimension(:,:), pointer        ::ElEdgeGraph=> NULL()
      integer, dimension(:,:), pointer        :: connect   => NULL()
      double precision                        :: ddum 
      double precision                        :: jac 
      double precision                        :: val 
      double precision                        :: FMAX 
      double precision                        :: FMIN 
      double precision,dimension(:,:),pointer :: Phi2D
      double precision,dimension(:,:,:),pointer:: BkGradPhi2D  
      double precision,dimension(:,:,:),pointer:: Psi2D
      character(len=5)                        :: var 
      logical                                 :: GO 
      logical                                 :: ldum 
      character(len=32)                       :: message 
      character(len=8)                        :: from 
      integer                                 :: rank

      type(SharedData), pointer               :: SD
      type(FluidDynData), pointer             :: FD
      type(TransportData), pointer            :: TR
      type(PorousMediaData), pointer          :: PM
      type(ElectroMagData), pointer           :: EM
      type(HeatData), pointer                 :: HT

!     FONCTIONS
      double precision                        :: DNRM2
      external                                :: DNRM2

      from = 'DGElSolveur'

      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)

! INITIALISATION DES STRUCTURES DE DONNEES
! CA REND LE CODE PLUS LISIBLE
      SD => MP%SD 
      FD => MP%FD 
      TR => MP%TR
      PM => MP%PM
      EM => MP%EM 
      HT => MP%HT

! INFORMATION SUR LE MAILLAGE
      nbGeoNode = getMeshNbGeoNode(SD%MD, err)

! ON CONSTRUIT LA TABLE DE CORRESPONDANCE ENTRE LES FACES ET NOEUDS
      FaceNod(1:6,1) = (/1,2,3,5,6,7/)
      FaceNod(1:6,2) = (/1,2,4,5,8,9/)
      FaceNod(1:6,3) = (/2,3,4,6,9,10/)
      FaceNod(1:6,4) = (/1,3,4,8,7,10/)

! ON CONSTRUIT LA TABLE DE CORRESPONDANCE ENTRE LES FACES ET LES DDLS 
! EDGE VECTORIAUX 
! EX. Face2Edge(i,j) : LA FACE i CONTIENT LE EDGE j
! SELON LES TABLES ElFaceGraph et ElEdgeGraph
      Face2Edge(1,1)  = 1 
      Face2Edge(1,2)  = 2 
      Face2Edge(1,3)  = 3 
      Face2Edge(2,1)  = 1 
      Face2Edge(2,2)  = 4 
      Face2Edge(2,3)  = 5 
      Face2Edge(3,1)  = 2 
      Face2Edge(3,2)  = 5
      Face2Edge(3,3)  = 6 
      Face2Edge(4,1)  = 3 
      Face2Edge(4,2)  = 4 
      Face2Edge(4,3)  = 6

! ACQUISITION DES TAGS DE INFLOW
      nbInflowTag = getnbInflowTag(err)
      if(size(inflowTag,1)<=nbInflowTag)then 
        err = MEMORY_ERR()
        message = 'Augmenter la taille du vecteur inflowTag'
        call WriteErrMessage(err, from, message)
        return
      endif 
! ON CHERCHE LES TAGS DES SURFACES 
! ATTENTION : ON PERMET 16 FACES, SI VOUS VOULEZ PLUS, CHANGEZ LA 
!             DIMENSION DE inflowTag
      call getInflowTag(inflowTag, nbInflowTag, err)
      call getMeshConnect(SD%MD, connect, err)
      
!----------------------------------------------------------------------!
!                        INFORMATIONS SUR ELEMENT

      call getMeshNeighbor(SD%MD, Neighbor, err)
      call getMeshTagFace(SD%MD, TagFace, err)
      elNbVert   = getElNbVert(SD%ED, err)
      elNbEdge   = getElNbEdge(SD%ED, err)
      elNbFaceVert = getElNbFaceVert(SD%ED, err)
      call getMeshElNumbr(SD%MD,e,SD%elNumbr, err)
      call getMeshElVertex(SD%MD, e, SD%elVert, err)
      call getMeshElVertInd(SD%MD,e,SD%elVertInd,err)
      SD%FaceDW(1:3,1:elNbVert) = SD%elVert(1:3,1:elNbVert)
     
      if(SD%isDGP2)then 
        call getMeshElEdgeNodeCoord
     &         (
     &          SD%MD, e, 
     &          SD%FaceDW(1:3,elNbVert+1:elNbVert+elNbEdge), 
     &          err
     &         )
      endif

! CALCULE DE LA TAILLE DE L'ELEMENT E
      call elDimension(SD%ED, SD%elVert, SD%elDim, err)
        
! LA MATRICE DE TRANSFORMATION DES DERIVEES
      call BkMat(SD%elVert, SD%Bk, jac, err)

! POUR L'INTEGRATION NUMERIQUE
      SD%absJac3D = abs(jac)

! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
      call coord2CoordK
     &  ( 
     &  SD%Quad3D, SD%nbQuad3D, SD%elVert, SD%Quad3DK, err
     &  )

! INFORMATIONS SUR LES FACES
      do i = 1, SD%elNbFace 

! INITIALISATION
        call DZEROS(3,SD%FaceDW(1:3,elNbVert+elNbEdge+16))
        SD%BndFace(i) = .false.
        do j = 1, SD%nbFaceNod
          ind = FaceNod(j,i)
          SD%FaceElCoord(i,1:3,j) = SD%FaceDW(1:3,ind)
          if(j<=elNbFaceVert)then
            SD%FaceDW(1:3,elNbVert+elNbEdge+16) = 
     &        SD%FaceDW(1:3,elNbVert+elNbEdge+16) + 
     &        SD%FaceElCoord(i,1:3,j)
          endif
        enddo 

!   COORDONNEES DU BARYCENTRE
        SD%FaceDW(1:3,elNbVert+elNbEdge+16) = 
     &               SD%FaceDW(1:3,elNbVert+elNbEdge+16)/3.0d0

! TRANSFERT DES POINTS DE GAUSS DU TRIANGLE 2D SUR LA FACE DU
! TETRAEDRE 
        call coord2DCoord3D
     &       (
     &        SD%Quad2D, SD%nbQuad2D, 
     &        SD%FaceElCoord(i,1:3,1:elNbFaceVert), SD%elVert, 
     &        SD%FaceQuad2D(i,1:3,1:SD%nbQuad2D), err
     &       ) 
! CALCUL DU JACOBIEN ET DE LA NORMALE DE LA FACE
        SD%FaceJac2D(i) = AreaJacobian
     &                    (
     &                     SD%FaceElCoord(i,1:3,1:elNbFaceVert),
     &                     SD%FaceNormal(i,1:3)
     &                    )

        call DirectionNormal
     &       (
     &        SD%FaceNormal(i,1:3),  
     &        SD%FaceDW(1:3,elNbVert+elNbEdge+16), 
     &        SD%elVert(1:3,NodExclu(i))
     &       )

! NOTE LES ELEMENTS SUR LA FRONTIERE
        eA = Neighbor(e,i,1)
        if(eA == 0) SD%BndFace(i) = .true.

      enddo

! INITIALISATION DES FACES A RENUMEROTER
      call IZEROS(SD%elNbFace, RENUM)
      GO = .false.
!----------------------------------------------------------------------!
!                           CHAMP DE VITESSE
      if(getVarDOF(SD%ED, 'U1', err)>0)then
! LES COEFFICIENTS 
        i = 1
        j = FD%nbPhiU
        call getElVarCoef(SD%ED,'U1',SD%elNumbr,SOL,FD%U(i:j),err)
         
        i =   FD%nbPhiU + 1
        j = 2*FD%nbPhiU
        call getElVarCoef(SD%ED,'U2',SD%elNumbr,SOL,FD%U(i:j),err)
          
        i = 2*FD%nbPhiU + 1
        j = 3*FD%nbPhiU
        call getElVarCoef(SD%ED,'U3',SD%elNumbr,SOL,FD%U(i:j),err)

! TRANSFORMATION DES INTERPOLANTS
        call evalBkNIGrad(FD%UNI, SD%Bk, err)
        call evalBkNIHes(FD%UNI, SD%Bk, err)
        call getNI(FD%UNI, FD%PhiU, err)
        call getBkNIGrad(FD%UNI, FD%BkGradPhiU, err)
        call getBKNIHes(FD%UNI, FD%BkHesPhiU, err)
        
! INTERPOLATION DE U EN TOUT POINT DE GAUSS
        call VectInterpNI(FD%UNI, FD%U, FD%Uk, err)

! INTERPOLATION DE GRADU EN TOUT POINT DE GAUSS
        call VectInterpBkNIGrad(FD%UNI, FD%U, FD%GradUk,err)

! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
        call VectInterpBkNIGamma(FD%UNI, FD%U, FD%GammaUk,err)
          
        n  = 1
        GO = .false.
        do i = 1, SD%elNbFace

! EVALUATION DU CHAMP SUR LES POINTS DE GAUSS DE LA FACE
          call evalNI
     &         (
     &          FD%UNI2D, SD%FaceQuad2D(i,1:3,1:SD%nbQuad2D), 
     &          SD%nbQuad2D, err
     &         )

          call VectInterpNI
     &         (
     &          FD%UNI2D, FD%U, FD%FaceUk(1:3,1:SD%nbQuad2D,i), err
     &         )
          
          call DZEROS(3,SD%FaceDW(1:3,1))
          do j = 1, SD%nbQuad2D
            SD%FaceDW(1,1) = SD%FaceDW(1,1) + 
     &                                FD%FaceUk(1,j,i)
            SD%FaceDW(2,1) = SD%FaceDW(2,1) + 
     &                                FD%FaceUk(2,j,i)
            SD%FaceDW(3,1) = SD%FaceDW(3,1) + 
     &                                FD%FaceUk(3,j,i)
          enddo
          SD%FaceDW(1:3,1) = SD%FaceDW(1:3,1)/SD%nbQuad2D

          SD%FaceDW(5,1) = 
     &              SD%FaceDW(1,1)*SD%FaceNormal(i,1)+
     &              SD%FaceDW(2,1)*SD%FaceNormal(i,2)+
     &              SD%FaceDW(3,1)*SD%FaceNormal(i,3)

! NOTE LES FACES INFLOWS 
          SD%InflowFace(i) = .false.
          if(SD%FaceDW(5,1)<0.0d0)then
            SD%InflowFace(i) = .true.
            GO = .true.
          endif 

! ACQUISITION DE LA NUMEROTATION DU OUTFLOW
! (NECESSAIRE A LA RENUMEROTATION DES ELEMENTS)
          if(.not. SD%InflowFace(i))then 
            eA = Neighbor(e,i,1)
            if(eA/=0)then 
              RENUM(n) = eA 
              n = n + 1
            endif
          endif
        enddo 

      elseif(getVarDOF(SD%ED, 'U', err)>0)then 
! L'ORIENTATION DES FACES
        call getElFaceGraph(SD%ED, elFaceGraph,err)
        SD%elFaceSign(1:SD%elNbFace) = 
     &          FaceVectSign(SD%ED,SD%elVertInd,elFaceGraph,SD%elNbFace)

! LES COEFFICIENTS 
        i = 1
        j = PM%nbPsiU
        call getElVarCoef(SD%ED,'U',SD%elNumbr,SOL,PM%U(i:j),err)
         
! TRANSFORMATION DES INTERPOLANTS
        call evalBkVI(PM%UVI, SD%Bk, SD%elFaceSign, err)
        call evalBkVIGrad(PM%UVI, SD%Bk, SD%elFaceSign, err)

        call getBkVI(PM%UVI, PM%BkPsiU, err)
        call getBkVIGrad(PM%UVI, PM%BkGradPsiU, err)

! INTERPOLATION DE h EN TOUT POINT DE Quad
        call InterpBkVI(PM%UVI, PM%U, PM%Uk, err)

! INTERPOLATION DE h EN TOUT POINT DE Quad
        call InterpBkVIGrad(PM%UVI, PM%U, PM%GradUk, err)
        
        n  = 1
        GO = .false.
        do i = 1, SD%elNbFace

! EVALUATION DU CHAMP SUR LES POINTS DE GAUSS DE LA FACE
!           call getBkVI(PM%UVI2D, PM%BkPsiU, err)
          call evalVI
     &         (
     &          PM%UVI2D, SD%FaceQuad2D(i,1:3,1:SD%nbQuad2D), 
     &          SD%nbQuad2D, err
     &         )

          call evalBkVI(PM%UVI2D, SD%Bk, SD%elFaceSign, err)

          call InterpBkVI
     &         (
     &          PM%UVI2D, PM%U, PM%FaceUk(1:3,1:SD%nbQuad2D,i), err
     &         )
          
          call DZEROS(3,SD%FaceDW(1:3,1))
          do j = 1, SD%nbQuad2D

            SD%FaceDW(1,1) = SD%FaceDW(1,1) + 
     &                                PM%FaceUk(1,j,i)
            SD%FaceDW(2,1) = SD%FaceDW(2,1) + 
     &                                PM%FaceUk(2,j,i)
            SD%FaceDW(3,1) = SD%FaceDW(3,1) + 
     &                                PM%FaceUk(3,j,i)
          enddo
          SD%FaceDW(1:3,1) = SD%FaceDW(1:3,1)/SD%nbQuad2D
      
          SD%FaceDW(5,1) = 
     &              SD%FaceDW(1,1)*SD%FaceNormal(i,1)+
     &              SD%FaceDW(2,1)*SD%FaceNormal(i,2)+
     &              SD%FaceDW(3,1)*SD%FaceNormal(i,3)

! NOTE LES FACES INFLOWS 
          SD%InflowFace(i) = .false.
          if(SD%FaceDW(5,1)<0.0d0)then
            SD%InflowFace(i) = .true.
            GO = .true.
          endif 

! ACQUISITION DE LA NUMEROTATION DU OUTFLOW
! (NECESSAIRE A LA RENUMEROTATION DES ELEMENTS)
          if(.not. SD%InflowFace(i))then 
            eA = Neighbor(e,i,1)
            if(eA/=0)then 
              RENUM(n) = eA 
              n = n + 1
            endif
          endif
        enddo 

      elseif(SD%Transport .and. TR%DG)then
! ON DEMANDE LA VITESSE DE L'UTILISATEUR
        call UserDefVar
     &       (
     &        'U1', SD%nbQuad3D, SD%Quad3DK, time, FD%Uk(1,:)
     &       )
       
        call UserDefVar
     &       (
     &        'U2', SD%nbQuad3D, SD%Quad3DK, time, FD%Uk(2,:)
     &       )
       
        call UserDefVar
     &       (
     &        'U3', SD%nbQuad3D, SD%Quad3DK, time, FD%Uk(3,:)
     &       )

        n  = 1 
        GO = .false.
        do i = 1, SD%elNbFace

! EVALUATION DU CHAMP SUR LES POINTS DE GAUSS DE LA FACE
! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
          call coord2CoordK
     &        ( 
     &         SD%FaceQuad2D(i,1:3,1:SD%nbQuad2D), SD%nbQuad2D, 
     &         SD%elVert, SD%FaceDW(1:3,1:SD%nbQuad2D), err
     &        )
          call UserDefVar
     &         (
     &          'U1', SD%nbQuad2D, SD%FaceDW(1:3,1:SD%nbQuad2D), 
     &          time, FD%FaceUk(1,1:SD%nbQuad2D,i)
     &         )
       
          call UserDefVar
     &         (
     &          'U2', SD%nbQuad2D, SD%FaceDW(1:3,1:SD%nbQuad2D), 
     &          time, FD%FaceUk(2,1:SD%nbQuad2D,i)
     &         )
       
          call UserDefVar
     &         (
     &          'U3', SD%nbQuad2D, SD%FaceDW(1:3,1:SD%nbQuad2D), 
     &          time, FD%FaceUk(3,1:SD%nbQuad2D,i)
     &         )
      
! NOTE LES FACES INFLOWS 
          call DZEROS(3, SD%FaceDW(1:3,1))
          SD%InflowFace(i) = .false.
          do j = 1, SD%nbQuad2D
            SD%FaceDW(1,1) = SD%FaceDW(1,1) + 
     &                                FD%FaceUk(1,j,i)
            SD%FaceDW(2,1) = SD%FaceDW(2,1) + 
     &                                FD%FaceUk(2,j,i)
            SD%FaceDW(3,1) = SD%FaceDW(3,1) + 
     &                                FD%FaceUk(3,j,i)
          enddo
          SD%FaceDW(1:3,1) =SD%FaceDW(1:3,1)/SD%nbQuad2D

          SD%FaceDW(5,1) = 
     &              SD%FaceDW(1,1)*SD%FaceNormal(i,1)+
     &              SD%FaceDW(2,1)*SD%FaceNormal(i,2)+
     &              SD%FaceDW(3,1)*SD%FaceNormal(i,3)
  
          if(SD%FaceDW(5,1)<0.0d0)then
            SD%InflowFace(i) = .true.
            GO = .true.
          endif

! ACQUISITION DE LA NUMEROTATION DU OUTFLOW
! (NECESSAIRE A LA RENUMEROTATION DES ELEMENTS)
          if(.not. SD%InflowFace(i))then 
            eA = Neighbor(e,i,1)
            if(eA/=0)then 
              RENUM(n) = eA 
              n = n + 1
            endif
          endif
        enddo 

      endif 

! S'IL Y A AU MOINS UNE FACE INFLOW, ON RESOUT
      if(GO)then 

!----------------------------------------------------------------------!
!         LA PSEUDO-CONCENTRATION OU EQ HYPERBOLIQUE GENERALE

        if(getVarDOF(SD%ED,'F1',err)>0 .and. TR%DG)then

          do i = 1, MAX(SD%nbFluid - 1,1)

            var = 'F1'
            if(i == 2) var = 'F2'

! COEFFICIENTS
            call getElVarCoef(SD%ED,var,SD%elNumbr,SOL,TR%F(:,i),err)

            call getElVarCoef
     &           (
     &            SD%ED, var, SD%elNumbr, TR%SOLSTAR, TR%Fhat(:,i), err
     &           )

! TRANSFORMATION DES INTERPOLANTS
            if(i==1)then 
                call evalBkNIGrad(TR%FNI, SD%Bk, err)
                call evalBkNIHes(TR%FNI, SD%Bk, err)
                call getNI(TR%FNI, TR%PhiF, err)
                call getBkNIGrad(TR%FNI, TR%BkGradPhiF, err)
                call getBKNIHes(TR%FNI, TR%BkHesPhiF, err)
            endif

! CAS TRANSITOIRE
            if(SD%Unsteady)then
              call getElVarCoef
     &             (
     &              SD%ED,var,SD%elNumbr,dSOLdt,TR%DFDT(:,i),err
     &             )
            
! INTERPOLATION DE LA DERIVEE 
              call InterpNI(TR%FNI,TR%dFdt(:,i),TR%dFkdt(:,i),err)
            endif

! INTERPOLATION DE LA PSEUDO CONCENTRATION
            call InterpNI(TR%FNI,TR%F(:,i),TR%Fk(:,i),err)
            call InterpNI(TR%FNI,TR%FHat(:,i),TR%FHatk(:,i),err)

! FORCES DEFINIES PAR L'UTILISATEUR
! EVALUATION DE LA FORCE EN TOUT POINT DE GAUSS 
            if(SD%Transport .and. TR%ExtForce)then 
              call TransportExtForce
     &             (
     &              SD%nbQuad3D, SD%Quad3DK, time, TR%ExtForcek
     &             )
!             if(diff) TR%DExtForcek(1:ELDOF,1:SD%nbQuad3D) = 0.0d0
! PROJECTION DU TERME DE FORCE AU SENS DE L2
              call L2Projection
     &            (
     &              SD%elMat, SD%elRHS, SD%FaceDW(1:TR%nbPhiF,1),
     &              SD%nbQuad3D, SD%weight3D, TR%FNI, TR%ExtForcek, 
     &              TR%nbPhiF, TR%PhiF, err
     &            )
            endif
! ON CHERCHE LES INDICES DES NOEUDS DES ELEMENTS PARTAGEANT UNE FACE 
! CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT    
            do j = 1, SD%elNbFace
              call DZEROS(TR%nbPhiF,SD%FaceDDLNeighb(1,1,1:TR%nbPhiF,j))
            enddo

            call getMeshFluxTable
     &          (
     &           SD%MD, var, e, SD%elNbFace, TR%nbPhiF,  
     &           SD%FaceIW(1:TR%nbPhiF,1:SD%elNbFace), .false., err
     &          )

            do n = 1, SD%elNbFace 
              flag = 0
              do j = 1, SD%nbFaceNod 
                idum = FaceNod(j,n)

                if(SD%BndFace(n))then
                  call Dirichlet
     &                 (
     &                  var, TagFace(e,n), SD%FaceElCoord(n,1:3,j), 
     &                  time, flag, val
     &                 )
                  if(flag/=0)then
                    SD%FaceDDLNeighb(1,1,idum,n) = val
                    SD%FaceIW(50,idum) = flag
                  endif
                endif

                if(flag ==0)then 
                  ind = SD%FaceIW(idum,n)
                  if(ind>0)then
                    SD%FaceDDLNeighb(1,1,idum,n) = SOL(ind)
                  elseif(ind<0)then
                    ind = abs(ind)
                    SD%FaceDDLNeighb(1,1,idum,n) = ShareDDL(ind) 
                  else
                    err = INVALID_ARG_ERR()
                    call WriteErrMessage(err,  'DGElSolveur')
                    return 
                  endif
                endif

              enddo

              if(i==1)then
! EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
                call evalNI
     &               (
     &                TR%FNI2D, SD%FaceQuad2D(n,1:3,1:SD%nbQuad2D), 
     &                SD%nbQuad2D, err
     &               )
                call getNI(TR%FNI2D, Phi2D, err)
                do j = 1, TR%nbPhiF 
                  do k = 1, SD%nbQuad2D
                    TR%phiF2D(n,j,k) = Phi2D(j,k)
                  enddo 
                enddo
              endif

            enddo 

! ASSEMBLAGE 
!   INITIALISATION 
            do j = 1, TR%nbPhiF
              call DZEROS(TR%nbPhiF, SD%elMat(1:TR%nbPhiF,j))
            enddo
            call DZEROS(TR%nbPhiF, SD%elRHS)

            if(.not. SD%Darcy)then 
              call Transport
     &         (
     &      TR%RW, SD%ED, TR%F(:,i), TR%dFdt(:,i),   
     &      SD%FaceDDLNeighb(1,1,:,:), 
     &      TR%PhiF, TR%PhiF2D, SD%InflowFace, TR%BkGradPhiF, TR%nbPhiF, 
     &      TR%Fk(:,i), TR%dFkdt(:,i), TR%GradFk(:,:,i), i, FD%PhiU,
     &      FD%BkGradPhiU, FD%nbPhiU, FD%Uk, FD%FaceUk, FD%UNI, 
     &      SD%unsteady, SOLCj, time, TR%ExtForce, TR%ExtForcek, 
     &      TR%DExtForcek, TR%Masse, TR%SUPG, TR%DG, SD%Adim,  
     &      SD%nbQuad3D, SD%Weight3D, SD%absJac3D, SD%elDim, 
     &      SD%elNbFace, SD%FaceNormal, SD%nbQuad2D, SD%Weight2D, 
     &      SD%FaceJac2D, .true., .false., SD%elMat, SD%elRHS, err
     &         )
            elseif(SD%Darcy)then 
              call PMTransport
     &      (
     &      TR%RW, SD%ED, TR%F(:,i), TR%dFdt(:,i), 
     &      SD%FaceDDLNeighb(1,1,:,:), 
     &      TR%PhiF, TR%PhiF2D, SD%InflowFace, TR%BkGradPhiF, TR%nbPhiF, 
     &      TR%Fk(:,i), TR%dFkdt(:,i), TR%GradFk(:,:,i), i, PM%PsiU,
     &      PM%BkGradPsiU, PM%nbPsiU, PM%Uk, PM%FaceUk, PM%UVI,
     &      SD%unsteady, SOLCj, time, TR%ExtForce, TR%ExtForcek, 
     &      TR%DExtForcek, TR%Masse, TR%SUPG, TR%DG, SD%Adim,
     &      SD%nbQuad3D, SD%Weight3D, SD%absJac3D, SD%elDim, 
     &      SD%elNbFace, SD%FaceNormal, SD%nbQuad2D, SD%Weight2D, 
     &      SD%FaceJac2D, .true., .false., SD%elMat, SD%elRHS, err
     &      )
            endif

! RESOLUTION 
            call DGSolveMat
     &          (
     &            SD%FaceDW(1,1:TR%nbPhiF), 
     &            SD%FaceDW(2,1:TR%nbPhiF), 
     &            SD%elMAT(1:TR%nbPhiF,1:TR%nbPhiF), 
     &            SD%elRHS(1:TR%nbPhiF), 
     &            SD%FaceDW(3,1:TR%nbPhiF), 
     &            SD%FaceDW(4,1:TR%nbPhiF),
     &            SD%FaceDW(5,1:TR%nbPhiF), TR%nbPhiF, 10, 
     &            1.0d-8, err
     &          )
    
! APPLICATION DE LA CORRECTION
            SD%FaceDW(1,1:TR%nbPhiF) = TR%F(1:TR%nbPhiF,i) +
     &                       SD%FaceDW(3,1:TR%nbPhiF) 


! POST-PROCESSING
!   APPLICATION DU SLOPE LIMITER
            if(TR%DGSL)then
              call getPseudoConcPCMaxMin(FMAX, FMIN)
              call slopeLimiter
     &             (
     &              TR%RW, TR%FNI, SD%FaceDW(1,1:TR%nbPhiF), 
     &              TR%nbPhiF, FMAX, FMIN, SD%nbQuad3D, SD%weight3D, err        
     &             )
              SD%FaceDW(3,1:TR%nbPhiF) = TR%F(1:TR%nbPhiF,i) -
     &                                   SD%FaceDW(1,1:TR%nbPhiF)
            else    
!   CALCUL DE LA NORME DU RESIDU
              ddum = DNRM2(TR%nbPhiF,SD%elRHS(1:TR%nbPhiF),1)
              ResNRMP = sqrt(ResNRMP**2.0d0+ddum**2.0d0)  

            endif
!   ACTUALISE LA SOLUTION
            TR%F(1:TR%nbPhiF,i) = SD%FaceDW(1,1:TR%nbPhiF)
           
!   CALCUL DES NORMES
            dSOLNRMP = 
     &            sqrt(dSOLNRMP**P+
     &            DNRM2(TR%nbPhiF,SD%FaceDW(3,1:TR%nbPhiF),1)**P) 
            SOLNRMP = 
     &       sqrt(SOLNRMP**P+DNRM2(TR%nbPhiF,TR%F(1:TR%nbPhiF,i),1)**P)
            ddum = DNRMINF(TR%nbPhiF, SD%FaceDW(3,1:TR%nbPhiF))
            if(ddum>dSOLNRMINF) dSOLNRMINF = ddum

!   ON INSERE DANS SOL
            call putElVarCoef
     &           (
     &            SD%ED, var, SD%elNumbr, SOL, TR%F(1:TR%nbPhiF,i), err
     &           ) 

          enddo

        endif

!----------------------------------------------------------------------!
!               VISCOELASTICITE
        if(getVarDOF(SD%ED,'T11',err)>0 .and. FD%ViscoelDG)then

          if(FD%isConfLog)then
! LES COEFFICIENTS 
            i = 1
            j = FD%nbPhiTij
            call getElVarCoef(
     &                     SD%ED, 'S11', SD%elNumbr, SOL,
     &                     FD%Sij(1,1,i:j), err
     &                       )

            call getElVarCoef(
     &                     SD%ED, 'S12',  SD%elNumbr, SOL,
     &                     FD%Sij(1,2,i:j),err
     &                       )

            call getElVarCoef(
     &                     SD%ED, 'S13', SD%elNumbr, SOL,
     &                     FD%Sij(1,3,i:j),err
     &                       )

            call getElVarCoef(
     &                     SD%ED, 'S22', SD%elNumbr, SOL, 
     &                     FD%Sij(2,2,i:j),err
     &                       )

            call getElVarCoef(
     &                     SD%ED, 'S23', SD%elNumbr, SOL, 
     &                     FD%Sij(2,3,i:j),err
     &                       )

            call getElVarCoef(
     &                     SD%ED, 'S33', SD%elNumbr, SOL,
     &                     FD%Sij(3,3,i:j),err
     &                       )

! PAR SYMETRIE
            FD%Sij(2,1,i:j) = FD%Sij(1,2,i:j)
            FD%Sij(3,1,i:j) = FD%Sij(1,3,i:j)
            FD%Sij(3,2,i:j) = FD%Sij(2,3,i:j)

! TRANSFORMATION DES INTERPOLANTS
            call evalBkNIGrad(FD%TijNI, SD%Bk, err)
            call getNI(FD%TijNI, FD%PhiTij, err)
            call getBkNIGrad(FD%TijNI, FD%BkGradPhiTij, err)

! INTERPOLATION DE Sij EN TOUT POINT DE GAUSS
            call TensInterpNI(FD%TijNI, FD%Sij, FD%Sijk, err)

! INTERPOLATION DU GRADIENT DE Sij EN TOUT POINT DE GAUSS
            call TensInterpBkNIGrad(FD%TijNI, FD%Sij, FD%GradSijk, err)

! CAS TRANSITOIRE
            if(SD%unsteady)then
              i = 1
              j = FD%nbPhiTij
              call getElVarCoef(
     &                      SD%ED, 'S11', SD%elNumbr, dSOLdt,
     &                      FD%dSijdt(1,1,i:j), err
     &                         )
         
              call getElVarCoef(
     &                      SD%ED, 'S12', SD%elNumbr, dSOLdt,
     &                      FD%dSijdt(1,2,i:j),err
     &                         )
         
              call getElVarCoef(
     &                      SD%ED, 'S13', SD%elNumbr, dSOLdt,
     &                      FD%dSijdt(1,3,i:j),err
     &                         )

              call getElVarCoef(
     &                      SD%ED, 'S22', SD%elNumbr, dSOLdt, 
     &                      FD%dSijdt(2,2,i:j),err
     &                         )

              call getElVarCoef(
     &                      SD%ED, 'S23', SD%elNumbr, dSOLdt, 
     &                      FD%dSijdt(2,3,i:j),err
     &                         )

              call getElVarCoef(
     &                      SD%ED, 'S33', SD%elNumbr, dSOLdt,
     &                      FD%dSijdt(3,3,i:j),err
     &                         )

! PAR SYMETRIE
              FD%dSijdt(2,1,i:j) = FD%dSijdt(1,2,i:j)
              FD%dSijdt(3,1,i:j) = FD%dSijdt(1,3,i:j)
              FD%dSijdt(3,2,i:j) = FD%dSijdt(2,3,i:j)

! INTERPOLATION DE LA DERIVEE 
              call TensInterpNI(FD%TijNI, FD%dSijdt, FD%dSijkdt, err)
            endif

! ON CHERCHE LES INDICES DES NOEUDS DES ELEMENTS PARTAGEANT UNE FACE 
! CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
            do i = 1, 3
              do j = i, 3
                var = 'S11' 
                if(i==1 .and. j==2) var = 'S12'
                if(i==1 .and. j==3) var = 'S13'
                if(i==2 .and. j==2) var = 'S22'
                if(i==2 .and. j==3) var = 'S23'
                if(i==3 .and. j==3) var = 'S33'
              
                do k = 1, SD%elNbFace
                  call DZEROS
     &                 (
     &                FD%nbPhiTij,SD%FaceDDLNeighb(i,j,1:FD%nbPhiTij,k)
     &                 )
                enddo

                call getMeshFluxTable
     &               (
     &           SD%MD, var, e, SD%elNbFace, FD%nbPhiTij,  
     &           SD%FaceIW(1:FD%nbPhiTij,1:SD%elNbFace), .false., err
     &               )

                do n = 1, SD%elNbFace 
                  flag = 0
                  do k = 1, SD%nbFaceNod 
                    idum = FaceNod(k,n)

                    if(SD%BndFace(n))then
                      call Dirichlet
     &                     (
     &                  var, TagFace(e,n), SD%FaceElCoord(n,1:3,k), 
     &                  time, flag, val
     &                     )

                      if(flag/=0)then
                        SD%FaceDDLNeighb(i,j,idum,n) = val 
                        SD%FaceIW(50,idum) = flag
                      endif
                    endif

                    if(flag ==0)then 
                      ind = SD%FaceIW(idum,n)
                      if(ind>0)then
                        SD%FaceDDLNeighb(i,j,idum,n) = SOL(ind)
                      elseif(ind<0)then
                        ind = abs(ind)
                        SD%FaceDDLNeighb(i,j,idum,n) = ShareDDL(ind) 
                      else
                        err = INVALID_ARG_ERR()
                        call WriteErrMessage(err,  'DGElSolveur')
                        return 
                      endif
                    endif
                  
                  enddo

                  if(i==1 .and. j==1)then
! EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
                    call evalNI
     &                   (
     &                  FD%TijNI2D, SD%FaceQuad2D(n,1:3,1:SD%nbQuad2D), 
     &                  SD%nbQuad2D, err
     &                   )
                    call getNI(FD%TijNI2D, Phi2D, err)
                    do l = 1, FD%nbPhiTij 
                      do k = 1, SD%nbQuad2D
                        FD%phiTij2D(n,l,k) = Phi2D(l,k)
                      enddo 
                    enddo
                  endif

                enddo 
              enddo
            enddo

! PROPRIETE PHYSIQUE
! RECUPERATION DU TAG DE L'ELEMENT COURANT
            ElTag = getMeshElTag(SD%MD,e,err)
            
            do i = 1, SD%nbFluid       
              call ElasticViscosity
     &             (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%etak(:,i),err
     &             )
              call TimeRelaxation
     &             (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%lambdak(:,i),err
     &             )
              call PTTCoefficient
     &             (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%epsk(:,i),err
     &             )
              call GiesekusCoefficient
     &             (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%valphak(:,i),err
     &             )

              call TimeRelaxation
     &             (
     &            SD%PD, FD%nbPhiTij, i, ElTag, FD%lambdaCoeff(:,i),err
     &             )

! SUR LES FACES 
              do j = 1, SD%elNbFace
                call ElasticViscosity
     &               (
     &              SD%PD, SD%nbQuad2D, i, ElTag, FD%etak2D(j,:,i), 
     &              err
     &               )
                call TimeRelaxation
     &               (
     &              SD%PD, SD%nbQuad2D, i, ElTag, FD%lambdak2D(j,:,i), 
     &              err
     &               )
              enddo

            enddo  
 
! PRISE EN COMPTE DE LA PSEUDO CONCENTRATION
            if(SD%nbFluid > 1)then
              idum = SD%nbFluid - 1
              do i = 1, MAX(SD%nbFluid - 1,1)
                var = 'F1'
                if(i == 2) var = 'F2'

                call getElVarCoef
     &               (
     &              SD%ED,var,SD%elNumbr,TR%SOLSTAR,TR%Fhat(:,i),err
     &               )
                call InterpNI(TR%FNI,TR%FHat(:,i),TR%FHatk(:,i),err)

              enddo 
              call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%etak) 
              call PseudoConcMerge
     &             (
     &              SD%nbQuad3D, TR%FHatk, idum, FD%lambdak
     &             ) 
              call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%epsk) 
              call PseudoConcMerge
     &             (
     &            SD%nbQuad3D, TR%FHatk, idum, FD%valphak
     &             )

              call PseudoConcMerge
     &             (
     &              FD%nbPhiTij, TR%FHat, idum, FD%lambdaCoeff
     &             ) 

              do i = 1, SD%elNbFace  
                call evalNI
     &               (
     &              TR%FNI2D, SD%FaceQuad2D(i,1:3,1:SD%nbQuad2D), 
     &              SD%nbQuad2D, err
     &               ) 

                do j = 1, MAX(SD%nbFluid - 1,1)
                  call InterpNI
     &                 (
     &                TR%FNI2D, TR%FHat(:,j), TR%FHatk(:,j), err
     &                 )
                enddo

                call PseudoConcMerge
     &               (
     &              SD%nbQuad2D, TR%FHatk, idum, FD%etak2D(i,:,:)
     &               )
                call PseudoConcMerge
     &               (
     &              SD%nbQuad2D, TR%FHatk, idum, FD%lambdak2D(i,:,:)
     &               )

              enddo

            endif

! PROJECTION DU TENSEUR DU RHS DE LA CONFORMATION EN LOG
            call computeLogFormRHS
     &           (
     &            FD%Sijk, FD%VEForcek, FD%GradUk, FD%lambdak(:,1),  
     &            FD%epsk(:,1), FD%valphak(:,1), FD%VEModel, 
     &            SD%nbQuad3D, SD%Adim(33), err           
     &           )

            do i = 1, 3
              do j = 1, 3
                call L2Projection
     &               (
     &              SD%elMat, SD%elRHS, FD%d(i,j,1:FD%nbPhiTij),
     &              SD%nbQuad3D, SD%weight3D, FD%TijNI, 
     &              FD%VEForcek(i,j,1:SD%nbQuad3D), FD%nbPhiTij, 
     &              FD%PhiTij, err
     &               )      
              enddo
            enddo

! ASSEMBLAGE 
!   INITIALISATION 
            do j = 1, 6*FD%nbPhiTij
              call DZEROS(6*FD%nbPhiTij, SD%elMat(1:6*FD%nbPhiTij,j))
            enddo
            call DZEROS(6*FD%nbPhiTij, SD%elRHS)

            call ViscoelasticConfLog
     &           (
     &        FD%VRW, SD%ED, FD%Sij, FD%dSijdt, SD%FaceDDLNeighb, 
     &        FD%PhiTij, FD%PhiTij2D, SD%inflowFace, FD%BkGradPhiTij, 
     &        FD%nbPhiTij, FD%Sijk, FD%dSijkdt, FD%GradSijk, FD%PhiU, 
     &        FD%BkGradPhiU, FD%nbPhiU, FD%Uk, FD%GradUk, FD%FaceUk, 
     &        FD%UNI, SD%unsteady, SOLCj, time, FD%VEForcek, 
     &        FD%ViscoElSUPG, FD%ViscoElDG, SD%Adim, FD%lambdak(:,1), 
     &        FD%lambdak2D(:,:,1), FD%etak(:,1), FD%epsk(:,1),  
     &        FD%valphak(:,1), SD%nbQuad3D, SD%Weight3D, SD%absJac3D, 
     &        SD%elDim, SD%elNbFace, SD%FaceNormal, SD%nbQuad2D, 
     &        SD%Weight2D, SD%FaceJac2D, .true., .false., SD%elMat, 
     &        SD%elRHS, err
     &          )

! ASTUCE POUR TENIR COMPTE DES DDLS AVEC LE TEMPS DE RELAXATION DE 0
! EX. : SI LAMBDA DE T_ij POUR LE DDL 2 = 0 (RAPPEL: IL Y A UN TENSEUR
! PAR DDL), ALORS ON MET DES ZEROS SUR LES LIGNES 2, 2+nbPhiTij, 
! 2+2*nbPhiTij, ...  SAUF SUR LA DIAGONALE, ON MET 1. ON CONSIDERE QUE 
! LA LIGNE CORRESPONDANTE DU RHS EST 0. COMME CA, S_ij = 0 => T_ij = 0

            do i = 1, FD%nbPhiTij
              if(FD%lambdaCoeff(i,1)==0.0d0)then
                do k = 1, 6
                  j = i + (k-1)*FD%nbPhiTij
                  call DZEROS(6*FD%nbPhiTij,SD%elMAT(j,1:6*FD%nbPhiTij))
                  SD%elMat(j,j) = 1.0d0 
                  SD%elRHS(j)   = 0.0d0 
                enddo
              endif 
            enddo

! RESOLUTION 
            call DGSolveMat
     &           (
     &          SD%FaceDW(1,1:6*FD%nbPhiTij), 
     &          SD%FaceDW(2,1:6*FD%nbPhiTij), 
     &          SD%elMAT(1:6*FD%nbPhiTij,1:6*FD%nbPhiTij), 
     &          SD%elRHS(1:6*FD%nbPhiTij), 
     &          SD%FaceDW(3,1:6*FD%nbPhiTij), 
     &          SD%FaceDW(4,1:6*FD%nbPhiTij),
     &          SD%FaceDW(5,1:6*FD%nbPhiTij), 6*FD%nbPhiTij, 10, 
     &          1.0d-8, err
     &           )

! APPLICATION DE LA CORRECTION
! T11
            i = 1
            j = FD%nbPhiTij
            SD%FaceDW(1,i:j) =FD%Sij(1,1,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T12
            i = FD%nbPhiTij+1
            j = 2*FD%nbPhiTij
            SD%FaceDW(1,i:j) =FD%Sij(1,2,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T13 
            i = 2*FD%nbPhiTij+1
            j = 3*FD%nbPhiTij
            SD%FaceDW(1,i:j) =FD%Sij(1,3,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T22
            i = 3*FD%nbPhiTij+1
            j = 4*FD%nbPhiTij
            SD%FaceDW(1,i:j) =FD%Sij(2,2,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T23
            i = 4*FD%nbPhiTij+1
            j = 5*FD%nbPhiTij
            SD%FaceDW(1,i:j) =FD%Sij(2,3,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T33
            i = 5*FD%nbPhiTij+1
            j = 6*FD%nbPhiTij
            SD%FaceDW(1,i:j) =FD%Sij(3,3,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)

! POST-PROCESSING
! CALCUL DE LA NORME DU RESIDU
            ddum = DNRM2(6*FD%nbPhiTij,SD%elRHS(1:6*FD%nbPhiTij),1)
            ResNRMP = sqrt(ResNRMP**2.0d0+ddum**2.0d0)  

! ACTUALISE LA SOLUTION
! T11 
            i = 1
            j = FD%nbPhiTij
            FD%Sij(1,1,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T12
            i = FD%nbPhiTij+1
            j = 2*FD%nbPhiTij
            FD%Sij(1,2,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T13
            i = 2*FD%nbPhiTij+1
            j = 3*FD%nbPhiTij
            FD%Sij(1,3,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T22
            i = 3*FD%nbPhiTij+1
            j = 4*FD%nbPhiTij
            FD%Sij(2,2,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T23
            i = 4*FD%nbPhiTij+1
            j = 5*FD%nbPhiTij
            FD%Sij(2,3,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T33
            i = 5*FD%nbPhiTij+1
            j = 6*FD%nbPhiTij
            FD%Sij(3,3,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
            
!   CALCUL DES NORMES
            dSOLNRMP = 
     &           sqrt(dSOLNRMP**P +
     &           DNRM2(6*FD%nbPhiTij,SD%FaceDW(3,1:6*FD%nbPhiTij),1)**P) 
            SOLNRMP = 
     &           sqrt(SOLNRMP**P +
     &           DNRM2(6*FD%nbPhiTij,SD%FaceDW(1,1:6*FD%nbPhiTij),1)**P)
            ddum = DNRMINF(6*FD%nbPhiTij, SD%FaceDW(3,1:6*FD%nbPhiTij))
            if(ddum>dSOLNRMINF) dSOLNRMINF = ddum

! CALCUL DE Tij
            call computeElSij2Tij( SD, FD, SD%Adim(33), err )

!   ON INSERE DANS SOL
            do i = 1, 3
              do j = i, 3
                var = 'S11' 
                if(i==1 .and. j==2) var = 'S12'
                if(i==1 .and. j==3) var = 'S13'
                if(i==2 .and. j==2) var = 'S22'
                if(i==2 .and. j==3) var = 'S23'
                if(i==3 .and. j==3) var = 'S33'

                call putElVarCoef
     &               (
     &            SD%ED, var, SD%elNumbr, SOL, 
     &            FD%Sij(i,j,1:FD%nbPhiTij), err
     &               ) 
                var = 'T11' 
                if(i==1 .and. j==2) var = 'T12'
                if(i==1 .and. j==3) var = 'T13'
                if(i==2 .and. j==2) var = 'T22'
                if(i==2 .and. j==3) var = 'T23'
                if(i==3 .and. j==3) var = 'T33'

                call putElVarCoef
     &               (
     &            SD%ED, var, SD%elNumbr, SOL, 
     &            FD%Tij(i,j,1:FD%nbPhiTij), err
     &               ) 
              enddo
            enddo

          else

! LES COEFFICIENTS 
            i = 1
            j = FD%nbPhiTij
            call getElVarCoef(
     &                     SD%ED, 'T11', SD%elNumbr, SOL,
     &                     FD%Tij(1,1,i:j), err
     &                    )
         
            call getElVarCoef(
     &                     SD%ED, 'T12',  SD%elNumbr, SOL,
     &                     FD%Tij(1,2,i:j),err
     &                    )
         
            call getElVarCoef(
     &                     SD%ED, 'T13', SD%elNumbr, SOL,
     &                     FD%Tij(1,3,i:j),err
     &                    )

            call getElVarCoef(
     &                     SD%ED, 'T22', SD%elNumbr, SOL, 
     &                     FD%Tij(2,2,i:j),err
     &                    )

            call getElVarCoef(
     &                     SD%ED, 'T23', SD%elNumbr, SOL, 
     &                     FD%Tij(2,3,i:j),err
     &                    )

            call getElVarCoef(
     &                     SD%ED, 'T33', SD%elNumbr, SOL,
     &                     FD%Tij(3,3,i:j),err
     &                    )

! PAR SYMETRIE
            FD%Tij(2,1,i:j) = FD%Tij(1,2,i:j)
            FD%Tij(3,1,i:j) = FD%Tij(1,3,i:j)
            FD%Tij(3,2,i:j) = FD%Tij(2,3,i:j)

! TRANSFORMATION DES INTERPOLANTS
            call evalBkNIGrad(FD%TijNI, SD%Bk, err)
            call getNI(FD%TijNI, FD%PhiTij, err)
            call getBkNIGrad(FD%TijNI, FD%BkGradPhiTij, err)

! INTERPOLATION DE Tij EN TOUT POINT DE GAUSS
            call TensInterpNI(FD%TijNI, FD%Tij, FD%Tijk, err)

! INTERPOLATION DU GRADIENT DE Tij EN TOUT POINT DE GAUSS
            call TensInterpBkNIGrad(FD%TijNI, FD%Tij, FD%GradTijk, err)

! CAS TRANSITOIRE
            if(SD%unsteady)then
              i = 1
              j = FD%nbPhiTij
              call getElVarCoef(
     &                      SD%ED, 'T11', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(1,1,i:j), err
     &                     )
         
              call getElVarCoef(
     &                      SD%ED, 'T12', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(1,2,i:j),err
     &                     )
         
              call getElVarCoef(
     &                      SD%ED, 'T13', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(1,3,i:j),err
     &                     )

              call getElVarCoef(
     &                      SD%ED, 'T22', SD%elNumbr, dSOLdt, 
     &                      FD%dTijdt(2,2,i:j),err
     &                     )

              call getElVarCoef(
     &                      SD%ED, 'T23', SD%elNumbr, dSOLdt, 
     &                      FD%dTijdt(2,3,i:j),err
     &                     )

              call getElVarCoef(
     &                      SD%ED, 'T33', SD%elNumbr, dSOLdt,
     &                      FD%dTijdt(3,3,i:j),err
     &                     )

! PAR SYMETRIE
              FD%dTijdt(2,1,i:j) = FD%dTijdt(1,2,i:j)
              FD%dTijdt(3,1,i:j) = FD%dTijdt(1,3,i:j)
              FD%dTijdt(3,2,i:j) = FD%dTijdt(2,3,i:j)

! INTERPOLATION DE LA DERIVEE 
              call TensInterpNI(FD%TijNI, FD%dTijdt, FD%dTijkdt, err)
            endif

! ON CHERCHE LES INDICES DES NOEUDS DES ELEMENTS PARTAGEANT UNE FACE 
! CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
            do i = 1, 3
              do j = i, 3
                var = 'T11' 
                if(i==1 .and. j==2) var = 'T12'
                if(i==1 .and. j==3) var = 'T13'
                if(i==2 .and. j==2) var = 'T22'
                if(i==2 .and. j==3) var = 'T23'
                if(i==3 .and. j==3) var = 'T33'
              
                do k = 1, SD%elNbFace
                  call DZEROS
     &                 (
     &                FD%nbPhiTij,SD%FaceDDLNeighb(i,j,1:FD%nbPhiTij,k)
     &                 )
                enddo

                call getMeshFluxTable
     &               (
     &           SD%MD, var, e, SD%elNbFace, FD%nbPhiTij,  
     &           SD%FaceIW(1:FD%nbPhiTij,1:SD%elNbFace), .false., err
     &               )

                do n = 1, SD%elNbFace 
                  flag = 0
                  do k = 1, SD%nbFaceNod 
                    idum = FaceNod(k,n)

                    if(SD%BndFace(n))then
                      call Dirichlet
     &                     (
     &                  var, TagFace(e,n), SD%FaceElCoord(n,1:3,k), 
     &                  time, flag, val
     &                     )

                      if(flag/=0)then
                        SD%FaceDDLNeighb(i,j,idum,n) = val 
                        SD%FaceIW(50,idum) = flag
                      endif
                    endif

                    if(flag ==0)then 
                      ind = SD%FaceIW(idum,n)
                      if(ind>0)then
                        SD%FaceDDLNeighb(i,j,idum,n) = SOL(ind)
                      elseif(ind<0)then
                        ind = abs(ind)
                        SD%FaceDDLNeighb(i,j,idum,n) = ShareDDL(ind) 
                      else
                        err = INVALID_ARG_ERR()
                        call WriteErrMessage(err,  'DGElSolveur')
                        return 
                      endif
                    endif
                  
                  enddo

                  if(i==1 .and. j==1)then
! EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
                    call evalNI
     &                 (
     &                  FD%TijNI2D, SD%FaceQuad2D(n,1:3,1:SD%nbQuad2D), 
     &                  SD%nbQuad2D, err
     &                 )
                    call getNI(FD%TijNI2D, Phi2D, err)
                    do l = 1, FD%nbPhiTij 
                      do k = 1, SD%nbQuad2D
                        FD%phiTij2D(n,l,k) = Phi2D(l,k)
                      enddo 
                    enddo
                  endif

                enddo 
              enddo
            enddo

! PROPRIETE PHYSIQUE
! RECUPERATION DU TAG DE L'ELEMENT COURANT
            ElTag = getMeshElTag(SD%MD,e,err)
            
            do i = 1, SD%nbFluid       
              call ElasticViscosity
     &          (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%etak(:,i),err
     &          )
              call TimeRelaxation
     &          (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%lambdak(:,i),err
     &          )
              call PTTCoefficient
     &          (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%epsk(:,i),err
     &          )
              call GiesekusCoefficient
     &          (
     &            SD%PD, SD%nbQuad3D, i, ElTag, FD%valphak(:,i),err
     &          )
! SUR LES FACES 
              do j = 1, SD%elNbFace
                call ElasticViscosity
     &             (
     &              SD%PD, SD%nbQuad2D, i, ElTag, FD%etak2D(j,:,i), 
     &              err
     &             )
                call TimeRelaxation
     &             (
     &              SD%PD, SD%nbQuad2D, i, ElTag, FD%lambdak2D(j,:,i), 
     &              err
     &             )
              enddo

            enddo  
 
! PRISE EN COMPTE DE LA PSEUDO CONCENTRATION
            if(SD%nbFluid > 1)then
              idum = SD%nbFluid - 1
              do i = 1, MAX(SD%nbFluid - 1,1)
                var = 'F1'
                if(i == 2) var = 'F2'

                call getElVarCoef
     &             (
     &              SD%ED,var,SD%elNumbr,TR%SOLSTAR,TR%Fhat(:,i),err
     &             )
                call InterpNI(TR%FNI,TR%FHat(:,i),TR%FHatk(:,i),err)

              enddo 
              call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%etak) 
              call PseudoConcMerge
     &           (
     &            SD%nbQuad3D, TR%FHatk, idum, FD%lambdak
     &           ) 
              call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, FD%epsk) 
              call PseudoConcMerge
     &           (
     &            SD%nbQuad3D, TR%FHatk, idum, FD%valphak
     &           )

              do i = 1, SD%elNbFace  
                call evalNI
     &               (
     &              TR%FNI2D, SD%FaceQuad2D(i,1:3,1:SD%nbQuad2D), 
     &              SD%nbQuad2D, err
     &               ) 

                do j = 1, MAX(SD%nbFluid - 1,1)
                  call InterpNI
     &               (
     &                TR%FNI2D, TR%FHat(:,j), TR%FHatk(:,j), err
     &               )
                enddo

                call PseudoConcMerge
     &             (
     &              SD%nbQuad2D, TR%FHatk, idum, FD%etak2D(i,:,:)
     &             )
                call PseudoConcMerge
     &             (
     &              SD%nbQuad2D, TR%FHatk, idum, FD%lambdak2D(i,:,:)
     &             )

              enddo

            endif

            if(FD%StabLC)then
! TijHat
              do i = 1, elNbVert
! POUR T11Hat 
                idum = SD%elVertInd(i)
                FD%TijHat(1,1,i) = FD%TijStar(idum)
! POUR T12Hat
                idum = nbGeonode + SD%elVertInd(i)
                FD%TijHat(1,2,i) = FD%TijStar(idum)
                FD%TijHat(2,1,i) = FD%TijHat(1,2,i)
! POUR T13Hat 
                idum = 2*nbGeonode + SD%elVertInd(i)
                FD%TijHat(1,3,i) = FD%TijStar(idum)
                FD%TijHat(3,1,i) = FD%TijHat(1,3,i)
! POUR T22Hat 
                idum = 3*nbGeonode + SD%elVertInd(i)
                FD%TijHat(2,2,i) = FD%TijStar(idum)
! POUR T23Hat 
                idum = 4*nbGeoNode + SD%elVertInd(i)
                FD%TijHat(2,3,i) = FD%TijStar(idum)
                FD%TijHat(3,2,i) = FD%TijHat(2,3,i)
! POUR T33Hat 
                idum = 5*nbGeoNode + SD%elVertInd(i)
                FD%TijHat(3,3,i) = FD%TijStar(idum)
              enddo 

! INTERPOLATION DE TijHat EN TOUT POINT DE GAUSS
              call TensInterpNI(SD%P1NI, FD%TijHat, FD%TijHatk, err)
            endif

! PROJECTION DU TENSEUR DU TAUX DE DEFORMATION
            do i = 1, 3
              do j = 1, 3
                do k = 1, SD%nbQuad3D
                  FD%VEForcek(i,j,k) = 
     &                              2.0d0*FD%etak(k,1)*FD%GammaUk(i,j,k)
                enddo
                if(FD%StabLC)then
                  ddum = 0.0d0
                  do k = 1, SD%nbQuad3D
                    FD%VEForcek(i,j,k) = FD%VEForcek(i,j,k) + 
     &                               FD%StabLCParam*FD%TijHatk(i,j,k)
                  enddo
                endif
                call L2Projection
     &             (
     &              SD%elMat, SD%elRHS, FD%d(i,j,1:FD%nbPhiTij),
     &              SD%nbQuad3D, SD%weight3D, FD%TijNI, 
     &              FD%VEForcek(i,j,1:SD%nbQuad3D), FD%nbPhiTij, 
     &              FD%PhiTij, err
     &             )      
              enddo
            enddo

! ASSEMBLAGE 
!   INITIALISATION 
            do j = 1, 6*FD%nbPhiTij
              call DZEROS(6*FD%nbPhiTij, SD%elMat(1:6*FD%nbPhiTij,j))
            enddo
            call DZEROS(6*FD%nbPhiTij, SD%elRHS)

            call Viscoelastic 
     &         (
     &        FD%VRW, SD%ED, FD%Tij, FD%dTijdt, SD%FaceDDLNeighb, 
     &        FD%PhiTij, FD%PhiTij2D, SD%inflowFace, FD%BkGradPhiTij, 
     &        FD%nbPhiTij, FD%Tijk, FD%dTijkdt, FD%GradTijk, FD%PhiU, 
     &        FD%BkGradPhiU, FD%nbPhiU, FD%Uk, FD%GradUk, FD%FaceUk, 
     &        FD%UNI, SD%unsteady, SOLCj, time, FD%VEForcek, 
     &        FD%ViscoElSUPG, FD%ViscoElDG, SD%Adim, FD%lambdak(:,1), 
     &        FD%lambdak2D(:,:,1), FD%etak(:,1), FD%epsk(:,1),  
     &        FD%valphak(:,1), SD%nbQuad3D, SD%Weight3D, SD%absJac3D, 
     &        SD%elDim, SD%elNbFace, SD%FaceNormal, SD%nbQuad2D, 
     &        SD%Weight2D, SD%FaceJac2D, .true., .false., SD%elMat, 
     &        SD%elRHS, FD%VEModel, FD%StabLC, FD%StabLCParam, err
     &         )

! RESOLUTION 
            call DGSolveMat
     &         (
     &          SD%FaceDW(1,1:6*FD%nbPhiTij), 
     &          SD%FaceDW(2,1:6*FD%nbPhiTij), 
     &          SD%elMAT(1:6*FD%nbPhiTij,1:6*FD%nbPhiTij), 
     &          SD%elRHS(1:6*FD%nbPhiTij), 
     &          SD%FaceDW(3,1:6*FD%nbPhiTij), 
     &          SD%FaceDW(4,1:6*FD%nbPhiTij),
     &          SD%FaceDW(5,1:6*FD%nbPhiTij), 6*FD%nbPhiTij, 10, 
     &          1.0d-8, err
     &         )

! APPLICATION DE LA CORRECTION
! T11
            i = 1
            j = FD%nbPhiTij
            SD%FaceDW(1,i:j)=FD%Tij(1,1,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T12
            i = FD%nbPhiTij+1
            j = 2*FD%nbPhiTij
            SD%FaceDW(1,i:j)=FD%Tij(1,2,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T13 
            i = 2*FD%nbPhiTij+1
            j = 3*FD%nbPhiTij
            SD%FaceDW(1,i:j)=FD%Tij(1,3,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T22
            i = 3*FD%nbPhiTij+1
            j = 4*FD%nbPhiTij
            SD%FaceDW(1,i:j)=FD%Tij(2,2,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T23
            i = 4*FD%nbPhiTij+1
            j = 5*FD%nbPhiTij
            SD%FaceDW(1,i:j)=FD%Tij(2,3,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)
! T33
            i = 5*FD%nbPhiTij+1
            j = 6*FD%nbPhiTij
            SD%FaceDW(1,i:j)=FD%Tij(3,3,1:FD%nbPhiTij)+SD%FaceDW(3,i:j)

! POST-PROCESSING
! CALCUL DE LA NORME DU RESIDU
            ddum = DNRM2(6*FD%nbPhiTij,SD%elRHS(1:6*FD%nbPhiTij),1)
            ResNRMP = sqrt(ResNRMP**2.0d0+ddum**2.0d0)  

! ACTUALISE LA SOLUTION
! T11 
            i = 1
            j = FD%nbPhiTij
            FD%Tij(1,1,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T12
            i = FD%nbPhiTij+1
            j = 2*FD%nbPhiTij
            FD%Tij(1,2,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T13
            i = 2*FD%nbPhiTij+1
            j = 3*FD%nbPhiTij
            FD%Tij(1,3,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T22
            i = 3*FD%nbPhiTij+1
            j = 4*FD%nbPhiTij
            FD%Tij(2,2,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T23
            i = 4*FD%nbPhiTij+1
            j = 5*FD%nbPhiTij
            FD%Tij(2,3,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
! T33
            i = 5*FD%nbPhiTij+1
            j = 6*FD%nbPhiTij
            FD%Tij(3,3,1:FD%nbPhiTij) = SD%FaceDW(1,i:j)
            
!   CALCUL DES NORMES
            dSOLNRMP = 
     &           sqrt(dSOLNRMP**P +
     &           DNRM2(6*FD%nbPhiTij,SD%FaceDW(3,1:6*FD%nbPhiTij),1)**P) 
            SOLNRMP = 
     &           sqrt(SOLNRMP**P +
     &           DNRM2(6*FD%nbPhiTij,SD%FaceDW(1,1:6*FD%nbPhiTij),1)**P)
            ddum = DNRMINF(6*FD%nbPhiTij, SD%FaceDW(3,1:6*FD%nbPhiTij))
            if(ddum>dSOLNRMINF) dSOLNRMINF = ddum

!   ON INSERE DANS SOL
            do i = 1, 3
              do j = i, 3
                var = 'T11' 
                if(i==1 .and. j==2) var = 'T12'
                if(i==1 .and. j==3) var = 'T13'
                if(i==2 .and. j==2) var = 'T22'
                if(i==2 .and. j==3) var = 'T23'
                if(i==3 .and. j==3) var = 'T33'

                call putElVarCoef
     &           (
     &            SD%ED, var, SD%elNumbr, SOL, 
     &            FD%Tij(i,j,1:FD%nbPhiTij), err
     &           ) 
              enddo
            enddo

          endif 
        endif 
      endif
      
!----------------------------------------------------------------------!
!                       LA TEMPERATURE 

      if(getVarDOF(SD%ED,'T',err)>0)then
! LES COEFFICIENTS 
         call getElVarCoef(SD%ED,'T',SD%elNumbr,SOL,HT%T,err)

! TRANSFORMATION DES INTERPOLANTS
         call evalBkNIGrad(HT%TNI, SD%Bk, err)

! INTERPOLATION DE LA TEMPERATURE
         call InterpNI(HT%TNI, HT%T, HT%Tk, err)

! INTERPOLATION DU GRADIENT DE TEMPERATURE
         call InterpBkNIGrad(HT%TNI, HT%T, HT%GradTk, err)

! INTERPOLATION DU LAPLACIEN 
         call InterpBkNIdivGrad(HT%TNI,HT%T,HT%DivGradTk,err)
      endif


!----------------------------------------------------------------------!
!                    EQUATIONS DE MAXWELL FORME MIXTE
      if(getVarDOF(SD%ED, 'H1', err)>0 .and. EM%isDG)then 
! LES COEFFICIENTS 
        i = 1
        j = EM%nbPhiH
        call getElVarCoef(SD%ED,'H1',SD%elNumbr,SOL,EM%H(i:j),err)
        i = 1
        j = EM%nbPhiE
        call getElVarCoef(SD%ED,'E1',SD%elNumbr,SOL,EM%E(i:j),err)
         
        i = EM%nbPhiH + 1
        j = 2*EM%nbPhiH
        call getElVarCoef(SD%ED,'H2',SD%elNumbr,SOL,EM%H(i:j),err)
        i = EM%nbPhiE + 1
        j = 2*EM%nbPhiE
        call getElVarCoef(SD%ED,'E2',SD%elNumbr,SOL,EM%E(i:j),err)
          
        i = 2*EM%nbPhiH + 1
        j = 3*EM%nbPhiH
        call getElVarCoef(SD%ED,'H3',SD%elNumbr,SOL,EM%H(i:j),err) 
        i = 2*EM%nbPhiE + 1
        j = 3*EM%nbPhiE
        call getElVarCoef(SD%ED,'E3',SD%elNumbr,SOL,EM%E(i:j),err)

! TRANSFORMATION DES INTERPOLANTS
        call evalBkNIGrad(EM%HNI, SD%Bk, err)
        call getNI(EM%HNI, EM%PhiH, err)
        call getBkNIGrad(EM%HNI, EM%BkGradPhiH, err)
        call evalBkNIGrad(EM%ENI, SD%Bk, err)
        call getNI(EM%ENI, EM%PhiE, err)
        call getBkNIGrad(EM%ENI, EM%BkGradPhiE, err)

        call evalBkNIGrad(EM%HNI2D, SD%Bk, err)
        
! INTERPOLATION DE B ET E EN TOUT POINT DE GAUSS
        call VectInterpNI(EM%HNI, EM%H, EM%Hk, err)
        call VectInterpNI(EM%ENI, EM%E, EM%Ek, err)

! INTERPOLATION DE GradB ET GradE EN TOUT POINT DE GAUSS
        call VectInterpBkNIGrad(EM%HNI, EM%H, EM%GradHk,err)
        call VectInterpBkNIGrad(EM%ENI, EM%E, EM%GradEk,err)

! INTERPOLATION DE CurlB EN TOUT POINT DE GAUSS 
        call VectInterpBkNICurl(EM%HNI, EM%H, EM%CurlHk,err)


! CAS TRANSITOIRE
        if(SD%Unsteady)then
          i = 1
          j = EM%nbPhiH
          call getElVarCoef
     &             (
     &              SD%ED,'H1',SD%elNumbr,dSOLdt,EM%dHdt(i:j),err
     &             )
          i = 1
          j = EM%nbPhiE
          call getElVarCoef
     &            (
     &             SD%ED,'E1',SD%elNumbr,dSOLdt,EM%dEdt(i:j),err
     &            )
          i = EM%nbPhiH + 1
          j = 2*EM%nbPhiH
          call getElVarCoef
     &             (
     &              SD%ED,'H2',SD%elNumbr,dSOLdt,EM%dHdt(i:j),err
     &             )
          i = EM%nbPhiE + 1
          j = 2*EM%nbPhiE
          call getElVarCoef
     &             (
     &              SD%ED,'E2',SD%elNumbr,dSOLdt,EM%dEdt(i:j),err
     &             )
          i = 2*EM%nbPhiH + 1
          j = 3*EM%nbPhiH
          call getElVarCoef
     &             (
     &              SD%ED,'H3',SD%elNumbr,dSOLdt,EM%dHdt(i:j),err
     &             )
          i = 2*EM%nbPhiE + 1
          j = 3*EM%nbPhiE
          call getElVarCoef
     &             (
     &              SD%ED,'E3',SD%elNumbr,dSOLdt,EM%dEdt(i:j),err
     &             )
            
! INTERPOLATION DE LA DERIVEE 
          call VectInterpNI(EM%HNI,EM%dHdt,EM%dHkdt,err)
          call VectInterpNI(EM%ENI,EM%dEdt,EM%dEkdt,err)
        endif 

! ON CHERCHE LES INDICES DES NOEUDS DES ELEMENTS PARTAGEANT UNE FACE 
! CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
! ON INITIALISE LE VECTEUR isBndFaceCdn QUI SERT A IDENTIFIER LES 
! INTEGRALES AUX BORDS A CONSIDERER. ON CONSIDERE L'ORDRE SUIVANT
! [H1 H2 H3 E1 E2 E3]
        do i = 1, 6
          do j = 1, SD%elNbFace
            SD%isVarFaceInt(i,j) = .true.
          enddo 
        enddo 

        j = 1 
        do i = 1, 3
          var = 'H1' 
          if(i==2) var = 'H2'
          if(i==3) var = 'H3'
              
          do k = 1, SD%elNbFace
            call DZEROS
     &           (
     &            EM%nbPhiH,SD%FaceDDLNeighb(i,1,1:EM%nbPhiH,k)
     &           )

! ON INITIALISE A L'EQUIVALENT D'UNE CONDITION DE NEUMANN NON
            r = (i-1)*EM%nbPhiH + 1
            s = (i)*EM%nbPhiH
            SD%FaceDDLNeighb(i,1,1:EM%nbPhiH,k) = EM%H(r:s)
          enddo

          call getMeshFluxTable
     &         (
     &          SD%MD, var, e, SD%elNbFace, EM%nbPhiH,  
     &          SD%FaceIW(1:EM%nbPhiH,1:SD%elNbFace), .false., err
     &          )

          do n = 1, SD%elNbFace 
            flag = 0

! NUMEROTATION DES ELEMENTS 
            if(.not. go)then  
              eA = Neighbor(e,n,1)
              if(eA/=0)then 
                RENUM(j) = eA  
                j = j + 1
              endif
            endif
              
            do k = 1, SD%nbFaceNod 
              idum = FaceNod(k,n)

              if(SD%BndFace(n))then
                call Dirichlet
     &                 (
     &                  var, TagFace(e,n), SD%FaceElCoord(n,1:3,k), 
     &                  time, flag, val
     &                 )

                if(flag/=0)then
                        SD%FaceDDLNeighb(i,1,idum,n) = val 
                        SD%FaceIW(50,idum) = flag
                        SD%isVarFaceInt(i,n) = .true.
                endif
              endif

              if(flag == 0)then 
!                 SD%isVarFaceInt(i,n) = .true.
                ind = SD%FaceIW(idum,n)
                if(ind>0)then
                  SD%FaceDDLNeighb(i,1,idum,n) = SOL(ind)
                elseif(ind<0)then
                  ind = abs(ind)
                  SD%FaceDDLNeighb(i,1,idum,n) = ShareDDL(ind) 
                else
                  err = INVALID_ARG_ERR()
                  call WriteErrMessage(err,  'DGElSolveur')
                  return 
                endif
              endif
            enddo
              
            if(i==1)then
! EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
              call evalNI
     &               (
     &                EM%HNI2D, SD%FaceQuad2D(n,1:3,1:SD%nbQuad2D), 
     &                SD%nbQuad2D, err
     &               )
              call getNI(EM%HNI2D, Phi2D, err)
              do l = 1, EM%nbPhiH 
                do k = 1, SD%nbQuad2D
                  EM%phiH2D(n,l,k) = Phi2D(l,k)
                enddo 
              enddo
            endif

          enddo 
        enddo

        do i = 1, 3
          var = 'E1' 
          if(i==2) var = 'E2'
          if(i==3) var = 'E3'
              
          do k = 1, SD%elNbFace
            call DZEROS
     &           (
     &            EM%nbPhiE,SD%FaceDDLNeighb(i,2,1:EM%nbPhiE,k)
     &           )

! ON INITIALISE A L'EQUIVALENT D'UNE CONDITION DE NEUMANN NON
            r = (i-1)*EM%nbPhiE + 1
            s = (i)*EM%nbPhiE
            SD%FaceDDLNeighb(i,2,1:EM%nbPhiE,k) = EM%E(r:s)
          enddo

          call getMeshFluxTable
     &         (
     &          SD%MD, var, e, SD%elNbFace, EM%nbPhiE,  
     &          SD%FaceIW(1:EM%nbPhiE,1:SD%elNbFace), .false., err
     &          )

          do n = 1, SD%elNbFace 
            flag = 0
              do k = 1, SD%nbFaceNod 
                idum = FaceNod(k,n)

                if(SD%BndFace(n))then
                  call Dirichlet
     &                 (
     &                  var, TagFace(e,n), SD%FaceElCoord(n,1:3,k), 
     &                  time, flag, val
     &                 )

                  if(flag/=0)then
                        SD%FaceDDLNeighb(i,2,idum,n) = val 
                        SD%FaceIW(50,idum) = flag
!                         SD%isVarFaceInt(i+3,n) = .true.
                  endif
                endif
                
                if(flag ==0)then 
!                   SD%isVarFaceInt(i+3,n) = .true.
                  ind = SD%FaceIW(idum,n)
                  if(ind>0)then
                    SD%FaceDDLNeighb(i,2,idum,n) = SOL(ind)
                  elseif(ind<0)then
                    ind = abs(ind)
                    SD%FaceDDLNeighb(i,2,idum,n) = ShareDDL(ind) 
                  else
                    err = INVALID_ARG_ERR()
                    call WriteErrMessage(err,  'DGElSolveur')
                    return 
                  endif
                endif
              enddo

              if(i==1)then
! EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
                call evalNI
     &               (
     &                EM%ENI2D, SD%FaceQuad2D(n,1:3,1:SD%nbQuad2D), 
     &                SD%nbQuad2D, err
     &               )
                call getNI(EM%ENI2D, Phi2D, err)
                do l = 1, EM%nbPhiE 
                  do k = 1, SD%nbQuad2D
                    EM%phiE2D(n,l,k) = Phi2D(l,k)
                  enddo 
                enddo
              endif

          enddo
        enddo

! PROPRIETE PHYSIQUE
! RECUPERATION DU TAG DE L'ELEMENT COURANT
        ElTag = getMeshElTag(SD%MD,e,err)
        do i = 1, SD%nbFluid    
          call Permeability
     &         (
     &          SD%PD, SD%nbQuad3D, i, ElTag, EM%muk(:,i), err
     &         )

          call Resistivity
     &         (
     &          SD%PD, SD%nbQuad3D, i, ElTag, EM%CurlHk, 
     &          EM%rhok(:,i), HT%Tk, EM%Hk, EM%muk(:,i), err
     &         )

! SUR LES FACES 
!           do j = 1, SD%elNbFace    
!             call Permeability
!      &           (
!      &            SD%PD, SD%nbQuad2D, i, ElTag, EM%muk2D(j,:,i), err
!      &           )
            
!             call evalNI
!      &           (
!      &            EM%HNI2D, SD%FaceQuad2D(j,1:3,1:SD%nbQuad2D), 
!      &            SD%nbQuad2D, err
!      &           )
! ! ON EVALUE LE CurlH SUR LA FACE DANS EM%CurlHk
!             call VectInterpBkNICurl(EM%HNI2D, EM%H, EM%CurlHk, err)

!             call Resistivity
!      &           (
!      &            SD%PD, SD%nbQuad2D, i, ElTag, EM%CurlHk,  
!      &            EM%rhok2D(j,:,i), err
!      &           )

! ! POUR P-CURL NON LINEAIRE
! ! NORMALEMENT POUR PLUSIEURS MATERIAUX IL FAUT CHERCHER LE ELTAG DE L'ELEMENT VOISIN
! ! PARTAGEANT LA FACE : POUR LE FAIRE, IL FAUT ALLER JOUER DANS FLUXEXTTABLE DANS MESH
! ! ET COMMUNIQUER LE NUMERO DES ELEMENTS VOISINS... C EST QUAND MEME BEAUCOUP DE TRAVAIL
! ! DANS LA VERSION PARALLELE A CAUSE DES DIFFERENTS DOMAINES ET DES DEUX NIVEAUX DE 
! ! NUMEROTATION DES ELEMENTS. ICI, ON CONSIDERE UN SEUL MATERIAU 
!             r = 1 
!             s = EM%nbPhiH
!             SD%FaceDW(1,r:s) = SD%FaceDDLNeighb(1,1,1:EM%nbPhiH,j)
!             r = EM%nbPhiH + 1 
!             s = 2*EM%nbPhiH 
!             SD%FaceDW(1,r:s) = SD%FaceDDLNeighb(2,1,1:EM%nbPhiH,j)
!             r = 2*EM%nbPhiH + 1 
!             s = 3*EM%nbPhiH 
!             SD%FaceDW(1,r:s) = SD%FaceDDLNeighb(3,1,1:EM%nbPhiH,j)

!             call VectInterpBkNICurl
!      &           (
!      &            EM%HNI2D, SD%FaceDW(1,1:3*EM%nbPhiH), 
!      &            EM%CurlHk, err
!      &           )
!             call Resistivity
!      &           (
!      &            SD%PD, SD%nbQuad2D, i, ElTag, EM%CurlHk,  
!      &            EM%rhokStar2D(j,:,i), err
!      &           )

!           enddo
! ! ON REEVALUE EM%CurlBk SUR L'ELEMENT (CA PERMET D'EVITER D'ALLOUER UN AUTRE VECTEUR) 
!           call VectInterpBkNICurl(EM%HNI, EM%H, EM%CurlHk, err)

        enddo  
 
! PRISE EN COMPTE DE LA PSEUDO CONCENTRATION
        if(SD%nbFluid > 1)then
          idum = SD%nbFluid - 1
          do i = 1, MAX(SD%nbFluid - 1,1)
            var = 'F1'
            if(i == 2) var = 'F2'

            call getElVarCoef
     &           (
     &           SD%ED,var,SD%elNumbr,TR%SOLSTAR,TR%Fhat(:,i),err
     &           )
            call InterpNI(TR%FNI,TR%FHat(:,i),TR%FHatk(:,i),err)

          enddo 
          call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, EM%muk) 
          call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, EM%rhok) 

!           do i = 1, SD%elNbFace 
!             call evalNI
!      &           (
!      &            TR%FNI2D, TR%phiF2D(i,1:TR%nbPhiF,1:SD%nbQuad2D), 
!      &            SD%nbQuad2D, err
!      &           ) 

!             do j = 1, MAX(SD%nbFluid - 1,1)
!               call InterpNI
!      &             (
!      &              TR%FNI2D, TR%FHat(:,j), TR%FHatk(:,j), err
!      &             )
!             enddo

!             call PseudoConcMerge
!      &           (
!      &            SD%nbQuad2D, TR%FHatk, idum, EM%muk2D(i,:,:)
!      &           )
!             call PseudoConcMerge
!      &           (
!      &            SD%nbQuad2D, TR%FHatk, idum, EM%rhok2D(i,:,:)
!      &           )

!           enddo

        endif


! FORCES DEFINIES PAR L'UTILISATEUR
! EVALUATION DE LA FORCE EN TOUT POINT DE GAUSS 
        if(EM%ExtForce)then 
          call MaxwellExtForce
     &         (
     &          SD%nbQuad3D, SD%Quad3DK, time, EM%ExtForcek
     &         )

! PROJECTION DU TERME DE FORCE AU SENS DE L2
          do i = 1, 3
            call L2Projection
     &           (
     &            SD%elMat, SD%elRHS, SD%FaceDW(1:EM%nbPhiH,1),
     &            SD%nbQuad3D, SD%weight3D, EM%HNI,  
     &            EM%ExtForcek(i,:), EM%nbPhiH, EM%PhiH, err
     &           )
          enddo 
        endif    

! CALCUL DE LA PERTE AC
        do k = 1, SD%nbQuad3D  
          do i = 1, 3
            SD%ACLOSS = SD%ACLOSS
     &                  + EM%rhok(k,1)*EM%CurlHk(i,k)
     &                  * EM%CurlHk(i,k)*SD%weight3D(k)
     &                  * SD%absJac3D
          enddo
        enddo

! ASSEMBLAGE 
!   INITIALISATION 
        idum = 3*(EM%nbPhiH + EM%nbPhiE)
        do j = 1, idum
            call DZEROS(idum, SD%elMat(1:idum,j))
        enddo
        call DZEROS(idum, SD%elRHS(1:idum))
        call MaxwellDGNodal
     &   (
     &   EM%RW, SD%ED, EM%H, EM%dHdt, EM%PhiH, EM%BkGradPhiH, 
     &   EM%nbPhiH, EM%Hk, EM%dHkdt, SD%FaceDDLNeighb(:,1,:,:),  
     &   EM%PhiH2D,EM%E,EM%dEdt,EM%PhiE,EM%BkGradPhiE,EM%nbPhiE,EM%Ek, 
     &   SD%FaceDDLNeighb(:,2,:,:), EM%PhiE2D, FD%PhiU, FD%BkGradPhiU, 
     &   FD%nbPhiU, FD%Uk, FD%GradUk, EM%muk(:,1), EM%rhok(:,1), 
     &   EM%muk2D(:,:,1), EM%rhok2D(:,:,1), EM%rhokStar2D(:,:,1), 
     &   SD%unsteady, SOLCj, time, EM%Ohm, EM%ExtForce, EM%ExtForcek, 
     &   SD%Adim, SD%nbQuad3D, SD%Weight3D, SD%absJac3D, SD%elNbFace, 
     &   SD%FaceNormal, SD%nbQuad2D, SD%Weight2D, SD%FaceJac2D, 
     &   SD%BndFace, .true., .false., SD%elMat, SD%elRHS, 
     &   SD%isVarFaceInt, err
     &   )

! RESOLUTION 
        call DGSolveMat
     &       (
     &       SD%FaceDW(1,1:idum), SD%FaceDW(2,1:idum), 
     &       SD%elMAT(1:idum,1:idum), SD%elRHS(1:idum), 
     &       SD%FaceDW(3,1:idum), SD%FaceDW(4,1:idum),
     &       SD%FaceDW(5,1:idum), idum, 10, 1.0d-8, err
     &       )

! APPLICATION DE LA CORRECTION
! H1
        i = 1
        j = EM%nbPhiH
        SD%FaceDW(1,i:j) = EM%H(i:j) + SD%FaceDW(3,i:j)
! H2
        i = EM%nbPhiH + 1
        j = 2*EM%nbPhiH
        SD%FaceDW(1,i:j) = EM%H(i:j) + SD%FaceDW(3,i:j)
! H3 
        i = 2*EM%nbPhiH + 1
        j = 3*EM%nbPhiH
        SD%FaceDW(1,i:j) = EM%H(i:j) + SD%FaceDW(3,i:j)
! E1
        k = 1 
        l = EM%nbPhiE 
        i = 3*EM%nbPhiH + k
        j = 3*EM%nbPhiH + l 
        SD%FaceDW(1,i:j) = EM%E(k:l) + SD%FaceDW(3,i:j)

! E2
        k = EM%nbPhiE + 1 
        l = 2*EM%nbPhiE 
        i = 3*EM%nbPhiH + k
        j = 3*EM%nbPhiH + l 
        SD%FaceDW(1,i:j) = EM%E(k:l) + SD%FaceDW(3,i:j)
! E3
        k = 2*EM%nbPhiE + 1 
        l = 3*EM%nbPhiE 
        i = 3*EM%nbPhiH + k
        j = 3*EM%nbPhiH + l 
        SD%FaceDW(1,i:j) = EM%E(k:l) + SD%FaceDW(3,i:j)
! L 
        if(EM%Mixed)then
          k = 1 
          l = EM%nbPhiL 
          i = 3*(EM%nbPhiH+EM%nbPhiE) + k
          j = 3*(EM%nbPhiH+EM%nbPhiE) + l 
          SD%FaceDW(1,i:j) = EM%L(k:l) + SD%FaceDW(3,i:j)
        endif 


! POST-PROCESSING
! CALCUL DE LA NORME DU RESIDU
        ddum = DNRM2(idum,SD%elRHS(1:idum),1)
        ResNRMP = sqrt(ResNRMP**2.0d0+ddum**2.0d0)  

! ACTUALISE LA SOLUTION
! H1 
        i = 1
        j = EM%nbPhiH
        EM%H(i:j) = SD%FaceDW(1,i:j)
! H2
        i = EM%nbPhiH + 1
        j = 2*EM%nbPhiH
        EM%H(i:j) = SD%FaceDW(1,i:j) 
  
! H3 
        i = 2*EM%nbPhiH + 1
        j = 3*EM%nbPhiH
        EM%H(i:j) = SD%FaceDW(1,i:j)   
! E1
        k = 1 
        l = EM%nbPhiE 
        i = 3*EM%nbPhiH + k
        j = 3*EM%nbPhiH + l 
        EM%E(k:l) = SD%FaceDW(1,i:j)

! E2
        k = EM%nbPhiE + 1 
        l = 2*EM%nbPhiE 
        i = 3*EM%nbPhiH + k
        j = 3*EM%nbPhiH + l 
        EM%E(k:l) = SD%FaceDW(1,i:j)
! E3
        k = 2*EM%nbPhiE + 1 
        l = 3*EM%nbPhiE 
        i = 3*EM%nbPhiH + k
        j = 3*EM%nbPhiH + l 
        EM%E(k:l) = SD%FaceDW(1,i:j)
            
!   CALCUL DES NORMES
        dSOLNRMP = 
     &           sqrt(dSOLNRMP**P +
     &           DNRM2(idum,SD%FaceDW(3,1:idum),1)**P) 
        SOLNRMP = 
     &           sqrt(SOLNRMP**P +
     &           DNRM2(idum,SD%FaceDW(1,1:idum),1)**P)
        ddum = DNRMINF(idum, SD%FaceDW(3,1:idum))
        if(ddum>dSOLNRMINF) dSOLNRMINF = ddum

!   ON INSERE DANS SOL
        do i = 1, 3
          var = 'H1' 
          if(i==2) var = 'H2'
          if(i==3) var = 'H3'
          k = (i-1)*EM%nbPhiH + 1
          l = i*EM%nbPhiH

          call putElVarCoef
     &         (
     &          SD%ED, var, SD%elNumbr, SOL, EM%H(k:l), err
     &         ) 
        enddo
        do i = 1, 3
          var = 'E1' 
          if(i==2) var = 'E2'
          if(i==3) var = 'E3'
          k = (i-1)*EM%nbPhiE + 1
          l = i*EM%nbPhiE

          call putElVarCoef
     &         (
     &          SD%ED, var, SD%elNumbr, SOL, EM%E(k:l), err
     &         ) 
        enddo

      endif 

!----------------------------------------------------------------------!
!          EQUATIONS DE MAXWELL FORMULATION MIXTE - VECTORIEL
      if(getVarDOF(SD%ED, 'H', err)>0 .and. EM%isDG)then 

! L'ORIENTATION DES ARRETES
         SD%elEdgeSign(1:elNbEdge) = EdgeVectSign(SD%ED,SD%elVertInd)

! ACQUISITION DE LA TABLE elEdgeGraph
         call getElEdgeGraph(SD%ED, elEdgeGraph, err)
! LES COEFFICIENTS 
         call getElVarCoef(SD%ED,'H',SD%elNumbr,SOL,EM%H,err)
         
! TRANSFORMATION DES INTERPOLANTS
         call evalBkVI(EM%HVI, SD%Bk, SD%elEdgeSign, err)
         call evalBkVIGrad(EM%HVI, SD%Bk, SD%elEdgeSign, err)
         call evalBkVICurl(EM%HVI, SD%Bk, SD%elEdgeSign, err)

         call getBkVI(EM%HVI, EM%BkPsiH, err)
         call getBkVIGrad(EM%HVI, EM%BkGradPsiH, err)
         call getBkVICurl(EM%HVI, EM%BkCurlPsiH, err)

! INTERPOLATION DE E EN TOUT POINT DE Quad
         call InterpBkVI(EM%HVI, EM%H, EM%Hk, err)

! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
         call InterpBkVICurl(EM%HVI,EM%H,EM%CurlHk,err)
         
! LES COEFFICIENTS 
         call getElVarCoef(SD%ED,'E',SD%elNumbr,SOL,EM%E,err)
         
! TRANSFORMATION DES INTERPOLANTS
         call evalBkVI(EM%EVI, SD%Bk, SD%elEdgeSign, err)
         call evalBkVIGrad(EM%EVI, SD%Bk, SD%elEdgeSign, err)
         call evalBkVICurl(EM%EVI, SD%Bk, SD%elEdgeSign, err)

         call getBkVI(EM%EVI, EM%BkPsiE, err)
         call getBkVIGrad(EM%EVI, EM%BkGradPsiE, err)
         call getBkVICurl(EM%EVI, EM%BkCurlPsiE, err)

! INTERPOLATION DE E EN TOUT POINT DE Quad
         call InterpBkVI(EM%EVI, EM%E, EM%Ek, err)

! CAS TRANSITOIRE
        if(SD%Unsteady)then
            call getElVarCoef
     &      (
     &      SD%ED,'H',SD%elNumbr,dSOLdt,EM%dHdt,err
     &      )

            call getElVarCoef
     &      (
     &      SD%ED,'E',SD%elNumbr,dSOLdt,EM%dEdt,err
     &      )

! INTERPOLATION DE LA DERIVEE 
            call InterpBkVI(EM%HVI,EM%dHdt,EM%dHkdt,err)
            call InterpBkVI(EM%EVI,EM%dEdt,EM%dEkdt,err)
        endif 

! ON CHERCHE LES INDICES DES NOEUDS DES ELEMENTS PARTAGEANT UNE FACE 
! CORRESPONDANTES AU NOEUD DE L'ELEMENT COURANT
        j = 1 
        var = 'H' 
        do k = 1, SD%elNbFace
          call DZEROS
     &         (
     &            EM%nbPsiH,SD%FaceDDLNeighb(1,1,1:EM%nbPsiH,k)
     &         )

! ON INITIALISE A L'EQUIVALENT D'UNE CONDITION DE NEUMANN HOMOGENE
          r = 1
          s = EM%nbPsiH 
          SD%FaceDDLNeighb(1,1,1:EM%nbPsiH,k) = EM%H(r:s)
        enddo

        call getMeshFluxTable
     &       (
     &        SD%MD, var, e, SD%elNbFace, EM%nbPsiH,  
     &        SD%FaceIW(1:EM%nbPsiH,1:SD%elNbFace), .true., err
     &       )

        do n = 1, SD%elNbFace 
          flag = 0

! NUMEROTATION DES ELEMENTS 
          if(.not. go)then  
            eA = Neighbor(e,n,1)
            if(eA/=0)then 
              RENUM(j) = eA  
              j = j + 1
            endif
          endif
              
          do k = 1, 3 ! IL Y A TROIS EDGES PAR FACE 
            idum = Face2Edge(n,k)
            idum1 = elEdgeGraph(1,idum)
            idum2 = elEdgeGraph(2,idum)
! ON S'ASSURE DE L'ORIENTATION
            if(connect(idum2,e)<connect(idum1,e))then 
              idum3 = idum2 
              idum2 = idum1
              idum1 = idum3
            endif 

            if(SD%BndFace(n))then

              call Dirichlet
     &             (
     &              var, TagFace(e,n), SD%elVert(1:3,idum1), 
     &              time, flag, dtmp
     &             )

              if(flag/=0)then 
                val = 0.0d0 
                vect = SD%elVert(1:3,idum2) - SD%elVert(1:3,idum1)      
                do r = 1, SD%nbQuad1D
                  coord = SD%elVert(1:3,idum1) + SD%Quad1D(1,r)*vect     
                  call Dirichlet
     &                 (
     &                  var, TagFace(e,n), coord, time, flag, dtmp
     &                 )
            
                  val = val 
     &                 + (vect(1)*dtmp(1)
     &                 +  vect(2)*dtmp(2)
     &                 +  vect(3)*dtmp(3))*SD%Weight1D(r)
                enddo
              endif 

              if(flag/=0)then
                SD%FaceDDLNeighb(1,1,idum,n) = val 
                SD%FaceIW(50,idum) = flag
              endif
            endif

            if(flag ==0)then 
              ind = SD%FaceIW(idum,n)
              if(ind>0)then
                SD%FaceDDLNeighb(1,1,idum,n) = SOL(ind)
              elseif(ind<0)then
                ind = abs(ind)
                SD%FaceDDLNeighb(1,1,idum,n) = ShareDDL(ind) 
              else
                err = INVALID_ARG_ERR()
                call WriteErrMessage(err,  'DGElSolveur')
                return 
              endif
            endif
          enddo
              
! EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
          call evalVI
     &         (
     &          EM%HVI2D, SD%FaceQuad2D(n,1:3,1:SD%nbQuad2D), 
     &          SD%nbQuad2D, err
     &         )

          call evalBkVI(EM%HVI2D, SD%Bk, SD%elEdgeSign, err)
          call getBkVI(EM%HVI2D, Psi2D, err)

          do l = 1, EM%nbPsiH 
            do k = 1, SD%nbQuad2D
              EM%psiH2D(n,l,1:3,k) = Psi2D(l,1:3,k)
            enddo 
          enddo

        enddo 

        var = 'E'     
        do k = 1, SD%elNbFace
          call DZEROS
     &         (
     &          EM%nbPsiE,SD%FaceDDLNeighb(1,2,1:EM%nbPsiE,k)
     &         )

! ON INITIALISE A L'EQUIVALENT D'UNE CONDITION DE NEUMANN HOMOGENE
          r = 1
          s = EM%nbPsiE
          SD%FaceDDLNeighb(1,2,1:EM%nbPsiE,k) = EM%E(r:s)
        enddo

        call getMeshFluxTable
     &       (
     &        SD%MD, var, e, SD%elNbFace, EM%nbPsiE,  
     &        SD%FaceIW(1:EM%nbPsiE,1:SD%elNbFace), .true., err
     &       )

        do n = 1, SD%elNbFace 
          flag = 0
              
          do k = 1, 3 ! IL Y A TROIS EDGES PAR FACE 
            idum = Face2Edge(n,k)
            idum1 = elEdgeGraph(1,idum)
            idum2 = elEdgeGraph(2,idum)
! ON S'ASSURE DE L'ORIENTATION
            if(connect(idum2,e)<connect(idum1,e))then 
              idum3 = idum2 
              idum2 = idum1
              idum1 = idum3
            endif 

            if(SD%BndFace(n))then

              call Dirichlet
     &             (
     &              var, TagFace(e,n), SD%elVert(1:3,idum1), 
     &              time, flag, dtmp
     &             )

              if(flag/=0)then 
                val = 0.0d0 
                vect = SD%elVert(1:3,idum2) - SD%elVert(1:3,idum1)      
                do r = 1, SD%nbQuad1D
                  coord = SD%elVert(1:3,idum1) + SD%Quad1D(1,r)*vect     
                  call Dirichlet
     &                 (
     &                  var, TagFace(e,n), coord, time, flag, dtmp
     &                 )
            
                  val = val 
     &                 + (vect(1)*dtmp(1)
     &                 +  vect(2)*dtmp(2)
     &                 +  vect(3)*dtmp(3))*SD%Weight1D(r)
                enddo
              endif 

              if(flag/=0)then
                SD%FaceDDLNeighb(1,2,idum,n) = val 
                SD%FaceIW(50,idum) = flag
              endif
            endif

            if(flag ==0)then 
              ind = SD%FaceIW(idum,n)
              if(ind>0)then
                SD%FaceDDLNeighb(1,2,idum,n) = SOL(ind)
              elseif(ind<0)then
                ind = abs(ind)
                SD%FaceDDLNeighb(1,2,idum,n) = ShareDDL(ind) 
              else
                err = INVALID_ARG_ERR()
                call WriteErrMessage(err,  'DGElSolveur')
                return 
              endif
            endif
          enddo
              
! EVALUATION DE W SUR LES POINTS DE GAUSS DE LA FACE
          call evalVI
     &         (
     &          EM%EVI2D, SD%FaceQuad2D(n,1:3,1:SD%nbQuad2D), 
     &          SD%nbQuad2D, err
     &         )

          call evalBkVI(EM%EVI2D, SD%Bk, SD%elEdgeSign, err)
          call getBkVI(EM%EVI2D, Psi2D, err)

          do l = 1, EM%nbPsiE 
            do k = 1, SD%nbQuad2D
              EM%psiE2D(n,l,1:3,k) = Psi2D(l,1:3,k)
            enddo 
          enddo

        enddo

! PROPRIETE PHYSIQUE
! RECUPERATION DU TAG DE L'ELEMENT COURANT
        ElTag = getMeshElTag(SD%MD,e,err)
            
        do i = 1, SD%nbFluid    
          call Permeability
     &         (
     &          SD%PD, SD%nbQuad3D, i, ElTag, EM%muk(:,i), err
     &         )
     
          call Resistivity
     &         (
     &          SD%PD, SD%nbQuad3D, i, ElTag, EM%CurlHk, 
     &          EM%rhok(:,i), HT%Tk, EM%Hk, EM%muk(:,i),err
     &         )

        enddo  
 
! PRISE EN COMPTE DE LA PSEUDO CONCENTRATION
        if(SD%nbFluid > 1)then
          idum = SD%nbFluid - 1
          do i = 1, MAX(SD%nbFluid - 1,1)
            var = 'F1'
            if(i == 2) var = 'F2'

            call getElVarCoef
     &           (
     &           SD%ED,var,SD%elNumbr,TR%SOLSTAR,TR%Fhat(:,i),err
     &           )
            call InterpNI(TR%FNI,TR%FHat(:,i),TR%FHatk(:,i),err)

          enddo 
          call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, EM%muk) 
          call PseudoConcMerge(SD%nbQuad3D, TR%FHatk, idum, EM%rhok) 

        endif

! FORCES DEFINIES PAR L'UTILISATEUR
! EVALUATION DE LA FORCE EN TOUT POINT DE GAUSS 
        if(EM%ExtForce)then 
          call MaxwellExtForce
     &         (
     &          SD%nbQuad3D, SD%Quad3DK, time, EM%ExtForcek
     &         )

! PROJECTION DU TERME DE FORCE AU SENS DE L2
            call L2ProjectionVect
     &           (
     &            SD%elMat, SD%elRHS, SD%FaceDW(1:EM%nbPsiH,1),
     &            SD%nbQuad3D, SD%weight3D, EM%HVI,  
     &            EM%ExtForcek(1:3,:), EM%nbPsiH, EM%BkPsiH, err
     &           )
        endif    

! CALCUL DE LA PERTE AC

        call VectInterpNI(EM%ENI, EM%E, EM%Ek, err)
        do k = 1, SD%nbQuad3D  
          do i = 1, 3
!             SD%ACLOSS = SD%ACLOSS
!      &                  + EM%Ek(i,k)
!      &                  * EM%CurlHk(i,k)*SD%weight3D(k)
!      &                  * SD%absJac3D
            SD%ACLOSS = SD%ACLOSS
     &                  + EM%rhok(k,1)*EM%CurlHk(i,k)
     &                  * EM%CurlHk(i,k)*SD%weight3D(k)
     &                  * SD%absJac3D
          enddo
        enddo

! ASSEMBLAGE 
!   INITIALISATION 
        idum = (EM%nbPsiH + EM%nbPsiE)
        do j = 1, idum
            call DZEROS(idum, SD%elMat(1:idum,j))
        enddo
        call DZEROS(idum, SD%elRHS(1:idum))
        call MaxwellDGNedelec
     &   (
     &   EM%RW, SD%ED, EM%H, EM%dHdt, EM%BkPsiH, EM%BkCurlPsiH, 
     &   EM%nbPsiH, EM%Hk, EM%dHkdt, SD%FaceDDLNeighb(1,1,:,:),  
     &   EM%PsiH2D,EM%E,EM%dEdt,EM%BkPsiE,EM%BkCurlPsiE,EM%nbPsiE,EM%Ek, 
     &   SD%FaceDDLNeighb(1,2,:,:), EM%PsiE2D, FD%PhiU, FD%BkGradPhiU, 
     &   FD%nbPhiU, FD%Uk, FD%GradUk, EM%muk(:,1), EM%rhok(:,1), 
     &   EM%muk2D(:,:,1), EM%rhok2D(:,:,1),  
     &   SD%unsteady, SOLCj, time, EM%Ohm, EM%ExtForce, EM%ExtForcek, 
     &   SD%Adim, SD%nbQuad3D, SD%Weight3D, SD%absJac3D, SD%elNbFace, 
     &   SD%FaceNormal, SD%nbQuad2D, SD%Weight2D, SD%FaceJac2D, 
     &   SD%BndFace, .true., .false., SD%elMat, SD%elRHS, err
     &   )

! RESOLUTION 
        call DGSolveMat
     &       (
     &       SD%FaceDW(1,1:idum), SD%FaceDW(2,1:idum), 
     &       SD%elMAT(1:idum,1:idum), SD%elRHS(1:idum), 
     &       SD%FaceDW(3,1:idum), SD%FaceDW(4,1:idum),
     &       SD%FaceDW(5,1:idum), idum, 10, 1.0d-8, err
     &       )

! APPLICATION DE LA CORRECTION
! H
        i = 1
        j = EM%nbPsiH
        SD%FaceDW(1,i:j) = EM%H(i:j) + SD%FaceDW(3,i:j)
! E
        k = 1 
        l = EM%nbPsiE 
        i = EM%nbPsiH + k
        j = EM%nbPsiH + l 
        SD%FaceDW(1,i:j) = EM%E(k:l) + SD%FaceDW(3,i:j)

! POST-PROCESSING
! CALCUL DE LA NORME DU RESIDU
        ddum = DNRM2(idum,SD%elRHS(1:idum),1)
        ResNRMP = sqrt(ResNRMP**2.0d0+ddum**2.0d0)  

! ACTUALISE LA SOLUTION
! H
        i = 1
        j = EM%nbPsiH
        EM%H(i:j) = SD%FaceDW(1,i:j)  
! E
        k = 1 
        l = EM%nbPsiE 
        i = EM%nbPsiH + k
        j = EM%nbPsiH + l 
        EM%E(k:l) = SD%FaceDW(1,i:j)
            
!   CALCUL DES NORMES
        dSOLNRMP = 
     &           sqrt(dSOLNRMP**P +
     &           DNRM2(idum,SD%FaceDW(3,1:idum),1)**P) 
        SOLNRMP = 
     &           sqrt(SOLNRMP**P +
     &           DNRM2(idum,SD%FaceDW(1,1:idum),1)**P)
        ddum = DNRMINF(idum, SD%FaceDW(3,1:idum))
        if(ddum>dSOLNRMINF) dSOLNRMINF = ddum

!   ON INSERE DANS SOL
        var = 'H' 
        k = 1
        l = EM%nbPsiH

        call putElVarCoef
     &       (
     &        SD%ED, var, SD%elNumbr, SOL, EM%H(k:l), err
     &       ) 

        var = 'E' 
        k = 1
        l = EM%nbPsiE

        call putElVarCoef
     &       (
     &        SD%ED, var, SD%elNumbr, SOL, EM%E(k:l), err
     &       ) 

      endif 

! DEALLOCATION/NULLIFY
      nullify(Neighbor)
      nullify(TagFace)
      nullify(elFaceGraph)
      nullify(elEdgeGraph) 
      nullify(connect)  
      nullify(Phi2D)
      nullify(BkGradPhi2D)
      nullify(SD)
      nullify(FD)
      nullify(TR)
      nullify(PM)
      nullify(EM)
      nullify(HT)

      end subroutine DGElSolveur
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGSolveMat
     &           (
     &            W1, W2, MAT, RHS, dSOL, L, R, D, n, tol, err
     &           )
      implicit none 
!     ARGUMENT(S)
      double precision, dimension(:), intent(inout)     :: W1
      double precision, dimension(:), intent(inout)     :: W2 
      double precision, dimension(:,:), intent(inout)   :: MAT 
      double precision, dimension(:), intent(inout)     :: RHS 
      double precision, dimension(:), intent(inout)     :: dSOL 
      double precision, dimension(:), intent(inout)     :: L 
      double precision, dimension(:), intent(inout)     :: R
      integer, intent(in)                               :: D
      integer,intent(in)                                :: n
      double precision,intent(in)                       :: tol
      integer,intent(inout)                             :: err

!     VARIABLE(S) 
      integer                                           :: i 
      
! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE DROITE EST PLUS 
! PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do i = 1, D
         if(abs(RHS(i)) < epsilon(1.0d0)) RHS(i) = 0.0d0
      enddo
      
! 1) RESCALING DE LA MATRICE
      call RESCALEMAT(D, Mat(1:D,1:D), L(1:D), R(1:D), err)

! 2) Application sur elRHS => inv(D1_hat)*elRHS
      do i = 1, D
        RHS(i) = RHS(i)/L(i)
      enddo

! 3) Resolution locale
      call DLUFACTORIZE(D, Mat(1:D,1:D), err)

      call DLUITERREF
     &     (
     &     D, W1(1:D), W2(1:D), Mat(1:D,1:D), dSOL(1:D),
     &     RHS(1:D), n, tol, err
     &     )

! 4) Recuperation de la solution
      do i = 1, D
        dSOL(i) = dSOL(i)/R(i)
      enddo
      
      err = OK()
      return
      end subroutine DGSolveMat
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine L2Projection
     & (
     &  Mat, RHS, W, nbQuad3D, weight3D, NI, Vk, nbPhiW, PhiW3D, err
     & )
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:), intent(inout)     :: Mat 
      double precision, dimension(:), intent(inout)       :: RHS
      double precision, dimension(:), intent(inout)       :: W 
      integer, intent(in)                                 :: nbQuad3D
      double precision, dimension(:),intent(in)           :: weight3D
      type(NodalInterp), intent(inout)                    :: NI 
      double precision, dimension(:),intent(inout)        :: Vk
      integer, intent(in)                                 :: nbPhiW
      double precision, dimension(:,:),intent(in)         :: PhiW3D
      integer, intent(out)                                :: err

! VARIABLE
      integer                                             :: k
      integer                                             :: n

! INITIALISATION
      do k = 1, nbPhiW
        call DZEROS(nbPhiW, Mat(1:nbPhiW,k))
      enddo

      call DZEROS(nbPhiW, W)
      call DZEROS(nbPhiW, RHS(1:nbPhiW))
      
! ON PROJETTE V SUR L'ESPACE DE W
! CONSTRUCTION DE Phi_iPhi_j
      do n = 1, nbPhiW

        call DZEROS(nbPhiW, W(1:nbPhiW))
        do k = 1, nbQuad3D
          W(1:nbPhiW) = W(1:nbPhiW) + PhiW3D(n,k)*
     &        PhiW3D(1:nbPhiW,k)*weight3D(k)
          RHS(n) = RHS(n) + Vk(k)*PhiW3D(n,k)*weight3D(k)
        enddo

        Mat(1:nbPhiW, n) = W(1:nbPhiW)
      enddo

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE DROITE EST PLUS 
! PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do n = 1, nbPhiW
        if(abs(RHS(n)) < epsilon(1.0d0)) RHS(n) = 0.0d0
      enddo
! ATTENTION : ON NE CONSIDERE PAS LE JACOBIEN 3D PUISQUE ANALYTIQUEMENT
!             IL SE SIMPLIFIE
      
! RESOLUTION ET ACQUISITION DES COEFFICIENTS
      call DLUFACTORIZE(nbPhiW, Mat(1:nbPhiW,1:nbPhiW), err)
      call DLUSOLVE
     &     (
     &     nbPhiW, Mat(1:nbPhiW,1:nbPhiW), W(1:nbPhiW), 
     &     RHS(1:nbPhiW), err)

! INTERPOLATION AUX POINTS DE GAUSS 3D
      call InterpNI(NI, W, Vk, err)

      err = OK()
      return
      end subroutine L2Projection
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine L2ProjectionVect
     & (
     &  Mat, RHS, W, nbQuad3D, weight3D, VI, Vk, nbPsiW, PsiW3D, err
     & )
      implicit none 
! ARGUMENT(S)
      double precision, dimension(:,:), intent(inout)     :: Mat 
      double precision, dimension(:), intent(inout)       :: RHS
      double precision, dimension(:), intent(inout)       :: W 
      integer, intent(in)                                 :: nbQuad3D
      double precision, dimension(:),intent(in)           :: weight3D
      type(VectInterp), intent(inout)                     :: VI 
      double precision, dimension(:,:),intent(inout)      :: Vk
      integer, intent(in)                                 :: nbPsiW
      double precision, dimension(:,:,:),intent(in)       :: PsiW3D
      integer, intent(out)                                :: err

! VARIABLE
      integer                                             :: k
      integer                                             :: n

! INITIALISATION
      do k = 1, nbPsiW
        call DZEROS(nbPsiW, Mat(1:nbPsiW,k))
      enddo

      call DZEROS(nbPsiW, W)
      call DZEROS(nbPsiW, RHS(1:nbPsiW))

! ON PROJETTE V SUR L'ESPACE DE W
! CONSTRUCTION DE Psi_iPsi_j
      do n = 1, nbPsiW

        call DZEROS(nbPsiW, W(1:nbPsiW))
        do k = 1, nbQuad3D
          W(1:nbPsiW) = W(1:nbPsiW) + (
     &                PsiW3D(n,1,k)*PsiW3D(1:nbPsiW,1,k) +
     &                PsiW3D(n,2,k)*PsiW3D(1:nbPsiW,2,k) + 
     &                PsiW3D(n,3,k)*PsiW3D(1:nbPsiW,3,k))*weight3D(k)
          RHS(n) = RHS(n) + (
     &             Vk(1,k)*PsiW3D(n,1,k) +
     &             Vk(2,k)*PsiW3D(n,2,k) + 
     &             Vk(3,k)*PsiW3D(n,3,k) 
     &                      )*weight3D(k)
        enddo

        Mat(1:nbPsiW, n) = W(1:nbPsiW)
      enddo

! STABILISATION NUMERIQUE DU MEMBRE DE DROITE 
! EN D'AUTRES TERMES, SI LA COMPOSANTE I DU MEMBRE DE DROITE EST PLUS 
! PETITE QUE LE EPSILON MACHINE, C'EST 0.0D0.
      do n = 1, nbPsiW
        if(abs(RHS(n)) < epsilon(1.0d0)) RHS(n) = 0.0d0
      enddo
! ATTENTION : ON NE CONSIDERE PAS LE JACOBIEN 3D PUISQUE ANALYTIQUEMENT
!             IL SE SIMPLIFIE
      
! RESOLUTION ET ACQUISITION DES COEFFICIENTS
      call DLUFACTORIZE(nbPsiW, Mat(1:nbPsiW,1:nbPsiW), err)
      call DLUSOLVE
     &     (
     &     nbPsiW, Mat(1:nbPsiW,1:nbPsiW), W(1:nbPsiW), 
     &     RHS(1:nbPsiW), err)

! INTERPOLATION AUX POINTS DE GAUSS 3D
      call InterpBkVI(VI, W, Vk, err)

      err = OK()
      return
      end subroutine L2ProjectionVect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DG_INIT_COMPUTE_AC_LOSSES(MP, err)
      implicit none 
! ARGUMENT(S)
      type(MultiPhysicsData) , intent(inout)          :: MP
      integer, intent(inout)                          :: err 

      if(MP%EM%isDG) MP%SD%ACLOSS = 0.0d0

      err = OK()
      return
      end subroutine DG_INIT_COMPUTE_AC_LOSSES
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine computeError(MP, DSEND_BUF, DRECV_BUF, SOL, err)
  ! ARGUMENTS
      type(MultiPhysicsData) , intent(inout)          :: MP
      double precision, dimension(:), intent(inout)   :: DSEND_BUF
      double precision, dimension(:), intent(inout)   :: DRECV_BUF 
      double precision, dimension(:), intent(in)      :: SOL 
      integer, intent(inout)                          :: err 

  ! CETTE FONCTION CALCUL LA NORME DES ERREURS COMMISES SUR U, T, F, 
  ! Tau ET d. ELLES SONT TOUTES CALCULEES A PARTIR DE LA NORME L2. PAR 
  ! CONTRE, LA NORME H1 EST DISPONIBLE POUR U ET T SEULEMENT SI ELLE EST 
  ! ACTIVEE.

  ! VARIABLES
      logical                                       :: normU
      logical                                       :: normH1U
      logical                                       :: normH1T
      integer                                       :: i 
      integer                                       :: j 
      integer                                       :: k 
      integer                                       :: n 
      integer                                       :: e 
      integer                                       :: nbElement
      double precision                              :: a 
      double precision                              :: b 
      double precision                              :: c 
      double precision                              :: lambda 
      integer                                       :: rank 
      integer                                       :: nbProc 
      integer                                       :: idum 
      double precision, dimension(3)                :: NormErrU
      double precision                              :: NormErrT 
      double precision                              :: NormErrF
      double precision                              :: NormErrP
      double precision, dimension(6)                :: NormErrTij
      double precision, dimension(6)                :: NormErrSij
      double precision, dimension(6)                :: NormErrd  
      double precision, dimension(3)                :: NormErrH 
      double precision, dimension(6)                :: NormErrTijHat
      double precision, dimension(3)                :: NormErrE 
      double precision                              :: jac
      double precision, dimension(3)                :: USOL
      double precision, dimension(3,3)              :: GradUSOL
      double precision, dimension(3,3)              :: GammaUSOL  
      double precision                              :: DivUSOL
      double precision                              :: TSOL 
      double precision, dimension(3)                :: GradTSOL
      double precision                              :: FSOL 
      double precision                              :: UDivFSOL 
      double precision                              :: UDivTijSOL
      double precision, dimension(6)                :: TijSOL
      double precision, dimension(6)                :: SijSOL 
      double precision, dimension(6)                :: dSOL  
      double precision                              :: PSOL 
      double precision, dimension(3)                :: HSOL
      double precision, dimension(3)                :: CurlHSOL
      double precision, dimension(3)                :: ESOL 
      double precision, dimension(3)                :: CurlESOL
      double precision                              :: h 
      double precision, dimension(:,:), pointer   :: elCoord => NULL()
      double precision                              :: time       
      integer, dimension(:,:), pointer          :: elFaceGraph  =>NULL()
      double precision                              :: ddum
      integer                                       :: elNbEdge
      integer                                       :: nbGeonode
      integer                                       :: elNbVert

      time = 1.0d0
  ! ACQUISITION DES DONNEES
      nbElement = getMeshNbElement(MP%SD%MD, err)
      elNbEdge   = getElNbEdge(MP%SD%ED, err)
      normU   = .true.
      normH1U = .true.
      normH1T = .true.
! ACQUISITION DU RANG DU PROCESSUS ET DU NOMBRE DE PROCESSEUR 
      call MPI_Comm_Rank(MPI_COMM_WORLD, rank, err)
      call MPI_COMM_SIZE(MPI_COMM_WORLD, nbProc, err)
  ! INITIALISATION
      call DZEROS(3, NormErrU)
      call DZEROS(6, normErrTij)
      call DZEROS(6, NormErrSij)
      call DZEROS(6, normErrTijHat)
      call DZEROS(6, normErrd)
      call DZEROS(3, NormErrH)
      call DZEROS(3, NormErrE)
      NormErrT = 0.0d0 
      NormErrF = 0.0d0
      NormErrP = 0.0d0
      do e = 1, nbElement 

  ! ON VA CHERCHER LA NUMEROTATION LOCALE
        call getMeshElNumbr(MP%SD%MD,e,MP%SD%elNumbr, err)
        call getMeshElVertex(MP%SD%MD,e,MP%SD%elVert,err)
        call getMeshElVertInd(MP%SD%MD,e,MP%SD%elVertInd,err)
        call getElCoord(MP%SD%ED,elCoord,err)

  ! EVALUATION DES POINTS DE GAUSS SUR L'ELEMENT COURANT
        call coord2CoordK
     &   ( 
     &   MP%SD%Quad3D, MP%SD%nbQuad3D, MP%SD%elVert, MP%SD%Quad3DK, err
     &   )

  ! LA MATRICE DE TRANSFORMATION DES DERIVEES
        call BkMat(MP%SD%elVert, MP%SD%Bk, jac, err)

  ! POUR L'INTEGRATION NUMERIQUE
        MP%SD%absJac3D = abs(jac)

  ! POUR LE CHAMP DE VITESSE

        if(getVarDOF(MP%SD%ED, 'U1', err)>0 .and. normU)then
          MP%FD%nbPhiU = getNbNI(MP%FD%UNI)

  ! LES COEFFICIENTS 
          i = 1
          j = MP%FD%nbPhiU
          call getElVarCoef
     &     (
     &     MP%SD%ED,'U1',MP%SD%elNumbr,SOL,MP%FD%U(i:j),err
     &     )

          i =   MP%FD%nbPhiU + 1
          j = 2*MP%FD%nbPhiU
          call getElVarCoef
     &     (
     &     MP%SD%ED,'U2',MP%SD%elNumbr,SOL,MP%FD%U(i:j),err
     &     )

          i = 2*MP%FD%nbPhiU + 1
          j = 3*MP%FD%nbPhiU
          call getElVarCoef
     &     (
     &     MP%SD%ED,'U3',MP%SD%elNumbr,SOL,MP%FD%U(i:j),err
     &     )

  ! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(MP%FD%UNI, MP%SD%Bk, err)

  ! INTERPOLATION DE U EN TOUT POINT DE GAUSS
          call VectInterpNI(MP%FD%UNI, MP%FD%U, MP%FD%Uk, err)

  ! INTERPOLATION DE GRADU EN TOUT POINT DE GAUSS
          call VectInterpBkNIGrad(MP%FD%UNI,MP%FD%U,MP%FD%GradUk,err)

! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
        call VectInterpBkNIGamma(MP%FD%UNI, MP%FD%U, MP%FD%GammaUk,err)

          do k = 1, MP%SD%nbQuad3D
            USOL(1) = 1.0d0-MP%SD%Quad3DK(2,k)**4.0d0 !1.0d0-MP%SD%Quad3DK(2,k)**4.0d0 !exp(MP%SD%Quad3DK(2,k)+time)
            USOL(2) = 0.0d0 !1.0d0-MP%SD%Quad3DK(3,k)**4.0d0 !0.0d0
            USOL(3) = 0.0d0!1.0d0-MP%SD%Quad3DK(1,k)**4.0d0
            GradUSOL(1,1) = 0.0d0
            GradUSOL(1,2) = -4.0d0*MP%SD%Quad3DK(2,k)**3.0d0  !0.0d0 ! exp(MP%SD%Quad3DK(2,k)+time)
            GradUSOL(1,3) = 0.0d0
            GradUSOL(2,1) = 0.0d0
            GradUSOL(2,2) = 0.0d0
            GradUSOL(2,3) = 0.0d0!-4.0d0*MP%SD%Quad3DK(3,k)**3.0d0! 0.0d0
            GradUSOL(3,1) = 0.0d0!-4.0d0*MP%SD%Quad3DK(1,k)**3.0d0
            GradUSOL(3,2) = 0.0d0
            GradUSOL(3,3) = 0.0d0
            normErrU(1) = normErrU(1) + 
     &         (MP%FD%Uk(1,k)-
     &         USOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
             normErrU(2) = normErrU(2) + 
     &         (MP%FD%Uk(2,k)-
     &      USOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 
             normErrU(3) = normErrU(3) + 
     &         (MP%FD%Uk(3,k)-
     &      USOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            if(normH1U)then
              NormErrU(1) = NormErrU(1) +
     &                      (
     &                      (MP%FD%GradUk(1,1,k)-
     &                      GradUSOL(1,1))**2.0D0 +
     &                      (MP%FD%GradUk(1,2,k)-
     &                      GradUSOL(1,2))**2.0D0 +
     &                      (MP%FD%GradUk(1,3,k)-
     &                      GradUSOL(1,3))**2.0D0
     &                      )*MP%SD%weight3D(k)*MP%SD%absJac3D 

              NormErrU(2) = NormErrU(2) +
     &                      (
     &                      (MP%FD%GradUk(2,1,k)-
     &                      GradUSOL(2,1))**2.0D0 +
     &                      (MP%FD%GradUk(2,2,k)-
     &                      GradUSOL(2,2))**2.0D0 +
     &                      (MP%FD%GradUk(2,3,k)-
     &                      GradUSOL(2,3))**2.0D0 
     &                      )*MP%SD%weight3D(k)*MP%SD%absJac3D

              NormErrU(3) = NormErrU(3) +
     &                      (
     &                      (MP%FD%GradUk(3,1,k)-
     &                      GradUSOL(3,1))**2.0D0 +
     &                      (MP%FD%GradUk(3,2,k)-
     &                      GradUSOL(3,2))**2.0D0 +
     &                      (MP%FD%GradUk(3,3,k)-
     &                      GradUSOL(3,3))**2.0D0 
     &                      )*MP%SD%weight3D(k)*MP%SD%absJac3D
            endif
          enddo

        endif

! POUR LE CHAMP DE VITESSE U DE DARCY 
        if(getVarDOF(MP%SD%ED,'U',err)>0)then

! L'ORIENTATION DES FACES
          call getElFaceGraph(MP%SD%ED, elFaceGraph,err)
          MP%SD%elFaceSign(1:MP%SD%elNbFace) = 
     & FaceVectSign(MP%SD%ED,MP%SD%elVertInd,elFaceGraph,MP%SD%elNbFace)

! LES COEFFICIENTS 
          i = 1
          j = MP%PM%nbPsiU
          call getElVarCoef
     &        (MP%SD%ED,'U',MP%SD%elNumbr,SOL,MP%PM%U(i:j),err)
         
! TRANSFORMATION DES INTERPOLANTS
          call evalBkVI(MP%PM%UVI, MP%SD%Bk, MP%SD%elFaceSign, err)
          call evalBkVIGrad(MP%PM%UVI, MP%SD%Bk, MP%SD%elFaceSign, err)

          call getBkVI(MP%PM%UVI, MP%PM%BkPsiU, err)
          call getBkVIGrad(MP%PM%UVI, MP%PM%BkGradPsiU, err)

! INTERPOLATION DE h EN TOUT POINT DE Quad
          call InterpBkVI(MP%PM%UVI, MP%PM%U, MP%PM%Uk, err)
         
! INTERPOLATION DE h EN TOUT POINT DE Quad
          call InterpBkVIGrad(MP%PM%UVI, MP%PM%U, MP%PM%GradUk, err)
          
          do k = 1, MP%SD%nbQuad3D
            ddum = exp(-MP%SD%Quad3DK(1,k)-0.5d0*MP%SD%Quad3DK(2,k)-
     &              3.0d0*MP%SD%Quad3DK(3,k))       
            USOL(1) = 1.0d0!3.0d0*ddum
            
            USOL(2) = 1.0d0!1.5d0*ddum

            USOL(3) = 1.0d0!9.0d0*ddum

            DivUSOL = 0.0d0!(-123.0d0/4.0d0)*ddum

            NormErrU(1) = NormErrU(1) + 
     &         (MP%PM%Uk(1,k)-
     &         USOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrU(1) = NormErrU(1) + 
     &         (MP%PM%Uk(2,k)-
     &         USOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrU(1) = NormErrU(1) + 
     &         (MP%PM%Uk(3,k)-
     &         USOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrU(1) = NormErrU(1) +
     &                      (
     &     (MP%PM%GradUk(1,1,k)+MP%PM%GradUk(2,2,k)+MP%PM%GradUk(3,3,k))
     &     - DivUSOL 
     &                      )**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 
          enddo
        endif
  ! POUR LA TEMPERATURE 
        time = 1.0d0
        if(getVarDOF(MP%SD%ED,'T',err)>0)then
          MP%HT%nbPhiT = getNbNI(MP%HT%TNI)
  ! LES COEFFICIENTS 
          call getElVarCoef(MP%SD%ED,'T',MP%SD%elNumbr,SOL,MP%HT%T,err)

  ! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(MP%HT%TNI, MP%SD%Bk, err)

  ! INTERPOLATION DE LA TEMPERATURE
          call InterpNI(MP%HT%TNI, MP%HT%T, MP%HT%Tk, err)

  ! INTERPOLATION DU GRADIENT DE TEMPERATURE
          call InterpBkNIGrad(MP%HT%TNI, MP%HT%T, MP%HT%GradTk, err)

          do k = 1, MP%SD%nbQuad3D
            TSOL = sin(MP%SD%Quad3DK(1,k))* 
     &             sin(MP%SD%Quad3DK(2,k))*
     &             sin(MP%SD%Quad3DK(3,k))*
     &                    sin(CST_PI*time)

            GradTSOL(1) = cos(MP%SD%Quad3DK(1,k))* 
     &                    sin(MP%SD%Quad3DK(2,k))*
     &                    sin(MP%SD%Quad3DK(3,k))*
     &                    sin(CST_PI*time)
            GradTSOL(2) = sin(MP%SD%Quad3DK(1,k))* 
     &                    cos(MP%SD%Quad3DK(2,k))*
     &                    sin(MP%SD%Quad3DK(3,k))*
     &                    sin(CST_PI*time)
            GradTSOL(3) = sin(MP%SD%Quad3DK(1,k))* 
     &                    sin(MP%SD%Quad3DK(2,k))*
     &                    cos(MP%SD%Quad3DK(3,k))*
     &                    sin(CST_PI*time)

            normErrT = normErrT + 
     &              (MP%HT%Tk(k)-TSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D 

            if(normH1T)then
              normErrT = normErrT + 
     &                  (
     &                  (MP%HT%GradTk(1,k)-GradTSOL(1))**2.0d0 + 
     &                  (MP%HT%GradTk(2,k)-GradTSOL(2))**2.0d0 +  
     &                  (MP%HT%GradTk(3,k)-GradTSOL(3))**2.0d0 
     &                  )*MP%SD%weight3D(k)*MP%SD%absJac3D
            endif

          enddo

        endif

! POUR LES EQUATIONS HYPERBOLIQUES 
        if(getVarDOF(MP%SD%ED,'F1',err)>0)then
          MP%TR%nbPhiF = getNbNI(MP%TR%FNI)
  ! LES COEFFICIENTS 
          call getElVarCoef
     &         (
     &          MP%SD%ED,'F1',MP%SD%elNumbr,SOL,MP%TR%F(:,1),err
     &         )

  ! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(MP%TR%FNI, MP%SD%Bk, err)

  ! INTERPOLATION DE LA VARIABLE
          call InterpNI(MP%TR%FNI, MP%TR%F(:,1), MP%TR%Fk(:,1), err)
  
  ! INTERPOLATION DU GRADIENT 
          call InterpBkNIGrad
     &         (
     &          MP%TR%FNI, MP%TR%F(:,1), MP%TR%GradFk(:,:,1), err
     &         )
  ! ON DEMANDE LA VITESSE DE L'UTILISATEUR
!           call UserDefVar
!      &        (
!      &        'U1', MP%SD%nbQuad3D, MP%SD%Quad3DK, time, MP%FD%Uk(1,:)
!      &        )
     
!           call UserDefVar
!      &        (
!      &        'U2', MP%SD%nbQuad3D, MP%SD%Quad3DK, time, MP%FD%Uk(2,:)
!      &        )
     
!           call UserDefVar
!      &        (
!      &        'U3', MP%SD%nbQuad3D, MP%SD%Quad3DK, time, MP%FD%Uk(3,:)
!      &        )

          do k = 1, MP%SD%nbQuad3D
            FSOL = exp(MP%SD%Quad3DK(1,k) - 
     &              0.5d0*MP%SD%Quad3DK(2,k) -
     &              0.5d0*MP%SD%Quad3DK(3,k))
!             FSOL = exp(MP%SD%Quad3DK(1,k) + 
!      &              MP%SD%Quad3DK(2,k) +
!      &              MP%SD%Quad3DK(3,k))

            UDivFSOL = 0.0d0

!             (
!      &                  3.0d0*MP%SD%Quad3DK(1,k)**2.0d0 + 
!      &                  3.0d0*MP%SD%Quad3DK(2,k)**2.0d0 + 
!      &                  3.0d0*MP%SD%Quad3DK(3,k)**2.0d0 + 3.0d0
!      &                 )*exp(MP%SD%Quad3DK(1,k) + 
!      &              MP%SD%Quad3DK(2,k) +
!      &              MP%SD%Quad3DK(3,k) + 1.0d0)

!             UDivFSOL = (
!      &                  3.0d0*MP%SD%Quad3DK(1,k)**2.0d0 + 
!      &                  3.0d0*MP%SD%Quad3DK(2,k)**2.0d0 + 
!      &                  3.0d0*MP%SD%Quad3DK(3,k)**2.0d0
!      &                 )*exp(MP%SD%Quad3DK(1,k) + 
!      &              MP%SD%Quad3DK(2,k) +
!      &              MP%SD%Quad3DK(3,k))

            normErrF = normErrF + 
     &              (MP%TR%Fk(k,1)-FSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D 

            normErrF = normErrF + 
     &              (
     &               (MP%FD%Uk(1,k)*MP%TR%GradFk(1,k,1) + 
     &                MP%FD%Uk(2,k)*MP%TR%GradFk(2,k,1) +
     &                MP%FD%Uk(3,k)*MP%TR%GradFk(3,k,1)  
     &               ) - UdivFSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D*
     &              0.25d0!(1.0d0/6.0d0) 

          enddo

        endif

! POUR LA VISCOELASTICITE
        if(getVarDOF(MP%SD%ED, 'T11', err)>0)then
          MP%FD%nbPhiTij = getNbNI(MP%FD%TijNI)

! LES COEFFICIENTS 
          i = 1
          j = MP%FD%nbPhiTij
          call getElVarCoef(
     &                     MP%SD%ED, 'T11', MP%SD%elNumbr, SOL,
     &                     MP%FD%Tij(1,1,i:j), err
     &                    )
         
          call getElVarCoef(
     &                     MP%SD%ED, 'T12',  MP%SD%elNumbr, SOL,
     &                     MP%FD%Tij(1,2,i:j),err
     &                    )
         
          call getElVarCoef(
     &                     MP%SD%ED, 'T13', MP%SD%elNumbr, SOL,
     &                     MP%FD%Tij(1,3,i:j),err
     &                    )

          call getElVarCoef(
     &                     MP%SD%ED, 'T22', MP%SD%elNumbr, SOL, 
     &                     MP%FD%Tij(2,2,i:j),err
     &                    )

          call getElVarCoef(
     &                     MP%SD%ED, 'T23', MP%SD%elNumbr, SOL, 
     &                     MP%FD%Tij(2,3,i:j),err
     &                    )

          call getElVarCoef(
     &                     MP%SD%ED, 'T33', MP%SD%elNumbr, SOL,
     &                     MP%FD%Tij(3,3,i:j),err
     &                    )

! INTERPOLATION DE Tij EN TOUT POINT DE GAUSS
          call TensInterpNI(MP%FD%TijNI, MP%FD%Tij, MP%FD%Tijk, err)
          call getNI(MP%FD%TijNI, MP%FD%PhiTij, err)

! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(MP%FD%TijNI, MP%SD%Bk, err)

          if(MP%FD%isConfLog)then

! LES COEFFICIENTS 
          i = 1
          j = MP%FD%nbPhiTij
          call getElVarCoef(
     &                     MP%SD%ED, 'S11', MP%SD%elNumbr, SOL,
     &                     MP%FD%Sij(1,1,i:j), err
     &                    )
         
          call getElVarCoef(
     &                     MP%SD%ED, 'S12',  MP%SD%elNumbr, SOL,
     &                     MP%FD%Sij(1,2,i:j),err
     &                    )
         
          call getElVarCoef(
     &                     MP%SD%ED, 'S13', MP%SD%elNumbr, SOL,
     &                     MP%FD%Sij(1,3,i:j),err
     &                    )

          call getElVarCoef(
     &                     MP%SD%ED, 'S22', MP%SD%elNumbr, SOL, 
     &                     MP%FD%Sij(2,2,i:j),err
     &                    )

          call getElVarCoef(
     &                     MP%SD%ED, 'S23', MP%SD%elNumbr, SOL, 
     &                     MP%FD%Sij(2,3,i:j),err
     &                    )

          call getElVarCoef(
     &                     MP%SD%ED, 'S33', MP%SD%elNumbr, SOL,
     &                     MP%FD%Sij(3,3,i:j),err
     &                    )

! INTERPOLATION DE Sij EN TOUT POINT DE GAUSS
          call TensInterpNI(MP%FD%TijNI, MP%FD%Sij, MP%FD%Sijk, err)

! INTERPOLATION DU GRADIENT DE Sij EN TOUT POINT DE GAUSS
          call TensInterpBkNIGrad
     &         (
     &          MP%FD%TijNI, MP%FD%Sij, MP%FD%GradSijk, err
     &         )

          endif 

! INTERPOLATION DU GRADIENT DE Tij EN TOUT POINT DE GAUSS
          call TensInterpBkNIGrad
     &         (
     &          MP%FD%TijNI, MP%FD%Tij, MP%FD%GradTijk, err
     &         )


! PROJECTION DU TENSEUR DU TAUX DE DEFORMATION
          do i = 1, elNbVert
! POUR COMPOSANTE (1,1)
            idum = MP%SD%elVertInd(i)
            MP%FD%d(1,1,i) = MP%FD%dStar(idum)
! POUR COMPOSANTE (1,2)
            idum = nbGeonode + MP%SD%elVertInd(i)
            MP%FD%d(1,2,i) = MP%FD%dStar(idum)
            MP%FD%d(2,1,i) = MP%FD%d(1,2,i)
! POUR COMPOSANTE (1,3) 
            idum = 2*nbGeonode + MP%SD%elVertInd(i)
            MP%FD%d(1,3,i) = MP%FD%dStar(idum)
            MP%FD%d(3,1,i) = MP%FD%d(1,3,i)
! POUR COMPOSANTE (2,2) 
            idum = 3*nbGeonode + MP%SD%elVertInd(i)
            MP%FD%d(2,2,i) = MP%FD%dStar(idum)
! POUR COMPOSANTE (2,3) 
            idum = 4*nbGeoNode + MP%SD%elVertInd(i)
            MP%FD%d(2,3,i) = MP%FD%dStar(idum)
            MP%FD%d(3,2,i) = MP%FD%d(2,3,i)
! POUR COMPOSANTE (3,3) 
            idum = 5*nbGeoNode + MP%SD%elVertInd(i)
            MP%FD%d(3,3,i) = MP%FD%dStar(idum)
          enddo 
! INTERPOLATION DE TijHat EN TOUT POINT DE GAUSS
          call TensInterpNI(MP%SD%P1NI, MP%FD%d, MP%FD%dk, err)

! TijHat
          do i = 1, elNbVert
! POUR T11Hat 
            idum = MP%SD%elVertInd(i)
            MP%FD%TijHat(1,1,i) = MP%FD%TijStar(idum)
! POUR T12Hat
            idum = nbGeonode + MP%SD%elVertInd(i)
            MP%FD%TijHat(1,2,i) = MP%FD%TijStar(idum)
            MP%FD%TijHat(2,1,i) = MP%FD%TijHat(1,2,i)
! POUR T13Hat 
            idum = 2*nbGeonode + MP%SD%elVertInd(i)
            MP%FD%TijHat(1,3,i) = MP%FD%TijStar(idum)
            MP%FD%TijHat(3,1,i) = MP%FD%TijHat(1,3,i)
! POUR T22Hat 
            idum = 3*nbGeonode + MP%SD%elVertInd(i)
            MP%FD%TijHat(2,2,i) = MP%FD%TijStar(idum)
! POUR T23Hat 
            idum = 4*nbGeoNode + MP%SD%elVertInd(i)
            MP%FD%TijHat(2,3,i) = MP%FD%TijStar(idum)
            MP%FD%TijHat(3,2,i) = MP%FD%TijHat(2,3,i)
! POUR T33Hat 
            idum = 5*nbGeoNode + MP%SD%elVertInd(i)
            MP%FD%TijHat(3,3,i) = MP%FD%TijStar(idum)
          enddo 

! INTERPOLATION DE TijHat EN TOUT POINT DE GAUSS
          call TensInterpNI(MP%SD%P1NI,MP%FD%TijHat,MP%FD%TijHatk,err)


          do k = 1, MP%SD%nbQuad3D
            lambda = 1.0d0!0.75d0!
            TijSOL(1) = 2.0d0*lambda*16.0d0*MP%SD%Quad3DK(2,k)**6.0d0 
            TijSOL(2) = -4.0d0*MP%SD%Quad3DK(2,k)**3.0d0 
            TijSOL(3) = 0.0d0
            TijSOL(4) = 0.0d0
            TijSOL(5) = 0.0d0
            TijSOL(6) = 0.0d0
            dSOL(1) = 0.0D0
            dSOL(2) = -4.0d0*MP%SD%Quad3DK(2,k)**3.0d0/2.0d0
            dSOL(3) = 0.0D0
            dSOL(4) = 0.0d0 
            dSOL(5) = 0.0d0 
            dSOL(6) = 0.0d0
            if(MP%SD%Quad3DK(2,k)==0.0d0)then
              call DZEROS(6, SijSOL)
            else
              a = 1.0d0+16.0d0*MP%SD%Quad3DK(2,k)**6.0d0*lambda**2.0d0
              b = sqrt(MP%SD%Quad3DK(2,k)**6.0d0*lambda**2.0d0*a)
              c = 4.0d0*MP%SD%Quad3DK(2,k)**6.0d0*lambda**2.0d0
              SijSOL(1) = ( (-c+b)*log(a-4.0d0*b) + 
     &              (c+b)*log(a+4.0d0*b) )/(2.0d0*b)
              SijSOL(2) = MP%SD%Quad3DK(2,k)**3.0d0* 
     &             lambda*( log(a-4.0d0*b) - log(a+4.0d0*b) )/(2.0d0*b)
              SijSOL(3) = 0.0d0
              SijSOL(4) = ( (c+b)*log(a-4.0d0*b) + 
     &              (-c+b)*log(a+4.0d0*b) )/(2.0d0*b)
              SijSOL(5) = 0.0d0
              SijSOL(6) = 0.0d0
            endif 


            normErrTij(1) = normErrTij(1) + 
     &         (MP%FD%Tijk(1,1,k)-
     &         TijSOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTij(2) = normErrTij(2) + 
     &         (MP%FD%Tijk(1,2,k)-
     &         TijSOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTij(3) = normErrTij(3) + 
     &         (MP%FD%Tijk(1,3,k)-
     &         TijSOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTij(4) = normErrTij(4) + 
     &         (MP%FD%Tijk(2,2,k)-
     &         TijSOL(4))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTij(5) = normErrTij(5) + 
     &         (MP%FD%Tijk(2,3,k)-
     &         TijSOL(5))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTij(6) = normErrTij(6) + 
     &         (MP%FD%Tijk(3,3,k)-
     &         TijSOL(6))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            if(MP%FD%isConfLog)then

              normErrSij(1) = normErrSij(1) + 
     &         (MP%FD%Sijk(1,1,k)-
     &         SijSOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
              normErrSij(2) = normErrSij(2) + 
     &         (MP%FD%Sijk(1,2,k)-
     &         SijSOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
              normErrSij(3) = normErrSij(3) + 
     &         (MP%FD%Sijk(1,3,k)-
     &         SijSOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
              normErrSij(4) = normErrSij(4) + 
     &         (MP%FD%Sijk(2,2,k)-
     &         SijSOL(4))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
              normErrSij(5) = normErrSij(5) + 
     &         (MP%FD%Sijk(2,3,k)-
     &         SijSOL(5))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
              normErrSij(6) = normErrSij(6) + 
     &         (MP%FD%Sijk(3,3,k)-
     &         SijSOL(6))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            endif 

! POUR DG
            h = 0.05d0!1.0d0/6.0d0!0.1d0
            UDivTijSOL = 0.0d0
            normErrTij(1) = normErrTij(1)+
     &              (
     &               (MP%FD%Uk(1,k)*MP%FD%GradTijk(1,1,1,k) + 
     &                MP%FD%Uk(2,k)*MP%FD%GradTijk(1,1,2,k) +
     &                MP%FD%Uk(3,k)*MP%FD%GradTijk(1,1,3,k)  
     &               ) - UdivTijSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D*h 
            UDivTijSOL = 0.0d0
            normErrTij(2) = normErrTij(2)+
     &              (
     &               (MP%FD%Uk(1,k)*MP%FD%GradTijk(1,2,1,k) + 
     &                MP%FD%Uk(2,k)*MP%FD%GradTijk(1,2,2,k) +
     &                MP%FD%Uk(3,k)*MP%FD%GradTijk(1,2,3,k)  
     &               ) - UdivTijSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D*h
            UDivTijSOL = 0.0d0
             normErrTij(3) = normErrTij(3)+
     &              (
     &               (MP%FD%Uk(1,k)*MP%FD%GradTijk(1,3,1,k) + 
     &                MP%FD%Uk(2,k)*MP%FD%GradTijk(1,3,2,k) +
     &                MP%FD%Uk(3,k)*MP%FD%GradTijk(1,3,3,k)  
     &               ) - UdivTijSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D*h
            UDivTijSOL = 0.0d0
            normErrTij(4) = normErrTij(4)+
     &              (
     &               (MP%FD%Uk(1,k)*MP%FD%GradTijk(2,2,1,k) + 
     &                MP%FD%Uk(2,k)*MP%FD%GradTijk(2,2,2,k) +
     &                MP%FD%Uk(3,k)*MP%FD%GradTijk(2,2,3,k)  
     &               ) - UdivTijSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D*h
            UDivTijSOL = 0.0d0
            normErrTij(5) = normErrTij(5)+
     &              (
     &               (MP%FD%Uk(1,k)*MP%FD%GradTijk(2,3,1,k) + 
     &                MP%FD%Uk(2,k)*MP%FD%GradTijk(2,3,2,k) +
     &                MP%FD%Uk(3,k)*MP%FD%GradTijk(2,3,3,k)  
     &               ) - UdivTijSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D*h
            UDivTijSOL = 0.0d0
            normErrTij(6) = normErrTij(6)+
     &              (
     &               (MP%FD%Uk(1,k)*MP%FD%GradTijk(3,3,1,k) + 
     &                MP%FD%Uk(2,k)*MP%FD%GradTijk(3,3,2,k) +
     &                MP%FD%Uk(3,k)*MP%FD%GradTijk(3,3,3,k)  
     &               ) - UdivTijSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D*h


            normErrd(1) = normErrd(1) + 
     &         (MP%FD%dk(1,1,k)-
     &         dSOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrd(2) = normErrd(2) + 
     &         (MP%FD%dk(1,2,k)-
     &         dSOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrd(3) = normErrd(3) + 
     &         (MP%FD%dk(1,3,k)-
     &         dSOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrd(4) = normErrd(4) + 
     &         (MP%FD%dk(2,2,k)-
     &         dSOL(4))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrd(5) = normErrd(5) + 
     &         (MP%FD%dk(2,3,k)-
     &         dSOL(5))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrd(6) = normErrd(6) + 
     &         (MP%FD%dk(3,3,k)-
     &         dSOL(6))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D


            normErrTijHat(1) = normErrTijHat(1) + 
     &         (MP%FD%TijHatk(1,1,k)-
     &         TijSOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTijHat(2) = normErrTijHat(2) + 
     &         (MP%FD%TijHatk(1,2,k)-
     &         TijSOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTijHat(3) = normErrTijHat(3) + 
     &         (MP%FD%TijHatk(1,3,k)-
     &         TijSOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTijHat(4) = normErrTijHat(4) + 
     &         (MP%FD%TijHatk(2,2,k)-
     &         TijSOL(4))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTijHat(5) = normErrTijHat(5) + 
     &         (MP%FD%TijHatk(2,3,k)-
     &         TijSOL(5))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrTijHat(6) = normErrTijHat(6) + 
     &         (MP%FD%TijHatk(3,3,k)-
     &         TijSOL(6))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
          enddo

        endif

  ! POUR LA PRESSION 
        if(getVarDOF(MP%SD%ED,'P',err)>0 .and. 
     &                              getVarDOF(MP%SD%ED, 'U1',err)>0)then
          MP%FD%nbPhiP = getNbNI(MP%FD%PNI)
  ! LES COEFFICIENTS 
          call getElVarCoef(MP%SD%ED,'P',MP%SD%elNumbr,SOL,MP%FD%P,err)

  ! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(MP%FD%PNI, MP%SD%Bk, err)

  ! INTERPOLATION 
          call InterpNI(MP%FD%PNI, MP%FD%P, MP%FD%GradPk(:,1), err)

          do k = 1, MP%SD%nbQuad3D
            PSOL = MP%SD%Quad3DK(1,k)**2.0d0!MP%SD%Quad3DK(1,k)**2.0d0!MP%SD%Quad3DK(1,k)**2.0d0

            normErrP = normErrP + 
     &              (MP%FD%GradPk(k,1)-PSOL)**2.0d0*
     &              MP%SD%weight3D(k)*MP%SD%absJac3D 


          enddo

        endif
! POUR LA PRESSION DE DARCY
        if(getVarDOF(MP%SD%ED, 'P', err)>0 .and. 
     &                              getVarDOF(MP%SD%ED, 'U',err)>0)then
          MP%PM%nbPhiP = getNbNI(MP%PM%PNI)

  ! LES COEFFICIENTS 
          call getElVarCoef
     &     (
     &     MP%SD%ED,'P',MP%SD%elNumbr,SOL,MP%PM%P,err
     &     )
! INTERPOLATION DE LA VARIABLE
          call InterpNI(MP%PM%PNI, MP%PM%P, MP%PM%Uk(1,:), err)
          do k = 1, MP%SD%nbQuad3D
       PSOL = -MP%SD%Quad3DK(1,k)-MP%SD%Quad3DK(2,k)-MP%SD%Quad3DK(3,k)

!          exp(-MP%SD%Quad3DK(1,k)-0.5d0*MP%SD%Quad3DK(2,k)-
!      &             3.0d0*MP%SD%Quad3DK(3,k))

!          MP%SD%Quad3DK(1,k)*MP%SD%Quad3DK(2,k)*MP%SD%Quad3DK(3,k)  
!      &    + MP%SD%Quad3DK(1,k)**3.0d0+MP%SD%Quad3DK(2,k)**3.0d0+
!      &    MP%SD%Quad3DK(3,k)**3.0d0

!             exp(-MP%SD%Quad3DK(1,k)-MP%SD%Quad3DK(2,k)-
!      &             MP%SD%Quad3DK(3,k)) !MP%SD%Quad3DK(1,k)**2.0d0+MP%SD%Quad3DK(2,k)**2.0d0+
!      &             MP%SD%Quad3DK(3,k)**2.0d0
            normErrP = normErrP + 
     &         (MP%PM%Uk(1,k)-
     &         PSOL)**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
          enddo

        endif

        time = 0.1d0
!                       LE CHAMP MAGNETIQUE (VECTORIEL)
        if(getVarDOF(MP%SD%ED, 'H', err) > 0)then  
! L'ORIENTATION DES ARRETES
          MP%SD%elEdgeSign(1:elNbEdge) = 
     &                            EdgeVectSign(MP%SD%ED,MP%SD%elVertInd)
         
! LES COEFFICIENTS 
          call getElVarCoef(MP%SD%ED,'H',MP%SD%elNumbr,SOL,MP%EM%H,err)
         
! TRANSFORMATION DES INTERPOLANTS
          call evalBkVI(MP%EM%HVI, MP%SD%Bk, MP%SD%elEdgeSign, err)
          call evalBkVIGrad(MP%EM%HVI, MP%SD%Bk, MP%SD%elEdgeSign, err)
          call evalBkVICurl(MP%EM%HVI, MP%SD%Bk, MP%SD%elEdgeSign, err)

! INTERPOLATION DE h EN TOUT POINT DE Quad
          call InterpBkVI(MP%EM%HVI, MP%EM%H, MP%EM%Hk, err)
         
! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
          call InterpBkVICurl(MP%EM%HVI,MP%EM%H,MP%EM%CurlHk,err)
          
          do k = 1, MP%SD%nbQuad3D

            HSOL(1) = (MP%SD%Quad3DK(2,k)**2.0d0+
     &   MP%SD%Quad3DK(3,k)**2.0d0)*exp(-time)

            HSOL(2) = (MP%SD%Quad3DK(1,k)**2.0d0+
     &   MP%SD%Quad3DK(3,k)**2.0d0)*exp(-time)

            HSOL(3) = (MP%SD%Quad3DK(1,k)**2.0d0+
     &   MP%SD%Quad3DK(2,k)**2.0d0)*exp(-time)

            CurlHSOL(1) = 2.0d0*(MP%SD%Quad3DK(2,k)-
     &     MP%SD%Quad3DK(3,k))*exp(-time)

            CurlHSOL(2) = 2.0d0*(MP%SD%Quad3DK(3,k)-
     &     MP%SD%Quad3DK(1,k))*exp(-time)

            CurlHSOL(3) = 2.0d0*(MP%SD%Quad3DK(1,k)-
     &     MP%SD%Quad3DK(2,k))*exp(-time)


            NormErrH(1) = NormErrH(1) + 
     &         (MP%EM%Hk(1,k)-
     &         HSOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrH(1) = NormErrH(1) + 
     &         (MP%EM%Hk(2,k)-
     &         HSOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrH(1) = NormErrH(1) + 
     &         (MP%EM%Hk(3,k)-
     &         HSOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrH(1) = NormErrH(1) +
     &                      (
     &     (MP%EM%CurlHk(1,k)) - CurlHSOL(1) 
     &                      )**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 

            NormErrH(1) = NormErrH(1) +
     &                      (
     &     (MP%EM%CurlHk(2,k)) - CurlHSOL(2)
     &                      )**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 

            NormErrH(1) = NormErrH(1) +
     &                      (
     &     (MP%EM%CurlHk(3,k)) - CurlHSOL(3)
     &                      )**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 
          enddo
        
        endif
!                       LE CHAMP MAGNETIQUE (VECTORIEL)
        if(getVarDOF(MP%SD%ED, 'E', err) > 0)then  
! L'ORIENTATION DES ARRETES
          MP%SD%elEdgeSign(1:elNbEdge) = 
     &                            EdgeVectSign(MP%SD%ED,MP%SD%elVertInd)
         
! LES COEFFICIENTS 
          call getElVarCoef(MP%SD%ED,'E',MP%SD%elNumbr,SOL,MP%EM%E,err)
         
! TRANSFORMATION DES INTERPOLANTS
          call evalBkVI(MP%EM%EVI, MP%SD%Bk, MP%SD%elEdgeSign, err)
          call evalBkVIGrad(MP%EM%EVI, MP%SD%Bk, MP%SD%elEdgeSign, err)
          call evalBkVICurl(MP%EM%EVI, MP%SD%Bk, MP%SD%elEdgeSign, err)

! INTERPOLATION DE h EN TOUT POINT DE Quad
          call InterpBkVI(MP%EM%EVI, MP%EM%E, MP%EM%Ek, err)
         
! INTERPOLATION DE CURLH EN TOUT POINT DE Quad
          call InterpBkVICurl(MP%EM%EVI,MP%EM%E,MP%EM%CurlHk,err)
          
          do k = 1, MP%SD%nbQuad3D
            ESOL(1) = 2.0d0*(MP%SD%Quad3DK(2,k)-
     &     MP%SD%Quad3DK(3,k))*exp(-time)
            
            ESOL(2) = 2.0d0*(MP%SD%Quad3DK(3,k)-
     &     MP%SD%Quad3DK(1,k))*exp(-time)


            ESOL(3) = 2.0d0*(MP%SD%Quad3DK(1,k)-
     &     MP%SD%Quad3DK(2,k))*exp(-time)


            CurlESOL(1) = -4.0d0*exp(-time)


            CurlESOL(2) = -4.0d0*exp(-time)


            CurlESOL(3) = -4.0d0*exp(-time)


            NormErrE(1) = NormErrE(1) + 
     &         (MP%EM%Ek(1,k)-
     &         ESOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrE(1) = NormErrE(1) + 
     &         (MP%EM%Ek(2,k)-
     &         ESOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrE(1) = NormErrE(1) + 
     &         (MP%EM%Ek(3,k)-
     &         ESOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

            NormErrE(1) = NormErrE(1) +
     &                      (
     &     (MP%EM%CurlHk(1,k)) - CurlESOL(1) 
     &                      )**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 

            NormErrE(1) = NormErrE(1) +
     &                      (
     &     (MP%EM%CurlHk(2,k)) - CurlESOL(2)
     &                      )**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 

            NormErrE(1) = NormErrE(1) +
     &                      (
     &     (MP%EM%CurlHk(3,k)) - CurlESOL(3)
     &                      )**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 
          enddo
        
        endif

  ! POUR LE CHAMP MAGNETIQUE
        time = 0.1d0
        if(getVarDOF(MP%SD%ED, 'H1', err)>0)then
          MP%EM%nbPhiH = getNbNI(MP%EM%HNI)

  ! LES COEFFICIENTS 
          i = 1
          j = MP%EM%nbPhiH
          call getElVarCoef
     &     (
     &     MP%SD%ED,'H1',MP%SD%elNumbr,SOL,MP%EM%H(i:j),err
     &     )

          i =   MP%EM%nbPhiH + 1
          j = 2*MP%EM%nbPhiH
          call getElVarCoef
     &     (
     &     MP%SD%ED,'H2',MP%SD%elNumbr,SOL,MP%EM%H(i:j),err
     &     )

          i = 2*MP%EM%nbPhiH + 1
          j = 3*MP%EM%nbPhiH
          call getElVarCoef
     &     (
     &     MP%SD%ED,'H3',MP%SD%elNumbr,SOL,MP%EM%H(i:j),err
     &     )

  ! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(MP%EM%HNI, MP%SD%Bk, err)

  ! INTERPOLATION DE H EN TOUT POINT DE GAUSS
          call VectInterpNI(MP%EM%HNI, MP%EM%H, MP%EM%Hk, err)


          do k = 1, MP%SD%nbQuad3D
            a = CST_PI*MP%SD%Quad3DK(1,k)*MP%SD%Quad3DK(2,k)*
     &          MP%SD%Quad3DK(3,k)
          HSOL(1)=sin(3.0d0*CST_PI*(MP%SD%Quad3DK(2,k)+
     &       MP%SD%Quad3DK(3,k)))*exp(-time)!sin(3.0d0*a)*exp(-time)
          HSOL(2)=cos(2.0d0*CST_PI*(MP%SD%Quad3DK(1,k)+
     &       MP%SD%Quad3DK(3,k)))*exp(-time)!cos(2.0d0*a)*exp(-time)
            HSOL(3) = sin(CST_PI*(MP%SD%Quad3DK(1,k)+
     &       MP%SD%Quad3DK(2,k)))*exp(-time)!sin(2.0d0*a)*exp(-time)

            normErrH(1) = normErrH(1) + 
     &         (MP%EM%Hk(1,k)-
     &         HSOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrH(2) = normErrH(2) + 
     &         (MP%EM%Hk(2,k)-
     &         HSOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 
            normErrH(3) = normErrH(3) + 
     &         (MP%EM%Hk(3,k)-
     &      HSOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

          enddo

        endif

  ! POUR LE CHAMP ELECTRIQUE
        if(getVarDOF(MP%SD%ED, 'E1', err)>0)then
          MP%EM%nbPhiE = getNbNI(MP%EM%ENI)

  ! LES COEFFICIENTS 
          i = 1
          j = MP%EM%nbPhiE
          call getElVarCoef
     &     (
     &     MP%SD%ED,'E1',MP%SD%elNumbr,SOL,MP%EM%E(i:j),err
     &     )

          i =   MP%EM%nbPhiE + 1
          j = 2*MP%EM%nbPhiE
          call getElVarCoef
     &     (
     &     MP%SD%ED,'E2',MP%SD%elNumbr,SOL,MP%EM%E(i:j),err
     &     )

          i = 2*MP%EM%nbPhiE + 1
          j = 3*MP%EM%nbPhiE
          call getElVarCoef
     &     (
     &     MP%SD%ED,'E3',MP%SD%elNumbr,SOL,MP%EM%E(i:j),err
     &     )

  ! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(MP%EM%ENI, MP%SD%Bk, err)

  ! INTERPOLATION DE B EN TOUT POINT DE GAUSS
          call VectInterpNI(MP%EM%ENI, MP%EM%E, MP%EM%Ek, err)


          do k = 1, MP%SD%nbQuad3D
            a = CST_PI*MP%SD%Quad3DK(1,k)*MP%SD%Quad3DK(2,k)*
     &          MP%SD%Quad3DK(3,k)
            ESOL(1) = CST_PI*cos(CST_PI*(MP%SD%Quad3DK(1,k)+
     &           MP%SD%Quad3DK(2,k)))*exp(-time)+
     &           2.0d0*CST_PI*sin(2.0d0*CST_PI*(MP%SD%Quad3DK(1,k)+
     &           MP%SD%Quad3DK(3,k)))*exp(-time)!2.0d0*CST_PI*MP%SD%Quad3DK(1,k)*(
!      &  MP%SD%Quad3DK(3,k)*cos(2.0d0*a)+
!      &  MP%SD%Quad3DK(2,k)*sin(2.0d0*a) )*exp(-time)
            ESOL(2) = 3.0d0*CST_PI*cos(3.0d0*CST_PI*
     &      (MP%SD%Quad3DK(2,k)+MP%SD%Quad3DK(3,k)))*exp(-time)-
     &      CST_PI*cos(CST_PI*(MP%SD%Quad3DK(1,k)+
     &       MP%SD%Quad3DK(2,k)))*exp(-time)!CST_PI*MP%SD%Quad3DK(2,k)*(
!      &  3.0d0*MP%SD%Quad3DK(1,k)*cos(3.0d0*a)-
!      &  2.0d0*MP%SD%Quad3DK(3,k)*cos(2.0d0*a) )*exp(-time)
        ESOL(3)=-2.0d0*CST_PI*sin(2.0d0*CST_PI*
     &      (MP%SD%Quad3DK(1,k)+MP%SD%Quad3DK(3,k)))*exp(-time)-
     &     3.0d0*CST_PI*cos(3.0d0*CST_PI*(MP%SD%Quad3DK(2,k)+
     &     MP%SD%Quad3DK(3,k)))*exp(-time) !CST_PI*MP%SD%Quad3DK(3,k)*(
!      &  -2.0d0*MP%SD%Quad3DK(2,k)*sin(2.0d0*a)-
!      &  3.0d0*MP%SD%Quad3DK(1,k)*cos(3.0d0*a) )*exp(-time)

            normErrE(1) = normErrE(1) + 
     &         (MP%EM%Ek(1,k)-
     &         ESOL(1))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D
            normErrE(2) = normErrE(2) + 
     &         (MP%EM%Ek(2,k)-
     &         ESOL(2))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D 
            normErrE(3) = normErrE(3) + 
     &         (MP%EM%Ek(3,k)-
     &      ESOL(3))**2.0d0*MP%SD%weight3D(k)*MP%SD%absJac3D

          enddo

        endif
      enddo

! NORME 

! F1
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      DSEND_BUF(rank+1) = normErrF
      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrF = 0.0d0 
      do i = 1, idum 
        normErrF = normErrF+ DRECV_BUF(i)
      enddo 
      normErrF = sqrt(normErrF)
      
! CHAMP DE VITESSE 
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      if(getVarDOF(MP%SD%ED, 'U1', err)>0)then
        DSEND_BUF(rank+1) = normErrU(1) + normErrU(2) + normErrU(3)
      elseif(getVarDOF(MP%SD%ED, 'U', err)>0)then
        DSEND_BUF(rank+1) = normErrU(1) 
      endif

      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrU(1) = 0.0d0 
      do i = 1, idum 
        normErrU(1) = normErrU(1) + DRECV_BUF(i)
      enddo 
      normErrU(1) = sqrt(normErrU(1))

! PRESSION
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      DSEND_BUF(rank+1) = normErrP
      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrP = 0.0d0 
      do i = 1, idum 
        normErrP = normErrP+ DRECV_BUF(i)
      enddo 
      normErrP = sqrt(normErrP)

! VISCOELASTICITE 
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF)
      DSEND_BUF(rank+1) = normErrTij(1)+normErrTij(2)+normErrTij(3)+
     &                    normErrTij(4)+normErrTij(5)+normErrTij(6)
      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrTij(1) = 0.0d0
      do i = 1, idum 
        normErrTij(1) = normErrTij(1) + DRECV_BUF(i)
      enddo 
      normErrTij(1) = sqrt(normErrTij(1))
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF)
      DSEND_BUF(rank+1) = normErrSij(1)+normErrSij(2)+normErrSij(3)+
     &                    normErrSij(4)+normErrSij(5)+normErrSij(6)
      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrSij(1) = 0.0d0
      do i = 1, idum 
        normErrSij(1) = normErrSij(1) + DRECV_BUF(i)
      enddo 
      normErrSij(1) = sqrt(normErrSij(1))

      DSEND_BUF(rank+1) = normErrd(1)+normErrd(2)+normErrd(3)+
     &                    normErrd(4)+normErrd(5)+normErrd(6)
      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrd(1) = 0.0d0
      do i = 1, idum 
        normErrd(1) = normErrd(1) + DRECV_BUF(i)
      enddo 
      normErrd(1) = sqrt(normErrd(1)) 

      DSEND_BUF(rank+1) = normErrTijHat(1)+normErrTijHat(2)+
     &                    normErrTijHat(3)+normErrTijHat(4)+
     &                    normErrTijHat(5)+normErrTijHat(6)
      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrTijHat(1) = 0.0d0
      do i = 1, idum 
        normErrTijHat(1) = normErrTijHat(1) + DRECV_BUF(i)
      enddo 
      normErrTijHat(1) = sqrt(normErrTijHat(1)) 

! LE CHAMP MAGNETIQUE
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      if(getVarDOF(MP%SD%ED, 'H', err)>0)then
        DSEND_BUF(rank+1) = normErrH(1) 
      endif

      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrH(1) = 0.0d0 
      do i = 1, idum 
        normErrH(1) = normErrH(1) + DRECV_BUF(i)
      enddo 
      normErrH(1) = sqrt(normErrH(1))

! LE CHAMP MAGNETIQUE
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      if(getVarDOF(MP%SD%ED, 'E', err)>0)then
        DSEND_BUF(rank+1) = normErrE(1) 
      endif

      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrE(1) = 0.0d0 
      do i = 1, idum 
        normErrE(1) = normErrE(1) + DRECV_BUF(i)
      enddo 
      normErrE(1) = sqrt(normErrE(1))

! LE CHAMP MAGNETIQUE
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      if(getVarDOF(MP%SD%ED, 'H1', err)>0)then
        DSEND_BUF(rank+1) = normErrH(1)+normErrH(2)+
     &                      normErrH(3)

        call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
        normErrH(1) = 0.0d0 
        do i = 1, idum 
          normErrH(1) = normErrH(1) + DRECV_BUF(i)
        enddo 
        normErrH(1) = sqrt(normErrH(1))
      endif

! LE CHAMP ELECTRIQUE
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      if(getVarDOF(MP%SD%ED, 'E1', err)>0)then
        DSEND_BUF(rank+1) = normErrE(1)+normErrE(2)+
     &                      normErrE(3)

        call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
        normErrE(1) = 0.0d0 
        do i = 1, idum 
          normErrE(1) = normErrE(1) + DRECV_BUF(i)
        enddo 
        normErrE(1) = sqrt(normErrE(1))
      endif

! TEMPERATURE
      idum = nbProc+1
      call DZEROS(idum, DSEND_BUF) 
      DSEND_BUF(rank+1) = normErrT
      call MPI_ALLREDUCE
     &         (
     &          DSEND_BUF, DRECV_BUF, idum, MPI_DOUBLE,  
     &          MPI_SUM, MPI_COMM_WORLD, err
     &         )
      normErrT = 0.0d0 
      do i = 1, idum 
        normErrT = normErrT+ DRECV_BUF(i)
      enddo 
      normErrT = sqrt(normErrT)



      if(rank==0)then
        write(6,*) ''
        write(6,*) 'NORME DES ERREURS'
        if(getVarDOF(MP%SD%ED, 'U1', err)>0 .or. 
     &                              getVarDOF(MP%SD%ED, 'U', err)>0)then
          write(6,*) 'NORM SUR U   : ', normErrU(1)
        endif
        if(getVarDOF(MP%SD%ED, 'P', err)>0)then  
          write(6,*) 'NORM SUR P   : ', normErrP
        endif
        if(getVarDOF(MP%SD%ED, 'T11', err)>0)then  
          write(6,*) 'NORM SUR Tij    : ', normErrTij(1)
          write(6,*) 'NORM SUR Sij    : ', normErrSij(1)
          write(6,*) 'NORM SUR d      : ', normErrd(1)
          write(6,*) 'NORM SUR TijHat : ', normErrTijHat(1)
        endif
  !        write(6,*) 'NORME H1 SUR T   : ', normErrT
        if(getVarDOF(MP%SD%ED, 'F1', err)>0)then 
          write(6,*) 'NORME L2 SUR F   : ', normErrF
        endif
        if(getVarDOF(MP%SD%ED, 'H', err)>0)then 
          write(6,*) 'NORME SUR H   : ', normErrH(1)
        endif
        if(getVarDOF(MP%SD%ED, 'E', err)>0)then 
          write(6,*) 'NORME SUR E   : ', normErrE(1)
        endif
        if(getVarDOF(MP%SD%ED, 'H1', err)>0)then 
          write(6,*) 'NORME SUR H1  : ', normErrH(1)
        endif
        if(getVarDOF(MP%SD%ED, 'E1', err)>0)then 
          write(6,*) 'NORME SUR E1  : ', normErrE(1)
        endif
        if(getVarDOF(MP%SD%ED, 'T', err)>0)then  
          write(6,*) 'NORM SUR T   : ', normErrT
        endif
      endif 

      nullify(elCoord)
      err = ok()

      end subroutine computeError
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine VolumeInitialization(MP,  err)
      implicit none 
! ARGUMENT(S)
      type(MultiPhysicsData) , intent(inout)              :: MP
      integer, intent(out)                                :: err

! VARIABLE
      integer                                             :: k
      integer                                             :: n

      MP%SD%Vols = 0.0d0

      err = OK()
      return
      end subroutine VolumeInitialization
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine computeVolume(MP, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(MultiPhysicsData) , intent(inout)              :: MP
      double precision, dimension(:), intent(inout)       :: SOL
      integer, intent(out)                                :: err

! VARIABLE
      integer                                   :: LBND, UBND
      integer                                   :: e
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: II
      integer                                   :: JJ
      integer                                   :: nbElement
      double precision, dimension(2)            :: MF
      double precision                          :: ISO

      type(NodalInterp)                         :: NI
      double precision, dimension(4)            :: RV
      integer                                   :: NN
      double precision                          :: P1
      double precision                          :: jac 
      character(len=16)                         :: PhiType
      double precision,dimension(3,2)           :: V1 
      double precision,dimension(2)             :: V2


      call INIT_RANDOM_SEED()

      nbElement   = getMeshNbElement(MP%SD%MD, err)

      do e = 1, nbElement 
! ON VA CHERCHER LA NUMEROTATION LOCALE
        call getMeshElNumbr(MP%SD%MD,e,MP%SD%elNumbr, err)
        call getMeshElVertex(MP%SD%MD,e,MP%SD%elVert,err)
        call getMeshElVertInd(MP%SD%MD,e,MP%SD%elVertInd,err)
        
! CALCULE DE LA TAILLE DE L'ELEMENT E
        call elDimension(MP%SD%ED, MP%SD%elVert, MP%SD%elDim, err)
        
! LA MATRICE DE TRANSFORMATION DES DERIVEES
        call BkMat(MP%SD%elVert, MP%SD%Bk, jac, err)

! POUR L'INTEGRATION NUMERIQUE
        MP%SD%absJac3D = abs(jac)

        ISO = getPseudoConcISO()

! ACQUISITION DES COEFFICIENTS DE F
        call getElVarCoef
     &  (MP%SD%ED,'F1',MP%SD%elNumbr,SOL,MP%TR%F(:,1),err)

!       PhiType = getVarInterpType(MP%SD%ED,'F1',err)
!       V1 = 0.0d0 
!       call newNI(NI, V1,1,PhiType,err)

! CALCUL DES VOLUMES A BRAS AVEC UN ALGORITHME D'INTEGRATION DE TYPE
! MONTE-CARLO. ON PEUT AMELIORER L'INTEGRALE EN AUGMENTANT NN.

        NN = 1024
        MF = 0.0d0
        MP%SD%vols(2) = MP%SD%vols(2)
     &                                + MP%SD%absJac3D/6.0d0
            
        do j = 1, 1
          do i = 1, MP%TR%nbPhiF
            if(MP%TR%F(i,j) > ISO) MF(j) = MF(j) + 1.0d0
          enddo
                
          if(MF(j) < 1.0d0*MP%TR%nbPhiF .and. MF(j) > 0.0d0)then
            do i = 1, NN 
              call RANDOM_NUMBER(RV(2:4))
              call DQSORT(RV,2,4)
        
              RV(1)   = 0.0d0
              RV(1:3) = RV(2:4)-RV(1:3)
              RV(4)   = 1.0d0-RV(4)
        
              P1 = sum(MP%TR%F(1:4,j)*RV(1:4))
              if(P1 > ISO) MF(j) = MF(j)+1.0d0
            enddo
            MF(j) = MF(j)/(NN+MP%TR%nbPhiF)
          else
            MF(j) = MF(j)/MP%TR%nbPhiF
          endif
! VOLUME F > 0.5 APPROX
          MP%SD%vols(j) = MP%SD%vols(j) 
     &                       + MF(j)*MP%SD%absJac3D/6.0d0
               
! VOLUME F < 0.5 APPROX               
          MP%SD%vols(2) = MP%SD%vols(2) 
     &                       - MF(j)*MP%SD%absJac3D/6.0d0
        enddo  
      enddo 


      err = OK()
      return
      end subroutine computeVolume
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine TijReconstructionDL2P
     &           (
     &            QD, MD, ED, SOL, TijHat, GradTijHat, err
     &           )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:), intent(inout)   :: TijHat
      double precision, dimension(:,:), intent(inout) :: GradTijHat
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: n
      integer                                   :: k
      integer                                   :: l
      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: nbQuad3D

      integer                                   :: elNbVert
      integer, dimension(:), pointer            :: elVertInd    =>NULL()
      integer, dimension(:), pointer            :: elNumbr      =>NULL()
      double precision, dimension(:,:), pointer :: elVert       =>NULL()
      integer                                   :: nbGeoNode
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()

      integer                                      :: ELDOF
      type(NodalInterp)                            :: NIG
      character(len=16)                            :: GPhiType
      double precision, dimension(:), pointer      :: Tij       =>NULL()
      double precision, dimension(:), pointer      :: Tijk      =>NULL()
      double precision, dimension(:,:),pointer     :: GradTijk  =>NULL()

      double precision, dimension(:), pointer   :: TijHatAvr    =>NULL()
      integer                                   :: nbNeighbor

      double precision, dimension(:,:), pointer :: Quad3D       =>NULL()
      double precision, dimension(:), pointer   :: Weight       =>NULL()
      double precision                          :: jac

      integer                                   :: idum
      integer                                   :: offSet 
      double precision                          :: elVol
      double precision                          :: Vol

      double precision, dimension(3,3)          :: Bk
      character(len=5)                          :: Var

! RECCUPERATION DE DONNEES SUR L'ELEMENT DE REFERENCE  
      Var = 'T11'
      elNbVert = getElNbVert(ED,err)
      GPhiType = getVarInterpType(ED,Var,err)
      ELDOF    = getVarNBELDOF(ED,'',err)

! CONNECTION A LA TABLE DES POINT DE Quad3D
      call getQuadPoint(QD, 3, Quad3D, err)
      call getQuadWeight(QD, 3, Weight, err)
      nbQuad3D = getQuadNbPoint(QD, 3, err)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
! ALLOCATION
      allocate(elVertInd(elNbVert), stat=err)
      if(err==0) allocate(elVert(3,elNbVert), stat=err)
      if(err==0) allocate(elNumbr(ELDOF), stat=err)
      if(err==0) allocate(Tij(ELDOF), stat=err)
      if(err==0) allocate(Tijk(nbQuad3D), stat=err)
      if(err==0) allocate(TijHatAvr(nbGeoNode), stat=err)
      if(err==0) allocate(GradTijk(3,nbQuad3D), stat=err)
      
      if(err == 0) call newNI(NIG, Quad3D, nbQuad3D, GPhiType, err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'TijReconstructionDL2P')
         return
      endif

      do j = 1, 6 

! ON CALCUL LE OFFSET 
        offSet = (j-1)*nbGeoNode
        if(j==1)then 
          Var = 'T11'
        elseif(j==2)then
          Var = 'T12'
        elseif(j==3)then 
          Var = 'T13'
        elseif(j==4)then 
          Var = 'T22'
        elseif(j==5)then 
          Var = 'T23'
        elseif(j==6)then 
          Var = 'T33'
        endif

        do n = 1, nbGeoNode
! ON TIENT COMPTE DE SA POSITION DANS TijHat
          idum = offSet + n 
          TijHat(idum) = 0.0d0
          GradTijHat(1,idum) = 0.0d0 
          GradTijHat(2,idum) = 0.0d0 
          GradTijHat(3,idum) = 0.0d0 

          Vol   = 0.0d0

          do l = nodePtr(n), nodePtr(n+1) - 1
              e = elList(l)
! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
            call getMeshElVertex(MD, e, elVert, err)
            call getMeshElVertInd(MD, e, elVertInd, err)
            call getMeshElNumbr(MD, e, elNumbr, err)

! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
            call BkMat(elVert, Bk, jac, err)

! INITIALISATION DE LA PROJECTION
! LES COEFFICIENTS D'INTERPOLATION
            call getElVarCoef(ED,Var,elNumbr,SOL,Tij,err)           

! INTERPOLATION 
            call InterpNI(NIG, Tij, Tijk, err)

! TRANSFORMATION DES INTERPOLANTS
            call evalBkNIGrad(NIG, Bk, err)

! INTERPOLATION DU GRADIENT DE Tij EN TOUT POINT DE GAUSS
          call InterpBkNIGrad
     &         (
     &          NIG, Tij, GradTijk, err
     &         )

! INTEGRATION PONDEREE
            do k = 1, nbQuad3D
               elVol   = Weight(k)*abs(Jac)
               Vol     = Vol + elVol
               TijHat(idum) = TijHat(idum) + elVol*Tijk(k)
               GradTijHat(1,idum) = GradTijHat(1,idum) + 
     &                              elVol*GradTijk(1,k)
               GradTijHat(2,idum) = GradTijHat(2,idum) + 
     &                              elVol*GradTijk(2,k)
               GradTijHat(3,idum) = GradTijHat(3,idum) + 
     &                              elVol*GradTijk(3,k)
            enddo
          enddo
          TijHat(idum) = TijHat(idum)/Vol
          GradTijHat(1,idum) = GradTijHat(1,idum)/Vol
          GradTijHat(2,idum) = GradTijHat(2,idum)/Vol
          GradTijHat(3,idum) = GradTijHat(3,idum)/Vol
        enddo 
      enddo 

      deallocate(TijHatAvr)
      nullify(TijHatAvr)

! DESALLOCATION
      if(associated(elVertInd)) deallocate(elVertInd)
      if(associated(elNumbr))   deallocate(elNumbr)
      if(associated(elVert))    deallocate(elVert)
      if(associated(Tij))       deallocate(Tij)
      if(associated(Tijk))      deallocate(Tijk)
      if(associated(GradTijk))  deallocate(GradTijk)

      call delNI(NIG,err)

! DESTRUCTION REFERENCES RESTANTES
      nullify(elVertInd)
      nullify(elNumbr)
      nullify(elVert)
      nullify(Tij)
      nullify(Tijk)
      nullify(GradTijk)
      nullify(Quad3D)
      nullify(Weight)
      nullify(nodePtr)
      nullify(elList)

      err = OK()
      return
      end subroutine TijReconstructionDL2P
!======================================================================!
!                                                                      !
!======================================================================!   
      subroutine GammaUReconstructionDL2P
     &           (
     &            QD, MD, ED, nbPhiU, SOL, dHat, err
     &           )
      implicit none 
! ARGUMENT(S)
      type(QuadratureData), intent(inout)             :: QD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      integer, intent(in)                             :: nbPhiU
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:), intent(inout)   :: dHat
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: n
      integer                                   :: k
      integer                                   :: l
      integer                                   :: e
      integer                                   :: i
      integer                                   :: j
      integer                                   :: nbQuad3D

      integer                                   :: elNbVert
      integer, dimension(:), pointer            :: elVertInd    =>NULL()
      integer, dimension(:), pointer            :: elNumbr      =>NULL()
      double precision, dimension(:,:), pointer :: elVert       =>NULL()
      integer                                   :: nbGeoNode
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elList       =>NULL()

      integer                                   :: ELDOF
      type(NodalInterp)                         :: NIG1 
      character(len=16)                         :: GPhiType1  
      double precision, dimension(:), pointer   :: U            =>NULL() 
      double precision, dimension(:,:,:),pointer:: GammaUk      =>NULL()

      integer                                   :: nbNeighbor

      double precision, dimension(:,:), pointer :: Quad3D       =>NULL()
      double precision, dimension(:), pointer   :: Weight       =>NULL()
      double precision                          :: jac

      integer                                   :: idum
      integer                                   :: offSet 
      double precision                          :: elVol
      double precision                          :: Vol

      double precision, dimension(3,3)          :: Bk
      character(len=5)                          :: Var

! RECCUPERATION DE DONNEES SUR L'ELEMENT DE REFERENCE  
      elNbVert = getElNbVert(ED,err)
      ELDOF    = getVarNBELDOF(ED,'',err)
      Var = 'U1'
      GPhiType1 = getVarInterpType(ED,Var,err)

! CONNECTION A LA TABLE DES POINT DE Quad3D
      call getQuadPoint(QD, 3, Quad3D, err)
      call getQuadWeight(QD, 3, Weight, err)
      nbQuad3D = getQuadNbPoint(QD, 3, err)

! RECUPERATION DE DONNEES DU MAILLAGE
      nbGeoNode = getMeshNbGeoNode(MD,err)
      call getMeshNodeElement(MD,nodePtr, elList, err)
! ALLOCATION
      allocate(elVertInd(elNbVert), stat=err)
      if(err==0) allocate(elVert(3,elNbVert), stat=err)
      if(err==0) allocate(elNumbr(ELDOF), stat=err)
      if(err==0) allocate(U(ELDOF), stat=err)
      if(err==0) allocate(GammaUk(3,3,nbQuad3D), stat=err)
      
      if(err == 0) call newNI(NIG1, Quad3D, nbQuad3D,GPhiType1,err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'TensorReconstructionDL2P')
         return
      endif

      do n = 1, nbGeoNode
! ON TIENT COMPTE DE SA POSITION DANS TijHat
        do j = 1, 6
          offSet = (j-1)*nbGeoNode
          idum = offSet + n 
          dHat(idum)   = 0.0d0 
        enddo 
        Vol   = 0.0d0

        do l = nodePtr(n), nodePtr(n+1) - 1
          e = elList(l)
! ON VA CHERCHER DE L'INFORMATION SUR L'ELEMENT COURANT
          call getMeshElVertex(MD, e, elVert, err)
          call getMeshElVertInd(MD, e, elVertInd, err)
          call getMeshElNumbr(MD, e, elNumbr, err)

! ON CALCUL LA MATRICE DE TRANSFORMATION DES DERIVEES
          call BkMat(elVert, Bk, jac, err)

! INITIALISATION DE LA PROJECTION
! POUR GammaU
! LES COEFFICIENTS 
          i = 1
          j = nbPhiU
          call getElVarCoef(ED,'U1',elNumbr,SOL,U(i:j),err)
        
          i =   nbPhiU + 1
          j = 2*nbPhiU
          call getElVarCoef(ED,'U2',elNumbr,SOL,U(i:j),err)
        
          i = 2*nbPhiU + 1
          j = 3*nbPhiU
          call getElVarCoef(ED,'U3',elNumbr,SOL,U(i:j),err)

! TRANSFORMATION DES INTERPOLANTS
          call evalBkNIGrad(NIG1, Bk, err)

! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
          call VectInterpBkNIGamma(NIG1, U, GammaUk,err)

! INTEGRATION PONDEREE
          do k = 1, nbQuad3D
            elVol   = Weight(k)*abs(Jac)
            Vol     = Vol + elVol
            idum    =  n
            dHat(idum) = dHat(idum) + elVol*GammaUk(1,1,k)
            offSet = nbGeoNode
            idum = offSet + n
            dHat(idum) = dHat(idum) + elVol*GammaUk(1,2,k)
            offSet = 2*nbGeoNode
            idum = offSet + n
            dHat(idum) = dHat(idum) + elVol*GammaUk(1,3,k)
            offSet = 3*nbGeoNode
            idum = offSet + n
            dHat(idum) = dHat(idum) + elVol*GammaUk(2,2,k)
            offSet = 4*nbGeoNode
            idum = offSet + n
            dHat(idum) = dHat(idum) + elVol*GammaUk(2,3,k)
            offSet = 5*nbGeoNode
            idum = offSet + n
            dHat(idum) = dHat(idum) + elVol*GammaUk(3,3,k)
          enddo
        enddo 
        idum    =  n
        dHat(idum) = dHat(idum)/Vol
        offSet = nbGeoNode
        idum = offSet + n
        dHat(idum) = dHat(idum)/Vol
        offSet = 2*nbGeoNode
        idum = offSet + n
        dHat(idum) = dHat(idum)/Vol
        offSet = 3*nbGeoNode
        idum = offSet + n
        dHat(idum) = dHat(idum)/Vol
        offSet = 4*nbGeoNode
        idum = offSet + n
        dHat(idum) = dHat(idum)/Vol
        offSet = 5*nbGeoNode
        idum = offSet + n
        dHat(idum) = dHat(idum)/Vol
      enddo

! DESALLOCATION
      if(associated(elVertInd)) deallocate(elVertInd)
      if(associated(elNumbr))   deallocate(elNumbr)
      if(associated(elVert))    deallocate(elVert)
      if(associated(U))         deallocate(U)
      if(associated(GammaUk))   deallocate(GammaUk)

      call delNI(NIG1,err)

! DESTRUCTION REFERENCES RESTANTES
      nullify(elVertInd)
      nullify(elNumbr)
      nullify(elVert)
      nullify(U)
      nullify(GammaUk)
      nullify(Quad3D)
      nullify(Weight)
      nullify(nodePtr)
      nullify(elList)

      err = OK()
      return
      end subroutine GammaUReconstructionDL2P
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine BuildProjectionGlbP1Mat
     &           (
     &            SD, MD, ED, P1Mat, err
     &           )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)                 :: SD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      type(Matrix), intent(inout)                     :: P1Mat
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: e 
      integer                                         :: i
      integer                                         :: k 
      integer                                         :: m  
      integer                                         :: n
      integer                                         :: nbElement
      integer                                         :: nbQuad3D
      integer                                         :: numi
      integer                                         :: numj
      double precision                                :: jac
      double precision, dimension(4,4)                :: Mat
      double precision, dimension(4,4)                :: elMat
      double precision, dimension(4)                  :: W

! ACQUISITION DES DONNEES
      nbElement = getMeshNbElement(MD, err)
      call getNI(SD%P1NI, SD%PhiP1, err)
! CONSTRUCTION DE LA MATRICE LOCALE 
      do n = 1, 4
        call DZEROS(4, W(1:4))
        do k = 1, SD%nbQuad3D
          W(1:4) = W(1:4) + SD%PhiP1(n,k)*
     &        SD%PhiP1(1:4,k)*SD%weight3D(k)
        enddo
        Mat(1:4, n) = W(1:4)
      enddo
  
  ! NOTE : PUISQU'ON UTILISE UN P1, LA NUMEROTATION QU'ON PREND
!        EST LES QUATRES PREMIERES VALEURS DANS LA TABLE DE 
!        CONNECTIVITE : IL S'AGIT DE LA NUMEROTATION DES 
!        SOMMETS. 
      call zerosMat(P1Mat)
      do e = 1, nbElement
        call getMeshElVertex(SD%MD,e,SD%elVert,err)
        call getMeshElVertInd(SD%MD,e,SD%elVertInd,err)
! ACQUISITION DU JACOBIEN
        call BkMat(SD%elVert, SD%Bk, jac, err)
        do n = 1, 4
          elMat(n,1:4) = Mat(n,1:4)*jac
        enddo 
! INSERTION DANS LA MATRICE GLOBALE
        do m = 1, 4
          numi = SD%elVertInd(m)
            do n = 1, 4
              numj = SD%elVertInd(n)
                call addMat
     &               (
     &                P1Mat, numi, numj, elMat(m,n), err
     &               )
                if(err /= OK()) STOP 
            enddo
        enddo
      enddo

      err = OK()
      return
      end subroutine BuildProjectionGlbP1Mat
!======================================================================!
!                                                                      !
!======================================================================!        
      subroutine TijProjectionGlbP1
     &           (
     &            SD, MD, ED, FD, SOL, P1Mat, P1RHS, P1SOL, TijHat, err
     &           )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)                 :: SD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      type(FluidDynData), intent(inout)               :: FD
      double precision, dimension(:), intent(in)      :: SOL
      type(Matrix), intent(inout)                     :: P1Mat
      double precision, dimension(:), intent(inout)   :: P1RHS
      double precision, dimension(:), intent(inout)   :: P1SOL 
      double precision, dimension(:), intent(inout)   :: TijHat
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: e 
      integer                                         :: i 
      integer                                         :: j
      integer                                         :: k 
      integer                                         :: n 
      integer                                         :: idum 
      integer                                         :: nbElement
      integer                                         :: nbGeonode
      double precision                                :: jac 

! ACQUISITION DES DONNEES
      nbElement = getMeshNbElement(MD, err) 
      call getNI(SD%P1NI, SD%PhiP1, err)  
      nbGeoNode = getMeshNbGeoNode(MD,err)
      call DZEROS(6*nbGeonode, P1RHS)

! CONSTRUCTION DU MEMBRE DE DROITE
      do e = 1, nbElement
        call getMeshElVertex(MD,e,SD%elVert,err)
        call getMeshElVertInd(MD,e,SD%elVertInd,err)
        call getMeshElNumbr(MD, e, SD%elNumbr, err)

! ACQUISITION DU JACOBIEN
        call BkMat(SD%elVert, SD%Bk, jac, err)

! LES COEFFICIENTS 
        i = 1
        j = FD%nbPhiTij
        call getElVarCoef(
     &                     SD%ED, 'T11', SD%elNumbr, SOL,
     &                     FD%Tij(1,1,i:j), err
     &                   )
         
        call getElVarCoef(
     &                     SD%ED, 'T12',  SD%elNumbr, SOL,
     &                     FD%Tij(1,2,i:j),err
     &                   )
         
        call getElVarCoef(
     &                     SD%ED, 'T13', SD%elNumbr, SOL,
     &                     FD%Tij(1,3,i:j),err
     &                   )

        call getElVarCoef(
     &                     SD%ED, 'T22', SD%elNumbr, SOL, 
     &                     FD%Tij(2,2,i:j),err
     &                   )

        call getElVarCoef(
     &                     SD%ED, 'T23', SD%elNumbr, SOL, 
     &                     FD%Tij(2,3,i:j),err
     &                   )

        call getElVarCoef(
     &                     SD%ED, 'T33', SD%elNumbr, SOL,
     &                     FD%Tij(3,3,i:j),err
     &                   )

! PAR SYMETRIE
        FD%Tij(2,1,i:j) = FD%Tij(1,2,i:j)
        FD%Tij(3,1,i:j) = FD%Tij(1,3,i:j)
        FD%Tij(3,2,i:j) = FD%Tij(2,3,i:j)

! INTERPOLATION DE Tij EN TOUT POINT DE GAUSS
        call TensInterpNI(FD%TijNI, FD%Tij, FD%Tijk, err)

        do n = 1, 4
          do k = 1, SD%nbQuad3D
! COMPOSANTE Gamma(1,1)
            idum    =  SD%elVertInd(n)
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%Tijk(1,1,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(1,2)
            idum    =  SD%elVertInd(n) + nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%Tijk(1,2,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(1,3)
            idum    =  SD%elVertInd(n) + 2*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%Tijk(1,3,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(2,2)
            idum    =  SD%elVertInd(n) + 3*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%Tijk(2,2,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(2,3)
            idum    =  SD%elVertInd(n) + 4*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%Tijk(2,3,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(3,3)
            idum    =  SD%elVertInd(n) + 5*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%Tijk(3,3,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac
          enddo 
        enddo 
      enddo

! RESOLUTION DU SYSTEME 
      do k = 1, 6
        i = 1 + (k-1)*nbGeonode
        j = k*nbGeonode
            
        call DZEROS(nbGeonode, P1Sol)
        call DirectSolve(P1Mat, P1Sol, P1RHS(i:j), 'PDS', err)

! INSERTION DANS dHat
        TijHat(i:j) = P1Sol
      enddo 


      err = OK()
      return
      end subroutine TijProjectionGlbP1
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GammaUProjectionGlbP1
     &           (
     &            SD, MD, ED, FD, SOL, dHat, P1Mat, P1RHS, P1Sol, err
     &           )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)                 :: SD
      type(MeshData), intent(in)                      :: MD
      type(ElementData), intent(in)                   :: ED
      type(FluidDynData), intent(inout)               :: FD
      double precision, dimension(:), intent(in)      :: SOL
      double precision, dimension(:), intent(inout)   :: dHat
      type(Matrix), intent(inout)                     :: P1Mat
      double precision, dimension(:), intent(inout)   :: P1RHS
      double precision, dimension(:), intent(inout)   :: P1Sol
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: e 
      integer                                         :: i 
      integer                                         :: j
      integer                                         :: k 
      integer                                         :: n 
      integer                                         :: idum 
      integer                                         :: nbElement
      integer                                         :: nbGeonode
      double precision                                :: jac 

! ACQUISITION DES DONNEES
      nbElement = getMeshNbElement(MD, err) 
      call getNI(SD%P1NI, SD%PhiP1, err)  
      nbGeoNode = getMeshNbGeoNode(MD,err)
      call DZEROS(6*nbGeonode, P1RHS)

! CONSTRUCTION DU MEMBRE DE DROITE
      do e = 1, nbElement
        call getMeshElVertex(MD,e,SD%elVert,err)
        call getMeshElVertInd(MD,e,SD%elVertInd,err)
        call getMeshElNumbr(MD, e, SD%elNumbr, err)

! ACQUISITION DU JACOBIEN
        call BkMat(SD%elVert, SD%Bk, jac, err)
! LES COEFFICIENTS 
        i = 1
        j = FD%nbPhiU
        call getElVarCoef(ED,'U1',SD%elNumbr,SOL,FD%U(i:j),err)
        
        i =   FD%nbPhiU + 1
        j = 2*FD%nbPhiU
        call getElVarCoef(ED,'U2',SD%elNumbr,SOL,FD%U(i:j),err)
       
        i = 2*FD%nbPhiU + 1
        j = 3*FD%nbPhiU
        call getElVarCoef(ED,'U3',SD%elNumbr,SOL,FD%U(i:j),err)

! TRANSFORMATION DES INTERPOLANTS
        call evalBkNIGrad(FD%UNI, SD%Bk, err)
! INTERPOLATION DE GAMMAU EN TOUT POINT DE GAUSS
        call VectInterpBkNIGamma(FD%UNI, FD%U, FD%GammaUk,err)
        do n = 1, 4
          do k = 1, SD%nbQuad3D
! COMPOSANTE Gamma(1,1)
            idum    =  SD%elVertInd(n)
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%GammaUk(1,1,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(1,2)
            idum    =  SD%elVertInd(n) + nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%GammaUk(1,2,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(1,3)
            idum    =  SD%elVertInd(n) + 2*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%GammaUk(1,3,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(2,2)
            idum    =  SD%elVertInd(n) + 3*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%GammaUk(2,2,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(2,3)
            idum    =  SD%elVertInd(n) + 4*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%GammaUk(2,3,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac

! COMPOSANTE Gamma(3,3)
            idum    =  SD%elVertInd(n) + 5*nbGeonode
            P1RHS(idum) = P1RHS(idum) + 
     &         FD%GammaUk(3,3,k)*SD%PhiP1(n,k)*SD%weight3D(k)*jac
          enddo 
        enddo 
      enddo

! RESOLUTION DU SYSTEME 
      do k = 1, 6
        i = 1 + (k-1)*nbGeonode
        j = k*nbGeonode
            
        call DZEROS(nbGeonode, P1Sol)
        call DirectSolve(P1Mat, P1Sol, P1RHS(i:j), 'PDS', err)

! INSERTION DANS dHat
        dHat(i:j) = P1Sol
      enddo 


      err = OK()
      return
      end subroutine GammaUProjectionGlbP1
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine computeElSij2Tij( SD, FD, A, err )
      implicit none 
! ARGUMENT(S)
      type(SharedData), intent(inout)                 :: SD
      type(FluidDynData), intent(inout)               :: FD
      double precision, intent(in)                    :: A 
      integer, intent(out)                            :: err  

! VARIABLES
      integer                                         :: i 
      integer                                         :: j
      integer                                         :: k 
      integer                                         :: l 
      integer                                         :: n 
      integer                                         :: idum 
      integer                                         :: FINDEX       
      integer                                         :: LINDEX      
      integer                                         :: CINDEX  
      double precision                                :: jac 
      double precision, dimension(3,3)                :: Cij
      double precision, dimension(3,3)                :: Tij 
      double precision, dimension(3,3)                :: MEVect
      double precision, dimension(3)                  :: EVal
      double precision, dimension(3,3)                :: MEVal
      double precision, dimension(10,10)              :: MW 
      character(len=8)                                :: var 

! CONSTRUCTION DU MEMBRE DE DROITE ET DE LA MATRICE DE PROJECTION

! ATTENTION : ON NE CONSIDERE PAS LE JACOBIEN 3D PUISQUE ANALYTIQUEMENT
!             IL SE SIMPLIFIE
  
        call DZEROS(6*FD%nbPhiTij, SD%elRHS(1:6*FD%nbPhiTij))
        do i = 1, FD%nbPhiTij
          call DZEROS(FD%nbPhiTij, SD%elMAT(1:FD%nbPhiTij,i))
        enddo

        do n = 1, FD%nbPhiTij

          do k = 1, SD%nbQuad3D

            if(FD%lambdak(k,1)==0.0d0)then
              
              do i = 1, 3
                call DZEROS(3, Tij(1:3,i)) 
              enddo 

            else
            
! CALCUL DES VALEURS PROPRES ET VECTEURS PROPRES 
              MEVect(1:3,1:3) = FD%Sijk(1:3,1:3,k) 

              call DSYEV
     &        (
     &        'V', 'U', 3, MEVect(1:3,1:3), 3, EVal(1:3), 
     &         MW(1:10,1:10), 10, err
     &        )

              if(err/=0)then
                err = FAILURE()
                call WriteErrMessage(err,'computeSij2Tij')
                return
              endif

              do i = 1, 3
                call DZEROS(3,MEVal(1:3,i))
                MEVal(i,i) = exp(EVal(i))
              enddo 


! CALCUL DE Cij A CHAQUE POINT DE GAUSS

! CALCUL DE M1*M3 = R*log(V)
              call DGEMM
     &        (
     &        'N', 'N', 3, 3, 3, 1.0d0, MEVect, 3, MEVal, 3,  
     &        0.0d0, MW(1:3,1:3), 3
     &        )

! CALCUL DE M2*M1 = R*log(V)*R^t 
              call DGEMM
     &        (
     &        'N', 'T', 3, 3, 3, 1.0d0, MW(1:3,1:3), 3, MEVect, 
     &        3, 0.0d0, Cij, 3 
     &        )               

! CALCUL DE Tij AU POINT DE GAUSS 
              do i = 1, 3
                call DZEROS(3, Tij(1:3,i))
                Tij(i,i) = 1.0d0 
              enddo 

              Tij(1:3,1:3) = A*FD%etak(k,1)/FD%lambdak(k,1)*
     &         ( Cij(1:3,1:3) - Tij(1:3,1:3) )    

            endif 
            
! CONSTRUCTION DU RESIDU
! COMPOSANTE T_11              
            FINDEX = 1
            LINDEX = FD%nbPhiTij
            CINDEX = n            
            
            SD%elMAT(FINDEX:LINDEX,CINDEX) = 
     &      SD%elMAT(FINDEX:LINDEX,CINDEX) +
     &      FD%PhiTij(n,k)*SD%Weight3D(k)*
     &      FD%PhiTij(1:FD%nbPhiTij,k)
            
            SD%elRHS(CINDEX) =
     &      SD%elRHS(CINDEX) +
     &      Tij(1,1)*SD%Weight3D(k)*FD%PhiTij(n,k)

! COMPOSANTE T_12
            FINDEX = FD%nbPhiTij + 1
            LINDEX = 2*FD%nbPhiTij
            CINDEX = FD%nbPhiTij + n      
            
            SD%elRHS(CINDEX) =
     &      SD%elRHS(CINDEX) +
     &      Tij(1,2)*SD%Weight3D(k)*FD%PhiTij(n,k)

! COMPOSANTE T_13
            FINDEX = 2*FD%nbPhiTij + 1
            LINDEX = 3*FD%nbPhiTij
            CINDEX = 2*FD%nbPhiTij + n    
            
            SD%elRHS(CINDEX) =
     &      SD%elRHS(CINDEX) +
     &      Tij(1,3)*SD%Weight3D(k)*FD%PhiTij(n,k)

! COMPOSANTE T_22
            FINDEX = 3*FD%nbPhiTij + 1
            LINDEX = 4*FD%nbPhiTij
            CINDEX = 3*FD%nbPhiTij + n     
            
            SD%elRHS(CINDEX) =
     &      SD%elRHS(CINDEX) +
     &      Tij(2,2)*SD%Weight3D(k)*FD%PhiTij(n,k)

! COMPOSANTE T_23
            FINDEX = 4*FD%nbPhiTij + 1
            LINDEX = 5*FD%nbPhiTij
            CINDEX = 4*FD%nbPhiTij + n   
            
            SD%elRHS(CINDEX) =
     &      SD%elRHS(CINDEX) +
     &      Tij(2,3)*SD%Weight3D(k)*FD%PhiTij(n,k)

! COMPOSANTE T_33
            FINDEX = 5*FD%nbPhiTij + 1
            LINDEX = 6*FD%nbPhiTij
            CINDEX = 5*FD%nbPhiTij + n   
            
            SD%elRHS(CINDEX) =
     &      SD%elRHS(CINDEX) +
     &      Tij(3,3)*SD%Weight3D(k)*FD%PhiTij(n,k)
          enddo     

        enddo 
 
! RESOLUTION 
! PUISQUE LA MATRICE DE PROJECTION NE CHANGE PAS, ON RESOUT
! 6 SYSTEMES 4x4 ou 10x10 : C'EST MOINS COUTEUX QU'UN  
! SYSTEME 24x24 ou 60x60

! PUISQUE LE DGSolveMat DETRUIT LA MATRICE D'ORIGINE, ON LA 
! COPIE
        i = FD%nbPhiTij + 1 
        j = 2*FD%nbPhiTij 
        SD%elMAT(i:j,i:j) = SD%elMat(1:FD%nbPhiTij,1:FD%nbPhiTij)
        
        do l = 1, 6
          FINDEX = (l-1)*FD%nbPhiTij + 1
          LINDEX = l*FD%nbPhiTij

          SD%elMAT(1:FD%nbPhiTij,1:FD%nbPhiTij) = SD%elMAT(i:j,i:j)
          call DGSolveMat
     &       (
     &       SD%FaceDW(1,1:FD%nbPhiTij), 
     &       SD%FaceDW(2,1:FD%nbPhiTij), 
     &       SD%elMAT(1:FD%nbPhiTij,1:FD%nbPhiTij), 
     &       SD%elRHS(FINDEX:LINDEX), 
     &       SD%FaceDW(3,FINDEX:LINDEX), 
     &       SD%FaceDW(4,1:FD%nbPhiTij),
     &       SD%FaceDW(5,1:FD%nbPhiTij), FD%nbPhiTij, 10, 
     &       1.0d-8, err
     &       )
        enddo 

! ACTUALISE LA SOLUTION
! T11 
          i = 1
          j = FD%nbPhiTij
          FD%Tij(1,1,1:FD%nbPhiTij) = SD%FaceDW(3,i:j)
! T12
          i = FD%nbPhiTij+1
          j = 2*FD%nbPhiTij
          FD%Tij(1,2,1:FD%nbPhiTij) = SD%FaceDW(3,i:j)
! T13
          i = 2*FD%nbPhiTij+1
          j = 3*FD%nbPhiTij
          FD%Tij(1,3,1:FD%nbPhiTij) = SD%FaceDW(3,i:j)
! T22
          i = 3*FD%nbPhiTij+1
          j = 4*FD%nbPhiTij
          FD%Tij(2,2,1:FD%nbPhiTij) = SD%FaceDW(3,i:j)
! T23
          i = 4*FD%nbPhiTij+1
          j = 5*FD%nbPhiTij
          FD%Tij(2,3,1:FD%nbPhiTij) = SD%FaceDW(3,i:j)
! T33
          i = 5*FD%nbPhiTij+1
          j = 6*FD%nbPhiTij
          FD%Tij(3,3,1:FD%nbPhiTij) = SD%FaceDW(3,i:j)
            

      end subroutine computeElSij2Tij
!======================================================================!
!                                                                      !
!======================================================================! 
      end module GlobalEquationsMod