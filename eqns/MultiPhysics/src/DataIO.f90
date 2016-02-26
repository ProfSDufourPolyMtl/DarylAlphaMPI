      module DataIOMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use IOStreamMod
      use ConstantMod
      use ErrorMod
      use ElementMod
      use MeshMod
      use ServiceFunctionMod
      use TimeSchemeMod
      use UserDefineMod
      implicit none
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!


!======================================================================!
! GESTION DES ENTREES SORTIES                                          !
!======================================================================!
      
!======================================================================!
! FONCTIO PRIVEES                                                    !
!======================================================================!
      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReadDataFile
     &  (
     &  Stokes, FDElType, FDConvection, FDViscoel, FDViscoelModel, 
     &  FDViscoelForm, FDGravity, FDBoussinesq, FDBoussRefTemp, 
     &  FDCentrifugal, FDCoriolis, 
     &  FDCapForce, FDLorentz, FDExtForce, VESUPG, VEDG, isDVESS, 
     &  DVESSParam, VEElType, StabLC, StabLCParam,
     &  Heat, HTElType, HTConvection,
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
      implicit none 
! ARGUMENTS
      logical, intent(out)                         :: Stokes
      character(len=*), intent(out)                :: FDElType
      logical, intent(out)                         :: FDConvection
      logical, intent(out)                         :: FDViscoel
      character(len=*), intent(out)                :: FDViscoelModel
      character(len=*), intent(out)                :: FDViscoelForm
      logical, intent(out)                         :: FDGravity
      logical, intent(out)                         :: FDBoussinesq
      double precision, intent(out)                :: FDBoussRefTemp
      logical, intent(out)                         :: FDCentrifugal
      logical, intent(out)                         :: FDCoriolis
      logical, intent(out)                         :: FDCapForce
      logical, intent(out)                         :: FDLorentz
      logical, intent(out)                         :: FDExtForce
      logical, intent(out)                         :: VESUPG
      logical, intent(out)                         :: VEDG 
      logical, intent(out)                         :: isDVESS
      double precision, intent(out)                :: DVESSParam
      character(len=*), intent(out)                :: VEElType
      logical, intent(out)                         :: StabLC
      double precision, intent(out)                :: StabLCParam
      
      logical, intent(out)                         :: Heat
      character(len=*), intent(out)                :: HTElType
      logical, intent(out)                         :: HTConvection
      logical, intent(out)                         :: HTViscDiss
      logical, intent(out)                         :: HTJoule
      logical, intent(out)                         :: HTExtForce
      
      logical, intent(out)                         :: Transport
      character(len=*), intent(out)                :: TRElType
      logical, intent(out)                         :: TRExtForce
      logical, intent(out)                         :: TRMasse
      logical, intent(out)                         :: TRSUPG
      logical, intent(out)                         :: TRDG
      logical, intent(out)                         :: TRDGSL
      character(len=*), intent(out)                :: TRDGSLType
      double precision, intent(out)                :: TReps
      double precision, intent(out)                :: TRFDIFFTOL
      character(len=*), intent(out)                :: TRrecovery
      integer, intent(out)                         :: TRnbFluid
      
      logical, intent(out)                         :: Maxwell
      character(len=*), intent(out)                :: EMElType
      logical, intent(out)                         :: EMOhm 
      logical, intent(out)                         :: EMExtForce
      logical, intent(out)                         :: EMMixed
      logical, intent(out)                         :: EMRegul
      double precision, intent(out)                :: EMeps
      logical, intent(out)                         :: EMDG 
      character(len=*), intent(out)                :: EMDGElType

      logical, intent(out)                         :: Darcy 
      character(len=*), intent(out)                :: PMElType 
      logical, intent(out)                         :: PMExtForce
            
      logical, intent(out)                         :: Turbulence
      character(len=*), intent(out)                :: TurbViscModel
      double precision, intent(out)                :: TurbViscCS 
      double precision, intent(out)                :: TurbViscDelta 
      
      logical, intent(out)                         :: Unsteady
      character(len=*), intent(out)                :: TimeScheme
      integer, intent(out)                         :: maxTimeStep
      integer, intent(out)                         :: order
      logical, intent(out)                         :: adapt
      double precision, intent(out)                :: dtMax      
      double precision, intent(out)                :: dtMin
      double precision, intent(out)                :: dtRtol
      double precision, intent(out)                :: dtAtol
      
      character(len=*), intent(out)                :: solver
      logical, intent(out)                         :: krylov
      logical, intent(out)                         :: pkrylov
      logical, intent(out)                         :: LPrecond
      character(len=*), intent(out)                :: LPType
      logical, intent(out)                         :: RPrecond
      character(len=*), intent(out)                :: RPType
      logical, intent(out)                         :: Reordering
      integer, intent(out)                         :: Maxfil
      double precision, intent(out)                :: maxTol
      double precision, intent(out)                :: atol
                 
      integer, intent(out)                         :: maxPicard
      integer, intent(out)                         :: maxNewton
      double precision, intent(out)                :: SolTol
      double precision, intent(out)                :: resTol
     
      double precision, intent(inout)              :: DGSolTol
      double precision, intent(inout)              :: DGresTol 
      integer, intent(inout)                       :: DGmaxIter
      
      integer, intent(out)                         :: PrecDeg
      double precision, dimension(:), intent(out)  :: Adim
      logical, dimension(:), intent(out)           :: OptVar
  
      integer, intent(out)                         :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                       :: buffer       = ''
      
! INITIALISATION      
      Adim   = 1.0d0
      OptVar = .false.
      
! LECTURE DU FICHIER *.DATA
      open(unit=IOS_DATA, file=IOS_DATAFILE, action='read')
  
      read(IOS_DATA, *) Stokes          
      read(IOS_DATA, *) FDElType         
      read(IOS_DATA, *) FDGravity         
      read(IOS_DATA, *) FDConvection      
      read(IOS_DATA, *) FDViscoel         
      read(IOS_DATA, *) FDViscoelModel   
      read(IOS_DATA, *) FDViscoelForm    
      read(IOS_DATA, *) FDCentrifugal     
      read(IOS_DATA, *) FDCoriolis        
      read(IOS_DATA, *) FDCapForce        
      read(IOS_DATA, *) FDLorentz         
      read(IOS_DATA, *) FDExtForce        
      read(IOS_DATA, *) Adim(1)                 
      read(IOS_DATA, *) Adim(2)                 
      read(IOS_DATA, *) Adim(3)                 
      read(IOS_DATA, *) Adim(4)                 
      read(IOS_DATA, *) Adim(5)                 
      read(IOS_DATA, *) Adim(6)                 
      read(IOS_DATA, *) Adim(7)                 
      read(IOS_DATA, *) Adim(8)                 
      read(IOS_DATA, *) Adim(9)                 
      read(IOS_DATA, *) Adim(10)                
      read(IOS_DATA, *) Adim(11)                
      read(IOS_DATA, *) Adim(12)                
      read(IOS_DATA, *) OptVar(1)            
      read(IOS_DATA, *) OptVar(2)            
      read(IOS_DATA, *) OptVar(3)            
      read(IOS_DATA, *) OptVar(4)            
      read(IOS_DATA, *) OptVar(5)            
      read(IOS_DATA, *) OptVar(6)            
      read(IOS_DATA, *) OptVar(7)            
      read(IOS_DATA, *) OptVar(8)            
      read(IOS_DATA, *) OptVar(9)            
      read(IOS_DATA, *) OptVar(10)           
      
      read(IOS_DATA, *) Heat            
      read(IOS_DATA, *) HTElType         
      read(IOS_DATA, *) HTConvection      
      read(IOS_DATA, *) HTViscDiss        
      read(IOS_DATA, *) HTJoule           
      read(IOS_DATA, *) HTExtForce        
      read(IOS_DATA, *) Adim(13)                
      read(IOS_DATA, *) Adim(14)                
      read(IOS_DATA, *) Adim(15)                
      read(IOS_DATA, *) Adim(16)                
      read(IOS_DATA, *) Adim(17)                
      read(IOS_DATA, *) Adim(18)                
      read(IOS_DATA, *) Adim(19)                
      read(IOS_DATA, *) OptVar(11)           
      read(IOS_DATA, *) OptVar(12)           
      read(IOS_DATA, *) OptVar(13)           

      read(IOS_DATA, *) Transport       
      read(IOS_DATA, *) TRElType         
      read(IOS_DATA, *) TRExtForce        
      read(IOS_DATA, *) TRSUPG            
      read(IOS_DATA, *) TRDG              
      read(IOS_DATA, *) TRDGSL           
      read(IOS_DATA, *) TRDGSLType      
      read(IOS_DATA, *) TReps             
      read(IOS_DATA, *) TRFDIFFTOL         
      read(IOS_DATA, *) TRRecovery        
      read(IOS_DATA, *) TRNbFluid        
      read(IOS_DATA, *) Adim(20)                
      read(IOS_DATA, *) Adim(21)                
      read(IOS_DATA, *) Adim(22)                
      read(IOS_DATA, *) OptVar(14)           
      read(IOS_DATA, *) OptVar(15)           
      read(IOS_DATA, *) OptVar(16)           
      read(IOS_DATA, *) OptVar(17)           
      
      read(IOS_DATA, *) Maxwell         
      read(IOS_DATA, *) EMElType         
      read(IOS_DATA, *) EMOhm             
      read(IOS_DATA, *) EMExtForce        
      read(IOS_DATA, *) EMMixed           
      read(IOS_DATA, *) EMRegul    
      read(IOS_DATA, *) EMeps             
      read(IOS_DATA, *) Adim(23)                
      read(IOS_DATA, *) Adim(24)                
      read(IOS_DATA, *) Adim(25)                
      read(IOS_DATA, *) Adim(26)                
      read(IOS_DATA, *) Adim(27)                
      read(IOS_DATA, *) OptVar(18)           
      read(IOS_DATA, *) OptVar(19)           
      read(IOS_DATA, *) OptVar(20)           
      read(IOS_DATA, *) OptVar(21)           
      read(IOS_DATA, *) OptVar(22)           
      read(IOS_DATA, *) OptVar(23)           
      
      read(IOS_DATA, *) Turbulence         
      read(IOS_DATA, *) TurbViscModel    
      read(IOS_DATA, *) TurbViscCS       
      read(IOS_DATA, *) TurbViscDelta    
      
      read(IOS_DATA, *) Unsteady           
      read(IOS_DATA, *) TimeScheme         
      read(IOS_DATA, *) maxTimeStep        
      read(IOS_DATA, *) order              
      read(IOS_DATA, *) adapt              
      read(IOS_DATA, *) dtMax              
      read(IOS_DATA, *) dtMin              
      read(IOS_DATA, *) dtRtol             
      read(IOS_DATA, *) dtAtol             
      
      read(IOS_DATA, *) solver             
      read(IOS_DATA, *) krylov             
      read(IOS_DATA, *) pkrylov            
      read(IOS_DATA, *) LPrecond           
      read(IOS_DATA, *) LPType             
      read(IOS_DATA, *) RPrecond           
      read(IOS_DATA, *) RPType             
      read(IOS_DATA, *) Reordering         
      read(IOS_DATA, *) Maxfil             
      read(IOS_DATA, *) maxTol             
      read(IOS_DATA, *) atol               
      
      read(IOS_DATA, *) maxPicard          
      read(IOS_DATA, *) maxNewton          
      read(IOS_DATA, *) SolTol             
      read(IOS_DATA, *) ResTol             

      read(IOS_DATA, *) DGSolTol           
      read(IOS_DATA, *) DGResTol           
      read(IOS_DATA, *) DGmaxIter          
      
      read(IOS_DATA, *) PrecDeg   

      read(IOS_DATA, *) TRMasse
      read(IOS_DATA, *) Adim(28)  

      read(IOS_DATA, *) FDBoussinesq
      read(IOS_DATA, *) FDBoussRefTemp
      read(IOS_DATA, *) Adim(29)

      read(IOS_DATA, *) Adim(30)
      read(IOS_DATA, *) Adim(31)
      read(IOS_DATA, *) Adim(32)
      read(IOS_DATA, *) Adim(33)
      read(IOS_DATA, *) Adim(34)
      read(IOS_DATA, *) Adim(35)
      read(IOS_DATA, *) FDViscoel
      read(IOS_DATA, *) VESUPG
      read(IOS_DATA, *) VEDG 
      read(IOS_DATA, *) DVESSParam           
      read(IOS_DATA, *) OptVar(24)           
      read(IOS_DATA, *) OptVar(25)    

      read(IOS_DATA, *) Darcy 
      read(IOS_DATA, *) PMExtForce
      read(IOS_DATA, *) PMElType
      read(IOS_DATA, *) Adim(36)
      read(IOS_DATA, *) Adim(37)
      read(IOS_DATA, *) Adim(38)
      read(IOS_DATA, *) Adim(39)
      read(IOS_DATA, *) Adim(40)

      read(IOS_DATA, *) StabLCParam
      read(IOS_DATA, *) StabLC
      read(IOS_DATA, *) VEElType
      read(IOS_DATA, *) isDVESS
      read(IOS_DATA, *) Adim(41)
      read(IOS_DATA, *) EMDG 
      read(IOS_DATA, *) Adim(42)
      read(IOS_DATA, *) Adim(43)
      read(IOS_DATA, *) Adim(44)
      read(IOS_DATA, *) Adim(45)
      read(IOS_DATA, *) EMDGElType
      
      close(IOS_DATA)
      
! VERIFICATION DES DONNEES, CA ARRETE SAUVAGEMENT LE CODE POUR CERTAINES
! INCOHERENCES DA LES DONNEES.
      call DataCheckOut
     &  (
     &  Stokes, FDElType, FDConvection, FDViscoel, FDViscoelModel, 
     &  FDViscoelForm, FDGravity, FDBoussinesq, FDBoussRefTemp, 
     &  FDCentrifugal, FDCoriolis, 
     &  FDCapForce, FDLorentz, FDExtForce, Heat, HTElType, HTConvection,
     &  HTViscDiss, HTJoule, HTExtForce, Transport, TRElType, 
     &  TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL, TRDGSLType, TReps, 
     &  TRFDIFFTOL, TRrecovery, TRnbFluid, Maxwell, EMElType, EMOhm, 
     &  EMExtForce, EMMixed, EMRegul, EMeps, Turbulence, TurbViscModel, 
     &  Unsteady, TimeScheme, maxTimeStep, order, adapt, dtMax, dtMin, 
     &  dtRtol, dtAtol, solver, krylov, pkrylov, LPrecond, LPType, 
     &  RPrecond, RPType, reordering, Maxfil, maxtol, atol, MaxPicard, 
     &  MaxNewton, SolTol, ResTol, DGSolTol, DGResTol, DGmaxIter, 
     &  PrecDeg, Adim, OptVar, err
     &  )
     
      err = OK()
      return
      end subroutine ReadDataFile
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DataCheckOut
     &  (
     &  Stokes, FDElType, FDConvection, FDViscoel, FDViscoelModel, 
     &  FDViscoelForm, FDGravity, FDBoussinesq, FDBoussRefTemp, 
     &  FDCentrifugal, FDCoriolis, 
     &  FDCapForce, FDLorentz, FDExtForce, Heat, HTElType, HTConvection,
     &  HTViscDiss, HTJoule, HTExtForce, Transport, TRElType, 
     &  TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL, TRDGSLType, TReps, 
     &  TRFDIFFTOL, TRrecovery, TRnbFluid, Maxwell, EMElType, EMOhm, 
     &  EMExtForce, EMMixed, EMRegul, EMeps, Turbulence, TurbViscModel, 
     &  Unsteady, TimeScheme, maxTimeStep, order, adapt, dtMax, dtMin, 
     &  dtRtol, dtAtol, solver, krylov, pkrylov, LPrecond, LPType, 
     &  RPrecond, RPType, reordering, Maxfil, maxtol, atol, MaxPicard, 
     &  MaxNewton, SolTol, ResTol, DGSolTol, DGResTol, DGmaxIter, 
     &  PrecDeg, Adim, OptVar, err
     &  )
      implicit none 
! ARGUMENTS
      logical, intent(in)                          :: Stokes
      character(len=*), intent(in)                 :: FDElType
      logical, intent(in)                          :: FDConvection
      logical, intent(in)                          :: FDViscoel
      character(len=*), intent(in)                 :: FDViscoelModel
      character(len=*), intent(in)                 :: FDViscoelForm
      logical, intent(in)                          :: FDGravity
      logical, intent(in)                          :: FDBoussinesq
      double precision, intent(out)                :: FDBoussRefTemp
      logical, intent(in)                          :: FDCentrifugal
      logical, intent(in)                          :: FDCoriolis
      logical, intent(in)                          :: FDCapForce
      logical, intent(in)                          :: FDLorentz
      logical, intent(in)                          :: FDExtForce
      
      logical, intent(in)                          :: Heat
      character(len=*), intent(in)                 :: HTElType
      logical, intent(in)                          :: HTConvection
      logical, intent(in)                          :: HTViscDiss
      logical, intent(in)                          :: HTJoule
      logical, intent(in)                          :: HTExtForce
      
      logical, intent(in)                          :: Transport
      character(len=*), intent(in)                 :: TRElType
      logical, intent(in)                          :: TRExtForce
      logical, intent(in)                          :: TRMasse
      logical, intent(in)                          :: TRSUPG
      logical, intent(in)                          :: TRDG
      logical, intent(in)                          :: TRDGSL
      character(len=*), intent(in)                 :: TRDGSLType
      double precision, intent(in)                 :: TReps
      double precision, intent(in)                 :: TRFDIFFTOL
      character(len=*), intent(in)                 :: TRrecovery
      integer, intent(in)                          :: TRnbFluid
      
      logical, intent(in)                          :: Maxwell
      character(len=*), intent(in)                 :: EMElType
      logical, intent(in)                          :: EMOhm 
      logical, intent(in)                          :: EMExtForce
      logical, intent(in)                          :: EMMixed
      logical, intent(in)                          :: EMRegul
      double precision, intent(in)                 :: EMeps
      
      logical, intent(in)                          :: Turbulence
      character(len=*), intent(in)                 :: TurbViscModel
      
      logical, intent(in)                          :: Unsteady
      character(len=*), intent(in)                 :: TimeScheme
      integer, intent(in)                          :: maxTimeStep
      integer, intent(in)                          :: order
      logical, intent(in)                          :: adapt
      double precision, intent(in)                 :: dtMax      
      double precision, intent(in)                 :: dtMin
      double precision, intent(in)                 :: dtRtol
      double precision, intent(in)                 :: dtAtol
      
      character(len=*), intent(in)                 :: solver
      logical, intent(in)                          :: krylov
      logical, intent(in)                          :: pkrylov
      logical, intent(in)                          :: LPrecond
      character(len=*), intent(in)                 :: LPType
      logical, intent(in)                          :: RPrecond
      character(len=*), intent(in)                 :: RPType
      logical, intent(in)                          :: Reordering
      integer, intent(in)                          :: Maxfil
      double precision, intent(in)                 :: maxTol
      double precision, intent(in)                 :: atol
                 
      integer, intent(in)                          :: maxPicard
      integer, intent(in)                          :: maxNewton
      double precision, intent(in)                 :: SolTol
      double precision, intent(in)                 :: resTol
     
      double precision, intent(inout)              :: DGSolTol
      double precision, intent(inout)              :: DGresTol 
      integer, intent(inout)                       :: DGmaxIter
      
      integer, intent(in)                          :: PrecDeg
      double precision, dimension(:), intent(in)   :: Adim
      logical, dimension(:), intent(inout)         :: OptVar
  
      integer, intent(out)                         :: err

      
! VARIABLES
      integer                                         :: tag
      logical                                         :: isCurrent
      logical                                         :: isDirCnd
      logical                                         :: isPerCnd
      logical                                         :: isDebit
      logical                                         :: isCnd
      double precision, dimension(3)                  :: x
      double precision, dimension(3)                  :: xT
      double precision, dimension(3)                  :: N
      double precision                                :: ddum
      integer                                         :: flag
      logical                                         :: correction
      
      character(len=CST_BUFFLEN)                      :: from
      character(len=CST_BUFFLEN)                      :: message      
      
! INITIALISATION 
      from    = 'DataCheckOut'
      message = '' 
      
      isCurrent  = .false.
      isDirCnd   = .false.
      isPerCnd   = .false.
      isDebit    = .false.
      isCnd      = .false.
      correction = .false.
      x          = 0.0d0
      N          = 1.0d0
      flag       = 0
      tag        = 0 
      
! CORRECTION DES OPTIONS D'IMPRESSION
      OptVar(1)  = OptVar(1)  .and. Stokes
      OptVar(2)  = OptVar(2)  .and. Stokes .and. Turbulence
      OptVar(3)  = OptVar(3)  .and. Stokes      
      OptVar(4)  = OptVar(4)  .and. Stokes      
      OptVar(5)  = OptVar(5)  .and. Stokes     
      OptVar(6)  = OptVar(6)  .and. Stokes    
      OptVar(7)  = OptVar(7)  .and. Stokes      
      OptVar(8)  = OptVar(8)  .and. Stokes      
      OptVar(9)  = OptVar(9)  .and. Stokes     
      OptVar(10) = OptVar(10) .and. Stokes
      
      OptVar(11) = OptVar(11) .and. Heat      
      OptVar(12) = OptVar(12) .and. Heat     
      OptVar(13) = OptVar(13) .and. Heat .and. Turbulence
      
      OptVar(14) = OptVar(14) .and. Transport .and.  FDCapForce
      OptVar(15) = OptVar(15) .and. Transport .and.  FDCapForce    
      OptVar(16) = OptVar(16) .and. Transport .and.  FDCapForce
      OptVar(17) = OptVar(17) .and. Transport .and.  FDCapForce
      
      OptVar(18) = OptVar(18) .and. Maxwell     
      OptVar(19) = OptVar(19) .and. Maxwell     
      OptVar(20) = OptVar(20) .and. Maxwell
      OptVar(21) = OptVar(21) .and. Maxwell
      OptVar(22) = OptVar(22) .and. Maxwell     
      OptVar(23) = OptVar(23) .and. Maxwell  

      OptVar(24) = OptVar(24) .and. Stokes .and. FDViscoel
      OptVar(25) = OptVar(25) .and. Stokes .and. FDViscoel   
      
! J'AI MIS LES PRINCIPAUX CAS, IL VA SA DIRE QU'IL FAUDRA CERTAINEMENT
! AJOUTER D'AUTRE TEST.

! VERIFICATION DE LA COHERENCE DES DONNEES 
! CE N'EST PAS PROPRE, MAIS... CA EVITE DE DEMARRER QQC QUI NE 
! FONCTIONNERA PAS. 
      do while(tag < 1000 .and. (.not. isCnd))
         tag = tag + 1
         
         flag = 0
         ddum = DirectionalCondition(tag, x, 0.0d0, N, flag)
         isDirCnd = (flag > 0)
     
         flag = 0
         call PeriodicCondition(tag, x, xT, flag)
         isPerCnd = (flag > 0)
     
         flag = 0
         ddum = Debit(tag, 0.0d0, N, flag)
         isDebit = (flag > 0)
         
         flag = 0
         ddum = Current(tag, 0.0d0, N, flag)
         isDebit = (flag > 0)
         
         isCnd = (isDirCnd .or. isPerCnd .or. isDebit .or. isCurrent)
      enddo 
     
      if(isCnd .and. (pkrylov))then 
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'Les conditions directionnelles, periodiques, de Debit et les'
         write(IOS_STDOUT,'(a)') 
     & 'points de controles sont incompatibles avec les methodes'
         write(IOS_STDOUT,'(a)') 
     & 'iteratives projetees.'    
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
        stop
      endif
      
      if(Turbulence .and. HTViscDiss)then
         write(IOS_STDOUT,'(a)') 
         write(IOS_STDOUT,'(a)') 
     & 'La dissipation visqueuse est incompatible avec les L.E.S.'
         write(IOS_STDOUT,'(a)') 'Too bad!'
         write(IOS_STDOUT,'(a)') 
        stop
      endif
           
      err = OK()
      return
      end subroutine DataCheckOut
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteDataLog
     &  (
     &  MD, Stokes, FDElType, FDConvection, FDViscoel, FDViscoelModel, 
     &  FDViscoelForm, FDGravity, FDBoussinesq, FDBoussRefTemp, 
     &  FDCentrifugal, FDCoriolis, 
     &  FDCapForce, FDLorentz, FDExtForce, Heat, HTElType, HTConvection,
     &  HTViscDiss, HTJoule, HTExtForce, Transport, TRElType, 
     &  TRExtForce, TRMasse, TRSUPG, TRDG, TRDGSL, TRDGSLType, TReps, 
     &  TRFDIFFTOL, TRrecovery, TRnbFluid, Maxwell, EMElType, EMOhm, 
     &  EMExtForce, EMMixed, EMRegul, EMeps, Darcy, PMElType, 
     &  PMExtForce, Turbulence, TurbViscModel,  
     &  Unsteady, TimeScheme, maxTimeStep, order, adapt, dtMax, dtMin,  
     &  dtRtol, dtAtol, solver, krylov, pkrylov, LPrecond, LPType, 
     &  RPrecond, RPType, reordering, Maxfil, maxtol, atol, MaxPicard, 
     &  MaxNewton, SolTol, ResTol, DGSolTol, DGResTol, DGmaxIter, 
     &  PrecDeg, Adim, OptVar, err
     &  )
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                   :: MD
      logical, intent(in)                          :: Stokes
      character(len=*), intent(in)                 :: FDElType
      logical, intent(in)                          :: FDConvection
      logical, intent(in)                          :: FDViscoel
      character(len=*), intent(in)                 :: FDViscoelModel
      character(len=*), intent(in)                 :: FDViscoelForm 
      logical, intent(in)                          :: FDGravity
      logical, intent(in)                          :: FDBoussinesq
      double precision, intent(out)                :: FDBoussRefTemp
      logical, intent(in)                          :: FDCentrifugal
      logical, intent(in)                          :: FDCoriolis
      logical, intent(in)                          :: FDCapForce
      logical, intent(in)                          :: FDLorentz
      logical, intent(in)                          :: FDExtForce
      
      logical, intent(in)                          :: Heat
      character(len=*), intent(in)                 :: HTElType
      logical, intent(in)                          :: HTConvection
      logical, intent(in)                          :: HTViscDiss
      logical, intent(in)                          :: HTJoule
      logical, intent(in)                          :: HTExtForce
      
      logical, intent(in)                          :: Transport
      character(len=*), intent(in)                 :: TRElType
      logical, intent(in)                          :: TRExtForce
      logical, intent(in)                          :: TRMasse 
      logical, intent(in)                          :: TRSUPG
      logical, intent(in)                          :: TRDG
      logical, intent(in)                          :: TRDGSL
      character(len=*), intent(in)                 :: TRDGSLType
      double precision, intent(in)                 :: TReps
      double precision, intent(in)                 :: TRFDIFFTOL
      character(len=*), intent(in)                 :: TRrecovery
      integer, intent(in)                          :: TRnbFluid
      
      logical, intent(in)                          :: Maxwell
      character(len=*), intent(in)                 :: EMElType
      logical, intent(in)                          :: EMOhm 
      logical, intent(in)                          :: EMExtForce
      logical, intent(in)                          :: EMMixed
      logical, intent(in)                          :: EMRegul
      double precision, intent(in)                 :: EMeps

      logical, intent(in)                          :: Darcy 
      character(len=*), intent(in)                 :: PMElType
      logical, intent(in)                          :: PMExtForce
      
      logical, intent(in)                          :: Turbulence
      character(len=*), intent(in)                 :: TurbViscModel
      
      logical, intent(in)                          :: Unsteady
      character(len=*), intent(in)                 :: TimeScheme
      integer, intent(in)                          :: maxTimeStep
      integer, intent(in)                          :: order
      logical, intent(in)                          :: adapt
      double precision, intent(in)                 :: dtMax      
      double precision, intent(in)                 :: dtMin
      double precision, intent(in)                 :: dtRtol
      double precision, intent(in)                 :: dtAtol
      
      character(len=*), intent(in)                 :: solver
      logical, intent(in)                          :: krylov
      logical, intent(in)                          :: pkrylov
      logical, intent(in)                          :: LPrecond
      character(len=*), intent(in)                 :: LPType
      logical, intent(in)                          :: RPrecond
      character(len=*), intent(in)                 :: RPType
      logical, intent(in)                          :: Reordering
      integer, intent(in)                          :: Maxfil
      double precision, intent(in)                 :: maxTol
      double precision, intent(in)                 :: atol
                 
      integer, intent(in)                          :: maxPicard
      integer, intent(in)                          :: maxNewton
      double precision, intent(in)                 :: SolTol
      double precision, intent(in)                 :: resTol
     
      double precision, intent(inout)              :: DGSolTol
      double precision, intent(inout)              :: DGresTol 
      integer, intent(inout)                       :: DGmaxIter
      
      integer, intent(in)                          :: PrecDeg
      double precision, dimension(:), intent(in)   :: Adim
      logical, dimension(:), intent(in)            :: OptVar
  
      integer, intent(out)                         :: err


! VARIABLE(S) 
      integer                                   :: nbElement  
!       integer                                   :: nbNode           
      integer                                   :: nbUnknown
      integer                                   :: nbDOF
      
      character(len=3)                         :: on_off = ''
      

! RECCUPERATION DES DONNEES NECESSAIRES DA LE MODULE MESH
      nbElement   = getMeshGlbNbElement(MD,err) 
!       nbNode      = getMeshGlbNbGeoNode(MD,err) 
      nbUnknown   = getMeshGlbnbUnknown(MD,err)
      nbDOF       = getMeshGlbNbDOF(MD,err)

! IMPRESSION A L'ECRAN DES DONNEES RECUEILLIES
      open(unit=IOS_LOG, file=IOS_LOGFILE, action='write')
      write(IOS_LOG,'(a)')
     &   ' ___________________________________________________________ '
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      write(IOS_LOG,'(a)') 
     &   '|                   DONNEES DU PROBLEME                     |'
      write(IOS_LOG,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &  '| SYSTEME D''EQUATIONS                                       |'
     
      write(IOS_LOG,'(a)') 
     &   '| --------------------                                      |'
     
      if(Stokes)then 
         on_off = Bool2Char(Stokes)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Equation de Stokes           : ", on_off,                "|"
 
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type d'element               : ", FDelType,              "|"
     
         on_off = Bool2Char(FDConvection)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Convection                   : ", on_off,                "|"
     
         on_off = Bool2Char(FDViscoel)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Viscoelasticite              : ", on_off,                "|"
     
         on_off = Bool2Char(FDViscoel)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "|    Modele                    : ", trim(FDViscoelModel),  "|"
     
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "|    Forme                     : ", trim(FDViscoelForm),   "|"
     
         on_off = Bool2Char(FDGravity)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Gravite                      : ", on_off,                "|"

         on_off = Bool2Char(FDBoussinesq)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Boussinesq                   : ", on_off,                "|"

         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "|    temp. de ref.             : ", FDBoussRefTemp,        "|"
     
         on_off = Bool2Char(FDCentrifugal)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force centrifuge             : ", on_off,                "|"
     
         on_off = Bool2Char(FDCoriolis)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force de Coriolis            : ", on_off,                "|"
     
         on_off = Bool2Char(FDCapForce)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force capillaire             : ", on_off,                "|"
     
         on_off = Bool2Char(FDLorentz)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force de Lorentz             : ", on_off,                "|"
     
         on_off = Bool2Char(FDExtForce)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force externe de l'usager    : ", on_off,                "|"
     
     
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      endif 
     
      if(Heat)then 
         on_off = Bool2Char(Heat)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Equation de la chaleur       : ", on_off,                "|"
 
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type d'element               : ", HTelType,              "|"
     
         on_off = Bool2Char(HTConvection)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Convection                   : ", on_off,                "|"
     
     
         on_off = Bool2Char(HTViscDiss)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Dissipation visqueuse        : ", on_off,                "|"
     
         on_off = Bool2Char(HTJoule)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Effet Joule                  : ", on_off,                "|"
     
         on_off = Bool2Char(HTExtForce)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force externe de l'usager    : ", on_off,                "|"
     
     
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      endif 
      
      
      if(Transport)then 
         on_off = Bool2Char(Transport)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Equation de transport        : ", on_off,                "|"
 
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type d'element               : ", TRelType,              "|"
     
         on_off = Bool2Char(TRExtForce)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force externe de l'usager    : ", on_off,                "|"
     
         on_off = Bool2Char(TRMasse)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Masse                        : ", on_off,                "|"
     
         on_off = Bool2Char(TRSUPG)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| SUPG                         : ", on_off,                "|"
     
         on_off = Bool2Char(TRDG)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Galerkin Discontinu          : ", on_off,                "|"
     
         on_off = Bool2Char(TRDGSL)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "|    Limiteur de pente         : ", on_off,                "|"
     
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "|       Type                   : ", trim(TRDGSLType),      "|"
     
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Largeur de la transition     : ",  TReps,                "|"
     
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Diffusion maximale           : ",  TRFDIFFTOL,           "|"
     
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Reconstruction des derivees  : ",  trim(TRrecovery),     "|"
     
         write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de fluides            : ",  TRnbFluid,            "|"
     
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      endif 
     
     
      if(Maxwell)then 
         on_off = Bool2Char(Maxwell)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Equation de Maxwell          : ", on_off,                "|"
 
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type d'element               : ", EMelType,              "|"
     
         on_off = Bool2Char(EMOhm)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force de Ohm                 : ", on_off,                "|"
     
         on_off = Bool2Char(EMExtForce)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force externe de l'usager    : ", on_off,                "|"
     
         on_off = Bool2Char(EMMixed)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Formulation mixte            : ", on_off,                "|"
     
         on_off = Bool2Char(EMRegul)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Formulation regularisee      : ", on_off,                "|"
        
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "|    Parametre (eps)            : ",  EMeps,               "|"
     
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      endif  
     
      if(Darcy)then 
         on_off = Bool2Char(Darcy)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Equation des milieux poreux  : ", on_off,                "|"
 
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type d'element               : ", PMelType,              "|"
          
         on_off = Bool2Char(PMExtForce)
         write(IOS_LOG,'(a,1x,a,t61,a)')  
     &   "| Force externe de l'usager    : ", on_off,                "|" 
      endif
      
      if(Turbulence)then 
         write(IOS_LOG,'(a)') 
     &   '| MODELISATION DE LA TURBULENCE                             |'
     
         write(IOS_LOG,'(a)') 
     &   '| -----------------------------                             |'
     
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
!          on_off = Bool2Char(Turbulence)
!          write(IOS_LOG,'(a,1x,a,t61,a)')  
!      &   "| Turbulence                   : ", on_off,                "|"
 
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Modele                       : ", Trim(TurbViscModel), "|"
          
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      endif 
      
      
      
      if(unsteady)then 
         write(IOS_LOG,'(a)') 
     &   '|  SIMULATION TRANSITOIRE                                   |'
     
         write(IOS_LOG,'(a)') 
     &   '|  ----------------------                                   |'
     
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Schema d'integration         : ",trim(timeScheme),       "|"
     
         write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Ordre                        : ", order,                 "|"
     
         on_off = Bool2Char(adapt)
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Adaptation                   : ", trim(on_off),          "|"
     
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Pas de temps minimal         : ", dtMin,                 "|"
     
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Pas de temps maximal         : ", dtMax,                 "|"
     
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance relative           : ", dtRtol,                "|"
     
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance absolue            : ", dtAtol,                "|"

         write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de pas de temps       : ", maxTimeStep,           "|"
     
         write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      endif
      
     
         
      write(IOS_LOG,'(a)') 
     &   "| COEFFICIENTS ADIMENTIONNELS                               |"
     
      write(IOS_LOG,'(a)') 
     &   '| ---------------------------                               |'
          
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| rho dUdt                     : ", Adim(1),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)')    
     &   "| rho (U grad) U               : ", Adim(2),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| mu div(grad(U))              : ", Adim(3),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| mu_t div(grad(U))            : ", Adim(4),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| grad(P)                      : ", Adim(5),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Gravite                      : ", Adim(6),               "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force de Boussinesq          : ", Adim(29),              "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force centrifuge             : ", Adim(7),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force de coriolis            : ", Adim(8),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force capillaire)            : ", Adim(9),               "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force de Lorentz             : ", Adim(10),              "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force externe                : ", Adim(11),              "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| div(U)                       : ", Adim(12),              "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| rho Cv dT/dt                 : ", Adim(13),              "|"
         
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| rho Cv U grad(T)             : ", Adim(14),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| div(Ck grad(T))              : ", Adim(15),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| div(Ck_T grad(T))            : ", Adim(16),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| dissipation visqueuse        : ", Adim(17),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force de Joule               : ", Adim(18),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force externe                : ", Adim(19),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| dF/dt                        : ", Adim(20),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| U grad(F)                    : ", Adim(21),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| F                            : ", Adim(28),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force externe                : ", Adim(22),              "|"
     
      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| mu dH/dt                     : ", Adim(23),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| rot(rho rot(H))              : ", Adim(24),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force de Ohm                 : ", Adim(25),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| force externe                : ", Adim(26),              "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| mu div(H)                    : ", Adim(27),              "|"
          
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
      
      
      write(IOS_LOG,'(a)') 
     &   "| SOLVEUR LINEAIRE                                          |"
     
      write(IOS_LOG,'(a)') 
     &   '| ----------------                                          |'
     
      write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Solveur                      : ", solver,                "|" 
     
      if(krylov .or. pkrylov)then
         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance absolue            : ", atol ,                 "|"

         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance maximale           : ", maxTol,                "|"
      endif 
      
      
      if(krylov .and. LPrecond)then
         on_off = Bool2Char(LPrecond)   
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Precondisionneur a gauche    : ", trim(on_off),          "|"
     
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de preconditionneur     : ", LPType,                "|"
     
         write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Maximum d'element par ligne  : ", Maxfil,                "|"   
      endif
       
      if(krylov .and. RPrecond)then
         on_off = Bool2Char(RPrecond)   
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Precondisionneur a droite    : ", trim(on_off),          "|"
     
         write(IOS_LOG,'(a,1x,a,t61,a)') 
     &   "| Type de preconditionneur     : ", RPType,                "|"
     
         write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Maximum d'element par ligne  : ", Maxfil,                "|"   
      endif
         

      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
      write(IOS_LOG,'(a)') 
     &   '| SOLVEUR NON LINEAIRE                                      |'
     
      write(IOS_LOG,'(a)') 
     &   '| --------------------                                      |'
     
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Iterations de Picard         : ", maxPicard,             "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')  
     &   "| Iterations de Newton         : ", maxNewton,             "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||duk||/||uk|| : ", SolTol,                "|"

      write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||RHS||        : ", resTol,                "|"

      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     
     
      if(TRDG)then    
         write(IOS_LOG,'(a)') 
     &   "| SOLVEUR GALERKIN DISCONTINU                               |"
     
         write(IOS_LOG,'(a)') 
     &   "| ---------------------------                               |"

         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||duk||/||uk|| : ", DGSolTol,              "|"

         write(IOS_LOG,'(a,e13.6,t61,a)') 
     &   "| Tolerance sur ||RHS||        : ", DGresTol,              "|"

         write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Iterations de Picard         : ", DGmaxIter,             "|"
      endif
     
     
      write(IOS_LOG,'(a)') 
     &   '|                                                           |'
     

      write(IOS_LOG,'(a)') 
     &   "| QUELQUES STATISTIQUES                                     |"
     
      write(IOS_LOG,'(a)') 
     &   '| ---------------------                                     |'
      
      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre d'elements            : ", nbElement,             "|"

!       write(IOS_LOG,'(a,1x,i0,t61,a)') 
!      &   "| Nombre de noeuds geometriques: ", nbNode,                "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)') 
     &   "| Nombre de degres de liberte  : ", nbDOF,                 "|"

      write(IOS_LOG,'(a,1x,i0,t61,a)')
     &   "| Nombre d'inconnues           : ", nbUnknown,             "|"

      write(IOS_LOG,'(a)')
     &   '|___________________________________________________________|'
      write(IOS_LOG,*)
      write(IOS_LOG,*)
      write(IOS_LOG,*)
      
      close(IOS_LOG)

      err = OK()
      return
      end subroutine WriteDataLog
!======================================================================!
!                                                                      !
!======================================================================!
      character(len=3) function Bool2Char(bool)
      implicit none 
! ARGUMENT
      logical, intent(in)                       :: bool
      
      Bool2Char = 'NON'
      if(bool) Bool2Char = 'OUI'
      return 
      end function Bool2Char
!======================================================================!
!                                                                      !
!======================================================================!
      end module DataIOMod
