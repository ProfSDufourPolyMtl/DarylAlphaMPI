      module MeshMod
! BRANCHEMENT AU(X) MODULE(S) NECESSAIRE(S)
      use IOStreamMod
      use ConstantMod
      use ErrorMod
      use BlasAddonsMod
      use EdgeGraphMod
      use ElementMod
      use QuadratureMod
      use FaceGraphMod
      use TransformMod
      use UserDefineMod
      use NodalInterpolationMod
      use VectorialInterpolationMod
      use ServiceFunctionMod
      use MPI

      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!


!======================================================================!
! CONSTANTES PROPRE AU MODULE                                          !
!======================================================================!
      integer, parameter, private               :: MAXTAG       = 64
      integer, parameter, private               :: MAXDEBIT     = 64
      integer, parameter, private               :: MAXCURRENT   = 64
      integer, parameter, private               :: MAXOPTIONAL  = 64
      integer, parameter, private               :: MAXELTAG     = 64

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: MeshVar
      character(len=8)                          :: name        = ''
      integer                                   :: nbDOF       = 0
      integer, dimension(:), pointer            :: numbr       => NULL()
      integer, dimension(:), pointer            :: Offset      => NULL()
      integer                                   :: nbUnknown   = 0
      integer                                   :: nbKnown     = 0
      logical                                   :: disc        = .false.
      logical                                   :: vect        = .false.
      logical                                   :: EdgeVect    = .false.
      logical                                   :: FaceVect    = .false.
      end type MeshVar           
!======================================================================!
!                                                                      !
!======================================================================!
      type, private :: FluxTable
! A LA BASE, ON CONSTRUIT TOUJOURS P1
      logical                                   :: isP1       = .false.
      logical                                   :: isP2       = .false.
      logical                                   :: isN1       = .false. 
      integer, dimension(:,:),pointer           :: faceNumP   => NULL()
      integer, dimension(:,:),pointer           :: ElNumP     => NULL()
      integer, dimension(:,:),pointer           :: faceNumV   => NULL()
      integer, dimension(:,:),pointer           :: ElNumV     => NULL()
      end type FluxTable
!======================================================================!
!                                                                      !
!======================================================================!
      type, private :: VirtMeshData
! ELEMENT DE REFERENCE
      type(ElementData), pointer                :: ED           =>NULL()
      
! QUADRATURE
      type(QuadratureData), pointer             :: QD           =>NULL()    

! TABLE DE FLUX
      type(FluxTable)                           :: FT            

! TABLE DES TAGS POUR LES FACES
      integer, dimension(:,:), pointer          :: TagFace      =>NULL()

! LA RENUMEROTATION
      integer, dimension(:), pointer            :: renum        =>Null()
      logical                                   :: isRenum      =.false.

! LES NOEUDS
      integer                                   :: nbNode       = 0
      integer                                   :: nbGeoNode    = 0
      integer                                   :: nbEdgeNode   = 0
      integer                                   :: nbFaceNode   = 0
      integer                                   :: nbIntNode    = 0      
      integer                                   :: nbVect       = 0
      integer                                   :: nbEdgeVect   = 0
      integer                                   :: nbFaceVect   = 0
      integer                                   :: nbGeoDNode   = 0
      integer                                   :: nbEdgeDNode  = 0
      integer                                   :: nbFaceDNode  = 0
      integer                                   :: nbIntDNode   = 0
      integer                                   :: nbEdgeDVect  = 0

      double precision, dimension(:,:), pointer :: coord        =>NULL()
      
      integer, dimension(:,:), pointer          :: nodeTag      =>NULL()
      integer, dimension(:,:), pointer          :: edgeTag      =>NULL()
      integer, dimension(:,:), pointer          :: faceTag      =>NULL()
      integer,dimension(:), pointer             :: nbNodeTag    =>NULL()
      integer, dimension(:), pointer            :: nbEdgeTag    =>NULL()
      integer, dimension(:), pointer            :: nbFaceTag    =>NULL()

! LES ELEMENT
      integer                                   :: nbElement    = 0
      integer, dimension(:,:), pointer          :: connect      =>NULL()
      logical, dimension(:), pointer            :: elChecked    =>NULL()
      integer, dimension(:), pointer            :: ElTag        =>NULL()     
!       integer                                   :: NbElTag   = 0 

! LES ELEMENTS DE SURFACES
      integer                                   :: nbSurfEL     = 0
      integer, dimension(:,:), pointer          :: SurfElTag    =>NULL()

! LES DEGRES DE LIBERTE
      type(MeshVar), dimension(:), pointer      :: Var          =>NULL()     
      integer                                   :: nbVar
      character(len=4), dimension(:), pointer   :: VarName      =>NULL()
      
! POUR LES ELEMENTS D'ARRETE (NEDELEC)
      integer                                   :: nbEdge
      integer, dimension(:,:), pointer          :: EdgeVert     =>NULL()
      
! POUR LES ELEMENTS DE FACE  (RAVIART-THOMAS)  
      integer                                   :: nbFace
      integer, dimension(:,:), pointer          :: FaceVert     =>NULL()

! MULTIPLICATEURS DE LAGRANGE POUR L'IMPOSITION D'UN Flux EN ENTREE
      integer                                   :: QNbDOF      = 0
      integer, dimension(:), pointer            :: QNumbr      =>NULL()
      integer                                   :: QNbData     = 0
      logical                                   :: isDebit     =.false.
      integer, dimension(:), pointer            :: QData       =>NULL()
      integer, dimension(:), pointer            :: QFlag       =>NULL()
      integer                                   :: QNbUnknown  = 0
      
! MULTIPLICATEURS DE LAGRANGE POUR L'IMPOSITION D'UN COURRANT
      integer                                   :: INbDOF      = 0
      integer, dimension(:), pointer            :: INumbr      =>NULL()
      integer                                   :: INbData     = 0
      logical                                   :: isCurrent   =.false.
      integer, dimension(:), pointer            :: IData       =>NULL()
      integer, dimension(:), pointer            :: IFlag       =>NULL()
      integer                                   :: INbUnknown  = 0
      
! MULTIPLICATEURS DE LAGRANGE POUR LES CONDITIONS DIRECTIONNELLES
      integer                                   :: DNbDOF       = 0
      integer                                   :: DnbUnknown   = 0
      integer, dimension(:), pointer            :: Dnumbr       =>NULL()
            
      double precision, dimension(:,:), pointer :: DirCndCoord  =>NULL()
      double precision, dimension(:,:), pointer :: DirCndNormal =>NULL()
      integer, dimension(:), pointer            :: DirCndTag    =>NULL()
      integer, dimension(:), pointer            :: DirCndNodeNb =>NULL()

      logical                                   :: isDirCnd     =.false.
      
! MULTIPLICATEURS DE LAGRANGE POUR LES CONDITIONS DE FRICTIONS
      integer                                   :: FNbData      = 0
            
      integer, dimension(:), pointer            :: FrictionData =>NULL()
      integer, dimension(:), pointer            :: FrictionDOF  =>NULL()
      
      logical                                   :: isFriction   =.false.

! NOMBRE DE DEGRES DE LIBERTE
      integer                                   :: nbDOF        = 0

! LE GRAPHE DU MAILLAGE
      type(EdgeGraph), pointer                  :: EdgeGraph

! LE GRAPHE D'ADJACENCE
      type(FaceGraph), pointer                  :: FaceGraph

! TABLEAU NOEUD-ELEMENT
      integer, dimension(:), pointer            :: nodePtr      =>NULL()
      integer, dimension(:), pointer            :: elementList  =>NULL()

! TABLEAU DES VOISINS
      integer, dimension(:,:,:), pointer        :: neighbor     =>NULL()

! LES INCONNUS
      integer                                   :: nbUnknown    = 0
      
! TRANSFORMATION TOPOLOGIQUE POUR LES CONDITIONS PERIODIQUES
      logical                                   :: isPeriodic   =.false.
      integer, dimension(:), pointer            :: MergedNode   =>NULL()
      integer, dimension(:), pointer            :: MergedVect   =>NULL()
      integer, dimension(:,:,:), pointer        :: cdnPeriodicDG=>NULL() 
      integer, dimension(:,:,:), pointer     :: cdnPeriodicDGNod=>NULL()

! VARIABLES OPTIONELLES DU SYSTEME
      character(len=32), dimension(:), pointer  :: OptName      =>NULL()
      integer                                   :: nbOptDOF       = 0
      integer                                   :: nbOpt          = 0 

! GESTION DE L'INITIALISATION
      logical                                   :: INITIALIZED  =.false.
      end type VirtMeshData
!======================================================================!
!                                                                      !
!======================================================================!
      type :: MeshData
      private 
      type(VirtMeshData), pointer               :: GLB          =>NULL()
      type(VirtMeshData), pointer               :: LOC          =>NULL()
      
      integer, dimension(:), pointer            :: eMetisPart   =>NULL()
      integer, dimension(:), pointer            :: EPART        =>NULL()
      integer, dimension(:), pointer            :: EPERM        =>NULL()
      integer, dimension(:), pointer            :: NPART        =>NULL()
      
      integer, dimension(:), pointer            :: EXPAND       =>NULL()
      integer, dimension(:), pointer            :: RESTRICT     =>NULL()

! SOLVER DE GALERKIN DISCONTINU
      integer                             :: NB_TOT_DDL_DG_SHARE= 0
      integer                             :: NB_DDL_P1_DG_SHARE = 0 
      integer                             :: NB_DDL_P2_DG_SHARE = 0
      integer                             :: NB_DDL_N1_DG_SHARE = 0
      integer                             :: SIZE_EXPAND_DG     = 0 
      integer, dimension(:), pointer      :: EXPAND_DG          =>NULL()
      integer, dimension(:), pointer      :: OFF_SET_VAR_DG     =>NULL()

! DEBIT ET COURRANT
      integer, dimension(MAXDEBIT)              :: DEBIT_RENUM  = 0 
      integer, dimension(MAXDEBIT)              :: CURRENT_RENUM= 0

! CONDITIONS DIRECTIONNELLES
      integer, dimension(:), pointer            :: DirCndRest   =>NULL()
      
      integer, dimension(:), pointer            :: WEIGHT       =>NULL()
      integer, dimension(:), pointer            :: SHARE_PART   =>NULL()
      integer                                   :: NB_SHARE     = 0
      
! POUR L'ECRITURE DES SOLUTIONS
      integer                                   :: GLBNBDOF    = 0
      integer                                   :: GLBNBUNKNOWN= 0
      integer                                   :: GLBNBGEONODE= 0
      integer                                   :: GLBNBOPTDOF = 0
      integer                                   :: GLBNBELEMENT= 0

      logical                                   :: INITIALIZED  =.false.
      end type MeshData
!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                             :: ReadDim
      private                             :: ReadConnect
      private                             :: ReadNode
      private                             :: addTag
      private                             :: tagAll
      private                             :: AllocNumbrTbl
      private                             :: BuildNumbr
      private                             :: BuildEdgeGraph
      private                             :: BuildFaceGraph
      private                             :: getNodeFlag
      private                             :: getNodeSOL
      private                             :: getNbGeoNodeFromFile      
      private                             :: getVectFlag
      private                             :: getVectSOLNedelec    
      private                             :: getVectSOLRaviartThomas        
      private                             :: BuildSurfaceElement
      private                             :: SomeSetup
      private                             :: ConnectAnalyse
      private                             :: ConnectRenum
      private                             :: JacobianVerify
      private                             :: qsortTbl1_Tbl2
      private                             :: AllocFluxTbl
      private                             :: FluxExtNode

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!  

!              FONCTIONS ET ROUTINES POUR VIRTMESHDATA

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine MeshVarInitialize(VMD, err)
      implicit none 
! ARGUMENTS
      type(VirtMeshData), intent(inout)            :: VMD
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                      :: i 
      integer                                      :: ID
      
! ALLOCATION 
      allocate(VMD%Var(MAXELVAR),stat=err)
      if(err==0) allocate(VMD%VarName(MAXELVAR),stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'MeshVarInitialize')
         return
      endif
      
! MISE A ZERO DE TOUTES LES VARIABLES
      do i = 1, MAXELVAR
         VMD%Var(i)%name       = ''
         VMD%Var(i)%nbDOF      = 0
         VMD%Var(i)%numbr      => NULL()
         VMD%Var(i)%Offset     => NULL()
         VMD%Var(i)%nbUnknown  = 0
         VMD%Var(i)%nbKnown    = 0
         VMD%Var(i)%disc       = .false.
         VMD%Var(i)%vect       = .false.
         VMD%Var(i)%EdgeVect   = .false.
         VMD%Var(i)%FaceVect   = .false.
      enddo      
      
! ACQUISIITON DES VARIABLES ACTIVES 
      call GetActiveVar(VMD%ED,VMD%VarName,VMD%nbVar,err)
      
! INITIALISATION DES VARIABLES ACTIVES
      do i = 1, VMD%nbVar
         ID = getVarID(trim(VMD%VarName(i)),err)
         
         VMD%Var(ID)%name = trim(VMD%VarName(i))
         VMD%Var(ID)%vect = 
     &      isVectorialVar(VMD%ED,trim(VMD%VarName(i)),err)
         VMD%Var(ID)%disc = isDiscVar(VMD%ED,trim(VMD%VarName(i)),err)
         VMD%Var(ID)%EdgeVect = isEdgeVectorialVar
     &                         (
     &                          VMD%ED, trim(VMD%VarName(i)), err
     &                         )
         VMD%Var(ID)%FaceVect = isFaceVectorialVar
     &                         (
     &                          VMD%ED, trim(VMD%VarName(i)), err
     &                         )

      enddo
      
      err = OK()
      return 
      end subroutine MeshVarInitialize
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine MeshVarFinalize(VMD, err)
      implicit none 
! ARGUMENTS
      type(VirtMeshData), intent(inout)            :: VMD
      integer, intent(out)                         :: err
      
! VARIABLES
      integer                                      :: i 
      integer                                      :: ID
      
! INITIALISATION DES VARIABLES ACTIVES
      do i = 1, VMD%nbVar
         ID = getVarID(trim(VMD%VarName(i)),err)
         
         VMD%Var(ID)%name       = ''
         VMD%Var(ID)%nbDOF      = 0
         deallocate(VMD%Var(ID)%numbr)
         deallocate(VMD%Var(ID)%Offset)
         nullify(VMD%Var(ID)%numbr)
         nullify(VMD%Var(ID)%Offset)        
         VMD%Var(ID)%nbUnknown  = 0
         VMD%Var(ID)%nbKnown    = 0
         VMD%Var(ID)%disc = .false.         
         VMD%Var(ID)%vect = .false.
         VMD%Var(ID)%EdgeVect = .false.
         VMD%Var(ID)%FaceVect = .false.
      enddo
      
      deallocate(VMD%Var)
      deallocate(VMD%VarName)
      nullify(VMD%Var)
      nullify(VMD%VarName)
      
      err = OK()
      return 
      end subroutine MeshVarFinalize    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VirtMeshInitialize(VMD, ED, QD, isDG, err)
      implicit none 
! ARGUMENTS
      type(VirtMeshData), intent(inout)            :: VMD
      type(ElementData), intent(inout), pointer    :: ED
      type(QuadratureData), intent(inout), pointer :: QD
      logical, intent(in)                          :: isDG
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i          = 0
      integer                                   :: elNbNode   = 0
      integer                                   :: elNbFace   = 0
!       character(len=8)                          :: elType     = ''
      logical                                   :: message

      character(len=CST_BUFFLEN)                :: from
      
      character(len=16)                :: filename
      integer                          :: a

! INITIALISATION
      from = 'VirtMeshInitialize'
      
! VERIFICATION
      if(.not. isElementInitialized(ED))then
         err = FAILURE()
         call WriteErrMessage(err, 'meshInitialize1')
         return 
      endif

      if(VMD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'meshInitialize2')
         return 
      endif
      
! CONNECTION A L'ELEMENT DE REFERENCE
      if(associated(ED))then 
         if(isElementInitialized(ED))then 
            VMD%ED => ED
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif  
      
! INITIALISATION DES VARIABLES
      call MeshVarInitialize(VMD, err)
            
! CONNECTION A LA QUADRATURE
      if(associated(QD))then 
         if(isQuadratureInitialized(QD))then 
            VMD%QD => QD
         else
            err = FAILURE()
            call WriteErrMessage(err, from, 'Element non initialise')
         endif
      else
         err = FAILURE()
         call WriteErrMessage(err, from, 'Element => NULL()')
      endif          

! JE LE MET EN PREMIER, CAR ON DOIT APPELER DES FONCTION
      VMD%INITIALIZED =.true.

! GESTION DE L'IMPRESSION DES MESSAGES D'ETATS
      message = .false.

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
      elNbNode = getVarElNbNode(VMD%ED, '',err)
      elNbFace = getElNbFace(VMD%ED, err)
!       elType   = getElType(VMD%ED, err)

! ATTENTION : DANS CE QUI SUIS, L'ORDRE D'APPEL DES FONCTIONS
! EST TRES IMPORTANT.  CHAQUE FONCTION PREPARE LES VARIABLES 
! NECESSAIRE A AL SUIVANTE.

! CHARGEMENT ET COMPLETION DES DONNEES DU MAILLAGE *.MESH
      open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
! VERIFICATION DE LA DIMENSION
      if(ReadDim(err) /= 3)then
         close(IOS_MESH)
         err = DIMENSION_ERR()
         call WriteErrMessage(err, 'meshInitialize3')
         return
      endif

! CHARGEMENT DE LA TABLE DE CONNECTIVITE GEOMETRIQUE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Chargement de la connectivite geometrique         |"
      call ReadConnect(VMD, err)
      if(err /= OK()) return

! ANALYSE DU MAILLAGE (CONSTRUCTION D'UNE TABLE DE RENUMEROTATION)
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Analyse de la connectivite geometrique            |"
      call ConnectAnalyse(VMD, err)
      if(err /= OK()) return

! RENUMEROTATION DES NOEUD SI NECESSAIRE
      if(VMD%isRenum)then
         if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Renumerotation de la connectivite geometrique     |"
      endif
      call ConnectRenum(VMD, err)
      if(err /= OK()) return

! CONSTRUCTION DES GRAPHES DU MAILLAGE
      allocate(VMD%EdgeGraph, stat=err)
      if(err==0) allocate(VMD%FaceGraph, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'CFDInitialize')
         return
      endif

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction du graphe des arretes                |"
      call BuildEdgeGraph(VMD, err)
      if(err /= 0) return

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction du graphe des faces                  |"
      call BuildFaceGraph(VMD, err)
      if(err /= OK()) return

! CONSTRUCTION DE LA LISTE DES ELEMENTS PARTAGEANT UN NOEUD DONNE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table noeud-elements           |"
      call BuildNodeElement(VMD, err)
      if(err /= OK()) return

! ALLOCATION DE LA LISTE DES VOISINS 
      allocate(VMD%neighbor(VMD%nbElement, elNbFace, 2), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'meshInitialize')
      endif

! CONSTRUCTION DE LA LISTE DES VOISINS 
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table des elements voisins     |"
      call BuildNeighbor(VMD%FaceGraph, VMD%neighbor, err)
      if(err /= OK()) return

! ATTRIBUTION DU NOMBRE DE NOEUDS UTILISES PAR VARIABLE 
! ICI, ON DEFINIT :
!      LE NOMBRE DE NOEUDS SUR LES ARRETES
!      LE NOMBRE DE NOEUDS SUR LES FACES
!      LE NOMBRE DE NOEUDS INTERIEURS
!      LE NOMBRE DE NOEUDS TOTAL
!      LE NOMBRE DE NOEUDS UTILISES PAR CHAQUE VARIABLE
      call SomeSetup(VMD, err)
      if(err /= OK()) return
      
! CHARGEMENT DE LA TABLE DES COORDONNEES GEOMETRIQUES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Chargement des coordonnees geometriques           |"
      call ReadNode(VMD, err)
      if(err /= OK()) return

! ON S'ARRANGE POUR QUE TOUS LES JACOBIENS SOIENT POSITIFS
! CALCUL DES JACOBIENS ET COMMUTATION DE 2 NOEUDS SI NECESSAIRE
! POUR EN ASSURER LA POSITIVITE.  IL EST IMPORTANT DE FAIRE 
! CETTE OPERATION AVANT LA COMPLETION DE LA TABLE DE CONNECTIVITE ET 
! DE LA TABLE DE CORRDONNEES.  SINON, ON VA SE RETROUVER AVEC DES 
! NOEUDS MAL NUMEROTES SUR LES ARRETES.
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Verification de la non-nullite des jacobiens      |"
      call JacobianVerify(VMD, err)
      if(err /= OK()) return

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table des elements de surface  |"
      call BuildSurfaceElement(VMD,err)

! COMPLETION DE LA TABLE DE CONNECTIVITE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Completion de la table de connectivite            |"
      call FillConnect(VMD, err)
      if(err /= OK()) return

! COMPLETION DE LA TABLE DES COORDONNEES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Completion de la table des coordonnees            |"
      call FillCoord(VMD, err)
      if(err /= OK()) return

! TAGAGE DES NOEUDS DE SURFACE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Attribution des codes noeuds                      |"
      call tagAll(VMD, err)

      if(err /= OK()) return

! INITIALISATION DES CONDITIONS PERIODIQUES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions periodiques         |"
      call PeriodicInitialize(VMD, isDG, err)
      
! INITIALISATION DES CONDITIONS DIRECTIONNELLES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions directionnelles     |"
      call DirCndInitialize(VMD, err)
! 
! INITIALISATION DES CONDITIONS DE FluxS
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions de debits           |"
      call DebitInitialize(VMD, err)
      
! INITIALISATION DES CONDITIONS DE FluxS
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions de courrants        |"
      call CurrentInitialize(VMD, err)

! CONSTRUCTION DES TABLES NUMER
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction des tables de numerotation           |"
      call AllocNumbrTbl(VMD, err)
      call buildNumbr(VMD, err)
      if(err /= OK()) return

! CONSTRUCTION DES TABLES NUMER POUR LES FLUX
      if(isDG)then
         if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction des tables de numerotation des flux  |"
         call AllocFluxTbl(VMD, ED, err)
         call FluxExtNode(VMD, ED, err)
! DESTRUCTION DE LA TABLE DES CDNS PERIODIQUES POUR DG
         if(associated(VMD%cdnPeriodicDG)) then 
           deallocate(VMD%cdnPeriodicDG)
           nullify(VMD%cdnPeriodicDG)
         endif
         if(associated(VMD%cdnPeriodicDGNod))then 
           deallocate(VMD%cdnPeriodicDGNod)
           nullify(VMD%cdnPeriodicDGNod)
         endif 
         if(err /= OK()) return
      endif

! DESTRUCTION DES GRAPHES, LEUR TRAVAIL EST TERMINE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Destruction des graphes                           |"

      call delEdgeGraph(VMD%EdgeGraph, err)
      if(err /= OK()) return 

      call delFaceGraph(VMD%FaceGraph, err)
      if(err /= OK()) return

! FIN DU CHARGEMENT ET COMPLETION DES DONNEES DU MAILLAGE (REVOIR CA)
      close(IOS_MESH)
      
      allocate(VMD%OptName(MAXOPTIONAL), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'VMDInitialize')
         return
      endif
      
      VMD%OptName        = ''
      VMD%nbOptDOF       = 0
      VMD%nbOpt          = 0

      err = OK()
      return
      end subroutine VirtMeshInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isVirtMeshInitialized(VMD)
      implicit none 
! ARGUMENT
      type(VirtMeshData), intent(in)            :: VMD

      isVirtMeshInitialized = VMD%INITIALIZED
      return
      end function isVirtMeshInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine VirtMeshFinalize(VMD, err)
      implicit none ! SUR LA COMPOSANTE W
! ARGUMENT
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. VMD%INITIALIZED)then 
         err = OK()
         return
      endif 

! DESALLOCATION
      if(associated(VMD%SurfElTag)) then 
         deallocate(VMD%SurfElTag)
         nullify(VMD%SurfElTag)
      endif 
      
      if(associated(VMD%connect)) then 
         deallocate(VMD%connect)
         nullify(VMD%connect)
      endif 

      if(associated(VMD%elChecked)) then 
         deallocate(VMD%elChecked)
         nullify(VMD%elChecked)
      endif
      
      if(associated(VMD%ElTag)) then 
         deallocate(VMD%ElTag)
         nullify(VMD%ElTag)
      endif
 
      if(associated(VMD%coord)) then 
         deallocate(VMD%coord)
         nullify(VMD%coord)
      endif 
      
      if(associated(VMD%nodeTag)) then 
         deallocate(VMD%nodeTag)
         nullify(VMD%nodeTag)
      endif 
 
      if(associated(VMD%nbNodeTag)) then 
         deallocate(VMD%nbNodeTag)
         nullify(VMD%nbNodeTag)
      endif 
 
      if(associated(VMD%EdgeTag)) then 
         deallocate(VMD%EdgeTag)
         nullify(VMD%EdgeTag)
      endif 
      
      if(associated(VMD%nbEdgeTag)) then 
         deallocate(VMD%nbEdgeTag)
         nullify(VMD%nbEdgeTag)
      endif 
      
      if(associated(VMD%FaceTag)) then 
         deallocate(VMD%FaceTag)
         nullify(VMD%FaceTag)
      endif 
 
      if(associated(VMD%nbFaceTag)) then 
         deallocate(VMD%nbFaceTag)
         nullify(VMD%nbFaceTag)
      endif 
      
      if(associated(VMD%renum)) then 
         deallocate(VMD%renum)
         nullify(VMD%renum)
      endif 
      
      call MeshVarFinalize(VMD,err)

      if(associated(VMD%neighbor)) then 
         deallocate(VMD%neighbor)
         nullify(VMD%neighbor)
      endif

      if(associated(VMD%nodePtr)) then 
         deallocate(VMD%nodePtr)
         nullify(VMD%nodePtr)
      endif

      if(associated(VMD%elementList)) then 
         deallocate(VMD%elementList)
         nullify(VMD%elementList)
      endif
      
      if(associated(VMD%Dnumbr)) then 
         deallocate(VMD%Dnumbr)
         nullify(VMD%Dnumbr)
      endif
      
      if(associated(VMD%DirCndCoord)) then 
         deallocate(VMD%DirCndCoord)
         nullify(VMD%DirCndCoord)
      endif
      
      if(associated(VMD%DirCndNormal)) then 
         deallocate(VMD%DirCndNormal)
         nullify(VMD%DirCndNormal)
      endif

      if(associated(VMD%DirCndTag)) then 
         deallocate(VMD%DirCndTag)
         nullify(VMD%DirCndTag)
      endif

      if(associated(VMD%DirCndNodeNb)) then 
         deallocate(VMD%DirCndNodeNb)
         nullify(VMD%DirCndNodeNb)
      endif 
      
      if(associated(VMD%FrictionData)) then 
         deallocate(VMD%FrictionData)
         nullify(VMD%FrictionData)
      endif
      
      if(associated(VMD%FrictionDOF)) then 
         deallocate(VMD%FrictionDOF)
         nullify(VMD%FrictionDOF)
      endif
      
      if(associated(VMD%QNumbr)) then 
         deallocate(VMD%QNumbr)
         nullify(VMD%QNumbr)
      endif
      
      if(associated(VMD%QData)) then 
         deallocate(VMD%QData)
         nullify(VMD%QData)
      endif
      
      if(associated(VMD%QFlag)) then 
         deallocate(VMD%QFlag)
         nullify(VMD%QFlag)
      endif

      if(associated(VMD%INumbr)) then 
         deallocate(VMD%INumbr)
         nullify(VMD%INumbr)
      endif
      
      if(associated(VMD%IData)) then 
         deallocate(VMD%IData)
         nullify(VMD%IData)
      endif
      
      if(associated(VMD%IFlag)) then 
         deallocate(VMD%IFlag)
         nullify(VMD%IFlag)
      endif
      
      if(associated(VMD%EdgeVert)) then 
         deallocate(VMD%EdgeVert)
         nullify(VMD%EdgeVert)
      endif
      
      if(associated(VMD%FaceVert)) then 
         deallocate(VMD%FaceVert)
         nullify(VMD%FaceVert)
      endif
      
      if(associated(VMD%EdgeGraph))then 
         deallocate(VMD%EdgeGraph)
         nullify(VMD%EdgeGraph)
      endif
      
      if(associated(VMD%FaceGraph))then 
         deallocate(VMD%FaceGraph)
         nullify(VMD%FaceGraph)
      endif
      
      if(associated(VMD%MergedNode)) then 
         deallocate(VMD%MergedNode)
         nullify(VMD%MergedNode)
      endif
      
      if(associated(VMD%MergedVect)) then 
         deallocate(VMD%MergedVect)
         nullify(VMD%MergedVect)
      endif
      
      if(associated(VMD%OptName)) then 
         deallocate(VMD%OptName)
         nullify(VMD%OptName)
      endif
      
      if(associated(VMD%FT%faceNumP))  deallocate(VMD%FT%faceNumP)
      if(associated(VMD%FT%ElNumP))    deallocate(VMD%FT%ElNumP)

      if(associated(VMD%FT%faceNumV))  deallocate(VMD%FT%faceNumV)
      if(associated(VMD%FT%ElNumV))    deallocate(VMD%FT%ElNumV)

      if(associated(VMD%TagFace)) deallocate(VMD%TagFace)
            
      VMD%nbOptDOF       = 0
      VMD%nbOpt          = 0
      
      nullify(VMD%ED)
      nullify(VMD%QD)
      
      VMD%INITIALIZED = .false.

      err = OK()
      return 
      end subroutine VirtMeshFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      integer function ReadDim(err)
      implicit none 
! ARGUMENT(S)
      integer, intent(out)                      :: err 

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''
      integer                                   :: i            = 0

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      rewind(IOS_MESH)
      do i = 1, 3 
         read(IOS_MESH,*) buffer
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR() 
            call WriteErrMessage(err, 'ReadDim')
            return
         endif 
      enddo 

      if(trim(buffer) == 'Vertices')then
         rewind(IOS_MESH)
         read(IOS_MESH,*) buffer
         read(IOS_MESH,*) buffer, ReadDim
      else
         rewind(IOS_MESH)
         read(IOS_MESH,*) buffer
         read(IOS_MESH,*) buffer
         read(IOS_MESH,*) ReadDim
      endif

      err = OK()
      return
      end function ReadDim
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReadNode(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

      integer                                   :: i            = 0
      integer                                   :: nbGeoNode    = 0
      double precision, dimension(3)            :: coord        = 0.0d0

! ATTENTION, IL FAUT CHARGER ET CORRIGER LA CONNECTIVITE
! AINSI QU'EFFECTUER LA CONSTRUCTION DES GRAPHES AVANT.
! ALLOCATION DE LA TABLE COORD     
      allocate(VMD%coord(3,VMD%nbNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'ReadNode')
         return
      endif

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Vertices')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'ReadNode')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Vertices') then
         read(IOS_MESH,*) nbGeoNode
      endif

! ACQUISIITON DE LA LISTE DES NOUEDS GEOMETRIQUES
      do i=1, nbGeoNode
         read(IOS_MESH,*) coord(:)
         if(VMD%renum(i) /= 0)then
            VMD%coord(:,VMD%renum(i)) = coord(:)
         endif
      enddo

      err = OK()
      return
      end subroutine ReadNode
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReadPartition(MD, VMD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)             :: MD
      type(VirtMeshData), intent(in)            :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''
      integer                                   :: i            = 0
      
! CORPS DE LA FONCTION
      open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'epart')
         read(IOS_MESH,*) buffer
      enddo 
      
! ACQUISIITON DE LA LISTE DE PARTITIONNEMENT DES ELEMENTS
      do i=1, VMD%nbElement
         read(IOS_MESH,*) MD%EPART(i)
         MD%EPART(i) = MD%EPART(i) + 1
      enddo 
      
! ACQUISIITON DE LA LISTE DE PARTITIONNEMENT DES NOEUDS GEOMETRIQUES      
      read(IOS_MESH,*) buffer
      do i=1, VMD%nbGeoNode
         read(IOS_MESH,*) MD%NPART(i)
         MD%NPART(i) = MD%NPART(i) + 1
      enddo 
      
      close(IOS_MESH)
      err = OK()
      end subroutine ReadPartition
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNbGeoNodeFromFile(err)
      implicit none 
! ARGUMENT(S)
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

! ACQUISITION DU NOBBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Vertices')
         if(trim(buffer) == 'End') then
            getNbGeoNodeFromFile = 0
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'getNbGeoNodeFromFile')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Vertices') then
         read(IOS_MESH,*) getNbGeoNodeFromFile
      endif

      return
      end function getNbGeoNodeFromFile
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ReadConnect(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''

      integer                                   :: i            = 0 
      integer                                   :: nbElNode     = 0
      integer                                   :: nbElVect     = 0
      integer                                   :: nbElVert     = 0
      integer                                   :: nbElDNode    = 0
      integer                                   :: nbElDVect    = 0 

! INITIALISATION
! ON RECCUPERE LES CARACTERISTIQUES DE L'ELEMENT DE REFERENCE
      nbElNode = GetVarElNbNode(VMD%ED, '',err)
      nbElVect = getVarElNbVect(VMD%ED, '', err)
      nbElVert = getElNbVert(VMD%ED, err)
      nbElDNode= GetVarElNbDNode(VMD%ED, '',err)
      nbElDVect= getVarElNbDVect(VMD%ED, '', err)

! RECHERCHE ET ACQUISITION DE LA DIMENSION ET DU NOMBRE D'ELEMENT
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Tetrahedra')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'ReadConnect')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Tetrahedra') then
         read(IOS_MESH,*) VMD%nbElement
      endif

! ALLOCATION DE LA TABLE CONNECT
      allocate(VMD%connect(nbElNode+nbElVect+nbElDNode+nbElDVect, 
     &        VMD%nbElement), stat = err)
      if(err == 0) allocate(VMD%elChecked(VMD%nbElement), stat = err)
      if(err==0) allocate(VMD%ElTag(VMD%nbElement), stat = err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'ReadConnect')
         return 
      endif

! ACQUISITION DE LA CONECTIVITE DES Element
      do i=1, VMD%nbElement
         read(IOS_MESH,*) VMD%connect(1:nbElVert,i), VMD%ElTag(i)
!          if(VMD%NbElTag < VMD%ElTag(i)) VMD%NbElTag=VMD%ElTag(i)
      enddo

      err = OK()
      return
      end subroutine ReadConnect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConnectAnalyse(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE()
      integer                                   :: nbVert       = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: newNum       = 0
      integer                                   :: nbGeoNode    = 0

! ACQUISITION DU NOMBRE DE NOEUDS GEOMETRIQUES
      nbGeoNode = getNbGeoNodeFromFile(err)
      if(err /= 0) return

! ALLOCATION
      allocate(VMD%renum(nbGeoNode), stat = err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'ConnectAnalyse')
      endif 

      call IZEROS(nbGeoNode, VMD%renum)

! ANALYSE DU TABLEAU DE CONNECTIVITE, ELIMINATION DES NOEUDS
! INUTILISES ET RENUMEROTATION DES NOEUDS RESTANT (SI NECESSAIRE)

! ACQUISITION DU NOMBRE DE SOMMETS DE L'ELEMENT DE REFERENCE UTILISE
      nbVert   = getElNbVert(VMD%ED, err)

! ANALYSE
! VERIFICATION DES NOEUDS UTILISES
      do i = 1, VMD%nbElement
         do j = 1, nbVert
            VMD%renum(VMD%connect(j,i)) = 1
         enddo
      enddo 

! VERIFICATION DE LA NUMEROTATION 
      newNum = 0
      do i =1, nbGeoNode
         if(VMD%renum(i) /= 0)then
            newNum = newNum+1
            VMD%renum(i) = newNum

         else
            VMD%isRenum = .true.
         endif
      enddo

! ATTRIBUTION DU NOMBRE DE NOEUD GEOMETRIQUE
      if(VMD%isRenum)then
         VMD%nbGeoNode = newNum
      else
         VMD%nbGeoNode = nbGeoNode
      endif

      err = OK()
      return
      end subroutine ConnectAnalyse
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ConnectRenum(VMD, err)
      implicit none
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE()
      integer                                   :: nbVert       = 0
      integer                                   :: i            = 0
      integer                                   :: j            = 0

! ACQUISITION DU NOMBRE DE SOMMETS DE L'ELEMENT DE REFERENCE UTILISE
      nbVert   = getElNbVert(VMD%ED, err)

! RENUMEROTATION DE LA CONNECTIVITE
      if(VMD%isRenum)then
         do i = 1, VMD%nbElement
            do j = 1, nbVert
               VMD%connect(j,i) = VMD%renum(VMD%connect(j,i))
            enddo
         enddo
      endif

      err = OK()
      return
      end subroutine ConnectRenum
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FillConnect(VMD, err)
      implicit none 
! ARGUMENT
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: elNbVert     = 0

      integer                                   :: elNbEdgeNode = 0 
      integer                                   :: EdgeId       = 0
      integer                                   :: EdgeVectId   = 0
      integer, dimension(:,:), pointer          :: elEdgeGraph  =>NULL()
      integer                                   :: elNbEdge     = 0

      integer                                   :: elNbFaceNode = 0
      integer                                   :: FaceId       = 0
      integer                                   :: FaceVectId   = 0
      integer, dimension(:,:), pointer          :: elFaceGraph  =>NULL()
      integer                                   :: elNbFace     = 0
      integer                                   :: elNbFaceVert = 0

      integer                                   :: elNbIntNode  = 0

      integer                                   :: vert1        = 0
      integer                                   :: vert2        = 0
      integer, dimension(3)                     :: vert         = 0 
      
      integer                                   :: elNbEdgeVect = 0
      integer                                   :: elNbFaceVect = 0

      integer                                   :: elNbVertDNode= 0
      integer                                   :: elNbEdgeDNode= 0
      integer                                   :: elNbFaceDNode= 0
      integer                                   :: elNbIntDNode = 0
      
      integer                                   :: elNbEdgeDVect= 0

      integer                                   :: EdgeNodeOffset = 0
      integer                                   :: FaceNodeOffset = 0
      integer                                   :: IntNodeOffset  = 0      
      integer                                   :: EdgeVectOffset = 0
      integer                                   :: FaceVectOffset = 0

      integer                                   :: elEdgeNodeOffset = 0
      integer                                   :: elFaceNodeOffset = 0
      integer                                   :: elIntNodeOffset  = 0
      integer                                   :: elEdgeVectOffset = 0
      integer                                   :: elFaceVectOffset = 0      

      integer                                   :: GeoDNodeOffset  = 0
      integer                                   :: EdgeDNodeOffset = 0
      integer                                   :: FaceDNodeOffset = 0
      integer                                   :: IntDNodeOffset  = 0      

      integer                                   :: elGeoDNodeOffset  = 0
      integer                                   :: elEdgeDNodeOffset = 0
      integer                                   :: elFaceDNodeOffset = 0
      integer                                   :: elIntDNodeOffset  = 0

      integer                                   :: elEdgeDVectOffset = 0

      integer                                   :: EdgeNodeId  = 0
      integer                                   :: FaceNodeId  = 0
      integer                                   :: intNodeNum  = 0
      integer                                   :: GeoNodeId   = 0

      integer                                   :: rank 

! ACQUISITION DU RANG 
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)

! ALLOCATION 
      allocate(VMD%EdgeVert(2, VMD%nbEdge), stat=err)
      if(err==0) allocate(VMD%FaceVert(3,VMD%nbFace), stat=err)
      if(err/=0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'FillConnect')
         return
      endif 
      VMD%EdgeVert(1,:) = 0
      VMD%FaceVert(1,:) = 0

! RECUPERATION D'INFORMATION SUR L'ELEMENT DE REFERENCE
      elNbEdgeNode = getElVarNbEdgeNode(VMD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(VMD%ED, '', err)
      elNbIntNode  = getElVarNbIntNode(VMD%ED, '', err)
      
      elNbEdgeVect = getElVarNbEdgeVect(VMD%ED, '', err)
      elNbFaceVect = getElVarNbFaceVect(VMD%ED, '', err)

      elNbVert     = getElNbVert(VMD%ED, err)
      elNbFaceVert = getElNbFaceVert(VMD%ED, err)

      elNbEdge     = getElNbEdge(VMD%ED, err)
      elNbFace     = getElNbFace(VMD%ED, err)

      elNbVertDNode = getElVarNbVertDNode(VMD%ED, '', err)
      elNbEdgeDNode = getElVarNbEdgeDNode(VMD%ED, '', err)
      elNbFaceDNode = getElVarNbFaceDNode(VMD%ED, '', err)
      elNbIntDNode  = getElVarNbIntDNode(VMD%ED, '', err)
      
      elNbEdgeDVect = getElVarNbEdgeDVect(VMD%ED, '', err) !

      call getElEdgeGraph(VMD%ED, elEdgeGraph,err)
      call getElFaceGraph(VMD%ED, elFaceGraph,err)

! AJOUT DES NOEUDS A DANS CONNECT
!     NOTE : LES NOEUDS ET VECTS SONT DANS DES TABLES DIFFERENTES (MEING)
      EdgeNodeOffset   = VMD%nbGeoNode
      FaceNodeOffset   = EdgeNodeOffset+VMD%nbEdgeNode
      IntNodeOffset    = FaceNodeOffset+VMD%nbFaceNode

      EdgeVectOffset   = 0
      FaceVectOffset   = EdgeVectOffset+VMD%nbEdgeVect

      GeoDNodeOffset   = 0
      EdgeDNodeOffset  = GeoDNodeOffset+VMD%nbGeoDNode
      FaceDNodeOffset  = EdgeDNodeOffset+ VMD%nbEdgeDNode
      IntDNodeOffset   = FaceDNodeOffset+ VMD%nbFaceDNode

      elEdgeNodeOffset = elNbVert
      elFaceNodeOffset = elEdgeNodeOffset+elNbEdgeNode*elNbEdge
      elIntNodeOffset  = elFaceNodeOffset+elNbFaceNode*elNbFace
      
      elEdgeVectOffset = elIntNodeOffset +elNbIntNode
      elFaceVectOffset = elEdgeVectOffset+elNbEdgeVect*elNbEdge

      elGeoDNodeOffset = elFaceVectOffset+elNbFaceVect*elNbFace
      elEdgeDNodeOffset= elGeoDNodeOffset+elNbVertDNode*elNbVert!elNbVert
      elFaceDNodeOffset= elEdgeDNodeOffset+ elNbEdgeDNode
      elIntDNodeOffset = elFaceDNodeOffset+ elNbFaceDNode
      elEdgeDVectOffset= elIntDNodeOffset + elNbIntDNode

      intNodeNum   = 0

      do i=1, VMD%nbElement
         
! LES NOEUDS ET LES VECTEURS SUR LES ARRETES
         if(elNbEdgeNode +elNbEdgeVect > 0)then
            do j = 1, elNbEdge
	            vert1  = VMD%connect(elEdgeGraph(1,j),i)
               vert2  = VMD%connect(elEdgeGraph(2,j),i)
               EdgeId = getGraphEdgeId(VMD%EdgeGraph, vert1, vert2, err)
! LES NOEUDS
               if(elNbEdgeNode > 0)then
                  do k = 1, elNbEdgeNode
                     m = elEdgeNodeOffset+(j-1)*elNbEdgeNode+k
                     EdgeNodeId = EdgeNodeOffset
     &                         +(EdgeId-1)*elNbEdgeNode+k
                     VMD%connect(m,i) = EdgeNodeId
                  enddo
               endif 
! LES VECTEURS               
               if(elNbEdgeVect > 0)then
                  do k = 1, elNbEdgeVect
                     m = elEdgeVectOffset+(j-1)*elNbEdgeVect+k
                     EdgeVectId = EdgeVectOffset
     &                         +(EdgeId-1)*elNbEdgeVect+k
                     VMD%connect(m,i) = EdgeVectId
                     
                     if(VMD%EdgeVert(1,EdgeVectId) == 0)then 
                        VMD%EdgeVert(:,EdgeVectId) = (/vert1,vert2/)
                        if(vert1 > vert2)then
                           VMD%EdgeVert(:,EdgeVectId) = (/vert2,vert1/)
                        endif
                     endif
                  enddo
               endif
            enddo
         endif

! LES NOEUDS ET LES VECTEURS SUR LES FACES
         if(elNbFaceNode+elNbFaceVect > 0 )then
            do j = 1, elNbFace
               vert(1:3) = VMD%connect(elFaceGraph(1:3,j),i)            
               FaceId = getGraphFaceId
     &         (
     &         VMD%FaceGraph, vert(1:3), err
     &         )
! LES NOEUDS
               if(elNbFaceNode > 0)then
                  do k = 1, elNbFaceNode
                     m = elFaceNodeOffset+(j-1)*elNbFaceNode+k
                     FaceNodeId = FaceNodeOffset
     &                         +(FaceId-1)*elNbFaceNode+k
                     VMD%connect(m,i) = FaceNodeId
                  enddo
               endif
! LES VECTEURS
               if(elNbFaceVect > 0)then
                  do k = 1, elNbFaceVect
                     m = elFaceVectOffset+(j-1)*elNbFaceVect+k
                     FaceVectId = FaceVectOffset
     &                         +(FaceId-1)*elNbFaceVect+k
                     VMD%connect(m,i) = FaceVectId
                     
                     if(VMD%FaceVert(1,FaceVectId) == 0)then
                        VMD%FaceVert(:,FaceVectId) = 
     &                  VMD%connect(elFaceGraph(:,j),i)
                     endif
                  enddo
               endif
            enddo
         endif
         
! LES NOEUDS INTERIEURS
         if(elNbIntNode > 0)then
            do j = 1, elNbIntNode
               m          = elIntNodeOffset+j
               intNodeNum = (j-1)*VMD%nbElement+i
               VMD%connect(m,i) = IntNodeOffset+intNodeNum
            enddo
         endif
! LES NOEUDS GEO ASSEMBLES DE FACON DISCONTINUE
         if(elNbVertDNode > 0)then
            do k = 1, elNbVertDNode*elNbVert 
! parce que on les numerote comme un a la suite de l autre pour un meme element
               m = elGeoDNodeOffset+k
               GeoNodeId = (i-1)*elNbVertDNode*elNbVert+k 
               VMD%connect(m,i) = GeoNodeId 
            enddo
         endif
! LES NOEUDS SUR LES EDGES ASSEMBLES DE FACON DISCONTINUE
         if(elNbEdgeDNode > 0)then
               do k = 1, elNbEdgeDNode*elNbEdge
                  m = elEdgeDNodeOffset+k
                  EdgeNodeId = EdgeDNodeOffset
     &                      +(i-1)*elNbEdgeDNode*elNbEdge+k
                  VMD%connect(m,i) = EdgeNodeId
               enddo
         endif 

! LES NOEUDS SUR LES EDGES ASSEMBLES DE FACON DISCONTINUE
         if(elNbFaceDNode > 0)then
            do j = 1, elNbFace
               vert(1:3) = VMD%connect(elFaceGraph(1:3,j),i)            
               FaceId = getGraphFaceId
     &         (
     &         VMD%FaceGraph, vert(1:3), err
     &         )
               do k = 1, elNbFaceDNode
                  m = elFaceDNodeOffset+(j-1)*elNbFaceDNode+k
                  FaceNodeId = FaceDNodeOffset
     &                      +(FaceId-1)*elNbFaceDNode+k
                  VMD%connect(m,i) = FaceNodeId
               enddo
            enddo
         endif
! LES NOEUDS INTERIEURS ASSEMBLES DE FACON DISCONTINUE
         if(elNbIntDNode > 0)then
            intNodeNum = 0
            do j = 1, elNbIntDNode
               m          = elIntDNodeOffset+j
               intNodeNum = intNodeNum+1
               VMD%connect(m,i) = IntDNodeOffset+intNodeNum
            enddo
         endif
! LES VECTEURS EDGES ASSEMBLES DE FACON DISCONTINUE
         if(elNbEdgeDVect > 0)then
            do k = 1, elNbEdgeDVect*elNbEdge
! parce que on les numerote comme un a la suite de l autre pour 
! un meme element
               m = elEdgeDVectOffset + k
               EdgeVectId = (i-1)*elNbEdgeDVect*elNbEdge+k 
               VMD%connect(m,i) = EdgeVectId 
            enddo
         endif
      enddo 

!       do j = 1,VMD%nbElement 
!       write(911+rank,*) VMD%connect(1,j),VMD%connect(2,j),
!      & VMD%connect(3,j),
!      &VMD%connect(4,j),VMD%connect(5,j),VMD%connect(6,j),
!      &VMD%connect(7,j),VMD%connect(8,j),VMD%connect(9,j),
!      & VMD%connect(10,j)
!       enddo
      nullify(elEdgeGraph)
      nullify(elFaceGraph)

      err = OK()
      return
      end subroutine FillConnect
!======================================================================!
!                                                                      !
!======================================================================!
! NOTE : EN THEORIE, LES COORDONNEES GEOMETRIQUES SONT SUFFISANTES.
!        TOUTEFOIS, ICI, JE LES METS TOUTES. C'EST SEULEMENT POUR 
!        DES RAISONS D'IMPRESSION. 
      subroutine FillCoord(VMD, err)
      implicit none 
! ARGUMENT
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0
      integer                                   :: elNbVert     = 0
      integer                                   :: elNbNode     = 0
      integer                                   :: elNbDNode    = 0
      integer                                   :: elNbTotNode  = 0
      integer                                   :: elNbVect     = 0 
      integer                                   :: offSet       = 0
      integer                                   :: idum         = 0
      
      double precision, dimension(3,8)          :: elVert       = 0
      double precision, dimension(:,:), pointer :: elCoord      =>NULL()

      logical, dimension(:), pointer            :: toFill       =>NULL()

! VERIFICATION
      if(VMD%nbGeoNode >= VMD%nbNode)then
         err = OK()
         return
      endif

! ALLOCATION

      allocate(toFill(VMD%nbNode), stat = err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'FillCoord')
      endif 

! INITIALISATION
      toFill(1:VMD%nbGeoNode)           = .false.
      toFill(VMD%nbGeoNode+1:VMD%nbNode) = .true.

! RECUPERATION D'INFORMATION SUR L'ELEMENT DE REFERENCE
      elNbVert = getElNbVert(VMD%ED, err)
      elNbNode = getVarElNbNode(VMD%ED, '', err)
      elNbDNode= getVarElNbDNode(VMD%ED, '', err)
      elNbVect = getVarElNbVect(VMD%ED, '', err)
      elNbTotNode = elNbNode+elNbVect+elNbDNode
      offSet = elNbNode + elNbVect 
      call getElCoord(VMD%ED, elCoord,err)

! AJOUT DES NOEUDS A DANS COORD
      do i=1, VMD%nbElement
         do j = elNbVert+1, elNbTotNode
! ON EVITE LES DDLS VECTORIELS 
            if(j <= elNbNode .or. j > offSet)then 
               m = VMD%connect(j,i)
               if(j>offSet) m = m+VMD%nbNode - elNbDNode*VMD%nbElement 
               do k = 1, elNbVert
                  elVert(1:3,k) = VMD%coord(1:3,VMD%connect(k,i))
               enddo

               if(toFill(m))then
                  idum = j 
! ON PREND EN COMPTE LES DDLS VECTORIELS S'IL Y EN A 
                  if(j>offSet) idum = j - elNbVect 
                  call el2ElK
     &            (
     &         elCoord(:,idum),elVert(1:3,1:elNbVert),VMD%coord(:,m),err
     &            )
                  toFill(m) = .false.
               endif
            endif
         enddo
      enddo 

      nullify(elCoord)

! DESALLOCATION
      deallocate(toFill)
      nullify(toFill)

      err = OK()
      return
      end subroutine FillCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine PeriodicInitialize(VMD,isDG,err)
      implicit none 
! ARGUMENT
      type(VirtMeshData), intent(inout)         :: VMD
      logical, intent(in)                       :: isDG 
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: n
      integer                                   :: m
      integer                                   :: l
      integer                                   :: nx 
      integer                                   :: nxt
      integer                                   :: idum

      integer, dimension(3)                     :: vert
      integer                                   :: tag0
      integer                                   :: tag
      integer                                   :: flag
      integer                                   :: el
      integer                                   :: elx
      integer                                   :: elxt
      integer, dimension(4)                     :: elxElxtVert
      integer, dimension(6)                     :: elxElxtEdge
      integer, dimension(4)                     :: elxElxtFace
      integer, dimension(32)                    :: stack 
      integer                                   :: top
      integer, dimension(3)                     :: vertElx
      integer, dimension(3)                     :: vertElxt

      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: xt
      double precision, dimension(3)            :: dx
      logical                                   :: notFound
      
      integer                                   :: newNbNode
      integer                                   :: newNbVect

      logical, dimension(:), pointer            :: unused       =>NULL()
      double precision, parameter               :: distTol = 1.0d-6
      
      integer, dimension(:,:), pointer          :: NodeToMerge => NULL()
      integer, dimension(:,:), pointer          :: VectToMerge => NULL()
      
      integer, dimension(:,:), pointer          :: elEdgeGraph
      integer, dimension(:,:), pointer          :: elFaceGraph
      integer                                   :: elNbFace     = 0
      integer                                   :: elNbEdge     = 0
      integer                                   :: elNbNode     = 0

      
      integer                                   :: elNbEdgeNode = 0 

      integer                                   :: elNbVert     = 0

      integer                                   :: elNbFaceNode = 0
      integer                                   :: elNbFaceVert = 0

      integer                                   :: elNbIntNode  = 0

      integer                                   :: elNbEdgeVect = 0
      integer                                   :: elNbFaceVect = 0

      integer                                   :: elEdgeNodeOffset = 0
      integer                                   :: elFaceNodeOffset = 0
      integer                                   :: elIntNodeOffset  = 0
      integer                                   :: elEdgeVectOffset = 0
      integer                                   :: elFaceVectOffset = 0        

! RECUPERATION DES DONNEES NECESSAIRES DANS ELEMENT
      elNbEdgeNode = getElVarNbEdgeNode(VMD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(VMD%ED, '', err)
      elNbIntNode  = getElVarNbIntNode(VMD%ED, '', err)
      
      elNbEdgeVect = getElVarNbEdgeVect(VMD%ED, '', err)
      elNbFaceVect = getElVarNbFaceVect(VMD%ED, '', err)

      elNbVert     = getElNbVert(VMD%ED, err)
      elNbFaceVert = getElNbFaceVert(VMD%ED, err)

      elNbEdge     = getElNbEdge(VMD%ED, err)
      elNbFace     = getElNbFace(VMD%ED, err)
      elNbNode     = getVarElNbNode(VMD%ED,'',err)

      call getElEdgeGraph(VMD%ED, elEdgeGraph,err)
      call getElFaceGraph(VMD%ED, elFaceGraph,err)

! NAVIGATION DANS CONNECT
      elEdgeNodeOffset = elNbVert
      elFaceNodeOffset = elEdgeNodeOffset+elNbEdgeNode*elNbEdge
      elIntNodeOffset  = elFaceNodeOffset+elNbFaceNode*elNbFace
      
      elEdgeVectOffset = elIntNodeOffset +elNbIntNode
      elFaceVectOffset = elEdgeVectOffset+elNbEdgeVect*elNbEdge

! INITIALISATION
!       VMD%isPerCnd = .false.

      flag = 0 
      x = 0.0d0

! ALLOCATIONS
! NOTE : TOUTES LES ALLOCATIONS SONT SURESTIMEES
      allocate(NodeToMerge(4,VMD%nbNode+1), stat=err)
      if(err==0) allocate(unused(MAX(VMD%nbNode,VMD%nbVect)+1),stat=err)
      if(err==0) allocate(VectToMerge(3,VMD%nbVect+1))  
      if(err==0) allocate(VMD%MergedNode(VMD%nbNode+1))
      if(err==0) allocate(VMD%MergedVect(VMD%nbVect+1))
      if(isDG)then 
        if(err==0) 
     &    allocate(
     &      VMD%cdnPeriodicDG(VMD%nbElement,elNbFace,2), stat=err)
        if(err==0) 
     &    allocate(
     &     VMD%cdnPeriodicDGNod(VMD%nbNode,elNbFace,MAXELTAG), !VMD%NbElTag),
     &     stat=err)
      endif 
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'PeriodicInitialize')
         return
      endif
      
! Initialisation
      do i = 1, VMD%nbNode
         VMD%MergedNode(i) = i
         NodeToMerge(:,i) = 0
      enddo 
      
      do i = 1, VMD%nbVect
         VMD%MergedVect(i) = i
         VectToMerge(:,i) = 0
      enddo

      if(isDG)then 
        do i = 1, elNbFace 
           call IZEROS(VMD%nbElement, VMD%cdnPeriodicDG(:,i,1))
           call IZEROS(VMD%nbElement, VMD%cdnPeriodicDG(:,i,2))
           do j = 1, MAXELTAG!VMD%NbElTag
              call IZEROS(VMD%nbNode, VMD%cdnPeriodicDGNod(:,i,j))
           enddo 
        enddo 
      endif 
      
! ACQUISITION DES DONNEES POUR LES CONTRAINTES DIRECTIONNELLES
! FORMAT DE DIRCNDDATA:
! INDICE SOMMET1 SOMMET2 SOMMET3 / NUMERO DE ELEMENT / TAG
! L'INDICE DES SOMMETS REFERE A LA TABLE DES COORDONNEES
      el = 1
      do i = 1 , VMD%nbSurfEL
         vert(1:3) = VMD%SurfElTag(1:3,i)
         elx       = VMD%SurfElTag(4,i)
         tag0      = VMD%SurfElTag(5,i)

         x = VMD%coord(:,vert(1))
     &    +VMD%coord(:,vert(2))
     &    +VMD%coord(:,vert(3))

         x = x/3.0d0
   
         call PeriodicCondition(tag0, x, xt, flag)

         if(flag > 0)then
            VMD%isPeriodic = .true.
! IDENTIFICATION DE L'ELEMENT CONTENANT LES POINTS "PERIODIQUES"
            elxt = VirtMeshPointLocalize(VMD, xt, el, err)
            el   = elxt
            if(elxt == 0)then
               err = DOMAIN_ERR()
               call WriteErrMessage(err, 'PeriodicInitialize')
               stop
            endif

! ASSOCIATION DES SOMMETS
            vertElx     = 0
            vertElxt    = 0
            elxElxtVert = 0
            do k = 1, elNbVert
               x = VMD%coord(:,VMD%connect(k,elx))
               call PeriodicCondition(tag0, x, xt, flag) 
               
               j = 0
               notFound = .true.               
               do while(notFound .and. j < elNbVert)
                  j = j+1
                  dx = xt - VMD%coord(:,VMD%connect(j,elxt))              
                  if(MAXVAL(ABS(dx))<distTol) then
                     elxElxtVert(k)=j
                     notFound = .false.
                  endif
               enddo

               j = 0
               notFound = .true.               
               do while(notFound .and. j < 3)
                  j = j+1
                  dx = x - VMD%coord(:,vert(j))
                  if(MAXVAL(ABS(dx))<distTol) notFound = .false.
               enddo
               if(notFound) elxElxtVert(k) = 0              
            enddo 
            
! ASSOCIATION DES ARRETES
            vertElx     = 0
            vertElxt    = 0
            elxElxtEdge = 0
            
            do k = 1, elNbEdge
               vertElx(1)  = elEdgeGraph(1,k)
               vertElx(2)  = elEdgeGraph(2,k)
               
               vertElxt(1) = elxElxtVert(vertElx(1))
               vertElxt(2) = elxElxtVert(vertElx(2))
               
               if(MIN(vertElxt(1),vertElxt(2))>0)then
                  if(vertElxt(1) > vertElxt(2))then
                     idum = vertElxt(2)
                     vertElxt(2) = vertElxt(1)
                     vertElxt(1) = idum
                  endif
                  
                  j = 0
                  notFound = .true.
                  
                  do while(notFound .and. j < elNbEdge)
                     j = j+1
                     if(vertElxt(1) == elEdgeGraph(1,j) .and.
     &                  vertElxt(2) == elEdgeGraph(2,j))then 
                        elxElxtEdge(k) = j
                        notFound = .false.
                     endif
                  enddo
               endif
            enddo
            
! ASSOCIATION DES FACES
            vertElx     = 0
            vertElxt    = 0
            elxElxtFace = 0
            
            do k = 1, 4
               vertElx(1)  = elFaceGraph(1,k)
               vertElx(2)  = elFaceGraph(2,k)
               vertElx(3)  = elFaceGraph(3,k)
               
               vertElxt(1) = elxElxtVert(vertElx(1))
               vertElxt(2) = elxElxtVert(vertElx(2))
               vertElxt(3) = elxElxtVert(vertElx(3))
               
               if(MINVAL(vertElxt(1:3))>0)then
                  call iqsort(vertElxt, 1, 3)
                  
                  j = 0
                  notFound = .true.
                  
                  do while(notFound .and. j < 4)
                     j = j+1
                     if(vertElxt(1) == elFaceGraph(1,j) .and.
     &                  vertElxt(2) == elFaceGraph(2,j) .and.
     &                  vertElxt(3) == elFaceGraph(3,j))then 
                        elxElxtFace(k) = j
                        if(isDG)then 
                          VMD%cdnPeriodicDG(elx,k,1)  = elxt  
                          VMD%cdnPeriodicDG(elxt,j,1) = elx
                          VMD%cdnPeriodicDG(elx,k,2)  = tag0  
                          VMD%cdnPeriodicDG(elxt,j,2) = tag0
                          vertElxt(1) = elxElxtVert(vertElx(1))
                          nx = VMD%connect(vertElx(1),elx)
                          nxt= VMD%connect(vertElxt(1),elxt)
                          VMD%cdnPeriodicDGNod(nxt,j,tag0)= nx
                          VMD%cdnPeriodicDGNod(nx,k,tag0) = nxt
                          vertElxt(2) = elxElxtVert(vertElx(2))
                          nx = VMD%connect(vertElx(2),elx)
                          nxt= VMD%connect(vertElxt(2),elxt)
                          VMD%cdnPeriodicDGNod(nxt,j,tag0)= nx
                          VMD%cdnPeriodicDGNod(nx,k,tag0) = nxt
                          vertElxt(3) = elxElxtVert(vertElx(3)) 
                          nx = VMD%connect(vertElx(3),elx)
                          nxt= VMD%connect(vertElxt(3),elxt)
                          VMD%cdnPeriodicDGNod(nxt,j,tag0)= nx
                          VMD%cdnPeriodicDGNod(nx,k,tag0) = nxt

                        endif 
                        notFound = .false.
                     endif
                  enddo
               endif
            enddo 
            
! LISTE DES SOMMETS A CONTRACTER
            do k = 1, elNbVert
               if(elxElxtVert(k) /= 0)then 
                  nx  = VMD%connect(k,elx)
                  nxt = VMD%connect(elxElxtVert(k),elxt)
    
                  call addNodeToMerge(NodeToMerge,nx,nxt, err)
                  call addNodeToMerge(NodeToMerge,nxt,nx, err)                                 
               endif
            enddo 
            
! LISTE DES NOEUDS ET DES VECTEURS SUR LES ARRETES A CONTRACTER
            do j = 1, elNbEdge
               if(elxElxtEdge(j) /= 0)then
! LES NOEUDS
                  if(elNbEdgeNode > 0)then
                     do k = 1, elNbEdgeNode
                        m  = elEdgeNodeOffset+(j-1)*elNbEdgeNode+k
                        nx = VMD%connect(m,elx)
                        x  = VMD%coord(:,nx)
                        call PeriodicCondition(tag0, x, xt, flag)
                        
                        n = 0 
                        m = elEdgeNodeOffset+
     &                     (elxElxtEdge(j)-1)*elNbEdgeNode 
                        notFound = .true.
                        do while(notFound .and. n < elNbEdgeNode)
                           n   = n+1
                           m   = m+1
                           nxt = VMD%Connect(m,elxt)
                           dx = xt - VMD%Coord(:,nxt)
                           if(MAXVAL(ABS(dx))<distTol)then
                             notFound=.false.
                             call addNodeToMerge(NodeToMerge,nx,nxt,err)
                             call addNodeToMerge(NodeToMerge,nxt,nx,err)
                           endif 
                        enddo
                     enddo 
                  endif 
! LES VECTEURS               
                  if(elNbEdgeVect > 0)then
                     do k = 1, elNbEdgeVect
                        m  = elEdgeVectOffset+(j-1)*elNbEdgeVect+k
                        nx = VMD%connect(m,elx)     
                        
                        m   = elEdgeVectOffset+
     &                       (elxElxtEdge(j)-1)*elNbEdgeVect+k
                        nxt = VMD%connect(m,elxt)
                     
                        call addVectToMerge(VectToMerge,nx,nxt,err)
                        call addVectToMerge(VectToMerge,nxt,nx,err)
                     enddo
                  endif
               endif
            enddo     
            
! LISTE DES NOEUDS ET DES VECTEURS SUR LES FACES A CONTRACTER
            do j = 1, elNbFace
               if(elxElxtFace(j) /= 0)then
! LES NOEUDS
                  if(elNbFaceNode > 0)then
                     do k = 1, elNbFaceNode
                        m  = elFaceNodeOffset+(j-1)*elNbFaceNode+k
                        nx = VMD%connect(m,elx)
                        x  = VMD%coord(:,nx)
                        call PeriodicCondition(tag0, x, xt, flag)
                        
                        n = 0 
                        m = elFaceNodeOffset+
     &                     (elxElxtFace(j)-1)*elNbFaceNode 
                        notFound = .true.
                        do while(notFound .and. n < elNbFaceNode)
                           n   = n+1
                           m   = m+1
                           nxt = VMD%Connect(m,elxt)
                           dx = xt - VMD%Coord(:,nxt)
                           if(MAXVAL(ABS(dx))<distTol)then
                             notFound=.false.
                             call addNodeToMerge(NodeToMerge,nx,nxt,err)
                             call addNodeToMerge(NodeToMerge,nxt,nx,err)
                           endif 
                        enddo
                     enddo 
                  endif 
! LES VECTEURS               
                  if(elNbFaceVect > 0)then
                     do k = 1, elNbFaceVect
                        m  = elFaceVectOffset+(j-1)*elNbFaceVect+k
                        nx = VMD%connect(m,elx)     
                        
                        m   = elFaceVectOffset+
     &                       (elxElxtFace(j)-1)*elNbFaceVect+k
                        nxt = VMD%connect(m,elxt)
                     
                        call addVectToMerge(VectToMerge,nx,nxt,err)
                        call addVectToMerge(VectToMerge,nxt,nx,err)
                     enddo
                  endif
               endif
            enddo               
         endif        
      enddo
      
! CONTRACTION DES NOEUDS
      do i = 1, VMD%nbNode
         unused(i) = .true.
      enddo 
      newNbNode = 0 
      do i = 1, VMD%nbNode
         if(unused(i))then 
            newNbNode  = newNbNode+1
            top        = 1
            stack(top) = i
            
            do while(top > 0)
               n   = stack(top)
               top = top - 1
               
               VMD%MergedNode(n) = i
               unused(n)        = .false.
               
               do j = 1, NodeToMerge(4,n)
                  if(unused(NodeToMerge(j,n)))then
                     top                      = top+1
                     stack(top)               = NodeToMerge(j,n)
                     unused(NodeToMerge(j,n)) = .false.
                  endif
               enddo
            enddo
         endif
      enddo
      
! CONTRACTION DES VECTEURS
      do i = 1, VMD%nbVect
         unused(i) = .true.
      enddo 
      newNbVect = 0
      do i = 1, VMD%nbVect
         if(unused(i))then 
            newNbVect  = newNbVect+1
            top        = 1
            stack(top) = i
            
            do while(top > 0)
               n   = stack(top)
               top = top - 1
               
               VMD%MergedVect(n) = i
               unused(n)        = .false.
               
               do j = 1, VectToMerge(3,n)
                  if(unused(VectToMerge(j,n)))then
                     top                      = top+1
                     stack(top)               = VectToMerge(j,n)
                     unused(VectToMerge(j,n)) = .false.
                  endif
               enddo
            enddo
         endif
      enddo      
      deallocate(NodeToMerge)
      deallocate(VectToMerge)
      deallocate(unused)
      
      nullify(NodeToMerge)
      nullify(VectToMerge)
      nullify(unused)

      err = OK()
      return
      end subroutine PeriodicInitialize   
!======================================================================!
!                                                                      !
!======================================================================!   
      subroutine addNodeToMerge(NodeToMerge,nx,nxt, err)
      implicit none
! ARGUMENTS
      integer, dimension(:,:), pointer, intent(inout) :: NodeToMerge
      integer, intent(in)                             :: nx
      integer, intent(in)                             :: nxt
      integer, intent(out)                            :: err 
      
! VARIABLES
      logical                                   :: notFound
      integer                                   :: m
      integer                                   :: n
      
      notFound = .true.
      m = 0 
      n = NodeToMerge(4,nx)
      do while(notFound .and. m < n)
         m = m+1
         notFound = .not. (NodeToMerge(m,nx) == nxt)
      enddo 
      if(notFound)then 
         n = n+1
         if(n>3)then 
            err = LOGIC_ERR()
            call WriteErrMessage(err,'addNodeToMerge')
            return 
         endif 
         NodeToMerge(n,nx) = nxt
         NodeToMerge(4,nx) = n
      endif
      
      err = OK()
      return
      end subroutine addNodeToMerge
!======================================================================!
!                                                                      !
!======================================================================!   
      subroutine addVectToMerge(VectToMerge,nx,nxt, err)
      implicit none
! ARGUMENTS
      integer, dimension(:,:), pointer, intent(inout) :: VectToMerge
      integer, intent(in)                             :: nx
      integer, intent(in)                             :: nxt
      integer, intent(out)                            :: err 
      
! VARIABLES
      logical                                   :: notFound
      integer                                   :: m
      integer                                   :: n
      
      notFound = .true.
      m = 0 
      n = VectToMerge(3,nx)
      do while(notFound .and. m < n)
         m = m+1
         notFound = .not. (VectToMerge(m,nx) == nxt)
      enddo 
      if(notFound)then 
         n = n+1
         if(n>3)then 
            err = LOGIC_ERR()
            call WriteErrMessage(err,'addVectToMerge')
            return 
         endif 
         VectToMerge(n,nx) = nxt
         VectToMerge(3,nx) = n
      endif
      
      err = OK()
      return
      end subroutine addVectToMerge                   
!======================================================================!
!                                                                      !
!======================================================================!
      integer function VirtMeshPointLocalize(VMD, x, elNb, err)
      implicit none 
! ARGUMENTS
      type(VirtMeshData), intent(inout)               :: VMD
      double precision, dimension(:), intent(in)      :: x    
      integer, intent(in)                             :: elNb 
      integer, intent(out)                            :: err

! RETOURNE 0 SI AUCUN ELEMENT NE CONTIENT LE POINT.
! RETOURNE N LE NUMERO D'UN ELEMENT CONTENANT LE POINT.

! VARIABLES
      integer                                   :: j
      integer                                   :: v
      integer                                   :: e0
      integer                                   :: e1
      integer                                   :: f
      integer                                   :: maxTry
      integer                                   :: nbEl
      integer                                   :: nbTry
      integer                                   :: nbElFace
      double precision                          :: drand
      double precision, dimension(3)            :: xi
      integer                                   :: nbElVert
      double precision, dimension(3,8)         :: elVert

! ALLOCALION
! RECCUPERATION DU NOMBRE DE SOMMETS D'UN ELEMENT
      nbElVert    = getElNbVert(VMD%ED, err)
      nbElFace    = getElnbFace(VMD%ED,err)

      VMD%elChecked = .false.

! NOMBRE MAXIMAL D'ESSAIS POUR TROUVER UNE FACE
      maxTry = CEILING(LOG(0.01d0)/LOG(1.0d0*(nbElFace-1)/nbElFace))

! INITIALISATION DU GENERATEUR DE NOMBRES ALEATOIRES
      call INIT_RANDOM_SEED()

! INITIALISATION DE L'ELEMENT DE DEPART
      e0 = elNb
      VMD%elChecked(e0) = .true.

! RECCUPERATION DES COORD DES SOMMETS DE L'ELEMENT COURANT 
      do j = 1, nbElVert
         v = VMD%connect(j,e0)
         elVert(:,j) = VMD%coord(:,v)
      enddo

! ON ECRIT LE POINT A LOCALISER DANS LES COORD DE L'ELEMENT DE REFERENCE
      call elK2el(x, elVert, xi, err)

! ON REGARDE SI L'ELEMENT CONTIENT LE POINT (I.E. f==0) , SINON 
! ON REGARDE DANS L'ELEMENT ADJASCENT A LA FACE f
      f = getElFaceDirection(VMD%ED, xi, err)

! NOMBRE D'ELEMENTS VISITES
      nbEl = 1

      do while(f /= 0 .and. nbEl <= VMD%nbElement)
! NO. DE L'ELEMENT ADJASCENT A LA FACE f
         e1 = VMD%Neighbor(e0,f,1) 

! S'IL N'Y A PAS DE VOISINS
! LE CARACTERE ALEATOIRE EST CHOISI POUR EVITER LA BOUCLE INFINIE
         nbTry = 0
         do while(e1==0 .and. nbTry <= maxTry)
            call RANDOM_NUMBER(drand)
            f  = MOD(CEILING(drand*nbElFace),nbElFace)+1
            e1 = VMD%Neighbor(e0,f,1)
            nbTry = nbTry+1
         enddo

! ON EST CERTAIN A 99% QU'ON A ESSAYE CHACUNE DES FACES ;-)
         if(nbTry > maxTry) then 
! CA NE DEVRAIT JAMAIS ARRIVER, CAR LE MAILLAGE EST CONNEXE.
! EN SOMME, IL Y A AU MOINS UNE FACE QUI A UN ELEMENT ADJASCENT.
            VirtMeshPointLocalize = 0
            return
         endif

! SI ON A DEJA VISITE CET ELEMENT ON TENTE DE PARTIR D'AILLEURS
         if(VMD%elChecked(e1)) e1 = 1
         do while(VMD%elChecked(e1) .and. e1 < VMD%nbElement)
            e1 = e1+1
         enddo
         if(.not. VMD%elChecked(e1))then
            VMD%elChecked(e1) = .true.
            nbEl = nbEl+1
         else
            nbEl = VMD%nbElement+1
         endif

! ON RECOMMENCE
! RECCUPERATION DES COORDS DES SOMMETS DE L'ELEMENT COURANT 
         do j = 1, nbElVert
            v = VMD%connect(j,e1)
            elVert(:,j) = VMD%coord(:,v)
         enddo

! ON REGARDE SI L'ELEMENT CONTIENT LE POINT (I.E. f==0) , SINON 
! ON REGARDE DANS L'ELEMENT ADJASCENT A LA FACE f
         call elK2el(x, elVert, xi, err)

         f  = getElFaceDirection(VMD%ED, xi, err)
         e0 = e1
      enddo

! DANS CE CAS CI, ON EST QUASI CERTAIN QUE LE POINT EST A L'EXTERIEUR
      if(nbEl > VMD%nbElement) then 
         VirtMeshPointLocalize = 0
      else
         VirtMeshPointLocalize = e0
      endif


      err = OK()
      return 
      end function VirtMeshPointLocalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildEdgeGraph(VMD, err)
      implicit none
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: vert1        = 0
      integer                                   :: vert2        = 0
      integer, dimension(:,:), pointer          :: elGraph      =>NULL()
      integer                                   :: elNbEdge     = 0
      integer                                   :: nbEdgeNode   = 0

! NETOYAGE
      if(.not. isEmptyEdgeGraph(VMD%EdgeGraph))then
         call delEdgeGraph(VMD%EdgeGraph, err)
      endif

! NOTE IL SERAIT PLUS EFFICACE DE CREER UNE FCT GRAPHRENUM (A VOIR)

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
      elNbEdge   = getElNbEdge(VMD%ED, err)
      nbEdgeNode = getElVarNbEdgeNode(VMD%ED, '', err)

      call getElEdgeGraph(VMD%ED, elGraph, err)

! ALLOCATION
      call newEdgeGraph(VMD%EdgeGraph, VMD%nbGeoNode, err)
      if(err /= OK()) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'BuildEdgeGraph')
         return 
      endif

! CONSTRUCTION DU GRAPHE GLOBALE EN SUIVANT LE GRAPHE 
! DE L'ELEMENT DE REFERENCE
      do i=1, VMD%nbElement

         do j =1, elNbEdge
            vert1 = VMD%connect(elGraph(1,j),i)
            vert2 = VMD%connect(elGraph(2,j),i)

            call addEdge(VMD%EdgeGraph, vert1, vert2, err)
            if(err /= OK())then
               err = FAILURE()
               call WriteErrMessage(err, 'BuildEdgeGraph')
               return 
            endif
         enddo
      enddo

      nullify(elGraph)

      err = OK()
      return
      end subroutine BuildEdgeGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildFaceGraph(VMD, err)
      implicit none
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer, dimension(:,:), pointer          :: elFace       =>NULL()
      integer                                   :: elNbFaceVert = 0
      integer                                   :: elNbFace     = 0
      integer, dimension(10)                    :: currFace     = 0

! NETOYAGE
      if(.not. isEmptyFaceGraph(VMD%FaceGraph))then
         call delFaceGraph(VMD%FaceGraph, err)
      endif

! NOTE IL SERAIT PLUS EFFICACE DE CREER UNE FCT GRAPHRENUM (A VOIR)

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
      elNbFaceVert = getElNbFaceVert(VMD%ED, err)
      elNbFace     = getElNbFace(VMD%ED, err)
      call getElFaceGraph(VMD%ED, elFace,err)

! ALLOCATION
      call newFaceGraph(VMD%FaceGraph, VMD%nbGeoNode, elNbFaceVert, err)
      if(err /= OK()) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'BuildFaceGraph')
         return 
      endif

! CONSTRUCTION DU GRAPHE GLOBALE EN SUIVANT LE GRAPHE 
! DE L'ELEMENT DE REFERENCE
      do i=1, VMD%nbElement
         do j =1, elNbFace
            do k = 1, elNbFaceVert
               currFace(k) = VMD%connect(elFace(k,j),i)
            enddo 
            
            call addFace
     &      (
     &      VMD%FaceGraph, currFace(1:elNbFaceVert), j, i, err
     &      )
         enddo
      enddo

      nullify(elFace)

      err = OK()
      return
      end subroutine BuildFaceGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildNodeElement(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: currInd      = 0
      integer                                   :: elNbVert     = 0
      integer, dimension(:), pointer            :: itmp         =>NULL()

! ALLOCATION
      elNbVert = getElNbVert(VMD%ED, err)

      allocate(VMD%elementList(VMD%nbElement*elNbVert), stat=err)
      if(err==0) allocate(VMD%nodePtr(VMD%nbGeoNode+1), stat=err)
      if(err==0) allocate(itmp(VMD%nbElement*elNbVert), stat=err)

      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'BuildNodeElement')
         return
      endif

! CONSTRUCTION DE LA LISTE DES ELEMENTS PARTAGEANT UN NOEUD
      currInd = 0
      do i = 1, VMD%nbElement
         do j = 1, elNbVert
            currInd       = currInd+1
            itmp(currInd) = VMD%connect(j,i)

            VMD%elementList(currInd) = i
         enddo
      enddo
      call qsortTbl1_Tbl2(itmp,VMD%elementList,1,VMD%nbElement*elNbVert)

      currInd = 1
      VMD%nodePtr(1) = 1
      do i = 1, VMD%nbGeoNode
         do while(i==itmp(currInd) .and. currInd<VMD%nbElement*elNbVert)
            currInd = currInd+1
         enddo
         VMD%nodePtr(i+1) = currInd
      enddo
      VMD%nodePtr(VMD%nbGeoNode+1) = VMD%nbElement*elNbVert+1

      err = OK()
      return
      end subroutine BuildNodeElement
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildSurfaceElement(VMD,err)
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: e            = 0
      integer                                   :: tag          = 0
      integer, dimension(3)                     :: vert         = 0
      character(CST_BUFFLEN)                    :: buffer       = '' 
      integer,dimension(:,:),pointer            :: elFaceGraph  =>NULL()
      integer                                   :: j            = 0
      integer                                   :: nbElFace     = 0
      integer, dimension(3)                     :: TempVert     = 0

! RECHERCHE ET ACQUISITION DU NOBBRE D'Element DE SURFACE (INTERFACE)
      rewind(IOS_MESH)
      read(IOS_MESH,*) buffer
      do while(trim(buffer) /= 'Triangles')
         if(trim(buffer) == 'End') then
            err = END_OF_FILE_ERR()
            call WriteErrMessage(err, 'BuildSurfaceElement')
            return
         endif 
         read(IOS_MESH,*) buffer
      enddo

      if(trim(buffer) == 'Triangles') then
         read(IOS_MESH,*) VMD%nbSurfEL
      endif

      allocate(VMD%SurfElTag(5,VMD%nbSurfEL), stat=err)
      nbElFace = getElNbFace(VMD%ED, err)
      if(err==0) allocate(VMD%TagFace(VMD%nbElement,nbElFace), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'BuildSurfaceElement')
      endif

! INITIALISATION DE LA TABLE DES TAGS POUR LES FACES
      call getElFaceGraph(VMD%ED, elFaceGraph, err)
      do i = 1, nbElFace
         call IZEROS(VMD%nbElement, VMD%TagFace(:,i)) 
      enddo

! CONSTRUCTION DES LA LISTE ELEMENT DE SURFACE ELEMENT TAG
      do i = 1 , VMD%nbSurfEL
         read(IOS_MESH,*) vert, tag

         if(VMD%isRenum .and. tag /= 0)then
            vert(1) = VMD%renum(vert(1))
            vert(2) = VMD%renum(vert(2))
            vert(3) = VMD%renum(vert(3))
         endif

         e = getGraphFaceEl(VMD%FaceGraph, vert, err)

         VMD%SurfElTag(1,i) = vert(1)
         VMD%SurfElTag(2,i) = vert(2)
         VMD%SurfElTag(3,i) = vert(3)
         VMD%SurfElTag(4,i) = e
         VMD%SurfElTag(5,i) = tag
         do j = 1, nbElFace
            TempVert = VMD%connect(elFaceGraph(:,j),e)
            where(TempVert == vert(1))
               TempVert = 0
            endwhere
            where(TempVert == vert(2))
               TempVert = 0
            endwhere
            where(TempVert == vert(3))
               TempVert = 0
            endwhere
            if(maxval(TempVert)==0) VMD%TagFace(e,j) = tag
         enddo

      enddo

      nullify(elFaceGraph)
      end subroutine  BuildSurfaceElement
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine AllocNumbrTbl(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: n
      integer                                   :: ID

! ALLOCATION DES TABLES NUMER
      err = OK()
      
      do n = 1, VMD%nbVar
         ID = getVarID(VMD%VarName(n),err)
         if(err == 0) then 
            allocate(VMD%Var(ID)%numbr(VMD%Var(ID)%nbDOF), stat=err)
         endif 
         
         if(err /= 0) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'AllocNumbrTbl')
            return 
         endif
      enddo
      
! LES MULTIPLICATEUR DE LAGRANGE (CONDITIONS DIRECTIONNELLES)
      if(VMD%isDirCnd)then
         allocate(VMD%Dnumbr(VMD%DNbDOF), stat=err)
         if(err /= OK()) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'AllocNumbrTbl')
            return 
         endif
      endif      

! LES MULTIPLICATEUR DE LAGRANGE (POUR LE DEBTI)
      if(VMD%isDebit)then
         allocate(VMD%Qnumbr(VMD%QNbDOF+1), stat=err)
         if(err /= OK()) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'AllocNumbrTbl')
            return 
         endif
         VMD%Qnumbr = 0
      endif    
      
! LES MULTIPLICATEUR DE LAGRANGE (POUR LE COURRANT)
      if(VMD%isCurrent)then
         allocate(VMD%Inumbr(VMD%INbDOF+1), stat=err)
         if(err /= OK()) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'AllocNumbrTbl')
            return 
         endif
         VMD%Inumbr = 0
      endif         

      err = OK()
      return
      end subroutine AllocNumbrTbl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine buildNumbr(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: flag         = 0
      integer                                   :: currDOF      = 0
      integer                                   :: n            = 0
      integer                                   :: ID           = 0
      integer                                   :: offSet       = 0
      logical                                   :: discTest     =.false.
      integer                                   :: nbUnknownD   = 0

      
! CALCUL DU NOMBRE TOTAL DE DDL ATTRIBUABLES    
      VMD%nbDOF = 0
      do n = 1, VMD%nbVar
         ID = getVarID(VMD%VarName(n), err)
         if(VMD%isPeriodic .and. .not. VMD%Var(ID)%disc)then
            if(VMD%Var(ID)%vect)then 
               do i = 1, VMD%Var(ID)%nbDOF
                  if(VMD%MergedVect(i)==i) VMD%nbDOF = VMD%nbDOF+1
               enddo
            else
               do i = 1, VMD%Var(ID)%nbDOF
                  if(VMD%MergedNode(i)==i) VMD%nbDOF = VMD%nbDOF+1
               enddo
            endif     
         else
            ID = getVarID(VMD%VarName(n), err)
            VMD%nbDOF = VMD%nbDOF+VMD%Var(ID)%nbDOF
         endif
      enddo 
      VMD%nbDOF = VMD%nbDOF + VMD%DnbDOF + VMD%QNbDOF + VMD%INbDOF         
      currDOF   = VMD%nbDOF

! INITIALISATION ET RECHERCHE DES DDL CONNUS
      do n = VMD%nbVar, 1, -1
         ID = getVarID(VMD%VarName(n),err)
! POUR LES VARIABLES DISCONTINUES (DG) ON CONSIDERE QUE TOUS LES DDL SONT CONNUS
! LES NODES TAGS SE FONT INDEPENDAMMENT DANS BuildSurfaceElement
            call IZEROS(VMD%Var(ID)%nbDOF, VMD%Var(ID)%numbr(:))
            do i = VMD%Var(ID)%nbDOF, 1, -1
               flag = 0
               if(VMD%Var(ID)%vect .and. .not. VMD%Var(ID)%disc)then
                  if(VMD%nbEdgeTag(i)/=0 .and. VMD%Var(ID)%EdgeVect)then
                     flag = getVectFlag
     &               (
     &               VMD%Var(ID)%Name,VMD%EdgeTag(:,i),VMD%nbEdgeTag(i),
     &               (/0.0d0,0.0d0,0.0d0/)
     &               )
                  endif            
                  if(VMD%nbFaceTag(i)/=0 .and. VMD%Var(ID)%FaceVect)then
                     flag = getVectFlag
     &               (
     &               VMD%Var(ID)%Name,VMD%FaceTag(:,i),VMD%nbFaceTag(i),
     &               (/0.0d0,0.0d0,0.0d0/)
     &               )
                  endif       
               elseif(.not. VMD%Var(ID)%disc)then
                  if(VMD%nbNodeTag(i) /= 0)then
                     flag = getNodeFlag
     &               (
     &               VMD%Var(ID)%Name,VMD%NodeTag(:,i),VMD%nbNodeTag(i),
     &               VMD%coord(:,i)
     &               )
                  endif         
               endif

               if(flag /= 0) then 
                  if(VMD%Var(ID)%vect)then
                     if(VMD%MergedVect(i) == i)then
                        VMD%Var(ID)%numbr(i) = currDOF
                        currDOF             = currDOF - 1
                        VMD%Var(ID)%nbKnown  = VMD%Var(ID)%nbKnown+1
                     endif
                  elseif(.not. VMD%Var(ID)%disc)then 
                     if(VMD%MergedNode(i) == i)then
                        VMD%Var(ID)%numbr(i) = currDOF
                        currDOF             = currDOF - 1
                        VMD%Var(ID)%nbKnown  = VMD%Var(ID)%nbKnown+1
                     endif
                  endif
               endif 

               if(VMD%Var(ID)%disc)then
                  VMD%Var(ID)%numbr(i) = currDOF
                  currDOF             = currDOF - 1  
                  VMD%Var(ID)%nbKnown  = VMD%Var(ID)%nbKnown+1
               endif
            enddo
      enddo 

! NUMEROTATION DES DDL INCONNUS
! POUR LES VARIABLES DISCONTINUES (DG) ON CONSIDERE QUE TOUS LES DDL SONT CONNUS
      VMD%nbUnknown = 0
      do n = 1, VMD%nbVar
         ID = getVarID(VMD%VarName(n),err)
         if(.not. VMD%Var(ID)%disc)then
            do j = 1, VMD%Var(ID)%nbDOF
               if(VMD%Var(ID)%numbr(j) == 0)then
                  if(VMD%Var(ID)%vect)then         
                     if(VMD%MergedVect(j) == j)then
                        VMD%nbUnknown         = VMD%nbUnknown        +1
                        VMD%Var(ID)%nbUnknown = VMD%Var(ID)%nbUnknown+1
                        VMD%Var(ID)%numbr(j)  = VMD%nbUnknown
                     endif
                  else
                     if(VMD%MergedNode(j) == j)then
                        VMD%nbUnknown         = VMD%nbUnknown        +1
                        VMD%Var(ID)%nbUnknown = VMD%Var(ID)%nbUnknown+1
                        VMD%Var(ID)%numbr(j)  = VMD%nbUnknown
                     endif
                  endif
               endif
            enddo 
         endif
      enddo
      
! CONTRACTION DE DDL
      if(VMD%isPeriodic)then
         do n = 1, VMD%nbVar
            ID = getVarID(VMD%VarName(n),err)
            do i = 1, VMD%Var(ID)%nbDOF
               if(VMD%Var(ID)%vect)then
                  if(VMD%MergedVect(i) /= i)then
                     VMD%Var(ID)%numbr(i) = 
     &               VMD%Var(ID)%numbr(VMD%MergedVect(i))
                  endif
               elseif(.not. VMD%Var(ID)%disc)then
                  if(VMD%MergedNode(i) /= i)then
                     VMD%Var(ID)%numbr(i) = 
     &               VMD%Var(ID)%numbr(VMD%MergedNode(i))
                  endif
               endif
            enddo
         enddo
      endif 
      
! MULTIPLICATEURS DE LAGRANGE (CONDITIONS DIRECTIONNELLES)
! RAPPEL : PAR CONSTRUCTION, IL N'Y A PAS DE DDLS CONNUS POUR CETTE 
!          VARIABLES
      VMD%DnbUnknown = 0
      if(VMD%isDirCnd .and. getVarDOF(VMD%ED, 'U1', err) > 0) then
! D      
         do i =1, VMD%DNbDOF
            VMD%nbUnknown  = VMD%nbUnknown  + 1
            VMD%DnbUnknown = VMD%DnbUnknown + 1
            VMD%Dnumbr(i)  = VMD%nbUnknown
         enddo
      endif    

! MULTIPLICATEURS DE LAGRANGE (CONDITIONS DE DEBIT)
! RAPPEL : PAR CONSTRUCTION, IL N'Y A PAS DE DDLS CONNUS POUR CETTE 
!          VARIABLES
      VMD%QnbUnknown = 0
      if(VMD%isDebit) then
! Q      
         do i =1, VMD%QNbDOF
            VMD%nbUnknown  = VMD%nbUnknown +1
            VMD%QnbUnknown = VMD%QnbUnknown+1
            VMD%Qnumbr(i)  = VMD%nbUnknown
         enddo
      endif       
      
! MULTIPLICATEURS DE LAGRANGE (CONDITIONS DE COURRANTS)
! RAPPEL : PAR CONSTRUCTION, IL N'Y A PAS DE DDLS CONNUS POUR CETTE 
!          VARIABLES
      VMD%InbUnknown = 0
      if(VMD%isCurrent) then
! I      
         do i =1, VMD%INbDOF
            VMD%nbUnknown  = VMD%nbUnknown +1
            VMD%InbUnknown = VMD%InbUnknown+1
            VMD%Inumbr(i)  = VMD%nbUnknown
         enddo
      endif   

      err = OK()
      return
      end subroutine buildNumbr
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addTag(tag, tagList, nbTag, err)
      implicit none 
! ARGUMENT(S)
      integer, intent(in)                       :: tag
      integer, dimension(:), intent(inout)      :: tagList
      integer, intent(inout)                    :: nbTag
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      logical                                   :: isTag        =.false.

! VERIFICATION
! AJOUT DU TAG A LA LISTE
      if(nbTag == 0) then 
         nbTag = nbTag+1
         tagList(nbTag) = tag
      else
         i = 1
         isTag = .false.
         do while((i <= nbTag) .and. (.not. isTag))
            if(tagList(i) == tag) then 
               isTag = .true.
            else
               i = i+1
            endif
         enddo 
         
         if( .not. isTag ) then 
            if(MAXTAG <= nbTag) then          
               err = RANGE_ERR()
               call WriteErrMessage(err, 'addTag')
               return
            endif 

            nbTag = nbTag+1
            tagList(nbTag) = tag
         endif 
      endif

      err = OK()
      return 
      end subroutine addTag
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getNodeFlag(var, tagList, nbNodeTag, coord)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbNodeTag
      double precision, dimension(:), intent(in)      :: coord

! VARIABLE(S)
      integer                                   :: i
      double precision                          :: ddum

! RECHERCHE DU FLAG
      i = 1
      getNodeFlag = 0

      do while(i <= nbNodeTag .and. getNodeFlag==0) 
! DIRICHLET NODAL
         call Dirichlet
     &   (
     &   trim(var), tagList(i), coord, 0.0d0, getNodeFlag, ddum
     &   )      
         i = i+1
      enddo

      return 
      end function getNodeFlag
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVectFlag(var, tagList, nbVectTag, coord)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbVectTag
      double precision, dimension(:), intent(in)      :: coord

! VARIABLE(S)
      integer                                   :: i
      double precision, dimension(3)            :: vdum

! RECHERCHE DU FLAG
      i = 1
      getVectFlag = 0

      do while(i <= nbVectTag .and. getVectFlag==0) 
! DIRICHLET VECTORIEL
         call Dirichlet
     &   (
     &   trim(var), tagList(i), coord, 0.0d0, getVectFlag, vdum
     &   )
         i = i+1
      enddo

      return 
      end function getVectFlag
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getNodeSOL(var,tagList,nbTag,coord,t)
      implicit none 
! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbTag
      double precision, dimension(:), intent(in)      :: coord
      double precision, intent(in)                    :: t

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: flag0
      integer                                   :: flag1
      double precision                          :: dtmp      

! RECHERCHE DU FLAG
      i       = 1
      flag0   = 0
      flag1   = 0
      getNodeSOL  = 0.0d0

! DDL NODALE
      do i = 1, nbTag 
! DIRICHLET NODAL
         call Dirichlet(trim(var), tagList(i), coord, t, flag1, dtmp)
! PRIORITE AU FLAG LE PLUS ELEVE.
! EN D'AUTRES TERMES UNE CONDITION MUNIE D'UN FLAG PLUS ELEVE
! PRIME SUR LES AUTRES.
         if(flag1 > flag0)then
            getNodeSOL = dtmp
            flag0      = flag1
         endif
      enddo

      return 
      end function getNodeSOL
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function getVectSOLNedelec
     &   (
     &   var, tagList, nbTag, Quad, Weight, nbQuad, coord1, coord2, t
     &   )
      implicit none 
! ARGUMENT(S)
      
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbTag
      double precision, dimension(:,:), intent(in)    :: Quad
      double precision, dimension(:), intent(in)      :: Weight
      integer, intent(in)                             :: nbQuad
      double precision, dimension(:), intent(in)      :: coord1
      double precision, dimension(:), intent(in)      :: coord2
      double precision, intent(in)                    :: t

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: flag0
      integer                                   :: flag1
      integer                                   :: tag
      double precision, dimension(3)            :: dtmp    
      double precision, dimension(3)            :: vect
      double precision, dimension(3)            :: coord

! RECHERCHE DU FLAG
      i       = 1
      flag0   = 0
      flag1   = 0
      tag     = 0

! DIRICHLET VECTORIEL
      do i = 1, nbTag 
         call Dirichlet(trim(var),tagList(i),coord1,t,flag1,dtmp)
! PRIORITE AU FLAG LE PLUS ELEVE.
! EN D'AUTRES TERMES UNE CONDITION MUNIE D'UN FLAG PLUS ELEVE
! PRIME SUR LES AUTRES.
         if(flag1 > flag0)then
            flag0 = flag1
            tag   = tagList(i)
         endif
      enddo

! ON "PROJECTE" POUR OBTENIR LE COEFFICIENT
      getVectSOLNedelec  = 0.0d0
      if(flag0 > 0)then
         vect = coord2 - coord1      
         do k = 1, nbQuad
            coord = coord1+Quad(1,k)*vect     
            call Dirichlet(trim(var), tag, coord, t, flag0, dtmp)
            
            getVectSOLNedelec = getVectSOLNedelec 
     &                +(vect(1)*dtmp(1)
     &                + vect(2)*dtmp(2)
     &                + vect(3)*dtmp(3))*Weight(k)
         enddo
      endif

      return 
      end function getVectSOLNedelec
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine tagAll(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0 
      integer                                   :: tag          = 0
      integer                                   :: elNbEdgeNode = 0
      integer                                   :: elNbFaceNode = 0
      integer                                   :: EdgeNodeOffset = 0
      integer                                   :: FaceNodeOffset = 0
      
      integer                                   :: elNbEdgeVect = 0
      integer                                   :: elNbFaceVect = 0
      integer                                   :: EdgeVectOffset = 0
      integer                                   :: FaceVectOffset = 0
      
      integer                                   :: EdgeId       = 0
      integer                                   :: FaceId       = 0
      integer                                   :: nodeNum      = 0

      integer, dimension(3)                     :: vert         = 0

      character(len=16)                         :: filename
      integer                                   :: c
! ALLOCATION
      allocate(VMD%nodeTag(MAXTAG, VMD%nbNode), stat=err)
      if(err==0) allocate(VMD%edgeTag(MAXTAG, VMD%nbEdge), stat=err)
      if(err==0) allocate(VMD%faceTag(MAXTAG, VMD%nbFace), stat=err)
      if(err==0) allocate(VMD%nbNodeTag(VMD%nbNode), stat=err)
      if(err==0) allocate(VMD%nbEdgeTag(VMD%nbEdge), stat=err)
      if(err==0) allocate(VMD%nbFaceTag(VMD%nbFace), stat=err)

      if(err /= OK()) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'tagAll')
         return 
      endif

! INITIALISATION
      call IZEROS(VMD%nbNode, VMD%nbNodeTag)
      call IZEROS(VMD%nbEdge, VMD%nbEdgeTag)
      call IZEROS(VMD%nbFace, VMD%nbFaceTag)


! RECUPERATION D'INFORMATION SUR L'ELEMENT DE REFERENCE
      elNbEdgeNode = getElVarNbEdgeNode(VMD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(VMD%ED, '', err)

! TAGAGE DES NOEUDS
      EdgeNodeOffset = VMD%nbGeoNode
      FaceNodeOffset = EdgeNodeOffset+VMD%nbEdgeNode
      do i = 1,VMD%nbSurfEL 
         vert(1:3) = VMD%SurfElTag(1:3,i)
         tag       = VMD%SurfElTag(5,i)
         
! TAGAGE DES NOEUDS GEOMETRIQUES
         if(tag /= 0) then
            call addTag
     &      (
     &      tag,VMD%nodeTag(:,vert(1)), VMD%nbNodeTag(vert(1)), err
     &      )
            call addTag
     &      (
     &      tag,VMD%nodeTag(:,vert(2)), VMD%nbNodeTag(vert(2)), err
     &      )
            call addTag
     &      (
     &      tag,VMD%nodeTag(:,vert(3)), VMD%nbNodeTag(vert(3)), err
     &      )
         
! TAGAGE DES NOEUDS SUR LES ARRETES
            if(.not. isEmptyEdgeGraph(VMD%EdgeGraph) .and. tag /= 0)then
               EdgeId =getGraphEdgeId(VMD%EdgeGraph,vert(1),vert(2),err)
               do k = 1, elNbEdgeNode
                  nodeNum = EdgeNodeOffset+(EdgeId-1)*elNbEdgeNode+k
                  call addTag
     &            (
     &         tag, VMD%nodeTag(:,nodeNum), VMD%nbNodeTag(nodeNum), err
     &            )
               enddo

               call addTag
     &         (
     &         tag, VMD%edgeTag(:,EdgeId), VMD%nbEdgeTag(EdgeID), err
     &         )

               EdgeId =getGraphEdgeId(VMD%EdgeGraph,vert(2),vert(3),err)
               do k = 1, elNbEdgeNode
                  nodeNum = EdgeNodeOffset+(EdgeId-1)*elNbEdgeNode+k
                  call addTag
     &            (
     &         tag, VMD%nodeTag(:,nodeNum), VMD%nbNodeTag(nodeNum), err
     &            )
               enddo
            
               call addTag
     &         (
     &         tag,VMD%edgeTag(:,EdgeId), VMD%nbEdgeTag(EdgeID), err
     &         )

               EdgeId =getGraphEdgeId(VMD%EdgeGraph,vert(3),vert(1),err)
               do k = 1, elNbEdgeNode
                  nodeNum = EdgeNodeOffset+(EdgeId-1)*elNbEdgeNode+k
                  call addTag
     &            (
     &          tag, VMD%nodeTag(:,nodeNum), VMD%nbNodeTag(nodeNum), err
     &            )
               enddo
            
               call addTag
     &         (
     &            tag,VMD%edgeTag(:,EdgeId), VMD%nbEdgeTag(EdgeID), err
     &         )
            endif

! ! TAGAGE DES NOEUDS SUR LES FACES
            if(.not. isEmptyFaceGraph(VMD%FaceGraph) .and. tag /= 0)then
               FaceId = getGraphFaceId(VMD%FaceGraph, vert, err)

               do k = 1, elNbFaceNode
                  nodeNum = FaceNodeOffset+(FaceId-1)*elNbFaceNode+k
                  call addTag
     &            (
     &         tag, VMD%nodeTag(:,nodeNum), VMD%nbNodeTag(nodeNum), err
     &            )
               enddo
           
               call addTag
     &         (
     &         tag,VMD%FaceTag(:,FaceId), VMD%nbFaceTag(FaceID), err
     &         )
            endif
         endif
      enddo

      err = OK()
      return
      end subroutine tagAll
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine JacobianVerify(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i 
      integer                                   :: j
      integer                                   :: v
      integer                                   :: nbElVert
      double precision, dimension(3,8)          :: vertex
      double precision                          :: jac

! ALLOCALION
! RECCUPERATION DU NOMBRE DE SOMMETS D'UN ELEMENT
      nbElVert = getElNbVert(VMD%ED, err)

! VERIFICATION DE LA POSITIVITE DES JACOBIEN ET CORRECTION SI POSSIBLE
      do i = 1, VMD%nbElement
         do j = 1, nbElVert
            v = VMD%connect(j,i)
            vertex(1:3,j) = VMD%coord(1:3,v)
         enddo
         jac = jacobian(vertex(1:3,1:4), err)

! VERIFICATION
! TETRA DEGENERE
         if(abs(jac) <= epsilon(1.0d0)) then
            err = DOMAIN_ERR()
            call WriteErrMessage(err,'JacobianVerify')
            return
         endif 

! REORIENTATION 
! C'EST DANGEREUX, CAR CA CHANGE POTENTIELLEMENT L'ORDRE DES FACES.
! BREF, IL NE FAUT PAS DECOMMENTER, SAUF SI VOUS SAVEZ EXACTEMENT 
! CE QUE VOUS FAITES.
!          if(jac < 0.0d0)then
!             idum = VMD%connect(1,i)
!             VMD%connect(1,i) = VMD%connect(2,i)
!             VMD%connect(2,i) = idum
!          endif
      enddo 

      err = OK()
      return
      end subroutine JacobianVerify
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SomeSetup(VMD, err)
      implicit none 
! ARGUMENT(S)
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err 

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: c
      integer                                   :: n            = 0
      integer                                   :: idum
      integer                                   :: ID           = 0
!       character(len=8)                          :: elType       = ''
      integer                                   :: VarNBElDOF
      integer                                   :: elNbVert
      integer                                   :: elNbEdge
      integer                                   :: elNbFace
      integer                                   :: elNbVertNode
      integer                                   :: elNbEdgeNode
      integer                                   :: elNbFaceNode
      integer                                   :: elNbIntNode

      integer                                   :: elNbEdgeVect
      integer                                   :: elNbFaceVect

      integer                                   :: elNbVertDNode
      integer                                   :: elNbEdgeDNode
      integer                                   :: elNbFaceDNode
      integer                                   :: elNbIntDNode

      integer                                   :: elNbEdgeDVect

! RECUPERATION DES DONNEES NECESSAIRES DANS ELEMENT
!       elType = getElType(VMD%ED, err)

! NOMBRE DE NOEUDS PAR ELEMENT PAR VARIABLE
      elNbVert   = getElNbVert(VMD%ED, err)
      elNbEdge   = getElNbEdge(VMD%ED, err)
      elNbFace   = getElNbFace(VMD%ED, err)

      elNbVertNode = getElVarNbVertNode(VMD%ED, '', err)
      elNbEdgeNode = getElVarNbEdgeNode(VMD%ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(VMD%ED, '', err)
      elNbIntNode  = getElVarNbIntNode(VMD%ED, '', err)

! NOMBRE DE VECTEURS PAR ELEMENT PAR VARIABLES     
      elNbEdgeVect = getElVarNbEdgeVect(VMD%ED, '', err)
      elNbFaceVect = getElVarNbFaceVect(VMD%ED, '', err)

! NOMBRE DE NOEUDS ASSEMBLE INTERIEUREMENT (DG)
      elNbVertDNode = getElVarNbVertDNode(VMD%ED, '', err)
      elNbEdgeDNode = getElVarNbEdgeDNode(VMD%ED, '', err)
      elNbFaceDNode = getElVarNbFaceDNode(VMD%ED, '', err)
      elNbIntDNode  = getElVarNbIntDNode(VMD%ED, '', err)

! NOMBRE DE VECTEURS PAR ELEMENTS PAR VARIABLES (DG)
      elNbEdgeDVect = getElVarNbEdgeDVect(VMD%ED, '', err)

! ON FIXE LE NOMBRE DE NOEUDS SUR LES ARRETES,SUR LES FACES ET INTERNES.
      VMD%nbEdge     = getGraphNbEdge(VMD%EdgeGraph)
      VMD%nbFace     = getGraphNbFace(VMD%FaceGraph)

      VMD%nbEdgeNode = elNbEdgeNode*VMD%nbEdge
      VMD%nbFaceNode = elNbFaceNode*VMD%nbFace
      VMD%nbIntNode  = elNbIntNode*VMD%nbElement

          
! ON FIXE LE NOMBRE DE VECTEURS SUR LES ARRETES ET SUR LES FACES
      VMD%nbEdgeVect = elNbEdgeVect*VMD%nbEdge
      VMD%nbFaceVect = elNbFaceVect*VMD%nbFace

! ON FIXE LE NOMBRE DE DDL VECTORIEL QUI SONT ASSEMBLES DE FACON 
! DISCONTINUE (DG)
      VMD%nbEdgeDVect = elNbEdgeDVect*elNbEdge*VMD%nbElement

      
      VMD%nbVect     = VMD%nbEdgeVect+VMD%nbFaceVect+VMD%nbEdgeDVect

! ON FIXE LE NOMBRE DE NOEUDS SUR LES ARRETES,SUR LES FACES ET INTERNES
! QUI SONT ASSEMBLES DE FACON DISCONTINUE (DG)
      VMD%nbGeoDNode = elNbVertDNode*elNbVert*VMD%nbElement
      VMD%nbEdgeDNode= elNbEdgeDNode*elNbEdge*VMD%nbElement
      VMD%nbFaceDNode= elNbFaceDNode*elNbFace*VMD%nbElement
      VMD%nbIntDNode = elNbIntDNode*VMD%nbElement

      VMD%nbNode     = VMD%nbGeoNode  +VMD%nbEdgeNode 
     &             +VMD%nbFaceNode +VMD%nbIntNode 
     &             +VMD%nbGeoDNode +VMD%nbEdgeDNode 
     &             +VMD%nbFaceDNode+VMD%nbIntDNode

! ALLOCATION
! CES PETITES TABLES PERMETTENT DE REDUIRE LA TAILLE DES
! TABLES DE NUMEROTATION.
      do n = 1, VMD%nbVar
         ID         = getVarID(VMD%VarName(n),err) 
         VarNBELDOF = getVarNBELDOF(VMD%ED, VMD%VarName(n),err)
         
         allocate(VMD%Var(ID)%Offset(VarNBELDOF), stat=err)
         if(err /= 0) then
            err = MEMORY_ERR()
            call WriteErrMessage(err,'SomeSetup')
            return
         endif
         call IZEROS(VarNBELDOF, VMD%Var(ID)%Offset)
      enddo

! ATTRIBUTION DU NOMBRE DE NOEUDS PAR VARIABLE ET PAR TYPE D'ELEMENT
      do n = 1, VMD%nbVar
         ID         = getVarID(VMD%VarName(n),err)
         VarNBELDOF = getVarNBELDOF(VMD%ED, VMD%VarName(n),err)
         if(VMD%Var(ID)%vect .and. .not. VMD%Var(ID)%disc)then
            c = 0
            VMD%Var(ID)%nbDOF = 0
            
            idum = getElVarNbEdgeVect(VMD%ED,VMD%Var(ID)%name,err)            
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbEdgeVect
               c = c+idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbEdgeVect
               enddo
            endif
            
            idum = getElVarNbFaceVect(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbFaceVect
               c = c+idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbFaceVect
               enddo
            endif     


         elseif(VMD%Var(ID)%disc)then  ! DG 
            c=0
            VMD%Var(ID)%nbDOF = 0

            idum = getElVarNbVertDNode(VMD%ED,VMD%Var(ID)%name,err)

            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbGeoDNode

               c = c+elNbVert*idum   
            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbGeoDNode
               enddo
            endif 

            idum = getElVarNbEdgeDNode(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbEdgeDNode
               c = c+elNbEdge*idum


            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbEdgeDNode
               enddo 
            endif

            idum = getElVarNbFaceDNode(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbFaceDNode
               c = c+elNbFace*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbFaceDNode
               enddo
            endif

            idum = getElVarNbIntDNode(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+idum*VMD%nbElement
               c = c+idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - idum*VMD%nbElement
               enddo
            endif

            idum = getElVarNbEdgeDVect(VMD%ED,VMD%Var(ID)%name,err) 
            if(idum > 0) then
               VMD%Var(ID)%nbDOF=VMD%Var(ID)%nbDOF+VMD%nbEdgeDVect

               c = c + elNbEdge*idum   
            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbEdgeDVect
               enddo
            endif 

         else
            c = 0
            VMD%Var(ID)%nbDOF = 0
            
            idum = getElVarNbVertNode(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbGeoNode
               c = c+elNbVert*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbGeoNode
               enddo
            endif 

            idum = getElVarNbEdgeNode(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbEdgeNode
               c = c+elNbEdge*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbEdgeNode
               enddo 
            endif

            idum = getElVarNbFaceNode(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+VMD%nbFaceNode
               c = c+elNbFace*idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - VMD%nbFaceNode
               enddo
            endif

            idum = getElVarNbIntNode(VMD%ED,VMD%Var(ID)%name,err)
            if(idum > 0) then
               VMD%Var(ID)%nbDOF = VMD%Var(ID)%nbDOF+idum*VMD%nbElement
               c = c+idum

            elseif(c < VarNBELDOF) then
               do i = c+1, VarNBELDOF
                  VMD%Var(ID)%Offset(i) = VMD%Var(ID)%Offset(i) 
     &                                 - idum*VMD%nbElement
               enddo
            endif
         endif         
      enddo
     

      err = OK()
      return
      end subroutine SomeSetup
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine AddVirtMeshOptional(VMD,name,err)
! ARGUMENTS
      type(VirtMeshData), intent(inout)         :: VMD
      character(len=*), intent(in)              :: name 
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'AddVirtMeshOptional'
      
! VERIFICATION
      if(.not. VMD%INITIALIZED)then
         err = FAILURE()
         message = 'module non initialise'
         call WriteErrMessage(err, from, message)
         return 
      endif 
      
! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...
      
! CORPS DE LA FONCTION 
      if(VMD%nbOpt < MAXOPTIONAL)then
         VMD%nbOpt = VMD%nbOpt+1
         
         VMD%OptName(VMD%nbOpt) = trim(name)
         call ToUpper(VMD%OptName(VMD%nbOpt))
         
         VMD%nbOptDOF = VMD%nbOptDOF+4*VMD%nbElement
         err = OK()
      else
         write(IOS_STDOUT,'(A)')
     &   'Capacite des variables optionnelles depassee.'
         write(IOS_STDOUT,'(A)')
     &   'Augmenter la valeur de MAXOPTIONAL du module mesh.'
         err = DOMAIN_ERR()
      endif
      return 
      end subroutine AddVirtMeshOptional
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteCoord(VMD,filename,err)
! ARGUMENTS
      type(VirtMeshData), intent(in)            :: VMD
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i 
      character(len=CST_BUFFLEN)                :: filename_ext

! VERIFICATION
      if(.not. VMD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'WriteCoord')
         return 
      endif      
      
! ECRITURE DU FICHIER DE COORDONNEES
      filename_ext = trim(filename)//'.crd'
      open(unit=IOS_COORD,file=filename_ext,action='write')

      write(IOS_COORD,
     & '(i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0)') 
     &   VMD%nbNode,VMD%nbGeoNode,VMD%nbEdgeNode,VMD%nbFaceNode
     &   ,VMD%nbIntNode, VMD%nbGeoDNode,VMD%nbEdgeDNode,VMD%nbFaceDNode
     &   ,VMD%nbIntDNode
      
      do i = 1, VMD%nbNode
         write(IOS_COORD,'(i0,1x, E23.16,1x,E23.16,1x,E23.16)') 
     &   VMD%MergedNode(i), VMD%Coord(1:3,i) 
      enddo
      
      close(IOS_COORD)
      
      err = OK()
      return
      end subroutine WriteCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteConnect(VMD,filename,err)
! ARGUMENTS
      type(VirtMeshData), intent(in)            :: VMD
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: e
      integer                                   :: i
      integer                                   :: nbElNode
      integer                                   :: nbElVect
      integer                                   :: nbElDNode
      integer                                   :: nbElDVect
      character(len=CST_BUFFLEN)                :: filename_ext
      character(len=CST_BUFFLEN)                :: writeFormat
      
      
 ! VERIFICATION
      if(.not. VMD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'WriteConnect')
         return 
      endif   
      
! RECUPERATION D'INFO SUR L'ELEMENT UTILISE
      nbElNode = GetVarElNbNode(VMD%ED, '',err)
      nbElVect = GetVarElNbVect(VMD%ED, '',err)
      nbElDNode= GetVarElNbDNode(VMD%ED, '',err)
      nbElDVect= GetVarElNbDVect(VMD%ED, '',err)
      
! ECRITURE DU FICHIER DE CONNECTIVITE
      filename_ext = trim(filename)//'.cnct'
      open(unit=IOS_CONNECT,file=filename_ext,action='write')
      
      write(IOS_CONNECT,'(i0,1x,i0,1x,i0,1x,i0,1x,i0)') 
     &   VMD%nbElement, nbElNode+nbElDNode, nbElVect, nbElDNode,
     &   nbElDVect

! CONSTRUCTION DU FORMAT      
      writeFormat = '(i0'
      do i = 2, nbElNode+nbElVect+nbElDNode+nbElDVect
         writeFormat = trim(writeFormat)//',1x,i0'
      enddo
      writeFormat = trim(writeFormat)//')'
      
! ECRITURE 
      do e = 1,VMD%nbElement
         write(IOS_CONNECT,trim(writeFormat)) VMD%Connect(:,e)
      enddo
      close(IOS_CONNECT)
      
      err = OK()
      return
      end subroutine WriteConnect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteVariable(VMD,filename,err)
! ARGUMENTS
      type(VirtMeshData), intent(in)            :: VMD
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: e
      integer                                   :: n
      integer                                   :: nbElNode
      integer                                   :: nbElVect
      integer                                   :: nbElDNode
      integer                                   :: nbElDVect
      character(len=CST_BUFFLEN)                :: filename_ext
      character(len=CST_BUFFLEN)                :: writeFormat

      integer                                   :: nbElVert
      integer                                   :: nbElEdge
      integer                                   :: nbElFace
      integer                                   :: nbVertNode
      integer                                   :: nbEdgeNode
      integer                                   :: nbFaceNode
      integer                                   :: nbIntNode
      integer                                   :: nbEdgeVect
      integer                                   :: nbFaceVect
      integer                                   :: nbVertDNode
      integer                                   :: nbEdgeDNode
      integer                                   :: nbFaceDNode
      integer                                   :: nbIntDNode
      integer                                   :: nbEdgeDVect
       
      integer                                   :: ID 
      integer                                   :: VarNBELDOF
      integer, dimension(:), pointer            :: VArELDOFIND  =>NULL()
      
      integer :: idum

!VERIFICATION
      if(.not. VMD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'WriteVariable')
         return 
      endif
     
! STRUCTURE NODALE...
      nbElVert = getElNbVert(VMD%ED,err)
      nbElEdge = getElNbEdge(VMD%ED,err)
      nbElFace = getElNbFace(VMD%ED,err)
      
      nbVertNode = getElVarNbVertNode(VMD%ED,'',err)
      nbEdgeNode = getElVarNbEdgeNode(VMD%ED,'',err)
      nbFaceNode = getElVarNbFaceNode(VMD%ED,'',err)
      nbIntNode  = getElVarNbIntNode(VMD%ED,'',err)
      
      nbEdgeVect = getElVarNbEdgeVect(VMD%ED,'',err)
      nbFaceVect = getElVarNbFaceVect(VMD%ED,'',err)
      
      nbVertDNode= getElVarNbVertDNode(VMD%ED,'',err)
      nbEdgeDNode= getElVarNbEdgedNode(VMD%ED,'',err)
      nbFaceDNode= getElVarNbFaceDNode(VMD%ED,'',err)
      nbIntDNode = getElVarNbIntdNode(VMD%ED,'',err)

      nbEdgeVect = getElVarNbEdgeDVect(VMD%ED,'',err)

! NOMBRE DE NOEUDS PAR ELEMENT PAR VARIABLE
      nbElNode = getVarElNbNode(VMD%ED,'',err)
      nbElVect = getVarElNbVect(VMD%ED,'',err)
      nbElDNode= getVarElNbDNode(VMD%ED,'',err)
      nbElDVect= getVarElNbDVect(VMD%ED,'',err)

! ECRITURE DU FICHIER VAR
      filename_ext = trim(filename)//'.var'
      open(unit=IOS_VAR, file=filename_ext, action='write')
      
! STRUCTURE DE L'ELEMENT
      write(IOS_VAR,'(a)') 'TETRA'
      write(IOS_VAR,'(i0,1x,i0,1x,i0,1x,i0)') 
     &  nbElNode, nbElVect, nbElDNode, nbElDVect
      write(IOS_VAR,
     &'(i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0,1x,i0)'
     & )
     & nbElVert*nbVertNode, nbElEdge*nbEdgeNode, nbElFace*nbFaceNode,
     & nbIntNode, nbElEdge*nbEdgeVect, nbElFace*nbFaceVect, 
     & nbElVert*nbVertDNode, nbElEdge*nbEdgeDNode, nbElFace*nbFaceDNode,
     & nbIntDNode, nbElEdge*nbEdgeDVect
     
! LISTE DES VARIABLES
      write(IOS_VAR,'(i0)') VMD%nbVar+VMD%nbOpt
      do n = 1, VMD%nbVar
         ID = getVarID(VMD%VarName(n),err)
         VarNBELDOF = getVarNBELDOF(VMD%ED,VMD%VarName(n),err)
         call getVarELDOFIND(VMD%ED,VMD%VarName(n), VarELDOFIND,err) 
         
         writeFormat = '(i0'
         do i = 2,VarNBELDOF
            writeFormat = trim(writeFormat)//',1x,i0'
         enddo
         writeFormat = trim(writeFormat)//')'
         
! COMPOSANTE DU CHAMP
         write(IOS_VAR,'(a)') trim(VMD%VarName(n))
         write(IOS_VAR,'(a)') 
     &   trim(getVarInterpType(VMD%ED,VMD%VarName(n),err))
         write(IOS_VAR,'(i0)') VarNBELDOF
         write(IOS_VAR,writeFormat) VarELDOFIND
         
! TABLE DE NUMEROTATION
         write(IOS_VAR,'(i0)') VMD%Var(ID)%nbDOF
         do i = 1, VMD%Var(ID)%nbDOF
            write(IOS_VAR,'(i0)') VMD%Var(ID)%numbr(i) 
         enddo
      enddo
 
      
! LES VARIABLES OPTIONELLES
      idum = VMD%nbDOF
      do i = 1, VMD%nbOpt
         write(IOS_VAR,'(a)') trim(VMD%OptName(i))
         write(IOS_VAR,'(a)') 'P1OPT'
         write(IOS_VAR,'(i0)') 4
         write(IOS_VAR,'(i0,1x,i0,1x,i0,1x,i0)') 1, 2, 3, 4 
         write(IOS_VAR,'(i0)') 4*VMD%nbElement
! TABLE DE NUMEROTATION           
         do e = 1,VMD%nbElement
            idum = VMD%nbDOF + (i-1)*4*VMD%nbElement + (e-1)*4
            write(IOS_VAR,'(i0)') idum + 1
            write(IOS_VAR,'(i0)') idum + 2
            write(IOS_VAR,'(i0)') idum + 3
            write(IOS_VAR,'(i0)') idum + 4
          
!             write(IOS_VAR,'(i0)') VMD%nbDOF+(e-1)*VMD%nbOpt*4+(i-1)*4+1
!             write(IOS_VAR,'(i0)') VMD%nbDOF+(e-1)*VMD%nbOpt*4+(i-1)*4+2
!             write(IOS_VAR,'(i0)') VMD%nbDOF+(e-1)*VMD%nbOpt*4+(i-1)*4+3
!             write(IOS_VAR,'(i0)') VMD%nbDOF+(e-1)*VMD%nbOpt*4+(i-1)*4+4
         enddo           
      enddo
      close(IOS_VAR)

      err = OK()
      return
      end subroutine WriteVariable
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine qsortTbl1_Tbl2(Tbl1, Tbl2, left,right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: Tbl1
      integer, dimension(:)                      :: Tbl2
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      integer                                    :: pivot       
      integer                                    :: itmp              

! LE TRI RAPIDE
      if( left < right) then
         i = left
         j = right
         pivot = Tbl1((i+j)/2)

         do while (i <= j)
            do while (Tbl1(i) < pivot) 
               i = i+1
            enddo

            do while (Tbl1(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j) then
! table 1
               itmp    = Tbl1(i)
               Tbl1(i) = Tbl1(j)
               Tbl1(j) = itmp
! table2
               itmp    = Tbl2(i)
               Tbl2(i) = Tbl2(j)
               Tbl2(j) = itmp

               i = i+1
               j = j-1
            endif
         enddo
         call qsortTbl1_Tbl2(Tbl1, Tbl2, left, j)
         call qsortTbl1_Tbl2(Tbl1, Tbl2, i, right)
      endif
      end subroutine qsortTbl1_Tbl2
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine dqsortTbl1_Tbl2(Tbl1, Tbl2, left,right)
      implicit none  
! ARGUMENTS
      double precision, dimension(:)             :: Tbl1
      double precision, dimension(:)             :: Tbl2
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      double precision                           :: pivot            

      double precision                           :: dtmp      

! LE TRI RAPIDE
      if( left < right) then
         i = left
         j = right
         pivot = Tbl1((i+j)/2)

         do while (i <= j)
            do while (Tbl1(i) < pivot) 
               i = i+1
            enddo

            do while (Tbl1(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j) then
! table 1
               dtmp    = Tbl1(i)
               Tbl1(i) = Tbl1(j)
               Tbl1(j) = dtmp
! table2
               dtmp    = Tbl2(i)
               Tbl2(i) = Tbl2(j)
               Tbl2(j) = dtmp

               i = i+1
               j = j-1
            endif
         enddo
         call dqsortTbl1_Tbl2(Tbl1, Tbl2, left, j)
         call dqsortTbl1_Tbl2(Tbl1, Tbl2, i, right)
      endif
      end subroutine dqsortTbl1_Tbl2
!======================================================================!
!                                                                      !
!======================================================================!
      recursive subroutine qsortPerCnd(el1, el2, x_xt, left,right)
      implicit none  
! ARGUMENTS
      integer, dimension(:)                      :: el1
      integer, dimension(:)                      :: el2
      double precision, dimension(:,:)           :: x_xt
      integer                                    :: left
      integer                                    :: right

! VARIABLES
      integer                                    :: i           
      integer                                    :: j           
      integer                                    :: pivot       
      integer                                    :: itmp        

      double precision                           :: dtmp 
      double precision, dimension(6)             :: xtmp

! LE TRI RAPIDE
      if( left < right) then
         i = left
         j = right
         pivot = el1((i+j)/2)

         do while (i <= j)
            do while (el1(i) < pivot) 
               i = i+1
            enddo

            do while (el1(j) > pivot)
               j = j-1
            enddo

! PERMUTATIONS
            if(i <= j) then
! table 1
               itmp    = el1(i)
               el1(i) = el1(j)
               el1(j) = itmp
! table2
               dtmp   = el2(i)
               el2(i) = el2(j)
               el2(j) = dtmp

               xtmp    = x_xt(:,i)
               x_xt(:,i) = x_xt(:,j)
               x_xt(:,j) = xtmp

               i = i+1
               j = j-1
            endif
         enddo
         call qsortPerCnd(el1, el2, x_xt, left, j)
         call qsortPerCnd(el1, el2, x_xt, i, right)
      endif
      end subroutine qsortPerCnd
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine AllocFluxTbl(VMD, ED, err)
      implicit none 
! ARGUMENTS
      type(VirtMeshData), intent(inout)         :: VMD
      type(ElementData), intent(in)             :: ED
      integer, intent(out)                      :: err

! VARIABLE
      character(len=16)                         :: InterpTypeF
      character(len=16)                         :: InterpTypeTau
      character(len=16)                         :: InterpTypeSij
      character(len=16)                         :: InterpTypeH
      character(len=16)                         :: InterpTypeE
      character(len=16)                         :: InterpTypeHVect
      integer                                   :: nbElVert
      integer                                   :: nbElEdge
      logical                                   :: ldum
      logical                                   :: ldum1 
      integer                                   :: idum

! CHERCHE LE TYPE D'INTERPOLANT DE TAU ET F
      InterpTypeF   = getVarInterpType(ED, 'F1', err)
      InterpTypeTau = getVarInterpType(ED, 'T11', err)
      InterpTypeSij = getVarInterpType(ED, 'S11', err)
      InterpTypeH   = getVarInterpType(ED, 'H1', err)
      InterpTypeE   = getVarInterpType(ED, 'E1', err)
      InterpTypeHVect = getVarInterpType(ED, 'H', err)

! CHERCHE LES INFORMATIONS SUR L'ELEMENT DE REFERENCE
      nbElVert = getElNbVert(ED,err)
      nbElEdge = getElNbEdge(ED,err)

      if(
     &   InterpTypeF=='P1LAGRDG' .OR. InterpTypeTau=='P1LAGRDG' .OR.
     &   InterpTypeH=='P1LAGRDG' .OR. InterpTypeE=='P1LAGRDG' .OR.
     &   InterpTypeSij=='P1LAGRDG' ) 
     &   VMD%FT%isP1 = .true.

      ldum = .false.
      if(
     &   InterpTypeF=='P2LAGRDG' .OR. InterpTypeTau=='P2LAGRDG' .OR.
     &   InterpTypeH=='P2LAGRDG' .OR. InterpTypeE=='P2LAGRDG' .OR.
     &   InterpTypeSij=='P2LAGRDG' ) 
     &   ldum = .true.

      ldum1 = .false.
      if(InterpTypeHVect=='NEDELECI0DG') ldum1 = .true.

! ALLOCATION DES TABLES
      if(ldum)then 
         VMD%FT%isP2 = .true.
         VMD%FT%isP1 = .true.
         idum        = (nbElVert+nbElEdge)*VMD%nbElement
         
         allocate(VMD%FT%faceNumP(idum,4), stat=err)
         allocate(VMD%FT%ElNumP(idum,4), stat=err)

      elseif(VMD%FT%isP1)then
         idum = (nbElVert)*VMD%nbElement
         allocate(VMD%FT%faceNumP(idum,4), stat=err)
         allocate(VMD%FT%ElNumP(idum,4), stat=err)
      endif

      if(ldum1)then 
         VMD%FT%isN1 = .true.
         idum = nbElEdge*VMD%nbElement
         allocate(VMD%FT%FaceNumV(idum,4), stat=err)
         allocate(VMD%FT%ElNumV(idum,4), stat=err)
      endif 

      if(err/=0)then
          err = MEMORY_ERR()
          call WriteErrMessage(err,'AllocFluxTbl')
          return
      endif
      err = OK()

      return
      end subroutine AllocFluxTbl
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FluxExtNode(VMD,ED,err)
      implicit none
! ARGUMENTS
      type(VirtMeshData), intent(inout)            :: VMD
      type(ElementData), intent(in)                :: ED
      integer, intent(out)                         :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: l
      integer                                   :: neiE
      integer                                   :: neiF
      integer,dimension(:,:),pointer            :: elFaceGraph  =>NULL()
      integer,dimension(:,:),pointer            :: elEdgeGraph  =>NULL()
      integer                                   :: elOffSet 
      integer                                   :: elOffsetVect
      integer                                   :: elNbVert
      integer                                   :: elNbEdgeNode
      integer                                   :: elNbFaceNode
      integer                                   :: elNbIntNode
      integer                                   :: elNbFaceVert
      integer                                   :: elNbEdge
      integer                                   :: elNbFace       
      integer                                   :: elFNbIntNode
      integer                                   :: elTauNbIntNode
      integer                                   :: nbElTotNode
      integer,dimension(4)                      :: vectFace
      integer,dimension(4)                      :: vectFaceAssEl
      integer,dimension(4)                      :: vectFace1 
      integer,dimension(4)                      :: vectFaceAssEl1
      integer,dimension(4,4)                    :: MappingMat
      integer,dimension(4,3)                    :: Face2Edge
      integer                                   :: noeud1
      integer                                   :: noeud2
      integer                                   :: position1
      integer                                   :: position2
      integer                                   :: positionNdEdge
      integer                                   :: positionEdge 
      integer,dimension(:),pointer              :: tempVect
      character(len=16)                         :: InterpTypeF
      character(len=16)                         :: InterpTypeTau
      character(len=8)                          :: filename
      integer                                   :: a
      integer                                   :: idum  
      logical                                   :: notFound
      logical                                   :: isPeriodicFace

      integer                                   :: rank 

! ACQUISITION DU RANG 
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
! VERIFICATION
      if(.not. VMD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'FluxExtNode')
         return 
      endif 
! ATTENTION : ON CONSIDERE QUE LES NUMEROS DE NOEUD D SE SUIVENT AU SEIN 
!             D'UN MEME ELEMENT

! CREATION DU MAPPING
! ATTENTION : ON CONSIDERE UN TETRAHEDRE
! EX. MappingMat(i,j) = k : LES NOEUDS GEO CORRESPONDANT AUX POSITIONS
! i ET j ENCADRENT LE NOEUD SUR LE EDGE k
! NOTE : POUR LES EDGES ELEMENTS, ON UTILISE LA MEME TABLE, MAIS ON 
! SOUSTRAIT LE NOMBRE DE NOEUD SUR LES SOMMETS POUR AVOIR LA POSITION 
! DANS LA TABLE. 
      MappingMat      = 0
      MappingMat(1,2) = 5
      MappingMat(1,3) = 7
      MappingMat(1,4) = 8
      MappingMat(2,3) = 6
      MappingMat(2,4) = 9
      MappingMat(3,4) = 10
      MappingMat(2,1) = MappingMat(1,2)
      MappingMat(3,1) = MappingMat(1,3)
      MappingMat(4,1) = MappingMat(1,4)
      MappingMat(3,2) = MappingMat(2,3)
      MappingMat(4,2) = MappingMat(2,4)
      MappingMat(4,3) = MappingMat(3,4)

! MAPPING ENTRE LES FACES ET LES EDGES 
! EX. Face2Edge(i,j) : LA FACE i CONTIENT LE EDGE j QUI EST 
! NUMEROTE PAR CE QUE Face2Edge(i,j) EGALE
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

! RECUPERE LES CARACTERISTIQUES DE L ELEMENT DE REFERENCE
      nbElTotNode = getVarElNbNode(ED,'',err)
      nbElTotNode = nbElTotNode + getVarElNbDNode(ED,'',err)

      elNbEdgeNode = getElVarNbEdgeNode(ED, '', err)
      elNbFaceNode = getElVarNbFaceNode(ED, '', err)
      elNbIntNode  = getElVarNbIntNode(ED, '', err)

      elNbVert     = getElNbVert(ED, err)
      elNbFaceVert = getElNbFaceVert(ED, err)

      elNbEdge     = getElNbEdge(ED, err)
      elNbFace     = getElNbFace(ED, err)

      InterpTypeF   = getVarInterpType(ED, 'F1', err)
      InterpTypeTau = getVarInterpType(ED, 'T11', err)

! CALCUL DU OFFSET AU SEIN DE LA CONNECTIVITE POUR UN ELEMENT
! ATTENTION : -POUR LA RENUMEROTATION, ON DOIT AJOUTER 1 PUISQUE ON L 
!              ADDITIONNE AU RESULTAT DE elFaceGraph
!             -LE = EVITE LE PROBLEME DE S'OCCUPER D'AJUSTER LE NOMBRE DE
!              NOEUD INTERIEUR
!             -VU QU'ON VEUT UN MAPPING, ON CHOISIT LA DERNIERE 
!              COMPOSANTE DE TAU (TAU33) POUR CREER LA TABLE DE 
!              CORRESPONDANCE. DE TOUTE MANIERE, LES COMPOSANTES ONT LE 
!              MEME NOMBRE DE DDL

         elOffSet = getVarElNbNode(VMD%ED,'',err) + 
     &              getVarElNbVect(VMD%ED,'', err) + 1 

         elOffsetVect = elOffSet + GetVarElNbDNode(VMD%ED,'',err)

! ET S'ASSURER QUE P2 PEUT ETRE BIEN CALCULE QUI A ASSEZ DE NOEUDS (SOMMET ET ARRETE)
! IL FAUT CHOISIR LE OFFSET DE SORTE QU'IL COMMENCE AU PLUS RICHE
! APRES DANS LA FONCTION GETFLUXTABLE, ON AJUSTE LE OFFSET POUR L'AUTRE

!  ALLOCATION DES TABLES
      allocate(tempVect(nbElTotNode-elOffset+1),stat=err)
      if(err/=0)then
          err = MEMORY_ERR()
          call WriteErrMessage(err,'FluxExtNode')
          return
      endif
!  RECUPERE LES TABLES SUR L ELEMENT DE REFERENCE
      call getElFaceGraph(ED, elFaceGraph, err)
      call getElEdgeGraph(ED, elEdgeGraph, err)

! CONSTRUCTION DES NUMEROTATIONS POUR LES FACES
      do i = 1, VMD%nbElement

         do j = 1, elNbFace
            isPeriodicFace = .false. 
! INITIALISATION DES TABLES DE NUMEROTATION A L ELEMENT AUQUEL
! APPARTIENT LE NOEUD
! CECI PERMET DE GERER LES NOEUDS QUI N APPARTIENNENT PAS A LA FACE
! PENDANT LE CALCUL DE L INTEGRALE SURFACIQUE, ILS SERONT IGNORES PAR 
! CONSTRUCTION
            if(VMD%FT%isP2)then
               VMD%FT%faceNumP(((elNbVert+elNbEdge)*(i-1)+1):
     &                 ((elNbVert+elNbEdge)*(i-1)+elNbVert+elNbEdge),j)= 
     &              VMD%connect(elOffset:elOffSet+elNbVert+elNbEdge-1,i)

               VMD%FT%ElNumP(((elNbVert+elNbEdge)*(i-1)+1):
     &            ((elNbVert+elNbEdge)*(i-1)+elNbVert+elNbEdge),j)= i

! ON VA CHERCHER LES SOMMETS
               vectFace = VMD%FT%faceNumP(((elNbVert+elNbEdge)*(i-1)+1):  
     &            ((elNbVert+elNbEdge)*(i-1)+elNbVert),j)
            elseif(VMD%FT%isP1)then

               VMD%FT%faceNumP((elNbVert*(i-1)+1):  
     &            (elNbVert*(i-1)+elNbVert),j)=
     &                     VMD%connect(elOffset:elOffSet+elNbVert-1,i) 
               VMD%FT%ElNumP((elNbVert*(i-1)+1):  
     &            (elNbVert*(i-1)+elNbVert),j)= i

! ON VA CHERCHER LES SOMMETS
               vectFace = VMD%FT%faceNumP((elNbVert*(i-1)+1):  
     &            (elNbVert*(i-1)+elNbVert),j)
            endif

            if(VMD%FT%isN1)then       

               VMD%FT%faceNumV((elNbEdge*(i-1)+1):  
     &            (elNbEdge*(i-1)+elNbEdge),j)=
     &             VMD%connect(elOffsetVect:elOffsetVect+elNbEdge-1,i) 
               VMD%FT%ElNumV((elNbEdge*(i-1)+1):  
     &            (elNbEdge*(i-1)+elNbEdge),j)= i

            endif

! ON INITIALISE LES ELEMENTS CORRESPONDANTS A L AUTO-REFERENCE
            vectFaceAssEl = i

! ON IDENTIFIE L'ELEMENT QUI PARTAGE LA FACE 
            neiE = VMD%neighbor(i,j,1)
            if(neiE==0)then
! ON REGARDE S'IL Y A UNE CONDITION PÉRIODIQUE 
               if(VMD%isPeriodic .and. VMD%cdnPeriodicDG(i,j,1)/=0)then
                  neiE = VMD%cdnPeriodicDG(i,j,1)
                  l = 1
                  notFound = .true. 
                  do while(notFound)
                     if(VMD%cdnPeriodicDG(neiE,l,1) == i)then
                        neiF = l 
                        a = VMD%cdnPeriodicDG(neiE,l,2)
                        notFound = .false. 
                     endif
                     l = l + 1
                  enddo
                  isPeriodicFace = .true. 
               else 
                  neiE=i
                  neiF=j
               endif 
            else
! ON IDENTIFIE LA FACE QUI CORRESPOND DU POINT DE VUE DE CET ELEMENT
               neiF = VMD%neighbor(i,j,2)
            endif

! NOTE LES NOEUDS CORRESPONDANTS
            do l = 1, elNbFaceVert

               if(isPeriodicFace)then 

                  if(VMD%FT%isP1)then  
                     idum = elFaceGraph(l,j)
                     idum=VMD%cdnPeriodicDGNod(VMD%connect(idum,i),j,a)
                     if(
     &                idum-VMD%connect(elFaceGraph(1,neiF),neiE)==0
     &                 )then
                        vectFace(elFaceGraph(l,j)) = VMD%connect
     &                  (
     &                  (elFaceGraph(1,neiF)+elOffSet-1),
     &                  neiE
     &                  )
                        vectFaceAssEl(elFaceGraph(l,j)) = neiE
                     elseif(
     &                idum-VMD%connect(elFaceGraph(2,neiF),neiE)==0
     &                      )then
                        vectFace(elFaceGraph(l,j)) = VMD%connect
     &                  (
     &                  (elFaceGraph(2,neiF)+elOffSet-1),
     &                  neiE
     &                  )
                        vectFaceAssEl(elFaceGraph(l,j)) = neiE 
                     elseif(
     &                idum-VMD%connect(elFaceGraph(3,neiF),neiE)==0
     &                     )then
                        vectFace(elFaceGraph(l,j)) = VMD%connect
     &                  (
     &                  (elFaceGraph(3,neiF)+elOffSet-1),
     &                  neiE
     &                  )
                        vectFaceAssEl(elFaceGraph(l,j)) = neiE

                     else 
                       err = INVALID_ARG_ERR()
                       call WriteErrMessage(err,'FluxExtNode0')
                       return
                     endif

                  endif

                  if(VMD%FT%isP2)then 
! ICI l EST CONSIDERE COMME LE NOMBRE DE EDGE SUR LA FACE 
                     idum = Face2Edge(j,l)
                     noeud1 = VMD%connect(elEdgeGraph(1,idum),i)
                     noeud2 = VMD%connect(elEdgeGraph(2,idum),i)
                     noeud1 = VMD%cdnPeriodicDGNod(noeud1,j,a)
                     noeud2 = VMD%cdnPeriodicDGNod(noeud2,j,a)
                     vectFace1 = VMD%connect(1:elNbVert, neiE)
! LEUR POSITION COLONNE DANS LA LIGNE DE L'ELEMENT DANS LE TABLEAU 
! CONNECT                
                     position1 = 
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud1))
                     position2 =
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud2))
                  
                     if(position1 /= 0 .and. position2 /=0)then
! ON CHERCHE LA POSITION DU NOEUD SUR L'ARRETE DANS CONNECT. A NOTER, ON
! PREND EN CONSIDERATION QUE L'ELEMENT DU CHAMP DE VITESSE EST PLUS 
! RICHE QUE CELUI DE F OU TAU.
                        positionNdEdge=MappingMat(position1,position2)

! ON TROUVE LE NOEUD ANALOGUE DANS L'ELEMENT ASSOCIE ET ON L'INSERE
                        VMD%FT%faceNumP
     &                  ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) = 
     &                  VMD%connect(positionNdEdge+elOffSet-1,neiE)
                        VMD%FT%ElNumP
     &                   ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) =
     &                   neiE 
                     else 

                         positionNdEdge = 
     &                   MappingMat(elEdgeGraph(1,l),elEdgeGraph(2,l))
                        VMD%FT%faceNumP
     &                   ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) = 
     &                     VMD%connect(positionNdEdge+elOffSet-1,i)
                        VMD%FT%ElNumP
     &                   ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) = 
     &                     i

                     endif

                  endif 


                  if(VMD%FT%isN1)then
! ICI l EST CONSIDERE COMME LE NOMBRE DE EDGE SUR LA FACE 
                     idum = Face2Edge(j,l)
                     noeud1 = VMD%connect(elEdgeGraph(1,idum),i)
                     noeud2 = VMD%connect(elEdgeGraph(2,idum),i)
                     noeud1 = VMD%cdnPeriodicDGNod(noeud1,j,a)
                     noeud2 = VMD%cdnPeriodicDGNod(noeud2,j,a)
                     vectFace1 = VMD%connect(1:elNbVert, neiE)
! LEUR POSITION COLONNE DANS LA LIGNE DE L'ELEMENT DANS LE TABLEAU 
! CONNECT                
                     position1 = 
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud1))
                     position2 =
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud2))
                  
                     if(position1 /= 0 .and. position2 /=0)then
                        positionEdge = MappingMat(position1,position2)
     &                   - elNbVert

                        VMD%FT%faceNumV(elNbEdge*(i-1)+idum,j) = 
     &                  VMD%connect(elOffsetVect+positionEdge-1,neiE)

                        VMD%FT%ElNumV(elNbEdge*(i-1)+idum,j) = neiE 

                     endif

                  endif

               else

                  if(VMD%FT%isP1)then
                     if(
     &                  VMD%connect(elFaceGraph(1,neiF),neiE)
     &                  -VMD%connect(elFaceGraph(l,j),i)==0
     &               )then
                        vectFace(elFaceGraph(l,j)) = VMD%connect
     &                  (
     &                  (elFaceGraph(1,neiF)+elOffSet-1),
     &                  neiE
     &                  )
                        vectFaceAssEl(elFaceGraph(l,j)) = neiE
                     elseif(
     &                  VMD%connect(elFaceGraph(2,neiF),neiE)
     &                  -VMD%connect(elFaceGraph(l,j),i)==0
     &                  )then
                        vectFace(elFaceGraph(l,j))= VMD%connect
     &                  (
     &                  (elFaceGraph(2,neiF)+elOffSet-1),
     &                  neiE
     &                  )
                        vectFaceAssEl(elFaceGraph(l,j)) = neiE
                     elseif(
     &                  VMD%connect(elFaceGraph(3,neiF),neiE)
     &                  -VMD%connect(elFaceGraph(l,j),i)==0
     &                  )then
                        vectFace(elFaceGraph(l,j))= VMD%connect
     &                  (
     &                  (elFaceGraph(3,neiF)+elOffSet-1),
     &                  neiE
     &                  )
                        vectFaceAssEl(elFaceGraph(l,j)) = neiE
                     else
                        err = INVALID_ARG_ERR()
                        call WriteErrMessage(err,'FluxExtNode1')
                        return
                     endif
                  endif


                  if(VMD%FT%isN1)then
! ICI l EST CONSIDERE COMME LE NOMBRE DE EDGE SUR LA FACE 
                     idum = Face2Edge(j,l)
                     noeud1 = VMD%connect(elEdgeGraph(1,idum),i)
                     noeud2 = VMD%connect(elEdgeGraph(2,idum),i)
                     vectFace1 = VMD%connect(1:elNbVert, neiE)
! LEUR POSITION COLONNE DANS LA LIGNE DE L'ELEMENT DANS LE TABLEAU 
! CONNECT                
                     position1 = 
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud1))
                     position2 =
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud2))
                  
                     if(position1 /= 0 .and. position2 /=0)then
                        positionEdge = MappingMat(position1,position2)
     &                  - elNbVert
                        VMD%FT%faceNumV(elNbEdge*(i-1)+idum,j) = 
     &                  VMD%connect(elOffsetVect+positionEdge-1,neiE)

                        VMD%FT%ElNumV(elNbEdge*(i-1)+idum,j) = neiE 

                     endif
                  endif

                  if(VMD%FT%isP2)then 
! ICI l EST CONSIDERE COMME LE NOMBRE DE EDGE SUR LA FACE 
                     idum = Face2Edge(j,l)
                     noeud1 = VMD%connect(elEdgeGraph(1,idum),i)
                     noeud2 = VMD%connect(elEdgeGraph(2,idum),i)
                     vectFace1 = VMD%connect(1:elNbVert, neiE)
! LEUR POSITION COLONNE DANS LA LIGNE DE L'ELEMENT DANS LE TABLEAU 
! CONNECT                
                     position1 = 
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud1))
                     position2 =
     &                maxloc(vectFace1,dim=1,mask=(vectFace1==noeud2))
                  
                     if(position1 /= 0 .and. position2 /=0)then
! ON CHERCHE LA POSITION DU NOEUD SUR L'ARRETE DANS CONNECT. A NOTER, ON
! PREND EN CONSIDERATION QUE L'ELEMENT DU CHAMP DE VITESSE EST PLUS 
! RICHE QUE CELUI DE F OU TAU.
                        positionNdEdge=MappingMat(position1,position2)

! ON TROUVE LE NOEUD ANALOGUE DANS L'ELEMENT ASSOCIE ET ON L'INSERE
                        VMD%FT%faceNumP
     &                    ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) = 
     &                     VMD%connect(positionNdEdge+elOffSet-1,neiE)
                        VMD%FT%ElNumP
     &                    ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) = 
     &                     neiE 
                     else 

                        positionNdEdge = 
     &                   MappingMat(elEdgeGraph(1,l),elEdgeGraph(2,l))
                        VMD%FT%faceNumP
     &                   ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) = 
     &                     VMD%connect(positionNdEdge+elOffSet-1,i)
                        VMD%FT%ElNumP
     &                  ((elNbVert+elNbEdge)*(i-1)+elNbVert+idum,j) = i

                     endif

                  endif 
               endif
            enddo
           
            if(VMD%FT%isP2)then
! NOEUDS SUR LES SOMMETS
               VMD%FT%faceNumP(((elNbVert+elNbEdge)*(i-1)+1):
     &                 ((elNbVert+elNbEdge)*(i-1)+elNbVert),j)= vectFace

               VMD%FT%ElNumP(((elNbVert+elNbEdge)*(i-1)+1):
     &            ((elNbVert+elNbEdge)*(i-1)+elNbVert),j)= vectFaceAssEl

            elseif(VMD%FT%isP1)then
               VMD%FT%faceNumP((elNbVert*(i-1)+1):
     &                      (elNbVert*(i-1)+elNbVert),j)= vectFace
               VMD%FT%ElNumP((elNbVert*(i-1)+1):
     &                      (elNbVert*(i-1)+elNbVert),j)= vectFaceAssEl
       
            endif

          enddo

      enddo
!          write(6,*) size(VMD%FT%FaceNumV,1), size(VMD%FT%FaceNumV,2)
!       do j = 1,size(VMD%FT%FaceNumV,1)
!       write(911+rank,*) VMD%FT%FaceNumV(j,1),VMD%FT%FaceNumV(j,2),
!      & VMD%FT%FaceNumV(j,3),
!      &VMD%FT%FaceNumV(j,4)
!       enddo
!  DESALLOCATION DES TABLES
      if(associated(tempVect)) deallocate(tempVect)
      nullify(elFaceGraph)
      nullify(elEdgeGraph)
      nullify(tempVect)
      return
      end subroutine FluxExtNode
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshTagFace(MD, TagFace, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer,dimension(:,:),pointer,intent(out):: TagFace
      integer, intent(out)                      :: err 
      
!VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         nullify(TagFace)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDirCndTag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      TagFace => MD%LOC%TagFace

      err = OK()
      return
      end subroutine getMeshTagFace 
!======================================================================!
!                                                                      !
!======================================================================!
      logical function getMeshIsP2DG(MD, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err 
      
!VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         getMeshIsP2DG = .false.
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDirCndTag')
         return 
      endif

      getMeshIsP2DG = MD%LOC%FT%isP2

      err = OK()
      return
      end function getMeshIsP2DG  
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isMeshVarDisc(MD, VarName, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      character(len=*), intent(in)                    :: VarName
      integer, intent(out)                            :: err 

! VARIABLES
      integer                                         :: ID

!VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         isMeshVarDisc = .false.
         err = FAILURE()
         call WriteErrMessage(err, 'isMeshVarDisc')
         return 
      endif

! DONNER LA VALEUR DE DISC POUR LA VARIABLE VAR
      ID         = getVarID(VarName,err) 
      isMeshVarDisc = MD%LOC%Var(ID)%disc

      err = OK()
      return
      end function isMeshVarDisc
!======================================================================!
!                                                                      !
!======================================================================! 
      double precision function getVectSOLRaviartThomas
     &   (
     &   var, tagList, nbTag, Quad2D, Weight2D, nbQuad2D, coord1,  
     &   coord2, coord3, ind1, ind2, ind3, t, err
     &   )
      implicit none 

! ARGUMENT(S)
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: tagList
      integer, intent(in)                             :: nbTag
      double precision, dimension(:,:), intent(in)    :: Quad2D
      double precision, dimension(:), intent(in)      :: Weight2D
      integer, intent(in)                             :: nbQuad2D
      double precision, dimension(:), intent(in)      :: coord1
      double precision, dimension(:), intent(in)      :: coord2
      double precision, dimension(:), intent(in)      :: coord3
      integer, intent(in)                             :: ind1
      integer, intent(in)                             :: ind2
      integer, intent(in)                             :: ind3
      double precision, intent(in)                    :: t
      integer                                         :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      integer                                   :: flag0
      integer                                   :: flag1
      integer                                   :: tag
      double precision                          :: ddum 
      double precision, dimension(3)            :: dtmp    
      double precision, dimension(3)            :: normalVect
      double precision, dimension(3)            :: coord
      double precision, dimension(3)            :: baryFaceCoord 
      double precision, dimension(3,3)          :: TriaVert 
      integer, dimension(4), parameter          :: NodExclu =(/4,3,1,2/)
      double precision                          :: sign
      double precision                          :: jac2D 
      character(len=32)                         :: message

! RECHERCHE DU FLAG
      i       = 1
      flag0   = 0
      flag1   = 0
      tag     = 0

! DIRICHLET VECTORIEL
      do i = 1, nbTag 
         call Dirichlet(trim(var),tagList(i),coord1,t,flag1,dtmp)
! PRIORITE AU FLAG LE PLUS ELEVE.
! EN D'AUTRES TERMES UNE CONDITION MUNIE D'UN FLAG PLUS ELEVE
! PRIME SUR LES AUTRES.
         if(flag1 > flag0)then
            flag0 = flag1
            tag   = tagList(i)
         endif
      enddo
! ATTENTION : ON NE REORDONNE PAS LES SOMMETS POUR QUE CE SOIT 
!             CONSISTANT AVEC LES FONCTIONS TESTS. DANS L'INTERPOLATION,
!             ON TIENDRA COMPTE DU SIGNE.

! ON "PROJECTE" POUR OBTENIR LE COEFFICIENT
      getVectSOLRaviartThomas  = 0.0d0
      triaVert(:,1) = coord1 
      triaVert(:,2) = coord2 
      triaVert(:,3) = coord3

      if(flag0 > 0)then
         jac2D = AreaJacobian(triaVert, normalVect)  

! ACQUISITION DU SIGNE VENANT DE LA CONVENTION DE L'ORIENTATION
         sign = FaceVectSign(ind1,ind2,ind3)

! TRANSFERT DES POINTS DE GAUSS DU TRIANGLE 2D SUR LA FACE DU
! TETRAEDRE 
         do k = 1, nbQuad2D
            call El2DEl3DK
     &           (
     &            Quad2D(:,k), triaVert, coord, err
     &           ) 
            call Dirichlet(trim(var), tag, coord, t, flag0, dtmp)
            
            getVectSOLRaviartThomas = getVectSOLRaviartThomas 
     &                 + (normalVect(1)*dtmp(1)
     &                 +  normalVect(2)*dtmp(2)
     &                 +  normalVect(3)*dtmp(3))*Weight2D(k)
         enddo
         getVectSOLRaviartThomas=getVectSOLRaviartThomas*sign*abs(jac2D)
         getVectSOLRaviartThomas = 2.0d0*getVectSOLRaviartThomas
      endif

      return 
      end function getVectSOLRaviartThomas
!======================================================================!
!                                                                      !
!======================================================================!
! ***** ON N'A PAS BESOIN DE TOUCHER AUX FONCTIONS ET ROUTINES AU-DESSUS
! ***** DE CETTE LIGNES. ON CONSTRUIT UN INTERFACE AU MAILLAGE VIRTUEL.
! ***** QUAND L'INTERFACE SERA COMPLETEE TOUT DEVRAIT PASSER SANS FAIRE
! ***** BOUM!

!           FONCTIONS ET ROUTINES POUR MESHDATA

!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine MeshInitialize(MD, ED, QD, isDG, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      type(ElementData), intent(inout), pointer    :: ED
      type(QuadratureData), intent(inout), pointer :: QD
      logical, intent(in)                          :: isDG
      integer, intent(out)                         :: err
      
! VARIABLES
!       integer                                      :: rank 
   
! INITIALISATION DU MAILLAGE GLOBAL
      allocate(MD%GLB,stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'MeshInitialize')
         return 
      endif
      call VirtMeshInitialize(MD%GLB, ED, QD, isDG, err)
      
! SAUVEGARDES
      MD%GLBNBDOF     = MD%GLB%NbDOF
      MD%GLBNBUNKNOWN = MD%GLB%nbUnknown
      MD%GLBNBGEONODE = MD%GLB%nbGeoNode
      MD%GLBNBOPTDOF  = MD%GLB%nbOptDOF
      MD%GLBNBELEMENT = MD%GLB%nbElement

! DECOMPOSITION DU DOMAINE
      call DomainDecomp(MD, MD%GLB, err)
      
! CONSTRUCTION DE LA RESTRICTION ET DE L'EXTENSION
! INITIALISATION DU MAILLAGE LOCAL
      allocate(MD%LOC,stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'MeshInitialize')
         return 
      endif

      call LocalVirtMeshInitialize(MD,MD%GLB,MD%LOC,isDG,err)

      call BuildRestExps(MD, MD%GLB, MD%LOC, err) 

      if(isDG)then 
        call BuildMeshDGVectSharedNode(MD, MD%GLB, MD%LOC, err)
      endif

      MD%INITIALIZED = .true.
      err = OK()
      end subroutine MeshInitialize
!======================================================================!
!                                                                      !
!======================================================================!  
      logical function isMeshInitialized(MD)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      
      isMeshInitialized = MD%INITIALIZED
      return
      end function isMeshInitialized      
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine MeshFinalize(MD, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      integer, intent(out)                         :: err
   
! DESTRUCTION DU MAILLAGE GLOBAL (SI PAS DEJA FAITE)
!       call VirtMeshFinalize(MD%GLB, err)

! DESTRUCTION DU MAILLAGE LOCAL
      call VirtMeshFinalize(MD%LOC, err)

! DESTRUCTION DES TABLES DE COMMUNICATION 
      if(associated(MD%eMetisPart))        deallocate(MD%eMetisPart)
      if(associated(MD%EPART))             deallocate(MD%EPART)
      if(associated(MD%EPERM))             deallocate(MD%EPERM)
      if(associated(MD%NPART))             deallocate(MD%NPART)
      if(associated(MD%EXPAND))            deallocate(MD%EXPAND)
      if(associated(MD%RESTRICT))          deallocate(MD%RESTRICT)
      if(associated(MD%WEIGHT))            deallocate(MD%WEIGHT)
!       if(associated(MD%SHARE_PART_GLB))     deallocate(MD%SHARE_PART_GLB)
      if(associated(MD%SHARE_PART))        deallocate(MD%SHARE_PART)
      if(associated(MD%EXPAND_DG))         deallocate(MD%EXPAND_DG)
      if(associated(MD%OFF_SET_VAR_DG))    deallocate(MD%OFF_SET_VAR_DG)

      nullify(MD%eMetisPart)
      nullify(MD%EPART)
      nullify(MD%EPERM)
      nullify(MD%NPART)
      nullify(MD%EXPAND)
      nullify(MD%RESTRICT)
      nullify(MD%WEIGHT)
!       nullify(MD%SHARE_PART_GLB)
      nullify(MD%SHARE_PART)
      nullify(MD%EXPAND_DG)
      nullify(MD%OFF_SET_VAR_DG)

      MD%NB_SHARE     = 0

      MD%INITIALIZED  =.false.

      err = OK()
      end subroutine MeshFinalize            
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DomainDecomp(MD, VMD, err)
      implicit none  
! ARGUMENT(S)
      type(MeshData), intent(inout)                        :: MD
      type(VirtMeshData), intent(in)                       :: VMD
      integer, intent(out)                                 :: err

! VARIABLE(S)
      character(CST_BUFFLEN)                    :: buffer       = ''
      integer                                   :: i            = 0 
      integer                                   :: j            = 0 
      integer                                   :: k            = 0
      integer                                   :: FINDEX       = 0
      integer                                   :: LINDEX       = 0
      integer                                   :: idum
      integer                                   :: itmp
      integer                                   :: imax
      integer                                   :: rank
      integer                                   :: nbProc
      integer, dimension(:), pointer            :: pdum         =>NULL()
      integer, dimension(:), pointer            :: Tetra        =>NULL()
      integer                                   :: nbElVert
      
      double precision                          :: ti,tf
      character(len=CST_BUFFLEN)                :: from
      
! INITIALISATION
      from = 'DomainDecomp'
      
! ACQUISITION DU RANG 
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      call MPI_COMM_SIZE(MPI_COMM_WORLD,nbProc,err)
      
      if(rank == 0)then 
         call cpu_time(time=ti)
      
! PARTITIONNEMENT DU MAILLAGE AVEC METIS
         nbElVert = getElNbVert(VMD%ED, err)
         allocate(MD%EPART(VMD%nbElement), stat=err)
         if(err==0) allocate(MD%eMetisPart(VMD%nbElement), stat=err)
         if(err==0) allocate(MD%NPART(VMD%nbGeoNode), stat=err)
         if(err==0) allocate(Tetra(4*VMD%nbElement), stat = err)
         if(err /= 0) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, from)
            return 
         endif

! CONSTRUCTION DE TETRA
         do i = 1, VMD%nbElement
            j = (nbElVert)*(i-1)+1
            k = j+nbElVert - 1
            Tetra(j:k) = VMD%connect(1:nbElVert,i)
         enddo

! PARTITIONNEMENT 
         open(unit=IOS_MESH, file=IOS_MESHFILE, action='read')
         rewind(IOS_MESH)   
         read(IOS_MESH,*) buffer, idum
         close(IOS_MESH)
         if(idum == 1)then 
            call ReadPartition(MD, VMD, err)  
         else
            call METIS_PartMeshNodal
     &      (
     &      VMD%nbElement, VMD%nbGeoNode, Tetra, 2, 1, nbProc, idum, 
     &      MD%EPART, MD%NPART
     &      )    
         endif

! TRI DU PARTITIONNEMENT SELON LES PROCESSUS
         allocate(MD%EPERM(VMD%nbElement), stat=err)
         if(err==0) allocate(pdum(nbProc+1), stat=err)
         if(err /= 0) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, from)
            return 
         endif
      
! CORRECTION DU PARTITIONNEMENT
         do i = 1, VMD%nbElement
            FINDEX = (i-1)*4+1
            LINDEX =     i*4
            
            imax = 0
            do j = FINDEX, LINDEX
               idum = Tetra(j)
               if(MD%NPART(idum) > imax) imax = MD%NPART(idum)
            enddo  
            MD%epart(i) = imax
         enddo  
      
      
         call IZEROS(VMD%nbGeoNode, MD%NPART)
         do i = 1, VMD%nbElement
            FINDEX = (i-1)*4+1
            LINDEX =     i*4
            
            do j = FINDEX, LINDEX
               idum = Tetra(j)
               if(MD%NPART(idum) < MD%EPART(i)) 
     &            MD%NPART(idum)=MD%EPART(i)
            enddo  
         enddo  
         call ICOPY(VMD%nbElement,MD%epart,1,MD%eMetisPart,1)

! INITIALISATION DE EPERM A L'IDENTITE
         do i = 1, VMD%nbElement
            MD%eMetisPart(i) = MD%epart(i) - 1
            MD%EPERM(i) = i
         enddo      
         call iqsort2(MD%EPART, MD%EPERM, 1, VMD%nbElement)
      
! STOCKAGE CREUX
         pdum     = 0 
         pdum(1)  = 1
         do i = 1, nbProc
            idum = pdum(i)
            idum = idum+1
            
            do while(MD%EPART(idum) == i .and. idum < VMD%nbElement) 
               idum = idum+1
            enddo
            pdum(i+1) = idum
         enddo
         pdum(nbProc+1) = VMD%nbElement+1
         
         do i = 1, nbProc
            call iqsort(MD%EPERM, pdum(i), pdum(i+1)-1)
         enddo
      
! MODIFICATION DE EPART
         deallocate(MD%EPART)
         MD%EPART => pdum 
         nullify(pdum)
      
! DESALLOCATION 
         deallocate(Tetra)
         nullify(Tetra)
      
         call cpu_time(time=tf)
         if(IOS_STATISTICS)
     &      call runtime("Decomposition de domaine", ti, tf)
      
      else
         allocate(MD%epart(nbProc+1), stat=err)
         if(err == 0) allocate(MD%eperm(VMD%nbElement), stat=err)
         if(err == 0) allocate(MD%npart(VMD%nbGeoNode), stat=err)
         if(err == 0) allocate(MD%eMetisPart(VMD%nbElement), stat=err)
         if(err /= 0)then
            err = MEMORY_ERR()
            call WriteErrMessage(err, from, 'memoire insuffisante')
            return
         endif
      endif

! COMMUNICATIONS
! PARTAGE DES TABLES DE LA DECOMPOSITION DE DOMAINE AVEC TOUS 
! LES PROCESSUS      
      call MPI_Bcast
     &     (
     &     MD%epart, nbProc+1, MPI_INTEGER, 0, MPI_COMM_WORLD, err 
     &     )
      call MPI_Bcast
     &     (
     &     MD%eperm, VMD%nbElement, MPI_INTEGER, 0, MPI_COMM_WORLD, err 
     &     )
      call MPI_Bcast
     &     (
     &     MD%npart, VMD%nbGeoNode, MPI_INTEGER, 0, MPI_COMM_WORLD, err 
     &     )
      call MPI_Bcast
     &     (
     &     MD%eMetisPart, VMD%nbElement, MPI_INTEGER, 0, MPI_COMM_WORLD,
     &     err 
     &     )
  
      err = OK()
      return
      
      end subroutine DomainDecomp    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine LocalVirtMeshInitialize(MD, GLB, LOC, isDG, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      type(VirtMeshData), intent(inout)            :: GLB
      type(VirtMeshData), intent(inout)            :: LOC
      logical, intent(in)                          :: isDG
      integer, intent(out)                         :: err

! VARIABLE(S)
      integer                                   :: i          = 0
      integer                                   :: elNbNode   = 0
      integer                                   :: elNbFace   = 0
!       character(len=8)                          :: elType     = ''
      logical                                   :: message
      integer, dimension(:), pointer            :: NodeRenum  =>  NULL()
      integer, dimension(:), pointer            :: ElRenum    =>  NULL()

      character(len=CST_BUFFLEN)                :: from
      
      character(len=16)                :: filename
      integer                          :: a
      integer                          :: j
      integer                          :: rank 
      
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)

! INITIALISATION
      from = 'LocalVirtMeshInitialize'
      
! VERIFICATION
      if(LOC%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err, 'meshInitialize2')
         return 
      endif
      
! ALLOCATION 
      allocate(NodeRenum(GLB%nbGeoNode), stat=err)
      if(err==0) allocate(ElRenum(GLB%nbSurfEl), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'CFDInitialize')
         return
      endif
      
! CONNECTION A L'ELEMENT DE REFERENCE
      LOC%ED => GLB%ED
      
! INITIALISATION DES VARIABLES
      call MeshVarInitialize(LOC, err)
            
! CONNECTION A LA QUADRATURE
      LOC%QD => GLB%QD       

! JE LE MET EN PREMIER, CAR ON DOIT APPELER DES FONCTION
      LOC%INITIALIZED =.true.

! GESTION DE L'IMPRESSION DES MESSAGES D'ETATS
      message = .false.
      if(rank == 0) message = .true.

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
      elNbNode = getVarElNbNode(LOC%ED, '',err)
      elNbFace = getElNbFace(LOC%ED, err)
!       elType   = getElType(LOC%ED, err)

! ATTENTION : DANS CE QUI SUIS, L'ORDRE D'APPEL DES FONCTIONS
! EST TRES IMPORTANT.  CHAQUE FONCTION PREPARE LES VARIABLES 
! NECESSAIRE A AL SUIVANTE.

! CHARGEMENT ET COMPLETION DES DONNEES DU MAILLAGE *.MESH

! CHARGEMENT DE LA TABLE DE CONNECTIVITE GEOMETRIQUE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Restriction de la connectivite geometrique        |"     
      call RestrictConnect(MD, GLB, LOC, NodeRenum, err)
      if(err /= OK()) return
      
! IL FAUT METTRE LES FANTOME QQPART ICI

! CONSTRUCTION DES GRAPHES DU MAILLAGE
      allocate(LOC%EdgeGraph, stat=err)
      if(err==0) allocate(LOC%FaceGraph, stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'CFDInitialize')
         return
      endif

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction du graphe des arretes                |"
      call BuildEdgeGraph(LOC, err)
      if(err /= 0) return

      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction du graphe des faces                  |"
      call BuildFaceGraph(LOC, err)
      if(err /= OK()) return

! CONSTRUCTION DE LA LISTE DES ELEMENTS PARTAGEANT UN NOEUD DONNE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table noeud-elements           |"
      call BuildNodeElement(LOC, err)
      if(err /= OK()) return

! ALLOCATION DE LA LISTE DES VOISINS 
      allocate(LOC%neighbor(LOC%nbElement, elNbFace, 2), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'meshInitialize')
      endif

! CONSTRUCTION DE LA LISTE DES VOISINS 
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction de la table des elements voisins     |"
      call BuildNeighbor(LOC%FaceGraph, LOC%neighbor, err)
      if(err /= OK()) return

! ATTRIBUTION DU NOMBRE DE NOEUDS UTILISES PAR VARIABLE 
! ICI, ON DEFINIT :
!      LE NOMBRE DE NOEUDS SUR LES ARRETES
!      LE NOMBRE DE NOEUDS SUR LES FACES
!      LE NOMBRE DE NOEUDS INTERIEURS
!      LE NOMBRE DE NOEUDS TOTAL
!      LE NOMBRE DE NOEUDS UTILISES PAR CHAQUE VARIABLE
      call SomeSetup(LOC, err)
      if(err /= OK()) return
      
! CHARGEMENT DE LA TABLE DES COORDONNEES GEOMETRIQUES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Restriction des coordonnees geometriques          |"
      call RestrictNode(MD, GLB, LOC, NodeRenum, err)     
      if(err /= OK()) return

! ON S'ARRANGE POUR QUE TOUS LES JACOBIENS SOIENT POSITIFS
! CALCUL DES JACOBIENS ET COMMUTATION DE 2 NOEUDS SI NECESSAIRE
! POUR EN ASSURER LA POSITIVITE.  IL EST IMPORTANT DE FAIRE 
! CETTE OPERATION AVANT LA COMPLETION DE LA TABLE DE CONNECTIVITE ET 
! DE LA TABLE DE CORRDONNEES.  SINON, ON VA SE RETROUVER AVEC DES 
! NOEUDS MAL NUMEROTES SUR LES ARRETES.
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Restriction de la table des elements de surface   |"
      call RestrictSurfaceElement(MD, GLB, LOC, NodeRenum, ElRenum, err)

! COMPLETION DE LA TABLE DE CONNECTIVITE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Completion de la table de connectivite            |"
      call FillConnect(LOC, err)
      if(err /= OK()) return

! COMPLETION DE LA TABLE DES COORDONNEES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Completion de la table des coordonnees            |"
      call FillCoord(LOC, err)
      if(err /= OK()) return
 
! TAGAGE DES NOEUDS DE SURFACE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Attribution des codes noeuds                      |"
      call tagAll(LOC, err) ! POUR LE MOMENT DEBUG
      if(err /= OK()) return

! INITIALISATION DES CONDITIONS PERIODIQUES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions periodiques         |"

      if(err==0) allocate(LOC%MergedNode(LOC%nbNode+1))
      if(err==0) allocate(LOC%MergedVect(LOC%nbVect+1))
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'PeriodicInitialize')
         return
      endif
      
! Initialisation
      do i = 1, LOC%nbNode
         LOC%MergedNode(i) = i
      enddo 
      
      do i = 1, LOC%nbVect
         LOC%MergedVect(i) = i
      enddo
      
!       call PeriodicInitialize(VMD, err)

! INITIALISATION DES CONDITIONS DIRECTIONNELLES
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions directionnelles     |"
      call RestrictDirCnd(MD, GLB, LOC, err)

! 
! INITIALISATION DES CONDITIONS DE DEBIT
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions de debits           |"
      call RestrictDebit(MD, GLB, LOC, err)

! INITIALISATION DES CONDITIONS DE COURRANT
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions de courrants        |"
      call RestrictCurrent(MD, GLB, LOC, err)
      
! INITIALISATION DES CONDITIONS DE FRICTION (CONDITION NE CREANT AUCUN DDL)
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Initialisation des conditions de friction         |"
      call FrictionInitialize(MD,err)
      
! CONSTRUCTION DES TABLES NUMER
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction des tables de numerotation           |"
      call AllocNumbrTbl(LOC, err)
      call buildNumbr(LOC, err)
      if(err /= OK()) return

! CONSTRUCTION DES TABLES NUMER POUR LES FLUX 
! DEBUG
      if(isDG)then
         if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Construction des tables de numerotation des flux  |"
         call AllocFluxTbl(LOC, LOC%ED, err)
         call FluxExtNode(LOC, LOC%ED, err)
         if(err /= OK()) return
      endif

! DESTRUCTION DES GRAPHES, LEUR TRAVAIL EST TERMINE
      if(message) write(IOS_STDOUT,'(a)') 
     &   "|       * Destruction des graphes                           |"

      call delEdgeGraph(LOC%EdgeGraph, err)
      if(err /= OK()) return 

      call delFaceGraph(LOC%FaceGraph, err)
      if(err /= OK()) return

! FIN DU CHARGEMENT ET COMPLETION DES DONNEES DU MAILLAGE (REVOIR CA)    
      allocate(LOC%OptName(MAXOPTIONAL), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err,'VMDInitialize')
         return
      endif
      
      LOC%OptName        = ''
      LOC%nbOptDOF       = 0
      LOC%nbOpt          = 0
 
! DESALLOCATIONS
      deallocate(NodeRenum)
      deallocate(ElRenum)
      nullify(NodeRenum)
      nullify(ElRenum)

      err = OK()
      return
      end subroutine LocalVirtMeshInitialize  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getVirtMeshElNumbr(VMD, e, elNumbr, err)
      implicit none 
! ARGUMENT(S)     
      type(VirtMeshData), intent(in)            :: VMD
      integer, intent(in)                       :: e
      integer, dimension(:), intent(inout)      :: elNumbr
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: VarNBELDOF
      integer, dimension(:), pointer            :: VarELDOFIND  =>NULL()

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0 
      integer                                   :: n            = 0
      integer                                   :: ID           = 0

!VERIFICATION
      if(.not. VMD%INITIALIZED)then
         elNumbr = 0

         err = FAILURE()
         call WriteErrMessage(err, 'getMeshElNumbr')
         return 
      endif

! CORPS DE LA FONCTION 
      k = 0
      do n = 1, VMD%nbVar
         ID         = getVarID(VMD%VarName(n),err)
         VarNBELDOF = getVarNBELDOF(VMD%ED,VMD%VarName(n),err)    
         call getVarELDOFIND
     &        (
     &        VMD%ED,VMD%VarName(n), VarELDOFIND,err
     &        )
         do i = 1, VarNBELDOF
            k = k+1
            j = VarELDOFIND(i)
            m = VMD%connect(j,e)+VMD%Var(ID)%Offset(i)
            elNumbr(k) = VMD%Var(ID)%numbr(m)
         enddo

      enddo 
      nullify(VarELDOFIND)

      err = OK()
      return
      end subroutine getVirtMeshElNumbr  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getVirtMeshVarElNumbr(VMD, e, var, elNumbr, err)
      implicit none 
! ARGUMENT(S)     
      type(VirtMeshData), intent(in)            :: VMD
      integer, intent(in)                       :: e
      character(len=*), intent(in)              :: var
      integer, dimension(:), intent(inout)      :: elNumbr
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: VarNBELDOF
      integer, dimension(:), pointer            :: VarELDOFIND  =>NULL()

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: m            = 0 
      integer                                   :: ID           = 0

!VERIFICATION
      if(.not. VMD%INITIALIZED)then
         elNumbr = 0

         err = FAILURE()
         call WriteErrMessage(err, 'getVirtMeshVarElNumbr')
         return 
      endif

! CORPS DE LA FONCTION 
      ID         = getVarID(trim(var),err)
      VarNBELDOF = getVarNBELDOF(VMD%ED,trim(var),err)    
      call getVarELDOFIND(VMD%ED,trim(var), VarELDOFIND,err)
      
      do i = 1, VarNBELDOF
         j = VarELDOFIND(i)
         m = VMD%connect(j,e) + VMD%Var(ID)%Offset(i)
         elNumbr(i) = VMD%Var(ID)%numbr(m)
      enddo

      nullify(VarELDOFIND)

      err = OK()
      return
      end subroutine getVirtMeshVarElNumbr
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RestrictConnect(MD,GLB,LOC,NodeRenum,err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)                 :: MD
      type(VirtMeshData), intent(inout)             :: GLB
      type(VirtMeshData), intent(inout)             :: LOC
      integer, dimension(:), pointer,intent(inout)  :: NodeRenum
      integer, intent(out)                          :: err

! VARIABLE(S)
      integer                                   :: i            = 0 
      integer                                   :: j            = 0
      integer                                   :: k            = 0 
      integer                                   :: idum         = 0
      integer                                   :: nbElNode     = 0
      integer                                   :: nbElVect     = 0
      integer                                   :: nbElVert     = 0
      integer                                   :: nbElDNode    = 0
      integer                                   :: nbElDVect    = 0
      integer                                   :: rank

! INITIALISATION
! ON RECCUPERE LES CARACTERISTIQUES DE L'ELEMENT DE REFERENCE
      nbElNode = GetVarElNbNode(LOC%ED, '',err)
      nbElVect = getVarElNbVect(LOC%ED, '', err)
      nbElVert = getElNbVert(LOC%ED, err)
      nbElDNode= GetVarElNbDNode(LOC%ED, '',err)
      nbElDVect= getVarElNbDVect(LOC%ED,'',err)
       
! RECHERCHE ET ACQUISITION DE LA DIMENSION ET DU NOMBRE D'ELEMENT
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      
      LOC%nbElement = MD%EPART(rank+2)-MD%EPART(rank+1)

! ALLOCATION DES TABLES
      allocate
     &  (
     &  LOC%connect(nbElNode+nbElVect+nbElDNode+nbElDVect, 
     &  LOC%nbElement),stat = err
     &  )
      if(err == 0) allocate(LOC%ElTag(LOC%nbElement), stat = err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'RestrictConnect')
         return 
      endif

      call IZEROS(GLB%nbGeoNode, NodeRenum)

! ACQUISITION DE LA CONECTIVITE DES Element
      do i = 1, LOC%nbElement
         idum = MD%EPART(rank+1) - 1 + i 
         j    = MD%eperm(idum)
         
         do k = 1, nbElVert
            LOC%connect(k,i) = GLB%connect(k,j)
            idum = LOC%connect(k,i)
            NodeRenum(idum) = 1
         enddo
         LOC%ElTag(i) = GLB%ElTag(j)
!          if(LOC%NbElTag < LOC%ElTag(l))  LOC%NbElTag = LOC%ElTag(l)
      enddo

! RENUMEROTATION DES NOEUDS
      LOC%nbGeoNode = 0
      do i = 1, GLB%nbGeoNode
         if(NodeRenum(i) == 1)then
            LOC%nbGeoNode = LOC%nbGeoNode + 1
            NodeRenum(i)  = LOC%nbGeoNode
         endif
      enddo

! ACQUISITION DU NOMBRE DE NOEUDS GEOMETRIQUES DU MAILLAGE
      do i = 1, LOC%nbElement
         do k = 1, nbElVert
            idum = LOC%connect(k,i)
            LOC%connect(k,i) = NodeRenum(idum)
         enddo
      enddo

      err = OK()
      return
      end subroutine RestrictConnect
!======================================================================!
!                                                                      !
!======================================================================!   
      subroutine RestrictNode(MD,GLB,LOC,NodeRenum,err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)                 :: MD
      type(VirtMeshData), intent(inout)             :: GLB
      type(VirtMeshData), intent(inout)             :: LOC
      integer, dimension(:), pointer, intent(inout) :: NodeRenum
      integer, intent(out)                          :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: idum         = 0

! ALLOCATION DE LA TABLE COORD     
      allocate(LOC%coord(3,LOC%nbNode), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'RestrictNode')
         return
      endif      

! ON REMPLIT LES NOEUDS GEOMETRIQUES DANS LA TABLE COORD 
      do i = 1, GLB%nbGeoNode
         idum = NodeRenum(i)
         if(idum > 0) LOC%coord(1:3,idum) = GLB%coord(1:3, i)
      enddo

      err = OK()
      return
      end subroutine RestrictNode
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RestrictSurfaceElement
     &           (
     &            MD,GLB,LOC,NodeRenum,ElRenum,err
     &           )
! ARGUMENT(S)
      type(MeshData), intent(inout)                 :: MD
      type(VirtMeshData), intent(inout)             :: GLB
      type(VirtMeshData), intent(inout)             :: LOC
      integer, dimension(:), pointer, intent(inout) :: NodeRenum
      integer, dimension(:), pointer, intent(inout) :: ElRenum
      integer, intent(out)                          :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0 
      integer                                   :: e            = 0
      integer                                   :: nbElFace     = 0
      integer                                   :: eLoc         = 0
      integer                                   :: tag          = 0
      integer, dimension(:,:), pointer          :: buffer       =>NULL()
      integer                                   :: rank   

! INITIALISATION
      nbElFace = getElNbFace(LOC%ED, err)
      call IZEROS(GLB%nbSurfEl, ElRenum)
! ALLOCATION
      allocate(buffer(5,GLB%nbSurfEl), stat=err)
      if(err==0) allocate(LOC%TagFace(LOC%nbElement,nbElFace), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'RestrictSurfaceElement')
         return
      endif

! ACQUISITION DU RANK
      call MPI_Comm_Rank(MPI_COMM_WORLD, rank, err)
      do i = 1, nbElFace 
         call IZEROS(LOC%nbElement, LOC%TagFace(:,i))
      enddo

      LOC%nbSurfEl = 0
! CONSTRUCTION DES LA LISTE ELEMENT DE SURFACE ELEMENT TAG
      do i = 1 , GLB%nbSurfEL
         e    = GLB%SurfElTag(4,i)
         tag  = GLB%SurfElTag(5,i)

! eMetisPart EST NECESSAIRE POUR EVITER DE COMPTER LES GHOSTS ELEMENTS
         if(MD%eMetisPart(e)==rank)then 
            LOC%nbSurfEl = LOC%nbSurfEl + 1
            
            buffer(1,LOC%nbSurfEl) = NodeRenum(GLB%SurfElTag(1,i))
            buffer(2,LOC%nbSurfEl) = NodeRenum(GLB%SurfElTag(2,i))
            buffer(3,LOC%nbSurfEl) = NodeRenum(GLB%SurfElTag(3,i))

! ON CHERCHE L'ELEMENT LOCALE CORRESPONDANT   
            eloc = getGraphFaceEl
     &             (
     &             LOC%FaceGraph, buffer(1:3,LOC%nbSurfEl), err
     &             )
            
            buffer(4,LOC%nbSurfEl) = eLoc
            buffer(5,LOC%nbSurfEl) = tag
! ON REMPLIT LA RESTRICTION
            ElRenum(LOC%nbSurfEl) = e
            do j = 1, nbElFace
               LOC%TagFace(eLoc,j) = GLB%TagFace(e,j)
            enddo
         endif
      enddo
 
! COPIE DE BUFFER DANS LA TABLE LOCALE SURFEL
      allocate(LOC%SurfElTag(5,LOC%nbSurfEl))
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'RestrictSurfaceElement')
         return
      endif 
      
      do i = 1, LOC%nbSurfEl
         LOC%SurfElTag(1,i) = buffer(1,i)
         LOC%SurfElTag(2,i) = buffer(2,i)
         LOC%SurfElTag(3,i) = buffer(3,i)
         LOC%SurfElTag(4,i) = buffer(4,i)
         LOC%SurfElTag(5,i) = buffer(5,i)
      enddo

! DEALLOCATION 
      deallocate(buffer)
      nullify(buffer) 
      
      err = OK()
      return
      end subroutine RestrictSurfaceElement
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine RestrictDebit(MD, GLB, LOC,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      type(VirtMeshData), intent(inout)         :: GLB
      type(VirtMeshData), intent(inout)         :: LOC
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: k
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      double precision, dimension(3)            :: N
      integer                                   :: el
      
! ALLOCATION
      allocate(LOC%QData(LOC%nbSurfEL), stat=err)
      if(err == 0) allocate(LOC%QFlag(LOC%nbSurfEL), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'FluxInitialize')
         stop
      endif      

! INITIALISATION
      LOC%QNbDOF  = 0
      LOC%QNbData = 0
      LOC%isDebit = .false.
      MD%DEBIT_RENUM = 0
      flag = 0 
      N = (/0.0d0, 0.0d0, 0.0d0/)


! CALCUL DU NOMBRE DE DONNEES
      do i = 1 , LOC%nbSurfEL
         vert(1:3) = LOC%SurfElTag(1:3,i)
         el        = LOC%SurfElTag(4,i)
         tag       = LOC%SurfElTag(5,i)
         ddum      = Debit(tag, 0.0d0, N, flag)

! VERIFICATION
         if(flag > MAXDEBIT)then
            WRITE(IOS_STDOUT,'(A)') 
     &      'DEPASSEMENT DU MAXIMUM DE FluxS!'
            WRITE(IOS_STDOUT,'(A)') 
     &      'IL FAUT CHANGER LA VALEUR MAXIMALE DANS LE MODULE MESH.'
            stop
         endif

         if(flag > 0)then
            LOC%QNbDOF             = MAX(LOC%QNbDOF, flag)
            MD%DEBIT_RENUM(flag)   = 1
            LOC%QNbData            = LOC%QNbData+1
            LOC%QData(LOC%QNbData) = i
            LOC%QFlag(LOC%QNbData) = flag
         endif
      enddo
      LOC%isDebit = (LOC%QNbDOF > 0)
      
! RESTRICTION      

      if(LOC%isDebit)then
         LOC%QNbDOF = 0
         do i = 1, MAXDEBIT
            if(MD%DEBIT_RENUM(i) > 0)then
               LOC%QNbDOF        = LOC%QNbDOF + 1
               MD%DEBIT_RENUM(i) = LOC%QNbDOF
            endif
         enddo
                     
         do i = 1, LOC%QNbData
            flag = LOC%QFlag(i)            
            LOC%QFlag(i) = MD%DEBIT_RENUM(flag)
         enddo       
      endif        

! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! LE MULTIPLICATEUR DE LAGRANGE D.
      
      err = OK()
      return
      end subroutine RestrictDebit         
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine RestrictCurrent(MD, GLB, LOC,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      type(VirtMeshData), intent(inout)         :: GLB
      type(VirtMeshData), intent(inout)         :: LOC
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: k
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      double precision, dimension(3)            :: N
      integer                                   :: el
      
! ALLOCATION
      allocate(LOC%IData(LOC%nbSurfEL), stat=err)
      if(err == 0) allocate(LOC%IFlag(LOC%nbSurfEL), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'FluxInitialize')
         stop
      endif      

! INITIALISATION
      LOC%INbDOF  = 0
      LOC%INbData = 0
      LOC%isCurrent = .false.
      MD%CURRENT_RENUM = 0
      flag = 0 
      N = (/0.0d0, 0.0d0, 0.0d0/)


! CALCUL DU NOMBRE DE DONNEES
      do i = 1 , LOC%nbSurfEL
         vert(1:3) = LOC%SurfElTag(1:3,i)
         el        = LOC%SurfElTag(4,i)
         tag       = LOC%SurfElTag(5,i)
         ddum      = Current(tag, 0.0d0, N, flag)

! VERIFICATION
         if(flag > MAXCURRENT)then
            WRITE(IOS_STDOUT,'(A)') 
     &      'DEPASSEMENT DU MAXIMUM DE FluxS!'
            WRITE(IOS_STDOUT,'(A)') 
     &      'IL FAUT CHANGER LA VALEUR MAXIMALE DANS LE MODULE MESH.'
            stop
         endif

         if(flag > 0)then
            LOC%INbDOF             = MAX(LOC%INbDOF, flag)
            MD%CURRENT_RENUM(flag)   = 1
            LOC%INbData            = LOC%INbData+1
            LOC%IData(LOC%INbData) = i
            LOC%IFlag(LOC%INbData) = flag
         endif
      enddo
      LOC%isCurrent = (LOC%INbDOF > 0)
      
! RESTRICTION      
      if(LOC%isCurrent)then
         LOC%INbDOF = 0
         do i = 1, MAXCURRENT
            if(MD%CURRENT_RENUM(i) > 0)then
               LOC%INbDOF        = LOC%INbDOF + 1
               MD%CURRENT_RENUM(i) = LOC%INbDOF
            endif
         enddo
                     
         do i = 1, LOC%INbData
            flag = LOC%IFlag(i)            
            LOC%IFlag(i) = MD%CURRENT_RENUM(flag)
         enddo       
      endif        

! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! LE MULTIPLICATEUR DE LAGRANGE D.
      
      err = OK()
      return
      end subroutine RestrictCurrent          
!======================================================================!
!                                                                      !
!======================================================================!        
      subroutine BuildRestExps(MD,GLB,LOC,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      type(VirtMeshData), intent(inout)         :: GLB
      type(VirtMeshData), intent(inout)         :: LOC
      integer, intent(out)                      :: err
      
! VARIABLES
      integer, dimension(:), pointer            :: GlbCommWgt
      integer, dimension(:), pointer            :: GlbCommPart
      integer                                   :: e
      integer                                   :: eloc
      integer                                   :: eglb
      integer                                   :: ELNBDOF
      integer                                   :: LocEl
      integer                                   :: ind
      integer                                   :: i 
      integer                                   :: j 
      integer                                   :: k
      integer                                   :: l
      integer                                   :: n
      integer                                   :: m 
      integer                                   :: p
      integer                                   :: q
      integer                                   :: r
      integer                                   :: s
      integer                                   :: tag 
      integer                                   :: flag
      integer                                   :: ID
      integer                                   :: VarNBELDOF
      integer                                   :: rank
      integer                                   :: LocNbDOF
      integer, dimension(:), pointer            :: VarELDOFIND => NULL()
      integer, dimension(:), pointer            :: LocBuffer   => NULL()
      integer, dimension(:), pointer            :: GlbBuffer   => NULL()


      integer, dimension(:), pointer            :: LOCelNumbr  => NULL()
      integer, dimension(:), pointer            :: GLBelNumbr  => NULL()
      integer                                   :: nbElDOF
      integer                                   :: idum
      integer                                   :: idum1
      
      double precision, dimension(3)            :: vddum
      double precision                          :: ddum
      
! ACQUISITION DU RANG 
      call MPI_Comm_Rank(MPI_COMM_WORLD, rank, err)
! ACQUISITION DU NOMBRE DE DDL SUR L ELEMENT
      nbElDOF = getVarNBELDOF(LOC%ED,'', err)
! ALLOCATION ET INITIALISATION 
      allocate(GlbCommWgt(GLB%nbDOF), stat=err)
      if(err==0) allocate(GlbCommPart(GLB%nbDOF), stat=err)
      if(err==0) allocate(MD%WEIGHT(GLB%nbDOF), stat=err)
      if(err==0) allocate(GlbBuffer(GLB%nbDOF), stat=err)
      if(err==0) allocate(MD%SHARE_PART(LOC%nbDOF), stat=err)
      if(err==0) allocate(LocBuffer(LOC%nbDOF), stat=err)
      if(err==0) allocate(MD%RESTRICT(GLB%nbDOF), stat=err)
      if(err==0) allocate(MD%EXPAND(LOC%nbDOF), stat=err)
      if(err==0) allocate(LOCelNumbr(nbElDOF), stat=err)
      if(err==0) allocate(GLBelNumbr(nbElDOF), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'BuildRest')
         return
      endif
      
      do i = 1, GLB%nbDOF
         GlbCommWgt(i)  =  0 
         GlbCommPart(i) = -1
         MD%RESTRICT(i) = 0
         GlbBuffer(i)   = 0
      enddo
      
      do i = 1, LOC%nbDOF
         LocBuffer(i)    = 0 
         MD%EXPAND(i)    = 0
         MD%SHARE_PART(i) = 0
      enddo

! CORPS DE LA FONCTION 
! ON REMPLIT GlbCommWgt SELON NOTRE PARTITION LOCALE
! DE LA TABLE CONNECT
      LocEl = 0
      LocNbDOF = 0 ! CA VA SERVIR DE CHECKUP
      do LocEl = 1, LOC%nbElement
         i = MD%EPART(rank+1) - 1 + LocEl
         e = MD%EPERM(i)
         call getVirtMeshElNumbr(LOC, LocEl, LOCelNumbr, err)
         call getVirtMeshElNumbr(GLB, e, GLBelNumbr, err)
         
         do j = 1, nbElDOF
            idum  = LOCelNumbr(j)
            idum1 = GLBelNumbr(j)
            MD%EXPAND(idum)     = idum1
            MD%RESTRICT(idum1)  = idum
            if(GlbCommWgt(idum1) == 0)then 
               GlbCommWgt(idum1) = 1
               LocNbDOF          = LocNbDOF + 1
            endif
            if(GlbCommPart(idum1) < rank) GlbCommPart(idum1) = rank 
         enddo
      enddo

! LES AUTRES DDLS

! LES DEBITS
      if(LOC%isDebit)then 
         do m = 1, GLB%QNbDOF
            idum = MD%DEBIT_RENUM(m)
            if(idum > 0)then 
               idum  = LOC%Qnumbr(idum)
               idum1 = GLB%Qnumbr(m)
               
               if(GlbCommWgt(idum1) == 0) GlbCommWgt(idum1) = 1
               if(GlbCommPart(idum1) < rank) GlbCommPart(idum1) = rank 
               
               MD%EXPAND(idum)    = idum1
               MD%RESTRICT(idum1) = idum
               
            endif
         enddo
      endif
      
! LES COURRANTS
      if(LOC%isCurrent)then 
         do m = 1, GLB%INbDOF
            idum = MD%CURRENT_RENUM(m)
            if(idum > 0)then 
               idum  = LOC%Inumbr(idum)
               idum1 = GLB%Inumbr(m)
               
               if(GlbCommWgt(idum1) == 0) GlbCommWgt(idum1) = 1
               if(GlbCommPart(idum1) < rank) GlbCommPart(idum1) = rank 
               
               MD%EXPAND(idum)    = idum1
               MD%RESTRICT(idum1) = idum
            endif
         enddo
      endif
      
! CONDITION DIRECTIONNELLE
      if(LOC%isDirCnd)then       
         do m = 1, GLB%DNbDOF
            idum = MD%DirCndRest(m)
            
            if(idum > 0)then
               idum  = LOC%DNumbr(idum)
               idum1 = GLB%Dnumbr(m)
               
               if(GlbCommWgt(idum1) == 0) GlbCommWgt(idum1) = 1
               if(GlbCommPart(idum1) < rank) GlbCommPart(idum1) = rank 
               
               MD%EXPAND(idum)    = idum1
               MD%RESTRICT(idum1) = idum
            endif
         enddo
      endif

! ON COMMUNIQUE GlbCommWgt et GblCommPart
      call MPI_ALLREDUCE
     &     (
     &     GlbCommWgt, MD%WEIGHT, GLB%nbDOF, MPI_INTEGER, MPI_SUM, 
     &     MPI_COMM_WORLD, err
     &     ) 
     
! RAPPEL : LA PARTITION AYANT LE RANK LE PLUS GRAND A PRESEANCE SUR LE 
!          DDL SUR LA FRONTIERE
      call MPI_ALLREDUCE
     &     (
     &     GlbCommPart, GlbBuffer, GLB%nbDOF, MPI_INTEGER,  
     &     MPI_MAX, MPI_COMM_WORLD, err
     &     ) 

      call IZEROS(GLB%nbDOF, GlbCommPart)

! CONSTRUCTION DE LA TABLE MD%SHARE_PART_GLB
      j = 0
      do i = 1, GLB%nbDOF
! EXPANSION DES DDL SUR LA FRONTIERE VERS LA TABLE DE DDL GLOBAL
         if(MD%WEIGHT(i)>1)then
            j = j + 1
            GlbCommWgt(j) = i
! CONSTRUCTION DE LA RESTRICTION
            GlbCommPart(i) = j
         endif
! ON APPLIQUE LA RESTRICTION SUR WEIGHT (UPART GLOBAL)
         if(MD%RESTRICT(i) /= 0)then
            LocBuffer(MD%RESTRICT(i)) = MD%WEIGHT(i)
         endif
      enddo

! NB_SHARE SERT A COMMUNIQUER LES DDL ALORS IL DOIT ETRE DE LA GRANDEUR
! DE MD%SHARE_PART_GLB
      MD%NB_SHARE = j

! ALLOCATION DE MD%SHARE_PART_GLB 
!       allocate(MD%SHARE_PART_GLB(MD%NB_SHARE), stat = err)
!       if(err /= 0)then
!          err = MEMORY_ERR()
!          call WriteErrMessage(err, 'BuildRest')
!          return
!       endif
!       MD%SHARE_PART_GLB = GlbCommWgt(1:MD%NB_SHARE)

! MODIFICATION DE MD%WEIGHT (UPARTLoc)
      deallocate(MD%WEIGHT)
      nullify(MD%WEIGHT)
      MD%WEIGHT => LocBuffer
      nullify(LocBuffer)

! CONSTRUCTION DE LA TABLE MD%SHARE_PART DU POINT DE VUE DE LA PARTITION
! LOCALE QUI RENVOIE LA POSITION DANS MD%SHARE_PART_GLB
      do i = 1, LOC%nbDOF
         q = MD%EXPAND(i)
         if(GlbBuffer(q) == rank .AND. MD%WEIGHT(i)>1)then
               MD%SHARE_PART(i) = GlbCommPart(q)
         elseif(MD%WEIGHT(i)>1)then
               MD%SHARE_PART(i) = -GlbCommPart(q)
         endif
      enddo
      
! DEALLOCATION
      if(associated(GlbCommWgt)) deallocate(GlbCommWgt)
      nullify(GlbCommWgt)

      if(associated(LocBuffer)) deallocate(LocBuffer)
      nullify(LocBuffer)

      if(associated(GlbBuffer)) deallocate(GlbBuffer)
      nullify(GlbBuffer)

      if(associated(LOCelNumbr)) deallocate(LOCelNumbr)
      nullify(LOCelNumbr)

      if(associated(GLBelNumbr)) deallocate(GLBelNumbr)
      nullify(GLBelNumbr)
      
      if(associated(MD%DirCndRest)) deallocate(MD%DirCndRest)
      nullify(MD%DirCndRest)
      
      err = OK()
      return
      end subroutine BuildRestExps  
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbGeoNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbGeoNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbGeoNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbGeoNode = MD%LOC%nbGeoNode

      return
      end function getMeshNbGeoNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)            :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbNode')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbNode = MD%LOC%nbNode

      return
      end function getMeshNbNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbElement(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbElement = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbElement')
         return
      endif

! PASSAGE DE LA TABLE DE CONNECTIVITE
      getMeshNbElement = MD%LOC%nbElement

      return
      end function getMeshNbElement      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshVarNumbr(MD, var, varNumbr, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      character(len=*), intent(in)                    :: var
      integer, dimension(:), pointer, intent(inout)   :: varNumbr
      integer, intent(out)                            :: err
      
! VARIABLES
      integer                                         :: ID

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarNumbr')
         return
      endif

! PASSAGE DE LA TABLE DE NUMEROTATION DES DLL SELON LA VARIABLE
      nullify(varNumbr)
      err = OK()
      
      select case(trim(var)) 
      case('D')
         varNumbr  => MD%LOC%Dnumbr

      case('Q')
         varNumbr  => MD%LOC%Qnumbr
         
      case('I')
         varNumbr  => MD%LOC%Inumbr

      case default               
         ID = getVarID(var,err)
         if(err == 0) varNumbr => MD%LOC%Var(ID)%numbr         
      end select

      return
      end subroutine getMeshVarNumbr
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshVarNbDOF(MD, var, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                  :: MD
      character(len=*), intent(in)                    :: var
      integer, intent(out)                            :: err

! VARIABLES
      integer                                         :: ID

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarNbDOF')
         return
      endif

! PASSAGE DE LA TABLE DE NUMEROTATION DES DLL SELON LA VARIABLE
      getMeshVarNbDOF = 0
      err = OK()
      
      select case(trim(var))
      case('')
         getMeshVarNbDOF = MD%LOC%nbDOF
         
      case('D')
         getMeshVarNbDOF = MD%LOC%DNbDOF 
  
      case('Q')
         getMeshVarNbDOF = MD%LOC%QNbDOF 
         
      case('I')
         getMeshVarNbDOF = MD%LOC%INbDOF

      case default
         ID = getVarID(var, err)
         if(err == 0) getMeshVarNbDOF = MD%LOC%Var(ID)%nbDOF
      end select

      return
      end function getMeshVarNbDOF
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbDOF(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbDOF = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbDOF')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbDOF = MD%LOC%nbDOF

      return
      end function getMeshNbDOF
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshVarNbUnknown(MD, var, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)            :: MD
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer                                   :: ID      

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshVarNbUnknown = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarNbUnknown')
         return
      endif

! NOMBRE D'INCONNU SELON VARIABLE
      getMeshVarNbUnknown = 0
      err = OK()
      
      select case(trim(var))
      case('')
         getMeshVarNbUnknown = MD%LOC%nbUnknown
         
      case('D')
         getMeshVarNbUnknown = MD%LOC%DnbUnknown  
        
      case('Q')
         getMeshVarNbUnknown = MD%LOC%QnbUnknown  
         
      case('I')
         getMeshVarNbUnknown = MD%LOC%InbUnknown 

      case default
         ID = getVarID(var, err)
         if(err == 0) getMeshVarNbUnknown = MD%LOC%Var(ID)%nbUnknown
         
      end select

      return
      end function getMeshVarNbUnknown        
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GetMeshOptName(MD,id,name,err)
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: id
      character(len=*), intent(out)             :: name
      integer, intent(out)                      :: err
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'GetMeshOptional'
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         message = 'module non initialise'
         call WriteErrMessage(err, from, message)
         return 
      endif

      if(id > MD%LOC%nbOpt)then 
         err = RANGE_ERR()
         message = 'depassement de contenu de la file'
         call WriteErrMessage(err, from, message)
         return
      endif
      
! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...      
      
! RETOUR DES INFOS
      name = trim(MD%LOC%OptName(id))
      
      err = OK()      
      return
      end subroutine GetMeshOptName   
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbOptional(MD)
! ARGUMENT
      type(MeshData)                        :: MD

! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...

! CORPS DE LA FONCTION      
      getMeshNbOptional = 0
      if(MD%INITIALIZED) getMeshNbOptional = MD%LOC%nbOpt
      
      return
      end function getMeshNbOptional
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbOptDOF(MD)
! ARGUMENT
      type(MeshData)                        :: MD

! LES VARIABLES AJOUTEES SONT OBLIGATOIREMENT INTERPOLEES AVEC P1DISC.
! C'EST L'INTERPOLANT LE PLUS SOUPLE, CAR IL PERMET DE CONSTANT PAR
! ELEMENT, LINEAIRE DISC PAR ELEMENT ET LINEAIRE CONTINU PAR ELEMENT.
! BREF, C'EST LE "PLUS MEILLEUR" POUR CETTE TACHE...

! CORPS DE LA FONCTION      
      getMeshNbOptDOF = 0
      if(MD%INITIALIZED) getMeshNbOptDOF = MD%LOC%nbOptDOF
      
      return
      end function getMeshNbOptDOF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DebitInitialize(VMD, err)
      implicit none 
! ARGUMENT
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      double precision, dimension(3)            :: N
      integer                                   :: el
      

! COMPTEUR DU NOMBRE DE CONTRAINTES
      integer, dimension(MAXDEBIT)              :: Counter
      
! ALLOCATION
      allocate(VMD%QData(VMD%nbSurfEL), stat=err)
      if(err == 0) allocate(VMD%QFlag(VMD%nbSurfEL), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'DebitInitialize')
         stop
      endif      

! INITIALISATION
      Counter    = 0
      VMD%QNbDOF  = 0
      VMD%QNbData = 0
      VMD%isDebit = .false.

      flag = 0 
      N = (/0.0d0, 0.0d0, 0.0d0/)


! CALCUL DU NOMBRE DE DONNEES
      do i = 1 , VMD%nbSurfEL
         vert(1:3) = VMD%SurfElTag(1:3,i)
         el        = VMD%SurfElTag(4,i)
         tag       = VMD%SurfElTag(5,i)
         ddum      = Debit(tag, 0.0d0, N, flag)

! VERIFICATION
         if(flag > MAXDEBIT)then
            WRITE(IOS_STDOUT,'(A)') 
     &      'DEPASSEMENT DU MAXIMUM DE DEBITS!'
            WRITE(IOS_STDOUT,'(A)') 
     &      'IL FAUT CHANGER LA VALEUR MAXIMALE DANS LE MODULE MESH.'
            stop
         endif

         if(flag > 0)then
            VMD%QNbDOF = MAX(VMD%QNbDOF, flag)
            Counter(flag) = Counter(flag)+1
            VMD%QNbData    = VMD%QNbData+1
            VMD%QData(VMD%QNbData) = i
            VMD%QFlag(VMD%QNbData) = flag
         endif
      enddo
      VMD%isDebit = (VMD%QNbDOF > 0)
      
! TEST DE CONSISTENCE      
      do i = 1, VMD%QNbDOF
         if(counter(i) == 0)then 
            err = FAILURE()
            write(IOS_STDOUT,'(a,1x,i0,1x,a)') 
     &      "Le flag", i, "n'est pas utilise."
            write(IOS_STDOUT,*) counter
            stop
         endif
      enddo       

! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! LE MULTIPLICATEUR DE LAGRANGE D.

      err = OK()
      return
      end subroutine DebitInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isDebit(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)            :: MD

      isDebit = MD%LOC%isDebit
      return
      end function isDebit
!======================================================================!
!                                                                      !
!======================================================================!
      integer function GetMeshDebitNbData(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)            :: MD

      GetMeshDebitNbData = MD%LOC%QNbData
      return
      end function GetMeshDebitNbData
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDebitData(MD, QData, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: QData
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(QData)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDebitData')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      QData => MD%LOC%QData

      err = OK()
      return 
      end subroutine getMeshDebitData      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDebitFlag(MD, QFlag, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: QFlag
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(QFlag)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDebitData')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      QFlag => MD%LOC%QFlag

      err = OK()
      return 
      end subroutine getMeshDebitFlag
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CurrentInitialize(VMD, err)
      implicit none 
! ARGUMENT
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      double precision, dimension(3)            :: N
      integer                                   :: el
      

! COMPTEUR DU NOMBRE DE CONTRAINTES
      integer, dimension(MAXCURRENT)              :: Counter
      
! ALLOCATION
      allocate(VMD%IData(VMD%nbSurfEL), stat=err)
      if(err == 0) allocate(VMD%IFlag(VMD%nbSurfEL), stat=err)
      if(err /= 0) then 
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'CurrentInitialize')
         stop
      endif      

! INITIALISATION
      Counter    = 0
      VMD%INbDOF  = 0
      VMD%INbData = 0
      VMD%isCurrent = .false.

      flag = 0 
      N = (/0.0d0, 0.0d0, 0.0d0/)


! CALCUL DU NOMBRE DE DONNEES
      do i = 1 , VMD%nbSurfEL
         vert(1:3) = VMD%SurfElTag(1:3,i)
         el        = VMD%SurfElTag(4,i)
         tag       = VMD%SurfElTag(5,i)
         ddum      = Current(tag, 0.0d0, N, flag)

! VERIFICATION
         if(flag > MAXCURRENT)then
            WRITE(IOS_STDOUT,'(A)') 
     &      'DEPASSEMENT DU MAXIMUM DE COURRANTS!'
            WRITE(IOS_STDOUT,'(A)') 
     &      'IL FAUT CHANGER LA VALEUR MAXIMALE DANS LE MODULE MESH.'
            stop
         endif

         if(flag > 0)then
            VMD%INbDOF = MAX(VMD%INbDOF, flag)
            Counter(flag) = Counter(flag) + 1
            VMD%INbData    = VMD%INbData + 1
            VMD%IData(VMD%INbData) = i
            VMD%IFlag(VMD%INbData) = flag
         endif
      enddo
      VMD%isCurrent = (VMD%INbDOF > 0)
      
! TEST DE CONSISTENCE      
      do i = 1, VMD%INbDOF
         if(counter(i) == 0)then 
            err = FAILURE()
            write(IOS_STDOUT,'(a,1x,i0,1x,a)') 
     &      "Le flag", i, "n'est pas utilise."
            write(IOS_STDOUT,*) counter
            stop
         endif
      enddo       

! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! LE MULTIPLICATEUR DE LAGRANGE D.

      err = OK()
      return
      end subroutine CurrentInitialize      
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isCurrent(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      isCurrent = MD%LOC%isCurrent
      return
      end function isCurrent
!======================================================================!
!                                                                      !
!======================================================================!
      integer function GetMeshCurrentNbData(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      GetMeshCurrentNbData = MD%LOC%INbData
      return
      end function GetMeshCurrentNbData
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCurrentData(MD, IData, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: IData
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         nullify(IData)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCurrentData')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      IData => MD%LOC%IData

      err = OK()
      return 
      end subroutine getMeshCurrentData      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCurrentFlag(MD, IFlag, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: IFlag
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         nullify(IFlag)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshCurrentFlag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      IFlag => MD%LOC%IFlag

      err = OK()
      return 
      end subroutine getMeshCurrentFlag      
! !======================================================================!
! !                                                                      !
! !======================================================================!
!       subroutine DirCndInitialize(VMD,err)
!       implicit none 
! ! ARGUMENT
!       type(VirtMeshData), intent(inout)         :: VMD
!       integer, intent(out)                      :: err
! 
! ! VARIABLES
!       integer                                   :: i
!       integer                                   :: j
!       integer                                   :: k
!       integer                                   :: n
!       integer                                   :: idum
!       integer                                   :: counter
!       double precision                          :: ddum
! 
!       integer, dimension(3)                     :: vert
!       integer                                   :: tag
!       integer                                   :: flag
!       integer                                   :: el
! 
!       integer, dimension(:), pointer            :: UELDOFIND=>NULL()
!       integer                                   :: UnbElNode
! 
!       logical, dimension(:), pointer            :: unused   =>NULL()
!       double precision, dimension(3)            :: x
!       double precision, dimension(3)            :: u
!       double precision, dimension(3)            :: v
!       double precision, dimension(3)            :: NN
! 
! ! INITIALISATION
!       VMD%DNbDOF  = 0
!       VMD%isDirCnd = .false.
! 
!       UnbElNode = getVarNBELDOF(VMD%ED, 'U1', err)
!       call getVarELDOFIND(VMD%ED,'U1',UELDOFIND,err)
! 
!       flag = 0 
!       NN   = (/0.0d0, 0.0d0, 0.0d0/)
! 
! ! ALLOCATIONS    
! ! SUREVALUATION DU NOMBRE DE CONDITIONS
!       idum = VMD%nbSurfEL*UnbElNode
!       allocate(unused(VMD%nbNode), stat=err)
!       if(err==0) allocate(VMD%DirCndCoord(3,idum), stat=err)
!       if(err==0) allocate(VMD%DirCndNormal(3,idum), stat=err)
!       if(err==0) allocate(VMD%DirCndTag(idum), stat=err)
!       if(err==0) allocate(VMD%DirCndNodeNb(idum), stat=err)
!       if(err /= 0)then 
!          err = MEMORY_ERR()
!          call WriteErrMessage(err,  'DirCndInitialize')
!          return
!       endif
!       unused = .true.
! 
! ! CALCUL DU NOMBRE DE CONDITIONS DIRECTIONNELLES
!       do i = 1 , VMD%nbSurfEL
!          vert(1:3) = VMD%SurfElTag(1:3,i)
!          el        = VMD%SurfElTag(4,i)
!          tag       = VMD%SurfElTag(5,i)
!          
! ! EVALUATION DE LA NORMALE EXTERIEURE
!          u  = VMD%coord(:,vert(2))-VMD%coord(:,vert(1))
!          v  = VMD%coord(:,vert(3))-VMD%coord(:,vert(1))
!          NN = CrossProduct(u,v)
!          NN = NN/DSQRT(NN(1)*NN(1) + NN(2)*NN(2) + NN(3)*NN(3))
! 
! ! BARYCENTRE DE L'ELEMENT
!          u = VMD%coord(1:3,VMD%connect(1,el))
!      &     + VMD%coord(1:3,VMD%connect(2,el))
!      &     + VMD%coord(1:3,VMD%connect(3,el))
!      &     + VMD%coord(1:3,VMD%connect(4,el))
!          u = 0.25d0*u
!          
! ! BARYCENTRE DE LA FACE
!          x = VMD%coord(:,vert(1))
!      &     + VMD%coord(:,vert(2))
!      &     + VMD%coord(:,vert(3))
!          x = x/3.0d0
!          
! ! VECTEUR EN DIRECTION EXTERIEUR
!          v = x - u
!          
! ! VERIFICATION ET CORRECTION DE LA DIRECTION DE LA NORMALE
!          ddum = 1.0d0
!          ddum = sign(1.0d0,NN(1)*v(1)+NN(2)*v(2)+NN(3)*v(3))
!          NN   = ddum*NN
!          v    = NN
! 
! ! CONDITION DIRECTIONNELLE         
!          ddum = DirectionalCondition(tag, x, 0.0d0, NN, flag)
! 
!          if(flag > 0)then
!             do j = 1,UnbElNode 
!                k = VMD%connect(UELDOFIND(j),el)
!                x = VMD%coord(:,k)
!                if(unused(k)) then
!                   n = 1
!                   flag = 0
!                   do while(n <= VMD%nbNodeTag(k) .and. flag==0) 
!                      tag = VMD%nodeTag(n,k)
!                      ddum = DirectionalCondition(tag,x,0.0d0,v,flag)
!                      n = n + 1
!                   enddo
! 
!                   if(flag > 0)then
!                      unused(k) = .false.
!                      VMD%DNbDOF = VMD%DNbDOF + 1
!                      VMD%DirCndCoord(1:3,VMD%DNbDOF)  = x
!                      VMD%DirCndTag(VMD%DNbDOF)        = tag
!                      VMD%DirCndNodeNb(VMD%DNbDOF)     = k
!                      VMD%DirCndNormal(1:3,VMD%DNbDOF) = NN 
!                   endif
!                endif
!             enddo
!          endif
!       enddo
!       VMD%isDirCnd = (VMD%DNbDOF > 0) 
!       
! ! DESALLOCATION
!       deallocate(unused)
!       nullify(unused)
! 
! ! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! ! LE MULTIPLICATEUR DE LAGRANGE D.
! 
!       err = OK()
!       return
!       end subroutine DirCndInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DirCndInitialize(VMD,err)
      implicit none 
! ARGUMENT
      type(VirtMeshData), intent(inout)         :: VMD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: n
      integer                                   :: idum
      integer                                   :: counter
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      integer                                   :: el

      integer, dimension(:), pointer            :: UELDOFIND=>NULL()
      integer                                   :: UnbElNode

      logical, dimension(:), pointer            :: unused   =>NULL()
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: u
      double precision, dimension(3)            :: v
      double precision, dimension(3)            :: NN
      integer                                   :: maxTag
      integer                                   :: maxFlag

! INITIALISATION
      VMD%DNbDOF  = 0
      VMD%isDirCnd = .false.

      UnbElNode = getVarNBELDOF(VMD%ED, 'U1', err)
      call getVarELDOFIND(VMD%ED,'U1',UELDOFIND,err)

      flag = 0 
      NN   = (/0.0d0, 0.0d0, 0.0d0/)

! ALLOCATIONS    
! SUREVALUATION DU NOMBRE DE CONDITIONS
      idum = VMD%nbSurfEL*UnbElNode
      allocate(unused(VMD%nbNode), stat=err)
      if(err==0) allocate(VMD%DirCndCoord(3,idum), stat=err)
      if(err==0) allocate(VMD%DirCndNormal(3,idum), stat=err)
      if(err==0) allocate(VMD%DirCndTag(idum), stat=err)
      if(err==0) allocate(VMD%DirCndNodeNb(idum), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'DirCndInitialize')
         return
      endif
      unused = .true.

! CALCUL DU NOMBRE DE CONDITIONS DIRECTIONNELLES
      do i = 1 , VMD%nbSurfEL
         vert(1:3) = VMD%SurfElTag(1:3,i)
         el        = VMD%SurfElTag(4,i)
         tag       = VMD%SurfElTag(5,i)
         
! EVALUATION DE LA NORMALE EXTERIEURE
         u  = VMD%coord(:,vert(2))-VMD%coord(:,vert(1))
         v  = VMD%coord(:,vert(3))-VMD%coord(:,vert(1))
         NN = CrossProduct(u,v)
         NN = NN/DSQRT(NN(1)*NN(1) + NN(2)*NN(2) + NN(3)*NN(3))

! BARYCENTRE DE L'ELEMENT
         u = VMD%coord(1:3,VMD%connect(1,el))
     &     + VMD%coord(1:3,VMD%connect(2,el))
     &     + VMD%coord(1:3,VMD%connect(3,el))
     &     + VMD%coord(1:3,VMD%connect(4,el))
         u = 0.25d0*u
         
! BARYCENTRE DE LA FACE
         x = VMD%coord(:,vert(1))
     &     + VMD%coord(:,vert(2))
     &     + VMD%coord(:,vert(3))
         x = x/3.0d0
         
! VECTEUR EN DIRECTION EXTERIEUR
         v = x - u
         
! VERIFICATION ET CORRECTION DE LA DIRECTION DE LA NORMALE
         ddum = 1.0d0
         ddum = sign(1.0d0,NN(1)*v(1)+NN(2)*v(2)+NN(3)*v(3))
         NN   = ddum*NN
         v    = NN

! CONDITION DIRECTIONNELLE         
         ddum = DirectionalCondition(tag, x, 0.0d0, NN, flag)

         if(flag > 0)then
            do j = 1,UnbElNode 
               k = VMD%connect(UELDOFIND(j),el)
               x = VMD%coord(:,k)
               if(unused(k)) then
                  flag    = 0
                  maxTag  = 0
                  maxFlag = 0
                  do n = 1, VMD%nbNodeTag(k)
                     tag = VMD%nodeTag(n,k)
                     ddum = DirectionalCondition(tag,x,0.0d0,v,flag)
                     if(flag > maxFlag)then 
                        maxTag  = tag
                        maxFlag = flag
                     endif
                  enddo

                  if(maxFlag > 0)then
                     unused(k) = .false.
                     VMD%DNbDOF = VMD%DNbDOF + 1
                     VMD%DirCndCoord(1:3,VMD%DNbDOF)  = x
                     VMD%DirCndTag(VMD%DNbDOF)        = maxTag
                     VMD%DirCndNodeNb(VMD%DNbDOF)     = k
                     VMD%DirCndNormal(1:3,VMD%DNbDOF) = NN 
                  endif
               endif
            enddo
         endif
      enddo
      VMD%isDirCnd = (VMD%DNbDOF > 0) 
      
! DESALLOCATION
      deallocate(unused)
      nullify(unused)

! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! LE MULTIPLICATEUR DE LAGRANGE D.

      err = OK()
      return
      end subroutine DirCndInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RestrictDirCnd(MD,GLB,LOC,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      type(VirtMeshData), intent(inout)         :: GLB
      type(VirtMeshData), intent(inout)         :: LOC
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: kloc
      integer                                   :: kglb
      integer                                   :: FINDEX
      integer                                   :: LINDEX
      integer                                   :: n
      integer                                   :: idum
      integer                                   :: counter
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      integer                                   :: eloc
      integer                                   :: eglb

      integer, dimension(:), pointer            :: UELDOFIND=>NULL()
      integer                                   :: UnbElNode

      integer, dimension(:), pointer            :: GLBDOF   =>NULL()
      
      logical, dimension(:), pointer            :: unused   =>NULL()
      
      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: NN
      
      integer                                   :: rank

      
! INITIALISATION
      LOC%DNbDOF  = 0
      LOC%isDirCnd = .false.

      UnbElNode = getVarNBELDOF(LOC%ED, 'U1', err)
      call getVarELDOFIND(LOC%ED,'U1',UELDOFIND,err)

      flag = 0 
      NN   = (/0.0d0, 0.0d0, 0.0d0/)

! ALLOCATIONS    
! SUREVALUATION DU NOMBRE DE CONDITIONS
      idum = GLB%DNbDOF
      allocate(unused(LOC%nbNode), stat=err)
      if(err==0) allocate(GLBDOF(GLB%nbNode), stat=err)
      if(err==0) allocate(LOC%DirCndCoord(3,idum), stat=err)
      if(err==0) allocate(LOC%DirCndNormal(3,idum), stat=err)
      if(err==0) allocate(LOC%DirCndTag(idum), stat=err)
      if(err==0) allocate(LOC%DirCndNodeNb(idum), stat=err)
      if(err==0) allocate(MD%DirCndRest(idum), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'DirCndInitialize')
         return
      endif
      unused     = .true.
      
! IDENTIFICATION DES ELEMENTS DE NOTRE PARTITION      
      call MPI_COMM_RANK(MPI_COMM_WORLD, rank, err)
      FINDEX = MD%EPART(rank+1)
      LINDEX = MD%EPART(rank+2) - 1
      
! RESTRICTION CONDITIONS DIRECTIONNELLES
      call IZEROS(GLB%nbNode, GLBDOF)
      do i = 1, GLB%DNbDOF
         kglb         = GLB%DirCndNodeNb(i)
         GLBDOF(kglb) = i
      enddo

      call IZEROS(GLB%DNbDOF, MD%DirCndRest)
      do i = 1 , GLB%nbSurfEL
         vert(1:3) = GLB%SurfElTag(1:3,i)
         eglb      = GLB%SurfElTag(4,i)
         tag       = GLB%SurfElTag(5,i)
      
         eloc = 0
         if(MD%eMetisPart(eglb) == rank)then 
            eloc = IDICHOSEARCH(eglb,MD%EPERM,FINDEX,LINDEX) 
            eloc = eloc - FINDEX + 1
         endif

! CONDITION DIRECTIONNELLE         
         if(eloc/=0)then 
! BARYCENTRE DE LA FACE
            x = GLB%coord(:,vert(1))
     &        + GLB%coord(:,vert(2))
     &        + GLB%coord(:,vert(3))
            x = x/3.0d0
            ddum=DirectionalCondition(tag, x, 0.0d0, NN, flag)
         endif
         
         if(flag > 0 .and. eloc /= 0)then
            kloc = 0
            do j = 1,UnbElNode 
               kglb = GLB%connect(UELDOFIND(j),eglb)
               kloc = LOC%connect(UELDOFIND(j),eloc)
               
               if(unused(kloc)) then
                  idum = GLBDOF(kglb)
                  if(idum /= 0)then
                     unused(kloc) = .false.
                     LOC%DNbDOF = LOC%DNbDOF + 1
                     n          = LOC%DNbDOF
                     LOC%DirCndCoord(1:3,n) = GLB%DirCndCoord(1:3,idum) 
                     LOC%DirCndTag(n)       = GLB%DirCndTag(idum)
                     LOC%DirCndNodeNb(n)    = kloc
                     LOC%DirCndNormal(1:3,n)= GLB%DirCndNormal(1:3,idum)
                     MD%DirCndRest(idum)    = n
                  endif
               endif
            enddo
         endif
      enddo
      LOC%isDirCnd = (LOC%DNbDOF > 0) 
      
   
! DESALLOCATION
      deallocate(unused)
      nullify(unused)
      
      deallocate(GLBDOF)
      nullify(GLBDOF)

! NOTE : PAR CONSTRUCTION, IL N'Y AURA AUCUN DEGRE DE LIBERTE CONNU POUR
! LE MULTIPLICATEUR DE LAGRANGE D.      


      err = OK()
      return
      end subroutine RestrictDirCnd     
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDirCndCoord(MD, DirCndCoord, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                         :: MD
      double precision,dimension(:,:),pointer,intent(out):: DirCndCoord
      integer, intent(out)                               :: err 
      
!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(DirCndCoord)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDirCndCoord')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      DirCndCoord => MD%LOC%DirCndCoord

      err = OK()
      return
      end subroutine getMeshDirCndCoord  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDirCndNormal(MD, DirCndNormal, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                         :: MD
      double precision,dimension(:,:),pointer,intent(out):: DirCndNormal
      integer, intent(out)                               :: err 
      
!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(DirCndNormal)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDirCndNormal')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      DirCndNormal => MD%LOC%DirCndNormal

      err = OK()
      return
      end subroutine getMeshDirCndNormal 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDirCndTag(MD, DirCndTag, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer,dimension(:),pointer,intent(out)  :: DirCndTag
      integer, intent(out)                      :: err 
      
!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(DirCndTag)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDirCndTag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      DirCndTag => MD%LOC%DirCndTag

      err = OK()
      return
      end subroutine getMeshDirCndTag 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDirCndNodeNb(MD, DirCndNodeNb, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer,dimension(:),pointer,intent(out)  :: DirCndNodeNb
      integer, intent(out)                      :: err 
      
!VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(DirCndNodeNb)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshDirCndNodeNb')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      DirCndNodeNb => MD%LOC%DirCndNodeNb

      err = OK()
      return
      end subroutine getMeshDirCndNodeNb 
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isDirCnd(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      isDirCnd = MD%LOC%isDirCnd
      return
      end function isDirCnd  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine FrictionInitialize(MD,err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(inout)             :: MD
      integer, intent(out)                      :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: n
      integer                                   :: idum
      integer                                   :: counter
      double precision                          :: ddum

      integer, dimension(3)                     :: vert
      integer                                   :: tag
      integer                                   :: flag
      integer                                   :: el

      integer, dimension(:), pointer            :: UELDOFIND=>NULL()
      integer                                   :: UnbElNode

      double precision, dimension(3)            :: x
      double precision, dimension(3)            :: u
      double precision, dimension(3)            :: v
      double precision, dimension(3,3)          :: base
      double precision, dimension(3)            :: c
      logical                                   :: IsTag
      

! INITIALISATION
      MD%LOC%FNbData    = 0
      MD%LOC%isFriction = .false.

      UnbElNode = getVarNBELDOF(MD%LOC%ED, 'U1', err)
      call getVarELDOFIND(MD%LOC%ED,'U1',UELDOFIND,err)

      flag = 0
      
! ALLOCATIONS    
! SUREVALUATION DU NOMBRE DE CONDITIONS
      idum = MD%LOC%nbSurfEL*UnbElNode
      allocate(MD%LOC%FrictionData(idum), stat=err)
      if(err==0) allocate(MD%LOC%FrictionDOF(idum), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'FrictionInitialize')
         return
      endif

! CALCUL DU NOMBRE DE CONDITIONS DE FRICTION
      do i = 1 , MD%LOC%nbSurfEL
         vert(1:3) = MD%LOC%SurfElTag(1:3,i)
         el        = MD%LOC%SurfElTag(4,i)
         tag       = MD%LOC%SurfElTag(5,i)
         
! BARYCENTRE DE LA FACE
         x = MD%LOC%coord(:,vert(1))
     &     + MD%LOC%coord(:,vert(2))
     &     + MD%LOC%coord(:,vert(3))
         x = x/3.0d0

! CONDITION DE FRICTION         
         call FrictionCondition(tag,x,0.0d0,base,c(1),c(2),c(3),flag)
         
         if(flag > 0)then
            do j = 1, UnbElNode 
               k = MD%LOC%connect(UELDOFIND(j),el)
               x = MD%LOC%coord(:,k)
               
               IsTag = .false.
               n     = 0
               
               do while(n < MD%LOC%nbNodeTag(k) .and. (.not. IsTag))
                  n      = n + 1
                  IsTag = (tag == MD%LOC%nodeTag(n,k))
               enddo

               if(IsTag)then
                  MD%LOC%FNbData                  = MD%LOC%FNbData + 1
                  MD%LOC%FrictionData(MD%LOC%FNbData) = i
                  MD%LOC%FrictionDOF(MD%LOC%FNbData)  = j
               endif
            enddo
         endif
      enddo
      MD%LOC%isFriction = (MD%LOC%FNbData > 0) 

      err = OK()
      return
      end subroutine FrictionInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshFrictionData(MD, FrictionData, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                   :: MD
      integer, dimension(:), pointer, intent(out)  :: FrictionData
      integer, intent(out)                         :: err 
      
!VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         nullify(FrictionData)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshFrictionData')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      FrictionData => MD%LOC%FrictionData

      err = OK()
      return
      end subroutine getMeshFrictionData  
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshFrictionDOF(MD, FrictionDOF, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer,dimension(:),pointer,intent(out)  :: FrictionDOF
      integer, intent(out)                      :: err 
      
!VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         nullify(FrictionDOF)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshFrictionTag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      FrictionDOF => MD%LOC%FrictionDOF

      err = OK()
      return
      end subroutine getMeshFrictionDOF 
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshFrictionNbData(MD, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err       
      
      getMeshFrictionNbData = MD%LOC%FNbData
      return 
      end function getMeshFrictionNbData
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isFriction(MD)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD

      isFriction = MD%LOC%isFriction
      return
      end function isFriction
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElNumbr(MD, e, elNumbr, err)
      implicit none 
! ARGUMENT(S)     
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: e
      integer, dimension(:), intent(inout)      :: elNumbr
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: VarNBELDOF
      integer, dimension(:), pointer            :: VarELDOFIND  =>NULL()

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: m            = 0 
      integer                                   :: n            = 0
      integer                                   :: ID           = 0

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         elNumbr = 0

         err = FAILURE()
         call WriteErrMessage(err, 'getMeshElNumbr')
         return 
      endif

! CORPS DE LA FONCTION 
      call getVirtMeshElNumbr(MD%LOC, e, elNumbr, err)
      err = OK()
      return
      end subroutine getMeshElNumbr
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshVarElNumbr(MD, e, var, elNumbr, err)
      implicit none 
! ARGUMENT(S)     
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: e
      character(len=*), intent(in)              :: var
      integer, dimension(:), intent(inout)      :: elNumbr
      integer, intent(out)                      :: err

!VERIFICATION
      if(.not. MD%INITIALIZED)then
         elNumbr = 0

         err = FAILURE()
         call WriteErrMessage(err, 'getMeshElNumbr')
         return 
      endif

! CORPS DE LA FONCTION 
      call getVirtMeshVarElNumbr(MD%LOC, e, var, elNumbr, err)

      err = OK()
      return
      end subroutine getMeshVarElNumbr 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElVertex(MD, e, vertex, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                  :: MD
      integer, intent(in)                             :: e
      double precision, dimension(:,:), intent(inout) :: vertex
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: i
      integer                                   :: n

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         vertex(:,:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertex')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%LOC%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      do i = 1, nbElVert
         n = MD%LOC%connect(i,e)
         vertex(:,i) = MD%LOC%coord(:,n)
      enddo

      err = OK()
      return
      end subroutine getMeshElVertex
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElEdgeNodeCoord(MD, e, elEdgeNode, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      double precision, dimension(:,:), intent(inout) :: elEdgeNode
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: nbElEdge
      integer                                   :: i
      integer                                   :: n

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         elEdgeNode(:,:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertex')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%LOC%ED, err)
      nbElEdge = getElNbEdge(MD%LOC%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      do i = 1, nbElEdge
         n = MD%LOC%connect(i+nbElVert,e)
         elEdgeNode(:,i) = MD%LOC%coord(:,n)
      enddo

      err = OK()
      return
      end subroutine getMeshElEdgeNodeCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElVertInd(MD, e, vertInd, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: e
      integer, dimension(:), intent(inout)      :: vertInd
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: i

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         vertInd(:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertInd')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%LOC%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      do i = 1, nbElVert
         vertInd(i) = MD%LOC%connect(i,e)
      enddo

      err = OK()
      return
      end subroutine getMeshElVertInd
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshElPeriodicVertInd(MD, e, vertInd, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                :: MD
      integer, intent(in)                       :: e
      integer, dimension(:), intent(inout)      :: vertInd
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: nbElVert
      integer                                   :: i

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         vertInd(:) = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshElVertInd')
         return
      endif

! INITIALISATION
      nbElVert = getElNbVert(MD%LOC%ED, err)

! PASSAGE DES COORDONNEES DES SOMMETS DE L'ELEMENT e
      if(MD%LOC%isPeriodic)then 
         do i = 1, nbElVert
            vertInd(i) = MD%LOC%MergedNode(MD%LOC%connect(i,e))
         enddo
      else
         do i = 1, nbElVert
            vertInd(i) = MD%LOC%connect(i,e)
         enddo
      endif

      err = OK()
      return
      end subroutine getMeshElPeriodicVertInd      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshConnect(MD, connect, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:,:), pointer, intent(inout) :: connect
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(connect)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshConnect')
         return
      endif

! PASSAGE DE LA TABLE DE CONNECTIVITE
      connect => MD%LOC%connect

      err = OK()
      return
      end subroutine getMeshConnect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshElTag(MD, e, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, intent(in)                             :: e
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED .or. e <1 .or. e > MD%LOC%nbElement)then
         
         getMeshElTag = 0
         err = FAILURE()
         call WriteErrMessage(err,'getMeshElTag')
         return
      endif

! PASSAGE DE LA TABLE DES ID DE MATERIAUX PAR ELEMENT
      getMeshElTag = MD%LOC%ElTag(e)

      err = OK()
      return
      end function getMeshElTag     
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbElTag(MD, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         
         getMeshNbElTag = 0
         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbElTag')
         return
      endif

! PASSAGE DE LA TABLE DES ID DE MATERIAUX PAR ELEMENT
!       getMeshNbElTag = MD%LOC%NbElTag
      getMeshNbElTag = MAXELTAG

      err = OK()
      return
      end function getMeshNbElTag          
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshNeighbor(MD, Neighbor, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                         :: MD
      integer, dimension(:,:,:), pointer, intent(inout)  :: Neighbor
      integer, intent(out)                               :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(Neighbor)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNeighbor')
         return
      endif

! PASSAGE DE LA TABLE DES VOISINS
      Neighbor => MD%LOC%Neighbor

      err = OK()
      return
      end subroutine getMeshNeighbor
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshCoord(MD, coord, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                                :: MD
      double precision, dimension(:,:), pointer, intent(inout)  :: coord
      integer, intent(out)                                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(coord)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshCoord')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      coord => MD%LOC%coord

      err = OK()
      return
      end subroutine getMeshCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshDCoord(MD, coord, var, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                               :: MD
      double precision, dimension(:,:), intent(inout)          :: coord
      character(len=*), intent(in)                             :: var
      integer, intent(out)                                     :: err

! VARIABLES
      integer                                            :: elNbDNode
      integer                                            :: elNbDNodeTot
      integer                                            :: offSet
      integer                                            :: indU

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshCoord')
         return
      endif

! POUR LE MOMENT ON GERE SEULEMENT LE CAS OU UNE VARIABLE EST DG

! RECUPERATION DES DONNEES NECESSAIRES
! NOTE : ON ENVOIE SEULEMENT LA PARTIE DE COOR LIEE A LA VARIABLE SINON
!        ANN ENVOIE UNE ERREUR DE DEPASSEMENT
      elNbDNodeTot = getVarElNbDNode(MD%LOC%ED,'',err)
      elNbDNode    = getVarElNbDNode(MD%LOC%ED,var,err)
      offSet       = MD%LOC%nbNode - MD%LOC%nbElement*elNbDNodeTot + 1
      indU         = offSet + MD%LOC%nbElement*elNbDNode  
! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS DISCONTINUS
      coord(1:3,1:MD%LOC%nbElement*elNbDNode)=
     &            MD%LOC%coord(1:3,offSet:indU)
!       coord(1:3,1:MD%nbElement*elNbDNode)=MD%coord(1:3,offSet:MD%nbNode)

      err = OK()
      return
      end subroutine getMeshDCoord
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshEdgeVert(MD, EV, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:,:), pointer, intent(inout) :: EV
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(EV)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshEdgeVert')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      EV => MD%LOC%EdgeVert

      err = OK()
      return
      end subroutine getMeshEdgeVert
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshFaceVert(MD, FV, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                       :: MD
      integer, dimension(:,:), pointer, intent(inout)  :: FV
      integer, intent(out)                             :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(FV)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshFaceVert')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      FV => MD%LOC%FaceVert

      err = OK()
      return
      end subroutine getMeshFaceVert      
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdge(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdge = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdge')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdge = MD%LOC%nbEdge

      return
      end function getMeshNbEdge
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFace(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFace = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFace')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFace = MD%LOC%nbFace

      return
      end function getMeshNbFace
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbVect(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbVect = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMesNbVect')
         stop
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbVect = MD%LOC%nbVect

      return
      end function getMeshNbVect      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshNodeElement(MD, nodePtr, elementList, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:), pointer, intent(out)     :: nodePtr
      integer, dimension(:), pointer, intent(out)     :: elementList
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(nodePtr)
         nullify(elementList)

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNodeElement')
         return
      endif

! PASSAGE DE LA TABLE DE NOEUD-ELEMENTS
      nodePtr     => MD%LOC%nodePtr
      elementList => MD%LOC%elementList

      err = OK()
      return
      end subroutine getMeshNodeElement

!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdgeNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdgeNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdgeNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdgeNode = MD%LOC%nbEdgeNode

      return
      end function getMeshNbEdgeNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFaceNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFaceNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFaceNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFaceNode = MD%LOC%nbFaceNode

      return
      end function getMeshNbFaceNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbIntNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbIntNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbIntNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbIntNode = MD%LOC%nbIntNode

      return
      end function getMeshnbIntNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbGeoDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbGeoDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbGeoDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbGeoDNode = MD%LOC%nbGeoDNode

      return
      end function getMeshNbGeoDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdgeDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdgeDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdgeDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdgeDNode = MD%LOC%nbEdgeDNode

      return
      end function getMeshNbEdgeDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFaceDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFaceDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFaceDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFaceDNode = MD%LOC%nbFaceDNode

      return
      end function getMeshNbFaceDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbIntDNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbIntDNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbIntDNode')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbIntDNode = MD%LOC%nbIntDNode

      return
      end function getMeshnbIntDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbEdgeVect(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbEdgeVect = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbEdgeVect')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbEdgeVect = MD%LOC%nbEdgeVect

      return
      end function getMeshNbEdgeVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshNbFaceVect(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbFaceVect = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbFaceVect')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshNbFaceVect = MD%LOC%nbFaceVect

      return
      end function getMeshNbFaceVect
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshVarUnknownRange(MD, var, LBND, UBND, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                :: MD
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: LBND
      integer, intent(out)                      :: UBND
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: ID

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE) 

! VERIFICATION
      LBND = 0
      UBND = 0
      if(.not. MD%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshVarUnknownRange')
         return
      endif

! EVALUATION 
      err = OK()
      select case(trim(var)) 
      case('D')
         LBND = 0        
         do i = 1, MAXELVAR
            LBND = LBND+MD%LOC%Var(i)%nbUnknown
         enddo
         UBND = LBND + MD%LOC%DnbUnknown
         LBND = LBND + 1
         
         err = OK() 
      
      case('Q')
         LBND = 0        
         do i = 1, MAXELVAR
            LBND = LBND+MD%LOC%Var(i)%nbUnknown
         enddo
         UBND = LBND + MD%LOC%DnbUnknown + MD%LOC%QnbUnknown
         LBND = LBND + MD%LOC%DnbUnknown + 1
         
         err = OK()         
         
      case('I')
         LBND = 0        
         do i = 1, MAXELVAR
            LBND = LBND+MD%LOC%Var(i)%nbUnknown
         enddo
         UBND = LBND + MD%LOC%DnbUnknown + MD%LOC%QnbUnknown
     &               + MD%LOC%InbUnknown
         LBND = LBND + MD%LOC%DnbUnknown + MD%LOC%QnbUnknown + 1
         
         err = OK()     
      
      case default      
         ID  = getVarID(var,err)
         if(err == 0)then            
            LBND = 0            
            do i = 1, ID-1
               LBND = LBND+MD%LOC%Var(i)%nbUnknown
            enddo
            UBND = LBND+MD%LOC%Var(ID)%nbUnknown
            LBND = LBND+1
            
         endif
      end select

      return
      end subroutine getMeshVarUnknownRange
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getMeshSurfElTag(MD, SurfElTag, err)
! ARGUMENTS
      type(MeshData), intent(in)                      :: MD
      integer, dimension(:,:), pointer, intent(out)   :: SurfElTag
      integer, intent(out)                            :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         nullify(SurfElTag)
         err = FAILURE()
         call WriteErrMessage(err, 'getMeshSurfElTag')
         return 
      endif

! PASSAGE DU TABLEAU PAR REFERENCE
      SurfElTag => MD%LOC%SurfElTag

      err = OK()
      return 
      end subroutine getMeshSurfElTag 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DirichletUpdate(MD, SOL, t, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)                   :: MD
      double precision, dimension(:), intent(inout)   :: SOL
      double precision, intent(in)                    :: t
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: k            = 0
      integer                                   :: n            = 0 
      integer                                   :: ID
      integer                                   :: e1
      integer                                   :: e2
      integer                                   :: f1 
      integer                                   :: f2 
      integer                                   :: f3
      double precision                          :: val          = 0.0d0
      integer                                   :: nbQuad       = 0
      double precision, dimension(:,:), pointer :: Quad        => NULL()
      double precision, dimension(:), pointer   :: Weight      => NULL()
      integer                                   :: nbQuad2D     = 0 
      double precision, dimension(:,:), pointer :: Quad2D      => NULL()
      double precision, dimension(:), pointer   :: Weight2D    => NULL()
      double precision, dimension(3,4)          :: elVert
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         SOL = 0.0d0

         err = FAILURE()
         call WriteErrMessage(err,'DirichletUpdate')
         return
      endif

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
! DEGRE DE LIBERTE PAR NOEUDS PAR VARIABLE
      nbQuad = getQuadNbPoint(MD%LOC%QD,1,err)
      call getQuadPoint(MD%LOC%QD,1,Quad,err)
      call getQuadWeight(MD%LOC%QD,1,Weight,err)
      nbQuad2D = getQuadNbPoint(MD%LOC%QD,2,err)
      call getQuadPoint(MD%LOC%QD,2,Quad2D,err)
      call getQuadWeight(MD%LOC%QD,2,Weight2D,err)

! RECHERCHE DES DDL CONNUS
      do n = MD%LOC%nbVar, 1, -1
         ID = getVarID(MD%LOC%VarName(n),err)
         if(.not. MD%LOC%Var(ID)%disc)then 
            do i = 1, MD%LOC%Var(ID)%nbDOF
               if(MD%LOC%Var(ID)%numbr(i)>MD%LOC%nbUnknown)then 
                  if(MD%LOC%Var(ID)%vect) then
                     if(MD%LOC%nbEdgeTag(i)>0 .and. 
     &                                      MD%LOC%Var(ID)%EdgeVect)then 
                        e1  = MD%LOC%EdgeVert(1,i)
                        e2  = MD%LOC%EdgeVert(2,i)
                        
                        val = getVectSOLNedelec
     &                  (
     &                  MD%LOC%Var(ID)%name, MD%LOC%EdgeTag(:,i),  
     &                  MD%LOC%nbEdgeTag(i), Quad, Weight, nbQuad,  
     &                  MD%LOC%coord(:,e1), MD%LOC%coord(:,e2), t
     &                  )
                        SOL(MD%LOC%Var(ID)%numbr(i)) = val
                     endif
                     if(MD%LOC%nbFaceTag(i)>0 .and. 
     &                                      MD%LOC%Var(ID)%FaceVect)then
                        f1  = MD%LOC%FaceVert(1,i)
                        f2  = MD%LOC%FaceVert(2,i)
                        f3  = MD%LOC%FaceVert(3,i)

                        val = getVectSOLRaviartThomas
     &                  (
     &                  MD%LOC%Var(ID)%name, MD%LOC%FaceTag(:,i), 
     &                  MD%LOC%nbFaceTag(i), Quad2D, Weight2D, nbQuad2D, 
     &                  MD%LOC%coord(:,f1), MD%LOC%coord(:,f2), 
     &                  MD%LOC%coord(:,f3), f1, f2, f3, t, err
     &                  )
                        SOL(MD%LOC%Var(ID)%numbr(i)) = val
                     endif
                  else
                     if(MD%LOC%nbNodeTag(i)>0)then     
                     
                        val = getNodeSOL
     &                  (
     &                  MD%LOC%Var(ID)%name, MD%LOC%NodeTag(:,i),  
     &                  MD%LOC%nbNodeTag(i), MD%LOC%coord(:,i), t
     &                  )
                        SOL(MD%LOC%Var(ID)%numbr(i)) = val
                     endif
                  endif
               endif
            enddo
         endif
      enddo
 
      nullify(Quad)
      nullify(Weight)
      nullify(Quad2D)
      nullify(Weight2D)

      err = OK()
      return
      end subroutine DirichletUpdate
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SetInitialSolution(MD, SOL, err)
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(inout)                   :: MD
      double precision, dimension(:), intent(inout)   :: SOL
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      integer                                   :: j            = 0
      integer                                   :: k            = 0
      integer                                   :: e1
      integer                                   :: e2
      integer                                   :: m            = 0
      integer                                   :: n 
      integer                                   :: ID
      
      integer                                   :: nbQuad       = 0
      double precision, dimension(:,:), pointer :: Quad        => NULL()
      double precision, dimension(:), pointer   :: Weight      => NULL()
      integer                                   :: nbQuad2D     = 0 
      double precision, dimension(:,:), pointer :: Quad2D      => NULL()
      double precision, dimension(:), pointer   :: Weight2D    => NULL()
      
      double precision, dimension(3)            :: vect       = 0.0d0
      double precision, dimension(3)            :: dtmp
      double precision, dimension(3)            :: coord
      double precision, dimension(3)            :: coord1
      double precision, dimension(3)            :: coord2
      double precision                          :: SolInit
      integer                                   :: offSet
      integer                                   :: elNbDNode
      double precision, dimension(3,3)          :: TriaVert 
      double precision, dimension(3)            :: normalVect
      double precision                          :: ddum 
      logical                                   :: isEdgeVect
      logical                                   :: isFaceVect 
      integer                                   :: f1 
      integer                                   :: f2 
      integer                                   :: f3
      double precision                          :: sign 
      double precision                          :: jac2D
      integer                                   :: idum 
      integer, dimension(:,:), pointer          ::ElEdgeGraph=> NULL()
      integer                                   :: element

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         SOL = 0.0d0
         err = FAILURE()
         call WriteErrMessage(err,'SetInitialSolution')
         return
      endif

! RECCUPERATION DES DONNEES NECESSAIRES DANS LE MODULE ELEMENT
! DEGRE DE LIBERTE PAR NOEUDS PAR VARIABLE
      nbQuad = getQuadNbPoint(MD%LOC%QD,1,err)
      call getQuadPoint(MD%LOC%QD,1,Quad,err)
      call getQuadWeight(MD%LOC%QD,1,Weight,err)
      nbQuad2D = getQuadNbPoint(MD%LOC%QD,2,err)
      call getQuadPoint(MD%LOC%QD,2,Quad2D,err)
      call getQuadWeight(MD%LOC%QD,2,Weight2D,err)

      call getElEdgeGraph(MD%LOC%ED, elEdgeGraph, err)

! ATTENTION : POUR LE MOMENT, ON NE GERE PAS DEUX VARIABLES DG EN MEME 
!             TEMPS 

! RECHERCHE DES DDL CONNUS
      do n = MD%LOC%nbVar, 1, -1
         ID =  getVarID(MD%LOC%VarName(n),err)
         isEdgeVect = .false.
         isFaceVect = .false.
         isEdgeVect =isEdgeVectorialVar(MD%LOC%ED,MD%LOC%VarName(n),err)
         isFaceVect =isFaceVectorialVar(MD%LOC%ED,MD%LOC%VarName(n),err)
         if(MD%LOC%Var(ID)%disc)then
            elNbDNode = 
     &         getVarElNbDNode(MD%LOC%ED,trim(MD%LOC%Var(ID)%name),err)
            offSet = MD%LOC%nbNode - MD%LOC%nbElement*elNbDNode
         endif
         do i = 1, MD%LOC%Var(ID)%nbDOF
            if(MD%LOC%Var(ID)%vect .and. .not. MD%LOC%Var(ID)%disc) then
               if(isEdgeVect)then 
                  if(MD%LOC%Var(ID)%numbr(i)<=MD%LOC%nbUnknown .or. 
     &               MD%LOC%nbEdgeTag(i)==0)then  
        
                     e1 = MD%LOC%EdgeVert(1,i)
                     e2 = MD%LOC%EdgeVert(2,i)
                     
                     coord1  = MD%LOC%coord(:,e1) 
                     coord2  = MD%LOC%coord(:,e2) 
                     vect    = coord2 - coord1
                     
                     SolInit = 0.0d0
                     do k = 1, nbQuad
                        coord = coord1+Quad(1,k)*vect

                        call InitialSolution
     &                  (
     &                  trim(MD%LOC%Var(ID)%name),coord,dtmp
     &                  )
                        SolInit = SolInit 
     &                      +(vect(1)*dtmp(1)
     &                      + vect(2)*dtmp(2)
     &                      + vect(3)*dtmp(3))*Weight(k)
                     enddo
                     SOL(MD%LOC%Var(ID)%numbr(i)) = SolInit
                  endif
               endif

              if(isFaceVect)then  
                if(MD%LOC%Var(ID)%numbr(i)<=MD%LOC%nbUnknown .or. 
     &            MD%LOC%nbFaceTag(i)==0)then  

                  f1  = MD%LOC%FaceVert(1,i)
                  f2  = MD%LOC%FaceVert(2,i)
                  f3  = MD%LOC%FaceVert(3,i)
                     
                  triaVert(:,1) = MD%LOC%coord(:,f1) 
                  triaVert(:,2) = MD%LOC%coord(:,f2) 
                  triaVert(:,3) = MD%LOC%coord(:,f3)

! ACQUISITION DU SIGNE VENANT DE LA CONVENTION DE L'ORIENTATION
                  sign = FaceVectSign(f1,f2,f3)   

                  jac2D = AreaJacobian(triaVert, normalVect)   
                  SolInit = 0.0d0
                  do k = 1, nbQuad2D
                    call El2DEl3DK
     &                   (
     &                    Quad2D(:,k), triaVert, coord, err
     &                   ) 

                    call InitialSolution
     &               (
     &               trim(MD%LOC%Var(ID)%name),coord,dtmp
     &               )
                    SolInit = SolInit 
     &                       + (normalVect(1)*dtmp(1)
     &                       +  normalVect(2)*dtmp(2)
     &                       +  normalVect(3)*dtmp(3))*Weight2D(k)
                  enddo
                  SolInit = SolInit*sign*abs(jac2D)*2.0d0
                  SOL(MD%LOC%Var(ID)%numbr(i))=SolInit
                endif
              endif


            elseif(MD%LOC%Var(ID)%disc .and. 
     &                           .not. MD%LOC%Var(ID)%vect)then

                  call InitialSolution
     &            (
     &            trim(MD%LOC%Var(ID)%name), MD%LOC%coord(:,i+offSet),
     &            SolInit
     &            )
                  SOL(MD%LOC%Var(ID)%numbr(i)) = SolInit

            elseif( MD%LOC%Var(ID)%disc .and. MD%LOC%Var(ID)%vect .and. 
     &             MD%LOC%Var(ID)%EdgeVect )then  
! ATTENTION : ON PREND EN CONSIDERATION QU'IL Y A QUE 6 DDL POUR LES EDGES 
!             VECTORIELS POUR DG PAR ELEMENT ET QU'ILS SONT NUMEROTES DE 
!             FACON CONTINUS : EL 1 : 1 2 3 4 5 6, EL 2 : 7 8 9 10 11 12, ...
                  idum = mod(i,6) 
                  element = i/6 + 1
                  if(idum==0)then 
                    idum = 6
                    element = element - 1;
                  endif 

                  e1 = elEdgeGraph(1,idum)
                  e2 = elEdgeGraph(2,idum)
                  e1 = MD%LOC%connect(e1,element)
                  e2 = MD%LOC%connect(e2,element)

                  if(e2<e1)then
                     idum = e2 
                     e2 = e1
                     e1 = idum
                  endif 
                     
                  coord1  = MD%LOC%coord(:,e1) 
                  coord2  = MD%LOC%coord(:,e2) 
                  vect    = coord2 - coord1
                     
                  SolInit = 0.0d0
                  do k = 1, nbQuad
                     coord = coord1 + Quad(1,k)*vect

                     call InitialSolution
     &               (
     &               trim(MD%LOC%Var(ID)%name),coord,dtmp
     &               )
                     SolInit = SolInit 
     &                       + (vect(1)*dtmp(1)
     &                       +  vect(2)*dtmp(2)
     &                       +  vect(3)*dtmp(3))*Weight(k)
                  enddo
                  SOL(MD%LOC%Var(ID)%numbr(i)) = SolInit


            else
               if(MD%LOC%Var(ID)%numbr(i)<=MD%LOC%nbUnknown .or. 
     &            MD%LOC%nbNodeTag(i)==0)then 

                  call InitialSolution
     &            (
     &            trim(MD%LOC%Var(ID)%name), MD%LOC%coord(:,i), SolInit
     &            )
                  SOL(MD%LOC%Var(ID)%numbr(i)) = SolInit
               endif
            endif
         enddo
      enddo

! GENERALEMENT CA DONNE UNE CHANCE AUX SOLVEURS ITERATIFS.
      if(MD%LOC%isDebit) then
         do i = 1, MD%LOC%QNbDOF
            SOL(MD%LOC%Qnumbr(i)) = 1.0d-6
         enddo
      endif  
      
! GENERALEMENT CA DONNE UNE CHANCE AUX SOLVEURS ITERATIFS.
      if(MD%LOC%isCurrent) then
         do i = 1, MD%LOC%INbDOF
            SOL(MD%LOC%Inumbr(i)) = 1.0d-6
         enddo
      endif   

! DEALLOCATION/NULLIFY
      nullify(elEdgeGraph)     

      err = OK()
      return
      end subroutine SetInitialSolution
!======================================================================!
!                                                                      !
!======================================================================!     
      subroutine AddMeshOptional(MD,name,err)
! ARGUMENTS
      type(MeshData), intent(inout)             :: MD
      character(len=*), intent(in)              :: name 
      integer, intent(out)                      :: err 
      
! VARIABLES
      character(len=CST_BUFFLEN)                :: from
      character(len=CST_BUFFLEN)                :: message
      
! INITIALISATION
      from = 'AddMeshOptional'
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         err = FAILURE()
         message = 'module non initialise'
         call WriteErrMessage(err, from, message)
         return 
      endif 
      
      call AddVirtMeshOptional(MD%GLB,name,err)
      MD%GLBNBOPTDOF = MD%GLB%nbOptDOF
      call AddVirtMeshOptional(MD%LOC,name,err)
      
      return 
      end subroutine AddMeshOptional
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine WriteSolutionData(MD,filename,err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)             :: MD
      character(len=*), intent(in)              :: filename
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: rank
      
      call MPI_COMM_RANK(MPI_COMM_WORLD,rank,err)
      
      if(rank == 0)then
         write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table des coordonnees                 |'
         call WriteCoord(MD%GLB,filename,err)

         write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture de la table de connectivite                 |'      
         call WriteConnect(MD%GLB,filename,err)
 
         write(IOS_STDOUT,'(a)') 
     &   '|    - Ecriture des variables                               |'
         call WriteVariable(MD%GLB,filename,err)        
      endif 
      
! DESALLOCATION DE GLOBAL
      call VirtMeshFinalize(MD%GLB, err)
      
      end subroutine WriteSolutionData
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshGlbNbGeoNode(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshGlbNbGeoNode = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshGlbNbDOF')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshGlbNbGeoNode = MD%GLBNBGEONODE

      return
      end function getMeshGlbNbGeoNode 
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshGlbNbDOF(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshGlbNbDOF = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshGlbNbDOF')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshGlbNbDOF = MD%GLBNbDOF

      return
      end function getMeshGlbNbDOF 
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshGlbnbUnknown(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshGlbnbUnknown = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshGlbnbUnknown')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshGlbnbUnknown = MD%GLBnbUnknown

      return
      end function getMeshGlbnbUnknown  
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getMeshGlbnbOptDOF(MD, err)
      implicit none 
! ARGUMENT
      type(MeshData), intent(in)                :: MD
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshGlbnbOptDOF = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshGlbnbOptDOF')
         return
      endif

! PASSAGE DE LA TABLE DES COORDONNEES DES NOEUDS
      getMeshGlbnbOptDOF = MD%GLBnbOptDOF

      return
      end function getMeshGlbnbOptDOF      
!======================================================================!
!                                                                      !
!======================================================================!             
      subroutine getMeshCommTbl(MD, WEIGHT, SHARE_PART, NB_SHARE, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      integer, dimension(:), pointer, intent(out)  :: WEIGHT
      integer, dimension(:), pointer, intent(out)  :: SHARE_PART
      integer, intent(out)                         :: NB_SHARE
      integer, intent(out)                         :: err
      
! PASSAGE DES TABLES
      WEIGHT     => MD%WEIGHT
      SHARE_PART => MD%SHARE_PART
      NB_SHARE   =  MD%NB_SHARE
      
      err = OK()
      return 
      end subroutine getMeshCommTbl   
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine getMeshExpand(MD, EXPAND, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      integer, dimension(:), pointer, intent(out)  :: EXPAND
      integer, intent(out)                         :: err
      
! PASSAGE DES TABLES
      EXPAND => MD%EXPAND
      
      err = OK()
      return 
      end subroutine getMeshExpand      
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine getMeshRestrict(MD, RESTRICT, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      integer, dimension(:), pointer, intent(out)  :: RESTRICT
      integer, intent(out)                         :: err
      
! PASSAGE DES TABLES
      RESTRICT => MD%RESTRICT
      
      err = OK()
      return 
      end subroutine getMeshRestrict           
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine getMeshPartition(MD, EPART, EPERM, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      integer, dimension(:), pointer, intent(out)  :: EPART
      integer, dimension(:), pointer, intent(out)  :: EPERM
      integer, intent(out)                         :: err
      
! PASSAGE DES TABLES
      EPART => MD%EPART
      EPERM => MD%EPERM
      
      err = OK()
      return 
      end subroutine getMeshPartition    
!======================================================================!
!                                                                      !
!======================================================================!   
      integer function getMeshGlbNbElement(MD, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                   :: MD
      integer, intent(out)                         :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshGlbNbElement = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshGlbNbElement')
         return
      endif

! PASSAGE DE L'INFO      
      getMeshGlbNbElement = MD%GLBNBELEMENT
      
      err = OK()
      return 
      end function getMeshGlbNbElement
!======================================================================!
!                                                                      !
!======================================================================!    
      subroutine BuildMeshDGVectSharedNode(MD, GLB, LOC, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(inout)                :: MD
      type(VirtMeshData), intent(inout)            :: GLB
      type(VirtMeshData), intent(inout)            :: LOC
      integer, intent(out)                         :: err
! VARIABLES  
      integer                                :: e 
      integer                                :: i 
      integer                                :: j 
      integer                                :: k
      integer                                :: m 
      integer                                :: n  
      integer                                :: idum 
      integer                                :: idum1
      integer                                :: idum2 
      integer                                :: idum3
      integer                                :: idum4
      integer                                :: idum5
      integer                                :: idum6
      integer                                :: idum7
      integer                                :: idum8
      integer                                :: ID 
      integer                                :: elNbFace
      integer                                :: rank 
      integer                                :: nbGlbDDL
      integer                                :: nbLocDDL
      integer                                :: nbElVert 
      integer                                :: nbElEdge
      integer                                :: nbDDLEl
      integer                                :: nbGlbElement
      integer                                :: nbLocElement
      integer                                :: nbGlbDGGeoShareNode
      integer                                :: nbGlbDGEdgeShareNode
      integer                                :: nbGlbDGVectEdgeShareDDL
      integer                                :: nbTotGlbDGShareDDL
      integer                                :: nbLocDGShareDDL
      integer                                :: offSetGlbDGGeoNode
      integer                                :: offSetLocDGGeoNode
      integer                                :: offSetGlbDGEdgeNode
      integer                                :: offSetLocDGEdgeNode
      integer                                :: offSetDGElNode
      integer                                :: nbGlbDGDDLShare
      integer                                :: nbElVect
      integer                                :: nbElDNode
      integer, dimension(:), pointer         :: RestSharedDDL  => NULL() 
      integer, dimension(:), pointer         :: ExpSharedDDL   => NULL()
      integer, dimension(:), pointer         :: offSetVarDG    => NULL()
      character(len=16)                      :: var 
      integer                                :: offSetDGElVect

! ACQUISITION DU RANG DU PROCESSUS
      call MPI_Comm_Rank(MPI_COMM_WORLD, rank, err)

! ACQUISITION DES INFOS SUR L'ELEMENT
      elNbFace = getElNbFace(LOC%ED, err)
      nbElVert = getElNbVert(LOC%ED, err)
      nbElEdge = getElNbEdge(LOC%ED, err)
! IL Y A TOUJOURS LES SOMMETS DE L'ELEMENT DANS LA TABLE CONNECT
      idum1    = getElVarNbEdgeNode(LOC%ED,'',err)
      idum2    = getElVarNbFaceNode(LOC%ED,'',err)
      idum3    = getElVarNbIntNode(LOC%ED,'',err)
      nbElVect = getVarElNbVect(LOC%ED, '', err)
      nbElDNode= getVarElNbDNode(LOC%ED, '', err)
      offSetDGElNode = nbElVert + idum1*nbElEdge + idum2*elNbFace +  
     &                 idum3 + nbElVect 
      offSetDGElVect = offSetDGElNode + nbElDNode 
      nbGlbDDL = 0
      nbLocDDL = 0
      if(GLB%FT%isP2)then
         nbGlbDDL = (nbElVert+nbElEdge)*GLB%nbElement
         nbLocDDL = (nbElVert+nbElEdge)*LOC%nbElement
      elseif(GLB%FT%isP1)then
         nbGlbDDL = (nbElVert)*GLB%nbElement
         nbLocDDL = (nbElVert)*LOC%nbElement
      endif 

      if(GLB%FT%isN1)then
         nbGlbDDL = nbGlbDDL + (nbElEdge)*GLB%nbElement
         nbLocDDL = nbLocDDL + (nbElEdge)*LOC%nbElement
      endif 

      offSetGlbDGGeoNode = nbElVert*GLB%nbElement
      offSetLocDGGeoNode = nbElVert*LOC%nbElement

      offSetGlbDGEdgeNode = (nbElVert+nbElEdge)*GLB%nbElement
      offSetLocDGEdgeNode = (nbElVert+nbElEdge)*LOC%nbElement

! ALLOCATION DE LA TABLE DE RESTRICTION DES DDL DG PARTAGES
      allocate(RestSharedDDL(nbGlbDDL), stat=err)
      if(err==0) allocate(offSetVarDG(MAXELVAR), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'BuildMeshDGVectSharedNode1')
         return
      endif

! INITIALISATION
      call IZEROS(nbGlbDDL, RestSharedDDL)
      nbGlbDGGeoShareNode     = 0
      nbGlbDGEdgeShareNode    = 0
      nbGlbDGVectEdgeShareDDL = 0
      nbTotGlbDGShareDDL      = 0 
      nbLocDGShareDDL         = 0 

! RAPPEL : ON PREND POUR ACQUIS QUE LES DDLS DANS LES FLUX TABLES POUR LES 
!          NODAUX (FaceNumP) SONT DANS L'ORDRE SUIVANT:
!          [
!            GEO DE ELEMENT 1
!            EDGE DE ELEMENT 1
!            GEO DE ELEMENT 2
!            EDGE DE ELEMENT 2
!            ...
!            GEO DE ELEMENT k
!            EDGE DE ELEMENT k
!            ... 
!          ]
!          ON CONSIDERE QUE LES DDLS VECTORIAUX SONT CONSTRUITS DANS UNE 
!          AUTRE TABLE (FaceNumV) ET QU'ILS ONT UNE NUMEROTATION 
!          INDEPENDANTE. 
!          ON PREND AUSSI POUR ACQUIS QUE LES NOEUDS GEO SONT NUMEROTES 
!          AU COMPLET AVANT LES NOEUDS SUR LES EDGES ET QUE LES NOEUDS 
!          SUR LES EDGES SONT NUMEROTES AU COMPLET AVANT LES NOEUDS SUR 
!          LES FACES DANS CONNECT ET QUE LES NOEUDS SUR LES FACES SONT 
!          NUMEROTES, 
!          IE
!                          CONNECT
!                GEO   |    EDGE     |    FACE      |   EDGE VECTORIEL
! ELEMENT 1 :  1 2 3 4   9  10 11 12   17 18 19 20    1  2  3  4   5   6
! ELEMENT 2 :  5 6 7 8   13 14 15 16   21 22 23 24    7  8  9  10  11  12
!                               ...
!          ON CONSIDERE SEULEMENT P1, P2 ET N1. SI VOUS AJOUTEZ D'AUTRES 
!          TYPES DE DDL, JE VOUS SUGGERE D'EMPLOYER LA MEME LOGIQUE.


! ON PARCOURT LA TABLE ElNumP.
! ON VEUT LE NOMBRE DE DDL PAR ELEMENT
      nbDDLEl = 0
      if(GLB%FT%isP1) nbDDLEl = nbElVert
      if(GLB%FT%isP2) nbDDLEl = nbElVert + nbElEdge
      if(GLB%FT%isN1) nbDDLEl = nbDDLEl + nbElEdge
      do k = 1, nbGlbDDL
        do i = 1, elNbFace 
         if(GLB%FT%isP1) idum = GLB%FT%ElNumP(k,i)
         if(GLB%FT%isN1) idum = GLB%FT%ElNumV(k,i)
! ON TROUVE L'ELEMENT AUQUEL APPARTIENT LE DDL COURANT
          idum1 = (k-1)/nbDDLEl + 1!C'EST = A FLOOR((k-1)/nbDDLEl)+1
! VERIFICATION QUE LES DDLS FONT PARTI DE LA MEME PARTITION
          if(MD%eMetisPart(idum)/=MD%eMetisPart(idum1))then
! NOTE : ON PASSE PAR CONNECT POUR S'ASSURER QUE LES DDLS DE LA 
!        TABLE DE FLUX CORRESPOND A LA POSITION APPROPRIEE DANS LA TABLE 
!        DE RESTRICTION ET CA FACILITE LA RENUMEROTATION POUR OBTENIR 
!        L'ORDRE SUIVANT DANS LA TABLE D'EXPANSION : TOUS LES NOEUDS 
!        GEO, PUIS LES NOEUDS EDGES, PUIS LES EDGES VECTORIAUX.
            idum2 = mod(k-1,nbDDLEl)
            if(GLB%FT%isP1 .or. GLB%FT%isP2)then 
               idum3 = GLB%connect(idum2+1+offSetDGElNode,idum1)
            elseif(GLB%FT%isN1)then 
               idum3 = GLB%connect(idum2+1+offSetDGElVect,idum1)
               if(GLB%FT%isP1)then 
                  idum3 = idum3 + offSetGlbDGGeoNode
               elseif(GLB%FT%isP2)then 
                  idum3 = idum3 + offSetGlbDGEdgeNode
               endif
            endif 

            if(RestSharedDDL(idum3)==0)then 
              nbTotGlbDGShareDDL = nbTotGlbDGShareDDL + 1
! ON COMPTE LES DIFFERENTS TYPES DE DDLS 
               if(.not. GLB%FT%isN1)then
                  if(idum2<nbElVert)then
                     nbGlbDGGeoShareNode  = nbGlbDGGeoShareNode + 1 
                  endif
                  if(idum2>=nbElVert .and. idum2<nbElVert+nbElEdge)then
                     nbGlbDGEdgeShareNode = nbGlbDGEdgeShareNode + 1
                  endif
               else
                  if(.not. GLB%FT%isP1)then 
                     if(idum2<nbElEdge)then 
                        nbGlbDGVectEdgeShareDDL = 
     &                     nbGlbDGVectEdgeShareDDL + 1
                     endif
                  elseif(.not. GLB%FT%isP2)then 
                     if(idum2<nbElVert)then
                        nbGlbDGGeoShareNode  = nbGlbDGGeoShareNode + 1 
                     endif
                     if(idum2>=nbElVert.and.idum2<nbElVert+nbElEdge)then
                        nbGlbDGVectEdgeShareDDL = 
     &                          nbGlbDGVectEdgeShareDDL + 1
                     endif

                  else
                     if(idum2<nbElVert)then
                        nbGlbDGGeoShareNode  = nbGlbDGGeoShareNode + 1 
                     endif
                     if(idum2>=nbElVert.and.idum2<nbElVert+nbElEdge)then
                        nbGlbDGEdgeShareNode = nbGlbDGEdgeShareNode + 1
                     endif
                     if(idum2>=nbElVert+nbElEdge)then 
                        nbGlbDGVectEdgeShareDDL = 
     &                     nbGlbDGVectEdgeShareDDL + 1
                     endif 
                  endif
               endif 
! ON INSERE DANS RestSharedDDL.
              RestSharedDDL(idum3) = nbTotGlbDGShareDDL
! SI LE NOEUD APPARTIENT AU PROCESSEUR COURANT 
              if(MD%eMetisPart(idum1)==rank)then
                nbLocDGShareDDL = nbLocDGShareDDL + 1 
              endif
            endif
          endif 
        enddo
      enddo 

! ON RENUMEROTE 
! NOTE : ON S'ASSURE QUE LES NOEUDS DE LA RESTRICTION RESPECTE CET 
!        ORDRE : 
!      [ TOUS LES GEO NODES ; TOUS LES EDGES NODES ; TOUS LES EDGES VECT ]
!        AFIN DE S'ASSURER DE LA COMPATIBILITE AVEC LA TABLE DE FLUX ET 
!        DE PERMETTRE UN MAPPING DE REFERENCE POUR P1, P2 ET N1 EN UTILISANT
!        LA CONCATENATION, IE LES COMPOSANTES DU VECTEUR EXPANSION DE 
!        1 A nbGlbDGGeoShareNode CORRESPOND AU NOEUD DE P1, 1 A 
!        (nbGlbDGGeoShareNode + nbGlbDGEdgeShareNode) CORRESPOND AU 
!        NOEUD DE P2 ET (nbGlbDGGeoShareNode + nbGlbDGEdgeShareNode) A 
!        (nbGlbDGGeoShareNode + nbGlbDGEdgeShareNode + nbGlbDGVectEdgeShareDDL)
!        CORRESPOND AU DDL A N1 
      k = 0 
      do i = 1, nbGlbDDL
        if(RestSharedDDL(i)/=0)then
          k = k + 1
          RestSharedDDL(i) = k 
        endif
      enddo  

! ALLOCATION DE LA TABLE D'EXPANSION DES NOEUDS DG PARTAGES.
! LA TABLE RELIE LES NOEUDS PARTAGES GLOBAL A CEUX LOCAL 
      allocate(ExpSharedDDL(nbTotGlbDGShareDDL), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,  'BuildMeshDGVectSharedNode3')
         return
      endif
! INITIALISATION
      call IZEROS(nbTotGlbDGShareDDL, ExpSharedDDL)
      n = 0 

      do i = 1, LOC%nbElement                     
! ON CHERCHE L'ELEMENT GLOBAL CORRESPONDANT 
         idum = MD%EPART(rank+1)-1+i 
         e = MD%eperm(idum)
! ON VEUT LES FLUX 
         idum = nbDDLEl*(e-1)+1
         idum2 = nbDDLEl*(i-1)+1
         if(GLB%FT%isP2)then
            idum5 = idum - (e-1)*nbElEdge
            idum6 = idum2 - (i-1)*nbElEdge
         elseif(GLB%FT%isP1)then 
            idum5 = idum
            idum6 = idum2
         endif
         if(GLB%FT%isN1)then
            if(GLB%FT%isP1 .or. GLB%FT%isP2)then
               idum5 = idum5 - (e-1)*nbElEdge 
               idum6 = idum6 - (i-1)*nbElEdge
            else
               idum5 = idum 
               idum6 = idum2 
            endif 
         endif 

         if(GLB%FT%isP1)then 
            do j = 1, nbElVert
               idum1 = idum + j - 1
               idum3 = idum2 + j - 1
               idum7 = idum5 + j - 1 
               idum8 = idum6 + j - 1 
               do k = 1, elNbFace 
                  if(GLB%FT%faceNumP(idum1,k)/=idum7)then
                     if(LOC%FT%faceNumP(idum3,k)==idum8)then
! LE NOEUD N'APPARTIENT PAS A LA PARTITION. 
! ON IDENTIFIE ALORS NEGATIVEMENT LE NOEUD CORRESPONDANT DE GLOBAL.
! ON PEUT L'IDENTIFIER DANS LA TABLE PAR LE SIGNE NEGATIF.
                        idum4 = GLB%FT%FaceNumP(idum1,k)
                        LOC%FT%faceNumP(idum3,k)=-RestSharedDDL(idum4) 
                     endif
                  endif
               enddo
! ON REMPLIT LA TABLE D'EXPANSION
               idum4 = RestSharedDDL(idum7)
               if(idum4/=0)then
                  if(ExpSharedDDL(idum4)==0)then
                     ExpSharedDDL(idum4) = idum8
                     n = n + 1
                  endif 
               endif
            enddo
         endif 
         if(GLB%FT%isP2)then
            idum5 = idum + nbElVert
            idum6 = idum2 + nbElVert 
            idum = (e-1)*nbElEdge + offSetGlbDGGeoNode + 1
            idum2 = (i-1)*nbElEdge + offSetLocDGGeoNode + 1

            do j = 1, nbElEdge
               idum7 = idum5 + j - 1
               idum8 = idum6 + j - 1 
               idum1 = idum + j - 1
               idum3 = idum2 + j - 1 
               do k = 1, elNbFace 
                  if(GLB%FT%faceNumP(idum7,k)/=idum1)then
                     if(LOC%FT%faceNumP(idum8,k)==idum3)then
! LE NOEUD N'APPARTIENT PAS A LA PARTITION. 
! ON IDENTIFIE ALORS NEGATIVEMENT LE NOEUD CORRESPONDANT DE GLOBAL.
! ON PEUT L'IDENTIFIER DANS LA TABLE PAR LE SIGNE NEGATIF.
                        idum4 = GLB%FT%FaceNumP(idum7,k)
                        LOC%FT%faceNumP(idum8,k)=-RestSharedDDL(idum4)
                     endif
                  endif
               enddo
! ON REMPLIT LA TABLE D'EXPANSION
               idum4 = RestSharedDDL(idum1) 
               if(idum4/=0)then
                  if(ExpSharedDDL(idum4)==0)then
                     ExpSharedDDL(idum4) = idum3
                     n = n + 1 
                  endif
               endif
            enddo
         endif 

         if(GLB%FT%isN1)then
! ATTENTION : POUR LES DDLS VECTORIAUX, LA TABLE DE FLUX POUR LES 
! VECTORIAUX FaceNumV EST DIFFERENTE DE CELLE DES NODAUX FaceNumP.
! ELLE EST CONSTRUITE A PARTIR DU MEME PRINCIPE, MAIS LA NUMEROTATION 
! EST INDEPENDANTE : IL FAUT EN TENIR COMPTE. 
!             if(GLB%FT%isP1 .or. GLB%FT%isP2)then     
!！ LES OFFSETS NE SONT PAS BONS : ATTENTION, ON CONSIDERE QUE LA TABLE DE FLUX VECT RECOMMENCE A NUMEROTER A PARTIR DE 1...
               idum  = (e-1)*nbElEdge + 1!+ offSetGlbDGEdgeNode + 1
               idum2 = (i-1)*nbElEdge + 1!+ offSetLocDGEdgeNode + 1
               idum5 = idum
               idum6 = idum2
!             endif

            do j = 1, nbElEdge
               idum7 = idum5 + j - 1
               idum8 = idum6 + j - 1 
               idum1 = idum + j - 1
               idum3 = idum2 + j - 1 
               do k = 1, elNbFace 
                  if(GLB%FT%faceNumV(idum7,k)/=idum1)then
                     if(LOC%FT%FaceNumV(idum8,k)==idum3)then
! LE DDL N'APPARTIENT PAS A LA PARTITION. 
! ON IDENTIFIE ALORS NEGATIVEMENT LE DDL CORRESPONDANT DE GLOBAL.
! ON PEUT L'IDENTIFIER DANS LA TABLE PAR LE SIGNE NEGATIF.
                        idum4 = GLB%FT%FaceNumV(idum7,k)
                        if(Glb%FT%isP1)then 
                           idum4 = idum4 + offSetGlbDGGeoNode
                        elseif(GLB%FT%isP2)then 
                           idum4 = idum4 + offSetGlbDGEdgeNode 
                        endif 
                        LOC%FT%faceNumV(idum8,k)=-RestSharedDDL(idum4)
                     endif
                  endif
               enddo
! ON REMPLIT LA TABLE D'EXPANSION
               if(Glb%FT%isP1)then 
                  idum1 = idum1 + offSetGlbDGGeoNode
               elseif(GLB%FT%isP2)then 
                  idum1 = idum1 + offSetGlbDGEdgeNode 
               endif 
               idum4 = RestSharedDDL(idum1) 
               if(idum4/=0)then
                  if(ExpSharedDDL(idum4)==0)then
                     ExpSharedDDL(idum4) = idum3
                     n = n + 1 
                  endif
               endif
            enddo
         endif 

      enddo

! VERIFICATION 
      if(n/=nbLocDGShareDDL)then 
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,  'BuildMeshDGVectSharedNode4')
         return        
      endif

! CONSTRUCTION DU VECTEUR DE COMMUNICATION DES DDLs ET NON DES NODES
      call IZEROS(MAXELVAR, offSetVarDG)
      nbGlbDGDDLShare = 0
      do n = 1, LOC%nbVar
        ID = getVarID(LOC%VarName(n),err) 
        if(LOC%Var(ID)%disc)then
          i = i + 1
          offSetVarDG(ID) = nbGlbDGDDLShare + 1 
          var = LOC%VarName(n)
          var = getVarInterpType(LOC%ED, Var, err)
          if(trim(var)=='P1LAGRDG')then
            nbGlbDGDDLShare = nbGlbDGDDLShare + nbGlbDGGeoShareNode
          elseif(trim(var)=='P2LAGRDG')then
            nbGlbDGDDLShare = nbGlbDGDDLShare + nbGlbDGGeoShareNode +
     &                        nbGlbDGEdgeShareNode
          elseif(trim(var)=='NEDELECI0DG')then
            nbGlbDGDDLShare = nbGlbDGDDLShare + nbGlbDGVectEdgeShareDDL
          endif
        endif
      enddo

! SAUVEGARDE DANS LA STRUCTURE MD 
      MD%NB_TOT_DDL_DG_SHARE = nbGlbDGDDLShare 
      MD%NB_DDL_P1_DG_SHARE = nbGlbDGGeoShareNode
      MD%NB_DDL_P2_DG_SHARE = nbGlbDGGeoShareNode + nbGlbDGEdgeShareNode
      MD%NB_DDL_N1_DG_SHARE = nbGlbDGVectEdgeShareDDL
      MD%SIZE_EXPAND_DG = nbTotGlbDGShareDDL
      MD%EXPAND_DG => ExpSharedDDL
      MD%OFF_SET_VAR_DG => offSetVarDG

! DEALLOCATION
      if(associated(RestSharedDDL)) deallocate(RestSharedDDL)
      nullify(RestSharedDDL)
      nullify(ExpSharedDDL)
      nullify(offSetVarDG)

      err = OK()
      return 
      end subroutine BuildMeshDGVectSharedNode
!======================================================================!
!                                                                      !
!======================================================================! 
      subroutine getMeshFluxTable
     &           (
     &            MD, var, e, nbElFace, nbPhi, indNodFace, isVect, err
     &           ) 
      implicit none 
! ARGUMENT(S)
      type(MeshData), intent(in)                    :: MD
      character(len=*), intent(in)                  :: var
      integer, intent(in)                           :: e
      integer, intent(in)                           :: nbElFace
      integer, intent(in)                           :: nbPhi
      integer, dimension(:,:), intent(inout)        :: indNodFace
      logical, intent(in)                           :: isVect 
      integer, intent(out)                          :: err

! VARIABLE(S)
      integer, dimension(128,128)               :: W       
      integer                                   :: ID
      integer                                   :: nbPhiMax
      integer                                   :: nbPsiMax
      integer                                   :: i
      integer                                   :: j
      integer                                   :: idum 

! VERIFICATION
      if(.not. MD%LOC%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'getMeshFluxTable')
         return
      endif

! ACQUISITION DE L'ID
! ATTENTION : JE PREND POUR ACQUIS QUE TOUS LES T_ij ONT LES MEMES 
!             INTERPOLANTS.
      ID = getVarID(var,err)

! ATTENTION : CALCUL DU SAUT DANS LA TABLE DES FLUX. ON GERE SEULEMENT 
!             P1 ET P2. POUR LES VECTORIAUX, SEULEMENT NEDELEC.

      if(isVect)then 
         nbPsiMax = 6 

         do i = 1, nbElFace
               call IZEROS(nbPhi,W(1:nbPhi,i))

   !     PASSAGE DES NOEUDS ASSOCIES AUX FACES LOCALEMENT
               W(1:nbPhi,i) = MD%LOC%FT%faceNumV
     &                    (nbPsiMax*(e-1)+1:(nbPsiMax*(e-1)+nbPhi),i)  

!     PASSAGE DES NOEUDS ASSOCIES DANS SOL OU L'INDICE DANS LE VECTEUR 
!     DDL 
            do j = 1, nbPhi
               if(W(j,i)<0)then 
                  idum = abs(W(j,i)) + MD%OFF_SET_VAR_DG(ID) - 1 
                  indNodFace(j,i) = -idum
               else
                  indNodFace(j,i) = MD%LOC%Var(ID)%numbr(W(j,i))
               endif
            enddo
         enddo

      else 

         nbPhiMax = 4
         if(MD%LOC%FT%isP2) nbPhiMax = 10 

         do i = 1, nbElFace
            call IZEROS(nbPhi,W(1:nbPhi,i))

!     PASSAGE DES NOEUDS ASSOCIES AUX FACES LOCALEMENT
            W(1:nbPhi,i) = MD%LOC%FT%faceNumP
     &                    (nbPhiMax*(e-1)+1:(nbPhiMax*(e-1)+nbPhi),i) 

!     PASSAGE DES NOEUDS ASSOCIES DANS SOL OU L'INDICE DANS LE VECTEUR 
!     DDL 
            do j = 1, nbPhi
               if(W(j,i)<0)then 
                  idum = abs(W(j,i)) + MD%OFF_SET_VAR_DG(ID) - 1 
                  indNodFace(j,i) = -idum
               else
                  indNodFace(j,i) = MD%LOC%Var(ID)%numbr(W(j,i))
               endif
            enddo
         enddo
      endif 

      err = OK()
      return
      end subroutine getMeshFluxTable
!======================================================================!
!                                                                      !
!======================================================================!      
      subroutine DG_FILL_COMM_DDL
     &           (
     &            MD, DSEND_BUF, DRECV_BUF, ShareDDL, SOL, err
     &           )
! ARGUMENTS 
      type(MeshData), pointer                          :: MD 
      double precision, dimension(:), intent(inout)    :: DSEND_BUF
      double precision, dimension(:), intent(inout)    :: DRECV_BUF 
      double precision, dimension(:), intent(inout)    :: ShareDDL
      double precision, dimension(:), intent(in)       :: SOL
      integer, intent(inout)                           :: err 

! VARIABLES 
      integer                                      :: i
      integer                                      :: j  
      integer                                      :: n 
      integer                                      :: idum 
      integer                                      :: idum1 
      integer                                      :: ID 
      integer, dimension(:), pointer               :: varNumbr => NULL()
      character(len=16)                            :: var 
      integer                                      :: LINDEX

! INITIALISATION 
      call DZEROS(MD%NB_TOT_DDL_DG_SHARE, DSEND_BUF)
      LINDEX = max(MD%NB_DDL_P1_DG_SHARE,MD%NB_DDL_P2_DG_SHARE)
! ON REMPLIT LE BUFFER
      do n = 1, MD%LOC%nbVar 
        var = MD%LOC%VarName(n)
        ID  = getVarID(var,err)
        if(MD%LOC%Var(ID)%disc)then 
          call getMeshVarNumbr(MD, var, varNumbr, err)
          var = getVarInterpType(MD%LOC%ED, var, err)
          if(var=='P1LAGRDG')then 
            do i = 1, MD%NB_DDL_P1_DG_SHARE
              idum = MD%EXPAND_DG(i)
              if(idum/=0)then
                idum = varNumbr(idum)
                idum1 = i + MD%OFF_SET_VAR_DG(ID) - 1
                DSEND_BUF(idum1) = SOL(idum)
              endif
            enddo
          elseif(var=='P2LAGRDG')then
            do i = 1, MD%NB_DDL_P2_DG_SHARE
              idum = MD%EXPAND_DG(i)
              if(idum/=0)then
                idum = varNumbr(idum)
                idum1 = i + MD%OFF_SET_VAR_DG(ID) - 1
                DSEND_BUF(idum1) = SOL(idum)
              endif
            enddo
          endif
          if(var=='NEDELECI0DG')then
            do i = LINDEX+1, LINDEX + MD%NB_DDL_N1_DG_SHARE ! PAS SUR A REVOIR ON EST RENDU ICI
              idum = MD%EXPAND_DG(i)
              if(idum/=0)then
                idum = varNumbr(idum)
                idum1 = i + MD%OFF_SET_VAR_DG(ID) - 1
                DSEND_BUF(idum1) = SOL(idum)
              endif
            enddo
          endif

        endif
      enddo 

! COMMUNICATION 
      call MPI_ALLREDUCE
     &   (
     &   DSEND_BUF, DRECV_BUF, MD%NB_TOT_DDL_DG_SHARE, MPI_DOUBLE,  
     &   MPI_SUM, MPI_COMM_WORLD, err
     &   )

! ON COPIE DANS ShareDDL
      do i = 1, MD%NB_TOT_DDL_DG_SHARE
        ShareDDL(i) = DRECV_BUF(i)
      enddo 

! SI LE BUFFER DEVIENT TROP GRAND, ON PEUT INSERER LE MPI_ALLREDUCE
! DANS LA BOUCLE EN CHANGEANT MD%NB_TOT_DDL_DG_SHARE PAR 
! MD%NB_DDL_P*_DG_SHARE. EN S'ASSURANT D'INSERER LES VALEURS A LA 
! BONNE PLACE DANS LE VECTEUR. 

! NULLIFY 
      nullify(varNumbr)

      err=OK()
      end subroutine DG_FILL_COMM_DDL
!======================================================================!
!                                                                      !
!======================================================================!   
      integer function getMeshNbDdlDGShare(MD, err)
      implicit none 
! ARGUMENTS
      type(MeshData), intent(in)                   :: MD
      integer, intent(out)                         :: err
      
! VERIFICATION
      if(.not. MD%INITIALIZED)then
         getMeshNbDdlDGShare = 0

         err = FAILURE()
         call WriteErrMessage(err,'getMeshNbDdlDGShare')
         return
      endif

! PASSAGE DE L'INFO      
      getMeshNbDdlDGShare = MD%NB_TOT_DDL_DG_SHARE
      
      err = OK()
      return 
      end function getMeshNbDdlDGShare
!======================================================================!
!                                                                      !
!======================================================================!
!     AJOUTER TOUTE FONCTION OU ROUTINE APPELEE DE L'EXTERIEUR
!     BREF, CA DOIT COMPILER SI ON REMPLACE MESH.F90 PAR MPIMESH.F90
!     I.E. USE MeshMod AU LIEU DE USE MESHMOD PARTOUT DANS LE CODE.
!     L'ETAPE 1 EST DE S'INTERFACER ET DE S'ASSURER QUE MPIMESH.F90
!     COMPILE ET FAIT CE QU'IL FAUT. ENSUITE ON SE BRACHERA ET MAGIE...
!     
!     *** DE PREFERENCE, IL FAUDRAIT RESPECTER L'ORDRE DES FONCTIONS ET 
!     *** ROUTINES DE VIRTMESH, COMME CA ON SAURA OU ON EST RENDU. SE
!     *** FAISANT, IL FAUDRAIT AUSSI ENLEVER TOUTE FONCTION OU ROUTINE 
!     *** INUTILISEE.
!     
!     LIGNE DE COMMANDE POUR LA COMPILATION MANUELLE :
!     ../../dep/mpi/bin/mpif90 -c -m64 -ffixed-form MPIMesh.f90 -I ../../global/include/ -I ../../linalg/include/ -I ../../graph/include/ -I ../../pblms/include/ -I ../../dep/mpi/include/

! 
!======================================================================!
!                                                                      !
!======================================================================!
      end module MeshMod
 