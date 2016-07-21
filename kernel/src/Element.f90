      module ElementMod
      use IOStreamMod
      use ErrorMod
      use ConstantMod
      use BlasAddonsMod
      implicit none
!======================================================================!
! LES INTERFACES (POLYMORPHISME)                                       !
!======================================================================!
      interface EdgeVectSign
         module procedure EdgeVectSign1, EdgeVectSign2, EdgeVectSign3
      end interface EdgeVectSign        

      interface FaceVectSign
         module procedure FaceVectSign1, FaceVectSign2
      end interface FaceVectSign       
      
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!
! CONSTANTE CONTENANT LE NOMBRE MAXIMAL DE DEGRE DE LIBERTE LOCAL.
      integer, parameter                        :: MAXNBELDOF     = 256
      integer, parameter                        :: MAXVARDOF      = 45
      integer, parameter                        :: MAXELVAR       = 32

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private :: ElVar
      character(len=8)                          :: name        = ''
      integer                                   :: DOF         = 0
      integer                                   :: NBELDOF     = 0
      integer, dimension(:), pointer            :: ELDOFIND    => NULL()
      character(len=16)                         :: InterpType  = ''      
      integer                                   :: ElNbNode    = 0
      integer                                   :: nbVertNode  = 0 
      integer                                   :: nbEdgeNode  = 0 
      integer                                   :: nbFaceNode  = 0
      integer                                   :: nbIntNode   = 0
      integer                                   :: ElNbVect    = 0
      integer                                   :: nbVertVect  = 0
      integer                                   :: nbEdgeVect  = 0 
      integer                                   :: nbFaceVect  = 0 
      integer                                   :: nbIntVect   = 0
      integer                                   :: ElNbDNode   = 0
      integer                                   :: nbVertDNode = 0
      integer                                   :: nbEdgeDNode = 0
      integer                                   :: nbFaceDNode = 0
      integer                                   :: nbIntDNode  = 0
      integer                                   :: ElNbDVect   = 0 ! debug
      integer                                   :: nbVertDVect = 0
      integer                                   :: nbEdgeDVect = 0 
      integer                                   :: nbFaceDVect = 0 
      integer                                   :: nbIntDVect  = 0
      logical                                   :: discPress   = .false.
      logical                                   :: vect        = .false.
      logical                                   :: disc        = .false.
      logical                                   :: EdgeVect    = .false.
      logical                                   :: FaceVect    = .false. 
      end type ElVar           
!======================================================================!
!                                                                      !
!======================================================================!
      type :: ElementData
      private
! LE TYPE D'ELEMENT
!       character(len=16)                         :: elType       = ''

! LES VARIABLES
      type(ElVar), dimension(:), pointer        :: Var          =>NULL()    

! ORDRE : (NOEUDS GEOMETRIQUES, NOEUDS SUR LES ARRETES,
!          NOEUDS SUR LES FACES, NOEUDS INTERIEURS)
! LE TOUT SUIVANT L'ORDRE DE NUMEROTATION

! GRAPHE DE L'ELEMENT DE REFERENCE 
      integer                                   :: nbVert       = 0
      integer                                   :: nbEdge       = 0
      integer, dimension(:,:), pointer          :: elEdgeGraph  =>NULL()

! GRAPHE DES FACES DE L'ELEMENT DE REFERENCE 
      integer                                   :: nbFaceVert   = 0 
      integer                                   :: nbFace       = 0
      integer, dimension(:,:), pointer          :: elFaceGraph  =>NULL()
      double precision, dimension(:,:), pointer :: elFaceNornal =>NULL()
      
! NOTE : LES NOEUDS SUR LES ARETE ET SUR LES FACES NE DOIVENT PAS
!        COMPTER CEUX A LEURS SOMMETS.

! LE NOMBRE DE NOEUDS CONTINUS
      integer                                   :: nbVertNode   = 0      
      integer                                   :: nbEdgeNode   = 0
      integer                                   :: nbFaceNode   = 0
      integer                                   :: nbIntNode    = 0
      
! LES "NOEUDS" VECTORIELS
      integer                                   :: nbVertVect   = 0
      integer                                   :: nbEdgeVect   = 0
      integer                                   :: nbFaceVect   = 0  
      integer                                   :: nbIntVect    = 0
       
! LES NOEUDS DISCONTINUS      
      integer                                   :: nbVertDNode  = 0
      integer                                   :: nbEdgeDNode  = 0
      integer                                   :: nbFaceDNode  = 0
      integer                                   :: nbIntDNode   = 0
      
! LES "NOEUDS" VECTORIELS DISCONTINUS 
      integer                                   :: nbVertDVect  = 0 
      integer                                   :: nbEdgeDVect  = 0
      integer                                   :: nbFaceDVect  = 0  
      integer                                   :: nbIntDVect   = 0

! LE NOMBRE DE NOEUDS ET DE VECTEURS TOTAL
      integer                                   :: elNbNode     = 0
      integer                                   :: elNbVect     = 0
      integer                                   :: elNbDNode    = 0
      integer                                   :: elNbDVect    = 0
      
! LE NOMBRE DE DDLS SUR L'ELEMENT
      integer                                   :: NBELDOF      = 0

! LES COORDONNEES DES NOEUDS SUR L'EMEMENT DE REFERENCE
      double precision, dimension(:,:), pointer :: elCoord      =>NULL()

! GESTION D'INSTANCIATION
      logical                                   :: INITIALIZED  =.false.

      end type ElementData


!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!
      private                                   :: TETRAGraph

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!


!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVarID(var, err)
      implicit none 
! ARGUMENTS
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! CORPS DE LA FUNCTION
! ATTENTION : IL NE FAUT METTRE AUCUNE VARIABLE AVANT U1 I.E. IL FAUT 
! LAISSER U1, U2 ET U3 AUX ID 1, 2 ET 3. SINON, NAVIER-STOKES ET 
! LE MHD VONT FAIRE BOUM!!!
      select case (trim(var))
      case('U1')
         getVarID = 1
         
      case('U2')
         getVarID = 2
         
      case('U3')
         getVarID = 3 
         
      case('T')
         getVarID = 4
         
      case('F1')
         getVarID = 5
         
      case('F2')
         getVarID = 6
         
      case('P')
         getVarID = 7   
                  
      case('H')
         getVarID = 8
         
      case('E')
         getVarID = 9
         
      case('L')
         getVarID = 10

      case('T11')
         getVarID = 11

      case('T12') 
         getVarID = 12

      case('T13')
         getVarID = 13

      case('T22')
         getVarID = 14

      case('T23')
         getVarID = 15

      case('T33')
         getVarID = 16       

      case('U')
         getVarID = 17     

      case('S11')
         getVarID = 18

      case('S12') 
         getVarID = 19

      case('S13')
         getVarID = 20

      case('S22')
         getVarID = 21

      case('S23')
         getVarID = 22

      case('S33')
         getVarID = 23   

      case('H1')
         getVarID = 24

      case('H2')
         getVarID = 25

      case('H3')
         getVarID = 26 

      case('E1')
         getVarID = 27

      case('E2')
         getVarID = 28 

      case('E3')
         getVarID = 29 
         
      case default
         getVarID = -1
         
         err = DOMAIN_ERR()
         call WriteErrMessage(err,'getVarID')
         return 
      end select
      
      err = OK()
      return
      end function getVarID
!======================================================================!
!                                                                      !
!======================================================================!  
      subroutine InitVar(ED,err)
      implicit none 
      type(ElementData)                         :: ED
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i
      
! ALLOCATION
      allocate(ED%Var(MAXELVAR), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'InitVar')
         return
      endif 
      
! INITIALISATION
      do i = 1, MAXELVAR
         ED%Var(i)%name        = 'DUMMY'
         ED%Var(i)%DOF         = 0
         ED%Var(i)%NBELDOF     = 0
         ED%Var(i)%InterpType  = 'P1LAGR'
         ED%Var(i)%ElNbNode    = 0
         ED%Var(i)%nbVertNode  = 0
         ED%Var(i)%nbEdgeNode  = 0
         ED%Var(i)%nbFaceNode  = 0
         ED%Var(i)%nbIntNode   = 0
         ED%Var(i)%elNbVect    = 0
         ED%Var(i)%nbVertVect  = 0
         ED%Var(i)%nbEdgeVect  = 0
         ED%Var(i)%nbFaceVect  = 0 
         ED%Var(i)%nbIntVect   = 0
         ED%Var(i)%elNbDNode   = 0
         ED%Var(i)%nbVertDNode = 0
         ED%Var(i)%nbEdgeDNode = 0
         ED%Var(i)%nbFaceDNode = 0
         ED%Var(i)%nbIntDNode  = 0
         ED%Var(i)%elNbDVect   = 0
         ED%Var(i)%nbVertDVect = 0
         ED%Var(i)%nbEdgeDVect = 0
         ED%Var(i)%nbFaceDVect = 0 
         ED%Var(i)%nbIntDVect  = 0
         ED%Var(i)%discPress   = .false.
         ED%Var(i)%vect        = .false.
         ED%Var(i)%disc        = .false.
         ED%Var(i)%EdgeVect    = .false. 
         ED%Var(i)%FaceVect    = .false.

         nullify(ED%Var(i)%ELDOFIND)
      enddo 
                 
      return
      end subroutine InitVar
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine SetVar
     &  (
     &  ED, name, DOF, NBELDOF, ELDOFIND, InterpType, ElNbNode, 
     &  nbVertNode, nbEdgeNode, nbFaceNode, nbIntNode, elNbVect, 
     &  nbVertVect, nbEdgeVect, nbFaceVect, nbIntVect, elNbDNode, 
     &  nbVertDNode, nbEdgeDNode, nbFaceDNode, nbIntDNode, elNbDVect, 
     &  nbVertDVect, nbEdgeDVect, nbFaceDVect, nbIntDVect, err
     &  )
      implicit none 
      type(ElementData)                         :: ED
      character(len=*), intent(in)              :: name
      integer, intent(in)                       :: DOF 
      integer, intent(in)                       :: NBELDOF
      integer, dimension(:), intent(in)         :: ELDOFIND
      character(len=*), intent(in)              :: InterpType
      integer, intent(in)                       :: ElNbNode    
      integer, intent(in)                       :: nbVertNode
      integer, intent(in)                       :: nbEdgeNode 
      integer, intent(in)                       :: nbFaceNode
      integer, intent(in)                       :: nbIntNode
      integer, intent(in)                       :: elNbVect
      integer, intent(in)                       :: nbVertVect
      integer, intent(in)                       :: nbEdgeVect
      integer, intent(in)                       :: nbFaceVect
      integer, intent(in)                       :: nbIntVect
      integer, intent(in)                       :: elNbDNode
      integer, intent(in)                       :: nbVertDNode
      integer, intent(in)                       :: nbEdgeDNode
      integer, intent(in)                       :: nbFaceDNode
      integer, intent(in)                       :: nbIntDNode
      integer, intent(in)                       :: elNbDVect
      integer, intent(in)                       :: nbVertDVect
      integer, intent(in)                       :: nbEdgeDVect
      integer, intent(in)                       :: nbFaceDVect
      integer, intent(in)                       :: nbIntDVect
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i
      
! ALLOCATION ET INITIALISATION
      i = getVarID(name,err)
      nullify(ED%Var(i)%ELDOFIND)
      if(ElNbNode + ElNbVect + ElNbDNode + elNbDVect> 0)then 
         allocate
     & (ED%Var(i)%ELDOFIND(ElNbNode+elNbVect+elNbDNode+elNbDVect),
     &            stat=err)
         if(err /= 0)then 
            err = MEMORY_ERR()
            call WriteErrMessage(err,'SetVar')
            return
         endif 
      endif 
      ED%Var(i)%ELDOFIND = ELDOFIND
   
      ED%Var(i)%name       = trim(name)
      ED%Var(i)%DOF        = DOF
      ED%Var(i)%NBELDOF    = NBELDOF
      ED%Var(i)%InterpType = trim(InterpType)
      ED%Var(i)%ElNbNode   = ElNbNode
      ED%Var(i)%nbVertNode = nbVertNode
      ED%Var(i)%nbEdgeNode = nbEdgeNode
      ED%Var(i)%nbFaceNode = nbFaceNode
      ED%Var(i)%nbIntNode  = nbIntNode      
      ED%Var(i)%ElNbVect   = elNbVect
      ED%Var(i)%nbVertVect = nbVertVect
      ED%Var(i)%nbEdgeVect = nbEdgeVect
      ED%Var(i)%nbFaceVect = nbFaceVect
      ED%Var(i)%nbIntVect  = nbIntVect
      ED%Var(i)%ElNbDNode  = elNbDNode
      ED%Var(i)%nbVertDNode= nbVertDNode
      ED%Var(i)%nbEdgeDNode= nbEdgeDNode
      ED%Var(i)%nbFaceDNode= nbFaceDNode
      ED%Var(i)%nbIntDNode = nbIntDNode
      ED%Var(i)%ElNbDVect  = elNbDVect
      ED%Var(i)%nbVertDVect= nbVertDVect
      ED%Var(i)%nbEdgeDVect= nbEdgeDVect
      ED%Var(i)%nbFaceDVect= nbFaceDVect
      ED%Var(i)%nbIntDVect = nbIntDVect
      ED%Var(i)%discPress  = trim(InterpType) == 'P0DISC'
     &                  .or. trim(InterpType) == 'P1DISC'
      ED%Var(i)%vect       = trim(InterpType) == 'NEDELECI0'
     &                  .or. trim(InterpType) == 'RAVTHOM1'
     &                  .or. trim(InterpType) == 'NEDELECI0DG'
      ED%Var(i)%disc       = trim(InterpType) == 'P1LAGRDG'
     &                  .or. trim(InterpType) == 'P2LAGRDG'
     &                  .or. trim(InterpType) == 'NEDELECI0DG'
      ED%Var(i)%EdgeVect   = trim(InterpType) == 'NEDELECI0'
     &                  .or. trim(InterpType) == 'NEDELECI0DG'
      ED%Var(i)%FaceVect   = trim(InterpType) == 'RAVTHOM1'
     
      err = OK()
      return
      end subroutine SetVar
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ResetVar(ED, err)
      implicit none 
!  ARGUMENTS
      type(ElementData), intent(inout)          :: ED
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i 
      
! DESALLOCATION ET REINITIALISATION
      do i = 1, MAXELVAR
         if(associated(ED%Var(i)%ELDOFIND))
     &   deallocate(ED%Var(i)%ELDOFIND)
         nullify(ED%Var(i)%ELDOFIND)
                  
         ED%Var(i)%name       = 'DUMMY'
         ED%Var(i)%DOF        = 0
         ED%Var(i)%NBELDOF    = 0
         ED%Var(i)%InterpType = 'P1LAGR'
         ED%Var(i)%ElNbNode   = 0
         ED%Var(i)%nbVertNode = 0
         ED%Var(i)%nbEdgeNode = 0
         ED%Var(i)%nbFaceNode = 0
         ED%Var(i)%nbIntNode  = 0
         ED%Var(i)%elNbVect   = 0
         ED%Var(i)%nbVertVect = 0
         ED%Var(i)%nbEdgeVect = 0
         ED%Var(i)%nbFaceVect = 0
         ED%Var(i)%nbIntVect  = 0
         ED%Var(i)%ElNbDNode  = 0
         ED%Var(i)%nbVertDNode= 0
         ED%Var(i)%nbEdgeDNode= 0
         ED%Var(i)%nbFaceDNode= 0
         ED%Var(i)%nbIntDNode = 0
         ED%Var(i)%elNbDVect  = 0
         ED%Var(i)%nbVertDVect= 0
         ED%Var(i)%nbEdgeDVect= 0
         ED%Var(i)%nbFaceDVect= 0
         ED%Var(i)%nbIntDVect = 0
         ED%Var(i)%discPress  = .false.
         ED%Var(i)%vect       = .false.
         ED%Var(i)%disc       = .false.
         ED%Var(i)%EdgeVect   = .false. 
         ED%Var(i)%FaceVect   = .false. 
      enddo 
      
! DESALLOCATION
      deallocate(ED%Var)
      nullify(ED%Var)
            
      err = OK()
      return
      end subroutine ResetVar   
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine GetActiveVar(ED,VarList,nbVar,err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)             :: ED
      character(len=4), dimension(MAXELVAR), intent(out)  :: varList
      integer, intent(out)                         :: nbVar
      integer, intent(out)                         :: err
      
! VARIABLE
      integer                                      :: i
      
! VERIFICATION
      if(.not. ED%INITIALIZED) then
         nbVar = 0
         err = FAILURE()
         call WriteErrMessage(err,'GetActiveVar')
         return
      endif

! CORPS DE LA FONCTION
      nbVar = 0
      do i = 1, MAXELVAR
         if(ED%Var(i)%DOF > 0)then 
            nbVar =  nbVar + 1
            varList(nbVar) = trim(ED%Var(i)%name)
         endif
      enddo 
      
      err = OK()
      return
      end subroutine GetActiveVar
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ElementInitialize
     &  (
     &  ED, Stokes, UPElType, viscoelastic, VEDG, VEElType, isConfLog, 
     &  Heat, TElType, Transport, TRDG, nbFluid, FElType, Maxwell, 
     &  HElType, Mixed, EMDG, EMDGElType, Darcy, PMElType, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: Stokes
      character(len=*), intent(in)              :: UPElType
      logical, intent(in)                       :: viscoelastic
      logical, intent(in)                       :: VEDG 
      character(len=*), intent(in)              :: VEElType
      logical, intent(in)                       :: isConfLog
      logical, intent(in)                       :: Heat
      character(len=*), intent(in)              :: TElType
      logical, intent(in)                       :: Transport
      logical, intent(in)                       :: TRDG
      integer, intent(in)                       :: nbFluid
      character(len=*), intent(in)              :: FElType
      logical, intent(in)                       :: Maxwell
      character(len=*), intent(in)              :: HElType
      logical, intent(in)                       :: Mixed
      logical, intent(in)                       :: EMDG 
      character(len=*), intent(in)              :: EMDGElType
      logical, intent(in)                       :: Darcy 
      character(len=*), intent(in)              :: PMElType
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer                                   :: Order
      integer, dimension(MAXVARDOF)             :: ELDOFIND

! VERIFICATION
      if(ED%INITIALIZED)then
         err = FAILURE()
         call WriteErrMessage(err,'ElementInitialize')
         return
      endif
      
! MISE A ZEROS DES VARIAVLES
      call InitVar(ED,err)

! INITIALISATION 
      ED%ElNbNode    = 0
      ED%ElNbVect    = 0
      ED%ElNbDNode   = 0
      ED%ElNbDVect   = 0
      
      ED%nbVertNode  = 0
      ED%nbEdgeNode  = 0
      ED%nbFaceNode  = 0
      ED%nbIntNode   = 0
            
      ED%nbVertVect  = 0
      ED%nbEdgeVect  = 0
      ED%nbFaceVect  = 0
      ED%nbIntVect   = 0
      
      ED%nbVertDNode = 0
      ED%nbEdgeDNode = 0
      ED%nbFaceDNode = 0
      ED%nbIntDNode  = 0
            
      ED%nbVertDVect = 0
      ED%nbEdgeDVect = 0
      ED%nbFaceDVect = 0
      ED%nbIntDVect  = 0

! CONSTRUCTION DE L'ELEMENT
      if(Stokes)then 
         select case(trim(UPElType))
         case('P2+P1')
            call CrouzeixRaviart
     &      (
     &      ED, viscoelastic, VEDG, VEElType, isConfLog, Heat,  
     &      TElType, Transport, TRDG, nbFluid, FElType, Maxwell, 
     &      Mixed, HElType, EMDG, EMDGElType, err
     &      )
               
         case('P2P1')
            call TaylorHood
     &      (
     &      ED, viscoelastic, VEDG, VEElType, isConfLog, Heat, 
     &      TElType, Transport, TRDG, nbFluid, FElType, Maxwell, 
     &      Mixed, HElType, EMDG, EMDGElType, err
     &      )
                           
         case('P1+P0')
            call P1PlusP0
     &      (
     &      ED, viscoelastic, VEDG, isConfLog, Heat, Transport, 
     &      TRDG, nbFluid, Maxwell, Mixed, EMDG, EMDGElType, err
     &      )
               
         case('MINI')
            call Mini
     &      (
     &      ED, viscoelastic, VEDG, isConfLog, Heat, Transport, 
     &      TRDG, nbFluid, Maxwell, Mixed, EMDG, EMDGElType, err
     &      )
                        
         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'ElementInitialize')
            return
         end select
         
      elseif(Maxwell)then
        if(EMDG)then 
         select case(trim(EMDGElType))
         case('P1P1')
            call DGNodalMaxwell(ED, 'P1', 'P1', Heat, TElType, err)
               
         case('P2P1')
            call DGNodalMaxwell(ED, 'P2', 'P1', Heat, TElType, err)
                           
         case('P1P2')
            call DGNodalMaxwell(ED, 'P1', 'P2', Heat, TElType, err)
               
         case('P2P2')
            call DGNodalMaxwell(ED, 'P2', 'P2', Heat, TElType, err)

         case('N1N1')
            call NedelecDG(ED, Mixed, Heat, TElType, err)
                        
         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'ElementInitialize')
            return
         end select
        else 
         call Nedelec(ED, Mixed, Heat, err)
        endif 
        
      elseif(Heat)then
         call HeatLagrange(ED, TElType, err)

      elseif(Darcy)then 
         call RaviartThomas(ED, Transport, TRDG, nbFluid, Heat, err)
         
      elseif(Transport)then
         call TransportLagrange(ED, TRDG, nbFluid, FElType, err)
         
      else
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'ElementInitialize')
         return
      endif
         

      ED%INITIALIZED = .true.

      err = OK()
      return
      end subroutine ElementInitialize
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isElementInitialized(ED)
      implicit none 
! ARGUMENT
      type(ElementData), intent(in)             :: ED

      isElementInitialized = ED%INITIALIZED
      return
      end function isElementInitialized
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine ElementFinalize(ED, err)
      implicit none 
! ARGUMENT
      type(ElementData), intent(inout)          :: ED
      integer, intent(out)                      :: err 
! VERIFICATION
      if(.not. ED%INITIALIZED)then 
         err = OK()
         return
      endif 

! DESALLOCATION ET REINITIALISATION
      if(associated(ED%elCoord))then
         deallocate(ED%elCoord)
         nullify(ED%elCoord)
      endif

      if(associated(ED%elEdgeGraph))then
         deallocate(ED%elEdgeGraph)
         nullify(ED%elEdgeGraph)
      endif 

      if(associated(ED%elFaceGraph))then
         deallocate(ED%elFaceGraph)
         nullify(ED%elFaceGraph)
      endif 

      if(associated(ED%elFaceNornal))then
         deallocate(ED%elFaceNornal)
         nullify(ED%elFaceNornal)
      endif 
      
      call ResetVar(ED,err)

      ED%INITIALIZED = .false.

      err = OK()
      return
      end subroutine ElementFinalize
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TETRAGraph(ED, err)
      implicit none 
! ARGUMENT
      type(ElementData), intent(inout)          :: ED
      integer, intent(out)                      :: err

! ALLOCATION
      ED%nbVert     = 4
      ED%nbEdge     = 6
      ED%nbFace     = 4
      ED%nbFaceVert = 3

      allocate(ED%elFaceGraph(ED%nbFaceVert,ED%nbFace), stat=err)
      if(err==0) allocate(ED%elFaceNornal(3,ED%nbFace), stat=err)
      if(err==0) allocate(ED%elEdgeGraph(2,ED%nbEdge), stat=err)

      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'TETRAGraph')
         return
      endif

! LES ARRETE DANS L'ORDRE
      ED%elEdgeGraph(1,1) = 1
      ED%elEdgeGraph(2,1) = 2

      ED%elEdgeGraph(1,2) = 2
      ED%elEdgeGraph(2,2) = 3

      ED%elEdgeGraph(1,3) = 1
      ED%elEdgeGraph(2,3) = 3

      ED%elEdgeGraph(1,4) = 1
      ED%elEdgeGraph(2,4) = 4

      ED%elEdgeGraph(1,5) = 2
      ED%elEdgeGraph(2,5) = 4

      ED%elEdgeGraph(1,6) = 3
      ED%elEdgeGraph(2,6) = 4

! LES FACES DANS L'ORDRE
      ED%elFaceGraph(1,1) = 1
      ED%elFaceGraph(2,1) = 2
      ED%elFaceGraph(3,1) = 3

      ED%elFaceGraph(1,2) = 1
      ED%elFaceGraph(2,2) = 2
      ED%elFaceGraph(3,2) = 4

      ED%elFaceGraph(1,3) = 2
      ED%elFaceGraph(2,3) = 3
      ED%elFaceGraph(3,3) = 4

      ED%elFaceGraph(1,4) = 1
      ED%elFaceGraph(2,4) = 3
      ED%elFaceGraph(3,4) = 4

! LES NORMALES
      ED%elFaceNornal(:,1) = (/0.0d0,-1.0d0,0.0d0/)
      ED%elFaceNornal(:,2) = (/-1.0d0,0.0d0,0.0d0/)
      ED%elFaceNornal(:,3) = (/1.0d0,1.0d0,1.0d0/)
      ED%elFaceNornal(:,4) = (/0.0d0,0.0d0,-1.0d0/)

      ED%elFaceNornal(:,3) = ED%elFaceNornal(:,3)/sqrt(3.0d0)

      err = OK()
      return 
      end subroutine TETRAGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine CrouzeixRaviart
     &  (
     &  ED, viscoelastic, VEDG, VEElType, isConfLog, Heat, TElType, 
     &  Transport, TRDG, nbFluid, FElType, Maxwell, Mixed, HElType, 
     &  EMDG, EMDGElType, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: viscoelastic
      logical, intent(in)                       :: VEDG 
      character(len=*), intent(in)              :: VEElType
      logical, intent(in)                       :: isConfLog
      logical, intent(in)                       :: Heat
      character(len=*), intent(in)              :: TElType
      logical, intent(in)                       :: Transport
      logical, intent(in)                       :: TRDG
      integer, intent(in)                       :: nbFluid
      character(len=*), intent(in)              :: FElType
      logical, intent(in)                       :: Maxwell
      logical, intent(in)                       :: Mixed
      character(len=*), intent(in)              :: HElType
      logical, intent(in)                       :: EMDG
      character(len=*), intent(in)              :: EMDGElType
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(15)                    :: ELDOFIND
      integer                                   :: i
      logical                                   :: EMDGNod
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! INITIALISATION      
      ED%ElNbNode   = 18
      ED%nbVertNode = 1
      ED%nbEdgeNode = 1
      ED%nbFaceNode = 1
      ED%nbIntNode  = 4
      EMDGNod       = .false.
            
! CHAMPS DE VITESSE 
      ELDOFIND(1:15) = (/1,2,3,4,5,6,7,8,9,10,11,12,13,14,15/)
      call SetVar
     &   (
     &   ED, 'U1', 1, 15, ELDOFIND(1:15), 'P2PLUS', 15, 1, 1, 1, 1, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
      call SetVar
     &   (
     &   ED, 'U2', 1, 15, ELDOFIND(1:15), 'P2PLUS', 15, 1, 1, 1, 1, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
   
      call SetVar
     &   (
     &   ED, 'U3', 1, 15, ELDOFIND(1:15), 'P2PLUS', 15, 1, 1, 1, 1, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
! PRESSION     
      call SetVar
     &   (
     &   ED, 'P', 1, 4, (/15,16,17,18/), 'P1DISC', 4, 0, 0, 0, 4, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )  
     
! EQUATION DE LA CHALEUR
      if(Heat)then 
         select case(trim(TElType))
         case('P2')
            call SetVar
     &      (
     &      ED, 'T', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0,  0, 0, 0, 0, err
     &      ) 
     
         case('P1')
            call SetVar
     &      (
     &      ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      ) 
         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'CrouzeixRaviart')
            return
         end select
      endif
      
! EQUATION DE MAXWELL
      if(Maxwell .and. .not. EMDG)then
         ED%ElNbVect   = 6
         ED%nbVertVect = 0
         ED%nbEdgeVect = 1
         ED%nbFaceVect = 0
         ED%nbIntVect  = 0
         
         call SetVar
     &      (
     &      ED, 'H', 1, 6, (/19,20,21,22,23,24/), 'NEDELECI0', 0,   
     &      0, 0, 0, 0, 6, 0, 1, 0, 0, 0, 0, 0, 0, 0,  
     &      0, 0, 0, 0, 0, err
     &      ) 
     
! FORMULATION MIXTE
         if(mixed)then 
            call SetVar
     &      (
     &      ED, 'L', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      ) 
         endif             
      endif 
      
! EQUATION DE TRANSPORT
      if(Transport)then 
         select case(trim(FElType))
         case('P2')
            if(TRDG)then 
               ED%ElNbDNode   = 10
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = 1
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
            
               ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
               ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect
               call SetVar
     &         (
     &         ED, 'F1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &         0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &         0, 0, 0, 0, 0, err
     &         )
     
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &            0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &            0, 0, 0, 0, 0, err
     &            ) 
               endif
     
            else
               call SetVar
     &         (
     &         ED, 'F1', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &         10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &         0, 0, 0, 0, 0, err
     &         ) 
            
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &            10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &            0, 0, 0, 0, 0, err
     &            )
               endif    
            endif
            
         case('P1')
            if(TRDG)then 
               ED%ElNbDNode   = 4
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = 0
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
            
               ELDOFIND(1:4) = (/1,2,3,4/)
               ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
               call SetVar
     &         (
     &         ED, 'F1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &            0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 
     &            0, 0, 0, 0, 0, err
     &            )
               endif
               
            else
               call SetVar
     &         (
     &         ED, 'F1', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )  
     
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
               endif
            endif
         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'CrouzeixRaviart')
            return
         end select
      endif
              
! VISCO
      if(viscoelastic)then 
         select case(trim(VEElType))
         case('P2')
            if(VEDG)then
               ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
         
               ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
               ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect
         
               call SetVar
     &      (
     &      ED, 'T11', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T12', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T13', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T22', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T23', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T33', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )

               if(isConfLog)then
         
                  call SetVar
     &            (
     &      ED, 'S11', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S12', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S13', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S22', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S23', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S33', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )

               endif 

            else
            
               call SetVar
     &      (
     &      ED, 'T11', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T12', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T13', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T22', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T23', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T33', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 
            endif
     
         case('P1')
            if(VEDG)then
               ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
         
               ELDOFIND(1:4) = (/1,2,3,4/)
               ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
            
               call SetVar
     &      (
     &      ED, 'T11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

               if(isConfLog)then
            
                  call SetVar
     &            (
     &      ED, 'S11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )

               endif

            else

               call SetVar
     &      (
     &      ED, 'T11', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T12', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T13', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T22', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T23', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T33', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            endif

         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'CrouzeixRaviart')
            return
         end select

      endif     
      
! EQUATION DE MAXWELL
      if(Maxwell .and. EMDG)then 
        select case(trim(EMDGElType))
          case('P1P1')
            
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true.
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
            call SetVar
     &      (
     &      ED, 'E1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
               
          case('P2P1')

            ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true. 
         
            ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

            ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'E1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
             
                           
          case('P1P2')
            ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true. 
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
            ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
            ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'E1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )
               
          case('P2P2')
          
            ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true. 
         
            ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

            ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

          case('N1N1')

            ED%ElNbDVect   = 6
            ED%nbVertDVect = 0
            ED%nbEdgeDVect = 1
            ED%nbFaceDVect = 0
            ED%nbIntDVect  = 0
               
            ELDOFIND(1:6) = (/1,2,3,4,5,6/)
            ELDOFIND(1:6) = ELDOFIND(1:6) + ED%ElNbNode + ED%ElNbVect 
     &                + ED%ElNbDNode
            call SetVar
     &           (
     &            ED, 'H', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
     &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
     &            0, err
     &           )       
         
            call SetVar
     &           (
     &            ED, 'E', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
     &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
     &            0, err
     &           )  
                        
          case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'CrouzeixRaviart')
            return
          end select
      endif 
            
! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
           
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode + ED%ElNbDNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'CrouzeixRaviart')
         return
      endif 

! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DES NOEUDS SUR LES ARRETES
      do i = 1, ED%nbEdge
         ED%elCoord(:,4+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                       ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                      )/2.0d0
      enddo

! COORDONNEES DES NOEUDS SUR LES FACES
      do i = 1, ED%nbFace
         ED%elCoord(:,10+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elFaceGraph(1,i)) +
     &                       ED%elCoord(:,ED%elFaceGraph(2,i)) +
     &                       ED%elCoord(:,ED%elFaceGraph(3,i))
     &                      )/3.0d0
      enddo

! COORDONNEES DU NOEUD AU BARYCENTRE
      ED%elCoord(:,15:18) = 0.25d0

! COORDONNEES DES NOEUDS DISCONTINUES
      if(TRDG .or. VEDG .or. EMDGNod)then
         ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
         ELDOFIND(1:10) = ELDOFIND(1:10) + ED%ElNbNode
         
         ED%elCoord(1:3,ELDOFIND(1:ED%ElNbDNode)) =
     &   ED%elCoord(1:3,1:ED%ElNbDNode)
      endif
      
      err = OK()
      return 
      end subroutine CrouzeixRaviart
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TaylorHood
     &  (
     &  ED, viscoelastic, VEDG, VEElType, isConfLog, Heat, TElType,  
     &  Transport, TRDG, nbFluid, FElType, Maxwell, Mixed, HElType,  
     &  EMDG, EMDGElType, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: viscoelastic
      logical, intent(in)                       :: VEDG 
      character(len=*), intent(in)              :: VEElType
      logical, intent(in)                       :: isConfLog
      logical, intent(in)                       :: Heat
      character(len=*), intent(in)              :: TElType
      logical, intent(in)                       :: Transport
      logical, intent(in)                       :: TRDG
      integer, intent(in)                       :: nbFluid
      character(len=*), intent(in)              :: FElType
      logical, intent(in)                       :: Maxwell
      logical, intent(in)                       :: Mixed
      character(len=*), intent(in)              :: HElType
      logical, intent(in)                       :: EMDG 
      character(len=*), intent(in)              :: EMDGElType
      integer, intent(out)                      :: err  
      
! VARIABLES
      integer, dimension(10)                    :: ELDOFIND
      integer                                   :: i
      logical                                   :: EMDGNod
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! INITIALISATION      
      ED%ElNbNode   = 10
      ED%nbVertNode = 1
      ED%nbEdgeNode = 1
      ED%nbFaceNode = 0
      ED%nbIntNode  = 0
      EMDGNod       = .false. 
            
! CHAMPS DE VITESSE 
      ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
      call SetVar
     &   (
     &   ED, 'U1', 1, 10, ELDOFIND(1:10), 'P2LAGR', 10, 1, 1, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
      call SetVar
     &   (
     &   ED, 'U2', 1, 10, ELDOFIND(1:10), 'P2LAGR', 10, 1, 1, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
   
      call SetVar
     &   (
     &   ED, 'U3', 1, 10, ELDOFIND(1:10), 'P2LAGR', 10, 1, 1, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
! PRESSION     
      call SetVar
     &   (
     &   ED, 'P', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )  
     
! EQUATION DE LA CHALEUR
      if(Heat)then 
         select case(trim(TElType))
         case('P2')
            call SetVar
     &      (
     &      ED, 'T', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 
     
         case('P1')
            call SetVar
     &      (
     &      ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      ) 
         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'TaylorHood')
            return
         end select
      endif
      
! EQUATION DE MAXWELL
      if(Maxwell .and. .not. EMDG)then
         ED%ElNbVect   = 6
         ED%nbVertVect = 0
         ED%nbEdgeVect = 1
         ED%nbFaceVect = 0
         ED%nbIntVect  = 0
         
         call SetVar
     &      (
     &      ED, 'H', 1, 6, (/11,12,13,14,15,16/), 'NEDELECI0', 0,   
     &      0, 0, 0, 0, 6, 0, 1, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 
     
! FORMULATION MIXTE
         if(mixed)then 
            call SetVar
     &      (
     &      ED, 'L', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      ) 
         endif             
      endif 
      
! EQUATION DE TRANSPORT
      if(Transport)then 
         select case(trim(FElType))
         case('P2')
            if(TRDG)then 
               ED%ElNbDNode   = 10
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = 1
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
            
               ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
               ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect
               call SetVar
     &         (
     &         ED, 'F1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &         0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &         0, 0, 0, 0, 0, err
     &         )
     
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &            0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &            0, 0, 0, 0, 0, err
     &            ) 
               endif
     
            else
               call SetVar
     &         (
     &         ED, 'F1', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &         10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &         0, 0, 0, 0, 0, err
     &         ) 
            
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &            10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &            0, 0, 0, 0, 0, err
     &            )
               endif    
            endif
            
         case('P1')
            if(TRDG)then 
               ED%ElNbDNode   = 4
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = 0
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
            
               ELDOFIND(1:4) = (/1,2,3,4/)
               ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
               call SetVar
     &         (
     &         ED, 'F1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &            0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
               endif
               
            else
               call SetVar
     &         (
     &         ED, 'F1', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )  
     
               if(nbFluid == 3)then 
                  call SetVar
     &            (
     &            ED, 'F2', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
               endif
            endif
         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'ElementInitialize')
            return
         end select
      endif
              
! VISCO
      if(viscoelastic)then 
         select case(trim(VEElType))
         case('P2')
            if(VEDG)then
               ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
         
               ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
               ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect
         
               call SetVar
     &      (
     &      ED, 'T11', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T12', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T13', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T22', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T23', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
               call SetVar
     &      (
     &      ED, 'T33', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )

               if(isConfLog)then
         
                  call SetVar
     &            (
     &      ED, 'S11', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
                  call SetVar
     &            (
     &      ED, 'S12', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S13', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S22', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S23', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )
         
                  call SetVar
     &            (
     &      ED, 'S33', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 0, 0, 0, 0, 0, err
     &            )

               endif 

            else
            
               call SetVar
     &      (
     &      ED, 'T11', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T12', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T13', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T22', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T23', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 

               call SetVar
     &      (
     &      ED, 'T33', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 
            endif
     
         case('P1')
            if(VEDG)then
               ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
               ED%nbVertDNode = 1
               ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
               ED%nbFaceDNode = 0
               ED%nbIntDNode  = 0
         
               ELDOFIND(1:4) = (/1,2,3,4/)
               ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
            
               call SetVar
     &      (
     &      ED, 'T11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
               call SetVar
     &      (
     &      ED, 'T33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

               if(isConfLog)then
            
                  call SetVar
     &            (
     &      ED, 'S11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )
     
                  call SetVar
     &            (
     &      ED, 'S33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &            )

               endif

            else

               call SetVar
     &      (
     &      ED, 'T11', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T12', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T13', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T22', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T23', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

               call SetVar
     &      (
     &      ED, 'T33', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            endif

         case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'TaylorHood')
            return
         end select

      endif  
      
! EQUATION DE MAXWELL
      if(Maxwell .and. EMDG)then 
        select case(trim(EMDGElType))
          case('P1P1')
            
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true.
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
            call SetVar
     &      (
     &      ED, 'E1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
               
          case('P2P1')

            ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true.
         
            ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

            ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'E1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
             
                           
          case('P1P2')
            ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true.
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
         
            ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
            ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'E1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )
               
          case('P2P2')
          
            ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
            EMDGNod        = .true.
         
            ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)

            ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0,
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

          case('N1N1')

            ED%ElNbDVect   = 6
            ED%nbVertDVect = 0
            ED%nbEdgeDVect = 1
            ED%nbFaceDVect = 0
            ED%nbIntDVect  = 0
               
            ELDOFIND(1:6) = (/1,2,3,4,5,6/)
            ELDOFIND(1:6) = ELDOFIND(1:6) + ED%ElNbNode + ED%ElNbVect 
     &                + ED%ElNbDNode
            call SetVar
     &           (
     &            ED, 'H', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
     &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
     &            0, err
     &           )       
         
            call SetVar
     &           (
     &            ED, 'E', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
     &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
     &            0, err
     &           )  
                        
          case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'TaylorHood')
            return
          end select          
      endif  
      
! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo      
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode + ED%ElNbDNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'TaylorHood')
         return
      endif 

! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DES NOEUDS SUR LES ARRETES
      do i = 1, ED%nbEdge
         ED%elCoord(:,4+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                       ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                      )/2.0d0
      enddo

! COORDONNEES DES NOEUDS DISCONTINUES
      if(TRDG .or. VEDG .or. EMDGNod)then
         ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
         ELDOFIND(1:10) = ELDOFIND(1:10) + ED%ElNbNode 
         
         ED%elCoord(1:3,ELDOFIND(1:ED%ElNbDNode)) =
     &   ED%elCoord(1:3,1:ED%ElNbDNode)
      endif
      
      err = OK()
      return 
      end subroutine TaylorHood 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine P1PlusP0
     &  (
     &  ED, viscoelastic, VEDG, isConfLog, Heat, Transport, DG, nbFluid, 
     &  Maxwell, Mixed, EMDG, EMDGElType, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: viscoelastic
      logical, intent(in)                       :: VEDG 
      logical, intent(in)                       :: isConfLog
      logical, intent(in)                       :: Heat
      logical, intent(in)                       :: Transport
      logical, intent(in)                       :: DG
      integer, intent(in)                       :: nbFluid
      logical, intent(in)                       :: Maxwell
      logical, intent(in)                       :: Mixed
      logical, intent(in)                       :: EMDG 
      character(len=*), intent(in)              :: EMDGElType
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(6)                     :: ELDOFIND
      integer                                   :: i
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! INITIALISATION      
      ED%ElNbNode   = 9
      ED%nbVertNode = 1
      ED%nbEdgeNode = 0
      ED%nbFaceNode = 1
      ED%nbIntNode  = 1
            
! CHAMPS DE VITESSE 
        call SetVar
     &   (
     &   ED, 'U1', 1, 8, (/1,2,3,4,5,6,7,8/), 'P1PLUS', 8, 1, 0, 1, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
         call SetVar
     &   (
     &   ED, 'U2', 1, 8, (/1,2,3,4,5,6,7,8/), 'P1PLUS', 8, 1, 0, 1, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
      
         call SetVar
     &   (
     &   ED, 'U3', 1, 8, (/1,2,3,4,5,6,7,8/), 'P1PLUS', 8, 1, 0, 1, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
! PRESSION     
      call SetVar
     &   (
     &   ED, 'P', 1, 1, (/9/), 'P0DISC', 1, 0, 0, 0, 1, 0, 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
! EQUATION DE LA CHALEUR
      if(Heat)then 
         call SetVar
     &   (
     &   ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
      endif
      
! EQUATION DE MAXWELL
      if(Maxwell .and. .not. EMDG)then
         ED%ElNbVect   = 6
         ED%nbVertVect = 0
         ED%nbEdgeVect = 1
         ED%nbFaceVect = 0
         ED%nbIntVect  = 0
         
         call SetVar
     &      (
     &      ED, 'H', 1, 6, (/10,11,12,13,14,15/), 'NEDELECI0', 0,   
     &      0, 0, 0, 0, 6, 0, 1, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 
     
! FORMULATION MIXTE
         if(mixed)then 
            call SetVar
     &      (
     &      ED, 'L', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      ) 
         endif             
      endif 
      
! EQUATION DE TRANSPORT
      if(Transport)then 
         if(DG)then 
            ED%ElNbDNode   = 4
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = 0
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            endif
               
         else
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            endif
         endif
      endif     
              
! VISCO
      if(viscoelastic)then 
         if(VEDG)then
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
            
            call SetVar
     &      (
     &      ED, 'T11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            if(isConfLog)then
            
               call SetVar
     &         (
     &      ED, 'S11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )

            endif 

         else

            call SetVar
     &      (
     &      ED, 'T11', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T12', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T13', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T22', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T23', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T33', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

         endif

      endif   
      
! EQUATION DE MAXWELL
      if(Maxwell .and. EMDG)then 
        select case(trim(EMDGElType))
          case('P1P1')
            
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
            call SetVar
     &      (
     &      ED, 'E1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

!    ON NE PEUT PAS UTILISER N1 AVEC MINI, CAR LES TABLES DE FLUX 
!    SE BASENT SUR P2 ...
!           case('N1N1')

!             ED%ElNbDVect   = 6
!             ED%nbVertDVect = 0
!             ED%nbEdgeDVect = 1
!             ED%nbFaceDVect = 0
!             ED%nbIntDVect  = 0
               
!             ELDOFIND(1:6) = (/1,2,3,4,5,6/)
!             ELDOFIND(1:6) = ELDOFIND(1:6) + ED%ElNbNode + ED%ElNbVect 
!      &                + ED%ElNbDNode
!             call SetVar
!      &           (
!      &            ED, 'H', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
!      &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
!      &            0, err
!      &           )       
         
!             call SetVar
!      &           (
!      &            ED, 'E', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
!      &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
!      &            0, err
!      &           )  
                        
          case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'P1PlusP0')
            return
          end select          
      endif 
      
! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode + ED%ElNbDNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'P1PlusP0')
         return
      endif
      
! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DES NOEUDS SUR LES FACES
      do i = 1, ED%nbFace
         ED%elCoord(:,4+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elFaceGraph(1,i)) +
     &                       ED%elCoord(:,ED%elFaceGraph(2,i)) +
     &                       ED%elCoord(:,ED%elFaceGraph(3,i))
     &                      )/3.0d0
      enddo

! COORDONNEES DU NOEUD AU BARYCENTRE
      ED%elCoord(:,9) = 0.25d0

! COORDONNEES DES NOEUDS DISCONTINUES
      if(DG)then
         ELDOFIND(1:4) = (/1,2,3,4/)
         ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode 
         
         ED%elCoord(1:3,ELDOFIND(1:ED%ElNbDNode)) =
     &   ED%elCoord(1:3,1:ED%ElNbDNode)
      endif
      
      err = OK()
      return 
      end subroutine P1PlusP0       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Mini
     &  (
     &  ED, viscoelastic, VEDG, isConfLog, Heat, Transport, DG, nbFluid, 
     &  Maxwell, Mixed, EMDG, EMDGElType, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: viscoelastic
      logical, intent(in)                       :: VEDG
      logical, intent(in)                       :: isConfLog
      logical, intent(in)                       :: Heat
      logical, intent(in)                       :: Transport
      logical, intent(in)                       :: DG
      integer, intent(in)                       :: nbFluid
      logical, intent(in)                       :: Maxwell
      logical, intent(in)                       :: Mixed
      logical, intent(in)                       :: EMDG 
      character(len=*), intent(in)              :: EMDGElType
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(6)                     :: ELDOFIND
      integer                                   :: i
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! INITIALISATION      
      ED%ElNbNode   = 5
      ED%nbVertNode = 1
      ED%nbEdgeNode = 0
      ED%nbFaceNode = 0
      ED%nbIntNode  = 1
            
! CHAMPS DE VITESSE 
         call SetVar
     &   (
     &   ED, 'U1', 1, 5, (/1,2,3,4,5/), 'P1BULLE', 5, 1, 0, 0, 1, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
     
         call SetVar
     &   (
     &   ED, 'U2', 1, 5, (/1,2,3,4,5/), 'P1BULLE', 5, 1, 0, 0, 1, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
      
         call SetVar
     &   (
     &   ED, 'U3', 1, 5, (/1,2,3,4,5/), 'P1BULLE', 5, 1, 0, 0, 1, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
! PRESSION     
      call SetVar
     &   (
     &   ED, 'P', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   )
     
! EQUATION DE LA CHALEUR
      if(Heat)then 
         call SetVar
     &   (
     &   ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
      endif
      
! EQUATION DE MAXWELL
      if(Maxwell .and. .not. EMDG)then
         ED%ElNbVect   = 6
         ED%nbVertVect = 0
         ED%nbEdgeVect = 1
         ED%nbFaceVect = 0
         ED%nbIntVect  = 0
         
         call SetVar
     &      (
     &      ED, 'H', 1, 6, (/6,7,8,9,10,11/), 'NEDELECI0', 0, 0, 0, 0, 
     &      0, 6, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      ) 
     
! FORMULATION MIXTE
         if(mixed)then 
            call SetVar
     &      (
     &      ED, 'L', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      ) 
         endif             
      endif 
      
! EQUATION DE TRANSPORT
      if(Transport)then 
         if(DG)then 
            ED%ElNbDNode   = 4
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = 0
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            endif
               
         else
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            endif
         endif
      endif 
              
! VISCO
      if(viscoelastic)then 
         if(VEDG)then
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
        
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
            
            call SetVar
     &      (
     &      ED, 'T11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            call SetVar
     &      (
     &      ED, 'T33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            if(isConfLog)then 
            
               call SetVar
     &         (
     &      ED, 'S11', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S12', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S13', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S22', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S23', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
     
               call SetVar
     &         (
     &      ED, 'S33', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            
            endif 

         else

            call SetVar
     &      (
     &      ED, 'T11', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T12', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T13', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T22', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T23', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

            call SetVar
     &      (
     &      ED, 'T33', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  

         endif
      endif   
      
! EQUATION DE MAXWELL
      if(Maxwell .and. EMDG)then 
        select case(trim(EMDGElType))
          case('P1P1')
            
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
            call SetVar
     &      (
     &      ED, 'E1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

!    ON NE PEUT PAS UTILISER N1 AVEC MINI, CAR LES TABLES DE FLUX 
!    SE BASENT SUR P2 ...
!           case('N1N1')

!             ED%ElNbDVect   = 6
!             ED%nbVertDVect = 0
!             ED%nbEdgeDVect = 1
!             ED%nbFaceDVect = 0
!             ED%nbIntDVect  = 0
               
!             ELDOFIND(1:6) = (/1,2,3,4,5,6/)
!             ELDOFIND(1:6) = ELDOFIND(1:6) + ED%ElNbNode + ED%ElNbVect 
!      &                + ED%ElNbDNode
!             call SetVar
!      &           (
!      &            ED, 'H', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
!      &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
!      &            0, err
!      &           )       
         
!             call SetVar
!      &           (
!      &            ED, 'E', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 
!      &            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 
!      &            0, err
!      &           )  
                        
          case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'Mini')
            return
          end select          
      endif 
      
! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode + ED%ElNbDNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'Mini')
         return
      endif
      
! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DU NOEUD AU BARYCENTRE
      ED%elCoord(:,5) = 0.25d0

! COORDONNEES DES NOEUDS DISCONTINUES
      if(DG)then
         ELDOFIND(1:4) = (/1,2,3,4/)
         ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode 
         
         ED%elCoord(1:3,ELDOFIND(1:ED%ElNbDNode)) =
     &   ED%elCoord(1:3,1:ED%ElNbDNode)
      endif
      
      err = OK()
      return 
      end subroutine Mini      
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine Nedelec(ED, Mixed, Heat, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: Mixed
      logical, intent(in)                       :: Heat
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer                                   :: i
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! INITIALISATION      
      ED%ElNbNode   = 4
      ED%nbVertNode = 1
      ED%nbEdgeNode = 0
      ED%nbFaceNode = 0
      ED%nbIntNode  = 0
            
     
! EQUATION DE MAXWELL
      ED%ElNbVect   = 6
      ED%nbVertVect = 0
      ED%nbEdgeVect = 1
      ED%nbFaceVect = 0
      ED%nbIntVect  = 0
         
      call SetVar
     &   (
     &   ED, 'H', 1, 6, (/5,6,7,8,9,10/), 'NEDELECI0', 0, 0, 0, 0, 
     &   0, 6, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
     
! FORMULATION MIXTE
      if(mixed)then 
         call SetVar
     &   (
     &   ED, 'L', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
      endif             
      
! EQUATION DE LA CHALEUR
      if(Heat)then 
         call SetVar
     &   (
     &   ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
      endif
      
! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'Nedelec')
         return
      endif
      
! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0
      
      err = OK()
      return 
      end subroutine Nedelec       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RaviartThomas(ED, Transport, DG, nbFluid, Heat, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: Transport
      logical, intent(in)                       :: DG 
      integer, intent(in)                       :: nbFluid
      logical, intent(in)                       :: Heat
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer                                   :: i
      integer, dimension(4)                     :: ELDOFIND
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! INITIALISATION      
      ED%ElNbNode   = 5
      ED%nbVertNode = 1
      ED%nbEdgeNode = 0
      ED%nbFaceNode = 0
      ED%nbIntNode  = 1
            
     
! EQUATION DE DARCY
      ED%ElNbVect   = 4
      ED%nbVertVect = 0
      ED%nbEdgeVect = 0
      ED%nbFaceVect = 1
      ED%nbIntVect  = 0
         
      call SetVar
     &   (
     &   ED, 'U', 1, 4, (/6,7,8,9/), 'RAVTHOM1', 0, 0, 0, 0, 
     &   0, 4, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
         
     
! FORMULATION MIXTE
      call SetVar
     &   (
     &   ED, 'P', 1, 1, (/5/), 'P0DISC', 1, 0, 0, 0, 1,  
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
            
      
! EQUATION DE LA CHALEUR
      if(Heat)then 
         call SetVar
     &   (
     &   ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
      endif
      
      
! EQUATION DE TRANSPORT
      if(Transport)then 
         if(DG)then 
            ED%ElNbDNode   = 4
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = 0
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            endif
               
         else
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            endif
         endif
      endif 

! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode + ED%ElNbDNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'RaviartThomas')
         return
      endif
      
! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0
      
! COORDONNEES DU NOEUD AU BARYCENTRE
      ED%elCoord(:,5) = 0.25d0

! COORDONNEES DES NOEUDS DISCONTINUES
      if(DG)then
         ELDOFIND(1:4) = (/1,2,3,4/)
         ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode !+ ED%ElNbVect
         
         ED%elCoord(1:3,ELDOFIND(1:ED%ElNbDNode)) =
     &   ED%elCoord(1:3,1:ED%ElNbDNode)
      endif
      err = OK()
      return 
      end subroutine RaviartThomas       
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine HeatLagrange(ED, TElType, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      character(len=*), intent(in)              :: TElType
      integer, intent(out)                      :: err 
      
! VARIABLE
      integer                                   :: i
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! EQUATION DE LA CHALEUR
      select case(trim(TElType))
      case('P2')
         ED%ElNbNode   = 10
         ED%nbVertNode = 1
         ED%nbEdgeNode = 1
         ED%nbFaceNode = 0
         ED%nbIntNode  = 0
         
         call SetVar
     &   (
     &   ED, 'T', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &   10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, err
     &   ) 
          
      case('P1')
         ED%ElNbNode   = 4
         ED%nbVertNode = 1
         ED%nbEdgeNode = 0
         ED%nbFaceNode = 0
         ED%nbIntNode  = 0
      
         call SetVar
     &   (
     &   ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'HeatLagrange')
         return
      end select
      
! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'HeatLagrange')
         return
      endif

! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DES NOEUDS SUR LES ARRETES
      if(ED%ElNbNode > 4)then
         do i = 1, ED%nbEdge
            ED%elCoord(:,4+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                       ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                      )/2.0d0
         enddo
      endif
     
      err = OK()
      return 
      end subroutine HeatLagrange    
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine TransportLagrange(ED, DG, nbFluid, FElType, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: DG
      integer, intent(in)                       :: nbFluid
      character(len=*), intent(in)              :: FElType
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(10)                    :: ELDOFIND
      integer                                   :: i
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 

! INITIALISATION      
      ED%ElNbNode   = 4
      ED%nbVertNode = 1
      ED%nbEdgeNode = 0
      ED%nbFaceNode = 0
      ED%nbIntNode  = 0
                  
! EQUATION DE TRANSPORT
      select case(trim(FElType))
      case('P2')
         if(DG)then 
            ED%ElNbNode   = 10
            ED%nbVertNode = 1
            ED%nbEdgeNode = 1
            ED%nbFaceNode = 0
            ED%nbIntNode  = 0
            
            ED%ElNbDNode   = 10
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = 1
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
            ELDOFIND(1:10) = ELDOFIND(1:10) + ED%ElNbNode + ED%ElNbVect
            call SetVar
     &      (
     &      ED, 'F1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &         0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &         0, 0, 0, 0, 0, err
     &         ) 
            endif
     
         else
            ED%ElNbNode   = 10
            ED%nbVertNode = 1
            ED%nbEdgeNode = 1
            ED%nbFaceNode = 0
            ED%nbIntNode  = 0
            
            call SetVar
     &      (
     &      ED, 'F1', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &      10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      ) 
            
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &         10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 
     &         0, 0, 0, 0, 0, err
     &         )
            endif    
         endif
            
      case('P1')
         if(DG)then 
            ED%ElNbDNode   = 4
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = 0
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 
     &         0, 0, 0, 0, 0, err
     &         )
            endif
            
         else
         
            call SetVar
     &      (
     &      ED, 'F1', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )  
     
            if(nbFluid == 3)then 
               call SetVar
     &         (
     &         ED, 'F2', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0,  
     &         0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &         )
            endif
         endif
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'TransportLagrange')
         return
      end select
      

! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode + ED%ElNbDNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'TransportLagrange')
         return
      endif 
      
! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DES NOEUDS SUR LES ARRETES
      if(ED%ElNbNode > 4)then
         do i = 1, ED%nbEdge
            ED%elCoord(:,4+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                       ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                      )/2.0d0
         enddo
      endif

! COORDONNEES DES NOEUDS DISCONTINUES
      if(DG)then
         ELDOFIND(1:4) = (/1,2,3,4/)
         ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode
         
         ED%elCoord(1:3,ELDOFIND(1:4)) = ED%elCoord(1:3,1:4)
         
         if(ED%ElNbDNode > 4)then
            do i = 1, ED%nbEdge
               ED%elCoord(:,ELDOFIND(4)+i) = 
     &                           (
     &                           ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                           ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                           )/2.0d0
            enddo
         endif
      endif
      
      err = OK()
      return 
      end subroutine TransportLagrange        
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DGNodalMaxwell
     &           (
     &            ED, BElType, EElType, Heat, TElType, err
     &           )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      character(len=*), intent(in)              :: BElType
      character(len=*), intent(in)              :: EElType
      logical, intent(in)                       :: Heat
      character(len=*), intent(in)              :: TElType
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(10)                    :: ELDOFIND
      integer                                   :: i
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 

! INITIALISATION
      ED%ElNbNode   = 4
      ED%nbVertNode = 1
      ED%nbEdgeNode = 0
      ED%nbFaceNode = 0
      ED%nbIntNode  = 0

! EQUATION DE LA CHALEUR
      if(Heat)then 
        select case(trim(TElType))
          case('P2')
            ED%ElNbNode   = max(10, ED%ElNbNode)
            ED%nbVertNode = 1
            ED%nbEdgeNode = max(1, ED%nbEdgeNode)
            ED%nbFaceNode = 0
            ED%nbIntNode  = 0
               
            call SetVar
     &   (
     &   ED, 'T', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &   10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
     &   0, 0, 0, 0, 0, err
     &   ) 
          
          case('P1')
            
            call SetVar
     &   (
     &   ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
          case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'NedelecDG')
            return
        end select
      endif

! EQUATION DE MAXWELL
      select case(trim(BElType))
      case('P2')
         ED%ElNbNode   = max(10, ED%ElNbNode)
         ED%nbVertNode = 1
         ED%nbEdgeNode = 1
         ED%nbFaceNode = 0
         ED%nbIntNode  = 0


         ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
         ED%nbVertDNode = 1
         ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
         ED%nbFaceDNode = 0
         ED%nbIntDNode  = 0
         
         ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
         ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

         call SetVar
     &      (
     &      ED, 'H1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

         call SetVar
     &      (
     &      ED, 'H2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

         call SetVar
     &      (
     &      ED, 'H3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )
             
            
      case('P1')
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'H1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'H3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
   
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'DGNodalMaxwell')
         return
      end select

      select case(trim(EElType))
      case('P2')
         ED%ElNbNode   = max(10, ED%ElNbNode)
         ED%nbVertNode = 1
         ED%nbEdgeNode = max(1, ED%nbEdgeNode)
         ED%nbFaceNode = 0
         ED%nbIntNode  = 0


         ED%ElNbDNode   = MAX(10, ED%ElNbDNode)
         ED%nbVertDNode = 1
         ED%nbEdgeDNode = MAX(1, ED%nbEdgeDNode)
         ED%nbFaceDNode = 0
         ED%nbIntDNode  = 0
         
         ELDOFIND(1:10) = (/1,2,3,4,5,6,7,8,9,10/)
         ELDOFIND(1:10) = ELDOFIND(1:10)+ED%ElNbNode+ED%ElNbVect

         call SetVar
     &      (
     &      ED, 'E1', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

         call SetVar
     &      (
     &      ED, 'E2', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )

         call SetVar
     &      (
     &      ED, 'E3', 1, 10, ELDOFIND(1:10), 'P2LAGRDG', 0, 0, 
     &      0, 0, 0, 0, 0, 0, 0, 0, 10, 1, 1, 0, 0, 
     &      0, 0, 0, 0, 0, err
     &      )
             
            
      case('P1')
            ED%ElNbDNode   = MAX(4, ED%ElNbDNode)
            ED%nbVertDNode = 1
            ED%nbEdgeDNode = MAX(0, ED%nbEdgeDNode)
            ED%nbFaceDNode = 0
            ED%nbIntDNode  = 0
         
            ELDOFIND(1:4) = (/1,2,3,4/)
            ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode + ED%ElNbVect

            call SetVar
     &      (
     &      ED, 'E1', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E2', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )

            call SetVar
     &      (
     &      ED, 'E3', 1, 4, ELDOFIND(1:4), 'P1LAGRDG', 0, 0, 0,  
     &      0, 0, 0, 0, 0, 0, 0, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, err
     &      )
   
      case default
         err = INVALID_ARG_ERR()
         call WriteErrMessage(err,'DGNodalMaxwell')
         return
      end select
      

! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode + ED%ElNbDNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'DGNodalMaxwell')
         return
      endif 
      
! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DES NOEUDS SUR LES ARRETES
      if(ED%ElNbNode > 4)then
         do i = 1, ED%nbEdge
            ED%elCoord(:,4+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                       ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                      )/2.0d0
         enddo
      endif

! COORDONNEES DES NOEUDS DISCONTINUES
      ELDOFIND(1:4) = (/1,2,3,4/)
      ELDOFIND(1:4) = ELDOFIND(1:4) + ED%ElNbNode
        
      ED%elCoord(1:3,ELDOFIND(1:4)) = ED%elCoord(1:3,1:4)
         
      if(ED%ElNbDNode > 4)then
         do i = 1, ED%nbEdge
            ED%elCoord(:,ELDOFIND(4)+i) = 
     &                          (
     &                           ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                           ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                           )/2.0d0
         enddo
      endif
      
      err = OK()
      return 
      end subroutine DGNodalMaxwell        
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine NedelecDG(ED, Mixed, Heat, TElType, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(inout)          :: ED
      logical, intent(in)                       :: Mixed
      logical, intent(in)                       :: Heat
      character(len=*), intent(in)              :: TElType
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer, dimension(10)                    :: ELDOFIND
      integer                                   :: i
      
! CONSTRUCTION DU GRAPHE ELEMENTAIRE
      call TETRAGraph(ED, err)
      if(err /= OK()) return 
      
! INITIALISATION      
      ED%ElNbNode   = 4
      ED%nbVertNode = 1
      ED%nbEdgeNode = 0
      ED%nbFaceNode = 0
      ED%nbIntNode  = 0

! EQUATION DE LA CHALEUR
      if(Heat)then 
        select case(trim(TElType))
          case('P2')
            ED%ElNbNode   = 10
            ED%nbVertNode = 1
            ED%nbEdgeNode = 1
            ED%nbFaceNode = 0
            ED%nbIntNode  = 0
               
            call SetVar
     &   (
     &   ED, 'T', 1, 10, (/1,2,3,4,5,6,7,8,9,10/), 'P2LAGR', 
     &   10, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
     &   0, 0, 0, 0, 0, err
     &   ) 
          
          case('P1')
            ED%ElNbNode   = 4
            ED%nbVertNode = 1
            ED%nbEdgeNode = 0
            ED%nbFaceNode = 0
            ED%nbIntNode  = 0
            
            call SetVar
     &   (
     &   ED, 'T', 1, 4, (/1,2,3,4/), 'P1LAGR', 4, 1, 0, 0, 0,  
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, err
     &   ) 
          case default
            err = INVALID_ARG_ERR()
            call WriteErrMessage(err,'NedelecDG')
            return
        end select
      endif
     
! EQUATION DE MAXWELL

      ED%ElNbDVect   = 6
      ED%nbVertDVect = 0
      ED%nbEdgeDVect = 1
      ED%nbFaceDVect = 0
      ED%nbIntDVect  = 0
         


      ELDOFIND(1:6) = (/1,2,3,4,5,6/)
      ELDOFIND(1:6) = ELDOFIND(1:6) + ED%ElNbNode + ED%ElNbVect 
     &                + ED%ElNbDNode
      call SetVar
     &   (
     &   ED, 'H', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 0, err
     &   )       
         
      call SetVar
     &   (
     &   ED, 'E', 1, 6, ELDOFIND(1:6), 'NEDELECI0DG', 0, 0, 0, 0, 
     &   0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 6, 0, 1, 0, 0, err
     &   )  
      
      
! LE NOMBRE DE DEGRE DE LIBERTES TOLAL ET POUR CHAQUE VARIABLE(S)
      ED%NBELDOF = 0
      do i = 1, MAXELVAR
         ED%NBELDOF = ED%NBELDOF + ED%Var(i)%NBELDOF
      enddo
      
! ALLOCATIONS ET INITIALISATION
      allocate(ED%elCoord(3,ED%ElNbNode), stat=err)
      if(err /= 0)then 
         err = MEMORY_ERR()
         call WriteErrMessage(err,'NedelecDG')
         return
      endif
      
! COORDONNEES DES SOMMETS
      ED%elCoord      = 0.0d0
      ED%elCoord(1,2) = 1.0d0
      ED%elCoord(2,3) = 1.0d0
      ED%elCoord(3,4) = 1.0d0

! COORDONNEES DES NOEUDS SUR LES ARRETES
      if(ED%ElNbNode > 4)then
         do i = 1, ED%nbEdge
            ED%elCoord(:,4+i) = 
     &                      (
     &                       ED%elCoord(:,ED%elEdgeGraph(1,i)) +
     &                       ED%elCoord(:,ED%elEdgeGraph(2,i))
     &                      )/2.0d0
         enddo
      endif
      
      err = OK()
      return 
      end subroutine NedelecDG       
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVarDOF(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! ARGUMENT
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getVarDOF = 0
         err = FAILURE()
         call WriteErrMessage(err,'getVarDOF')
         return
      endif

! DONNER LE NOMBRE DE DDL PAR NOEUD POUR LA VARIABLE VAR
      err = OK()
      i = getVarId(var,err)
      if(err == 0) getVarDOF = ED%Var(i)%DOF
      
      return
      end function getVarDOF
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVarNBELDOF(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err 
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getVarNBELDOF = 0
         err = FAILURE()
         call WriteErrMessage(err,'getVarNBELDOF')
         return
      endif

! DONNER LE NOMBRE DE DDL POUR LA VARIABLE VAR
      err = OK()
      if(trim(var) == '')then
         getVarNBELDOF = ED%NBELDOF
      else
         i = getVarId(var,err)
         if(err == 0) getVarNBELDOF = ED%Var(i)%NBELDOF
      endif 

      return
      end function getVarNBELDOF
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getVarELDOFIND(ED, Var,VARELDOFIND, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      character(len=*), intent(in)                    :: Var
      integer, dimension(:), pointer, intent(out)     :: VARELDOFIND
      integer, intent(out)                            :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         nullify(VARELDOFIND)
         err = FAILURE()
         call WriteErrMessage(err,'getVarELDOFIND')
         return
      endif

! DONNER LE NOMBRE DE DDL POUR LA VARIABLE VAR
      err = OK()
      nullify(VARELDOFIND)
      
      i = getVarId(var,err)
      if(err == 0) VARELDOFIND => ED%Var(i)%ELDOFIND

      return
      end subroutine getVarELDOFIND
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVarElNbNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getVarElNbNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getVarElNbNode')
         return
      endif

! DONNER LE NOMBRE DE NOEUDS POUR LA VARIABLE VAR
      err = OK()
      if(trim(var) == '')then
         getVarElNbNode = ED%ElNbNode
      else
         i = getVarId(var,err)
         if(err == 0) getVarElNbNode = ED%Var(i)%ElNbNode
      endif 

      return
      end function getVarElNbNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVarElNbVect(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getVarElNbVect = 0
         err = FAILURE()
         call WriteErrMessage(err,'getVarElNbVect')
         return
      endif

! DONNER LE NOMBRE DE NOEUDS POUR LA VARIABLE VAR
      err = OK()
      if(trim(var) == '')then
         getVarElNbVect = ED%ElNbVect
      else
         i = getVarId(var,err)
         if(err == 0) getVarElNbVect = ED%Var(i)%ElNbVect
      endif 

      return
      end function getVarElNbVect 
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVarElNbDNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getVarElNbDNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getVarElNbNode')
         return
      endif

! DONNER LE NOMBRE DE NOEUDS POUR LA VARIABLE VAR
      err = OK()
      if(trim(var) == '')then
         getVarElNbDNode = ED%ElNbDNode
      else
         i = getVarId(var,err)
         if(err == 0) getVarElNbDNode = ED%Var(i)%ElNbDNode
      endif 

      return
      end function getVarElNbDNode    
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getVarElNbDVect(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getVarElNbDVect = 0
         err = FAILURE()
         call WriteErrMessage(err,'getVarElNbDVect')
         return
      endif

! DONNER LE NOMBRE DE NOEUDS POUR LA VARIABLE VAR
      err = OK()
      if(trim(var) == '')then
         getVarElNbDVect = ED%ElNbDVect
      else
         i = getVarId(var,err)
         if(err == 0) getVarElNbDVect = ED%Var(i)%ElNbDVect
      endif 

      return
      end function getVarElNbDVect 
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getElCoord(ED, elCoord, err)
      implicit none
! ARGUMENT
      type(ElementData), intent(in)                         :: ED
      double precision, dimension(:,:), pointer, intent(out):: elCoord
      integer, intent(out)                                  :: err

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         nullify(elCoord)
         err = FAILURE()
         call WriteErrMessage(err,'getElCoord')
         return
      endif

      elCoord   => ED%elCoord

      return
      end subroutine getElCoord
!======================================================================!
!                                                                      !
!======================================================================!
      function getElBarycenter(ED,err)
      implicit none 
! TYPE DE LA FONCTION 
      double precision, dimension(3)            :: getElBarycenter

! ARGUMENTS
      type(ElementData), intent(in)             :: ED
      integer, intent(out)                      :: err

      getElBarycenter = 0.25d0
      err = OK()
      return
      end function getElBarycenter
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElNbVert(ED, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElNbVert = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElNbVert')
         return
      endif

      getElNbVert = ED%nbVert
      return
      end function getElNbVert
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbVertNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbVertNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbVertNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbVertNode = ED%nbVertNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbVertNode = ED%Var(i)%nbVertNode
      endif 

      return
      end function getElVarNbVertNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbVertVect(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbVertVect = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbVertVect')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbVertVect = ED%nbVertVect
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbVertVect = ED%Var(i)%nbVertVect
      endif 

      return
      end function getElVarNbVertVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbVertDNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbVertDNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbVertNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbVertDNode = ED%nbVertDNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbVertDNode = ED%Var(i)%nbVertDNode
      endif 

      return
      end function getElVarNbVertDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbFaceNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbFaceNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbFaceNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbFaceNode = ED%nbFaceNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbFaceNode = ED%Var(i)%nbFaceNode
      endif 

      return
      end function getElVarNbFaceNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbFaceVect(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbFaceVect = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbFaceVect')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbFaceVect = ED%nbFaceVect
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbFaceVect = ED%Var(i)%nbFaceVect
      endif 

      return
      end function getElVarNbFaceVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbFaceDNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbFaceDNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbFaceNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbFaceDNode = ED%nbFaceDNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbFaceDNode = ED%Var(i)%nbFaceDNode
      endif 

      return
      end function getElVarNbFaceDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElNbFaceVert(ED, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElNbFaceVert = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElNbFaceVert')
         return
      endif


      getElNbFaceVert = ED%nbFaceVert
      return
      end function getElNbFaceVert
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbEdgeNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbEdgeNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbEdgeNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbEdgeNode = ED%nbEdgeNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbEdgeNode = ED%Var(i)%nbEdgeNode
      endif 

      return
      end function getElVarNbEdgeNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbEdgeVect(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbEdgeVect = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbEdgeVect')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbEdgeVect = ED%nbEdgeVect
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbEdgeVect = ED%Var(i)%nbEdgeVect
      endif 

      return
      end function getElVarNbEdgeVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbEdgeDVect(ED, var, err) 
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbEdgeDVect = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbEdgeVect')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbEdgeDVect = ED%nbEdgeDVect
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbEdgeDVect = ED%Var(i)%nbEdgeDVect
      endif 

      return
      end function getElVarNbEdgeDVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbEdgeDNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbEdgeDNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbEdgeNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbEdgeDNode = ED%nbEdgeDNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbEdgeDNode = ED%Var(i)%nbEdgeDNode
      endif 

      return
      end function getElVarNbEdgeDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbIntNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbIntNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbIntNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbIntNode = ED%nbIntNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbIntNode = ED%Var(i)%nbIntNode
      endif 

      return
      end function getElVarNbIntNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbIntVect(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbIntVect = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbIntVect')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbIntVect = ED%nbIntVect
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbIntVect = ED%Var(i)%nbIntVect
      endif 

      return
      end function getElVarNbIntVect
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarNbIntDNode(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarNbIntDNode = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElVarNbIntNode')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()
      if(trim(var) == '')then
         getElVarNbIntDNode = ED%nbIntDNode
      else
         i = getVarId(var,err)
         if(err == 0) getElVarNbIntDNode = ED%Var(i)%nbIntDNode
      endif 

      return
      end function getElVarNbIntDNode
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElNbEdge(ED, err)
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElNbEdge = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElNbEdge')
         return
      endif

      getElNbEdge = ED%nbEdge
      return
      end function getElNbEdge
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getElFaceGraph(ED, elFaceGraph,err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      integer, dimension(:,:), pointer, intent(out)   :: elFaceGraph
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         nullify(elFaceGraph)

         err = FAILURE()
         call WriteErrMessage(err,'getElFaceGraph')
         return
      endif

! PASSAGE DU TABLEAU elFaceGraph
      elFaceGraph     => ED%elFaceGraph

      return
      end subroutine getElFaceGraph
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElNbFace(ED, err)
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      integer, intent(out)                      :: err

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElNbFace = 0
         err = FAILURE()
         call WriteErrMessage(err,'getElNbFace')
         return
      endif

      getElNbFace = ED%nbFace
      return
      end function getElNbFace
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getElEdgeGraph(ED, elEdgeGraph, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      integer, dimension(:,:), pointer, intent(out)   :: elEdgeGraph
      integer, intent(out)                            :: err

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         nullify(elEdgeGraph)
         err = FAILURE()
         call WriteErrMessage(err,'getElEdgeGraph')
         return
      endif

! PASSAGE DU TABLEAU elFaceGraph
      elEdgeGraph => ED%elEdgeGraph

      return
      end subroutine getElEdgeGraph
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isVarInterpType(ED, Var, InterpType, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: Var
      character(len=*), intent(in)              :: InterpType
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         isVarInterpType = .false.
         err = FAILURE()
         call WriteErrMessage(err,'isInterpType')
         return
      endif

! CORPS DE LA FONCTION
      err = OK()    
      isVarInterpType = .false.
      
      i = getVarId(var,err)
      if(err == 0)
     &  isVarInterpType = (trim(ED%Var(i)%InterpType)==trim(InterpType))

      return
      end function isVarInterpType
!======================================================================!
!                                                                      !
!======================================================================!
      character(len=16) function getVarInterpType(ED, Var, err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: Var
      integer, intent(out)                      :: err
      
! VARIABLE
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getVarInterpType = '' 
         err = FAILURE()
         call WriteErrMessage(err,'getInterpType')
         return
      endif
      
! CORPS DE LA FONCTION
      err = OK()    
      getVarInterpType = ''
      
      i = getVarId(var,err)
      if(err == 0) getVarInterpType = trim(ED%Var(i)%InterpType)     

      return
      end function getVarInterpType
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElFaceDirection(ED, xi, err)
      implicit none 
! ARGUMENTS
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:), intent(in)      :: xi
      integer, intent(out)                            :: err

! VARIABLES
      integer, dimension(4)                           :: FaceOpt
      integer                                         :: nbFaceOpt
      double precision                                :: drand
      integer                                         :: irand
      double precision                                :: tol

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElFaceDirection = -1
         err = FAILURE()
         call WriteErrMessage(err,'getElFaceDirection')
         return
      endif
      err = OK()

! ON REGARDE SI LE POINT EST DANS LA EPSILON COQUILLE DE L'ELEMENT.
! SI C'EST LE CAS, ON CONSIDERE QUE LE POINT EST SUR L'ELEMENT.
! NOTE : CETTE APPROCHE TENTE DE RESOUDRE LE CAS DES POINTS SUR
!        LA SURFACE DU MAILLAGE QUI SONT CONSIDERES COMME EXTERIEURS
!        AU MAILLAGE. QUAND CE  N'EST PAS LE CAS...
      tol = 1.0d-12
!       tol = epsilon(1.0)*10.0d0
      if(xi(1) >= -tol .and. xi(2) >= -tol .and. xi(3) >= -tol .and.
     &   1.0d0 - xi(1) - xi(2) - xi(3) >= -tol) then

         getElFaceDirection = 0
         return
      endif
      
! ON CHERCHE LES DIRECTIONS POSSIBLES
      nbFaceOpt = 0

      if(xi(1) < 0.0d0) then 
         nbFaceOpt           = nbFaceOpt + 1
         FaceOpt(nbFaceOpt)  = 4
      endif 

      if(xi(2) < 0.0d0) then
         nbFaceOpt           = nbFaceOpt + 1
         FaceOpt(nbFaceOpt)  = 2
      endif 

      if(xi(3) < 0.0d0) then
         nbFaceOpt           = nbFaceOpt + 1
         FaceOpt(nbFaceOpt)  = 1
      endif

      if(1.0d0 - xi(1) - xi(2) - xi(3) < 0.0d0)then
         nbFaceOpt           = nbFaceOpt + 1
         FaceOpt(nbFaceOpt)  = 3
      endif 

! ON FAIT UN CHOIX ALLEATOIRE POUR TENTER D'EVITER LES BOUCLES
! INFINIES POTENTIELLES.
      if(nbFaceOpt > 0)then
         call INIT_RANDOM_SEED()
         call RANDOM_NUMBER(drand)

         irand = MOD(CEILING(drand*nbFaceOpt),nbFaceOpt) + 1
         getElFaceDirection = FaceOpt(irand)

!       elseif(nbFaceOpt == 1)then 
!          getElFaceDirection = FaceOpt(1)

      else
! SI ON SE REND ICI, ON EST DANS L'ELEMENT DE REFERENCE.
! IL N'Y A PAS DE DIRECTION A PRENDRE.
         getElFaceDirection = 0
      endif

      return
      end function getElFaceDirection
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getElVarOffset(ED, var, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: n 

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         getElVarOffset = 0
         err = FAILURE()
         call WriteErrMessage(err,'elVarOffset')
         return
      endif

! EVALUATION 
      err = OK()
      i = getVarId(var,err)
      getElVarOffset = 0 
      
      if(err == 0)then
         do n = 1, i-1
            getElVarOffset = getElVarOffset + ED%Var(n)%NBELDOF
         enddo
      endif

      return
      end function getElVarOffset
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getElVarRange(ED, var, LBND, UBND, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: LBND
      integer, intent(out)                      :: UBND
      integer, intent(out)                      :: err 
      
! VARIABLES
      integer                                   :: i 
      integer                                   :: n       

! LBND = LOWER BOUND (LBOUND EST UN MOT RESERVE PAR LE LANGAGE) 
! UBND = UPPER BOUND (UBOUND EST UN MOT RESERVE PAR LE LANGAGE) 

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         err = FAILURE()
         call WriteErrMessage(err,'getElVarRange')
         return
      endif

! EVALUATION 
      err = OK()
      i = getVarId(var,err)
      LBND = 1
      UBND = 0
      
      if(err == 0)then
         do n = 1, i-1
            LBND =  LBND + ED%Var(n)%NBELDOF
            UBND =  UBND + ED%Var(n)%NBELDOF
         enddo
         UBND =  UBND + ED%Var(i)%NBELDOF
      endif

      return
      end subroutine getElVarRange
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine getElVarCoef(ED,var,elNumbr,Vect,coeff,err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: elNumbr
      double precision, dimension(:), intent(in)      :: Vect
      double precision, dimension(:), intent(out)     :: coeff
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: LBND
      integer                                   :: UBND

! RECCUPERATION DES COEFFICIENTS LOCAUX DANS LE VECTEURC GLOBAL.
      LBND = 1
      UBND = ED%NBELDOF
      if(trim(var) /= '')then
         call getElVarRange(ED,trim(var),LBND,UBND,err)
         if(err /= OK()) return
      endif 
      do i = LBND, UBND
         j        = elNumbr(i)
         k        = i - LBND + 1
         coeff(k) = Vect(j)
      enddo

      err = OK()
      return
      end subroutine getElVarCoef
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine RefineElement
     &  (
     &  ED, LEVEL, Coord, nbCoord, Connect, nbElement, err
     &  )
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                         :: ED
      integer, intent(in)                                   :: LEVEL
      double precision, dimension(:,:), intent(out), pointer:: Coord
      integer, intent(out)                                  :: nbCoord
      integer, dimension(:,:), intent(out), pointer         :: Connect
      integer, intent(out)                                  :: nbElement
      integer, intent(out)                                  :: err

! CONSTANTE
      integer, parameter                        :: nbPart = 8
      integer, parameter                        :: nbNode = 10

! VARIABLE(S)
      integer                                   :: MAXCOORD
      integer                                   :: MAXADDRESS
      integer                                   :: MAXELEMENT
      integer                                   :: MAXRAFFEL
      integer                                   :: i
      integer                                   :: j 
      integer                                   :: e 
      integer                                   :: N
      integer                                   :: v1
      integer                                   :: v2

      double precision, dimension(3)            :: Point
      double precision                          :: dist
      double precision, dimension(3,nbNode)     :: SCoord
      integer, dimension(4,nbPart)              :: SConnect
      integer, dimension(nbNode)                :: SAddress

      double precision, dimension(:,:), pointer :: TmpCoord => NULL()
      integer                                   :: nbTmpCoord
      integer, dimension(:,:), pointer          :: TmpConnect => NULL()
      integer                                   :: nbTmpElement

! VERIFICATION
      if(LEVEL <= 0 .or. LEVEL > 2) then
         err = DOMAIN_ERR()
        call WriteErrMessage(err, 'RefineElement')
        return
      endif
! PASSE 2 VOUS ALLEZ PERDRE PATIENCE OU AVOIR UN SIGSEGV ;-).

!       if(LEVEL <= 0 .or. LEVEL > 8) then
!          err = DOMAIN_ERR()
!         call WriteErrMessage(err, 'RefineElement')
!         return
!       endif
! ! SI LEVEL EST SUPERIEUR A 8, ON DEPASSE LA CAPACITE DES ENTIER 64 BITS.
! ! POUR ETRE TRES PRUDENT, IL FAUDRAIT PRENDRE 4 POUR TENIR COMPTE 
! ! DES OS 32 BITS. DE TOUTE FACON PASSE 4 VOUS ALLEZ PERDRE PATIENCE OU
! ! AVOIR UN SIGSEGV ;-).  REMARQUE, CA SERAIT GERABLE VIA UN APPEL SYSTEM.


! C'EST UNE APPROCHE BETE ET MECHANTE DE RAFFINEMENT D'ELEMENTS
      MAXELEMENT = (nbPart**(LEVEL+1) - 1)/(nbPart - 1) - 1
      MAXCOORD   = ED%nbVert*MAXELEMENT

! ALLOCATION DES TABLEAUX TEMPORAIRES
      allocate(TmpCoord(3, MAXCOORD), stat=err)
      if(err==0) allocate(TmpConnect(ED%nbVert, MAXELEMENT), stat=err)

      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'RefineElement')

         nbCoord   = 0
         nbElement = 0
         return
      endif 

! INITIALISATION
! LEVEL 1
      SCoord(:,1:ED%nbVert) = ED%elCoord(:,1:ED%nbVert)

      do i = 1, ED%nbEdge
         v1 = ED%elEdgeGraph(1,i)
         v2 = ED%elEdgeGraph(2,i)
         N  = ED%nbVert+i

         SCoord(:,N) = 0.5d0*(SCoord(:,v1) + SCoord(:,v2))
      enddo

      SConnect(:,1) = (/1,5,7,8/)
      SConnect(:,2) = (/5,2,6,9/)
      SConnect(:,3) = (/7,6,3,10/)
      SConnect(:,4) = (/8,9,10,4/)
      SConnect(:,5) = (/10,5,6,9/)
      SConnect(:,6) = (/8,5,10,9/)
      SConnect(:,7) = (/10,5,6,7/)
      SConnect(:,8) = (/8,5,10,7/)

      TmpCoord(:,1:nbNode)   = SCoord(:,1:nbNode)
      TmpConnect(:,1:nbPart) = SConnect(:,1:nbPart)
      nbTmpElement = nbPart
      nbTmpCoord   = nbNode

! LEVEL 2, ..., 8

! LES DERNIER ELEMENTS A ETRE RAFFINES SONT CEUX DE L'AVANT-DERNIER LEVEL 
      MAXRAFFEL = (nbPart**(LEVEL) - 1)/(nbPart - 1) - 1

      do e = 1, MAXRAFFEL
! COPIE DES SOMMETS ET PREPARATION DE LA TABLE D'ADRESSAGE LOCALE
! ICI LA TABLE D'ADRESSAGE VA SERVIR A EVITER LES REDONDANCES 
! DANS LES COORDONNEES AJOUTEE.
         do i = 1, ED%nbVert
            SAddress(i) = TmpConnect(i,e)
            SCoord(:,i) = TmpCoord(:,SAddress(i))
         enddo

! LES INDICES DES NOEUDS DU NIVEAU COURANT SONT NECESSAIREMENT PLUS 
! ELEVES QUE CEUX DU NIVEAU PRECEDENT A LEQUEL APPARTIENNENT LES SOMMETS.
         MAXADDRESS = MAXVAL(SAddress(1:ED%nbVert))

! AJOUT CONTROLE DES NOEUDS
         do i = 1, ED%nbEdge
            v1 = ED%elEdgeGraph(1,i)
            v2 = ED%elEdgeGraph(2,i)
            N  = ED%nbVert+i

            SCoord(:,N) = 0.5d0*(SCoord(:,v1) + SCoord(:,v2))

! ADRESSE/INDICE PROPOSEE POUR LE NOUVEAU NOEUD
            SAddress(N) = nbTmpCoord + 1

! CORRECTION DE L'ADRESSE/INDICE AU BESION
            do j = MAXADDRESS + 1, nbTmpCoord
               Point(:) = SCoord(:,N) - TmpCoord(:,j)
               dist = 
     &         sqrt(Point(1)**2.0d0+Point(2)**2.0d0+ Point(3)**2.0d0)

! SI ON TOUVE LE MEME POINT, ALORS
               if(dist < 5.0d0*epsilon(1.0d0))then
                  SAddress(N) = j
               endif
            enddo 

! SI L'ADRESSE/INDICE PROPOSEE A CHANGEE, LE NOEUD EST DEJA PRESENT ET 
! ON NE L'AJOUTE PAS. SINON ...
            if(SAddress(N) == nbTmpCoord + 1)then
               nbTmpCoord = nbTmpCoord + 1
               TmpCoord(:,nbTmpCoord) = SCoord(:,N)
            endif 
         enddo 

! AJOUT DES SOUS-ELEMENTS
         do i = 1, nbPart
            nbTmpElement = nbTmpElement + 1
            do j = 1, ED%nbVert
               TmpConnect(j,nbTmpElement) = SAddress(SConnect(j,i))
            enddo
         enddo
      enddo

! ALLOCATION DES TABLES EN SORTIE
      nbCoord   = nbTmpCoord
      nbElement = MAXELEMENT - MAXRAFFEL

      allocate(Coord(3,nbCoord), stat=err)
      if(err==0) allocate(Connect(ED%nbVert,nbElement), stat=err)

      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'RefineElement')

         nbCoord   = 0
         nbElement = 0
         return
      endif 

! COPIE DES TABLES
      Coord(:,1:nbCoord) = TmpCoord(:,1:nbCoord)
      Connect(:,1:nbElement) = TmpConnect(:,MAXRAFFEL+1:MAXELEMENT)

! DESALLOCATION DES TABLES TEMPORAIRES
      deallocate(TmpCoord)
      nullify(TmpCoord)

      deallocate(TmpConnect)
      nullify(TmpConnect)

      err = OK() 
      return
      end subroutine RefineElement
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine elDimension(ED, vertex, elDim, err)
      implicit none 
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      double precision, dimension(:,:), intent(in)    :: vertex
      double precision, dimension(:), intent(out)     :: elDim
      integer, intent(out)                            :: err 

! VARIABLE(S)
      integer                                   :: i

! VERIFICATION
      if(.not. ED%INITIALIZED) then
         elDim = 0.0d0
         err   = FAILURE()
         call WriteErrMessage(err,'elDimension')
         return
      endif

! CALCUL DE LA TAILLE DE L'ELEMENT
      do i = 1, 3
         elDim(i) = ABS(vertex(i,1) - vertex(i,2))
         elDim(i) = MAX(elDim(i),ABS(vertex(i,2) - vertex(i,3)))
         elDim(i) = MAX(elDim(i),ABS(vertex(i,3) - vertex(i,1)))
         elDim(i) = MAX(elDim(i),ABS(vertex(i,1) - vertex(i,4)))
         elDim(i) = MAX(elDim(i),ABS(vertex(i,2) - vertex(i,4)))
         elDim(i) = MAX(elDim(i),ABS(vertex(i,3) - vertex(i,4)))
      enddo
      return
      end subroutine elDimension
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isDiscPress(ED, var, err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err

! VARIABLES 
      integer                                   :: i 
      
! CORPS DE LA FONCTION 
      err = OK()
      i = getVarID(var,err)
      
      if(err == 0) isDiscPress = ED%Var(i)%DiscPress

      err = OK()
      return
      end function isDiscPress
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isDiscVar(ED, var, err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err

! VARIABLES 
      integer                                   :: i 
      
! CORPS DE LA FONCTION 
      err = OK()
      i = getVarID(var,err)
      
      if(err == 0) isDiscVar = ED%Var(i)%Disc

      err = OK()
      return
      end function isDiscVar
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isVectorialVar(ED, var, err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err

! VARIABLES 
      integer                                   :: i 
      
! CORPS DE LA FONCTION 
      err = OK()
      i = getVarID(var,err)
      
      if(err == 0) isVectorialVar = ED%Var(i)%vect

      err = OK()
      return
      end function isVectorialVar      
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function EdgeVectSign1(e1,e2)
      implicit none 
! ARGUMENTS
      integer, intent(in)                       :: e1
      integer, intent(in)                       :: e2
      
! ASSERTION : 0 < ei <= NBVERT, i = 1, 2
      
! CORPS DE LA FONCTION
! CETTE FONCTION PERMET D'ORIENTER TOUTES LES ARRETES SELON L'INDEXATION
! DE SES SOMMETS.
      EdgeVectSign1 = 1.0d0
      if(e1 > e2) EdgeVectSign1 = -1.0d0
      
      return
      end function EdgeVectSign1
!======================================================================!
!                                                                      !
!======================================================================!
      double precision function EdgeVectSign2(ED,vert,Id)
      implicit none 
! ARGUMENTS
      type(ElementData), intent(in)             :: ED
      integer, dimension(:), intent(in)         :: vert
      integer, intent(in)                       :: Id
      
! VARIABLE
      integer                                   :: e1
      integer                                   :: e2

! ASSERTION : 0 < Id <= NBEDGE
      
! CORPS DE LA FONCTION
! CETTE FONCTION PERMET D'ORIENTER UNE ARRETE SELON L'INDEXATION
! DE SES SOMMETS.     
      e1 = vert(ED%elEdgeGraph(1,Id))
      e2 = vert(ED%elEdgeGraph(2,Id))
      EdgeVectSign2 = EdgeVectSign1(e1,e2)
      
      return
      end function EdgeVectSign2    
!======================================================================!
!                                                                      !
!======================================================================!
      function EdgeVectSign3(ED,vert)
      implicit none 
! SORTIE
      double precision, dimension(6)            :: EdgeVectSign3
! ARGUMENTS
      type(ElementData), intent(in)             :: ED
      integer, dimension(:), intent(in)         :: vert
      
! VARIABLE
      integer                                   :: i
      integer                                   :: e1
      integer                                   :: e2
      
! ASSERTION : 0 < vert(i) <= NBVERT, i = 1 A NBVERT.

! CORPS DE LA FONCTION
! CETTE FONCTION PERMET D'ORIENTER TOUTES LES ARRETES SELON L'INDEXATION
! DE SES SOMMETS.
      do i = 1, 6
         e1 = vert(ED%elEdgeGraph(1,i))
         e2 = vert(ED%elEdgeGraph(2,i))
         EdgeVectSign3(i) = EdgeVectSign1(e1,e2)
      enddo
      
      return
      end function EdgeVectSign3          
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine WriteElMat(Elmat, ElMatDim, name)
      implicit none
! ARGUMENT(S) 
      double precision, dimension(:,:), intent(in)    :: ElMat        
      integer, intent(in)                             :: ElMatDim
      character(len=*), intent(in)                    :: name

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: j
      integer                                   :: MFILE


! IMPRESSION DE LA MATRICE ELEMENTAIRE DANS UN MFILE.
      MFILE = 23
      open(unit=MFILE,file=trim(name)//'.m', action='write')

      write(MFILE,'(a,i0,a)') trim(name)//'Mat = zeros(',ElMatDim,');'
      do i = 1, ElMatDim
         do j = 1, ElMatDim
            write(MFILE,'(a,i0,a,i0,a,e23.16,a)') 
     &      trim(name)//'Mat(',i,',',j,') = ', ElMat(i,j),';'
         enddo 
      enddo 

      close(MFILE)
      end subroutine WriteElMat
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine putElVarCoef(ED,var,elNumbr,Vect,coeff,err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)                   :: ED
      character(len=*), intent(in)                    :: var
      integer, dimension(:), intent(in)               :: elNumbr
      double precision, dimension(:), intent(inout)   :: Vect
      double precision, dimension(:), intent(in)      :: coeff
      integer, intent(out)                            :: err

! VARIABLES
      integer                                   :: i
      integer                                   :: j
      integer                                   :: k
      integer                                   :: LBND
      integer                                   :: UBND

! RECCUPERATION DES COEFFICIENTS LOCAUX DANS LE VECTEURC GLOBAL.
      LBND = 1
      UBND = ED%NBELDOF
      if(trim(var) /= '')then
         call getElVarRange(ED,trim(var),LBND,UBND,err)
         if(err /= OK()) return
      endif 

      do i = LBND, UBND
         j        = elNumbr(i)
         k        = i - LBND + 1
         Vect(j)  = coeff(k)
      enddo
      
      err = OK()
      return
      end subroutine putElVarCoef
!======================================================================!
!                                                                      !
!======================================================================!
      function FaceVectSign1(ED,indVert,elFaceGraph,elNbFace) 
      implicit none 
! SORTIE
      double precision, dimension(4)            :: FaceVectSign1
! ARGUMENTS
      type(ElementData), intent(in)             :: ED
      integer, dimension(:), intent(in)         :: indVert
      integer, dimension(:,:), intent(in)       :: elFaceGraph
      integer, intent(in)                       :: elNbFace
      
! VARIABLES
      integer, dimension(3,6),parameter        :: perm =
     &   reshape((/1,2,3,2,3,1,3,1,2,1,3,2,2,1,3,3,2,1/),[3,6])   
      integer, dimension(3,6)                  :: p
      integer, dimension(6)                    :: ident
      integer, dimension(6)                    :: id
      integer, dimension(3)                    :: ref
      integer, dimension(3)                    :: face
      integer                                  :: i
      integer                                  :: j
      double precision                         :: facesign
      
! CHERCHE L'INFORMATION SUR L'ELEMENT DE REFERENCE


! MAPPING DES INDICES SUR LES INDICES [1 2 3]
      do i = 1, elNbFace
        face = indVert(elFaceGraph(:,i))
         facesign = 1.0d0
         if(face(1)>face(2) .and. face(1)>face(3))then
           ref(1) = 3
           if(face(2)>face(3))then
             ref(2) = 2
             ref(3) = 1
           else
             ref(3) = 2
             ref(2) = 1
           endif  
         elseif(face(2)>face(1) .and. face(2)>face(3))then
           ref(2) = 3
           if(face(1)>face(3))then
             ref(1) = 2
             ref(3) = 1
           else
             ref(3) = 2
             ref(1) = 1
           endif
         else
           ref(3) = 3
           if(face(1)>face(2))then
             ref(1) = 2
             ref(2) = 1
           else
             ref(2) = 2
             ref(1) = 1
           endif
         endif 

        p = perm - spread(ref,2,6)
   
         id = abs(p(1,:))+abs(p(2,:))+abs(p(3,:))
   
          do j = 1, 6
           if(j>3 .and. id(j) == 0)then
             facesign = -1.0d0  
           endif
         enddo
         FaceVectSign1(i) = facesign
      enddo
      
      return
      end function FaceVectSign1        
!======================================================================!
!                                                                      !
!======================================================================!
      function FaceVectSign2(ind1,ind2,ind3) 
      implicit none 
! SORTIE
      double precision                          :: FaceVectSign2
! ARGUMENTS
      integer, intent(in)                       :: ind1
      integer, intent(in)                       :: ind2
      integer, intent(in)                       :: ind3
      
! VARIABLES
      integer, dimension(3,6),parameter        :: perm =
     &   reshape((/1,2,3,2,3,1,3,1,2,1,3,2,2,1,3,3,2,1/),[3,6])   
      integer, dimension(3,6)                  :: p
      integer, dimension(6)                    :: ident
      integer, dimension(6)                    :: id
      integer, dimension(3)                    :: ref
      integer, dimension(3)                    :: face
      integer                                  :: i
      integer                                  :: j
      double precision                         :: facesign
      
! CHERCHE L'INFORMATION SUR L'ELEMENT DE REFERENCE


! MAPPING DES INDICES SUR LES INDICES [1 2 3]
      facesign = 1.0d0
      if(ind1>ind2 .and. ind1>ind3)then
         ref(1) = 3
         if(ind2>ind3)then
            ref(2) = 2
            ref(3) = 1
         else
            ref(3) = 2
            ref(2) = 1
         endif  
      elseif(ind2>ind1 .and. ind2>ind3)then
         ref(2) = 3
         if(ind1>ind3)then
            ref(1) = 2
            ref(3) = 1
         else
            ref(3) = 2
            ref(1) = 1
         endif
      else
         ref(3) = 3
         if(ind1>ind2)then
            ref(1) = 2
            ref(2) = 1
         else
            ref(2) = 2
            ref(1) = 1
         endif
      endif 

      p = perm - spread(ref,2,6)
   
      id = abs(p(1,:))+abs(p(2,:))+abs(p(3,:))
   
      do j = 1, 6
         if(j>3 .and. id(j) == 0)then
            facesign = -1.0d0  
            exit
         endif
      enddo
      FaceVectSign2 = facesign
      
      
      return
      end function FaceVectSign2
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isEdgeVectorialVar(ED, var, err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err

! VARIABLES 
      integer                                   :: i 
      
! CORPS DE LA FONCTION 
      err = OK()
      i = getVarID(var,err)
      
      if(err == 0) isEdgeVectorialVar = ED%Var(i)%EdgeVect

      err = OK()
      return
      end function isEdgeVectorialVar      
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isFaceVectorialVar(ED, var, err)
      implicit none
! ARGUMENT(S)
      type(ElementData), intent(in)             :: ED
      character(len=*), intent(in)              :: var
      integer, intent(out)                      :: err

! VARIABLES 
      integer                                   :: i 
      
! CORPS DE LA FONCTION 
      err = OK()
      i = getVarID(var,err)
      
      if(err == 0) isFaceVectorialVar = ED%Var(i)%FaceVect

      err = OK()
      return
      end function isFaceVectorialVar      
!======================================================================!
!                                                                      !
!======================================================================!
      end module ElementMod
