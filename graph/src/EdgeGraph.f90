      module EdgeGraphMod
      use ErrorMod
      use IOStreamMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!

! STRUCTURE ARRETE
      type, private     :: EdgeStruct
! LE SECOND SOMMET DE L'ARRETE
         integer                                :: vert2        = 0 
! LISTE DES NOEUD SUR L'ARRETE (EXCLUANT LES SOMMETS)
         integer                                :: id           = 0
! POINTEUR SUR L'ARRETE SUIVANTE
         type(EdgeStruct), pointer              :: next         =>NULL()
      end type EdgeStruct


! STRUCTURE DE LISTE D'ARRETES
      type, private     :: EdgeList
         type(edgeStruct), pointer              :: edge         =>NULL()
      end type EdgeList


! LE GRAPHE DES ARRETES PROPREMENT DIT
      type              :: EdgeGraph
      private 
! LISTE DES ARRETES PARTAGEANT LE SOMMET VERT1
         type(EdgeList), dimension(:), pointer  :: vert1        =>NULL()
! NOMBRE DE NOEUDS DANS LE GRAPHE 
         integer                                :: nbVert       = 0
! NOMBRE D'ARRETES DU GRAPHE
         integer                                :: nbEdge       = 0 
! POINTEUR DE PARCOURS
         type(EdgeStruct), pointer              :: POPEdge      =>NULL()
         integer                                :: POPVert1      = 0
         integer                                :: nbPOP        = 0
      end type EdgeGraph

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine newEdgeGraph(G, nbVert, err)
! ARGUMENT(S)
      type(EdgeGraph), intent(inout)            :: G
      integer, intent(in)                       :: nbVert
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0

! ASSERTION : LE GRAPH EST INSTANCIE

! VERIFICATION DE LA POSITIVITE DE nbVert
      if(nbVert <= 0) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err,"newEdgeGraph")
         return
      endif

! ALLOCATION DE LA MEMOIRE NECESSAIRE POUR LES TABLEAUX
      allocate(G%vert1(nbVert), stat = err)
      if (err /= 0) then
         err = MEMORY_ERR() 
         call WriteErrMessage(err,"newEdgeGraph")
         return
      endif 

! INITIALISATION
      do i = 1, nbVert
         nullify(G%vert1(i)%edge)
      enddo

      G%nbVert     = nbVert
      G%nbEdge     = 0

      err = OK()
      return
      end subroutine newEdgeGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addEdge(G, iVert1, iVert2, err)
! ARGUMENT(S)
      type(EdgeGraph), intent(inout)            :: G
      integer, intent(in)                       :: iVert1
      integer, intent(in)                       :: iVert2
      integer, intent(out)                      :: err 

! VARIABLE(S)
      integer                                   :: vert1      = 0
      integer                                   :: vert2      = 0

      type(EdgeStruct), pointer                 :: curr  =>NULL()

! VERIFICATION DE LA VALIDITE DES NOEUDS
      if((iVert1 <= 0) .or. (iVert2 <= 0)) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'addEdge')
         return
      endif 

      if((iVert1 > G%nbVert) .or. (iVert2 > G%nbVert))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'addEdge')
         return
      endif

! MISE EN ORDRE CROISSANT DES NOEUDS (PERMET D'EMMAGASINER LE GRAPHE
! NON ORIENTE DANS UNE MATRICE TRIANGULAIRE SUPERIEURE CREUSE.)
      if( iVert1 == iVert2) then
         err = OK()
         return
      elseif(iVert1 > iVert2) then
         vert1 = iVert2
         vert2 = iVert1
      else
         vert1 = iVert1
         vert2 = iVert2
      endif

! CONTROLE DES DOUBLONS ET AJOUT SI NECESSAIRE
      if(.not. associated(G%vert1(vert1)%edge)) then 
         allocate(G%vert1(vert1)%edge, stat = err)
         if(err /= 0) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'addEdge')
            return
         endif

         G%nbEdge = G%nbEdge + 1

         G%vert1(vert1)%edge%vert2 = vert2
         G%vert1(vert1)%edge%id    = G%nbEdge

         nullify(G%vert1(vert1)%edge%next)

      else
! RECHERCHE DE DOUBLON
         curr => G%vert1(vert1)%edge
         do while ((curr%vert2 /= vert2) .and. associated(curr%next))
            curr => curr%next
         enddo

! AJOUT DE L'ARRETE SI AUCUN DE DOUBLON TROUVE
         if(curr%vert2 /= vert2) then
            allocate(curr%next, stat =err)
            if(err /= 0) then 
               err = MEMORY_ERR()
               call WriteErrMessage(err, 'addEdge')
               return
            endif 

            G%nbEdge = G%nbEdge + 1

            curr%next%vert2 = vert2
            curr%next%id    = G%nbEdge

            nullify(curr%next%next)
            nullify(curr)
         endif
      endif 

      err = OK()
      return
      end subroutine addEdge
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine POPEdge(G, oVert1, oVert2, err)
      implicit none 
! ARGUMENT(S)
      type(EdgeGraph), intent(inout)            :: G
      integer, intent(out)                      :: oVert1
      integer, intent(out)                      :: oVert2
      integer, intent(out)                      :: err 

! VERIFICATION 
      if(G%nbEdge == 0 .or. G%nbPOP == G%nbEdge )then
         oVert1 = 0
         oVert2 = 0

         err = EMPTY_ERR()
         call WriteErrMessage(err, 'POPEdge')
         return
      endif

! ARRETE COURRANTE
      do while((.not. associated(G%POPEdge)) .and. 
     &                       G%POPVert1 < G%nbVert)
         G%POPVert1 = G%POPVert1 + 1
         G%POPEdge  => G%vert1(G%POPVert1)%edge
      enddo 

      if(associated(G%POPEdge))then
         oVert1  = G%POPVert1
         oVert2  = G%POPEdge%vert2
         G%nbPOP = G%nbPOP + 1

         G%POPEdge => G%POPEdge%next
      endif

      err = OK()
      return
      end subroutine POPEdge
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine POPEdgeInit(G, err)
      implicit none 
! ARGUMENT(S)
      type(EdgeGraph), intent(inout)            :: G
      integer, intent(out)                      :: err 

! INITIALISATION
      G%nbPOP    = 0
      G%POPVert1 = 0
      nullify(G%POPEdge) 

      err = OK()
      return
      end subroutine POPEdgeInit
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine DelEdge(G, iVert1, iVert2, err)
! ARGUMENT(S)
      type(EdgeGraph), intent(inout)            :: G
      integer, intent(in)                       :: iVert1
      integer, intent(in)                       :: iVert2
      integer, intent(out)                      :: err 

! VARIABLE(S)
      integer                                   :: vert1      = 0
      integer                                   :: vert2      = 0

      type(EdgeStruct), pointer                 :: prec =>NULL()
      type(EdgeStruct), pointer                 :: curr =>NULL()

! VERIFICATION DE LA VALIDITE DES NOEUDS
      if((iVert1 <= 0) .or. (iVert2 <= 0)) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'DelEdge')
         return
      endif 

      if((iVert1 > G%nbVert) .or. (iVert2 > G%nbVert))then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'DelEdge')
         return
      endif

! MISE EN ORDRE CROISSANT DES NOEUDS (PERMET D'EMMAGASINER LE GRAPHE
! NON ORIENTE DANS UNE MATRICE TRIANGULAIRE SUPERIEURE CREUSE.)
      if( iVert1 == iVert2) then
         err = OK()
         return
      elseif(iVert1 > iVert2) then
         vert1 = iVert2
         vert2 = iVert1
      else
         vert1 = iVert1
         vert2 = iVert2
      endif

! 
      if(associated(G%vert1(vert1)%edge)) then 
! RECHERCHE DE L'ARRETE
         curr => G%vert1(vert1)%edge
         prec => G%vert1(vert1)%edge
         do while ((curr%vert2 /= vert2) .and. associated(curr%next))
            prec => curr
            curr => curr%next
         enddo

! SUPRESSION DE L'ARRETE SI PRESENTE
         if(curr%vert2 == vert2) then
            prec%next => curr%next
            nullify(curr%next)

            deallocate(curr)
            G%nbEdge = G%nbEdge - 1
         endif
      endif 

      nullify(curr)
      nullify(prec)

      err = OK()
      return
      end subroutine DelEdge
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getGraphEdgeId(G, iVert1, iVert2, err)
      implicit none
! ARGUMENT(S)
      type(EdgeGraph), intent(inout)              :: G
      integer, intent(in)                         :: iVert1
      integer, intent(in)                         :: iVert2
      integer, intent(out)                        :: err

! VARIABLE(S)
      integer                                   :: vert1      = 0
      integer                                   :: vert2      = 0

      type(EdgeStruct), pointer                  :: curr  =>NULL()

! VERIFICATION DE LA VALIDITE DES NOEUDS
      if((iVert1 <= 0) .or. (iVert2 <= 0)) then
         getGraphEdgeId = 0
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'getGraphEdgeId')
         return
      endif 

      if((iVert1 > G%nbVert) .or. (iVert2 > G%nbVert))then
         getGraphEdgeId = 0
         err = RANGE_ERR()
         call WriteErrMessage(err, 'getGraphEdgeId')
         return
      endif

! MISE EN ORDRE CROISSANT DES NOEUDS (PERMET D'EMMAGASINER LE GRAPHE
! NON ORIENTE DANS UNE MATRICE TRIANGULAIRE SUPERIEURE CREUSE.)
      if( iVert1 == iVert2) then
         getGraphEdgeId = 0
         err = LOGIC_ERR()
         call WriteErrMessage(err, 'getGraphEdgeId')
         return
      elseif( iVert1 > iVert2) then
         vert1 = iVert2
         vert2 = iVert1
      else
         vert1 = iVert1
         vert2 = iVert2
      endif

! ON PARCOURT LE GRAPHE A LA RECHERCHE DU NOEUD MILIEU DE L'ARRETE
! (iVert1, iVert2)
      curr => G%vert1(vert1)%edge
      do while((curr%vert2/=vert2) .and. associated(curr%next))
         curr => curr%next
      enddo

      if( curr%vert2 == vert2) then
         getGraphEdgeId = curr%id
         err = OK()
      else
         getGraphEdgeId = 0
         err = FAILURE()
         call WriteErrMessage(err, 'getGraphEdgeId')
      endif 

      return
      end function getGraphEdgeId
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getGraphNbEdge(G)
! ARGUMENT(S)
      type(EdgeGraph), intent(in)               :: G

! RETOUR DU NOMBRE D'ARRETES DU GRAPHE.
      getGraphNbEdge = G%nbEdge
      return
      end function getGraphNbEdge
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getGraphNbVert(G)
! ARGUMENT(S)
      type(EdgeGraph), intent(in)               :: G

! RETOUR DU NOMBRE D'ARRETES JOIGNANT LE NOEUD iVert1.
      getGraphNbVert = G%nbVert
      return
      end function getGraphNbVert
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isEmptyEdgeGraph(G)
! ARGUMENT(S)
      type(EdgeGraph), intent(in)               :: G

! RETOURNE L'ETAT DU GRAPHE VIDE=>VRAI ET FAUX SINON
      isEmptyEdgeGraph = .not. associated(G%vert1)
      return
      end function isEmptyEdgeGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine delEdgeGraph(G, err)
! ARGUMENT(S)
      type(EdgeGraph), intent(inout)            :: G
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      type(EdgeStruct), pointer                 :: curr =>NULL()

! ON S'ASSURE QU'IL Y A QQC A DESALOUER
      if(.not. associated(G%vert1)) then
         err = OK()
         return
      endif

! DESALLOCATION DE LA MEMOIRE :
! DESALLOCATION DES ARRETES
      do i = 1, G%nbVert
         curr => G%vert1(i)%edge

         do while(associated(curr))
            G%vert1(i)%edge => curr%next
            nullify(curr%next)

            deallocate(curr)
            curr => G%vert1(i)%edge
         enddo
      enddo

! DESALLOCATION DE LA LISTE DES NOEUDS DE DEBUT
      deallocate(G%vert1)
      nullify(G%vert1)

      G%nbVert = 0
      G%nbEdge = 0

      err = OK()
      return
      end subroutine delEdgeGraph
! !======================================================================!
! !  DEBUGGAGE SEULEMENT                                                 !
! !======================================================================!
!       subroutine WriteEdgeGraph(G, coord, nbCoord)
!       implicit none 
! ! ARGUMENT(S)
!       type(EdgeGraph), intent(in)                           :: G
!       double precision, dimension(:,:), pointer, intent(in) :: coord
!       integer, intent(in)                                   :: nbCoord
! 
! ! VARIABLE(S)
!       integer                                   :: i
!       integer                                   :: FILEID
!       type(EdgeStruct), pointer                 :: curr    =>NULL()
! 
! ! ECRITURE DU GRAPHE D'ADJACENCE AU FORMAT *.MESH
!       FILEID = IOS_GRAPH
!       open(unit=FILEID, file='EdgeGraph.mesh', action='write')
!       write(FILEID,'(a)') 'MeshVersionFormatted 1'
!       write(FILEID,'(a)') 'Dimension'
!       write(FILEID,'(a)') '3'
!       write(FILEID,'(a)') 'Vertices'
!       write(FILEID,'(i0)') nbCoord
!       
!       do i =1, nbCoord
!          write(FILEID,'(E23.16,1x,E23.16,1x,E23.16,1x,i0)')
!      &   coord(1,i), coord(2,i), coord(3,i), 0
!       enddo
! 
!       write(FILEID,'(a)') 'Edges'
!       write(FILEID,'(i0)') G%nbEdge
! 
!       do i = 1, G%nbVert
!          curr => G%vert1(i)%Edge
!          do while(associated(curr))
!             write(FILEID,'(i0,1x,i0,1x,i0)') i, curr%vert2, 0 
! 
!             curr => curr%next
!          enddo
!       enddo
!       write(FILEID,'(a)') 'End'
! 
!       close(FILEID)
! 
!       return
!       end subroutine WriteEdgeGraph
!======================================================================!
!                                                                      !
!======================================================================!
!
! REMARQUE:
! LA STRUCTURE DE DONNEE UTILISEE POUR LA LISTE DES NOEUDS DE DEBUT
! POURRAIT PRENDRE LA FORME D'UNE LISTE CHAINEE.  CECI DONNERAIT PLUS 
! DE MALEABILITE AU GRAPHE, MAIS EN ALLOURDIRAIT AUSSI LA GESTION.
      end module EdgeGraphMod