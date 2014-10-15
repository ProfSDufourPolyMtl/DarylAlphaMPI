      module FaceGraphMod
      use ErrorMod
      use BlasAddonsMod
      implicit none 
!----------------------------------------------------------------------!
!                 VARIABLES, CONSTANTES ET STRUCTURES                  !
!----------------------------------------------------------------------!

!======================================================================!
! STRUCTURES DE DONNEES                                                !
!======================================================================!
      type, private     :: FaceStruct
         integer, dimension(:), pointer         :: vert        => NULL()
         integer                                :: Id          = 0 
         integer                                :: nbNeighbor  = 0
         integer, dimension(2)                  :: neighbor    = 0
         integer, dimension(2)                  :: FaceNb      = 0
         type(FaceStruct), pointer              :: next        => NULL()
      end type FaceStruct

      type, private     :: FaceList
         type(FaceStruct), pointer              :: face        => NULL()
      end type FaceList

      type              :: FaceGraph
      private 
         type(FaceList), dimension(:), pointer       :: vert1   =>NULL()
         integer                                     :: nbVert    = 0
         integer                                     :: nbFace    = 0
         integer                                     :: nbExtFace = 0
         integer                                     :: nbFaceVert= 0

         integer, dimension(:,:), pointer            :: tmpVert
         
! POINTEUR DE PARCOURS
         type(FaceStruct), pointer              :: POPFace      =>NULL()
         integer                                :: POPVert1     = 0
         integer                                :: nbPOP        = 0         
      end type FaceGraph


!======================================================================!
! FONCTIONS PRIVEES                                                    !
!======================================================================!

      contains
!----------------------------------------------------------------------!
!                          IMPLEMENTATION                              !
!----------------------------------------------------------------------!

!======================================================================!
!                                                                      !
!======================================================================!
      subroutine newFaceGraph(G, nbVert, nbFaceVert, err)
      implicit none 
! ARGUMENT(S)
      type(FaceGraph), intent(inout)            :: G
      integer, intent(in)                       :: nbVert
      integer, intent(in)                       :: nbFaceVert
      integer, intent(out)                      :: err 

! VARIABLE(S)
      integer                                   :: i

! VERIFICATION
      if(nbVert <= 0)then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'newFaceGraph')
         return
      endif

! ALLOCATION
      allocate(G%vert1(nbVert), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newFaceGraph')
         return
      endif

      allocate(G%tmpVert(nbFaceVert,3), stat=err)
      if(err /= 0)then
         err = MEMORY_ERR()
         call WriteErrMessage(err, 'newFaceGraph')
         return
      endif

! INITIALISATION
      do i =1, nbVert
         nullify(G%vert1(i)%Face)
      enddo

      G%nbVert     = nbVert
      G%nbFace     = 0
      G%nbExtFace  = 0
      G%nbFaceVert = nbFaceVert

      err = OK()
      return
      end subroutine newFaceGraph
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isEmptyFaceGraph(G)
      implicit none
! ARGUMENT
      type(FaceGraph), intent(in)                :: G

      isEmptyFaceGraph = .not. associated(G%vert1)
      return
      end function isEmptyFaceGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine delFaceGraph(G, err)
      implicit none 
! ARGUMENT
      type(FaceGraph), intent(inout)            :: G
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                   :: i            = 0
      type(FaceStruct), pointer                 :: faceToDelete =>NULL()

! VERIFICATION
      if(.not. associated(G%vert1))then
         err = OK()
         return
      endif

! DESALLOCATION DE LA MEMOIRE :
! DESALLOCATION DES ARRETES
      do i = 1, G%nbVert
         faceToDelete => G%vert1(i)%Face

         do while(associated(faceToDelete))
            G%vert1(i)%Face => faceToDelete%next
            nullify(faceToDelete%next)

            deallocate(faceToDelete%vert)
            nullify(faceToDelete%vert)

            deallocate(faceToDelete)
            faceToDelete => G%vert1(i)%Face
         enddo
      enddo

! DESALLOCATION DE LA LISTE DES NOEUDS DE DEBUT
      deallocate(G%vert1)
      nullify(G%vert1)

      deallocate(G%tmpVert)
      nullify(G%tmpVert)

      G%nbVert     = 0
      G%nbFace     = 0
      G%nbExtFace  = 0
      G%nbFaceVert = 0

      err = OK()
      return
      end subroutine delFaceGraph
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine POPFace(G, oVert1, oVert2, oVert3, err)
      implicit none 
! ARGUMENT(S)
      type(FaceGraph), intent(inout)            :: G
      integer, intent(out)                      :: oVert1
      integer, intent(out)                      :: oVert2
      integer, intent(out)                      :: oVert3
      integer, intent(out)                      :: err 

! VERIFICATION 
      if(G%nbFace == 0 .or. G%nbPOP == G%nbFace )then
         oVert1 = 0
         oVert2 = 0
         oVert3 = 0

         if(G%nbFace==0) err = EMPTY_ERR()
         if(G%nbPOP == G%nbFace) err = RANGE_ERR()
         call WriteErrMessage(err, 'POPFace')
         return
      endif

! FACE COURRANTE
      do while((.not. associated(G%POPFace)) .and. 
     &                       G%POPVert1 < G%nbVert)
         G%POPVert1 = G%POPVert1 + 1
         G%POPFace  => G%vert1(G%POPVert1)%face
      enddo 

      if(associated(G%POPFace))then
         oVert1  = G%POPVert1
         oVert2  = G%POPFace%vert(1)
         oVert3  = G%POPFace%vert(2)
         G%nbPOP = G%nbPOP + 1

         G%POPFace => G%POPFace%next
      endif

      err = OK()
      return
      end subroutine POPFace
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine POPFaceInit(G, err)
      implicit none 
! ARGUMENT(S)
      type(FaceGraph), intent(inout)            :: G
      integer, intent(out)                      :: err 

! INITIALISATION
      G%nbPOP    = 0
      G%POPVert1 = 0
      nullify(G%POPFace) 

      err = OK()
      return
      end subroutine POPFaceInit      
!======================================================================!
!                                                                      !
!======================================================================!
      logical function isSameFace(G,vert1,vert2,N)
      implicit none 
! ARGUMENT(S)
      type(FaceGraph), intent(inout)            :: G
      integer, dimension(:), intent(in)         :: vert1
      integer, dimension(:), intent(in)         :: vert2
      integer, intent(in)                       :: N

! VARIABLE(S)
      integer                                   :: i

! INITIALISATION
      G%tmpVert(:,1) = vert1
      G%tmpVert(:,2) = vert2

! COMPARAISON
      call iqsort(G%tmpVert(:,1), 1, N)
      call iqsort(G%tmpVert(:,2), 1, N)

      isSameFace = .true.

      do i = 1, N
         isSameFace = 
     &   isSameFace .and. (G%tmpVert(i,1) == G%tmpVert(i,2))
      enddo

      return
      end function isSameFace
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine addFace(G, vert, faceNb, elNb, err)
      implicit none
! ARGUMENT(S)     
      type(FaceGraph), intent(inout)             :: G
      integer, dimension(:), intent(in)         :: vert
      integer, intent(in)                       :: faceNb
      integer, intent(in)                       :: elNb
      integer, intent(out)                      :: err

! VARIABLE(S)
      type(FaceStruct), pointer                 :: currFace     =>NULL()

! INITIALISATION
      G%tmpVert(:,3) = vert
      call iqsort(G%tmpVert(:,3), 1, G%nbFaceVert)

! VERIFICATION 
      if(G%tmpVert(1,3) < 1) then  
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'addFace')
         return
      endif

      if(G%tmpVert(G%nbFaceVert,3) > G%nbVert) then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'addFace')
         return
      endif

! CONTROLE DES DOUBLONS ET AJOUT SI NECESSAIRE
      if(.not. associated(G%vert1(G%tmpVert(1,3))%Face)) then 
         allocate(G%vert1(G%tmpVert(1,3))%Face, stat = err)
         if(err /= 0) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'addFace')
            return
         endif

         allocate
     &   (
     &   G%vert1(G%tmpVert(1,3))%Face%vert(G%nbFaceVert), stat = err
     &   )
         if(err /= 0) then 
            err = MEMORY_ERR()
            call WriteErrMessage(err, 'addFace')
            return
         endif

         G%nbFace    = G%nbFace + 1
         G%nbExtFace = G%nbExtFace + 1

         G%vert1(G%tmpVert(1,3))%Face%vert        = G%tmpVert(:,3)
         G%vert1(G%tmpVert(1,3))%Face%id          = G%nbFace
         G%vert1(G%tmpVert(1,3))%Face%nbNeighbor  = 1
         G%vert1(G%tmpVert(1,3))%Face%neighbor(1) = elNb
         G%vert1(G%tmpVert(1,3))%Face%faceNb(1)   = faceNb
         nullify(G%vert1(G%tmpVert(1,3))%Face%next)

      else
! RECHERCHE DE DOUBLON
         currFace => G%vert1(G%tmpVert(1,3))%Face
         do while (.not. isSameFace(G,vert,currFace%vert, G%nbFaceVert)
     &              .and. associated(currFace%next))
            currFace => currFace%next
         enddo

! SI LA FACE EST DEJA PRESENTE, ON A TROUVE UN VOISIN
         if(isSameFace(G,vert,currFace%vert, G%nbFaceVert))then
!            currFace%vert        = G%tmpVert
            currFace%nbNeighbor  = 2
            currFace%neighbor(2) = elNb
            currFace%faceNb(2)   = faceNb

            G%nbExtFace = G%nbExtFace - 1

         else
            allocate(currFace%next, stat =err)
            if(err /= 0) then 
               err = MEMORY_ERR()
               call WriteErrMessage(err, 'addFace')
               return
            endif 

            allocate
     &      (
     &      currFace%next%vert(G%nbFaceVert), stat = err
     &      )
            if(err /= 0) then 
               err = MEMORY_ERR()
               call WriteErrMessage(err, 'addFace')
               return
            endif

            G%nbFace    = G%nbFace + 1
            G%nbExtFace = G%nbExtFace + 1

            currFace%next%vert        = G%tmpVert(:,3)
            currFace%next%id          = G%nbFace
            currFace%next%nbNeighbor  = 1
            currFace%next%neighbor(1) = elNb
            currFace%next%faceNb(1)   = faceNb

            nullify(currFace%next%next)
            nullify(currFace)
         endif
      endif 

      err = OK()
      return
      end subroutine addFace
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getGraphFaceId(G, vert, err)
      implicit none
! ARGUMENT(S)
      type(FaceGraph), intent(inout)            :: G
      integer, dimension(:), intent(in)         :: vert
      integer                                   :: err

! VARIABLE(S)
      type(FaceStruct), pointer                 :: currFace     =>NULL()
      
! INITIALISATION
      G%tmpVert(:,3) = vert
      call iqsort(G%tmpVert(:,3), 1, G%nbFaceVert)

! VERIFICATION 
      if(G%tmpVert(1,3) < 1) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'getGraphFaceId')
         return
      endif

      if(G%tmpVert(G%nbFaceVert,3) > G%nbVert) then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'getGraphFaceId')
         return
      endif

! RECHERCHE
! RECHERCHE DE DOUBLON
      currFace => G%vert1(G%tmpVert(1,3))%Face
      do while (.not. isSameFace(G,vert,currFace%vert, G%nbFaceVert)
     &           .and. associated(currFace%next))
         currFace => currFace%next
      enddo

      if(isSameFace(G,vert, currFace%vert, G%nbFaceVert))then
         getGraphFaceId = currFace%id
         err = OK()
      else
         getGraphFaceId = 0
         err = FAILURE()
         call WriteErrMessage(err, 'getGraphFaceId')
      endif

      end function getGraphFaceId
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getGraphFaceEl(G, vert, err)
      implicit none
! ARGUMENT(S)
      type(FaceGraph), intent(inout)            :: G
      integer, dimension(:), intent(in)         :: vert
      integer                                   :: err

! VARIABLE(S)
      type(FaceStruct), pointer                 :: currFace     =>NULL()
      
! INITIALISATION
      G%tmpVert(:,3) = vert
      call iqsort(G%tmpVert(:,3), 1, G%nbFaceVert)

! VERIFICATION 
      if(G%tmpVert(1,3) < 1) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'getGraphFaceEl')
         return
      endif

      if(G%tmpVert(G%nbFaceVert,3) > G%nbVert) then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'getGraphFaceEl')
         return
      endif

! RECHERCHE
      currFace => G%vert1(G%tmpVert(1,3))%Face
      do while (.not. isSameFace(G,vert,currFace%vert, G%nbFaceVert)
     &           .and. associated(currFace%next))
         currFace => currFace%next
      enddo

      if(isSameFace(G,vert, currFace%vert, G%nbFaceVert))then
         getGraphFaceEl = currFace%neighbor(1)
         err = OK()
      else
         getGraphFaceEl = 0
         err = FAILURE()
         call WriteErrMessage(err, 'getGraphFaceEl')
      endif

      end function getGraphFaceEl
!======================================================================!
!                                                                      !
!======================================================================!
      function getGraphFaceElFace(G, vert, err)
      implicit none
! FONCTION
      integer, dimension(2)                     :: getGraphFaceElFace
! ARGUMENT(S)
      type(FaceGraph), intent(inout)            :: G
      integer, dimension(:), intent(in)         :: vert
      integer                                   :: err

! VARIABLE(S)
      type(FaceStruct), pointer                 :: currFace     =>NULL()
      
! INITIALISATION
      G%tmpVert(:,3) = vert
      call iqsort(G%tmpVert(:,3), 1, G%nbFaceVert)

! VERIFICATION 
      if(G%tmpVert(1,3) < 1) then
         err = DOMAIN_ERR()
         call WriteErrMessage(err, 'getGraphFaceElFace')
         return
      endif

      if(G%tmpVert(G%nbFaceVert,3) > G%nbVert) then
         err = RANGE_ERR()
         call WriteErrMessage(err, 'getGraphFaceElFace')
         return
      endif

! RECHERCHE
      currFace => G%vert1(G%tmpVert(1,3))%Face
      do while (.not. isSameFace(G,vert,currFace%vert, G%nbFaceVert)
     &           .and. associated(currFace%next))
         currFace => currFace%next
      enddo

      if(isSameFace(G,vert, currFace%vert, G%nbFaceVert))then
         getGraphFaceElFace = currFace%neighbor(1)
         getGraphFaceElFace = currFace%faceNb(1)
         err = OK()
      else
         getGraphFaceElFace = 0
         err = FAILURE()
         call WriteErrMessage(err, 'getGraphFaceElFace')
      endif

      end function getGraphFaceElFace
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getGraphNbFace(G)
      implicit none 
! ARGUMENT(S)
      type(FaceGraph), intent(inout)             :: G

      getGraphNbFace = G%nbFace
      return
      end function getGraphNbFace
!======================================================================!
!                                                                      !
!======================================================================!
      integer function getGraphNbExtFace(G)
      implicit none 
! ARGUMENT(S)
      type(FaceGraph), intent(inout)             :: G

      getGraphNbExtFace = G%nbExtFace
      return
      end function getGraphNbExtFace
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine BuildNeighbor(G, neighbor,err)
      implicit none
! ARGUMENT(S)
      type(FaceGraph), intent(in)               :: G
      integer, dimension(:,:,:), intent(inout)  :: neighbor
      integer, intent(out)                      :: err

! VARIABLE(S)
      integer                                      :: i
      type(FaceStruct), pointer                    :: currFace

! INITIALISATION
      neighbor = 0
      
! CONSTRUCTION LE LA TABLE DES VOISINS
! NOTE : NEIGHBOR(I,J,1) = NUMERO DE L'ELEMENTS PARTAGEANT LA FACE J 
!        AVEC L'ELEMENT I
!        NEIGHBOR(I,J,2) = NUMERO DE LA FACE J DE L'ELEMENT I DU POINT 
!        DE VU DE L'ELEMENT NEIGHBOR(I,J,1)
!        NEIGHBOR(I,J,1) = 0 SIGNIFIE QUE CETTE FACE EST EXTERNE.

      do i = 1, G%nbVert
         currFace => G%vert1(i)%Face
         do while(associated(currFace))
            if(currFace%nbNeighbor == 2)then
               neighbor(currFace%neighbor(1),currFace%faceNb(1),1)=
     &         currFace%neighbor(2)

               neighbor(currFace%neighbor(1),currFace%faceNb(1),2)=
     &         currFace%faceNb(2)

               neighbor(currFace%neighbor(2),currFace%faceNb(2),1)=
     &         currFace%neighbor(1)

               neighbor(currFace%neighbor(2),currFace%faceNb(2),2)=
     &         currFace%faceNb(1)
            endif

            currFace => currFace%next
         enddo
      enddo

      err = OK()
      return
      end subroutine BuildNeighbor
!======================================================================!
!                                                                      !
!======================================================================!
      subroutine buildExtFaceList(G, extFace, err)
      implicit none
! ARGUMENT(S)
      type(FaceGraph), intent(in)                     :: G
      integer, dimension(:,:), pointer, intent(inout) :: extFace
      integer, intent(out)                            :: err

! VARIABLE(S)
      integer                                   :: i
      integer                                   :: k
      type(FaceStruct), pointer                 :: currFace

! INITIALISATION
      k = 0 

! CONSTRUCTION LE LA TABLE DES VOISINS
      do i = 1, g%nbVert
         currFace => G%vert1(i)%Face
         do while(associated(currFace))
            if(currFace%nbNeighbor == 1)then
               k = k + 1
               extFace(1,k) = currFace%neighbor(1)
               extFace(2,k) = currFace%faceNb(1)
            endif

            currFace => currFace%next
         enddo
      enddo

      err = OK()
      return
      end subroutine buildExtFaceList
! !======================================================================!
! !  DEBUGGAGE SEULEMENT                                                 !
! !======================================================================!
!       subroutine WriteFaceGraph(G,coord,nbCoord)
!       implicit none 
! ! ARGUMENT(S)
!       type(FaceGraph), intent(in)                            :: G
!       double precision, dimension(:,:), pointer, intent(in) :: coord
!       integer, intent(in)                                   :: nbCoord
! 
! ! VARIABLE(S)
!       integer                                   :: i
!       integer                                   :: FILEID
!       type(FaceStruct), pointer                 :: currFace
! 
! ! ECRITURE DU GRAPHE D'ADJACENCE AU FORMAT *.MESH
!       FILEID = IOS_GRAPHFILE
!       open(unit=FILEID, file='FaceGraph.mesh', action='write')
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
!       write(FILEID,'(a)') 'Triangles'
!       write(FILEID,'(i0)') G%nbFace
!       do i = 1, G%nbVert
!          currFace => G%vert1(i)%Face
!          do while(associated(currFace))
!             write(FILEID,'(i0,1x,i0,1x,i0,1x,i0)')
!      &      currFace%vert(1), currFace%vert(2), currFace%vert(3), 
!      &      currFace%nbNeighbor*10
! 
!             currFace => currFace%next
!          enddo
!       enddo
!       write(FILEID,'(a)') 'End'
!       close(FILEID)
! 
!       return
!       end subroutine WriteFaceGraph
!======================================================================!
!                                                                      !
!======================================================================!
      end module FaceGraphMod